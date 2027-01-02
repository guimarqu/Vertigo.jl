# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: ActiveNonRobustCut, declare_cut_type!, _is_improving

# Subset-row cut: sum over the routes of floor(visits to S / 2) * λ <= 1.
struct _SubsetRow
    customers::NTuple{3,Int}
end

Vertigo.non_robust_cut_coefficient(cut::_SubsetRow, visits::Vector{UInt8}) =
    sum(Int(visits[c]) for c in cut.customers) ÷ 2

struct _Route
    customers::Vector{Int}
    reduced_cost::Float64
    nb_reads::Base.RefValue{Int}
end

Vertigo.pricer_reduced_cost(route::_Route) = route.reduced_cost
# Positions in the costs: the three customers, then y.
function Vertigo.sparse_solution(route::_Route)
    route.nb_reads[] += 1
    return [[c => 1.0 for c in route.customers]; 4 => 1.0]
end
Vertigo.column_repr_for_non_robust_cut(::Type{_SubsetRow}, route::_Route) =
    UInt8[c in route.customers for c in 1:3]

# Every route of one or two customers, which charges the dual of the cut from its
# second customer on.
function _all_routes(query, charges_cuts)
    cuts = Vertigo.Pricers.active_cuts(query, _SubsetRow)
    return map([[1], [2], [3], [1, 2], [1, 3], [2, 3]]) do customers
        cost = query.costs[4] + sum(query.costs[customers])
        if charges_cuts && length(customers) == 2
            cost -= sum(σ for (_, σ) in cuts; init = 0.0)
        end
        _Route(customers, cost, Ref(0))
    end
end

# The best route alone.
function _price_routes(query, charges_cuts)
    sign = query.sense == MOI.MIN_SENSE ? 1 : -1
    routes = _all_routes(query, charges_cuts)
    best = argmin(route -> sign * route.reduced_cost, routes)
    # The bound counts the unused vehicle, of cost 0.
    return OracleAnswer([best], sign * min(0.0, sign * best.reduced_cost))
end

# Three customers, at most two per route, three vehicles and a cost of 1 per
# route. The master has the cut on the three customers from the start.
function _routing_with_cut(
    sense, config; charges_cuts = true,
    pricer = query -> _price_routes(query, charges_cuts)
)
    K = identical(:vehicles, 3)
    model = Model(HiGHS.Optimizer)
    @variable(model, x[k in K, c in 1:3], Bin)
    @variable(model, y[k in K], Bin)
    @constraint(model, cover[c in 1:3], sum(x[k, c] for k in K) == 1)
    @objective(model, sense, (sense == MIN_SENSE ? 1 : -1) * sum(y[k] for k in K))
    decomp, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        y[k] => setup(k)
        cover[_] => master()
    end
    set_pricer!(pricer, decomp, [[x[K, c] for c in 1:3]; y[K]])
    ws = ColGenWorkspace(decomp, config)
    declare_cut_type!(ws, _SubsetRow)
    row = TaggedCI(MOI.add_constraint(
        master_model(decomp), zero(MOI.ScalarAffineFunction{Float64}), MOI.LessThan(1.0)
    ))
    push!(ws.non_robust_cuts[_SubsetRow], ActiveNonRobustCut(row, _SubsetRow((1, 2, 3))))
    return ws, row
end

function test_non_robust_cuts_colgen()
    # Without the cut, each pair of customers at 1/2 gives 1.5. With it, two
    # routes are needed: 2, the value of the dual solution π = (1, 1, 1), σ = -1.
    settings = [
        ("plain", ColGenConfig(silent = true)),
        ("smoothing", ColGenConfig(silent = true, smoothing_alpha = 0.5)),
        ("subgradient", ColGenConfig(silent = true, subgradient_iterations = 20)),
    ]
    for (name, config) in settings, (sense, value) in [(MIN_SENSE, 2.0), (MAX_SENSE, -2.0)]
        @testset "[non_robust_cuts] column generation with a cut, $name, $sense" begin
            ws, row = _routing_with_cut(sense, config)
            output = run_column_generation(ws)
            @test output.status == optimal
            @test output.master_lp_obj ≈ value atol=1e-6
            @test output.incumbent_dual_bound ≈ value atol=1e-6

            f = with_typed_ci(
                ci -> MOI.get(master_model(ws.decomp), MOI.ConstraintFunction(), ci), row
            )
            coefficients = Dict(term.variable => term.coefficient for term in f.terms)
            for (col_var, record) in Vertigo.columns(ws.pool)
                # The entries of a route are its customers and y.
                is_pair = length(column_nonzero_entries(record)) == 3
                @test get(coefficients, col_var, 0.0) == (is_pair ? 1.0 : 0.0)
            end
        end
    end

    @testset "[non_robust_cuts] a pricer that ignores the cut is an error" begin
        ws, _ = _routing_with_cut(MIN_SENSE, ColGenConfig(silent = true); charges_cuts = false)
        @test_throws "gave the reduced cost" run_column_generation(ws)
    end
end

# The pricer returns the six routes at each call.
function test_non_robust_cuts_lazy_reads()
    @testset "[non_robust_cuts] reads the improving routes and the best one, once" begin
        answers = Vector{_Route}[]
        ws, _ = _routing_with_cut(
            MIN_SENSE, ColGenConfig(silent = true);
            pricer = function (query)
                routes = _all_routes(query, true)
                push!(answers, routes)
                return OracleAnswer(routes, min(0.0, minimum(r.reduced_cost for r in routes)))
            end
        )
        output = run_column_generation(ws)
        @test output.status == optimal
        @test output.master_lp_obj ≈ 2.0 atol=1e-6

        for routes in answers
            improving = [_is_improving(route.reduced_cost, true) for route in routes]
            best = argmin([route.reduced_cost for route in routes])
            expected = [Int(improving[i] || i == best) for i in eachindex(routes)]
            @test [route.nb_reads[] for route in routes] == expected
        end
        # The last pricing finds nothing: it reads the best route only.
        @test sum(route.nb_reads[] for route in last(answers)) == 1
    end
end

function test_non_robust_cuts_e2e()
    test_non_robust_cuts_colgen()
    test_non_robust_cuts_lazy_reads()
end
