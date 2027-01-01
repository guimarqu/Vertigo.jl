# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: ActiveNonRobustCut, declare_cut_type!

# Subset-row cut: sum over the routes of floor(visits to S / 2) * λ <= 1.
struct _SubsetRow
    customers::NTuple{3,Int}
end

Vertigo.non_robust_cut_coefficient(cut::_SubsetRow, visits::Vector{UInt8}) =
    sum(Int(visits[c]) for c in cut.customers) ÷ 2

struct _Route
    customers::Vector{Int}
    nb_customers::Int       # of the problem
    reduced_cost::Float64
end

Vertigo.pricer_reduced_cost(route::_Route) = route.reduced_cost
# Positions in the costs: the customers, then y.
Vertigo.sparse_solution(route::_Route) =
    [[c => 1.0 for c in route.customers]; route.nb_customers + 1 => 1.0]
Vertigo.column_repr_for_non_robust_cut(::Type{_SubsetRow}, route::_Route) =
    UInt8[c in route.customers for c in 1:route.nb_customers]

_all_pairs(n) = [[a, b] for a in 1:n for b in (a + 1):n]

# The best route of one customer, or of two customers in `pairs`. The second one
# pays the dual of the cuts that contain both.
function _price_routes(query, pairs; charges_cuts = true)
    sign = query.sense == MOI.MIN_SENSE ? 1 : -1
    cuts = Vertigo.active_cuts(query, _SubsetRow)
    n = length(query.costs) - 1
    routes = map([[[c] for c in 1:n]; pairs]) do customers
        cost = query.costs[end] + sum(query.costs[customers])
        if charges_cuts && length(customers) == 2
            cost -= sum((σ for (cut, σ) in cuts if customers ⊆ cut.customers); init = 0.0)
        end
        _Route(customers, n, cost)
    end
    best = argmin(route -> sign * route.reduced_cost, routes)
    # The bound counts the unused vehicle, of cost 0.
    return OracleAnswer([best], sign * min(0.0, sign * best.reduced_cost))
end

# Three customers, at most two per route, three vehicles and a cost of 1 per
# route. The master has the cut on the three customers from the start.
function _routing_with_cut(sense, config; charges_cuts = true)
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
    set_pricer!(
        query -> _price_routes(query, _all_pairs(3); charges_cuts), decomp,
        [[x[K, c] for c in 1:3]; y[K]]
    )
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

# Vehicles of cost 1 that visit one customer, or two customers in `pairs`. Each
# element of `fleet` is one set of identical vehicles.
function _pairing_problem(n, pairs; fleet = [identical(:vehicles, n)], has_pricer = true)
    model = Model(HiGHS.Optimizer)
    @variable(model, x[k in fleet, c in 1:n], Bin)
    @variable(model, y[k in fleet], Bin)
    @constraint(model, cover[c in 1:n], sum(x[k, c] for k in fleet) == 1)
    @objective(model, Min, sum(y[k] for k in fleet))
    decomp, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        y[k] => setup(k)
        cover[_] => master()
    end
    price(query) = _price_routes(query, pairs)
    set_pricers!() = foreach(fleet) do k
        set_pricer!(price, decomp, [[x[k, c] for c in 1:n]; y[k]])
    end
    if has_pricer
        set_pricers!()
    end
    return (; decomp, set_pricers!, y)
end

_triple_cut(customers, rhs = 1.0) = NonRobustCut(_SubsetRow(customers), MOI.LessThan(rhs))

function _solve_with_cuts(decomp, separator; cut_type = _SubsetRow, kwargs...)
    config = BranchCutPriceConfig(;
        cut_families = [CutFamily(:triples, separator; cut_type)], kwargs...
    )
    return run_branch_and_price(BranchCutPriceWorkspace(decomp, config))
end

function test_non_robust_cuts_search()
    # Three customers: 1.5 without the cut, 2 with it, as above.
    for (name, cg_log_level, smoothing_alpha) in
            [("plain", 0, 0.0), ("logged", 1, 0.0), ("smoothing", 0, 0.5)]
        @testset "[non_robust_cuts] the root bound goes from 1.5 to 2, $name" begin
            settings = (; cg_log_level, colgen = ColGenConfig(; smoothing_alpha))
            separator(_values, _node) = [_triple_cut((1, 2, 3))]
            problem() = _pairing_problem(3, _all_pairs(3)).decomp
            without = _solve_with_cuts(problem(), separator; max_cut_rounds = 0, settings...)
            @test without.root_lp_value ≈ 1.5 atol=1e-6

            output = _solve_with_cuts(problem(), separator; settings...)
            @test output.status == Vertigo.OPTIMAL
            @test output.root_lp_value ≈ 2.0 atol=1e-6
            @test output.incumbent.obj_value ≈ 2.0 atol=1e-6
            @test output.cut_statistics[:triples].cuts == 1
        end
    end

    @testset "[non_robust_cuts] a cut that is not violated is discarded" begin
        (; decomp) = _pairing_problem(3, _all_pairs(3))
        # The three pairs at 1/2 have an activity of 1.5.
        output = _solve_with_cuts(decomp, (_, _) -> [_triple_cut((1, 2, 3), 1.5)])
        @test output.root_lp_value ≈ 1.5 atol=1e-6
        @test output.cut_statistics[:triples].cuts == 0
        @test output.cut_statistics[:triples].discarded_cuts > 0
    end

    @testset "[non_robust_cuts] a family returns both kinds of cuts" begin
        (; decomp, y) = _pairing_problem(3, _all_pairs(3))
        robust = SeparatedCut{VariableRef}(Dict(only(y) => 1.0), MOI.GreaterThan(1.6))
        output = _solve_with_cuts(decomp, (_, _) -> [robust, _triple_cut((1, 2, 3))])
        @test output.status == Vertigo.OPTIMAL
        @test output.root_lp_value ≈ 2.0 atol=1e-6
        @test output.cut_statistics[:triples].cuts == 2
    end

    @testset "[non_robust_cuts] the search branches after a cut" begin
        # Distinct vehicles: on identical ones, branching is not complete.
        fleet = [identical(:a, 1), identical(:b, 1)]
        (; decomp) = _pairing_problem(3, _all_pairs(3); fleet)
        # Weaker than the valid cut <= 1. Three routes of one customer, minus 1
        # for each pair, used 1.25 times: 1.75. The optimum is 2.
        separator(_values, _node) = [_triple_cut((1, 2, 3), 1.25)]
        # Otherwise, 1.75 is rounded to 2 and closes the root.
        colgen = ColGenConfig(integer_objective = false)
        output = _solve_with_cuts(decomp, separator; colgen)
        @test output.status == Vertigo.OPTIMAL
        @test output.root_lp_value ≈ 1.75 atol=1e-6
        @test output.incumbent.obj_value ≈ 2.0 atol=1e-6
        @test output.best_dual_bound ≈ 2.0 atol=1e-6
        @test output.cut_statistics[:triples].cuts == 1
        @test output.nodes_explored > 1
    end
end

function test_non_robust_cuts_refused()
    separator(_values, _node) = [_triple_cut((1, 2, 3))]

    @testset "[non_robust_cuts] every subproblem needs a pricing function" begin
        (; decomp, set_pricers!) =
            _pairing_problem(3, _all_pairs(3); has_pricer = false)
        @test_throws "no function prices subproblem" _solve_with_cuts(decomp, separator)
        # The decomposition is still usable once corrected.
        set_pricers!()
        @test _solve_with_cuts(decomp, separator).root_lp_value ≈ 2.0 atol=1e-6
    end

    @testset "[non_robust_cuts] the type of a cut must be declared" begin
        (; decomp) = _pairing_problem(3, _all_pairs(3))
        undeclared(_values, _node) = [NonRobustCut(:another_type, MOI.LessThan(1.0))]
        @test_throws "pass `cut_type = Symbol`" _solve_with_cuts(decomp, undeclared)
    end
end

function test_non_robust_cuts_e2e()
    test_non_robust_cuts_colgen()
    test_non_robust_cuts_search()
    test_non_robust_cuts_refused()
end
