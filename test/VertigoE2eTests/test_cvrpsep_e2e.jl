# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# Six customers around the depot, vertex 1. The distances are Euclidean, rounded.
const SMALL_CVRP = (
    coordinates = [(6, 5), (3, 5), (0, 0), (12, 9), (12, 1), (8, 0), (9, 6)],
    demand = [0, 5, 2, 3, 3, 4, 2],
    capacity = 10,
)

# Every elementary route, as the vector of its customers in order.
function _small_cvrp_routes()
    routes = Vector{Int}[]
    stack = [[i] for i in 2:7]
    while !isempty(stack)
        route = pop!(stack)
        push!(routes, route)
        for i in setdiff(2:7, route)
            if sum(SMALL_CVRP.demand[[route; i]]) <= SMALL_CVRP.capacity
                push!(stack, [route; i])
            end
        end
    end
    return routes
end

function _solve_small_cvrp(inequalities; node_limit = 10_000)
    arcs = [(i, j) for i in 1:7 for j in 1:7 if i != j]
    distance((i, j)) =
        round(hypot((SMALL_CVRP.coordinates[i] .- SMALL_CVRP.coordinates[j])...))
    K = identical(:vehicles, 6)
    model = Model(HiGHS.Optimizer)
    @variable(model, x[k in K, a in arcs], Bin)
    @constraint(model, cover[i in 2:7], sum(x[k, a] for k in K, a in arcs if a[2] == i) == 1)
    @objective(model, Min, sum(distance(a) * x[k, a] for k in K, a in arcs))
    decomp, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        cover[_] => master()
    end
    k = only(K)
    columns = map(_small_cvrp_routes()) do route
        used = Set(zip([1; route], [route; 1]))
        return [a in used ? 1.0 : 0.0 for a in arcs]
    end
    set_pricer!(query -> _best_of(columns, query), decomp, [x[k, a] for a in arcs])

    edge_of = Dict(x[k, a] => a for a in arcs)
    cut_families = [
        CutFamily(Symbol(inequality), CVRPSEPSeparator(
            inequality, edge_of, SMALL_CVRP.demand, SMALL_CVRP.capacity; max_routes = 6
        )) for inequality in inequalities
    ]
    config = BranchCutPriceConfig(; cut_families, node_limit, rmp_heuristic = node_limit > 1)
    return run_branch_and_price(BranchCutPriceWorkspace(decomp, config))
end

function test_cvrpsep_e2e()
    # Root bound 45 and optimum 47: from the README of VertigoCVRPDemo, which checks
    # the optimum with a model that does not use Vertigo.
    @testset "[cvrpsep] CVRP root bound without cuts" begin
        @test _solve_small_cvrp([]; node_limit = 1).root_lp_value ≈ 45 atol=1e-4
    end
    all_inequalities = instances(Vertigo.CVRPSEPInequality)
    for (name, inequalities) in [
        ("no cut", []), ("rounded capacity", [Vertigo.ROUNDED_CAPACITY]),
        ("all the inequalities", all_inequalities)
    ]
        @testset "[cvrpsep] CVRP optimum, $name" begin
            output = _solve_small_cvrp(inequalities)
            @test output.status == Vertigo.OPTIMAL
            @test output.incumbent.obj_value ≈ 47 atol=1e-4
            @test output.best_dual_bound ≈ 47 atol=1e-4
            if Vertigo.ROUNDED_CAPACITY in inequalities
                @test output.nodes_explored == 1
                @test output.cut_statistics[:ROUNDED_CAPACITY].cuts > 0
            end
        end
    end
end
