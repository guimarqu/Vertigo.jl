# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# A result is proved by a valid dual bound, never by the absence of columns.

function _run_weak_pricing(decomp; config...)
    return run_branch_and_price(
        BranchCutPriceWorkspace(decomp, BranchCutPriceConfig(; config...))
    )
end

# Two items that fit in one bin, `nb_bins` bins: the optimum is 1. The pricing
# function only finds single items, with the reduced cost of both items as a bound.
function _bins_with_weak_pricer(nb_bins)
    K = identical(:bins, nb_bins)
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, x[k in K, i in 1:2], Bin)
    @variable(model, y[k in K], Bin)
    @constraint(model, knapsack[k in K], sum(x[k, i] for i in 1:2) <= 2 * y[k])
    @constraint(model, cover[i in 1:2], sum(x[k, i] for k in K) >= 1)
    @objective(model, Min, sum(y[k] for k in K))
    decomp, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        y[k] => setup(k)
        knapsack[k] => subproblem(k)
        cover[_] => master()
    end
    set_pricer!(decomp, [x[K, 1], x[K, 2], y[K]]) do query
        i = argmin(query.costs[1:2])
        bound = sum(min.(query.costs[1:2], 0.0)) + min(query.costs[3], 0.0)
        return OracleAnswer([[Float64(i == 1), Float64(i == 2), 1.0]], bound)
    end
    return decomp
end

function test_weak_pricing_bound_e2e()
    # Issue #255: the master is integral at 2, which the bound does not prove.
    @testset "[exact_bounds] an integral master above its bound is not optimal" begin
        output = _run_weak_pricing(_bins_with_weak_pricer(2))
        @test output.status == Vertigo.BRANCHING_INCOMPLETE
        @test output.incumbent.obj_value ≈ 2.0 atol=1e-6
        @test output.best_dual_bound <= 1.0 + 1e-6
    end

    # With one bin, single items leave the master infeasible.
    @testset "[exact_bounds] missing columns do not prove infeasibility" begin
        output = _run_weak_pricing(_bins_with_weak_pricer(1))
        @test output.status == Vertigo.BRANCHING_INCOMPLETE
        @test isnothing(output.incumbent)
        @test output.best_dual_bound <= 1.0 + 1e-6
    end
end

# Issue #237: Phase 1 ends with artificial variables left by the tolerance.
function test_badly_scaled_feasible_e2e()
    @testset "[exact_bounds] badly scaled rows, feasible" begin
        # z = 0 is the only solution.
        model = Model(HiGHS.Optimizer)
        set_silent(model)
        @variable(model, z[k in 1:1], Bin)
        @constraint(model, small[k in 1:1], 0.001 * z[1] == 0)
        @constraint(model, large[k in 1:1], 30000 * z[1] <= 20000)
        @objective(model, Max, 11 * z[1])
        decomp, _ = @dantzig_wolfe model begin
            z[k] => subproblem(k)
            small[_] => master()
            large[_] => master()
        end
        output = _run_weak_pricing(decomp)
        @test output.status == Vertigo.OPTIMAL
        @test output.incumbent.obj_value ≈ 0.0 atol=1e-6
    end
end
