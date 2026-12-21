# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# Issue #235: the root bound is the optimum up to 2.7e-6.
function test_optimality_tolerance_e2e()
    @testset "[optimality] a bound at the noise of the incumbent proves it" begin
        demand = [5 13 6; 0 5 19]
        setup_cost = [47, 32]
        model = Model(HiGHS.Optimizer)
        set_silent(model)
        @variable(model, x[i in 1:2, t in 1:3] >= 0)
        @variable(model, s[i in 1:2, t in 1:3] >= 0)
        @variable(model, y[i in 1:2, t in 1:3], Bin)
        @constraint(model, balance[i in 1:2, t in 1:3],
            (t == 1 ? 0 : s[i, t-1]) + x[i, t] - s[i, t] == demand[i, t])
        @constraint(model, production[i in 1:2, t in 1:3],
            x[i, t] <= sum(demand[i, t:end]) * y[i, t])
        @constraint(model, capacity[t in 1:3], sum(x[i, t] for i in 1:2) <= 16)
        @objective(model, Min,
            sum(setup_cost[i] * y[i, t] + 3 * s[i, t] for i in 1:2, t in 1:3))
        decomp, _ = @dantzig_wolfe model begin
            x[i, _] => subproblem(i)
            s[i, _] => subproblem(i)
            y[i, _] => subproblem(i)
            balance[i, _] => subproblem(i)
            production[i, _] => subproblem(i)
            capacity[_] => master()
        end
        output = run_branch_and_price(
            BranchCutPriceWorkspace(decomp, BranchCutPriceConfig())
        )
        @test output.status == Vertigo.OPTIMAL
        # Optimum of the compact MIP solved by HiGHS.
        @test output.incumbent.obj_value ≈ 218.0 atol=1e-4
    end
end
