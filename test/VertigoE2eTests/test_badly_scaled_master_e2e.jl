# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

function _run_badly_scaled(decomp; config...)
    return run_branch_and_price(
        BranchCutPriceWorkspace(decomp, BranchCutPriceConfig(; config...))
    )
end

# Issue #237.
function test_badly_scaled_master_e2e()
    @testset "[master_lp] badly scaled rows, infeasible" begin
        # row_1 asks w = -4, and w >= 1.
        model = Model(HiGHS.Optimizer)
        set_silent(model)
        @variable(model, 0 <= x <= 2)
        @variable(model, b, Bin)
        @variable(model, 1 <= w <= 2, Int)
        @constraint(model, row_1, 0.001 * w == -0.004)
        @constraint(model, row_2, 40000 * x + 50000 * b >= 130000)
        @constraint(model, row_3, -20000 * b + 40000 * w == 60000)
        @objective(model, Min, 17 * x + 5 * b + 6 * w)
        decomp, _ = @dantzig_wolfe model begin
            x => subproblem(1)
            b => subproblem(1)
            w => master()
            row_1 => master()
            row_2 => master()
            row_3 => master()
        end
        @test _run_badly_scaled(decomp).status == Vertigo.INFEASIBLE
    end
end
