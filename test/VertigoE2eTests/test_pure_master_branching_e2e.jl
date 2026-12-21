# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

function _run_pure_master(decomp; config...)
    return run_branch_and_price(
        BranchCutPriceWorkspace(decomp, BranchCutPriceConfig(; config...))
    )
end

# Issue #230: `2x + 2w >= demand` with x binary, of cost 3, in the subproblem
# and w integer, of cost 1.5, in the master.
function _pure_master_covering(demand, sense)
    sign = sense == MOI.MIN_SENSE ? 1 : -1
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, x[k in 1:1], Bin)
    @variable(model, w >= 0, Int)
    @constraint(model, cover, 2 * x[1] + 2 * w >= demand)
    @objective(model, sense, sign * (3 * x[1] + 1.5 * w))
    decomp, _ = @dantzig_wolfe model begin
        x[k] => subproblem(k)
        w => master()
        cover => master()
    end
    return decomp
end

function test_pure_master_branching_e2e()
    # x costs twice as much as w for the same cover: w = demand / 2 rounded up.
    for (demand, optimum) in [(1, 1.5), (5, 4.5)],
            sense in (MOI.MIN_SENSE, MOI.MAX_SENSE),
            strategy in (Vertigo.MostFractionalBranching(), MultiPhaseStrongBranching()),
            smoothing_alpha in (0.0, 0.5)
        name = "demand $demand, $sense, $(nameof(typeof(strategy))), smoothing $smoothing_alpha"
        @testset "[branching] branch on a pure master variable, $name" begin
            output = _run_pure_master(
                _pure_master_covering(demand, sense);
                branching_strategy = strategy, rmp_heuristic = false,
                colgen = ColGenConfig(; smoothing_alpha)
            )
            sign = sense == MOI.MIN_SENSE ? 1 : -1
            @test output.status == Vertigo.OPTIMAL
            @test output.incumbent.obj_value ≈ sign * optimum atol=1e-6
            @test output.best_dual_bound ≈ sign * optimum atol=1e-4
            @test output.nodes_explored > 1
        end
    end
end
