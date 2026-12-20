# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

function _decompose_fractional_master(; sense = MOI.MIN_SENSE, scale = 1.0)
    model = _fractional_master_model(; model = Model(HiGHS.Optimizer))
    set_objective_function(model, scale * objective_function(model))
    set_objective_sense(model, sense)
    decomp, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        assign[_] => master()
        knapsack[k] => subproblem(k)
    end
    return decomp
end

# The number of iterations column generation needs to converge.
function _nb_iterations(; integer_objective)
    return findfirst(1:100) do max_cg_iterations
        output = run_col_gen(_decompose_fractional_master(), ColGenConfig(;
            silent = true, integer_objective, max_cg_iterations
        ))
        return output.status == optimal
    end
end

function test_integer_objective_column_generation()
    @testset "[integer_objective] column generation stops on the rounded bounds" begin
        output = run_col_gen(
            _decompose_fractional_master(),
            ColGenConfig(silent = true, integer_objective = true)
        )
        @test output.status == optimal
        # The master LP is worth 22.5: one bound is below, the other above.
        @test 22.0 < output.incumbent_dual_bound <= 22.5 + 1e-6
        @test 22.5 - 1e-6 <= output.master_lp_obj <= 23.0 + 1e-4
        @test _nb_iterations(integer_objective = true) <=
            _nb_iterations(integer_objective = false)
    end
    @testset "[integer_objective] an infeasible master" begin
        # A capacity of 1 leaves room for two of the three tasks.
        decomp = _decompose_small_assignment(_small_assignment_model(;
            capacity = 1, model = Model(HiGHS.Optimizer)
        ))
        output = run_col_gen(decomp, ColGenConfig(silent = true, integer_objective = true))
        @test output.status == master_infeasible
    end
end

# The optimum of the minimization is 23, see `_fractional_master_model`. The one
# of the maximization, with the opposite costs, is -23.
function test_integer_objective_branch_and_price()
    for (sense, scale) in [(MOI.MIN_SENSE, 1.0), (MOI.MAX_SENSE, -1.0)],
            integer_objective in (nothing, false, true)
        @testset "[integer_objective] branch-and-price, $sense, $integer_objective" begin
            output = run_branch_and_price(BranchCutPriceWorkspace(
                _decompose_fractional_master(; sense, scale),
                BranchCutPriceConfig(colgen = ColGenConfig(; integer_objective))
            ))
            @test output.status == Vertigo.OPTIMAL
            @test output.incumbent.obj_value ≈ 23.0 * scale atol = 1e-6
            @test output.best_dual_bound ≈ 23.0 * scale atol = 1e-6
        end
    end
    @testset "[integer_objective] the root bound proves the incumbent" begin
        # One node finds 23 and the bound 22.5, so two children stay open.
        run(integer_objective) = run_branch_and_price(BranchCutPriceWorkspace(
            _decompose_fractional_master(),
            BranchCutPriceConfig(colgen = ColGenConfig(; integer_objective), node_limit = 1)
        ))
        @test run(false).status == Vertigo.NODE_LIMIT
        # The costs are integers: Vertigo deduces it.
        for output in (run(true), run(nothing))
            @test output.status == Vertigo.OPTIMAL
            @test output.incumbent.obj_value ≈ 23.0 atol = 1e-6
        end
    end
    @testset "[integer_objective] a wrong statement throws" begin
        # Half the costs: the optimum is 11.5.
        @test_throws "integer_objective is true" run_branch_and_price(
            BranchCutPriceWorkspace(
                _decompose_fractional_master(; scale = 0.5),
                BranchCutPriceConfig(colgen = ColGenConfig(integer_objective = true))
            )
        )
    end
end

function test_integer_objective_e2e()
    test_integer_objective_column_generation()
    test_integer_objective_branch_and_price()
end
