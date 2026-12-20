# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: best_integer_solution, best_dual_bound,
    explored_node_count, moi_termination_status

_run_algorithm(decomp, config::ColGenConfig) = run_col_gen(decomp, config)
_run_algorithm(decomp, config::BranchCutPriceConfig) =
    run_branch_and_price(BranchCutPriceWorkspace(decomp, config))

# The optima are those of `_small_assignment_model`. With a capacity of 1, that
# model is infeasible: no integer solution, and no dual bound from column
# generation.
function test_output_interface_both_algorithms()
    for (sense, optimum, no_bound) in [
        (MOI.MIN_SENSE, 4.0, -Inf), (MOI.MAX_SENSE, 12.0, Inf)
    ]
        run(config; capacity = 2) = _run_algorithm(
            _decompose_small_assignment(_small_assignment_model(;
                sense, capacity, model = Model(HiGHS.Optimizer)
            )),
            config
        )
        for (name, config) in [
            ("branch-and-price", BranchCutPriceConfig()),
            ("column generation", ColGenConfig(silent = true)),
        ]
            @testset "[output_interface] $name, solved, $sense" begin
                output = run(config)
                @test best_integer_solution(output).obj_value ≈ optimum atol = 1e-6
                @test best_dual_bound(output) ≈ optimum atol = 1e-4
                @test moi_termination_status(output) == MOI.OPTIMAL
            end
            @testset "[output_interface] $name, infeasible, $sense" begin
                output = run(config; capacity = 1)
                @test isnothing(best_integer_solution(output))
                @test moi_termination_status(output) == MOI.INFEASIBLE
            end
        end
        @testset "[output_interface] column generation, no dual bound, $sense" begin
            output = run(ColGenConfig(silent = true); capacity = 1)
            @test isnothing(output.incumbent_dual_bound)
            @test best_dual_bound(output) == no_bound
        end
        # The search stops before its first node.
        @testset "[output_interface] branch-and-price, no dual bound, $sense" begin
            output = run(BranchCutPriceConfig(time_limit = 0.0))
            @test isnothing(best_integer_solution(output))
            @test best_dual_bound(output) == no_bound
            @test moi_termination_status(output) == MOI.TIME_LIMIT
        end
    end
end

function test_output_interface_node_count()
    @testset "[output_interface] node count" begin
        decompose() = _decompose_small_assignment(
            _small_assignment_model(; model = Model(HiGHS.Optimizer))
        )
        bp = _run_algorithm(decompose(), BranchCutPriceConfig(node_limit = 1))
        @test explored_node_count(bp) == 1
        colgen = _run_algorithm(decompose(), ColGenConfig(silent = true))
        @test explored_node_count(colgen) == 0
    end
end

# `optimal` in column generation is not an optimal model: the master LP is worth
# 22.5 and the integer optimum is 23, see `_fractional_master_model`.
function test_output_interface_optimal_master_lp()
    @testset "[output_interface] an optimal master LP is not an optimal model" begin
        model = _fractional_master_model(; model = Model(HiGHS.Optimizer))
        decomp, _ = @dantzig_wolfe model begin
            x[k, _] => subproblem(k)
            assign[_] => master()
            knapsack[k] => subproblem(k)
        end
        output = run_col_gen(decomp, ColGenConfig(silent = true))
        @test output.status == optimal
        @test best_dual_bound(output) ≈ 22.5 atol = 1e-4
        @test moi_termination_status(output) == MOI.OTHER_LIMIT
    end
end

function test_output_interface_e2e()
    test_output_interface_both_algorithms()
    test_output_interface_node_count()
    test_output_interface_optimal_master_lp()
end
