# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

function _integer_objective_workspace(sense; integer_objective = true)
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, x[k in 1:2, t in 1:3], Bin)
    @constraint(model, assign[t in 1:3], sum(x[k, t] for k in 1:2) == 1)
    @constraint(model, knapsack[k in 1:2], sum(x[k, t] for t in 1:3) <= 2)
    @objective(model, sense, sum(x))
    decomp, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        assign[_] => master()
        knapsack[k] => subproblem(k)
    end
    return ColGenWorkspace(decomp, ColGenConfig(; integer_objective, silent = true))
end

# A master LP solution of value `value`, after an iteration that added columns.
function _iteration_output(value, variable_values = Dict{MOI.VariableIndex,Float64}())
    return Vertigo.ColGen.ColGenIterationOutput(
        value, nothing, 1, nothing, nothing, false,
        MasterPrimalSolution(PrimalMoiSolution(value, variable_values))
    )
end

function test_integer_objective_rounding()
    tightest_bound = Vertigo.ColGen.tightest_bound
    @testset "[integer_objective] a minimization rounds up" begin
        ws = _integer_objective_workspace(MOI.MIN_SENSE)
        @test tightest_bound(ws, 22.5) == 23.0
        # An integer up to numerical noise, on each side.
        @test tightest_bound(ws, 23.0 + 1e-6) == 23.0
        @test tightest_bound(ws, 23.0 - 1e-6) == 23.0
        @test tightest_bound(ws, -22.5) == -22.0
        @test tightest_bound(ws, -Inf) == -Inf
    end
    @testset "[integer_objective] a maximization rounds down" begin
        ws = _integer_objective_workspace(MOI.MAX_SENSE)
        @test tightest_bound(ws, 22.5) == 22.0
        @test tightest_bound(ws, 23.0 - 1e-6) == 23.0
        @test tightest_bound(ws, 23.0 + 1e-6) == 23.0
        @test tightest_bound(ws, Inf) == Inf
    end
    @testset "[integer_objective] off by default" begin
        ws = _integer_objective_workspace(MOI.MIN_SENSE; integer_objective = false)
        @test !ColGenConfig().integer_objective
        @test tightest_bound(ws, 22.5) == 22.5
    end
end

function test_integer_objective_stop()
    stops(ws, phase, output, bound) = Vertigo.ColGen.stop_colgen_phase(
        ws, phase, output, bound, nothing, 1
    )
    # (sense, dual bound, master LP value, stops)
    cases = [
        (MOI.MIN_SENSE, 22.2, 22.8, true),
        (MOI.MIN_SENSE, 21.9, 22.8, false),
        (MOI.MIN_SENSE, 22.0 + 1e-6, 22.8, false),
        (MOI.MAX_SENSE, 22.8, 22.2, true),
        (MOI.MAX_SENSE, 23.1, 22.2, false),
    ]
    for (sense, bound, value, expected) in cases, phase in (Phase0(), Phase2())
        @testset "[integer_objective] stop at $bound and $value, $sense, $phase" begin
            ws = _integer_objective_workspace(sense)
            @test stops(ws, phase, _iteration_output(value), bound) == expected
        end
    end
    @testset "[integer_objective] no stop without the option" begin
        ws = _integer_objective_workspace(MOI.MIN_SENSE; integer_objective = false)
        @test !stops(ws, Phase0(), _iteration_output(22.8), 22.2)
    end
    @testset "[integer_objective] no stop in phase 1" begin
        ws = _integer_objective_workspace(MOI.MIN_SENSE)
        @test !stops(ws, Phase1(), _iteration_output(0.8), 0.2)
    end
    @testset "[integer_objective] no stop on an artificial variable" begin
        ws = _integer_objective_workspace(MOI.MIN_SENSE)
        Vertigo.ColGen.setup_reformulation!(ws, Phase0())
        s_pos, _ = first(values(ws.eq_art_vars))
        @test !stops(ws, Phase0(), _iteration_output(22.8, Dict(s_pos => 0.5)), 22.2)
    end
end

function test_integer_objective_check()
    solution(value) = Vertigo.ColGen.MasterIpPrimalSol(value, Tuple{MOI.VariableIndex,Int}[])
    @testset "[integer_objective] a solution that disproves it throws" begin
        ws = _integer_objective_workspace(MOI.MIN_SENSE)
        @test_throws "integer_objective is true" update_inc_primal_sol!(
            ws, nothing, solution(22.5)
        )
        update_inc_primal_sol!(ws, nothing, solution(23.0 + 1e-5))
        @test ws.ip_incumbent.obj_value ≈ 23.0 atol = 1e-4
    end
end

function test_integer_objective()
    test_integer_objective_rounding()
    test_integer_objective_stop()
    test_integer_objective_check()
end
