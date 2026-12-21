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
        MasterPrimalSolution(PrimalMoiSolution(value, variable_values)),
        false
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
    @testset "[integer_objective] no rounding with $integer_objective" for
            integer_objective in (false, nothing)
        # Column generation alone deduces nothing.
        ws = _integer_objective_workspace(MOI.MIN_SENSE; integer_objective)
        @test tightest_bound(ws, 22.5) == 22.5
    end
    @testset "[integer_objective] the tolerance grows with the bound" begin
        ws = _integer_objective_workspace(MOI.MIN_SENSE)
        # 1e-8 times 1e6 is 0.01.
        @test tightest_bound(ws, 1.0e6 + 0.005) == 1.0e6
        @test tightest_bound(ws, 1.0e6 + 0.02) == 1.0e6 + 1
    end
end

# One integer subproblem variable, one continuous one, one integer and one
# continuous pure master variable, with the given costs.
function _deduced(; integer = 0.0, continuous = 0.0, master_integer = 0.0,
        master_continuous = 0.0, constant = 0.0, config = ColGenConfig())
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, x[k in 1:1], Bin)
    @variable(model, 0 <= z[k in 1:1] <= 1)
    @variable(model, 0 <= u <= 3, Int)
    @variable(model, 0 <= v <= 3)
    @constraint(model, cover, x[1] + z[1] + u + v >= 1)
    @constraint(model, link[k in 1:1], x[k] + z[k] <= 2)
    @objective(model, Min, integer * x[1] + continuous * z[1] +
        master_integer * u + master_continuous * v + constant)
    decomp, _ = @dantzig_wolfe model begin
        x[k] => subproblem(k)
        z[k] => subproblem(k)
        link[k] => subproblem(k)
        u => master()
        v => master()
        cover => master()
    end
    space = BranchCutPriceWorkspace(decomp, BranchCutPriceConfig(colgen = config))
    return Vertigo.ColGen.tightest_bound(space.ws, 22.5) == 23.0
end

function test_integer_objective_deduction()
    for (name, costs, expected) in [
        ("integer costs on integer variables",
            (integer = 2.0, master_integer = -3.0, constant = 5.0), true),
        ("a fractional cost", (integer = 2.5,), false),
        ("a cost on a continuous variable", (continuous = 2.0,), false),
        ("a fractional cost in the master", (master_integer = 0.5,), false),
        ("a cost on a continuous master variable", (master_continuous = 1.0,), false),
        ("a fractional constant", (integer = 2.0, constant = 0.5), false),
        ("switched off", (integer = 2.0, config = ColGenConfig(integer_objective = false)), false),
        ("forced", (integer = 2.5, config = ColGenConfig(integer_objective = true)), true),
    ]
        @testset "[integer_objective] deduction: $name" begin
            @test _deduced(; costs...) == expected
        end
    end
    @testset "[integer_objective] deduction: fixed cost $fixed_cost" for
            (fixed_cost, expected) in ((1.0, true), (1.5, false))
        decomp = _integer_objective_workspace(MOI.MIN_SENSE).decomp
        sp_id = first(subproblem_ids(decomp))
        data = decomp.subproblems[sp_id]
        fields = Dict(f => getfield(data, f) for f in fieldnames(typeof(data)))
        fields[:fixed_cost] = fixed_cost
        decomp.subproblems[sp_id] =
            typeof(data)((fields[f] for f in fieldnames(typeof(data)))...)
        @test Vertigo.ColGen.has_integer_objective(decomp) == expected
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

function test_integer_objective_infeasible_subproblem()
    @testset "[integer_objective] an infeasible subproblem ends phase 0" begin
        ws = _integer_objective_workspace(MOI.MIN_SENSE)
        # What an iteration returns when a subproblem is infeasible: the master
        # LP solution, but no value, and the bound that says nothing.
        output = Vertigo.ColGen.ColGenIterationOutput(
            nothing, -Inf, 0, nothing, nothing, true,
            MasterPrimalSolution(PrimalMoiSolution(2.5, Dict{MOI.VariableIndex,Float64}())),
            false
        )
        @test Vertigo.ColGen.stop_colgen_phase(ws, Phase0(), output, -Inf, nothing, 2)
        phase_output = Vertigo.ColGen.new_phase_output(
            Vertigo.ColGen.ColGenPhaseOutput, ws, true, Phase0(),
            Vertigo.ColGen.ExactStage(), output, 2, -Inf
        )
        @test phase_output.subproblem_infeasible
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
    test_integer_objective_deduction()
    test_integer_objective_stop()
    test_integer_objective_check()
    test_integer_objective_infeasible_subproblem()
end
