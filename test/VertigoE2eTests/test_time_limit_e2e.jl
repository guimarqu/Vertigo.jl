# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: Phase0, Phase1, ExactStage, ColGenIterationOutput,
    ColGenPhaseOutput, MasterPrimalSolution, PrimalMoiSolution,
    new_phase_output, phase_id, setup_reformulation!, artificial_variables
using Vertigo.TreeSearch: new_root

# ── Time limit e2e tests on GAP class A ──────────────────────────────────

# One copy must cover both tasks, at a cost of 40000. This is more than the
# artificial variables cost: Phase 0 converges with some of them left.
function _expensive_cover_decomp(sense)
    cost = sense == MOI.MIN_SENSE ? 20000 : -20000
    K = [identical(:machines, 1)]
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, x[k in K, t in 1:2], Bin)
    @constraint(model, cover[t in 1:2], sum(x[k, t] for k in K) >= 1)
    @constraint(model, knapsack[k in K], sum(x[k, t] for t in 1:2) <= 2)
    @objective(model, sense, cost * sum(x))
    decomp, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        cover[_] => master()
        knapsack[k] => subproblem(k)
    end
    return decomp
end

function test_time_limit_early_phase()
    @testset "[time limit] Phase 0 does not prove infeasibility" begin
        decomp = _expensive_cover_decomp(MOI.MIN_SENSE)
        output = run_col_gen(decomp, ColGenConfig(time_limit=0.0, silent=true))
        @test output.status == time_limit
    end

    @testset "[time limit] the root has no bound at first, $sense" for (sense, bound) in [
        (MOI.MIN_SENSE, -Inf), (MOI.MAX_SENSE, Inf)
    ]
        space = BranchCutPriceWorkspace(
            _expensive_cover_decomp(sense), BranchCutPriceConfig()
        )
        @test new_root(space).dual_bound == bound
    end

    # (name, phase, value of the artificial variables, proves infeasibility)
    for (name, phase, artificial, converged) in [
        ("Phase 0 with artificial variables", Phase0(), 1.0, false),
        ("Phase 1 with artificial variables", Phase1(), 1.0, true),
        ("Phase 1 without artificial variables", Phase1(), 0.0, false),
    ]
        @testset "[time limit] last phase: $name" begin
            ws = ColGenWorkspace(
                _expensive_cover_decomp(MOI.MIN_SENSE), ColGenConfig(silent=true)
            )
            # Phase 0 creates the artificial variables that Phase 1 reuses.
            setup_reformulation!(ws, Phase0())
            values = Dict(v => artificial for v in artificial_variables(ws))
            primal_sol = MasterPrimalSolution(PrimalMoiSolution(0.0, values))
            # No column was added: the phase converged, with a dual bound of 3.
            iteration = ColGenIterationOutput(
                3.0, 3.0, 0, nothing, nothing, false, primal_sol, false
            )
            output = new_phase_output(
                ColGenPhaseOutput, ws, true, phase, ExactStage(), iteration, 1, 3.0
            )
            @test output.colgen_converged == converged
            # The bound of Phase 1 is one on the artificial variables.
            @test output.incumbent_dual_bound === (phase_id(phase) == 1 ? nothing : 3.0)
        end
    end
end

function test_time_limit_e2e()
    test_time_limit_early_phase()
    inst = parse_gap_file(get_gap_instance_path('A', 20, 100))

    @testset "[time limit] column generation stops with status time_limit" begin
        decomp = build_gap_decomp(inst)
        output = run_col_gen(
            decomp, ColGenConfig(time_limit=0.0, silent=true)
        )
        @test output.status == time_limit
    end

    @testset "[time limit] column generation without limit converges" begin
        decomp = build_gap_decomp(inst)
        output = run_col_gen(decomp, ColGenConfig(silent=true))
        @test output.status == optimal
    end

    @testset "[time limit] branch-and-price with an expired limit" begin
        bcp_ws = BranchCutPriceWorkspace(
            build_gap_decomp(inst),
            BranchCutPriceConfig(time_limit=0.0)
        )
        output = run_branch_and_price(bcp_ws)
        @test output.status == Vertigo.TIME_LIMIT
        @test isnothing(output.incumbent)
    end

    @testset "[time limit] branch-and-price stops near the limit" begin
        limit = 3.0
        bcp_ws = BranchCutPriceWorkspace(
            build_gap_decomp(inst),
            BranchCutPriceConfig(
                colgen=ColGenConfig(smoothing_alpha=0.5, silent=true),
                node_limit=1_000_000, time_limit=limit
            )
        )
        elapsed = @elapsed output = run_branch_and_price(bcp_ws)
        @test output.status in (Vertigo.TIME_LIMIT, Vertigo.OPTIMAL)
        @test elapsed < limit + 10.0
        @test output.best_dual_bound <= 1158 + 1e-4
    end
end
