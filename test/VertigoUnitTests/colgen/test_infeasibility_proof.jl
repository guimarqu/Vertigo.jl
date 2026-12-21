# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: ColGenPhaseOutput, ColGenPhaseIterator, ColGenIterationOutput,
    new_phase_output, next_phase, ExactStage

# End of a phase that added no column, with an artificial variable at `artificial`.
function _end_of_phase(sense, phase, artificial, dual_bound)
    ws = _integer_objective_workspace(sense; integer_objective = false)
    Vertigo.ColGen.setup_reformulation!(ws, Phase0())
    s_pos, _ = first(values(ws.eq_art_vars))
    value = sense == MOI.MIN_SENSE ? artificial : -artificial
    output = ColGenIterationOutput(
        value, dual_bound, 0, nothing, nothing, false,
        MasterPrimalSolution(PrimalMoiSolution(value, Dict(s_pos => artificial))),
        false
    )
    return new_phase_output(
        ColGenPhaseOutput, ws, sense == MOI.MIN_SENSE, phase, ExactStage(),
        output, 1, dual_bound
    )
end

function test_infeasibility_proof()
    # The Phase 1 objective is the sum of the artificial variables, negated in
    # maximization: a bound on the far side of 0 proves that one is needed.
    for (name, sense, bound, proved) in [
        ("proved", MOI.MIN_SENSE, 0.4, true),
        ("a bound of 0", MOI.MIN_SENSE, 0.0, false),
        ("no bound", MOI.MIN_SENSE, -Inf, false),
        ("proved, maximization", MOI.MAX_SENSE, -0.4, true),
        ("a bound of 0, maximization", MOI.MAX_SENSE, 0.0, false),
    ]
        @testset "[infeasibility_proof] infeasibility in Phase 1: $name" begin
            output = _end_of_phase(sense, Phase1(), 0.5, bound)
            @test output.has_artificial_vars
            @test output.colgen_converged == proved
            @test next_phase(ColGenPhaseIterator(0), Phase1(), output) ===
                (proved ? nothing : Phase2())
        end
    end

    @testset "[infeasibility_proof] an infeasible master in Phase 2 proves nothing" begin
        ws = _integer_objective_workspace(MOI.MIN_SENSE)
        infeasible = ColGenIterationOutput(
            nothing, -Inf, 0, nothing, nothing, false, nothing, false
        )
        output = new_phase_output(
            ColGenPhaseOutput, ws, true, Phase2(), ExactStage(), infeasible, 1, -Inf
        )
        @test !output.colgen_converged
    end
end
