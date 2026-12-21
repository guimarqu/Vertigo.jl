# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# Status of a run whose last phase found no more columns, with a master LP
# solution of value `value`.
function _status_at_convergence(sense, value, dual_bound; integer_objective = false)
    ws = _integer_objective_workspace(sense; integer_objective)
    solution = MasterPrimalSolution(
        PrimalMoiSolution(value, Dict{MOI.VariableIndex,Float64}())
    )
    phase_output = Vertigo.ColGen.ColGenPhaseOutput(
        value, dual_bound, 1, false, true, true, false, false, solution, false
    )
    return Vertigo.ColGen.new_output(ColGenOutput, ws, phase_output).status
end

function test_weak_dual_bound()
    # In maximization, the dual bound is above the master LP value.
    for (name, sense, value, bound, expected) in [
        ("bounds that meet", MOI.MIN_SENSE, 2.0, 2.0, optimal),
        ("a weak bound", MOI.MIN_SENSE, 2.0, 1.0, weak_dual_bound),
        ("no bound", MOI.MIN_SENSE, 2.0, -Inf, weak_dual_bound),
        # The gap left by exact pricing within the tolerances of its solver.
        ("a gap of 4e-6", MOI.MIN_SENSE, 2.0, 2.0 - 4e-6, optimal),
        # Relative to the value, 1e-6 and 1e-3.
        ("a small relative gap", MOI.MIN_SENSE, 1.0e6, 1.0e6 - 1, optimal),
        ("a large relative gap", MOI.MIN_SENSE, 1.0e6, 1.0e6 - 1000, weak_dual_bound),
        ("bounds that meet, maximization", MOI.MAX_SENSE, 2.0, 2.0, optimal),
        ("a weak bound, maximization", MOI.MAX_SENSE, 2.0, 3.0, weak_dual_bound),
        ("no bound, maximization", MOI.MAX_SENSE, 2.0, Inf, weak_dual_bound),
    ]
        @testset "[weak_dual_bound] $name" begin
            @test _status_at_convergence(sense, value, bound) == expected
        end
    end

    # A run that stops without converging: `iteration_limit` only if pricing was
    # still finding columns.
    for (no_column_added, expected) in [(true, weak_dual_bound), (false, iteration_limit)]
        @testset "[weak_dual_bound] not converged, no_column_added = $no_column_added" begin
            ws = _integer_objective_workspace(MOI.MIN_SENSE)
            phase_output = Vertigo.ColGen.ColGenPhaseOutput(
                nothing, -Inf, 1, false, false, no_column_added, false, false, nothing, false
            )
            output = Vertigo.ColGen.new_output(ColGenOutput, ws, phase_output)
            @test output.status == expected
        end
    end

    # Rounded, 22.2 and 22.5 are both 23, and 21.8 is 22.
    @testset "[weak_dual_bound] rounded bounds that meet are not weak" begin
        status(bound) = _status_at_convergence(
            MOI.MIN_SENSE, 22.5, bound; integer_objective = true
        )
        @test status(22.2) == optimal
        @test status(21.8) == weak_dual_bound
    end
end
