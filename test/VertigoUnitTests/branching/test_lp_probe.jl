# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.Branching: _run_one_lp_direction, bp_master_model,
    probe_candidate, LPProbePhase, DefaultBranchingContext,
    bp_branching_constraints
using Vertigo.ColGen: solve_master_lp!

function test_lp_probe_feasible()
    @testset "[_run_one_lp_direction] returns LP objective" begin
        space = _space_with_missing_columns()
        solve_master_lp!(space.backend)
        primal = get_primal_solution(space.backend)
        candidate = first(find_fractional_variables(space.ws, primal; tol=1e-6))

        # The variable is binary, so this bound leaves the LP unchanged.
        result = _run_one_lp_direction(space, candidate, MOI.LessThan(1.0))

        @test !result.is_infeasible
        # Half the cost of each column: (3 + 3 + 10 + 5) / 2.
        @test result.lp_obj ≈ 10.5 atol=1e-6
        @test result.dual_bound ≈ 10.5 atol=1e-6
        @test isempty(bp_branching_constraints(space.ws))
    end
end

function test_lp_probe_infeasible()
    @testset "[_run_one_lp_direction] detects infeasible LP" begin
        space = _space_with_missing_columns()
        solve_master_lp!(space.backend)
        primal = get_primal_solution(space.backend)
        candidate = first(find_fractional_variables(space.ws, primal; tol=1e-6))

        # The only LP solution has the variable at 1/2.
        result = _run_one_lp_direction(space, candidate, MOI.LessThan(0.0))

        @test result.is_infeasible
        @test isnothing(result.lp_obj)
        @test isnothing(result.dual_bound)
        @test isempty(bp_branching_constraints(space.ws))
    end
end

function test_lp_probe_candidate_both_directions()
    @testset "[probe_candidate] LP probe leaves the master solvable" begin
        inst = fractional_root_gap_instance()
        space = BranchCutPriceWorkspace(
            build_gap_decomp(inst), BranchCutPriceConfig(node_limit=1)
        )
        run_column_generation(space.ws)
        backend = bp_master_model(space.ws)
        solve_master_lp!(backend)
        parent_lp = MOI.get(backend, MOI.ObjectiveValue())
        primal = get_primal_solution(backend)
        candidate = first(find_fractional_variables(space.ws, primal; tol=1e-6))

        result = probe_candidate(
            DefaultBranchingContext(), LPProbePhase(), space, candidate, parent_lp
        )

        # Each probe tightens a minimization LP, so neither can lower its value.
        @test !result.left.is_infeasible
        @test result.left.dual_bound >= parent_lp - 1e-6
        @test !result.right.is_infeasible
        @test result.right.dual_bound >= parent_lp - 1e-6
        @test isempty(bp_branching_constraints(space.ws))

        # The probes removed their constraints, so the parent LP comes back.
        MOI.optimize!(backend)
        @test MOI.get(backend, MOI.TerminationStatus()) == MOI.OPTIMAL
        @test MOI.get(backend, MOI.ObjectiveValue()) ≈ parent_lp atol=1e-6
    end
end

function test_lp_probe()
    test_lp_probe_feasible()
    test_lp_probe_infeasible()
    test_lp_probe_candidate_both_directions()
end
