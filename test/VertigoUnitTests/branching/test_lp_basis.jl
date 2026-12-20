# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.Branching: capture_basis, restore_basis!, run_branching_selection

# min 10w + x + 2y  s.t.  w + x + y >= 4,  x <= 3,  w, x, y >= 0.
# Optimum w = 0, x = 3, y = 1: x and y are basic, w and both rows are not.
# The cache and the bridges are those of a JuMP model.
function _solved_lp()
    lp = MOI.instantiate(
        HiGHS.Optimizer; with_cache_type=Float64, with_bridge_type=Float64
    )
    MOI.set(lp, MOI.Silent(), true)
    w, x, y = MOI.add_variables(lp, 3)
    for v in (w, x, y)
        MOI.add_constraint(lp, v, MOI.GreaterThan(0.0))
    end
    MOI.add_constraint(lp, 1.0 * w + 1.0 * x + 1.0 * y, MOI.GreaterThan(4.0))
    MOI.add_constraint(lp, 1.0 * x + 0.0, MOI.LessThan(3.0))
    objective = 10.0 * w + 1.0 * x + 2.0 * y
    MOI.set(lp, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(lp, MOI.ObjectiveFunction{typeof(objective)}(), objective)
    MOI.optimize!(lp)
    return lp, w, x, y
end

_same_basis(a, b) =
    a.column_status == b.column_status && a.row_status == b.row_status

function test_lp_basis_lost_and_restored()
    @testset "[lp_basis] restored after a binding row is deleted" begin
        lp, _w, x, _y = _solved_lp()
        basis = capture_basis(lp)
        # x <= 1 is binding: x = 1, y = 3.
        row = MOI.add_constraint(lp, 1.0 * x + 0.0, MOI.LessThan(1.0))
        MOI.optimize!(lp)
        MOI.delete(lp, row)
        @test isnothing(capture_basis(lp))

        @test restore_basis!(lp, basis)
        @test _same_basis(capture_basis(lp), basis)
        MOI.optimize!(lp)
        @test MOI.get(lp, MOI.TerminationStatus()) == MOI.OPTIMAL
        @test MOI.get(lp, MOI.ObjectiveValue()) ≈ 5.0 atol=1e-6
        @test MOI.get(lp, MOI.SimplexIterations()) == 0
    end
end

function test_lp_basis_after_column_changes()
    @testset "[lp_basis] follows indices when columns come and go" begin
        lp, w, _x, _y = _solved_lp()
        basis = capture_basis(lp)
        # Deleting the first column shifts x and y; the new one costs too much
        # to enter the basis.
        MOI.delete(lp, w)
        z = MOI.add_variable(lp)
        MOI.add_constraint(lp, z, MOI.GreaterThan(0.0))
        MOI.modify(
            lp, MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}(),
            MOI.ScalarCoefficientChange(z, 10.0)
        )

        @test restore_basis!(lp, basis)
        MOI.optimize!(lp)
        @test MOI.get(lp, MOI.TerminationStatus()) == MOI.OPTIMAL
        @test MOI.get(lp, MOI.ObjectiveValue()) ≈ 5.0 atol=1e-6
        @test MOI.get(lp, MOI.SimplexIterations()) == 0
    end
end

function test_lp_basis_incomplete()
    @testset "[lp_basis] refused when a basic column is deleted" begin
        lp, _w, _x, y = _solved_lp()
        basis = capture_basis(lp)
        MOI.delete(lp, y)
        @test !restore_basis!(lp, basis)
    end
end

function test_lp_basis_other_solver()
    @testset "[lp_basis] nothing to do with another solver" begin
        model = MOI.Utilities.Model{Float64}()
        @test isnothing(capture_basis(model))
        @test !restore_basis!(model, nothing)
    end
end

# Records the basis each probe starts from.
struct BasisRecorder{B} <: Vertigo.Branching.BranchingContext
    backend::B
    bases::Vector{Any}
end

function Vertigo.Branching.before_probe(
    recorder::BasisRecorder, _phase, _candidate, _direction::Symbol
)
    push!(recorder.bases, capture_basis(recorder.backend))
    return
end

function _space_at_fractional_root()
    space = BranchCutPriceWorkspace(
        build_gap_decomp(fractional_root_gap_instance()),
        BranchCutPriceConfig(node_limit=1)
    )
    cg_output = run_column_generation(space.ws)
    return space, cg_output
end

function test_lp_basis_of_probes()
    @testset "[lp_basis] every LP probe starts from the parent basis" begin
        space, cg_output = _space_at_fractional_root()
        parent_basis = capture_basis(space.backend)
        recorder = BasisRecorder(space.backend, [])
        node = (user_data = (cg_output = cg_output,),)

        run_branching_selection(
            recorder, space, node, [LPProbePhase()],
            PseudocostTracker{Any}(),
            Vertigo.ColGen.master_lp_primal_values(cg_output)
        )

        # Two candidates at least, two directions each.
        @test length(recorder.bases) >= 4
        @test all(b -> !isnothing(b) && _same_basis(b, parent_basis), recorder.bases)
    end
end

function test_lp_basis_after_rmp_heuristic()
    @testset "[lp_basis] the restricted master heuristic keeps the basis" begin
        space, cg_output = _space_at_fractional_root()
        basis = capture_basis(space.backend)
        Vertigo.BranchCutPrice.solve_restricted_master_ip!(space, cg_output, 60.0)
        after = capture_basis(space.backend)
        @test !isnothing(after)
        @test _same_basis(after, basis)
    end
end

function test_lp_basis()
    test_lp_basis_lost_and_restored()
    test_lp_basis_after_column_changes()
    test_lp_basis_incomplete()
    test_lp_basis_other_solver()
    test_lp_basis_of_probes()
    test_lp_basis_after_rmp_heuristic()
end
