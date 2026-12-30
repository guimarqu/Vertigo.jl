# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: compute_dual_bound, MasterDualSolution, DualMoiSolution, Phase1
using Vertigo.Reformulation: TaggedCI, VI_EQ, VI_GEQ, VI_LEQ, pure_master_coupling_coefficients,
    integer_pure_master_variables

# `y ≥ 2` has no upper bound, so the master has no `y ≤ ub` constraint and
# no dual for it. With every `assign` dual at 0.5, the reduced cost of `y`
# is 1.5, which is also the dual of `y ≥ 2`. The Lagrangian bound is
# 3 × 0.5 + 1.5 × 2 = 4.5: the subproblems add nothing, their bounds and
# convexity duals being zero.
function test_colgen_dual_bound_pure_master_without_upper_bound()
    @testset "[dual_bounds] pure master variable without an upper bound" begin
        decomp = build_pure_master_y_decomp(y -> set_lower_bound(y, 2))
        y_var = only(pure_master_variables(decomp))
        duals = Dict{TaggedCI,Float64}(
            entry.constraint_id => 0.5
            for entry in pure_master_coupling_coefficients(decomp, y_var)
        )
        duals[TaggedCI(y_var.id.value, VI_GEQ)] = 1.5
        # Dual objective: 0.5 × 1 for each of the three `assign`, plus 1.5 × 2.
        dual_sol = MasterDualSolution(DualMoiSolution(4.5, duals), TaggedCI[])
        ws = ColGenWorkspace(decomp, ColGenConfig())
        sps_db = Dict(sp_id => 0.0 for sp_id in subproblem_ids(decomp))

        dual_bound = compute_dual_bound(ws, Phase2(), sps_db, dual_sol)

        @test dual_bound ≈ 4.5 atol=1e-10
    end
end

# `y == 2` is a single constraint. With every `assign` dual at 0.5, the reduced
# cost of `y` is 1.5, which is also the dual of `y == 2`. The Lagrangian bound
# is 3 × 0.5 + 1.5 × 2 = 4.5, as without the fixing: the dual of `y == 2` is
# in the dual objective and must not be counted again with the reduced cost.
function test_colgen_dual_bound_fixed_pure_master()
    @testset "[dual_bounds] fixed pure master variable" begin
        decomp = build_pure_master_y_decomp(y -> fix(y, 2))
        y_var = only(pure_master_variables(decomp))
        duals = Dict{TaggedCI,Float64}(
            entry.constraint_id => 0.5
            for entry in pure_master_coupling_coefficients(decomp, y_var)
        )
        duals[TaggedCI(y_var.id.value, VI_EQ)] = 1.5
        # Dual objective: 0.5 × 1 for each of the three `assign`, plus 1.5 × 2.
        dual_sol = MasterDualSolution(DualMoiSolution(4.5, duals), TaggedCI[])
        ws = ColGenWorkspace(decomp, ColGenConfig())
        sps_db = Dict(sp_id => 0.0 for sp_id in subproblem_ids(decomp))

        dual_bound = compute_dual_bound(ws, Phase2(), sps_db, dual_sol)

        @test dual_bound ≈ 4.5 atol=1e-10
    end
end

# `2 ≤ y ≤ 7` costs 3, but nothing in Phase 1. With every `assign` dual at 0.5,
# its reduced cost is then -1.5, which is also the dual of `y ≤ 7`. The
# Lagrangian bound is 3 × 0.5 - 1.5 × 7 = -9.
function test_colgen_dual_bound_pure_master_phase1()
    @testset "[dual_bounds] pure master variable has no cost in Phase 1" begin
        decomp = build_pure_master_y_decomp(
            y -> (set_lower_bound(y, 2); set_upper_bound(y, 7))
        )
        y_var = only(pure_master_variables(decomp))
        duals = Dict{TaggedCI,Float64}(
            entry.constraint_id => 0.5
            for entry in pure_master_coupling_coefficients(decomp, y_var)
        )
        duals[TaggedCI(y_var.id.value, VI_LEQ)] = -1.5
        # Dual objective: 0.5 × 1 for each of the three `assign`, minus 1.5 × 7.
        dual_sol = MasterDualSolution(DualMoiSolution(-9.0, duals), TaggedCI[])
        ws = ColGenWorkspace(decomp, ColGenConfig())
        sps_db = Dict(sp_id => 0.0 for sp_id in subproblem_ids(decomp))

        dual_bound = compute_dual_bound(ws, Phase1(), sps_db, dual_sol)

        @test dual_bound ≈ -9.0 atol=1e-10
    end
end

# The solver can return a tiny dual on a row without a bound.
function test_colgen_dual_cost_relaxed_row()
    @testset "[dual_bounds] a relaxed row does not count in the dual cost" begin
        model = MOI.Utilities.Model{Float64}()
        x = MOI.add_variable(model)
        row = MOI.add_constraint(model, 1.0 * x, MOI.GreaterThan(3.0))
        relaxed_row = MOI.add_constraint(model, 1.0 * x, MOI.LessThan(Inf))
        objective = 1.0 * x
        MOI.set(model, MOI.ObjectiveFunction{typeof(objective)}(), objective)
        duals = Dict(TaggedCI(row) => 2.0, TaggedCI(relaxed_row) => -1e-9)

        # 2 × 3, from the first row alone.
        cost = Vertigo.ColGen._recompute_cost(DualMoiSolution(0.0, duals), model)
        @test cost ≈ 6.0 atol=1e-10
    end
end

function test_colgen_dual_bound_pure_master_in_cut()
    @testset "[dual_bounds] pure master variable in a robust cut" begin
        decomp = build_pure_master_y_decomp(
            y -> (set_lower_bound(y, 0); set_upper_bound(y, 7); set_integer(y))
        )
        orig_y, y_id = only(integer_pure_master_variables(decomp))
        ws = ColGenWorkspace(decomp, ColGenConfig())
        cut_row = MOI.add_constraint(
            master_model(decomp), 2.0 * y_id, MOI.LessThan(4.0)
        )
        push!(ws.robust_cuts,
            Vertigo.ColGen.ActiveRobustCut(
                TaggedCI(cut_row), Dict(orig_y => 2.0), [MOI.ScalarAffineTerm(2.0, y_id)]
            ))
        duals = Dict{TaggedCI,Float64}(
            row => 2.0 for (row, _) in coupling_constraints(decomp)
        )
        duals[TaggedCI(cut_row)] = -1.5
        # Dual objective: 2 × 1 for each of the three `assign`, minus 1.5 × 4.
        dual_sol = MasterDualSolution(DualMoiSolution(0.0, duals), TaggedCI[])
        sps_db = Dict(sp_id => 0.0 for sp_id in subproblem_ids(decomp))

        # The reduced cost of y is 3 - 3 × 2 + 2 × 1.5 = 0. Without the cut it
        # would be -3, and y at 7 would lower the bound by 21.
        @test compute_dual_bound(ws, Phase2(), sps_db, dual_sol) ≈ 0.0 atol=1e-10
    end
end

function test_colgen_dual_bound_branched_pure_master()
    @testset "[dual_bounds] pure master variable with an active branching constraint" begin
        decomp = build_pure_master_y_decomp(
            y -> (set_lower_bound(y, 0); set_upper_bound(y, 7); set_integer(y))
        )
        orig_y, y_id = only(integer_pure_master_variables(decomp))
        ws = ColGenWorkspace(decomp, ColGenConfig())
        branching_row = MOI.add_constraint(
            master_model(decomp), 1.0 * y_id, MOI.LessThan(2.0)
        )
        push!(ws.branching_constraints,
            Vertigo.ColGen.ActiveBranchingConstraint(TaggedCI(branching_row), orig_y))
        duals = Dict{TaggedCI,Float64}(
            row => 2.0 for (row, _) in coupling_constraints(decomp)
        )
        duals[TaggedCI(branching_row)] = -3.0
        # Dual objective: 2 × 1 for each of the three `assign`, minus 3 × 2.
        dual_sol = MasterDualSolution(DualMoiSolution(0.0, duals), TaggedCI[])
        sps_db = Dict(sp_id => 0.0 for sp_id in subproblem_ids(decomp))

        # The reduced cost of y is 3 - 3 × 2 + 3 = 0. Without the branching row
        # it would be -3, and y at 7 would lower the bound by 21.
        @test compute_dual_bound(ws, Phase2(), sps_db, dual_sol) ≈ 0.0 atol=1e-10
    end
end
