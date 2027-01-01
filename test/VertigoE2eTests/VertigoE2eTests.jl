# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

module VertigoE2eTests

using Test
using Random
using JuMP
using HiGHS
using CVRPSEP_jll
using MathOptInterface
using ZipFile
const MOI = MathOptInterface

using Vertigo
# Not exported, unlike the names of the tutorials.
using Vertigo: PricingSubproblemId, DWReformulation, DWReformulationBuilder,
    add_subproblem!, add_sp_variable!, add_coupling_coefficient!,
    add_setup_variable!, add_mapping!, add_pure_master_variable!,
    add_pure_master_coupling!, add_coupling_constraint!, build, TaggedCI,
    with_typed_ci, ColumnPool, ColGenWorkspace, ColGenLoggerWorkspace,
    run_col_gen, run_column_generation, optimal, master_infeasible,
    subproblem_infeasible, iteration_limit, ip_pruned, time_limit,
    master_unbounded, weak_dual_bound, subproblem_variables,
    has_setup_variable, solution_value, column_original_cost, master_model,
    sp_models, set_models!, BPEvaluator, BranchCutPriceWorkspace,
    run_branch_and_price
using Vertigo.Branching: MultiPhaseStrongBranching, CGProbePhase

include("gap_decomposition.jl")

# ────────────────────────────────────────────────────────────────────────────────────────
# Column generation e2e tests
# ────────────────────────────────────────────────────────────────────────────────────────

include("test_column_generation_e2e.jl")

# ────────────────────────────────────────────────────────────────────────────────────────
# Branch-and-price e2e tests
# ────────────────────────────────────────────────────────────────────────────────────────

include("test_branch_and_price_e2e.jl")

# ────────────────────────────────────────────────────────────────────────────────────────
# DML e2e tests
# ────────────────────────────────────────────────────────────────────────────────────────

include("test_dml_e2e.jl")

# ────────────────────────────────────────────────────────────────────────────────────────
# Branch-cut-price with cuts e2e tests
# ────────────────────────────────────────────────────────────────────────────────────────

include("test_cut_col_gen_e2e.jl")

# ────────────────────────────────────────────────────────────────────────────────────────
# Time limit e2e tests
# ────────────────────────────────────────────────────────────────────────────────────────

include("test_time_limit_e2e.jl")
include("test_artificial_vars_e2e.jl")
include("test_dual_bound_e2e.jl")
include("test_rmp_heuristic_e2e.jl")
include("test_pricing_optimization_e2e.jl")
include("test_output_interface_e2e.jl")
include("test_setup_variable_e2e.jl")
include("test_knapsack_pricer_e2e.jl")
include("test_oracle_pricer_e2e.jl")
include("test_non_robust_cuts_e2e.jl")
include("test_cvrpsep_e2e.jl")
include("test_subgradient_e2e.jl")
include("test_lot_sizing_e2e.jl")

# ────────────────────────────────────────────────────────────────────────────────────────
# ────────────────────────────────────────────────────────────────────────────────────────
# MOI optimizer e2e tests
# ────────────────────────────────────────────────────────────────────────────────────────

include("test_optimizer_e2e.jl")
include("test_pure_master_branching_e2e.jl")
include("test_non_incremental_solver_e2e.jl")
include("test_integer_objective_e2e.jl")
include("test_badly_scaled_master_e2e.jl")
include("test_optimality_tolerance_e2e.jl")
include("test_weak_pricing_bound_e2e.jl")

# ────────────────────────────────────────────────────────────────────────────────────────
# Entry point
# ────────────────────────────────────────────────────────────────────────────────────────

function run()
    test_column_generation_e2e()
    test_bp_gap_a_instances()
    test_dml_e2e()
    test_cut_col_gen_e2e()
    test_time_limit_e2e()
    test_dual_bound_e2e()
    test_rmp_heuristic_e2e()
    test_artificial_vars_e2e()
    test_pricing_optimization_e2e()
    test_output_interface_e2e()
    test_setup_variable_e2e()
    test_knapsack_pricer_e2e()
    test_oracle_pricer_e2e()
    test_non_robust_cuts_e2e()
    test_cvrpsep_e2e()
    test_subgradient_e2e()
    test_lot_sizing_e2e()
    test_optimizer_e2e()
    test_pure_master_branching_e2e()
    test_non_incremental_solver_e2e()
    test_integer_objective_e2e()
    test_badly_scaled_master_e2e()
    test_optimality_tolerance_e2e()
    test_weak_pricing_bound_e2e()
    test_weak_pricing_bound_column_generation()
    test_badly_scaled_feasible_e2e()
end

end # module VertigoE2eTests
