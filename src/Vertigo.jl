# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

module Vertigo

# ── Reformulation (decomposition types) ──────────────────────────────────────
include("Reformulation/Reformulation.jl")
using .Reformulation

# ── Column generation algorithm ───────────────────────────────────────────────
include("ColGen/ColGen.jl")
using .ColGen

# ── Pricers ───────────────────────────────────────────────────────────────────
include("Pricers/Pricers.jl")
using .Pricers

# ── MOI model state tracker ───────────────────────────────────────────────────
include("MathOptState/MathOptState.jl")
using .MathOptState

# ── General-purpose tree search ───────────────────────────────────────────────
include("TreeSearch/TreeSearch.jl")
using .TreeSearch

# ── Branching strategies ──────────────────────────────────────────────────────
include("Branching/Branching.jl")
using .Branching

# ── Branch-cut-price ──────────────────────────────────────────────────────────
include("BranchCutPrice/BranchCutPrice.jl")
using .BranchCutPrice

# ── Ready-made cut separators ─────────────────────────────────────────────────
include("Separators/Separators.jl")
using .Separators

# ── Decomposition Modeling Language ───────────────────────────────────────────
include("DML/DML.jl")
using .DML

# ── MOI optimizer ─────────────────────────────────────────────────────────────
include("MoiOptimizer/MoiOptimizer.jl")
# Not exported, like the optimizer of any solver: `Vertigo.Optimizer`.
using .MoiOptimizer: Optimizer

# ── Public API ────────────────────────────────────────────────────────────────
# Exported: the names the tutorials use. The rest of the API is declared public
# and reached as `Vertigo.x`.

# DML (Decomposition Modeling Language)
export @dantzig_wolfe
public dantzig_wolfe_decomposition
public dantzig_wolfe_subproblem, dantzig_wolfe_master, dantzig_wolfe_setup
export identical

# Decomposition builder
public PricingSubproblemId
public DWReformulation, DWReformulationBuilder
public add_subproblem!, add_sp_variable!, add_coupling_coefficient!
public add_setup_variable!
public add_mapping!, add_pure_master_variable!, add_pure_master_coupling!
public add_pure_master_mapping!
public add_coupling_constraint!, build

# MOI type wrappers
public TaggedCI, with_typed_ci

# Data structures
public ColumnPool

# Context and solver entry point
export ColGenConfig
public ColGenWorkspace, ColGenLoggerWorkspace
public run_col_gen, run_column_generation, ColGenOutput
public ColGenStatus, optimal, master_infeasible, subproblem_infeasible, iteration_limit, ip_pruned, time_limit, master_unbounded, weak_dual_bound
public WentgesSmoothing, NoStabilization

# Pricers
export set_pricer!, KnapsackPricer
export OracleAnswer
public OracleQuery

# Decomposition interface query functions
export subproblem_ids
public subproblem_variables, subproblem_fixed_cost, convexity_bounds
public subproblem_variable_is_integer
public has_setup_variable
public coupling_constraints, is_minimization, original_cost, coupling_coefficients
public pure_master_variables, pure_master_cost, pure_master_bounds
public nonzero_entries, solution_value, subproblem_id
export columns
public has_column, record_column!, columns_for_subproblem
export column_sp_id
public column_original_cost, pricing_objective_value
export column_nonzero_entries

# MOI model accessors on DWReformulation
public master_model, sp_model, sp_models, set_models!
public convexity_ub_ci, convexity_lb_ci
public has_convexity_ub, has_convexity_lb
public convexity_ub_pairs, convexity_lb_pairs

# Branch-and-price
public BPEvaluator, BPOutput, BPStatus
export BranchCutPriceConfig
public BranchCutPriceWorkspace
public run_branch_and_price
public TreeSearchLoggerContext

# Cut separation
export SeparatedCut, NonRobustCut, CutFamily
public non_robust_cut_coefficient, active_cuts
public pricer_reduced_cost, sparse_solution, column_repr_for_non_robust_cut

# Ready-made separators
export CVRPSEPSeparator
public CVRPSEPInequality
public ROUNDED_CAPACITY, FRAMED_CAPACITY, STRENGTHENED_COMB, MULTISTAR

# Node given to the cut separator and the primal heuristic
public NodeInfo

# In the output of branch-and-price
public CutStatistics

end # module Vertigo
