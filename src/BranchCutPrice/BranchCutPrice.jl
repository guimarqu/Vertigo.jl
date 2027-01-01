# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

module BranchCutPrice

using MathOptInterface
const MOI = MathOptInterface

using DataStructures: OrderedDict
using Printf
using ..Reformulation
using ..ColGen
using ..TreeSearch
using ..MathOptState
using ..Branching
using ..Pricers: is_priced_by_function
using ..Branching: bp_decomp, bp_pool, bp_branching_constraints,
    bp_relaxed_branching_constraints,
    bp_ip_incumbent, bp_ip_primal_bound,
    bp_set_ip_primal_bound!, bp_set_ip_incumbent!,
    bp_master_model, bp_robust_cuts, bp_non_robust_cuts,
    build_branching_terms, most_fractional_original_variable, capture_basis, restore_basis!

include("cut_statistics.jl")
include("bp_output.jl")
include("branching.jl")
include("cut_family.jl")
include("cut_col_gen.jl")
include("config.jl")
include("space.jl")
include("cut_separation.jl")
include("evaluator.jl")
include("rmp_heuristic.jl")
include("external_solution.jl")
include("dot_logger.jl")

export BPEvaluator, BPOutput
export BPStatus, OPTIMAL, INFEASIBLE, NODE_LIMIT, TIME_LIMIT, UNBOUNDED,
    BRANCHING_INCOMPLETE, WEAK_DUAL_BOUND, SEARCH_INCOMPLETE
export BranchCutPriceConfig, BranchCutPriceWorkspace, CutFamily, CutStatistics
export run_branch_and_price
export BPDotLoggerContext

end # module BranchCutPrice
