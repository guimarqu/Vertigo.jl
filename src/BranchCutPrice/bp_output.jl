# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    BPStatus

Why a branch-and-price run ended.

- `OPTIMAL`: the incumbent's value matches the best dual bound.
- `INFEASIBLE`: the tree was fully explored without an incumbent.
- `NODE_LIMIT`: the node limit was reached first.
- `TIME_LIMIT`: the time limit was reached first.
- `BRANCHING_INCOMPLETE`: the search ended with nodes it could not branch:
  their projection onto the original variables is integral but their
  columns are not, and their bound is neither closed nor pruned by the
  incumbent. `best_dual_bound` covers them. A node or time limit takes
  precedence over it.
- `WEAK_DUAL_BOUND`: the search ended with nodes it could not close, although
  nothing is left to branch on or to price: their dual bound does not prove
  that no column is missing. The usual cause is a pricing function whose bound
  is below the value of its best solution.
- `SEARCH_INCOMPLETE`: the search strategy dropped nodes that could hold a
  better solution (beam search). `best_dual_bound` covers them. Every other
  status takes precedence over it.
- `UNBOUNDED`: the master LP of the root is unbounded, so is the LP relaxation
  of the model: the model is unbounded or infeasible. It takes precedence over
  every other status.
"""
@enum BPStatus begin
    OPTIMAL
    INFEASIBLE
    NODE_LIMIT
    TIME_LIMIT
    BRANCHING_INCOMPLETE
    WEAK_DUAL_BOUND
    SEARCH_INCOMPLETE
    UNBOUNDED
end

"""
    BPOutput

Result of a branch-and-price run.

# Fields
- `status::BPStatus`: Why the run ended; see [`BPStatus`](@ref).
- `incumbent`: Best integer-feasible solution found, or `nothing`.
- `best_dual_bound::Float64`: Best dual bound across all nodes.
- `nodes_explored::Int`: Total number of nodes evaluated.
- `root_lp_value::Union{Float64,Nothing}`: Master LP objective at the
  root node, or `nothing` if the root LP was infeasible or never solved.
- `cut_statistics::OrderedDict{Symbol,CutStatistics}`: The
  [`CutStatistics`](@ref) of each cut family, by name. The family of a
  `separator` given alone is named `:separator`.
"""
struct BPOutput
    status::BPStatus
    incumbent::Union{Nothing,ColGen.MasterIpPrimalSol}
    best_dual_bound::Float64
    nodes_explored::Int
    root_lp_value::Union{Float64,Nothing}
    cut_statistics::OrderedDict{Symbol,CutStatistics}
end

# ── Interface of an algorithm output, see `ColGenOutput` ─────────────────────

ColGen.best_integer_solution(output::BPOutput) = output.incumbent
ColGen.best_dual_bound(output::BPOutput) = output.best_dual_bound
ColGen.explored_node_count(output::BPOutput) = output.nodes_explored

function ColGen.moi_termination_status(output::BPOutput)
    status = output.status
    if status == OPTIMAL
        return MOI.OPTIMAL
    elseif status == INFEASIBLE
        return MOI.INFEASIBLE
    elseif status == NODE_LIMIT
        return MOI.NODE_LIMIT
    elseif status == TIME_LIMIT
        return MOI.TIME_LIMIT
    elseif status == UNBOUNDED
        return ColGen.unbounded_termination_status(output.incumbent)
    end
    # BRANCHING_INCOMPLETE, WEAK_DUAL_BOUND, SEARCH_INCOMPLETE: no MOI status
    # says that no branching rule applies, that a bound is too weak to close a
    # node, or that the strategy dropped nodes.
    return MOI.OTHER_LIMIT
end
