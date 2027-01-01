# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# ── Node data ────────────────────────────────────────────────────────────

"""
    BPNodeData

User data attached to each search node. Stores the column generation
output after evaluation, plus branching context set by `branch!`.
"""
mutable struct BPNodeData
    cg_output::Union{Nothing,ColGen.ColGenOutput}
    branching_var::Any
    parent_lp_obj::Union{Nothing,Float64}
    branching_direction::Union{Nothing,BranchingDirection}
    branching_frac::Union{Nothing,Float64}
end

BPNodeData() = BPNodeData(nothing, nothing, nothing, nothing, nothing)

# ── Branch-cut-price workspace ───────────────────────────────────────────

"""
    BranchCutPriceWorkspace <: TreeSearch.AbstractSearchSpace

Branch-and-price runtime state. Wraps the column generation workspace,
the MOI master backend, domain/cut tracking, branching metadata, and
the BCP knobs flattened from the originating
[`BranchCutPriceConfig`](@ref). It is the search space passed to
`TreeSearch.search`.

Construct it from a decomposition and a config — symmetric to
[`ColGen.ColGenWorkspace`](@ref):

```julia
ws = Vertigo.BranchCutPriceWorkspace(decomp, BranchCutPriceConfig(...))
output = Vertigo.run_branch_and_price(ws)
```
"""
mutable struct BranchCutPriceWorkspace{Ws,B,F,H} <: TreeSearch.AbstractSearchSpace
    ws::Ws
    backend::B
    domain_helper::MathOptState.DomainChangeTrackerHelper
    local_row_tracker::MathOptState.LocalRowTracker
    local_row_helper::MathOptState.LocalRowTrackerHelper
    branching_variables::Dict{Int,Any}
    id_counter::TreeSearch.NodeIdCounter
    incumbent::Union{Nothing,ColGen.MasterIpPrimalSol}
    last_ip_incumbent::Union{Nothing,ColGen.MasterIpPrimalSol}
    best_dual_bound::Float64
    open_node_bounds::Dict{Int,Float64}
    # Nodes whose projection is integral but whose columns are not: no
    # branching rule applies, so they leave the tree with their bound.
    unbranchable_node_bounds::Dict{Int,Float64}
    # Nodes with nothing left to branch on or to price, that their bound does
    # not close: they leave the tree with it.
    weak_node_bounds::Dict{Int,Float64}
    nodes_explored::Int
    root_lp_value::Union{Float64,Nothing}
    node_limit::Int
    max_relaxed_branching_rows::Int
    tol::Float64
    rmp_time_limit::Float64
    rmp_time_ratio::Float64
    rmp_min_time_limit::Float64
    rmp_heuristic::Bool
    rmp_frequency::Int
    rmp_min_interval::Float64
    rmp_node_limit::Union{Nothing,Int}
    next_rmp_node::Int     # first node count at which the heuristic runs again
    last_rmp_end::Float64  # `time()` at the end of its last run, or at the start
    time_limit::Float64
    deadline::Float64      # absolute `time()` of the end of the search
    cut_families::F
    cutcolgen_ctx::CutColGenContext
    cut_statistics::OrderedDict{Symbol,CutStatistics}
    branching_strategy::AbstractBranchingStrategy
    log_level::Int
    strategy::Any
    dot_file::Union{Nothing,String}
    primal_heuristic::H
    has_run::Bool
    unbounded::Bool  # the root has an unbounded master LP
end

"""
    BranchCutPriceWorkspace(decomp, config::BranchCutPriceConfig)

Build a `BranchCutPriceWorkspace` from a Dantzig–Wolfe decomposition
and a [`BranchCutPriceConfig`](@ref). Internally constructs a
`ColGenWorkspace` from `config.colgen` (optionally wrapped in a
`ColGenLoggerWorkspace` when `config.cg_log_level > 0`), wires the
branching logger context based on `config.log_level`, and registers
domain/cut trackers on the master. The columns of `config.initial_solution`
are added to the master, and it becomes the incumbent.

A decomposition serves a single workspace: an `ArgumentError` is thrown if
`decomp` already has one. Another one is thrown if a cut family has a `cut_type`
and a subproblem is not priced by a function.
"""
function BranchCutPriceWorkspace(decomp, config::BranchCutPriceConfig)
    cut_types = _declared_cut_types(config.cut_families)
    # Before the workspace claims the decomposition, which can then be corrected.
    _check_pricers(decomp, cut_types)
    inner = ColGen.ColGenWorkspace(decomp, config.colgen)
    for cut_type in cut_types
        ColGen.declare_cut_type!(inner, cut_type)
    end
    ColGen.deduce_integer_objective!(inner, config.colgen)
    cg_ws = config.cg_log_level > 0 ?
        ColGen.ColGenLoggerWorkspace(inner; log_level=config.cg_log_level) :
        inner

    branching_ctx = config.log_level > 0 ?
        BranchingLoggerContext(; log_level=config.log_level) :
        DefaultBranchingContext()
    effective_strategy = _branching_strategy_with_ctx(
        config.branching_strategy, branching_ctx
    )

    master = bp_master_model(cg_ws)
    tracker = MathOptState.DomainChangeTracker()
    domain_helper = MathOptState.transform_model!(tracker, master)
    local_row_tracker = MathOptState.LocalRowTracker()
    local_row_helper = MathOptState.transform_model!(local_row_tracker, master)

    space = BranchCutPriceWorkspace(
        cg_ws, master, domain_helper,
        local_row_tracker, local_row_helper,
        Dict{Int,Any}(),
        TreeSearch.NodeIdCounter(),
        nothing, nothing,
        is_minimization(cg_ws) ? -Inf : Inf,
        Dict{Int,Float64}(),
        Dict{Int,Float64}(),
        Dict{Int,Float64}(),
        0,
        nothing,
        config.node_limit,
        config.max_relaxed_branching_rows,
        config.tol,
        config.rmp_time_limit,
        config.rmp_time_ratio,
        config.rmp_min_time_limit,
        config.rmp_heuristic,
        config.rmp_frequency,
        config.rmp_min_interval,
        config.rmp_node_limit,
        1,
        time(),
        config.time_limit,
        Inf,
        config.cut_families,
        CutColGenContext(
            config.max_cut_rounds, config.min_cuts, config.min_gap_improvement
        ),
        OrderedDict{Symbol,CutStatistics}(
            family.name => CutStatistics() for family in config.cut_families
        ),
        effective_strategy,
        config.log_level,
        config.strategy,
        config.dot_file,
        config.primal_heuristic,
        false,
        false
    )
    if !isnothing(config.initial_solution)
        _add_external_solution!(space, config.initial_solution)
    end
    return space
end

# Default: leave the strategy as-is. Specialized below for strategies
# that hold a `BranchingContext`.
_branching_strategy_with_ctx(s::AbstractBranchingStrategy, _) = s

function _branching_strategy_with_ctx(
    s::MultiPhaseStrongBranching, ctx::BranchingContext
)
    return with_branching_ctx(s, ctx)
end

# ── TreeSearch interface ─────────────────────────────────────────────────

function TreeSearch.new_root(space::BranchCutPriceWorkspace)
    empty_fwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalRowChangeDiff()
    )
    empty_bwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalRowChangeDiff()
    )
    node = TreeSearch.root_node(
        space.id_counter,
        empty_fwd,
        empty_bwd,
        BPNodeData();
        dual_bound = is_minimization(space.ws) ? -Inf : Inf
    )
    space.open_node_bounds[node.id] = node.dual_bound
    return node
end

_time_is_up(space::BranchCutPriceWorkspace) = time() >= space.deadline

function TreeSearch.stop(space::BranchCutPriceWorkspace, _)
    return space.unbounded ||
        space.nodes_explored >= space.node_limit || _time_is_up(space)
end

function _is_proved_optimal(space::BranchCutPriceWorkspace)
    inc = space.incumbent
    return !isnothing(inc) &&
        abs(inc.obj_value - space.best_dual_bound) <= _objective_tol(space)
end

# Why a search that is not proven optimal has stopped.
function _stop_status(space::BranchCutPriceWorkspace)
    return _time_is_up(space) ? TIME_LIMIT : NODE_LIMIT
end

function TreeSearch.output(space::BranchCutPriceWorkspace)
    status = if space.unbounded
        UNBOUNDED
    elseif _is_proved_optimal(space)
        OPTIMAL
    elseif space.nodes_explored >= space.node_limit || _time_is_up(space)
        _stop_status(space)
    elseif !isempty(space.weak_node_bounds)
        WEAK_DUAL_BOUND
    elseif !isempty(space.unbranchable_node_bounds)
        BRANCHING_INCOMPLETE
    elseif isnothing(space.incumbent) && isempty(space.open_node_bounds)
        INFEASIBLE
    else
        SEARCH_INCOMPLETE
    end
    return BPOutput(
        status, space.incumbent,
        space.best_dual_bound, space.nodes_explored,
        space.root_lp_value, space.cut_statistics
    )
end

# Compute, from the whole pool, the terms of the branching rows that `node` needs
# and that the master does not have: it is the first time, or they were deleted.
# The rows of the master, relaxed or not, already have the coefficient of every
# column: `ColGen._insert_column!` gives it to them.
function _build_missing_rows!(space::BranchCutPriceWorkspace, node)
    while !isnothing(node)
        _, row_diff = node.local_forward_diff
        for change in row_diff.add_rows
            row = change.row
            if !MathOptState.has_row(space.local_row_helper, row.id)
                orig_var = space.branching_variables[row.id]
                terms = build_branching_terms(
                    bp_decomp(space.ws), bp_pool(space.ws), orig_var
                )
                copy!(row.terms, terms)
            end
        end
        node = node.parent
    end
    return
end

function TreeSearch.transition!(
    space::BranchCutPriceWorkspace, current, next
)
    fwd!, bwd! = MathOptState.make_transition_callbacks(
        space.backend, (space.domain_helper, space.local_row_helper)
    )
    _build_missing_rows!(space, next)
    TreeSearch.transition_to!(current, next, fwd!, bwd!)
    MathOptState.delete_oldest_relaxed_rows!(
        space.backend, space.local_row_helper, space.max_relaxed_branching_rows
    )
    return
end

function _recompute_global_dual_bound!(space::BranchCutPriceWorkspace)
    bounds = Iterators.flatten((
        values(space.open_node_bounds), values(space.unbranchable_node_bounds),
        values(space.weak_node_bounds)
    ))
    if isempty(bounds)
        # No node left: the incumbent is proved optimal, or, without one,
        # the problem is proved infeasible.
        space.best_dual_bound = if !isnothing(space.incumbent)
            space.incumbent.obj_value
        else
            is_minimization(space.ws) ? Inf : -Inf
        end
        return
    end
    # The nodes keep their raw bounds: the cut loop and the branching compare
    # them with master LP values.
    space.best_dual_bound = ColGen.tightest_bound(
        space.ws, is_minimization(space.ws) ? minimum(bounds) : maximum(bounds)
    )
    return
end

function TreeSearch.branch!(space::BranchCutPriceWorkspace, node)
    # Not the backend: pricing may have added columns since its last solve.
    primal_values = ColGen.master_lp_primal_values(node.user_data.cg_output)

    # The node leaves the open set: its children (if any) replace it.
    delete!(space.open_node_bounds, node.id)

    result = select_branching_variable(
        space.branching_strategy, space, node, primal_values
    )
    if result.status == all_integral
        master_sol = node.user_data.cg_output.master_lp_primal_sol
        if ColGen.is_master_integral(master_sol, space.ws)
            # The master solution is an integer one, and the node would be
            # pruned if its bound reached it.
            space.weak_node_bounds[node.id] = node.dual_bound
        else
            # The projection is integral but the columns are not: no
            # branching rule applies yet, and the node bound is not closed.
            space.unbranchable_node_bounds[node.id] = node.dual_bound
            _run_rmp_heuristic_at_unbranchable_node!(space, node.user_data.cg_output)
        end
    end
    if result.status == all_integral || result.status == node_infeasible
        _recompute_global_dual_bound!(space)
        return typeof(node)[]
    end
    orig_var = result.orig_var
    x_val = result.value

    parent_lp = if !isnothing(node.user_data) &&
                   !isnothing(node.user_data.cg_output)
        node.user_data.cg_output.master_lp_obj
    else
        nothing
    end
    branching_frac = x_val - floor(x_val)

    children, branched_variables = create_branching_children(
        space.id_counter, node, orig_var, x_val,
        node.dual_bound, space.local_row_tracker
    )
    for (row_id, ov) in branched_variables
        space.branching_variables[row_id] = ov
    end
    children[1].user_data.branching_var = orig_var
    children[1].user_data.parent_lp_obj = parent_lp
    children[1].user_data.branching_direction = branch_down
    children[1].user_data.branching_frac = branching_frac
    children[2].user_data.branching_var = orig_var
    children[2].user_data.parent_lp_obj = parent_lp
    children[2].user_data.branching_direction = branch_up
    children[2].user_data.branching_frac = branching_frac
    for child in children
        space.open_node_bounds[child.id] = child.dual_bound
    end
    _recompute_global_dual_bound!(space)
    return children
end

function TreeSearch.on_feasible_solution!(
    ::BranchCutPriceWorkspace, ::TreeSearch.SearchNode
)
    # Incumbent already updated in evaluate!
    return
end

# ── TreeSearch logger protocol ───────────────────────────────────────────

function TreeSearch.ts_incumbent_value(s::BranchCutPriceWorkspace)
    return isnothing(s.incumbent) ? nothing : s.incumbent.obj_value
end

function TreeSearch.ts_best_dual_bound(s::BranchCutPriceWorkspace)
    return s.best_dual_bound
end

function TreeSearch.ts_is_minimization(s::BranchCutPriceWorkspace)
    return is_minimization(s.ws)
end

function TreeSearch.ts_nodes_explored(s::BranchCutPriceWorkspace)
    return s.nodes_explored
end

function TreeSearch.ts_search_status_message(s::BranchCutPriceWorkspace)
    inc = s.incumbent
    if _is_proved_optimal(s)
        return "Optimal solution found."
    end
    if s.nodes_explored >= s.node_limit
        return "Node limit reached."
    end
    if !isempty(s.weak_node_bounds)
        return "Weak dual bound: nodes that it does not close remain."
    end
    if !isempty(s.unbranchable_node_bounds)
        return "Branching incomplete: unbranchable nodes remain."
    end
    return isnothing(inc) ? "No feasible solution found." :
        "Search complete."
end

function TreeSearch.ts_open_node_count(s::BranchCutPriceWorkspace)
    return length(s.open_node_bounds)
end

function TreeSearch.ts_total_columns(s::BranchCutPriceWorkspace)
    return length(bp_pool(s.ws).by_column_var)
end

function TreeSearch.ts_active_columns(s::BranchCutPriceWorkspace)
    pool = bp_pool(s.ws)
    master = s.backend
    count = 0
    for cv in keys(pool.by_column_var)
        if MOI.is_valid(master, cv)
            count += 1
        end
    end
    return count
end

function TreeSearch.ts_total_cuts(s::BranchCutPriceWorkspace)
    return sum(statistics.cuts for statistics in values(s.cut_statistics); init = 0)
end

function TreeSearch.ts_branching_description(
    s::BranchCutPriceWorkspace, node::TreeSearch.SearchNode
)
    TreeSearch.is_root(node) && return nothing
    _, row_diff = node.local_forward_diff
    isempty(row_diff.add_rows) && return nothing
    row = row_diff.add_rows[1].row
    orig_var = get(s.branching_variables, row.id, nothing)
    isnothing(orig_var) && return nothing
    if row.set isa MOI.LessThan
        rhs = row.set.upper
        return "$(orig_var) <= $(Int(rhs))"
    elseif row.set isa MOI.GreaterThan
        rhs = row.set.lower
        return "$(orig_var) >= $(Int(rhs))"
    end
    return nothing
end

# ── Entry point ──────────────────────────────────────────────────────────

# A search leaves its last branching constraints in the master, and its bounds
# and node count in the workspace: a second one would not start from the root.
function _claim_for_run!(ws::BranchCutPriceWorkspace)
    if ws.has_run
        throw(ArgumentError(
            "this workspace has already run a branch-and-price; " *
            "build the decomposition and the workspace again for each run"
        ))
    end
    ws.has_run = true
    return nothing
end

"""
    run_branch_and_price(ws::BranchCutPriceWorkspace) -> BPOutput

Run the branch-and-price algorithm described by `ws`.

A workspace serves a single run: an `ArgumentError` is thrown if `ws` has
already run.
"""
function run_branch_and_price(ws::BranchCutPriceWorkspace)
    _claim_for_run!(ws)
    ws.last_rmp_end = time()
    ws.deadline = time() + ws.time_limit
    ColGen.set_deadline!(ws.ws, ws.deadline)
    evaluator = BPEvaluator()
    if !isnothing(ws.dot_file)
        dot_ctx = BPDotLoggerContext(ws, evaluator, ws.dot_file)
        return TreeSearch.search(ws.strategy, dot_ctx)
    end
    if ws.log_level > 0
        ts_ctx = TreeSearch.TreeSearchLoggerContext(
            ws, evaluator, ws.log_level
        )
        return TreeSearch.search(ws.strategy, ts_ctx)
    end
    return TreeSearch.search(ws.strategy, ws, evaluator)
end
