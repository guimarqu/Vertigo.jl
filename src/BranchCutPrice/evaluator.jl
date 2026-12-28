# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    BPEvaluator <: TreeSearch.AbstractNodeEvaluator

Node evaluator for branch-and-price. Runs column generation at each
node and returns CUTOFF, FEASIBLE, or BRANCH.
"""
struct BPEvaluator <: TreeSearch.AbstractNodeEvaluator end

function _rebuild_branching_constraints!(space::BranchCutPriceWorkspace)
    bcs = bp_branching_constraints(space.ws)
    empty!(bcs)
    row_nb_columns = Dict{TaggedCI,Int}()
    for (cut_id, ci) in space.cut_helper.active_cuts
        if haskey(space.branching_cut_info, cut_id)
            ov = space.branching_cut_info[cut_id]
            push!(bcs, ColGen.ActiveBranchingConstraint(ci, ov))
            _add_missing_column_coefficients!(space, ci, ov, _nb_columns_in_row(space, cut_id, ci))
            row_nb_columns[ci] = nb_columns(bp_pool(space.ws))
        end
    end
    space.branching_row_nb_columns = row_nb_columns
    return
end

# A row that stayed in the master since the previous node has every column of
# that time. Any other row was just re-created with the columns that existed when
# its constraint was created. MOI never reuses the index of a deleted row, so an
# index already seen is still the same row.
function _nb_columns_in_row(space::BranchCutPriceWorkspace, cut_id, ci)
    at_creation = get(space.branching_cut_nb_columns, cut_id, 0)
    return get(space.branching_row_nb_columns, ci, at_creation)
end

# The columns generated in other nodes, while the row was not in the master, get
# their coefficient here: the pricing assumes it, and without it a column that
# breaks the constraint is allowed, so the pricing finds it again and it is
# refused as a duplicate.
function _add_missing_column_coefficients!(
    space::BranchCutPriceWorkspace, row, orig_var, nb_columns_in_row
)
    decomp = bp_decomp(space.ws)
    model = bp_master_model(space.ws)
    for (col_var, rec) in columns_after(bp_pool(space.ws), nb_columns_in_row)
        coeff = compute_branching_column_coefficient(
            decomp, orig_var, column_sp_id(rec), rec.solution
        )
        if !iszero(coeff)
            with_typed_ci(row) do ci
                MOI.modify(model, ci, MOI.ScalarCoefficientChange(col_var, coeff))
            end
        end
    end
    return
end

# Make the robust cuts of column generation those of the current node: the global
# ones, and the subtree cuts that are in the master.
function _update_subtree_cuts!(space::BranchCutPriceWorkspace)
    robust_cuts = bp_robust_cuts(space.ws)
    filter!(robust_cuts) do cut
        with_typed_ci(ci -> MOI.is_valid(space.backend, ci), cut.constraint_index)
    end
    known_rows = Set(cut.constraint_index for cut in robust_cuts)
    for (cut_id, row) in space.cut_helper.active_cuts
        is_subtree_cut = haskey(space.subtree_cut_coefficients, cut_id)
        if is_subtree_cut && !(row in known_rows)
            coefficients = space.subtree_cut_coefficients[cut_id]
            push!(robust_cuts, ColGen.ActiveRobustCut(row, coefficients))
            _update_cut_row!(space, row, coefficients)
        end
    end
    return
end

# As for a branching constraint, the columns generated while the cut was out of
# the master get their coefficient here.
function _update_cut_row!(space::BranchCutPriceWorkspace, row, coefficients)
    ws = space.ws
    set = with_typed_ci(ci -> MOI.get(space.backend, MOI.ConstraintSet(), ci), row)
    cut = SeparatedCut(coefficients, set)
    saf = _build_cut_saf(bp_decomp(ws), bp_pool(ws), space.backend, cut)
    with_typed_ci(row) do ci
        for term in saf.terms
            MOI.modify(
                space.backend, ci,
                MOI.ScalarCoefficientChange(term.variable, term.coefficient)
            )
        end
    end
    return
end

# Distance between a bound and the incumbent within which they are equal. The
# noise of a value grows with it, unless the bounds are rounded to integers.
function _objective_tol(space::BranchCutPriceWorkspace)
    if ColGen.has_rounded_bounds(space.ws)
        return space.tol
    end
    return space.tol * max(1.0, abs(space.incumbent.obj_value))
end

function _should_prune(space::BranchCutPriceWorkspace, db)::Bool
    isnothing(space.incumbent) && return false
    isnothing(db) && return false
    bound = ColGen.tightest_bound(space.ws, db)
    if is_minimization(space.ws)
        return bound >= space.incumbent.obj_value - _objective_tol(space)
    end
    return bound <= space.incumbent.obj_value + _objective_tol(space)
end

function _is_improving_incumbent(
    space::BranchCutPriceWorkspace, sol::ColGen.MasterIpPrimalSol
)::Bool
    isnothing(space.incumbent) && return true
    if is_minimization(space.ws)
        return sol.obj_value < space.incumbent.obj_value - space.tol
    end
    return sol.obj_value > space.incumbent.obj_value + space.tol
end

function _set_improving_incumbent!(space::BranchCutPriceWorkspace, sol)
    ColGen.check_integer_objective(space.ws, sol)
    space.incumbent = sol
    # A node that left the tree with its bound, or that the beam search dropped,
    # is not popped again: only the new incumbent can prune it.
    for bounds in (
        space.open_node_bounds, space.unbranchable_node_bounds, space.weak_node_bounds
    )
        filter!(node_bound -> !_should_prune(space, node_bound.second), bounds)
    end
    return
end

# Record a new integer solution found by column generation as the incumbent,
# and return whether it closes the node. Column generation can meet it before
# converging, so the node is closed only if its bound reaches the incumbent.
function _close_on_ip_incumbent!(space::BranchCutPriceWorkspace, node, ip_sol)
    closed = false
    if !isnothing(ip_sol) && ip_sol !== space.last_ip_incumbent
        space.last_ip_incumbent = ip_sol
        if _is_improving_incumbent(space, ip_sol)
            _set_improving_incumbent!(space, ip_sol)
            if _should_prune(space, node.dual_bound)
                delete!(space.open_node_bounds, node.id)
                _recompute_global_dual_bound!(space)
                closed = true
            end
        end
    end
    return closed
end

# The bound a node inherits from its parent stays valid: a column generation
# stopped early (time limit) can end with a weaker one.
function _tighter_bound(space::BranchCutPriceWorkspace, inherited, found)
    if !isfinite(inherited)
        return found
    end
    return is_minimization(space.ws) ? max(inherited, found) : min(inherited, found)
end

function _set_incumbent_bound!(space::BranchCutPriceWorkspace)
    bp_set_ip_primal_bound!(
        space.ws,
        isnothing(space.incumbent) ?
            nothing : space.incumbent.obj_value
    )
    return
end

# Whether column generation ended without a master solution, or hit a limit on
# one that gives nothing to branch on. Such a solution does not close the node
# either: a missing column could give a better one.
function _needs_more_columns(space::BranchCutPriceWorkspace, cg_output)
    if cg_output.status == ColGen.weak_dual_bound
        return isnothing(cg_output.master_lp_primal_sol)
    end
    if cg_output.status != ColGen.iteration_limit &&
       cg_output.status != ColGen.time_limit
        return false
    end
    if isnothing(cg_output.master_lp_primal_sol)
        return true
    end
    primal_values = ColGen.master_lp_primal_values(cg_output)
    uses_artificial_var = any(ColGen.artificial_variables(space.ws)) do art_var
        get(primal_values, art_var, 0.0) > space.tol
    end
    if uses_artificial_var
        return true
    end
    fractional_var, _ = most_fractional_original_variable(
        space.ws, primal_values; tol=space.tol
    )
    return isnothing(fractional_var)
end

# Whether another run would end as this one, which started with `nb_columns`: no
# time limit stopped it, and it found no column. It has neither solved the master
# nor proved it infeasible.
function _is_stuck(space::BranchCutPriceWorkspace, cg_output, nb_columns)
    return cg_output.status == ColGen.weak_dual_bound &&
        TreeSearch.ts_total_columns(space) == nb_columns
end

# Run column generation at the current node, and again as long as its limits
# leave the node with nothing to branch on.
function _run_node_column_generation!(space::BranchCutPriceWorkspace)
    ws = space.ws
    _set_incumbent_bound!(space)
    nb_columns = TreeSearch.ts_total_columns(space)
    cg_output = ColGen.run_column_generation(ws)

    # A run cut by its own time limit could stop at the same point every time.
    # Without that limit, only the deadline of the search can stop it.
    run_time_limit = ColGen.run_time_limit(ws)
    ColGen.set_run_time_limit!(ws, Inf)
    try
        is_out_of_time = false
        is_stuck = _is_stuck(space, cg_output, nb_columns)
        while !is_out_of_time && !is_stuck && _needs_more_columns(space, cg_output)
            nb_columns = TreeSearch.ts_total_columns(space)
            cg_output = ColGen.run_column_generation(ws)
            is_out_of_time = cg_output.status == ColGen.time_limit
            is_stuck = _is_stuck(space, cg_output, nb_columns)
        end
    finally
        ColGen.set_run_time_limit!(ws, run_time_limit)
    end
    return cg_output
end

# The current node, as the cut separator and the primal heuristic receive it.
function _node_info(space::BranchCutPriceWorkspace, depth)
    X = orig_var_type(bp_decomp(space.ws))
    branching = Pair{X,Union{MOI.LessThan{Float64},MOI.GreaterThan{Float64}}}[]
    # The ids increase with the depth.
    for (cut_id, row) in sort!(collect(space.cut_helper.active_cuts); by = first)
        if haskey(space.branching_cut_info, cut_id)
            set = with_typed_ci(
                ci -> MOI.get(space.backend, MOI.ConstraintSet(), ci), row
            )
            push!(branching, space.branching_cut_info[cut_id] => set)
        end
    end
    return NodeInfo{X}(depth, space.nodes_explored, branching)
end

function TreeSearch.evaluate!(
    ::BPEvaluator, space::BranchCutPriceWorkspace, node
)
    space.nodes_explored += 1

    _rebuild_branching_constraints!(space)
    _update_subtree_cuts!(space)

    node_info = _node_info(space, node.depth)

    cg_output = _run_node_column_generation!(space)
    cg_output = _run_cut_rounds!(space, cg_output, node, node_info)

    # Root LP value after valid inequality separation
    # (`nothing` if the root LP was infeasible or never solved).
    if space.nodes_explored == 1
        space.root_lp_value = cg_output.master_lp_obj
    end

    if isnothing(node.user_data)
        node.user_data = BPNodeData()
    end
    node.user_data.cg_output = cg_output
    on_node_evaluated(
        space.branching_strategy, space, node, cg_output
    )

    # The LP relaxation of a node is inside the one of the root: when the root
    # is bounded, every node is.
    if cg_output.status == ColGen.master_unbounded
        if !TreeSearch.is_root(node)
            error("The master LP of node $(node.id) is unbounded, but the one of the root is not.")
        end
        delete!(space.open_node_bounds, node.id)
        space.unbounded = true
        space.best_dual_bound = is_minimization(space.ws) ? -Inf : Inf
        return TreeSearch.CUTOFF
    end

    # Infeasible node
    if cg_output.status == ColGen.master_infeasible ||
       cg_output.status == ColGen.subproblem_infeasible ||
       cg_output.status == ColGen.ip_pruned
        delete!(space.open_node_bounds, node.id)
        _recompute_global_dual_bound!(space)
        return TreeSearch.CUTOFF
    end

    # Update node dual bound
    db = cg_output.incumbent_dual_bound
    if !isnothing(db)
        node.dual_bound = _tighter_bound(space, node.dual_bound, db)
    end

    # Prune by bound
    if _should_prune(space, node.dual_bound)
        delete!(space.open_node_bounds, node.id)
        _recompute_global_dual_bound!(space)
        return TreeSearch.CUTOFF
    end

    # The time of the search ran out inside column generation: the node is not
    # branched. Its bound stays among the open ones and the search stops.
    is_search_out_of_time =
        cg_output.status == ColGen.time_limit && _time_is_up(space)
    if is_search_out_of_time
        space.open_node_bounds[node.id] = node.dual_bound
        _recompute_global_dual_bound!(space)
        return TreeSearch.CUTOFF
    end

    # Column generation is stuck without a solution to branch on: the node may
    # be feasible, so it leaves the tree with its bound.
    if _needs_more_columns(space, cg_output)
        delete!(space.open_node_bounds, node.id)
        space.weak_node_bounds[node.id] = node.dual_bound
        _recompute_global_dual_bound!(space)
        return TreeSearch.CUTOFF
    end

    if _close_on_ip_incumbent!(space, node, cg_output.ip_incumbent)
        return TreeSearch.FEASIBLE
    end

    # The node stays open until it is branched, so the global dual bound
    # (read by the logger right after this call) accounts for it.
    space.open_node_bounds[node.id] = node.dual_bound
    _recompute_global_dual_bound!(space)

    # Before the restricted master heuristic, which can combine its columns.
    if !isnothing(space.primal_heuristic) && !_time_is_up(space)
        _run_primal_heuristic!(space, cg_output, node_info)
    end

    # Restricted master IP heuristic
    if _is_rmp_heuristic_due(space, time()) && !_time_is_up(space)
        _run_rmp_heuristic!(space, cg_output)
    end

    # A heuristic may have found an incumbent that prunes this node.
    if _should_prune(space, node.dual_bound)
        return TreeSearch.CUTOFF
    end

    return TreeSearch.BRANCH
end
