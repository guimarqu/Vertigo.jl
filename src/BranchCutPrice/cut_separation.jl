# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    _build_cut_saf(decomp, pool, master, cut)

Build a `MOI.ScalarAffineFunction` for a robust cut over the
columns currently in `pool` and the pure master variables. Each
column's coefficient is the inner product of the cut's
original-variable coefficients with the column's subproblem
solution. A pure master variable keeps its coefficient in the cut.
"""
function _build_cut_saf(decomp, pool, master, cut)
    terms = MOI.ScalarAffineTerm{Float64}[]
    for (col_var, rec) in columns(pool)
        MOI.is_valid(master, col_var) || continue
        coeff = _cut_column_coefficient(decomp, cut.coefficients, rec)
        if !iszero(coeff)
            push!(terms, MOI.ScalarAffineTerm(coeff, col_var))
        end
    end
    for (orig_var, y) in mapped_pure_master_variables(decomp)
        coeff = get(cut.coefficients, orig_var, 0.0)
        if !iszero(coeff)
            push!(terms, MOI.ScalarAffineTerm(coeff, y.id))
        end
    end
    return MOI.ScalarAffineFunction(terms, 0.0)
end

function _cut_column_coefficient(decomp, cut_coefficients, rec)
    coeff = 0.0
    for (sp_var, val) in column_nonzero_entries(rec)
        orig_var = mapped_original_var(decomp, column_sp_id(rec), sp_var)
        if !isnothing(orig_var)
            coeff += get(cut_coefficients, orig_var, 0.0) * val
        end
    end
    return coeff
end

"""
    _add_robust_cut!(space, separated_cut)

Add a single separated robust cut to the master model and register
it in the CG context.
"""
function _add_robust_cut!(space::BranchCutPriceWorkspace, cut::SeparatedCut)
    ws = space.ws
    saf = _build_cut_saf(
        bp_decomp(ws), bp_pool(ws), space.backend, cut
    )
    ci = MOI.add_constraint(space.backend, saf, cut.set)
    tagged = TaggedCI(ci)
    active_cut = ColGen.ActiveRobustCut(tagged, cut.coefficients)
    push!(space.global_cuts, active_cut)
    push!(bp_robust_cuts(ws), active_cut)
    return tagged
end

# Add a cut that leaves the master with the subtree of `node`. It comes after the
# branching constraint of the node, which stays the first cut of its diff.
function _add_subtree_cut!(space::BranchCutPriceWorkspace, node, cut::SeparatedCut)
    ws = space.ws
    saf = _build_cut_saf(bp_decomp(ws), bp_pool(ws), space.backend, cut)
    cut_id = MathOptState.next_id!(space.cut_tracker)
    local_cut = MathOptState.LocalCut(cut_id, saf.terms, cut.set)
    addition = MathOptState.AddLocalCutChange(local_cut)
    MathOptState.apply_change!(space.backend, addition, space.cut_helper)
    _, forward_diff = node.local_forward_diff
    _, backward_diff = node.local_backward_diff
    push!(forward_diff.add_cuts, addition)
    push!(backward_diff.remove_cuts, MathOptState.RemoveLocalCutChange(local_cut))
    space.subtree_cut_coefficients[cut_id] = cut.coefficients
    space.pool_size_at_local_cut_creation[cut_id] = nb_columns(bp_pool(ws))
    row = space.cut_helper.active_cuts[cut_id]
    push!(bp_robust_cuts(ws), ColGen.ActiveRobustCut(row, cut.coefficients))
    return row
end

# The master LP solution in the original variables, those of the master included:
# what a separator and a primal heuristic receive.
function _original_values(
    space::BranchCutPriceWorkspace, primal_values::Dict{MOI.VariableIndex,Float64}
)
    decomp = bp_decomp(space.ws)
    x = project_to_original(
        decomp, bp_pool(space.ws), var -> get(primal_values, var, 0.0)
    )
    for (orig_var, y) in mapped_pure_master_variables(decomp)
        x[orig_var] = get(primal_values, y.id, 0.0)
    end
    return x
end

# Dropping the term of an unknown variable would make the cut invalid.
function _check_cut_variables(decomp, cut)
    for (orig_var, coefficient) in cut.coefficients
        if !iszero(coefficient) && isnothing(mapped_subproblem_var(decomp, orig_var)) &&
                isnothing(mapped_pure_master_var(decomp, orig_var))
            throw(ArgumentError(
                "A cut contains $orig_var, which is not a variable of the decomposition."
            ))
        end
    end
    return
end

const CUT_VIOLATION_TOL = 1e-6

# Distance from the point to the cut, which does not depend on the scale of the
# cut. Without coefficients there is no norm to divide by: `0 >= 1` is violated
# by 1.
function _cut_violation(cut::SeparatedCut, original_values)
    activity = 0.0
    squared_norm = 0.0
    for (orig_var, coefficient) in cut.coefficients
        activity += coefficient * get(original_values, orig_var, 0.0)
        squared_norm += coefficient^2
    end
    violation = MOI.Utilities.distance_to_set(activity, cut.set)
    return iszero(squared_norm) ? violation : violation / sqrt(squared_norm)
end

# TODO: compare with the cuts of the master. Until then, a cut returned again is
# only discarded because the master solution satisfies it.
_is_in_master(_space, _cut) = false

# The cuts to add to the master, the most violated first.
function _new_violated_cuts(space, cuts, x)
    new_cuts = filter(cuts) do cut
        _cut_violation(cut, x) > CUT_VIOLATION_TOL && !_is_in_master(space, cut)
    end
    return sort(new_cuts; by = cut -> _cut_violation(cut, x), rev = true)
end

"""
    _separate_and_add_cuts!(space, families, node, node_info) -> Vector{Int}

Solve the master LP, call the separators of `families` on its solution in the
original space, and add the violated cuts to the master. Returns the number of
cuts added by each family.
"""
function _separate_and_add_cuts!(space::BranchCutPriceWorkspace, families, node, node_info)
    # Column generation can stop right after adding columns to the master. The
    # last solution then has no value for them, and reading it throws a
    # BoundsError. HiGHS still reports OPTIMAL, so always solve again.
    ColGen.solve_master_lp!(space.backend)
    x = _original_values(space, get_primal_solution(space.backend))
    return Int[_separate_family!(space, family, x, node, node_info) for family in families]
end

function _separate_family!(space::BranchCutPriceWorkspace, family, x, node, node_info)
    start = time_ns()
    cuts = family.separator(x, node_info)
    separation_time = (time_ns() - start) / 1e9
    for cut in cuts
        _check_cut_variables(bp_decomp(space.ws), cut)
    end
    new_cuts = _new_violated_cuts(space, cuts, x)
    nb_cuts = min(length(new_cuts), family.max_cuts_per_round)
    for cut in new_cuts[1:nb_cuts]
        if family.scope == SUBTREE_SCOPE
            _add_subtree_cut!(space, node, cut)
        else
            _add_robust_cut!(space, cut)
        end
    end
    statistics = space.cut_statistics[family.name]
    statistics.calls += 1
    statistics.successful_calls += nb_cuts > 0
    statistics.cuts += nb_cuts
    statistics.discarded_cuts += length(cuts) - length(new_cuts)
    statistics.separation_time += separation_time
    return nb_cuts
end

_can_separate(cg_output) =
    _has_no_more_columns(cg_output.status) && !isnothing(cg_output.master_lp_primal_sol)

"""
    _run_cut_rounds!(space, cg_output, node, node_info) -> ColGenOutput

Alternate cut separation and column generation at a node, from the output of its
first column generation, and return the output of the last one. A round calls the
families of one level, and runs column generation if they found violated cuts.
"""
function _run_cut_rounds!(space::BranchCutPriceWorkspace, cg_output, node, node_info)
    ctx = space.cutcolgen_ctx
    if ctx.max_rounds == 0
        return cg_output
    end
    families = space.cut_families
    family_levels = [_level_at_node(family, node_info) for family in families]
    calls_left = [family.max_rounds for family in families]
    level = _first_level(_available_levels(family_levels, calls_left))
    nb_rounds = 0
    while !isnothing(level) && nb_rounds < ctx.max_rounds && _can_separate(cg_output)
        called = findall(i -> family_levels[i] == level && calls_left[i] > 0, eachindex(calls_left))
        cuts_by_family = _separate_and_add_cuts!(space, families[called], node, node_info)
        nb_cuts = sum(cuts_by_family)
        calls_left[called] .-= 1
        nb_rounds += 1

        is_useful = false
        if nb_cuts > 0
            previous_lp = _master_lp_obj(cg_output)
            cg_output = _run_node_column_generation!(space)
            lp = _master_lp_obj(cg_output)
            is_useful = _is_useful_round(ctx, nb_cuts, previous_lp, lp)
            if node_info.depth == 0 && isfinite(lp)
                for family in families[called[cuts_by_family .> 0]]
                    space.cut_statistics[family.name].root_bound_gain += abs(lp - previous_lp)
                end
            end
        end
        level = _next_level(level, _available_levels(family_levels, calls_left), is_useful)
    end
    for (family, calls) in zip(families, calls_left)
        space.cut_statistics[family.name].nodes += calls < family.max_rounds
    end
    return cg_output
end
