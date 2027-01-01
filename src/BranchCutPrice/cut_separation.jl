# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    _cut_column_terms(decomp, pool, master, coefficients)

Return the terms of a robust cut on the columns currently in `pool`.
Each column's coefficient is the inner product of the cut's
original-variable `coefficients` with the column's subproblem
solution.
"""
function _cut_column_terms(decomp, pool, master, coefficients)
    terms = MOI.ScalarAffineTerm{Float64}[]
    for (col_var, rec) in columns(pool)
        MOI.is_valid(master, col_var) || continue
        sp_id = column_sp_id(rec)
        coeff = 0.0
        for (sp_var, val) in column_nonzero_entries(rec)
            ov = mapped_original_var(decomp, sp_id, sp_var)
            ov === nothing && continue
            c = get(coefficients, ov, 0.0)
            if !iszero(c)
                coeff += c * val
            end
        end
        if !iszero(coeff)
            push!(terms, MOI.ScalarAffineTerm(coeff, col_var))
        end
    end
    return terms
end

# The terms of a robust cut on the pure master variables, which keep their
# coefficient in the cut.
function _cut_pure_master_terms(decomp, coefficients)
    return MOI.ScalarAffineTerm{Float64}[
        MOI.ScalarAffineTerm(coefficients[orig_var], y.id)
        for (orig_var, y) in mapped_pure_master_variables(decomp)
        if !iszero(get(coefficients, orig_var, 0.0))
    ]
end

"""
    _add_robust_cut!(space, separated_cut)

Add a single separated robust cut to the master model and register
it in the CG context.
"""
function _add_robust_cut!(space::BranchCutPriceWorkspace, cut::SeparatedCut)
    ws = space.ws
    decomp = bp_decomp(ws)
    column_terms = _cut_column_terms(
        decomp, bp_pool(ws), space.backend, cut.coefficients
    )
    pure_master_terms = _cut_pure_master_terms(decomp, cut.coefficients)
    saf = MOI.ScalarAffineFunction(vcat(column_terms, pure_master_terms), 0.0)
    ci = MOI.add_constraint(space.backend, saf, cut.set)
    tagged = TaggedCI(ci)
    push!(
        bp_robust_cuts(ws),
        ColGen.ActiveRobustCut(tagged, cut.coefficients, pure_master_terms)
    )
    return tagged
end

"""
    _add_non_robust_cut!(space, non_robust_cut)

Add a non-robust cut to the master model, with its coefficient in the columns of
the pool, and register it in the CG context.
"""
function _add_non_robust_cut!(space::BranchCutPriceWorkspace, cut::NonRobustCut{C}) where {C}
    ws = space.ws
    terms = MOI.ScalarAffineTerm{Float64}[]
    for views in cut_views_of_type(bp_pool(ws), C)
        _append_cut_terms!(terms, space.backend, cut.cut, views)
    end
    ci = MOI.add_constraint(space.backend, MOI.ScalarAffineFunction(terms, 0.0), cut.set)
    tagged = TaggedCI(ci)
    push!(bp_non_robust_cuts(ws)[C], ColGen.ActiveNonRobustCut(tagged, cut.cut))
    return tagged
end

# Called once per type of view, which is known inside.
function _append_cut_terms!(terms, master, cut, views)
    for (col_var, view) in views
        if MOI.is_valid(master, col_var)
            coeff = non_robust_cut_coefficient(cut, view)
            if !iszero(coeff)
                push!(terms, MOI.ScalarAffineTerm{Float64}(coeff, col_var))
            end
        end
    end
    return nothing
end

_add_cut!(space, cut::SeparatedCut) = _add_robust_cut!(space, cut)
_add_cut!(space, cut::NonRobustCut) = _add_non_robust_cut!(space, cut)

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

_check_cut(space, cut::SeparatedCut) = _check_cut_variables(bp_decomp(space.ws), cut)

# The columns already generated have no view for a type that was not declared.
function _check_cut(space, ::NonRobustCut{C}) where {C}
    if !haskey(bp_non_robust_cuts(space.ws), C)
        throw(ArgumentError(
            "A separator returned a non-robust cut of type $C, which no cut family " *
            "declares: pass `cut_type = $C` to `CutFamily`."
        ))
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
    return _normalized_violation(activity, squared_norm, cut.set)
end

function _normalized_violation(activity, squared_norm, set)
    violation = MOI.Utilities.distance_to_set(activity, set)
    return iszero(squared_norm) ? violation : violation / sqrt(squared_norm)
end

# What the violation of a cut is measured on: the master LP solution in the
# original variables, and the value of each column that has one.
struct SeparatedPoint{V}
    original_values::V
    column_values::Vector{Tuple{MOI.VariableIndex,Float64}}
end

function _separated_point(space, primal_values)
    column_values = [
        (col_var, primal_values[col_var])
        for (col_var, _) in columns(bp_pool(space.ws)) if haskey(primal_values, col_var)
    ]
    return SeparatedPoint(_original_values(space, primal_values), column_values)
end

_violation(_space, cut::SeparatedCut, point) = _cut_violation(cut, point.original_values)

# The norm is over the columns used: the coefficients in the others do not say how
# far the solution is, and change as columns are generated.
function _violation(space, cut::NonRobustCut{C}, point) where {C}
    activity = 0.0
    squared_norm = 0.0
    for views in cut_views_of_type(bp_pool(space.ws), C)
        part = _activity_and_squared_norm(cut.cut, views, point.column_values)
        activity += first(part)
        squared_norm += last(part)
    end
    return _normalized_violation(activity, squared_norm, cut.set)
end

# Called once per type of view, which is known inside.
function _activity_and_squared_norm(cut, views, column_values)
    activity = 0.0
    squared_norm = 0.0
    for (col_var, value) in column_values
        if haskey(views, col_var)
            coeff = non_robust_cut_coefficient(cut, views[col_var])
            activity += coeff * value
            squared_norm += coeff^2
        end
    end
    return activity, squared_norm
end

# TODO: compare with the cuts of the master. Until then, a cut returned again is
# only discarded because the master solution satisfies it.
_is_in_master(_space, _cut) = false

# The cuts to add to the master, the most violated first.
function _new_violated_cuts(space, cuts, point)
    violations = [_violation(space, cut, point) for cut in cuts]
    kept = [
        i for i in eachindex(cuts)
        if violations[i] > CUT_VIOLATION_TOL && !_is_in_master(space, cuts[i])
    ]
    return cuts[sort(kept; by = i -> violations[i], rev = true)]
end

"""
    _separate_and_add_cuts!(space, families, node_info) -> Vector{Int}

Solve the master LP, call the separators of `families` on its solution in the
original space, and add the violated cuts to the master. Returns the number of
cuts added by each family.
"""
function _separate_and_add_cuts!(space::BranchCutPriceWorkspace, families, node_info)
    # Column generation can stop right after adding columns to the master. The
    # last solution then has no value for them, and reading it throws a
    # BoundsError. HiGHS still reports OPTIMAL, so always solve again.
    ColGen.solve_master_lp!(space.backend)
    point = _separated_point(space, get_primal_solution(space.backend))
    return Int[_separate_family!(space, family, point, node_info) for family in families]
end

function _separate_family!(space::BranchCutPriceWorkspace, family, point, node_info)
    start = time_ns()
    cuts = family.separator(point.original_values, node_info)
    separation_time = (time_ns() - start) / 1e9
    for cut in cuts
        _check_cut(space, cut)
    end
    new_cuts = _new_violated_cuts(space, cuts, point)
    nb_cuts = min(length(new_cuts), family.max_cuts_per_round)
    for cut in new_cuts[1:nb_cuts]
        _add_cut!(space, cut)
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
    _run_cut_rounds!(space, cg_output, node_info) -> ColGenOutput

Alternate cut separation and column generation at a node, from the output of its
first column generation, and return the output of the last one. A round calls the
families of one level, and runs column generation if they found violated cuts.
"""
function _run_cut_rounds!(space::BranchCutPriceWorkspace, cg_output, node_info)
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
        cuts_by_family = _separate_and_add_cuts!(space, families[called], node_info)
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
