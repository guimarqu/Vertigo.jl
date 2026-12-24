# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    _build_cut_saf(decomp, pool, master, cut)

Build a `MOI.ScalarAffineFunction` for a robust cut over the
columns currently in `pool`. Each column's coefficient is the
inner product of the cut's original-variable coefficients with
the column's subproblem solution.
"""
function _build_cut_saf(decomp, pool, master, cut)
    terms = MOI.ScalarAffineTerm{Float64}[]
    for (col_var, rec) in columns(pool)
        MOI.is_valid(master, col_var) || continue
        sp_id = column_sp_id(rec)
        coeff = 0.0
        for (sp_var, val) in column_nonzero_entries(rec)
            ov = mapped_original_var(decomp, sp_id, sp_var)
            ov === nothing && continue
            c = get(cut.coefficients, ov, 0.0)
            if !iszero(c)
                coeff += c * val
            end
        end
        if !iszero(coeff)
            push!(terms, MOI.ScalarAffineTerm(coeff, col_var))
        end
    end
    return MOI.ScalarAffineFunction(terms, 0.0)
end

"""
    _add_robust_cut!(space, separated_cut)

Add a single separated robust cut to the master model and register
it in the CG context.
"""
function _add_robust_cut!(space::BranchCutPriceWorkspace, cut::SeparatedCut)
    ws = space.ws
    # The cut row and the dual bound only know the subproblem variables:
    # dropping a term would make the cut invalid.
    for (orig_var, coefficient) in cut.coefficients
        if !iszero(coefficient) && isnothing(mapped_subproblem_var(bp_decomp(ws), orig_var))
            throw(ArgumentError(
                "A cut contains $orig_var, which is not a subproblem variable. " *
                "Cuts on pure master variables are not supported."
            ))
        end
    end
    saf = _build_cut_saf(
        bp_decomp(ws), bp_pool(ws), space.backend, cut
    )
    ci = MOI.add_constraint(space.backend, saf, cut.set)
    tagged = TaggedCI(ci)
    push!(
        bp_robust_cuts(ws),
        ColGen.ActiveRobustCut(tagged, cut.coefficients)
    )
    return tagged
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

"""
    _separate_and_add_cuts!(space, cg_output) -> Int

Project the master LP solution to original space, separate cuts,
and add them to the master. Returns the number of cuts added.
"""
function _separate_and_add_cuts!(
    space::BranchCutPriceWorkspace, cg_output::ColGen.ColGenOutput
)::Int
    isnothing(space.separator) && return 0
    space.cutcolgen_ctx.max_rounds == 0 && return 0
    _has_no_more_columns(cg_output.status) || return 0
    isnothing(cg_output.master_lp_primal_sol) && return 0
    # Column generation can stop right after adding columns to the master. The
    # last solution then has no value for them, and reading it throws a
    # BoundsError. HiGHS still reports OPTIMAL, so always solve again.
    ColGen.solve_master_lp!(space.backend)
    x = _original_values(space, get_primal_solution(space.backend))
    cuts = separate(space.separator, x)
    for cut in cuts
        _add_robust_cut!(space, cut)
    end
    space.total_cuts_separated += length(cuts)
    return length(cuts)
end
