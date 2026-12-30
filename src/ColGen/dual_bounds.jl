# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

_rhs(s::MOI.LessThan) = s.upper
_rhs(s::MOI.GreaterThan) = s.lower
_rhs(s::MOI.EqualTo) = s.value
_rhs(s) = error("unsupported constraint set type: $(typeof(s))")

function _recompute_cost(dual_sol::DualMoiSolution, model)::Float64
    total_cost = 0.0
    for (tagged, dual_value) in dual_sol.constraint_duals
        with_typed_ci(tagged) do ci
            cset = MOI.get(model, MOI.ConstraintSet(), ci)
            rhs = _rhs(cset)
            # A relaxed branching row has no bound: its dual is zero, up to the
            # tolerance of the solver, and the pricing does not use it.
            if isfinite(rhs)
                total_cost += dual_value * rhs
            end
        end
    end
    obj_fn = MOI.get(
        model,
        MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}()
    )
    total_cost += obj_fn.constant
    return total_cost
end

# Multiplicity of a subproblem in the Lagrangian function, given the value
# fₖ + c̄z̄ of its pricing solution: the convexity bound that value makes
# binding. The convexity duals are part of the value only when the subproblem
# has a setup variable: the other convexity rows are not dualized.
function _lagrangian_multiplicity(decomp, sp_id, sp_value)
    sense = is_minimization(decomp) ? 1 : -1
    conv_lb, conv_ub = convexity_bounds(decomp, sp_id)
    return (sense * sp_value < 0) ? conv_ub : conv_lb
end

# The dualized rows of each pure master variable, with its coefficients: its
# coupling constraints, the active branching constraints on it, and the robust
# cuts that contain it.
function _pure_master_row_entries(ws::ColGenWorkspace)
    decomp = ws.decomp
    entries = Dict(
        y_var.id => copy(pure_master_coupling_coefficients(decomp, y_var))
        for y_var in pure_master_variables(decomp)
    )
    for bc in ws.branching_constraints
        y_id = mapped_pure_master_var(decomp, bc.orig_var)
        if !isnothing(y_id)
            push!(entries[y_id], CouplingEntry(bc.constraint_index, 1.0))
        end
    end
    for cut in ws.robust_cuts, (orig_var, coefficient) in cut.coefficients
        y_id = mapped_pure_master_var(decomp, orig_var)
        if !isnothing(y_id)
            push!(entries[y_id], CouplingEntry(cut.constraint_index, coefficient))
        end
    end
    return entries
end

function compute_dual_bound(
    ws::ColGenWorkspace,
    phase::CGPhase,
    sps_db,
    mast_dual_sol::MasterDualSolution
)
    decomp = ws.decomp
    dual_values(cstr) = _dual_value(mast_dual_sol, cstr)

    # 1. Convexity contribution: Σₖ (ν⁺·W̄ₖ + ν⁻·Wₖ)
    #    A subproblem with a setup variable keeps its term: ν is in the
    #    reduced cost of the setup variable, hence in its SP_db.
    convexity_contrib = 0.0
    for sp_id in subproblem_ids(decomp)
        if !has_setup_variable(decomp, sp_id)
            conv_lb, conv_ub = convexity_bounds(decomp, sp_id)
            if has_convexity_ub(decomp, sp_id)
                ν_ub = dual_values(convexity_ub_ci(decomp, sp_id))
                convexity_contrib += ν_ub * conv_ub
            end
            if has_convexity_lb(decomp, sp_id)
                ν_lb = dual_values(convexity_lb_ci(decomp, sp_id))
                convexity_contrib += ν_lb * conv_lb
            end
        end
    end

    # 2. Subproblem contribution: Σₖ (SP_db + cost_phase(fₖ)) × multiplicity
    sp_contrib = 0.0
    for (sp_id, sp_db) in sps_db
        fk = subproblem_fixed_cost(decomp, sp_id)
        sp_total = sp_db + _objective_cost(phase, fk)
        sp_contrib += sp_total * _lagrangian_multiplicity(decomp, sp_id, sp_total)
    end

    # 3. Subtract pure master variable bound duals
    #    (avoid double-counting with pure_master_contrib below).
    #    An infinite bound has no constraint, hence no dual: skipping it
    #    avoids 0 * Inf = NaN.
    pure_master_bound_contrib = 0.0
    for y_var in pure_master_variables(decomp)
        lb, ub = pure_master_bounds(decomp, y_var)
        if isfinite(lb)
            lb_ci = TaggedCI(y_var.id.value, VI_GEQ)
            lb_dual = get(
                mast_dual_sol.sol.constraint_duals, lb_ci, 0.0
            )
            pure_master_bound_contrib += lb_dual * lb
        end
        if isfinite(ub)
            ub_ci = TaggedCI(y_var.id.value, VI_LEQ)
            ub_dual = get(
                mast_dual_sol.sol.constraint_duals, ub_ci, 0.0
            )
            pure_master_bound_contrib += ub_dual * ub
        end
        # A fixed variable has a single constraint, y == lb == ub.
        if lb == ub
            eq_ci = TaggedCI(y_var.id.value, VI_EQ)
            eq_dual = get(
                mast_dual_sol.sol.constraint_duals, eq_ci, 0.0
            )
            pure_master_bound_contrib += eq_dual * lb
        end
    end

    # 4. Pure master variable contribution, at the cost of the current phase
    pure_master_contrib = 0.0
    row_entries = _pure_master_row_entries(ws)
    for y_var in pure_master_variables(decomp)
        rc_y = _objective_cost(phase, pure_master_cost(decomp, y_var))
        for entry in row_entries[y_var.id]
            rc_y -= entry.coefficient * dual_values(entry.constraint_id)
        end
        pure_master_contrib += rc_y * pure_master_lagrangian_value(decomp, y_var, rc_y)
    end

    return mast_dual_sol.sol.obj_value - convexity_contrib -
        pure_master_bound_contrib + sp_contrib + pure_master_contrib
end
