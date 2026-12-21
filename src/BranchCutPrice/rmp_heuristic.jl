# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# Objective of a master solution, computed from the master data. `var_values`
# maps master variables to their value; a missing variable is 0.
function _master_objective(decomp, pool, var_values)
    # The master objective carries the constant of the original objective.
    objective = MOI.get(
        master_model(decomp),
        MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}()
    ).constant
    for (col_var, rec) in columns(pool)
        objective += column_original_cost(rec) * get(var_values, col_var, 0.0)
    end
    for pmv in pure_master_variables(decomp)
        objective += pure_master_cost(decomp, pmv) * get(var_values, pmv.id, 0.0)
    end
    return objective
end

# Whether the restricted master heuristic runs at the current node, at time
# `now`: at the first node that reaches it, then at the first one at least
# `rmp_frequency` nodes and `rmp_min_interval` seconds after the last run. Nodes
# closed by their bound are counted, but never reach it. With `rmp_node_limit`,
# the seconds do not count.
function _is_rmp_heuristic_due(space::BranchCutPriceWorkspace, now)
    if !space.rmp_heuristic
        return false
    end
    is_first_run = space.next_rmp_node == 1
    return is_first_run || (
        space.nodes_explored >= space.next_rmp_node &&
        (!isnothing(space.rmp_node_limit) ||
            now - space.last_rmp_end >= space.rmp_min_interval)
    )
end

# Seconds the restricted master heuristic may take if it starts at `now`.
function _rmp_time_limit(space::BranchCutPriceWorkspace, now)
    time_left = max(space.deadline - now, 0.0)
    if !isnothing(space.rmp_node_limit)
        return time_left
    end
    limit = min(space.rmp_time_limit, time_left)
    if isfinite(space.rmp_time_ratio)
        share = space.rmp_time_ratio * (now - space.last_rmp_end)
        limit = min(limit, max(share, space.rmp_min_time_limit))
    end
    return limit
end

"""
    solve_restricted_master_ip!(space, cg_output, time_limit)

Solve the restricted master problem as a MIP to find IP-feasible
solutions from fractional LP relaxations. Adds integrality
constraints to column variables and integer pure master variables,
fixes the artificial variables to 0, solves, then removes these
constraints. The problem is infeasible when no integer solution is
made of the current columns only.

The solver stops after `time_limit` seconds, or after `rmp_node_limit` nodes if
the configuration sets it.

Returns a `ColGen.MasterIpPrimalSol` if a feasible IP solution
is found, `nothing` otherwise.
"""
function solve_restricted_master_ip!(
    space::BranchCutPriceWorkspace,
    cg_output::ColGen.ColGenOutput,
    time_limit
)
    if cg_output.status == ColGen.master_infeasible ||
       cg_output.status == ColGen.subproblem_infeasible ||
       cg_output.status == ColGen.ip_pruned
        return nothing
    end

    backend = space.backend
    pool = bp_pool(space.ws)
    decomp = bp_decomp(space.ws)

    # The MIP solve drops the basis of the master LP, which strong branching
    # starts its probes from.
    basis = capture_basis(backend)

    # Add integrality constraints to column variables and integer
    # pure master variables.
    int_cis = MOI.ConstraintIndex{MOI.VariableIndex,MOI.Integer}[]
    for (col_var, _) in columns(pool)
        ci = MOI.add_constraint(backend, col_var, MOI.Integer())
        push!(int_cis, ci)
    end
    for pmv in pure_master_variables(decomp)
        if pure_master_is_integer(decomp, pmv)
            ci = MOI.add_constraint(
                backend, pmv.id, MOI.Integer()
            )
            push!(int_cis, ci)
        end
    end

    isempty(int_cis) && return nothing

    # A solution that uses an artificial variable is refused below: do not let
    # the solver spend its time on them. They have no upper bound otherwise.
    artificial_cis = [
        MOI.add_constraint(backend, art_var, MOI.LessThan(0.0))
        for art_var in ColGen.artificial_variables(space.ws)
    ]

    MOI.set(backend, MOI.TimeLimitSec(), isfinite(time_limit) ? time_limit : nothing)
    if !isnothing(space.rmp_node_limit)
        MOI.set(backend, MOI.NodeLimit(), space.rmp_node_limit)
    end
    MOI.optimize!(backend)

    # The artificial variables are fixed to 0, up to the tolerance of the
    # solver: check that none is used.
    result = nothing
    if MOI.get(backend, MOI.PrimalStatus()) == MOI.FEASIBLE_POINT &&
       !ColGen.has_artificial_vars_in_solution(space.ws)
        nz_int = Tuple{MOI.VariableIndex,Int}[]
        nz_cont = Tuple{MOI.VariableIndex,Float64}[]
        for (col_var, _) in columns(pool)
            val = MOI.get(backend, MOI.VariablePrimal(), col_var)
            n = round(Int, val)
            if !iszero(n)
                push!(nz_int, (col_var, n))
            end
        end
        for pmv in pure_master_variables(decomp)
            val = MOI.get(
                backend, MOI.VariablePrimal(), pmv.id
            )
            if pure_master_is_integer(decomp, pmv)
                n = round(Int, val)
                if !iszero(n)
                    push!(nz_int, (pmv.id, n))
                end
            else
                if abs(val) > 1e-6
                    push!(nz_cont, (pmv.id, val))
                end
            end
        end
        if !isempty(nz_int) || !isempty(nz_cont)
            # The value is the cost of the solution kept, not the objective
            # value of the solver: the latter counts the artificial variables
            # at their tolerance, 1e-8 of one at a cost of 10000 adds 1e-4.
            var_values = Dict{MOI.VariableIndex,Float64}(nz_int)
            merge!(var_values, Dict(nz_cont))
            obj = _master_objective(decomp, pool, var_values)
            result = ColGen.MasterIpPrimalSol(obj, nz_int, nz_cont)
        end
    end

    # Remove the added constraints to restore the LP relaxation.
    for ci in int_cis
        MOI.delete(backend, ci)
    end
    for ci in artificial_cis
        MOI.delete(backend, ci)
    end

    MOI.set(backend, MOI.TimeLimitSec(), nothing)
    if !isnothing(space.rmp_node_limit)
        MOI.set(backend, MOI.NodeLimit(), nothing)
    end
    restore_basis!(backend, basis)

    return result
end

# Run the restricted master heuristic at the current node and keep its solution
# if it is better than the incumbent.
function _run_rmp_heuristic!(space::BranchCutPriceWorkspace, cg_output)
    space.next_rmp_node = space.nodes_explored + space.rmp_frequency
    rmp_sol = solve_restricted_master_ip!(
        space, cg_output, _rmp_time_limit(space, time())
    )
    space.last_rmp_end = time()
    if !isnothing(rmp_sol) && _is_improving_incumbent(space, rmp_sol)
        _set_improving_incumbent!(space, rmp_sol)
        _recompute_global_dual_bound!(space)
    end
    return
end

# Only a better incumbent can close an unbranchable node: run the restricted
# master heuristic there even if it is not due, unless it has just run.
function _run_rmp_heuristic_at_unbranchable_node!(
    space::BranchCutPriceWorkspace, cg_output
)
    ran_at_this_node =
        space.next_rmp_node == space.nodes_explored + space.rmp_frequency
    if space.rmp_heuristic && !ran_at_this_node && !_time_is_up(space)
        _run_rmp_heuristic!(space, cg_output)
    end
    return
end
