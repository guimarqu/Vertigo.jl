# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

struct MasterDualSolution
    sol::DualMoiSolution
    # Coupling constraint IDs used to filter the full dual solution and
    # build a sorted dual vector for merge-based reduced cost computation.
    coupling_constraint_ids::Vector{TaggedCI}
end

Base.show(io::IO, sol::MasterPrimalSolution) = show(io, sol.sol)
Base.show(io::IO, sol::MasterDualSolution) = show(io, sol.sol)


struct MasterSolution
    moi_termination_status::MOI.TerminationStatusCode
    moi_primal_status::MOI.ResultStatusCode
    moi_dual_status::MOI.ResultStatusCode
    # `nothing` when the master LP is infeasible or unbounded.
    primal_sol::Union{Nothing,MasterPrimalSolution}
    dual_sol::Union{Nothing,MasterDualSolution}
end

is_infeasible(sol::MasterSolution) = sol.moi_termination_status == MOI.INFEASIBLE
function is_unbounded(sol::MasterSolution)
    return sol.moi_termination_status == MOI.DUAL_INFEASIBLE ||
           sol.moi_termination_status == MOI.INFEASIBLE_OR_UNBOUNDED
end
get_obj_val(sol::MasterSolution) = sol.primal_sol.sol.obj_value
get_primal_sol(sol::MasterSolution) = sol.primal_sol
get_dual_sol(sol::MasterSolution) = sol.dual_sol

is_better_primal_sol(::MasterPrimalSolution, ::Nothing) = true

const NO_LP_SOLUTION_STATUSES = (
    MOI.INFEASIBLE, MOI.DUAL_INFEASIBLE, MOI.INFEASIBLE_OR_UNBOUNDED
)

"""
    solve_master_lp!(model) -> MOI.TerminationStatusCode

Solve the master LP and return its termination status. Throw an error that
names the statuses of the solver when it gives neither a solution nor a proof
that the LP is infeasible or unbounded.
"""
function solve_master_lp!(model)
    MOI.optimize!(model)
    # From a warm start, HiGHS can fail on an LP that a second call solves.
    if MOI.get(model, MOI.TerminationStatus()) == MOI.OTHER_ERROR
        MOI.optimize!(model)
    end
    status = MOI.get(model, MOI.TerminationStatus())
    has_solution = MOI.get(model, MOI.PrimalStatus()) != MOI.NO_SOLUTION &&
        MOI.get(model, MOI.DualStatus()) != MOI.NO_SOLUTION
    if !has_solution && !(status in NO_LP_SOLUTION_STATUSES)
        raw_status = MOI.get(model, MOI.RawStatusString())
        error(
            "The solver returned no solution of the master LP: termination " *
            "status $status, raw status \"$raw_status\"."
        )
    end
    return status
end

function optimize_master_lp_problem!(master, ws::ColGenWorkspace)
    if ws.subgradient.active
        return _subgradient_master_result(master, ws)
    end
    status = solve_master_lp!(moi_master(master))
    primal_status = MOI.get(moi_master(master), MOI.PrimalStatus())
    dual_status = MOI.get(moi_master(master), MOI.DualStatus())
    if status in NO_LP_SOLUTION_STATUSES
        return MasterSolution(status, primal_status, dual_status, nothing, nothing)
    end

    obj_value = MOI.get(moi_master(master), MOI.ObjectiveValue())
    variable_values = get_primal_solution(moi_master(master))
    primal_sol = MasterPrimalSolution(PrimalMoiSolution(obj_value, variable_values))

    # The solver accepts a dual of the wrong sign within its tolerance, which a
    # large right-hand side multiplies. With the right signs, and the objective
    # value of these very duals, the Lagrangian bound is valid however
    # approximate the duals are.
    constraint_duals = Dict(
        row => _project_dual(row, value, _sense(ws))
        for (row, value) in get_dual_solution(moi_master(master))
    )
    dual_obj_value = _recompute_cost(
        DualMoiSolution(0.0, constraint_duals), moi_master(master)
    )
    dual_sol = MasterDualSolution(
        DualMoiSolution(dual_obj_value, constraint_duals),
        master.coupling_constraint_ids
    )

    return MasterSolution(status, primal_status, dual_status, primal_sol, dual_sol)
end

function update_master_constrs_dual_vals!(::ColGenWorkspace, ::MasterDualSolution)
    return nothing
end
