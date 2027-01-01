# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# ────────────────────────────────────────────────────────────────────────────────────────
# IP PRIMAL SOLUTION
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    MasterIpPrimalSol

An IP-feasible primal solution of the restricted master problem,
expressed in terms of master variables (columns and pure master
variables).

# Fields
- `obj_value`: objective value of the solution.
- `non_zero_integral`: integer variables (columns or pure master)
  with nonzero multiplicity.
- `non_zero_continuous`: continuous pure master variables with
  nonzero value, and columns with a fractional value. The columns of
  a subproblem then average to one of its solutions, with every
  integer variable integral.
"""
struct MasterIpPrimalSol
    obj_value::Float64
    non_zero_integral::Vector{Tuple{MOI.VariableIndex,Int}}
    non_zero_continuous::Vector{Tuple{MOI.VariableIndex,Float64}}
end

function MasterIpPrimalSol(
    obj_value::Float64,
    non_zero_integral::Vector{Tuple{MOI.VariableIndex,Int}}
)
    return MasterIpPrimalSol(
        obj_value, non_zero_integral,
        Tuple{MOI.VariableIndex,Float64}[]
    )
end

# ────────────────────────────────────────────────────────────────────────────────────────
# MASTER WRAPPER
# ────────────────────────────────────────────────────────────────────────────────────────

struct Master{MoiModel}
    moi_master::MoiModel
    convexity_constraints_ub::Dict{PricingSubproblemId,TaggedCI}
    convexity_constraints_lb::Dict{PricingSubproblemId,TaggedCI}
    eq_art_vars::Dict{TaggedCI,Tuple{MOI.VariableIndex,MOI.VariableIndex}}
    leq_art_vars::Dict{TaggedCI,MOI.VariableIndex}
    geq_art_vars::Dict{TaggedCI,MOI.VariableIndex}
    coupling_constraint_ids::Vector{TaggedCI}
end

moi_master(m::Master) = m.moi_master

# ────────────────────────────────────────────────────────────────────────────────────────
# PRICING SUBPROBLEM WRAPPER
# ────────────────────────────────────────────────────────────────────────────────────────

struct PricingSubproblem{M}
    moi_model::M
end

moi_pricing_sp(sp::PricingSubproblem) = sp.moi_model

# ────────────────────────────────────────────────────────────────────────────────────────
# ACTIVE BRANCHING CONSTRAINT
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    ActiveBranchingConstraint

A branching constraint currently active in the master LP. Maps a MOI constraint
(added via `LocalRowTracker`) to the original variable it branches on.
"""
struct ActiveBranchingConstraint{X}
    constraint_index::TaggedCI
    orig_var::X
end

# ────────────────────────────────────────────────────────────────────────────────────────
# ACTIVE ROBUST CUT
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    ActiveRobustCut{X}

A robust cut currently active in the master LP. Maps a MOI constraint
to the original-variable coefficients of the cut.
`X` is the original variable key type (matching `DWReformulation{X}`).

`pure_master_terms` holds the terms of the cut on the pure master variables.
Every dual bound needs them, and a cut can have thousands of other coefficients.
"""
struct ActiveRobustCut{X}
    constraint_index::TaggedCI
    coefficients::Dict{X,Float64}
    pure_master_terms::Vector{MOI.ScalarAffineTerm{Float64}}
end

# ────────────────────────────────────────────────────────────────────────────────────────
# ACTIVE NON-ROBUST CUT
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    ActiveNonRobustCut{C}

A non-robust cut currently active in the master LP. `cut` is the object of the
user, which the pricer receives with its dual. Its coefficient in a column is
read from the view of the column for the type `C`.
"""
struct ActiveNonRobustCut{C}
    constraint_index::TaggedCI
    cut::C
end

# ────────────────────────────────────────────────────────────────────────────────────────
# SUBGRADIENT STATE
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    SubgradientState

Dual values of the subgradient phase and what its next step depends on.

`best_value` is multiplied by the sense of the problem, so that the method
always maximizes.
"""
Base.@kwdef mutable struct SubgradientState
    active::Bool = false
    duals::Dict{TaggedCI,Float64} = Dict{TaggedCI,Float64}()
    best_duals::Dict{TaggedCI,Float64} = Dict{TaggedCI,Float64}()
    direction::Dict{TaggedCI,Float64} = Dict{TaggedCI,Float64}()
    # Best solution of each subproblem in the last pricing.
    oracle_sols::Dict{PricingSubproblemId,_SpSolution} =
        Dict{PricingSubproblemId,_SpSolution}()
    best_value::Float64 = -Inf
    gap::Float64 = 0.0       # guessed distance to the optimum, relative
    stall::Int = 0
end

# ────────────────────────────────────────────────────────────────────────────────────────
# PHASE 0, held by the workspace; the other phases are below
# ────────────────────────────────────────────────────────────────────────────────────────

struct Phase0
    artificial_var_cost::Float64
    convexity_artificial_var_cost::Float64
    Phase0(ac=10000.0, cc=10000.0) = new(ac, cc)
end

# ────────────────────────────────────────────────────────────────────────────────────────
# COLGEN WORKSPACE
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    ColGenWorkspace{D}

Column generation workspace. Owns the decomposition, column pool,
artificial variable tracking, and mutable runtime state.

MOI models and convexity constraint indices are owned by `decomp`
(`DWReformulation`), not by this struct.

Type parameters:
  - D: AbstractDecomposition implementation
"""
mutable struct ColGenWorkspace{D<:AbstractDecomposition}
    decomp::D
    pool::ColumnPool
    eq_art_vars::Dict{TaggedCI,Tuple{MOI.VariableIndex,MOI.VariableIndex}}
    leq_art_vars::Dict{TaggedCI,MOI.VariableIndex}
    geq_art_vars::Dict{TaggedCI,MOI.VariableIndex}
    # Phase 0 whose costs the artificial variables have, `nothing` when they have
    # the ones of Phase 1 or when their costs are unknown.
    artificial_cost_phase::Union{Nothing,Phase0}
    ip_incumbent::Union{Nothing,MasterIpPrimalSol}
    ip_primal_bound::Union{Nothing,Float64}
    branching_constraints::Vector{ActiveBranchingConstraint}
    # Rows of other nodes, kept in the master without their bound. Only the
    # insertion of a column reads them.
    relaxed_branching_constraints::Vector{ActiveBranchingConstraint}
    robust_cuts::Vector{ActiveRobustCut}
    # Each declared type C => Vector{ActiveNonRobustCut{C}}. Ordered, so that the
    # rows of the master are the same from one Julia session to the next.
    non_robust_cuts::OrderedDict{DataType,Any}
    # The non-robust cuts with a nonzero dual at the current pricing point, each
    # declared type C => Vector{Tuple{C,Float64}}.
    priced_cuts::Dict{DataType,Any}
    smoothing_alpha::Float64
    max_cg_iterations::Int
    max_misprice_iterations::Int
    subgradient_iterations::Int
    subgradient::SubgradientState
    integer_objective::Bool # every integer solution has an integer objective
    time_limit::Float64     # seconds allowed to one run
    run_start::Float64      # `time()` at the start of the current run
    deadline::Float64       # absolute `time()` that no run may pass
end

"""
    ColGenWorkspace(decomp, config::ColGenConfig)

Convenience constructor that creates a workspace with an empty column
pool and empty artificial variable dictionaries.

A decomposition serves a single workspace: an `ArgumentError` is thrown if
`decomp` already has one.
"""
function ColGenWorkspace(decomp, config::ColGenConfig)
    return ColGenWorkspace(
        decomp,
        ColumnPool(),
        Dict{TaggedCI,Tuple{MOI.VariableIndex,MOI.VariableIndex}}(),
        Dict{TaggedCI,MOI.VariableIndex}(),
        Dict{TaggedCI,MOI.VariableIndex}(),
        config
    )
end

"""
    ColGenWorkspace(decomp, pool, eq, leq, geq, config::ColGenConfig)

Explicit constructor for callers that need to seed the workspace
with an existing column pool or artificial variables.

A decomposition serves a single workspace: an `ArgumentError` is thrown if
`decomp` already has one.
"""
function ColGenWorkspace(
    decomp, pool,
    eq_art_vars, leq_art_vars, geq_art_vars,
    config::ColGenConfig
)
    _claim_for_workspace!(decomp)
    foreach(_choose_exact_pricing!, values(sp_models(decomp)))
    return ColGenWorkspace(
        decomp, pool,
        eq_art_vars, leq_art_vars, geq_art_vars,
        nothing,
        nothing, nothing,
        ActiveBranchingConstraint[], ActiveBranchingConstraint[], ActiveRobustCut[],
        OrderedDict{DataType,Any}(), Dict{DataType,Any}(),
        config.smoothing_alpha, config.max_cg_iterations,
        config.max_misprice_iterations,
        config.subgradient_iterations, SubgradientState(),
        config.integer_objective === true, config.time_limit, time(), Inf
    )
end

"""
    declare_cut_type!(ws, CutType)

Let the master have non-robust cuts of type `CutType`. Declare it before the
first column: each column gets its view for the declared types when it is
generated, and the pricer's object is not kept.
"""
function declare_cut_type!(ws::ColGenWorkspace, ::Type{C}) where {C}
    ws.non_robust_cuts[C] = ActiveNonRobustCut{C}[]
    return nothing
end

# Core accessors
is_minimization(ws::ColGenWorkspace) = is_minimization(ws.decomp)

max_cg_iterations(ws::ColGenWorkspace) = ws.max_cg_iterations

# Seconds allowed to one run, whatever the deadline.
run_time_limit(ws::ColGenWorkspace) = ws.time_limit

function set_run_time_limit!(ws::ColGenWorkspace, seconds::Float64)
    ws.time_limit = seconds
    return
end

function set_max_cg_iterations!(ws::ColGenWorkspace, n::Int)
    ws.max_cg_iterations = n
    return
end

"""
    start_timer!(ws)

Mark the start of a column generation run: `config.time_limit` is
counted from here.
"""
function start_timer!(ws::ColGenWorkspace)
    ws.run_start = time()
    return
end

"""
    set_deadline!(ws, deadline)

Forbid every run to go on after the absolute time `deadline` (a
`time()` value; `Inf` for none). The branch-and-price search uses it
to bound the whole search.
"""
function set_deadline!(ws::ColGenWorkspace, deadline::Float64)
    ws.deadline = deadline
    return
end

function time_limit_reached(ws::ColGenWorkspace)
    return time() >= min(ws.run_start + ws.time_limit, ws.deadline)
end

function get_master(ws::ColGenWorkspace)
    cc_ids = TaggedCI[cid for (cid, _) in coupling_constraints(ws.decomp)]
    append!(cc_ids, _setup_convexity_ids(ws.decomp))
    return Master(
        master_model(ws.decomp),
        convexity_ub_pairs(ws.decomp),
        convexity_lb_pairs(ws.decomp),
        ws.eq_art_vars,
        ws.leq_art_vars,
        ws.geq_art_vars,
        cc_ids
    )
end

# The convexity rows of the subproblems with a setup variable. Its coefficients
# in them make it pay ν_lb + ν_ub in its reduced cost, as for a coupling row.
function _setup_convexity_ids(decomp)
    ids = TaggedCI[]
    for sp_id in subproblem_ids(decomp)
        if has_setup_variable(decomp, sp_id)
            push!(ids, convexity_lb_ci(decomp, sp_id), convexity_ub_ci(decomp, sp_id))
        end
    end
    return ids
end

function get_pricing_subprobs(ws::ColGenWorkspace)
    return Dict{PricingSubproblemId,Any}(
        sp_id => PricingSubproblem(sp_model(ws.decomp, sp_id))
        for sp_id in subproblem_ids(ws.decomp)
    )
end

get_reform(ws::ColGenWorkspace) = ws

"""
    has_integer_objective(decomp) -> Bool

Return whether the costs prove that every integer solution has an integer
objective value: the constant and all the costs are integers, and only integer
variables have a cost. `false` proves nothing.
"""
function has_integer_objective(decomp)
    constant = MOI.get(
        master_model(decomp),
        MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}()
    ).constant
    return isinteger(constant) &&
        all(subproblem_ids(decomp)) do sp_id
            isinteger(subproblem_fixed_cost(decomp, sp_id)) &&
                all(subproblem_variables(decomp, sp_id)) do sp_var
                    cost = original_cost(decomp, sp_id, sp_var)
                    iszero(cost) || (isinteger(cost) &&
                        subproblem_variable_is_integer(decomp, sp_id, sp_var))
                end
        end &&
        all(pure_master_variables(decomp)) do variable
            cost = pure_master_cost(decomp, variable)
            iszero(cost) ||
                (isinteger(cost) && pure_master_is_integer(decomp, variable))
        end
end

"""
    deduce_integer_objective!(ws, config)

Let the workspace round its bounds if the costs allow it, when `config` does not
say. For branch-and-price: a caller of column generation alone may want the value
of the master LP, which rounding does not reach.
"""
function deduce_integer_objective!(ws::ColGenWorkspace, config::ColGenConfig)
    if isnothing(config.integer_objective)
        ws.integer_objective = has_integer_objective(ws.decomp)
    end
    return
end

# Whether every integer solution has an integer objective value: the bounds are
# then rounded.
has_rounded_bounds(ws::ColGenWorkspace) = ws.integer_objective

"""
    tightest_bound(ws, bound) -> Float64

Return the best objective value an integer solution can have under the dual
bound `bound`: the next integer with `integer_objective`, `bound` otherwise.
"""
function tightest_bound(ws::ColGenWorkspace, bound)
    if !ws.integer_objective || !isfinite(bound)
        return bound
    end
    tol = clamp(INTEGER_OBJECTIVE_RTOL * abs(bound), INTEGER_OBJECTIVE_TOL, 0.5)
    return is_minimization(ws) ? ceil(bound - tol) : floor(bound + tol)
end

# Throw if an integer solution disproves `integer_objective`.
function check_integer_objective(ws::ColGenWorkspace, solution::MasterIpPrimalSol)
    value = solution.obj_value
    tol = max(INTEGER_OBJECTIVE_CHECK_TOL, INTEGRALITY_TOL * abs(value))
    if ws.integer_objective && abs(value - round(value)) > tol
        throw(ArgumentError(
            "integer_objective is true, or deduced from the costs, but an " *
            "integer solution has the objective value $value. Is a continuous " *
            "variable declared integer? If not, set integer_objective = false."
        ))
    end
    return nothing
end

function _dual_bound_dominated(ws, dual_bound, ip_bound)
    isnothing(ip_bound) && return false
    isnothing(dual_bound) && return false
    if is_minimization(ws)
        return tightest_bound(ws, dual_bound) >= ip_bound - RC_IMPROVING_TOL
    else
        return tightest_bound(ws, dual_bound) <= ip_bound + RC_IMPROVING_TOL
    end
end


# ────────────────────────────────────────────────────────────────────────────────────────
# PHASE / STAGE TYPES
# ────────────────────────────────────────────────────────────────────────────────────────

struct ColGenPhaseIterator
    subgradient_iterations::Int
end
struct ColGenStageIterator end

# Dual values from a subgradient method, without solving the master LP
struct SubgradientPhase
    max_iterations::Int
end

struct Phase1 end   # Minimise sum of artificial variables (feasibility)
struct Phase2 end   # Optimise original objective, no artificial variables

phase_id(::Phase0) = 0
phase_id(::Phase1) = 1
phase_id(::Phase2) = 2

const MasterLpPhase = Union{Phase0,Phase1,Phase2}   # the phases that solve the master LP
const CGPhase = Union{SubgradientPhase,MasterLpPhase}

struct ExactStage end

"""
    NoStabilization

The duals of the master LP, used as they are to price. Column generation runs
without stabilization when `smoothing_alpha` of [`ColGenConfig`](@ref) is 0.
"""
struct NoStabilization end

"""
    ColGenStatus

How a column generation run ended, in the `status` field of a
[`Vertigo.ColGenOutput`](@ref):

- `optimal`: the master LP is solved over all columns
- `master_infeasible`: the master LP has no solution
- `subproblem_infeasible`: a subproblem has no solution
- `master_unbounded`: the master LP is unbounded
- `weak_dual_bound`: no more columns, but the bound proves nothing
- `ip_pruned`: the bound reached the incumbent of the search
- `iteration_limit`: `max_cg_iterations` reached
- `time_limit`: the time limit reached

The values are not exported: write `Vertigo.optimal`.
"""
@enum ColGenStatus optimal master_infeasible subproblem_infeasible iteration_limit ip_pruned time_limit master_unbounded weak_dual_bound

# Only the first run uses the subgradient: the next ones (cut rounds, nodes,
# probes) start from the columns and the basis of the master LP.
function new_phase_iterator(ws::ColGenWorkspace)
    is_first_run = isempty(ws.subgradient.best_duals)
    return ColGenPhaseIterator(is_first_run ? ws.subgradient_iterations : 0)
end

function initial_phase(it::ColGenPhaseIterator)
    if it.subgradient_iterations > 0
        return SubgradientPhase(it.subgradient_iterations)
    end
    return Phase0()
end
new_stage_iterator(::ColGenWorkspace) = ColGenStageIterator()
initial_stage(::ColGenStageIterator) = ExactStage()

stop_colgen(::ColGenWorkspace, ::Nothing) = false
stop_colgen(ws::ColGenWorkspace, _) = time_limit_reached(ws)


# ────────────────────────────────────────────────────────────────────────────────────────
# SETUP REFORMULATION (phase 1 artificial variables + integrality relaxation)
# ────────────────────────────────────────────────────────────────────────────────────────

# The artificial variables currently in the master.
function artificial_variables(ws::ColGenWorkspace)
    variables = MOI.VariableIndex[]
    for (s_pos, s_neg) in values(ws.eq_art_vars)
        push!(variables, s_pos, s_neg)
    end
    append!(variables, values(ws.leq_art_vars))
    append!(variables, values(ws.geq_art_vars))
    return variables
end

# Delete the artificial variables of the workspace from the master.
function _remove_artificial_vars!(ws::ColGenWorkspace)
    model = master_model(ws.decomp)
    for variable in artificial_variables(ws)
        MOI.delete(model, variable)
    end
    empty!(ws.eq_art_vars)
    empty!(ws.leq_art_vars)
    empty!(ws.geq_art_vars)
    return nothing
end

# The master rows that get an artificial variable in Phase 0, with its cost.
# Without one, a branching constraint that no column of the pool satisfies makes
# the master LP infeasible before pricing can generate the columns it needs.
function _rows_with_artificial_vars(ws::ColGenWorkspace, phase::Phase0)
    sense = is_minimization(ws.decomp) ? 1 : -1
    cost = sense * phase.artificial_var_cost
    convexity_cost = sense * phase.convexity_artificial_var_cost
    rows = Tuple{TaggedCI,Float64}[]
    for (row, _rhs) in coupling_constraints(ws.decomp)
        push!(rows, (row, cost))
    end
    for bc in ws.branching_constraints
        push!(rows, (bc.constraint_index, cost))
    end
    for cut in ws.robust_cuts
        push!(rows, (cut.constraint_index, cost))
    end
    for cuts in values(ws.non_robust_cuts), cut in cuts
        push!(rows, (cut.constraint_index, cost))
    end
    for (_sp_id, row) in convexity_ub_pairs(ws.decomp)
        push!(rows, (row, convexity_cost))
    end
    for (_sp_id, row) in convexity_lb_pairs(ws.decomp)
        push!(rows, (row, convexity_cost))
    end
    return rows
end

function _has_artificial_var(ws::ColGenWorkspace, row::TaggedCI)
    return haskey(ws.eq_art_vars, row) || haskey(ws.leq_art_vars, row) ||
        haskey(ws.geq_art_vars, row)
end

function _add_artificial_var!(ws::ColGenWorkspace, row::TaggedCI, cost)
    add!(coefficient, name) = add_variable!(
        master_model(ws.decomp);
        lower_bound = 0.0,
        constraint_coeffs = Dict(row => coefficient),
        objective_coeff = cost,
        name = "$name[$(row.value)]"
    )
    if row.kind == SAF_EQ || row.kind == VI_EQ
        ws.eq_art_vars[row] = (add!(1.0, "s_pos"), add!(-1.0, "s_neg"))
    elseif row.kind == SAF_GEQ || row.kind == VI_GEQ
        ws.geq_art_vars[row] = add!(1.0, "s_geq")
    else  # LEQ
        ws.leq_art_vars[row] = add!(-1.0, "s_leq")
    end
    return nothing
end

# Delete the artificial variables whose row is not in `live_rows`: the row was a
# branching constraint, and it left the master. MOI never reuses the index of a
# deleted row, so an index in `live_rows` is still the same row.
function _remove_stale_artificial_vars!(ws::ColGenWorkspace, live_rows)
    model = master_model(ws.decomp)
    for row in setdiff(keys(ws.eq_art_vars), live_rows)
        s_pos, s_neg = pop!(ws.eq_art_vars, row)
        MOI.delete(model, s_pos)
        MOI.delete(model, s_neg)
    end
    for art_vars in (ws.leq_art_vars, ws.geq_art_vars)
        for row in setdiff(keys(art_vars), live_rows)
            MOI.delete(model, pop!(art_vars, row))
        end
    end
    return nothing
end

# Most rows are the same from one run to the next: keep their artificial
# variables, unless Phase 1 changed the costs.
function _update_artificial_vars!(ws::ColGenWorkspace, phase::Phase0)
    if ws.artificial_cost_phase != phase
        _remove_artificial_vars!(ws)
    end
    rows = _rows_with_artificial_vars(ws, phase)
    _remove_stale_artificial_vars!(ws, Set(first.(rows)))
    for (row, cost) in rows
        if !_has_artificial_var(ws, row)
            _add_artificial_var!(ws, row, cost)
        end
    end
    ws.artificial_cost_phase = phase
    return nothing
end

function setup_reformulation!(ws::ColGenWorkspace, phase::Phase0)
    model = master_model(ws.decomp)
    _choose_simplex_from_basis!(model)
    _update_artificial_vars!(ws, phase)

    # Relax integrality: delete Integer constraints
    integer_constraints = MOI.get(
        model,
        MOI.ListOfConstraintIndices{MOI.VariableIndex,MOI.Integer}()
    )
    for ci in integer_constraints
        MOI.delete(model, ci)
    end

    # Relax integrality: delete ZeroOne (binary) constraints, ensure [0,1] bounds
    binary_constraints = MOI.get(
        model,
        MOI.ListOfConstraintIndices{MOI.VariableIndex,MOI.ZeroOne}()
    )
    for ci in binary_constraints
        var_idx = MOI.get(model, MOI.ConstraintFunction(), ci)
        MOI.delete(model, ci)
        # A fixed variable accepts no other bound.
        eq_ci = MOI.ConstraintIndex{MOI.VariableIndex,MOI.EqualTo{Float64}}(var_idx.value)
        is_fixed = MOI.is_valid(model, eq_ci)
        ub_ci = MOI.ConstraintIndex{MOI.VariableIndex,MOI.LessThan{Float64}}(var_idx.value)
        if !is_fixed && !MOI.is_valid(model, ub_ci)
            MOI.add_constraint(model, var_idx, MOI.LessThan(1.0))
        end
        lb_ci = MOI.ConstraintIndex{MOI.VariableIndex,MOI.GreaterThan{Float64}}(var_idx.value)
        if !is_fixed && !MOI.is_valid(model, lb_ci)
            MOI.add_constraint(model, var_idx, MOI.GreaterThan(0.0))
        end
    end

    return nothing
end

function setup_reformulation!(ws::ColGenWorkspace, ::Phase1)
    model = master_model(ws.decomp)
    obj_type = MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}()
    sense = is_minimization(ws.decomp) ? 1.0 : -1.0
    ws.artificial_cost_phase = nothing

    for (col_var, _) in columns(ws.pool)
        MOI.modify(model, obj_type, MOI.ScalarCoefficientChange(col_var, 0.0))
    end
    for pmv in pure_master_variables(ws.decomp)
        MOI.modify(model, obj_type, MOI.ScalarCoefficientChange(pmv.id, 0.0))
    end
    for (_, (s_pos, s_neg)) in ws.eq_art_vars
        MOI.modify(model, obj_type, MOI.ScalarCoefficientChange(s_pos, sense))
        MOI.modify(model, obj_type, MOI.ScalarCoefficientChange(s_neg, sense))
    end
    for (_, s) in ws.leq_art_vars
        MOI.modify(model, obj_type, MOI.ScalarCoefficientChange(s, sense))
    end
    for (_, s) in ws.geq_art_vars
        MOI.modify(model, obj_type, MOI.ScalarCoefficientChange(s, sense))
    end
    return nothing
end

function setup_reformulation!(ws::ColGenWorkspace, ::Phase2)
    _remove_artificial_vars!(ws)
    return nothing
end

teardown_reformulation!(::ColGenWorkspace, ::Union{Phase0,Phase2}) = nothing

# Phase 1 zeroed the original costs: restore them, whatever comes next —
# Phase 2, the end of the run, or the next run. The artificial variables keep
# their Phase 1 cost: the next Phase 0 or Phase 2 deletes them, the first one
# because `artificial_cost_phase` is `nothing`.
function teardown_reformulation!(ws::ColGenWorkspace, ::Phase1)
    model = master_model(ws.decomp)
    obj_type = MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}()

    # The pool also holds the columns inserted during Phase 1, at cost 0.
    for (col_var, rec) in columns(ws.pool)
        MOI.modify(model, obj_type, MOI.ScalarCoefficientChange(col_var, column_original_cost(rec)))
    end
    for pmv in pure_master_variables(ws.decomp)
        MOI.modify(model, obj_type,
            MOI.ScalarCoefficientChange(pmv.id, pure_master_cost(ws.decomp, pmv)))
    end
    return nothing
end


# ────────────────────────────────────────────────────────────────────────────────────────
# COLGEN ITERATION OUTPUT
# ────────────────────────────────────────────────────────────────────────────────────────

struct ColGenIterationOutput
    master_lp_obj::Union{Float64,Nothing}
    dual_bound::Union{Float64,Nothing}
    nb_columns_added::Int64
    # MasterDualSolution (defined in master_optimization.jl, included later)
    master_lp_dual_sol::Any
    master_ip_primal_sol::Union{Nothing,MasterIpPrimalSol}
    subproblem_infeasible::Bool
    master_lp_primal_sol::Union{Nothing,MasterPrimalSolution}
    master_unbounded::Bool
end

colgen_iteration_output_type(::ColGenWorkspace) = ColGenIterationOutput

function _is_lp_gap_closed(output::ColGenIterationOutput, dual_bound)
    return !isnothing(output.master_lp_obj) && !isnothing(dual_bound) &&
        abs(output.master_lp_obj - dual_bound) < LP_GAP_TOL
end

# Whether the bounds prove that more columns are useless. In Phase 1, the
# objective is the sum of the artificial variables: it has nothing to round.
_do_bounds_meet(::ColGenWorkspace, ::Phase1, output, dual_bound) =
    _is_lp_gap_closed(output, dual_bound)

function _do_bounds_meet(
    ws::ColGenWorkspace, ::Union{Phase0,Phase2}, output, dual_bound
)
    if _is_lp_gap_closed(output, dual_bound)
        return true
    end
    primal_sol = output.master_lp_primal_sol
    # No master LP value: the iteration stopped on an infeasible subproblem.
    if !ws.integer_objective || isnothing(primal_sol) || isnothing(dual_bound) ||
            isnothing(output.master_lp_obj)
        return false
    end
    rounded_gap = tightest_bound(ws, output.master_lp_obj) -
        tightest_bound(ws, dual_bound)
    has_rounded_gap = is_minimization(ws) ? rounded_gap > 0 : rounded_gap < 0
    # The cost of an artificial variable is arbitrary: while one is used, the
    # master LP value is not an upper bound on anything.
    return !has_rounded_gap && !_has_artificial_vars_in_solution(
        ws, primal_sol; tol=RC_IMPROVING_TOL
    )
end

stop_colgen_phase(::ColGenWorkspace, _, ::Nothing, _, _, _) = false

function stop_colgen_phase(
    ws::ColGenWorkspace,
    phase::Union{Phase0,Phase2},
    colgen_iter_output::ColGenIterationOutput,
    incumbent_dual_bound,
    ip_primal_sol,
    iteration
)
    no_column_added = colgen_iter_output.nb_columns_added == 0
    iteration_limit = iteration > max_cg_iterations(ws)
    bounds_meet = _do_bounds_meet(
        ws, phase, colgen_iter_output, incumbent_dual_bound
    )
    ip_pruned = _dual_bound_dominated(
        ws, incumbent_dual_bound, ws.ip_primal_bound
    )
    return iteration_limit || no_column_added ||
           bounds_meet || ip_pruned || time_limit_reached(ws)
end

function stop_colgen_phase(
    ws::ColGenWorkspace,
    phase::Phase1,
    colgen_iter_output::ColGenIterationOutput,
    incumbent_dual_bound,
    ip_primal_sol,
    iteration
)
    # Phase1 has no iteration limit — feasibility must reach true convergence,
    # unless the time runs out.
    no_column_added = colgen_iter_output.nb_columns_added == 0
    bounds_meet = _do_bounds_meet(
        ws, phase, colgen_iter_output, incumbent_dual_bound
    )
    return no_column_added || bounds_meet || time_limit_reached(ws)
end

function new_iteration_output(
    ::Type{<:ColGenIterationOutput},
    min_sense,
    mlp,
    db,
    nb_new_cols,
    new_cut_in_master,
    infeasible_master,
    unbounded_master,
    infeasible_subproblem,
    unbounded_subproblem,
    time_limit_reached,
    master_lp_primal_sol,
    master_ip_primal_sol,
    master_lp_dual_sol,
)
    return ColGenIterationOutput(
        mlp, db, nb_new_cols, master_lp_dual_sol, master_ip_primal_sol,
        infeasible_subproblem, master_lp_primal_sol, unbounded_master
    )
end

# Whether an unbounded master LP proves the LP relaxation unbounded. The
# artificial variables of Phase 0 have a finite cost: a master LP whose columns
# earn more is unbounded, although the problem may not be. Phase 1, which
# ignores the original costs, then takes over; its objective, a sum of
# artificial variables, is bounded by zero. Phase 2 has no artificial
# variable, and starts from a feasible master: an unbounded master proves it.
_proves_unbounded(::Union{Phase0,Phase1}) = false
_proves_unbounded(::Phase2) = true

get_dual_bound(output::ColGenIterationOutput) = output.dual_bound


# ────────────────────────────────────────────────────────────────────────────────────────
# COLGEN PHASE OUTPUT
# ────────────────────────────────────────────────────────────────────────────────────────

struct ColGenPhaseOutput
    master_lp_obj::Union{Nothing,Float64}
    incumbent_dual_bound::Union{Nothing,Float64}
    nb_iterations::Int
    has_artificial_vars::Bool   # condition A: art vars active in solution
    colgen_converged::Bool      # condition D: CG has converged
    no_column_added::Bool       # by the last iteration
    subproblem_infeasible::Bool
    ip_pruned::Bool
    master_lp_primal_sol::Union{Nothing,MasterPrimalSolution}
    master_unbounded::Bool      # proved: the LP relaxation is unbounded
end

colgen_phase_output_type(::ColGenWorkspace) = ColGenPhaseOutput

function has_artificial_vars_in_solution(ws::ColGenWorkspace, tol=RC_IMPROVING_TOL)::Bool
    model = master_model(ws.decomp)
    for (_, (s_pos, s_neg)) in ws.eq_art_vars
        MOI.get(model, MOI.VariablePrimal(), s_pos) > tol && return true
        MOI.get(model, MOI.VariablePrimal(), s_neg) > tol && return true
    end
    for (_, s) in ws.leq_art_vars
        MOI.get(model, MOI.VariablePrimal(), s) > tol && return true
    end
    for (_, s) in ws.geq_art_vars
        MOI.get(model, MOI.VariablePrimal(), s) > tol && return true
    end
    return false
end

# Whether a phase that ended without a column to add proves what it ended on. The
# time limit can make any phase the last one.
#
# In Phase 0, artificial variables can be left because they are cheaper than the
# columns.
_is_conclusive(_ws, ::Phase0, _primal_sol, has_art, _dual_bound) = !has_art

# Phase 1 can only prove infeasibility. Artificial variables left do so only if the
# dual bound of their sum does: the tolerance of the solver on a badly scaled row,
# or a pricing solution that does not meet its bound, can leave some for nothing.
function _is_conclusive(ws, ::Phase1, _primal_sol, has_art, dual_bound)
    return has_art && !isnothing(dual_bound) &&
        _sense(ws) * dual_bound > RC_IMPROVING_TOL
end

# Phase 1 found columns for a feasible master, or could not prove that there are
# none: a master infeasible without artificial variables settles nothing.
function _is_conclusive(_ws, ::Phase2, primal_sol, _has_art, _dual_bound)
    return !isnothing(primal_sol)
end

function new_phase_output(
    ::Type{<:ColGenPhaseOutput},
    ws::ColGenWorkspace,
    min_sense,
    phase,
    stage,
    colgen_iter_output::ColGenIterationOutput,
    iteration,
    inc_dual_bound
)
    mlp = colgen_iter_output.master_lp_obj
    bounds_meet = _do_bounds_meet(ws, phase, colgen_iter_output, inc_dual_bound)
    subprob_inf = colgen_iter_output.subproblem_infeasible
    is_unbounded = colgen_iter_output.master_unbounded
    no_column_added = colgen_iter_output.nb_columns_added == 0
    converged   = bounds_meet ||
        (no_column_added && !subprob_inf && !is_unbounded)
    # Read the stored solution, not the master: columns may have been added since
    # the last solve, and some solvers then drop their results. Without a stored
    # solution, the master LP was infeasible and no column was added.
    primal_sol = colgen_iter_output.master_lp_primal_sol
    proves_unbounded = is_unbounded && _proves_unbounded(phase)
    has_art = if is_unbounded
        !proves_unbounded
    elseif isnothing(primal_sol)
        has_artificial_vars_in_solution(ws)
    else
        _has_artificial_vars_in_solution(ws, primal_sol; tol=RC_IMPROVING_TOL)
    end
    converged = converged &&
        _is_conclusive(ws, phase, primal_sol, has_art, inc_dual_bound)
    if phase_id(phase) == 1
        # It bounds the sum of the artificial variables, not the objective.
        inc_dual_bound = nothing
    end
    ip_pruned_flag = _dual_bound_dominated(
        ws, inc_dual_bound, ws.ip_primal_bound
    )
    return ColGenPhaseOutput(
        mlp, inc_dual_bound, iteration, has_art, converged, no_column_added,
        subprob_inf, ip_pruned_flag, colgen_iter_output.master_lp_primal_sol,
        proves_unbounded
    )
end

function next_phase(::ColGenPhaseIterator, ::Phase0, o::ColGenPhaseOutput)
    o.subproblem_infeasible && return nothing
    o.has_artificial_vars   && return Phase1()
    o.colgen_converged      && return nothing
    return Phase2()
end

function next_phase(::ColGenPhaseIterator, ::Phase1, o::ColGenPhaseOutput)
    o.subproblem_infeasible  && return nothing
    !o.has_artificial_vars   && return Phase2()
    o.colgen_converged       && return nothing   # infeasible confirmed
    # Infeasibility not proved: try without the artificial variables.
    return Phase2()
end

function next_phase(::ColGenPhaseIterator, ::Phase2, o::ColGenPhaseOutput)
    o.subproblem_infeasible && return nothing
    o.has_artificial_vars   && error("Artificial variables detected in Phase2")
    o.colgen_converged      && return nothing
    return nothing   # iteration limit — stop rather than loop
end

function next_stage(::ColGenStageIterator, ::ExactStage, ::ColGenPhaseOutput)
    return ExactStage()
end


# ────────────────────────────────────────────────────────────────────────────────────────
# COLGEN OUTPUT
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    ColGenOutput

The result of [`Vertigo.run_col_gen`](@ref) and
[`Vertigo.run_column_generation`](@ref).

Fields:
- `status`: how the run ended, a [`Vertigo.ColGenStatus`](@ref)
- `master_lp_obj`: the value of the last master LP, or `nothing` if the run
  ended without one
- `incumbent_dual_bound`: the best dual bound, or `nothing` if none was proved
- `ip_incumbent`: the best integer solution met on the way, or `nothing`
- `master_lp_primal_sol`: the solution of the last master LP, or `nothing`
- `is_minimization`: the sense of the objective
"""
struct ColGenOutput
    status::ColGenStatus
    master_lp_obj::Union{Nothing,Float64}
    incumbent_dual_bound::Union{Nothing,Float64}
    ip_incumbent::Union{Nothing,MasterIpPrimalSol}
    master_lp_primal_sol::Union{Nothing,MasterPrimalSolution}
    is_minimization::Bool
end

# ── Interface of an algorithm output ─────────────────────────────────────────
# Branch-and-price adds its methods next to `BPOutput`.

"""
    best_integer_solution(output) -> Union{Nothing,MasterIpPrimalSol}

Return the best integer solution an algorithm found, or `nothing`.
"""
best_integer_solution(output::ColGenOutput) = output.ip_incumbent

"""
    best_dual_bound(output) -> Float64

Return the best dual bound an algorithm proved. Without one, it is the infinite
bound that says nothing: `-Inf` in minimization, `Inf` in maximization.
"""
function best_dual_bound(output::ColGenOutput)
    if isnothing(output.incumbent_dual_bound)
        return _inf(output.is_minimization)
    end
    return output.incumbent_dual_bound
end

"""
    explored_node_count(output) -> Int

Return the number of branch-and-price nodes evaluated: 0 for column generation
alone.
"""
explored_node_count(::ColGenOutput) = 0

"""
    moi_termination_status(output) -> MOI.TerminationStatusCode

Return why an algorithm ended, as a statement on the model, not on its master
LP: `MOI.OPTIMAL` means that the best integer solution is proved optimal.

Column generation that ends with the status `optimal` has only solved the master
LP. It is `MOI.OPTIMAL` if an integer solution reaches the dual bound, and
`MOI.OTHER_LIMIT` otherwise.

An unbounded master LP proves the LP relaxation unbounded: the model is
`MOI.DUAL_INFEASIBLE` (unbounded) if an integer solution is known, and
`MOI.INFEASIBLE_OR_UNBOUNDED` otherwise.
"""
function moi_termination_status(output::ColGenOutput)
    solution = best_integer_solution(output)
    # Column generation stops within this distance of the bound.
    if !isnothing(solution) &&
            abs(solution.obj_value - best_dual_bound(output)) < LP_GAP_TOL
        return MOI.OPTIMAL
    end
    status = output.status
    if status == master_infeasible || status == subproblem_infeasible
        return MOI.INFEASIBLE
    elseif status == master_unbounded
        return unbounded_termination_status(solution)
    elseif status == iteration_limit
        return MOI.ITERATION_LIMIT
    elseif status == time_limit
        return MOI.TIME_LIMIT
    end
    # The master LP is solved, the model is not.
    return MOI.OTHER_LIMIT
end

# A feasible integer solution and an unbounded LP relaxation prove the model
# unbounded; without the solution, the model may also be infeasible.
function unbounded_termination_status(integer_solution)
    if isnothing(integer_solution)
        return MOI.INFEASIBLE_OR_UNBOUNDED
    end
    return MOI.DUAL_INFEASIBLE
end

"""
    master_lp_primal_values(output::ColGenOutput) -> Dict{MOI.VariableIndex,Float64}

Return the master variable values at the last master LP solve of the run.
Columns that pricing added after that solve are absent: their value is 0.
"""
function master_lp_primal_values(output::ColGenOutput)
    if isnothing(output.master_lp_primal_sol)
        error("No master LP solution: column generation ended with status $(output.status).")
    end
    return get_variable_values(output.master_lp_primal_sol)
end

colgen_output_type(::ColGenWorkspace) = ColGenOutput

# Whether the dual bound is too far from the master LP value to prove it.
function _has_weak_dual_bound(ws::ColGenWorkspace, p::ColGenPhaseOutput)
    lp_value = p.master_lp_obj
    dual_bound = p.incumbent_dual_bound
    tol = WEAK_DUAL_BOUND_RTOL * max(1.0, abs(lp_value))
    rounded_gap = tightest_bound(ws, lp_value) - tightest_bound(ws, dual_bound)
    return _sense(ws) * (lp_value - dual_bound) > tol && !iszero(rounded_gap)
end

function new_output(
    ::Type{ColGenOutput}, ws::ColGenWorkspace, p::ColGenPhaseOutput
)
    ip = ws.ip_incumbent
    is_min = is_minimization(ws)
    if p.subproblem_infeasible
        return ColGenOutput(
            subproblem_infeasible, nothing, nothing, ip, nothing, is_min
        )
    elseif p.master_unbounded
        return ColGenOutput(
            master_unbounded, nothing, nothing, ip, nothing, is_min
        )
    elseif p.has_artificial_vars && p.colgen_converged
        return ColGenOutput(
            master_infeasible, nothing, nothing, ip, nothing, is_min
        )
    elseif p.ip_pruned
        return ColGenOutput(
            ip_pruned, p.master_lp_obj,
            p.incumbent_dual_bound, ip, p.master_lp_primal_sol, is_min
        )
    elseif p.colgen_converged
        # The last master LP was infeasible although artificial variables
        # relax it: a master constraint has none.
        if isnothing(p.master_lp_primal_sol)
            error("Column generation converged on an infeasible master LP: a master constraint has no artificial variable.")
        end
        status = _has_weak_dual_bound(ws, p) ? weak_dual_bound : optimal
        return ColGenOutput(
            status, p.master_lp_obj,
            p.incumbent_dual_bound, ip, p.master_lp_primal_sol, is_min
        )
    elseif time_limit_reached(ws)
        return ColGenOutput(
            time_limit, p.master_lp_obj,
            p.incumbent_dual_bound, ip, p.master_lp_primal_sol, is_min
        )
    else
        status = p.no_column_added ? weak_dual_bound : iteration_limit
        return ColGenOutput(
            status, p.master_lp_obj,
            p.incumbent_dual_bound, ip, p.master_lp_primal_sol, is_min
        )
    end
end


# ────────────────────────────────────────────────────────────────────────────────────────
# ITERATION LOGGING
# ────────────────────────────────────────────────────────────────────────────────────────

function after_colgen_iteration(
    ::ColGenWorkspace,
    ::MasterLpPhase,
    ::ExactStage,
    colgen_iterations::Int64,
    ::NoStabilization,
    colgen_iter_output::ColGenIterationOutput,
    incumbent_dual_bound,
    ip_primal_sol
)
    # do nothing
end

function is_better_dual_bound(ws::ColGenWorkspace, dual_bound::Float64, incumbent::Float64)
    sense = is_minimization(ws) ? 1 : -1
    return sense * dual_bound > sense * incumbent
end


# ────────────────────────────────────────────────────────────────────────────────────────
# RUN COLUMN GENERATION ENTRY POINTS
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    run_col_gen(decomp, config::ColGenConfig) -> ColGenOutput

Public entry point. Builds a [`ColGenWorkspace`](@ref) from `decomp`
and `config`, then runs column generation.

A decomposition serves a single workspace: an `ArgumentError` is thrown if
`decomp` already has one.
"""
function run_col_gen(decomp, config::ColGenConfig)
    return run_column_generation(_workspace_with_log(decomp, config))
end

function _workspace_with_log(decomp, config::ColGenConfig)
    workspace = ColGenWorkspace(decomp, config)
    return config.silent ? workspace : ColGenLoggerWorkspace(workspace)
end

"""
    run_column_generation(ws::ColGenWorkspace) -> ColGenOutput

Run the column generation algorithm on the given workspace.
"""
function run_column_generation(ws::ColGenWorkspace)
    start_timer!(ws)
    return ColGen.run!(ws, nothing)
end
