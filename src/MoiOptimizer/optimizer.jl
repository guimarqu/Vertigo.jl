# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    Optimizer(decomp, sub_optimizer, config)

Return an optimizer that solves the decomposition `decomp`, by
branch-cut-and-price or by column generation alone. Give it to the JuMP model
`decomp` comes from with `set_optimizer(original_model, optimizer)`:
`optimize!`, `value` and the other JuMP functions then work on that model.

Inputs:
- `decomp`: a decomposition that no workspace uses yet; set its pricers before
- `sub_optimizer`: the default solver, of the master and of the subproblems that
  have no pricer, as `JuMP.set_optimizer` takes it; `nothing` keeps the solvers these
  models already have
- `config`: a [`BranchCutPriceConfig`](@ref) for branch-cut-and-price, a
  [`ColGenConfig`](@ref) for column generation alone

Column generation alone computes a bound, `objective_bound`, and may meet
integer solutions on the way: `value` reads the best one, if any. The
termination status is `OPTIMAL` only if that solution reaches the bound. If
column generation converged without it, the status is `OTHER_LIMIT`: the bound
is valid, but the model is not solved.

`set_optimizer` throws an `ArgumentError` if the model is not the one `decomp`
comes from.

The parameters set on `master_model(decomp)` and `sp_models(decomp)` are kept,
except the raw parameters, which depend on the solver: pass them with
`sub_optimizer`.

An optimizer solves the model as it was when decomposed, and a
branch-cut-and-price runs once. To solve again, or after a change of the model,
decompose again: `optimize!` throws an `ArgumentError` otherwise.

`value` throws on a variable of an `identical` block of several copies, which
has one value per copy.

A decomposition built by hand with other keys than JuMP variables has no JuMP
model. Use the optimizer itself, and the keys as variables:

```julia
optimizer = Vertigo.Optimizer(decomp, HiGHS.Optimizer, BranchCutPriceConfig())
MOI.optimize!(optimizer)
MOI.get(optimizer, MOI.VariablePrimal(), key)
```

# Examples

```jldoctest
using JuMP, HiGHS, Vertigo

cost = [3 1 4; 2 5 1]
original_model = Model()
@variable(original_model, x[k in 1:2, t in 1:3], Bin)
@constraint(original_model, assign[t in 1:3], sum(x[:, t]) == 1)
@constraint(original_model, capacity[k in 1:2], sum(x[k, :]) <= 2)
@objective(original_model, Min, sum(cost .* x))

decomp, _ = @dantzig_wolfe original_model begin
    x[k, _] => subproblem(k)
    assign[_] => master()
    capacity[k] => subproblem(k)
end
optimizer = Vertigo.Optimizer(decomp, HiGHS.Optimizer, BranchCutPriceConfig())

set_optimizer(original_model, optimizer)
optimize!(original_model)
(termination_status(original_model), objective_value(original_model), value(x[1, 2]))

# output

(OPTIMAL, 4.0, 1.0)
```
"""
mutable struct Optimizer{
    X,D<:DWReformulation{X},W
} <: MOI.AbstractOptimizer
    decomposition::D
    workspace::W
    output::Union{Nothing,BPOutput,ColGenOutput}
    # The incumbent: the nonzero values of the subproblem variables, by
    # original variable, and of the master variables.
    subproblem_values::Dict{X,Float64}
    master_values::Dict{MOI.VariableIndex,Float64}
end

function Optimizer(
    decomp::DWReformulation{X}, sub_optimizer,
    config::Union{BranchCutPriceConfig,ColGenConfig}
) where {X}
    # A workspace in use would lose its models.
    _check_has_no_workspace(decomp)
    _set_sub_optimizer!(decomp, sub_optimizer)
    workspace = _workspace(decomp, config)
    return Optimizer(
        decomp, workspace, nothing,
        Dict{X,Float64}(), Dict{MOI.VariableIndex,Float64}()
    )
end

# ── What differs between the two algorithms ──────────────────────────────

_workspace(decomp, config::BranchCutPriceConfig) = BranchCutPriceWorkspace(decomp, config)
_workspace(decomp, config::ColGenConfig) = ColGen._workspace_with_log(decomp, config)

_run!(workspace::BranchCutPriceWorkspace) = run_branch_and_price(workspace)
_run!(colgen_workspace) = run_column_generation(colgen_workspace)

_column_pool(workspace::BranchCutPriceWorkspace) = bp_pool(workspace.ws)
_column_pool(colgen_workspace) = bp_pool(colgen_workspace)

_incumbent(output::BPOutput) = output.incumbent
_incumbent(output::ColGenOutput) = output.ip_incumbent

_node_count(output::BPOutput) = Int64(output.nodes_explored)
_node_count(::ColGenOutput) = Int64(0)

_dual_bound(output::BPOutput, _decomp) = output.best_dual_bound

function _dual_bound(output::ColGenOutput, decomp)
    if isnothing(output.incumbent_dual_bound)
        return is_minimization(decomp) ? -Inf : Inf
    end
    return output.incumbent_dual_bound
end

# ── Solvers of the master and the subproblems ────────────────────────────

_set_sub_optimizer!(_decomp, ::Nothing) = nothing

function _set_sub_optimizer!(decomp, sub_optimizer)
    master = _with_optimizer(master_model(decomp), sub_optimizer)
    subproblems = Dict{PricingSubproblemId,Any}(
        sp_id => _with_optimizer(model, sub_optimizer)
        for (sp_id, model) in sp_models(decomp)
    )
    decomp.master_model = master
    decomp.sp_models = subproblems
    return nothing
end

# A new cache layer over the same model: the type of the former one may only
# accept its own solver. The indices do not change.
function _with_optimizer(model::MOI.Utilities.CachingOptimizer, sub_optimizer)
    solver = MOI.instantiate(sub_optimizer; with_bridge_type = Float64)
    return MOI.Utilities.CachingOptimizer(model.model_cache, solver)
end

function _with_optimizer(model::MOI.ModelLike, _sub_optimizer)
    throw(ArgumentError(
        "cannot change the solver of a $(nameof(typeof(model))): pass " *
        "`nothing` as `sub_optimizer` to keep it"
    ))
end

# A pricer solves the subproblem itself.
_with_optimizer(pricer, _sub_optimizer) = pricer

# ── JuMP model the decomposition comes from ──────────────────────────────

function _original_model(decomp::DWReformulation{JuMP.VariableRef})
    return JuMP.owner_model(first(original_variables(decomp)))
end

# With other keys than JuMP variables, there is none.
_original_model(_decomp) = nothing

# JuMP takes a function that builds an optimizer. This one is already built, for
# a single model.
function JuMP.set_optimizer(model::JuMP.Model, optimizer::Optimizer)
    if _original_model(optimizer.decomposition) !== model
        throw(ArgumentError(
            "this optimizer solves the decomposition of another model"
        ))
    end
    # Without bridges: they would renumber variables and constraints.
    return JuMP.set_optimizer(model, () -> optimizer; add_bridges = false)
end

# When the model is decomposed again, its optimizer is this one, which cannot
# solve the master and the subproblems.
DML._unwrap_optimizer(::Optimizer) = nothing

# JuMP asks before it accepts a change of the model. Accept it: `optimize!`
# explains why the changed model cannot be solved.
MOI.supports_constraint(
    ::Optimizer, ::Type{<:MOI.AbstractFunction}, ::Type{<:MOI.AbstractSet}
) = true
MOI.supports(::Optimizer, ::MOI.ObjectiveFunction) = true

MOI.is_empty(optimizer::Optimizer) = isnothing(optimizer.output)

function MOI.empty!(optimizer::Optimizer)
    optimizer.output = nothing
    empty!(optimizer.subproblem_values)
    empty!(optimizer.master_values)
    return nothing
end

# ── Solve ────────────────────────────────────────────────────────────────

# JuMP calls this method with the original model. The decomposition already
# holds its data: nothing is copied, and the indices stay the same.
function MOI.optimize!(optimizer::Optimizer, original::MOI.ModelLike)
    fingerprint = optimizer.decomposition.original_fingerprint
    if !isnothing(fingerprint) && fingerprint != _model_fingerprint(original)
        throw(ArgumentError(
            "the model changed after it was decomposed: " *
            "decompose it and build the optimizer again"
        ))
    end
    MOI.optimize!(optimizer)
    return MOI.Utilities.identity_index_map(original), false
end

function MOI.optimize!(optimizer::Optimizer)
    output = _run!(optimizer.workspace)
    if !isnothing(_incumbent(output))
        _record_incumbent!(optimizer, _incumbent(output))
    end
    optimizer.output = output
    return nothing
end

function _record_incumbent!(optimizer, incumbent)
    # Column generation can run again, and its incumbent change.
    optimizer.master_values = merge(
        Dict{MOI.VariableIndex,Float64}(incumbent.non_zero_integral),
        Dict(incumbent.non_zero_continuous)
    )
    optimizer.subproblem_values = project_to_original(
        optimizer.decomposition, _column_pool(optimizer.workspace),
        var -> get(optimizer.master_values, var, 0.0)
    )
    return nothing
end

# ── Results ──────────────────────────────────────────────────────────────

MOI.get(::Optimizer, ::MOI.SolverName) = "Vertigo"

function MOI.get(optimizer::Optimizer, ::MOI.TerminationStatus)
    if isnothing(optimizer.output)
        return MOI.OPTIMIZE_NOT_CALLED
    end
    return _termination_status(optimizer.output, optimizer.decomposition)
end

function _termination_status(output::BPOutput, _decomp)
    status = output.status
    if status == BranchCutPrice.OPTIMAL
        return MOI.OPTIMAL
    elseif status == BranchCutPrice.INFEASIBLE
        return MOI.INFEASIBLE
    elseif status == BranchCutPrice.NODE_LIMIT
        return MOI.NODE_LIMIT
    elseif status == BranchCutPrice.TIME_LIMIT
        return MOI.TIME_LIMIT
    end
    # BRANCHING_INCOMPLETE: no MOI status says that no branching rule applies.
    return MOI.OTHER_LIMIT
end

function _termination_status(output::ColGenOutput, decomp)
    incumbent = output.ip_incumbent
    # Column generation stops within this distance of the bound.
    if !isnothing(incumbent) &&
            abs(incumbent.obj_value - _dual_bound(output, decomp)) < ColGen.LP_GAP_TOL
        return MOI.OPTIMAL
    end
    status = output.status
    if status == ColGen.master_infeasible || status == ColGen.subproblem_infeasible
        return MOI.INFEASIBLE
    elseif status == ColGen.iteration_limit
        return MOI.ITERATION_LIMIT
    elseif status == ColGen.time_limit
        return MOI.TIME_LIMIT
    end
    # The master LP is solved, the model is not.
    return MOI.OTHER_LIMIT
end

function MOI.get(optimizer::Optimizer, ::MOI.RawStatusString)
    return isnothing(optimizer.output) ? "" : string(optimizer.output.status)
end

function MOI.get(optimizer::Optimizer, ::MOI.ResultCount)
    output = optimizer.output
    return isnothing(output) || isnothing(_incumbent(output)) ? 0 : 1
end

function MOI.get(optimizer::Optimizer, attr::MOI.PrimalStatus)
    has_result = attr.result_index <= MOI.get(optimizer, MOI.ResultCount())
    return has_result ? MOI.FEASIBLE_POINT : MOI.NO_SOLUTION
end

MOI.get(::Optimizer, ::MOI.DualStatus) = MOI.NO_SOLUTION

function MOI.get(optimizer::Optimizer, attr::MOI.ObjectiveValue)
    MOI.check_result_index_bounds(optimizer, attr)
    return _incumbent(optimizer.output).obj_value
end

function MOI.get(optimizer::Optimizer, attr::MOI.ObjectiveBound)
    if isnothing(optimizer.output)
        throw(MOI.GetAttributeNotAllowed(attr, "`optimize!` was not called."))
    end
    return _dual_bound(optimizer.output, optimizer.decomposition)
end

function MOI.get(optimizer::Optimizer, attr::MOI.NodeCount)
    if isnothing(optimizer.output)
        throw(MOI.GetAttributeNotAllowed(attr, "`optimize!` was not called."))
    end
    return _node_count(optimizer.output)
end

function MOI.get(
    optimizer::Optimizer{X}, attr::MOI.VariablePrimal, var::X
) where {X}
    MOI.check_result_index_bounds(optimizer, attr)
    decomp = optimizer.decomposition
    sp_location = mapped_subproblem_var(decomp, var)
    if !isnothing(sp_location)
        sp_id, _ = sp_location
        _check_single_copy(decomp, sp_id, attr, var)
        return get(optimizer.subproblem_values, var, 0.0)
    end
    master_var = mapped_pure_master_var(decomp, var)
    if isnothing(master_var)
        throw(ArgumentError("$var is not a variable of the decomposition"))
    end
    return get(optimizer.master_values, master_var, 0.0)
end

function MOI.get(
    optimizer::Optimizer{JuMP.VariableRef}, attr::MOI.VariablePrimal,
    index::MOI.VariableIndex
)
    var = JuMP.VariableRef(_original_model(optimizer.decomposition), index)
    return MOI.get(optimizer, attr, var)
end

# The sum over the copies would not be a solution of the subproblem.
function _check_single_copy(decomp, sp_id, attr, var)
    _, upper_multiplicity = convexity_bounds(decomp, sp_id)
    if upper_multiplicity > 1
        throw(MOI.GetAttributeNotAllowed(
            attr,
            "$var stands for up to $(Int(upper_multiplicity)) identical " *
            "copies, each with its own value."
        ))
    end
    return nothing
end
