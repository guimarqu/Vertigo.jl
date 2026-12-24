# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    DWReformulation{X,M}

Mutable concrete implementation of AbstractDecomposition.

Type parameters:
  - X: original/linking variable identifier type
  - M: variable mapping type (<: AbstractVariableMapping{X})
"""
mutable struct DWReformulation{X,M<:AbstractVariableMapping{X}} <: AbstractDecomposition
    subproblems::Dict{PricingSubproblemId,SubproblemData}
    pure_master_vars::Vector{PureMasterVariableData}
    mapping::M
    pure_master_mapping::Dict{X,_VI}
    coupling_cstrs::Vector{Tuple{TaggedCI,Float64}}
    minimize::Bool
    master_model::Any
    sp_models::Dict{PricingSubproblemId,Any}
    convexity_ub::Dict{PricingSubproblemId,TaggedCI}
    convexity_lb::Dict{PricingSubproblemId,TaggedCI}
    has_workspace::Bool
    # Of the model the decomposition was made from, if it was made from one.
    original_fingerprint::Union{Nothing,UInt}
end

# A workspace changes the master in place, and a second one would not know
# what the first left there.
function _claim_for_workspace!(d::DWReformulation)
    _check_has_no_workspace(d)
    d.has_workspace = true
    return nothing
end

function _check_has_no_workspace(d::DWReformulation)
    if d.has_workspace
        throw(ArgumentError(
            "this decomposition already has a workspace; " *
            "build the decomposition again for each run"
        ))
    end
    return nothing
end

# M⁻¹ hot path
@inline function original_cost(d::DWReformulation, sp_id, sp_var)
    return d.subproblems[sp_id].original_costs[sp_var]
end

@inline function coupling_coefficients(d::DWReformulation, sp_id, sp_var)
    return get_coefficients(d.subproblems[sp_id].coupling_coeffs, sp_var)
end

# M⁻¹ : (sp_id, sp_var) → original var or nothing
mapped_original_var(d::DWReformulation, sp_id, sp_var) =
    _mapped_original_var(d.mapping, sp_id, sp_var)
_mapped_original_var(m::OneToOneMapping, sp_id, sp_var) =
    get(m.inverse, (sp_id, sp_var), nothing)

# M : orig_var → (sp_id, sp_var) or nothing
mapped_subproblem_var(d::DWReformulation, orig_var) =
    _mapped_subproblem_var(d.mapping, orig_var)
_mapped_subproblem_var(m::OneToOneMapping, orig_var) =
    get(m.forward, orig_var, nothing)

# orig_var → pure master variable or nothing
mapped_pure_master_var(d::DWReformulation, orig_var) =
    get(d.pure_master_mapping, orig_var, nothing)

original_variables(d::DWReformulation) = d.mapping.all_orig_vars

orig_var_type(::DWReformulation{X}) where {X} = X

# Subproblem queries
subproblem_ids(d::DWReformulation) = keys(d.subproblems)

function subproblem_variables(d::DWReformulation, sp_id)
    return d.subproblems[sp_id].variables
end

function subproblem_variable_is_integer(d::DWReformulation, sp_id, sp_var)
    return sp_var in d.subproblems[sp_id].integer_variables
end

function subproblem_fixed_cost(d::DWReformulation, sp_id)
    return d.subproblems[sp_id].fixed_cost
end

function convexity_bounds(d::DWReformulation, sp_id)
    sp = d.subproblems[sp_id]
    return (sp.convexity_lb, sp.convexity_ub)
end

setup_variable(d::DWReformulation, sp_id) = d.subproblems[sp_id].setup_variable

function has_setup_variable(d::DWReformulation, sp_id)
    return !isnothing(d.subproblems[sp_id].setup_variable)
end

nb_subproblem_multiplicity(d::DWReformulation, sp_id) = d.subproblems[sp_id].convexity_ub

# Pure master variable queries
pure_master_variables(d::DWReformulation) = d.pure_master_vars
pure_master_cost(::DWReformulation, pmv::PureMasterVariableData) = pmv.cost
pure_master_bounds(::DWReformulation, pmv::PureMasterVariableData) = (pmv.lb, pmv.ub)
pure_master_is_integer(::DWReformulation, pmv::PureMasterVariableData) = pmv.is_integer

"""
    mapped_pure_master_variables(decomp) -> Vector{Pair}

Return the `original variable => pure master variable data` pairs, in the order
of [`pure_master_variables`](@ref). A pure master variable that no original
variable is mapped to is left out.
"""
function mapped_pure_master_variables(d::DWReformulation)
    # The order of the mapping depends on hashes, hence on memory addresses.
    orig_vars = Dict(y_id => orig_var for (orig_var, y_id) in d.pure_master_mapping)
    return [orig_vars[y.id] => y for y in d.pure_master_vars if haskey(orig_vars, y.id)]
end

"""
    integer_pure_master_variables(decomp) -> Vector{Pair}

Return the `original variable => master variable` pairs of the integer pure
master variables, in the order of [`pure_master_variables`](@ref). One that no
original variable is mapped to is left out.
"""
function integer_pure_master_variables(d::DWReformulation)
    return [
        orig_var => y.id for (orig_var, y) in mapped_pure_master_variables(d)
        if y.is_integer
    ]
end

function pure_master_coupling_coefficients(::DWReformulation, pmv::PureMasterVariableData)
    return pmv.coupling_coeffs
end

# Master
coupling_constraints(d::DWReformulation) = d.coupling_cstrs
is_minimization(d::DWReformulation) = d.minimize

# MOI model accessors
"""
    master_model(decomp) -> MOI.ModelLike

Return the master model of `decomp`, or `nothing` before [`set_models!`](@ref)
attaches one.
"""
master_model(d::DWReformulation) = d.master_model

"""
    sp_model(decomp, sp_id)

Return what prices subproblem `sp_id`: its MOI model, or the pricer set with
[`set_pricer!`](@ref).

Throws a `KeyError` if `decomp` has no model for `sp_id`.
"""
sp_model(d::DWReformulation, sp_id) = d.sp_models[sp_id]

"""
    sp_models(decomp) -> Dict{PricingSubproblemId,Any}

Return the models (or pricers) of the subproblems, keyed by subproblem id.

The dictionary is the one `decomp` holds, not a copy: changing it changes the
decomposition.
"""
sp_models(d::DWReformulation) = d.sp_models

"""
    convexity_ub_ci(decomp, sp_id) -> TaggedCI

Return the master row that bounds from above the number of columns of
subproblem `sp_id`.

Throws a `KeyError` if `sp_id` has no such row; see [`has_convexity_ub`](@ref).
"""
convexity_ub_ci(d::DWReformulation, sp_id) = d.convexity_ub[sp_id]

"""
    convexity_lb_ci(decomp, sp_id) -> TaggedCI

Return the master row that bounds from below the number of columns of
subproblem `sp_id`.

Throws a `KeyError` if `sp_id` has no such row; see [`has_convexity_lb`](@ref).
"""
convexity_lb_ci(d::DWReformulation, sp_id) = d.convexity_lb[sp_id]

"""
    has_convexity_ub(decomp, sp_id) -> Bool

Return whether subproblem `sp_id` has an upper convexity row in the master.
"""
has_convexity_ub(d::DWReformulation, sp_id) = haskey(d.convexity_ub, sp_id)

"""
    has_convexity_lb(decomp, sp_id) -> Bool

Return whether subproblem `sp_id` has a lower convexity row in the master.
"""
has_convexity_lb(d::DWReformulation, sp_id) = haskey(d.convexity_lb, sp_id)

"""
    convexity_ub_pairs(decomp) -> Dict{PricingSubproblemId,TaggedCI}

Return the upper convexity row of each subproblem, keyed by subproblem id.
The dictionary is the one `decomp` holds, not a copy.
"""
convexity_ub_pairs(d::DWReformulation) = d.convexity_ub

"""
    convexity_lb_pairs(decomp) -> Dict{PricingSubproblemId,TaggedCI}

Return the lower convexity row of each subproblem, keyed by subproblem id.
The dictionary is the one `decomp` holds, not a copy.
"""
convexity_lb_pairs(d::DWReformulation) = d.convexity_lb

"""
    set_models!(decomp, master, sp_models, conv_ub, conv_lb)

Attach the solver models to `decomp`, replacing any attached before.

Inputs:
- `master`: the master `MOI.ModelLike`, holding the coupling constraints and the
  convexity rows
- `sp_models`: a `Dict{PricingSubproblemId,Any}` from each subproblem to its
  `MOI.ModelLike`
- `conv_ub`, `conv_lb`: `Dict{PricingSubproblemId,TaggedCI}`s from each
  subproblem to its upper and lower convexity rows in `master`; note the upper
  one comes first

Nothing is checked against the decomposition: a missing subproblem or row shows
up only when the solver reaches it. See
[Build a decomposition by hand](@ref) for a complete use.
"""
function set_models!(
    d::DWReformulation, master, sps, conv_ub, conv_lb
)
    d.master_model = master
    d.sp_models = sps
    d.convexity_ub = conv_ub
    d.convexity_lb = conv_lb
    return nothing
end

# Typed specialization: returns OrderedDict{X,Float64} instead of
# OrderedDict{Any,Float64}
function project_to_original(
    decomp::DWReformulation{X}, pool::AbstractColumnPool,
    master_primal_values
) where {X}
    x_values = OrderedDict{X,Float64}()
    for (col_var, rec) in columns(pool)
        λ_val = master_primal_values(col_var)
        iszero(λ_val) && continue
        sp_id = column_sp_id(rec)
        for (sp_var, z_val) in column_nonzero_entries(rec)
            orig_var = mapped_original_var(decomp, sp_id, sp_var)
            if orig_var !== nothing
                x_values[orig_var] = get(
                    x_values, orig_var, 0.0
                ) + z_val * λ_val
            end
        end
    end
    return x_values
end
