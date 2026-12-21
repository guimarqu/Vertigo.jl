# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    DWReformulationBuilder{X}

Incrementally builds an immutable DWReformulation from problem data.
"""
mutable struct DWReformulationBuilder{X}
    minimize::Bool
    sp_variables::Dict{PricingSubproblemId,Vector{_VI}}
    sp_original_costs::Dict{PricingSubproblemId,Dict{_VI,Float64}}
    sp_integer_variables::Dict{PricingSubproblemId,Set{_VI}}
    sp_coupling_entries::Dict{PricingSubproblemId,Vector{Tuple{_VI,TaggedCI,Float64}}}
    sp_fixed_costs::Dict{PricingSubproblemId,Float64}
    sp_conv_bounds::Dict{PricingSubproblemId,Tuple{Float64,Float64}}
    sp_setup_variables::Dict{PricingSubproblemId,_VI}
    pm_vars::Vector{PureMasterVariableData}
    pm_coupling_accum::Dict{_VI,Vector{CouplingEntry}}
    pm_data_accum::Dict{_VI,Tuple{Float64,Float64,Float64,Bool}}
    forward_map::Dict{X,Tuple{PricingSubproblemId,_VI}}
    inverse_map::Dict{Tuple{PricingSubproblemId,_VI},X}
    all_orig_vars_set::Set{X}
    pm_map::Dict{X,_VI}
    coupling_cstrs::Vector{Tuple{TaggedCI,Float64}}
end

function DWReformulationBuilder{X}(; minimize::Bool=true) where {X}
    return DWReformulationBuilder{X}(
        minimize,
        Dict{PricingSubproblemId,Vector{_VI}}(),
        Dict{PricingSubproblemId,Dict{_VI,Float64}}(),
        Dict{PricingSubproblemId,Set{_VI}}(),
        Dict{PricingSubproblemId,Vector{Tuple{_VI,TaggedCI,Float64}}}(),
        Dict{PricingSubproblemId,Float64}(),
        Dict{PricingSubproblemId,Tuple{Float64,Float64}}(),
        Dict{PricingSubproblemId,_VI}(),
        PureMasterVariableData[],
        Dict{_VI,Vector{CouplingEntry}}(),
        Dict{_VI,Tuple{Float64,Float64,Float64,Bool}}(),
        Dict{X,Tuple{PricingSubproblemId,_VI}}(),
        Dict{Tuple{PricingSubproblemId,_VI},X}(),
        Set{X}(),
        Dict{X,_VI}(),
        Tuple{TaggedCI,Float64}[]
    )
end

"""
    add_subproblem!(builder, sp_id, fixed_cost, conv_lb, conv_ub)

Declare subproblem `sp_id`, before adding its variables.

Inputs:
- `sp_id`: a `PricingSubproblemId`
- `fixed_cost`: the cost of every column of `sp_id`, added to that of its variables
- `conv_lb`, `conv_ub`: the bounds on the number of columns of `sp_id` in a
  master solution

Declaring `sp_id` a second time discards the variables and the coupling
coefficients added to it. See [Build a decomposition by hand](@ref).
"""
function add_subproblem!(
    b::DWReformulationBuilder{X},
    sp_id::PricingSubproblemId,
    fixed_cost::Float64,
    conv_lb::Float64,
    conv_ub::Float64
) where {X}
    b.sp_variables[sp_id] = _VI[]
    b.sp_original_costs[sp_id] = Dict{_VI,Float64}()
    b.sp_integer_variables[sp_id] = Set{_VI}()
    b.sp_coupling_entries[sp_id] = Tuple{_VI,TaggedCI,Float64}[]
    b.sp_fixed_costs[sp_id] = fixed_cost
    b.sp_conv_bounds[sp_id] = (conv_lb, conv_ub)
    return nothing
end

"""
    add_sp_variable!(builder, sp_id, sp_var, orig_cost, is_integer=true)

Add variable `sp_var` to subproblem `sp_id`, with its cost in the original
objective.

Pass `is_integer=false` for a continuous variable: branch-and-price never
branches on it, and accepts a solution in which it is fractional.

Branch-and-price may accept the weighted average of several columns of a
subproblem as a solution, when every integer variable is integral in that
average. The average must then satisfy the subproblem. This always holds when
the constraints are linear, or when all the declared variables are binary.

It can fail otherwise. Example: a subproblem packs circles in a square. If
the positions are declared, averaging two packings can make circles overlap.
Declare only which circles are packed, and keep the positions in the pricer.
"""
function add_sp_variable!(
    b::DWReformulationBuilder, sp_id::PricingSubproblemId,
    sp_var::_VI, orig_cost::Float64, is_integer::Bool=true
)
    push!(b.sp_variables[sp_id], sp_var)
    b.sp_original_costs[sp_id][sp_var] = orig_cost
    if is_integer
        push!(b.sp_integer_variables[sp_id], sp_var)
    end
    return nothing
end

"""
    add_coupling_coefficient!(builder, sp_id, sp_var, cstr_id, coeff)

Set the coefficient `coeff` of subproblem variable `sp_var` in the master
constraint `cstr_id`.

Inputs:
- `sp_var`: a variable added to `sp_id` with [`add_sp_variable!`](@ref)
- `cstr_id`: the `MOI.ConstraintIndex` of the constraint in the master model
- `coeff`: a `Float64`

[`build`](@ref) keeps the coefficients of the added variables only: one given
for another variable, or for an undeclared subproblem, is dropped without an
error. Throws an error if `cstr_id` is not a `ScalarAffineFunction` or
`VariableIndex` in `EqualTo`, `LessThan` or `GreaterThan`.
"""
function add_coupling_coefficient!(
    b::DWReformulationBuilder, sp_id::PricingSubproblemId,
    sp_var::_VI, cstr_id, coeff::Float64
)
    tagged = TaggedCI(cstr_id)
    push!(get!(Vector{Tuple{_VI,TaggedCI,Float64}}, b.sp_coupling_entries, sp_id), (sp_var, tagged, coeff))
    return nothing
end

"""
    add_setup_variable!(builder, sp_id, sp_var, conv_lb_id, conv_ub_id)

Declare `sp_var` the setup variable of subproblem `sp_id`: its value is the
column's coefficient in the convexity rows `conv_lb_id` and `conv_ub_id`,
in place of the implicit setup variable `y_k = 1`.

Inputs:
- `sp_var`: a variable already added with [`add_sp_variable!`](@ref)
- `conv_lb_id`, `conv_ub_id`: the master convexity rows of `sp_id`

The cost of `sp_var` replaces the fixed cost: [`build`](@ref) rejects a
subproblem with both a setup variable and a nonzero fixed cost.

Throws an error if `sp_var` was not added to `sp_id`, or if `sp_id` already has
a setup variable.
"""
function add_setup_variable!(
    b::DWReformulationBuilder, sp_id::PricingSubproblemId,
    sp_var::_VI, conv_lb_id, conv_ub_id
)
    if haskey(b.sp_setup_variables, sp_id)
        error("Subproblem $sp_id already has a setup variable.")
    end
    # `build` reads the coupling coefficients of the added variables only: the
    # two convexity coefficients of any other one would be lost.
    if !(sp_var in b.sp_variables[sp_id])
        error(
            "Variable $sp_var is not in subproblem $sp_id: " *
            "add it with `add_sp_variable!` before declaring it a setup variable."
        )
    end
    b.sp_setup_variables[sp_id] = sp_var
    add_coupling_coefficient!(b, sp_id, sp_var, conv_lb_id, 1.0)
    add_coupling_coefficient!(b, sp_id, sp_var, conv_ub_id, 1.0)
    return nothing
end

"""
    add_mapping!(builder, orig_var, sp_id, sp_var)

Declare that subproblem variable `sp_var` of `sp_id` is the original variable
`orig_var`, the key of type `X` of the builder that solutions in the original
variables are given in.

Each original variable maps to one subproblem variable, and each subproblem
variable to one original variable; a second mapping of either fails an
`@assert`. See [Build a decomposition by hand](@ref).
"""
function add_mapping!(
    b::DWReformulationBuilder{X}, orig_var::X,
    sp_id::PricingSubproblemId, sp_var::_VI
) where {X}
    @assert !haskey(b.forward_map, orig_var) "Duplicate forward mapping for $orig_var"
    @assert !haskey(b.inverse_map, (sp_id, sp_var)) "Duplicate inverse mapping for ($sp_id, $sp_var)"
    b.forward_map[orig_var] = (sp_id, sp_var)
    b.inverse_map[(sp_id, sp_var)] = orig_var
    push!(b.all_orig_vars_set, orig_var)
    return nothing
end

"""
    add_pure_master_variable!(builder, y_id, cost, lb, ub, is_integer)

Declare `y_id`, a variable of the master model that belongs to no subproblem, as
a pure master variable.

Inputs:
- `y_id`: its `MOI.VariableIndex` in the master model
- `cost`: its cost in the original objective
- `lb`, `ub`: its bounds
- `is_integer`: whether branch-and-price must make it integral

Declaring `y_id` a second time replaces its data and discards the coefficients
added with [`add_pure_master_coupling!`](@ref).
"""
function add_pure_master_variable!(
    b::DWReformulationBuilder,
    y_id::_VI,
    cost::Float64,
    lb::Float64,
    ub::Float64,
    is_integer::Bool
)
    b.pm_data_accum[y_id] = (cost, lb, ub, is_integer)
    b.pm_coupling_accum[y_id] = CouplingEntry[]
    return nothing
end

"""
    add_pure_master_coupling!(builder, y_id, cstr_id, coeff)

Set the coefficient `coeff` of the pure master variable `y_id` in the master
constraint `cstr_id`, an `MOI.ConstraintIndex`.

Throws a `KeyError` if `y_id` was not declared with
[`add_pure_master_variable!`](@ref), and an error if `cstr_id` is not of a
type [`add_coupling_coefficient!`](@ref) accepts.
"""
function add_pure_master_coupling!(
    b::DWReformulationBuilder, y_id::_VI, cstr_id,
    coeff::Float64
)
    push!(b.pm_coupling_accum[y_id], CouplingEntry(TaggedCI(cstr_id), coeff))
    return nothing
end

"""
    add_pure_master_mapping!(builder, orig_var, y_id)

Declare that the pure master variable `y_id` is the original variable
`orig_var`, so that a solution given in the original variables can hold it.
"""
function add_pure_master_mapping!(
    b::DWReformulationBuilder{X}, orig_var::X, y_id::_VI
) where {X}
    if haskey(b.pm_map, orig_var) || haskey(b.forward_map, orig_var)
        error("Original variable $orig_var is already mapped.")
    end
    b.pm_map[orig_var] = y_id
    return nothing
end

"""
    add_coupling_constraint!(builder, cstr_id, rhs)

Declare the master constraint `cstr_id`, an `MOI.ConstraintIndex`, as a coupling
constraint with right-hand side `rhs`. The convexity rows are not declared here:
they are passed to [`set_models!`](@ref).

Throws an error if `cstr_id` is not of a type
[`add_coupling_coefficient!`](@ref) accepts. See
[Build a decomposition by hand](@ref).
"""
function add_coupling_constraint!(
    b::DWReformulationBuilder, cstr_id, rhs::Float64
)
    push!(b.coupling_cstrs, (TaggedCI(cstr_id), rhs))
    return nothing
end

function _build_coupling_coefficients(
    variables::Vector{_VI},
    raw_entries::Vector{Tuple{_VI,TaggedCI,Float64}}
)
    entries = CouplingEntry[]
    offsets = Dict{_VI,UnitRange{Int}}()

    grouped = Dict{_VI,Vector{Tuple{TaggedCI,Float64}}}()
    for (sp_var, cstr_id, coeff) in raw_entries
        grp = get!(Vector{Tuple{TaggedCI,Float64}}, grouped, sp_var)
        push!(grp, (cstr_id, coeff))
    end

    # Build CSR in variable-list order (deterministic).
    # Each slice sorted by TaggedCI for merge-based RC computation.
    for sp_var in variables
        haskey(grouped, sp_var) || continue
        range_start = length(entries) + 1
        for (cstr_id, coeff) in grouped[sp_var]
            push!(entries, CouplingEntry(cstr_id, coeff))
        end
        sort!(@view(entries[range_start:end]); by = e -> e.constraint_id)
        offsets[sp_var] = range_start:length(entries)
    end

    return CouplingCoefficients(entries, offsets)
end

"""
    build(builder) -> DWReformulation

Return the decomposition declared in `builder`. It has no solver models yet:
attach them with [`set_models!`](@ref).

Throws an error if a subproblem has both a setup variable and a nonzero fixed
cost. See [Build a decomposition by hand](@ref).
"""
function build(b::DWReformulationBuilder{X}) where {X}
    subproblems = Dict{PricingSubproblemId,SubproblemData}()

    for sp_id in keys(b.sp_variables)
        variables = b.sp_variables[sp_id]
        original_costs = b.sp_original_costs[sp_id]
        raw_entries = get(
            b.sp_coupling_entries, sp_id,
            Tuple{_VI,TaggedCI,Float64}[]
        )
        coupling_coeffs = _build_coupling_coefficients(
            variables, raw_entries
        )
        conv_lb, conv_ub = b.sp_conv_bounds[sp_id]
        setup_variable = get(b.sp_setup_variables, sp_id, nothing)
        fixed_cost = b.sp_fixed_costs[sp_id]
        if !isnothing(setup_variable) && !iszero(fixed_cost)
            error(
                "Subproblem $sp_id has a setup variable and a fixed cost " *
                "$fixed_cost: the cost of the setup variable is its fixed cost."
            )
        end

        subproblems[sp_id] = SubproblemData(
            variables, original_costs, b.sp_integer_variables[sp_id],
            coupling_coeffs,
            fixed_cost, conv_lb, conv_ub, setup_variable
        )
    end

    pm_vars = PureMasterVariableData[]
    for (y_id, (cost, lb, ub, is_int)) in b.pm_data_accum
        coeffs = get(b.pm_coupling_accum, y_id, CouplingEntry[])
        push!(pm_vars, PureMasterVariableData(y_id, cost, lb, ub, is_int, coeffs))
    end

    mapping = OneToOneMapping(
        b.forward_map,
        b.inverse_map,
        collect(b.all_orig_vars_set)
    )

    return DWReformulation(
        subproblems, pm_vars, mapping, b.pm_map, b.coupling_cstrs, b.minimize,
        nothing,
        Dict{PricingSubproblemId,Any}(),
        Dict{PricingSubproblemId,TaggedCI}(),
        Dict{PricingSubproblemId,TaggedCI}(),
        false,
        nothing
    )
end
