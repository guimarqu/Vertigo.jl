# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    CutFamily(
        name, separator;
        level = 1, max_rounds = typemax(Int), max_cuts_per_round = typemax(Int),
        cut_type = nothing
    )

A family of cuts: a separator with a name and settings of its own. Give the
families to [`BranchCutPriceConfig`](@ref) as `cut_families`.

Inputs:
- `name`: a `Symbol`, different for each family of a configuration.
- `separator`: function, or any callable object, called as
  `separator(values, node)`. It returns a vector of [`SeparatedCut`](@ref), of
  [`NonRobustCut`](@ref), or of both.
- `level`: a positive integer, or a function of the [`NodeInfo`](@ref) that
  returns one, or `nothing` to leave the family out at this node. The families of
  level 1 are separated first.
- `max_rounds`: maximum number of calls to the separator per node.
- `max_cuts_per_round`: maximum number of cuts added per call. The most violated
  ones are kept.
- `cut_type`: type of the objects in the [`NonRobustCut`](@ref)s of the family, a
  concrete type, or `nothing` when it returns none. Every subproblem must then be
  priced by a function given to `set_pricer!`.

The cuts must be valid for the whole problem, and not only below the node they are
separated at.

An invalid setting throws an `ArgumentError`.

# Examples

```jldoctest
julia> no_cut(values, node) = [];

julia> family = CutFamily(:cover, no_cut; level = 2, max_cuts_per_round = 10);

julia> (family.name, family.level, family.max_cuts_per_round)
(:cover, 2, 10)
```
"""
struct CutFamily{F,L}
    name::Symbol
    separator::F
    level::L
    max_rounds::Int
    max_cuts_per_round::Int
    cut_type::Union{Nothing,DataType}
    function CutFamily(
        name::Symbol, separator;
        level = 1,
        max_rounds::Int = typemax(Int), max_cuts_per_round::Int = typemax(Int),
        cut_type = nothing
    )
        if !_check_level(name, level)
            _throw_invalid_level(name, level)
        end
        if max_rounds < 1
            throw(ArgumentError("Cut family $name: max_rounds must be at least 1, got $max_rounds."))
        end
        if max_cuts_per_round < 1
            throw(ArgumentError(
                "Cut family $name: max_cuts_per_round must be at least 1, got $max_cuts_per_round."
            ))
        end
        # The pricer gets a vector of this type, and columns their views from it.
        if !isnothing(cut_type) && !isconcretetype(cut_type)
            throw(ArgumentError(
                "Cut family $name: cut_type must be a concrete type, got $cut_type."
            ))
        end
        return new{typeof(separator),typeof(level)}(
            name, separator, level, max_rounds, max_cuts_per_round, cut_type
        )
    end
end

# Whether a level is valid. The value that a function returns is checked at each node.
_check_level(_name, level::Integer) = level >= 1
_check_level(_name, ::Function) = true
_check_level(_name, _level) = false

function _throw_invalid_level(name, level)
    throw(ArgumentError(
        "Cut family $name: the level must be an integer of at least 1, got $level."
    ))
end

_level_at_node(family::CutFamily{<:Any,<:Integer}, _node_info) = family.level

function _level_at_node(family::CutFamily, node_info)
    level = family.level(node_info)
    if isnothing(level)
        return nothing
    end
    if !_check_level(family.name, level)
        _throw_invalid_level(family.name, level)
    end
    return level
end

# The families of a configuration, as a tuple so that each one keeps its type.
function _cut_families(separator, cut_families)
    if isnothing(separator)
        families = Tuple(cut_families)
        if !allunique(family.name for family in families)
            throw(ArgumentError("Two cut families have the same name."))
        end
        return families
    end
    if !isempty(cut_families)
        throw(ArgumentError("Pass either separator or cut_families, not both."))
    end
    return (CutFamily(:separator, separator),)
end

# The types of non-robust cuts that the families declare.
function _declared_cut_types(families)
    return unique(
        family.cut_type for family in families if !isnothing(family.cut_type)
    )
end

# A solver or a ready-made pricer would ignore the duals of these cuts.
function _check_pricers(decomp, cut_types)
    for sp_id in subproblem_ids(decomp)
        if !isempty(cut_types) && !is_priced_by_function(decomp, sp_id)
            throw(ArgumentError(
                "A cut family has non-robust cuts of type $(first(cut_types)), but " *
                "no function prices subproblem $sp_id: give one to `set_pricer!`."
            ))
        end
    end
    return nothing
end

# The levels with a family that has calls left, in increasing order.
function _available_levels(family_levels, calls_left)
    levels = Int[]
    for (level, calls) in zip(family_levels, calls_left)
        if !isnothing(level) && calls > 0
            push!(levels, level)
        end
    end
    return unique!(sort!(levels))
end

_first_level(levels) = isempty(levels) ? nothing : first(levels)

# After a useful round, the master solution has changed: the easy families may
# find cuts again, and they cost less.
function _next_level(level, levels, is_useful)
    if is_useful
        return _first_level(levels)
    end
    position = findfirst(>(level), levels)
    return isnothing(position) ? nothing : levels[position]
end
