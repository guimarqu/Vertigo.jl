# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    CutScope

Where the cuts of a [`CutFamily`](@ref) are active.

- `GLOBAL_SCOPE`: at every node of the tree, whichever node they were separated at.
- `SUBTREE_SCOPE`: at the node they were separated at and its descendants only.
"""
@enum CutScope begin
    GLOBAL_SCOPE
    SUBTREE_SCOPE
end

"""
    CutFamily(
        name, separator;
        scope = GLOBAL_SCOPE, level = 1,
        max_rounds = typemax(Int), max_cuts_per_round = typemax(Int)
    )

A family of cuts: a separator with a name and settings of its own. Give the
families to [`BranchCutPriceConfig`](@ref) as `cut_families`.

Inputs:
- `name`: a `Symbol`, different for each family of a configuration.
- `separator`: function, or any callable object, called as
  `separator(values, node)`. It returns a vector of [`SeparatedCut`](@ref).
- `scope`: where the cuts are active; see [`CutScope`](@ref).
- `level`: a positive integer, or a function of the [`NodeInfo`](@ref) that
  returns one, or `nothing` to leave the family out at this node. The families of
  level 1 are separated first.
- `max_rounds`: maximum number of calls to the separator per node.
- `max_cuts_per_round`: maximum number of cuts added per call. The most violated
  ones are kept.

The cuts must be valid for the whole problem, whatever their scope.

An invalid setting throws an `ArgumentError`.
"""
struct CutFamily{F,L}
    name::Symbol
    separator::F
    scope::CutScope
    level::L
    max_rounds::Int
    max_cuts_per_round::Int
    function CutFamily(
        name::Symbol, separator;
        scope::CutScope = GLOBAL_SCOPE, level = 1,
        max_rounds::Int = typemax(Int), max_cuts_per_round::Int = typemax(Int)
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
        return new{typeof(separator),typeof(level)}(
            name, separator, scope, level, max_rounds, max_cuts_per_round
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
