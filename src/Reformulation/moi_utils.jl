# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

const ZERO_TOL = 1e-8

"""
    get_primal_solution(model) -> Dict{MOI.VariableIndex,Float64}

Extract the primal variable values from a solved MOI model.
Returns a sparse dictionary — entries with `abs(val) <= ZERO_TOL`
are skipped.

The caller is responsible for ensuring the model has a valid primal
solution before calling this function.
"""
function get_primal_solution(model)
    result = Dict{MOI.VariableIndex,Float64}()
    variables = MOI.get(model, MOI.ListOfVariableIndices())
    values = MOI.get(model, MOI.VariablePrimal(), variables)
    for (var, val) in zip(variables, values)
        if abs(val) > ZERO_TOL
            result[var] = val
        end
    end
    return result
end

"""
    get_dual_solution(model) -> Dict{TaggedCI,Float64}

Extract constraint dual values from a solved MOI model.
Returns a sparse dictionary — zeros are skipped. Small duals are kept:
one of 1e-8 counts on a row whose right-hand side is large.
Duals are sign-normalized so that positive values
always mean "tightening the constraint increases the objective"
regardless of the optimization sense.

The caller is responsible for ensuring the model has a valid dual
solution before calling this function.
"""
function get_dual_solution(model)
    result = Dict{TaggedCI,Float64}()
    sense = MOI.get(
        model, MOI.ObjectiveSense()
    ) == MOI.MAX_SENSE ? -1 : 1
    for (F, S) in MOI.get(
        model, MOI.ListOfConstraintTypesPresent()
    )
        _add_duals!(result, model, F, S, sense)
    end
    return result
end

# A function of its own: `F` and `S` are only known at run time, and here the
# compiler has a version of the loop for each pair.
function _add_duals!(result, model, ::Type{F}, ::Type{S}, sense) where {F,S}
    constraints = MOI.get(model, MOI.ListOfConstraintIndices{F,S}())
    duals = MOI.get(model, MOI.ConstraintDual(), constraints)
    for (ci, dual) in zip(constraints, duals)
        if !iszero(dual)
            result[TaggedCI(ci)] = sense * dual
        end
    end
    return nothing
end

# ────────────────────────────────────────────────────────────────────────────────────────
# MODEL FINGERPRINT
# ────────────────────────────────────────────────────────────────────────────────────────

"""
    _model_fingerprint(model) -> UInt

Hash of the variables, constraints and objective of `model`, to tell whether it
changed since it was decomposed. Names, start values and solver parameters do
not count.
"""
function _model_fingerprint(model::MOI.ModelLike)
    h = hash(MOI.get(model, MOI.ListOfVariableIndices()))
    for (F, S) in MOI.get(model, MOI.ListOfConstraintTypesPresent())
        h = _hash_constraints(model, F, S, h)
    end
    F = MOI.get(model, MOI.ObjectiveFunctionType())
    h = _hash_function(MOI.get(model, MOI.ObjectiveFunction{F}()), h)
    return hash(MOI.get(model, MOI.ObjectiveSense()), h)
end

function _hash_constraints(model, ::Type{F}, ::Type{S}, h) where {F,S}
    for ci in MOI.get(model, MOI.ListOfConstraintIndices{F,S}())
        func = MOI.get(model, MOI.ConstraintFunction(), ci)
        set = MOI.get(model, MOI.ConstraintSet(), ci)
        h = hash(set, _hash_function(func, hash(ci, h)))
    end
    return h
end

# The default hash of a mutable function is the one of its address.
_hash_function(func::_SAF, h) = hash(func.terms, hash(func.constant, h))
_hash_function(func, h) = hash(func, h)
