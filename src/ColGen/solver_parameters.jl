# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    _choose_simplex_from_basis!(optimizer)

Let the solver of the master choose between primal and dual simplex at each
solve, unless the user chose.

A column added to the master leaves its last basis primal feasible but not dual
feasible: primal simplex starts from it, while dual simplex, the default of
HiGHS, has to restore dual feasibility first. After branching it is the other
way round. Solvers other than HiGHS keep their own default.
"""
_choose_simplex_from_basis!(_optimizer) = nothing

function _choose_simplex_from_basis!(optimizer::MOI.Utilities.CachingOptimizer)
    return _choose_simplex_from_basis!(optimizer.optimizer)
end

function _choose_simplex_from_basis!(optimizer::MOI.Bridges.LazyBridgeOptimizer)
    return _choose_simplex_from_basis!(optimizer.model)
end

function _choose_simplex_from_basis!(optimizer::HiGHS.Optimizer)
    if !haskey(optimizer.options, "simplex_strategy")
        MOI.set(optimizer, MOI.RawOptimizerAttribute("simplex_strategy"), 0)
    end
    return nothing
end

"""
    _choose_exact_pricing!(optimizer)

Make the solver of a subproblem close its gap, unless the user chose one.

HiGHS stops a MIP at a relative gap of 1e-4 by default. The bound of the pricing
then stays below its solution, and so does the dual bound of the master: a node
whose solution is optimal cannot be closed. Solvers other than HiGHS keep their
own default.
"""
_choose_exact_pricing!(_optimizer) = nothing

function _choose_exact_pricing!(optimizer::MOI.Utilities.CachingOptimizer)
    return _choose_exact_pricing!(optimizer.optimizer)
end

function _choose_exact_pricing!(optimizer::MOI.Bridges.LazyBridgeOptimizer)
    return _choose_exact_pricing!(optimizer.model)
end

function _choose_exact_pricing!(optimizer::HiGHS.Optimizer)
    for gap in ("mip_rel_gap", "mip_abs_gap")
        if !haskey(optimizer.options, gap)
            MOI.set(optimizer, MOI.RawOptimizerAttribute(gap), 0.0)
        end
    end
    return nothing
end
