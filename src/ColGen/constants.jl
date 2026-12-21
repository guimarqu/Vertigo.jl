# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

const INTEGRALITY_TOL = 1e-5
const RC_IMPROVING_TOL = 1e-6
const LP_GAP_TOL = 1e-6
# Relative gap from which column generation without a column to add ends with
# `weak_dual_bound`. Exact pricing leaves a small one: its tolerance, times the
# number of columns.
const WEAK_DUAL_BOUND_RTOL = 1e-4
# Distance above an integer within which a bound is still that integer. The noise
# of a large bound grows with it.
const INTEGER_OBJECTIVE_TOL = 1e-4
const INTEGER_OBJECTIVE_RTOL = 1e-8
# Distance to an integer from which an integer solution disproves
# `integer_objective`, at least INTEGRALITY_TOL times the objective value: the
# noise of a solution is up to INTEGRALITY_TOL on each column value.
const INTEGER_OBJECTIVE_CHECK_TOL = 1e-2

"""
    UnboundedProblemError(message)

Thrown when a pricing subproblem is unbounded: Vertigo does not generate
extreme rays. An unbounded master is a status, `master_unbounded`.
"""
struct UnboundedProblemError <: Exception
    message::String
end

Base.showerror(io::IO, e::UnboundedProblemError) =
    print(io, "UnboundedProblemError: ", e.message)
