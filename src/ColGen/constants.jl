# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

const DUAL_CONSISTENCY_TOL = 1e-4
const INTEGRALITY_TOL = 1e-5
const RC_IMPROVING_TOL = 1e-6
const LP_GAP_TOL = 1e-6
# Distance above an integer within which a bound is still that integer. A dual
# bound is only verified up to DUAL_CONSISTENCY_TOL.
const INTEGER_OBJECTIVE_TOL = DUAL_CONSISTENCY_TOL
# Distance to an integer from which an integer solution disproves
# `integer_objective`. Larger than the numerical noise of a solution: up to
# INTEGRALITY_TOL on each column value, times the cost of the column.
const INTEGER_OBJECTIVE_CHECK_TOL = 1e-2

"""
    UnboundedProblemError(message)

Thrown when the master or a subproblem is unbounded.
"""
struct UnboundedProblemError <: Exception
    message::String
end

Base.showerror(io::IO, e::UnboundedProblemError) =
    print(io, "UnboundedProblemError: ", e.message)
