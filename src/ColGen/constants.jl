# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

const DUAL_CONSISTENCY_TOL = 1e-4
const INTEGRALITY_TOL = 1e-5
const RC_IMPROVING_TOL = 1e-6
const LP_GAP_TOL = 1e-6
# Distance above an integer within which a bound is still that integer. A dual
# bound is only verified up to DUAL_CONSISTENCY_TOL, and the noise of a large one
# grows with it.
const INTEGER_OBJECTIVE_TOL = DUAL_CONSISTENCY_TOL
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
