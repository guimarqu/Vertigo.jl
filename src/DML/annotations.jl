# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

struct SubproblemAnnotation
    id::Any
end

struct MasterAnnotation
end

# A subproblem variable whose value is the column's coefficient in the
# convexity rows of its subproblem.
struct SetupAnnotation
    id::Any
end

"""
    dantzig_wolfe_subproblem(id)

Assign a variable or a constraint to the subproblem `id`. Return it from the
annotation function given to [`dantzig_wolfe_decomposition`](@ref), which calls
it as `dw_annotation(Val(name), indices...)` for each object of the model. Same
as `subproblem(id)` in [`@dantzig_wolfe`](@ref).
"""
dantzig_wolfe_subproblem(id) = SubproblemAnnotation(id)

"""
    dantzig_wolfe_master()

Assign a variable or a constraint to the master. Return it from the annotation
function given to [`dantzig_wolfe_decomposition`](@ref). Same as `master()` in
[`@dantzig_wolfe`](@ref).
"""
dantzig_wolfe_master() = MasterAnnotation()

"""
    dantzig_wolfe_setup(id)

Assign a variable to the subproblem `id` as its setup variable. Return it from
the annotation function given to [`dantzig_wolfe_decomposition`](@ref). Same as
`setup(id)` in [`@dantzig_wolfe`](@ref), which states what a setup variable must
satisfy.
"""
dantzig_wolfe_setup(id) = SetupAnnotation(id)
