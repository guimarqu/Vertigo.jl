```@meta
CurrentModule = Vertigo
```

# Installation

Add Vertigo, with JuMP and a solver for the master LP and the pricing
problems. The examples of this site use HiGHS, which is open source:

```julia
using Pkg
Pkg.add("Vertigo")
Pkg.add(["JuMP", "HiGHS"])
```

Vertigo needs a solver that returns dual values for the master LP and solves
the subproblems as integer programs. A commercial solver works the same way:
pass it to [`Vertigo.Optimizer`](@ref) instead of `HiGHS.Optimizer`.

The [cuts for vehicle routing](@ref "Ready-made separators") need one more package,
which is optional: `Pkg.add("CVRPSEP_jll")`.

Check the installation by solving the [Quickstart](@ref) model.
