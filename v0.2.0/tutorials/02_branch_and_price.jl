# # Proving the integer optimum with branch-and-price
#
# Column generation gives a bound, and an integer solution only when the
# master LP happens to be integral. Branch-and-price searches a tree whose
# every node runs column generation, until an integer solution matches the
# bound. This tutorial assumes the
# [first one](01_column_generation.md).
#
# ## The problem
#
# The same generalized assignment problem, on a real benchmark instance:
# a10100 from the OR-Library class A, 10 machines and 100 tasks. The file has
# the same format as before; it is long, so it is linked rather than shown:
# `test/data/gap/gap_a.zip` in the repository, entry `a10100`.

using JuMP, HiGHS, Vertigo
include(joinpath(@__DIR__, "..", "VertigoDoc.jl")) #hide
data = VertigoDoc.a10100()
size(data.cost)

# !!! details "The model (`VertigoDoc.gap_model`)"
#     ```@example
#     using Markdown; Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "..", "models", "gap_model.jl"), String))) # hide
#     ```
#
# The decomposition is the one of the first tutorial: one subproblem per
# machine. A function builds the model and its decomposition, since each run
# needs its own.

function decompose(data)
    model = VertigoDoc.gap_model(data)
    decomposition, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        assign[_] => master()
        knapsack[k] => subproblem(k)
    end
    return model, decomposition
end
nothing #hide

# ## What column generation leaves open
#
# Column generation alone:

model, decomposition = decompose(data)
optimizer = Vertigo.Optimizer(decomposition, HiGHS.Optimizer, ColGenConfig(silent = true))
set_optimizer(model, optimizer)
optimize!(model)
@assert raw_status(model) == "optimal" #hide
@assert isapprox(objective_bound(model), 1360; atol = 1e-4) #hide
solution_summary(model)

# The bound is 1360. An integer solution comes only by luck, when a master LP
# solution along the way happens to be integral, and that changes from one run
# to the next. Without one that reaches the bound, the status is
# `OTHER_LIMIT`, and nothing proves that 1360 can be reached.
#
# ## Branch-and-price
#
# [`Vertigo.Optimizer`](@ref) runs branch-and-price when it gets a
# [`BranchCutPriceConfig`](@ref); `log_level = 1` prints one line per node:

model, decomposition = decompose(data)
config = BranchCutPriceConfig(log_level = 1)
optimizer = Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config)
set_optimizer(model, optimizer)
optimize!(model)
@assert termination_status(model) == MOI.OPTIMAL #hide
@assert objective_value(model) ≈ 1360 #hide
nothing #hide

# Each node runs column generation with the columns of the nodes before it,
# then, if it cannot be closed, tries to build an integer solution from its
# columns and branches on a fractional variable `x[k, t]`. The number of
# nodes varies from one run to the next.
#
# The result:

solution_summary(model)

# `OPTIMAL`: an integer solution of value 1360 exists, and the bound proves
# that none is better. `node_count` is the number of nodes evaluated.
#
# ## Reading the assignment
#
# `value` works as with any solver. The number of tasks of each machine:

x = model[:x]
@assert sum(value.(x)) ≈ 100 #hide
[round(Int, sum(value.(x[k, :]))) for k in axes(x, 1)]

# The model is solved as it was when decomposed: after a change, decompose it
# again.
#
# ## Stopping early
#
# On a hard instance you may want an answer within limits. With a node limit,
# the search stops with status `NODE_LIMIT`, the best solution found (if
# any) and a valid bound, unless it proves the optimum before. The heuristic that builds integer solutions from
# the columns is turned off here, to show the search without it:

config = BranchCutPriceConfig(node_limit = 2, rmp_heuristic = false)
model, decomposition = decompose(data)
optimizer = Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config)
set_optimizer(model, optimizer)
optimize!(model)
@assert termination_status(model) in (MOI.NODE_LIMIT, MOI.OPTIMAL) #hide
solution_summary(model)

# `time_limit` works the same way, in seconds. The other settings of the
# search — which node to explore next, how to branch — are on
# [Branch-cut-and-price](@ref).
#
# ## What you have, and what is next
#
# Column generation gave the bound 1360, and an integer solution only by luck;
# branch-and-price searched for one of 1360 and proved it optimal.
#
# Next, [identical machines](03_identical_machines.md): when several blocks
# are copies of each other, there is no need to price them one by one.
