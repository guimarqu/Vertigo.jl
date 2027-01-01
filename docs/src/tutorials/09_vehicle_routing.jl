# # Vehicle routing with ready-made cuts
#
# Vertigo gives you cuts for vehicle routing: the inequalities of the CVRPSEP
# library, with [`CVRPSEPSeparator`](@ref). This tutorial solves a small
# problem without them, then with them. It assumes the tutorials on
# [identical machines](03_identical_machines.md),
# [pricing](05_custom_pricer.md) and [cuts](06_cuts.md).
#
# The library is in a package of its own, `CVRPSEP_jll`, to install once with
# `Pkg.add("CVRPSEP_jll")`. Loading it makes the separator available:

using JuMP, HiGHS, Vertigo
using CVRPSEP_jll

# ## The problem
#
# Identical vehicles of capacity ``Q`` start from a depot, visit customers and
# come back. Each customer ``i`` has a demand ``d_i`` and is visited exactly once.
# With ``x_{ka} = 1`` when vehicle ``k`` uses arc ``a``, the total distance is
# minimal:
#
# ```math
# \begin{aligned}
# \min\ & \sum_{k, a} c_a\, x_{ka} \\
# \text{s.t.}\ & \sum_k \sum_{a \text{ enters } i} x_{ka} = 1 && \text{for each customer } i \\
# & \text{the arcs of vehicle } k \text{ form a route of load at most } Q && \text{for each vehicle } k \\
# & x \text{ binary}
# \end{aligned}
# ```
#
# Six customers; vertex 1 is the depot. The distances are Euclidean, rounded:

coordinates = [(6, 5), (3, 5), (0, 0), (12, 9), (12, 1), (8, 0), (9, 6)]
demand = [0, 5, 2, 3, 3, 4, 2]
capacity = 10
customers = 2:7
arcs = [(i, j) for i in 1:7 for j in 1:7 if i != j]
distance((i, j)) = round(hypot((coordinates[i] .- coordinates[j])...))
nothing #hide

# ## The decomposition
#
# A block is a vehicle, and a column is a route. The vehicles are identical, so one
# block stands for all of them. The pricing function below builds the routes: the
# model does not need to describe them, and only has the constraint of the master.

function routing_model()
    vehicle = identical(:vehicles, length(customers))
    model = Model()
    @variable(model, x[k in vehicle, a in arcs], Bin)
    @constraint(model, visit[i in customers],
        sum(x[k, a] for k in vehicle, a in arcs if a[2] == i) == 1)
    @objective(model, Min, sum(distance(a) * x[k, a] for k in vehicle, a in arcs))
    return model
end
nothing #hide

# With six customers, every route can be listed. Pricing is then a search in this
# list; a real problem needs a shortest path algorithm with resource constraints.

function all_routes()
    routes = Vector{Int}[]
    to_extend = [[i] for i in customers]
    while !isempty(to_extend)
        route = pop!(to_extend)
        push!(routes, route)
        for i in setdiff(customers, route)
            if sum(demand[route]) + demand[i] <= capacity
                push!(to_extend, [route; i])
            end
        end
    end
    return routes
end

arcs_of(route) = collect(zip([1; route], [route; 1]))
columns_of_routes = [findall(in(arcs_of(route)), arcs) for route in all_routes()]
length(columns_of_routes)

# Each column lists the positions of its arcs in `arcs`. The function returns the
# route of least reduced cost:

function cheapest_route(query)
    reduced_cost(column) = sum(query.costs[column])
    best = argmin(reduced_cost, columns_of_routes)
    return OracleAnswer([[a => 1.0 for a in best]], reduced_cost(best))
end

function decompose()
    model = routing_model()
    x = model[:x]
    decomposition, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        visit[_] => master()
    end
    variables = [x[k, a] for k in axes(x, 1) for a in arcs]
    set_pricer!(cheapest_route, decomposition, variables)
    return model, decomposition
end

function solve!(model, decomposition, config)
    optimizer = Vertigo.Optimizer(decomposition, HiGHS.Optimizer, config)
    set_optimizer(model, optimizer)
    optimize!(model)
    return optimizer
end
nothing #hide

# ## The bound without cuts

model, decomposition = decompose()
solve!(model, decomposition, BranchCutPriceConfig(node_limit = 1, rmp_heuristic = false))
@assert isapprox(objective_bound(model), 45; atol = 1e-4) #hide
objective_bound(model)

# The optimum is 47, so the search has to branch.
#
# ## The cuts
#
# Take a set ``S`` of customers. Their demand needs at least
# ``\lceil d(S) / Q \rceil`` vehicles, and each one enters ``S`` and leaves it. With
# ``\delta(S)`` the edges that have one end in ``S``, this is the **rounded capacity
# inequality**:
#
# ```math
# \sum_k x_k(\delta(S)) \ge 2 \left\lceil \frac{d(S)}{Q} \right\rceil
# ```
#
# The master can break it, because it can use half of a route. The separator looks for
# the sets ``S`` where it does. It needs the edge of each variable, the demands and
# the capacity. The two directions of an edge count together, and the separator adds
# them up:

function capacity_cuts(model)
    x = model[:x]
    edge_of = Dict(x[k, a] => a for k in axes(x, 1) for a in arcs)
    return CutFamily(:capacity,
        CVRPSEPSeparator(Vertigo.ROUNDED_CAPACITY, edge_of, demand, capacity))
end

model, decomposition = decompose()
optimizer = solve!(model, decomposition,
    BranchCutPriceConfig(cut_families = [capacity_cuts(model)]))
@assert termination_status(model) == MOI.OPTIMAL #hide
@assert isapprox(objective_value(model), 47; atol = 1e-4) #hide
@assert optimizer.output.nodes_explored == 1 #hide
solution_summary(model)

# The cuts close the gap, and the search ends at the root:

statistics = optimizer.output.cut_statistics[:capacity]
@assert statistics.cuts > 0 #hide
(nodes = optimizer.output.nodes_explored, cuts = statistics.cuts,
    bound_gain = round(statistics.root_bound_gain; digits = 2))

# ## The routes
#
# `value(x[k, a])` throws, because the block stands for several vehicles. The routes are
# in the columns of the best solution, as in
# [the solution of each copy](03_identical_machines.md#The-solution-of-each-copy). Take
# the arcs of each column, and follow them from the depot:

using Vertigo.Branching: bp_pool
using Vertigo.Reformulation: mapped_original_var

function follow(used_arcs)
    next = Dict(used_arcs)
    route = [next[1]]
    while next[last(route)] != 1
        push!(route, next[last(route)])
    end
    return route
end

function read_routes(model, decomposition, optimizer)
    x = model[:x]
    arc_of = Dict(x[k, a] => a for k in axes(x, 1) for a in arcs)
    pool_columns = columns(bp_pool(optimizer.workspace.ws))
    routes = Vector{Int}[]
    for (column_variable, nb_vehicles) in optimizer.output.incumbent.non_zero_integral
        column = pool_columns[column_variable]
        used_arcs = [
            arc_of[mapped_original_var(decomposition, column_sp_id(column), variable)]
            for (variable, value) in column_nonzero_entries(column) if value > 0.5
        ]
        append!(routes, fill(follow(used_arcs), nb_vehicles))
    end
    return routes
end
routes = read_routes(model, decomposition, optimizer)
@assert sort(reduce(vcat, routes)) == customers #hide
@assert all(route -> sum(demand[route]) <= capacity, routes) #hide
@assert sum(distance(a) for route in routes for a in arcs_of(route)) == 47 #hide
routes

# Two vehicles are used. `bp_pool`, `mapped_original_var` and the fields of the optimizer
# are internal, and may change.
#
# ## On your own model
#
# - The cuts are valid when there is one depot, when each customer is visited **exactly
#   once**, and when a route carries at most ``Q``. Vertigo does not check it.
#   Other constraints on the routes, such as time windows, do not matter.
# - The demands and the capacity are integers. Scale them if they are not.
# - If the depot is not vertex 1, pass `depot`.
# - Three other inequalities are available, each in a family of its own: see
#   [Ready-made separators](@ref), which also says when to add them.
