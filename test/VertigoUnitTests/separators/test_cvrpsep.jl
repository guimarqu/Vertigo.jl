# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo: ROUNDED_CAPACITY, FRAMED_CAPACITY, STRENGTHENED_COMB, MULTISTAR
using Vertigo.Separators: EdgeCut, _edge_flows, _separated_cut

const ROOT_NODE = Vertigo.NodeInfo{Symbol}(0, 1, [])

_activity(cut, point) = sum(c * get(point, var, 0.0) for (var, c) in cut.coefficients)

# The depot is vertex 1. Coefficients counted by hand: one per set that the edge
# crosses, times b, minus a for an edge between the connectors and the satellites.
function test_cvrpsep_cut_translation()
    edge_of = Dict(
        :depot_2 => (1, 2), :e23 => (2, 3), :e24 => (2, 4), :e34 => (3, 4),
        :e35 => (3, 5), :e45 => (4, 5)
    )
    cases = [
        ("capacity", EdgeCut([BitSet([2, 3])], 4.0),
            Dict(:depot_2 => 1.0, :e24 => 1.0, :e34 => 1.0, :e35 => 1.0)),
        ("framed", EdgeCut([BitSet([2, 3, 4]), BitSet([2, 3]), BitSet([4])], 4.0),
            Dict(:depot_2 => 2.0, :e24 => 2.0, :e34 => 2.0, :e35 => 2.0, :e45 => 2.0)),
        # The depot is in the first tooth.
        ("comb", EdgeCut([BitSet([2, 3, 4]), BitSet([1, 2]), BitSet([3, 5])], 4.0),
            Dict(:depot_2 => 1.0, :e23 => 2.0, :e24 => 1.0, :e34 => 1.0, :e35 => 1.0, :e45 => 2.0)),
        ("multistar", EdgeCut([BitSet([2, 3])], 2.0, 1.0, BitSet([3]), BitSet([4]), 4.0),
            Dict(:depot_2 => 2.0, :e24 => 2.0, :e34 => 1.0, :e35 => 2.0)),
    ]
    for (name, edge_cut, coefficients) in cases
        @testset "[cvrpsep] coefficients of a $name cut" begin
            cut = _separated_cut(edge_cut, edge_of)
            @test cut.coefficients == coefficients
            @test cut.set == MOI.GreaterThan(4.0)
        end
    end

    @testset "[cvrpsep] variables of the same edge are added up" begin
        flows = _edge_flows(
            Dict(:out => (1, 2), :back => (1, 2), :e23 => (2, 3)), Dict(:out => 0.5, :back => 0.25)
        )
        @test flows == Dict((1, 2) => 0.75, (2, 3) => 0.0)
    end
end

function test_cvrpsep_rounded_capacity()
    # One route visits three customers of demand 6 with a capacity of 10. They need
    # ⌈18 / 10⌉ = 2 vehicles, so 4 edges must leave them, and the point has 2.
    for (depot, customers) in [(1, [2, 3, 4]), (3, [1, 2, 4]), (4, [1, 2, 3])]
        @testset "[cvrpsep] overloaded route, depot $depot" begin
            a, b, c = customers
            edge_of = Dict(
                :start => (depot, a), :ab => (a, b), :bc => (c, b), :finish => (c, depot),
                :depot_b => (depot, b), :ac => (a, c)
            )
            point = Dict(:start => 1.0, :ab => 1.0, :bc => 1.0, :finish => 1.0)
            demand = [i == depot ? 0 : 6 for i in 1:4]
            separate = CVRPSEPSeparator(ROUNDED_CAPACITY, edge_of, demand, 10; depot)
            cuts = separate(point, ROOT_NODE)
            all_customers = Dict(:start => 1.0, :finish => 1.0, :depot_b => 1.0)
            @test any(cuts) do cut
                cut.coefficients == all_customers && cut.set == MOI.GreaterThan(4.0)
            end
            for inequality in (FRAMED_CAPACITY, STRENGTHENED_COMB, MULTISTAR)
                other = CVRPSEPSeparator(inequality, edge_of, demand, 10; depot)
                @test isempty(other(point, ROOT_NODE))
            end
        end
    end

    @testset "[cvrpsep] no cut on an empty set" begin
        # The point of https://github.com/kaist-comet/CVRPSEP.jl/issues/2, where CVRPSEP
        # returns 8 cuts, 3 of them x(S : S) <= -1 with S empty: 0 >= 2, which has no
        # solution. The report writes the depot as 1 or as 26; here it is always 1.
        demand = [0, 7, 13, 19, 26, 3, 5, 9, 16, 16, 12, 19, 23, 20, 8, 19, 2, 12, 17, 9,
            11, 18, 29, 3, 6]
        heads = [18, 19, 7, 8, 11, 19, 14, 22, 10, 13, 21, 13, 25, 7, 9, 19, 14, 11, 18,
            20, 19, 20, 11, 21, 12, 21, 20, 21, 16, 17, 24, 18, 23, 24, 1]
        tails = [1, 1, 2, 2, 2, 2, 3, 3, 4, 4, 4, 5, 5, 6, 6, 6, 7, 8, 8, 8, 9, 9, 10,
            10, 11, 11, 12, 12, 15, 15, 16, 17, 22, 23, 25]
        flows = [0.9309968849488324, 0.06900311505116816, 0.14049084632704056, 1.0,
            0.016285661708204776, 0.8432234919647551, 1.0, 1.0, 0.9731703206860758, 1.0,
            0.026829679313924215, 1.0, 1.0, 0.8595091536729594, 0.9837143382917957,
            0.15677650803524487, 1.0, 0.016285661708204557, 0.06900311505116763,
            0.9147112232406278, 0.9309968849488318, 0.08528877675937252, 0.026829679313924326,
            1.0, 0.9837143382917954, 0.9568846589778711, 1.0, 0.016285661708204557, 1.0, 1.0,
            1.0, 1.0, 0.9999999999999989, 1.0, 1.0]
        edges = collect(zip(tails, heads))
        separate = CVRPSEPSeparator(
            ROUNDED_CAPACITY, Dict(edge => edge for edge in edges), demand, 200
        )
        cuts = separate(Dict(zip(edges, flows)), ROOT_NODE)
        @test length(cuts) == 5
        @test all(cut -> !isempty(cut.coefficients), cuts)
    end
end

function test_cvrpsep_invalid_data()
    @testset "[cvrpsep] invalid data is rejected" begin
        edge_of = Dict(:a => (1, 2), :b => (2, 3))
        build(edge_of, demand; kwargs...) =
            CVRPSEPSeparator(ROUNDED_CAPACITY, edge_of, demand, 10; kwargs...)
        @test_throws "the depot 4" build(edge_of, [0, 5, 5]; depot = 4)
        @test_throws "customer 3 must be an integer" build(edge_of, [0, 5, 2.5])
        @test_throws "customer 2 must be an integer" build(edge_of, [0, 0, 5])
        @test_throws "customer 3 must be an integer" build(edge_of, [0, 5, 11])
        @test_throws "c has the ends (2, 2)" build(Dict(:c => (2, 2)), [0, 5, 5])
        @test_throws "c has the ends (1, 4)" build(Dict(:c => (1, 4)), [0, 5, 5])
        # The demand of the depot is not read, and integral floats are accepted.
        @test build(edge_of, [99.0, 5.0, 5.0]).demand == [0, 5, 5]
    end

    @testset "[cvrpsep] minimum load of a route" begin
        # Total demand 15, capacity 10.
        min_load(; kwargs...) = CVRPSEPSeparator(
            STRENGTHENED_COMB, Dict(:a => (1, 2)), [0, 8, 7], 10; kwargs...
        ).min_load
        @test min_load() == 0
        @test min_load(max_routes = 2) == 5
        @test min_load(max_routes = 3) == 0
    end
end

# Instance A-n32-k5 of Augerat et al., from CVRPLIB. The depot is vertex 1.
const A_N32_K5_COORDINATES = [
    (82, 76), (96, 44), (50, 5), (49, 8), (13, 7), (29, 89), (58, 30), (84, 39), (14, 24),
    (2, 39), (3, 82), (5, 10), (98, 52), (84, 25), (61, 59), (1, 65), (88, 51), (91, 2),
    (19, 32), (93, 3), (50, 93), (98, 14), (5, 42), (42, 9), (61, 62), (9, 97), (80, 55),
    (57, 69), (23, 15), (20, 70), (85, 60), (98, 5)
]
const A_N32_K5_DEMAND = [
    0, 19, 21, 6, 19, 7, 12, 16, 6, 16, 8, 14, 21, 16, 3, 22, 18, 19, 1, 24, 8, 12, 4, 8,
    24, 24, 2, 20, 15, 2, 14, 9
]
# The optimal solution of CVRPLIB, of cost 784.
const A_N32_K5_ROUTES = [
    [22, 32, 20, 18, 14, 8, 27], [13, 2, 17, 31], [28, 25],
    [30, 19, 9, 10, 23, 16, 11, 26, 6, 21], [15, 29, 12, 5, 24, 3, 4, 7]
]

# Cutting planes on the arc LP. An invalid cut would remove the known optimum, and
# a misread one would not be violated.
function test_cvrpsep_cutting_planes()
    V = eachindex(A_N32_K5_DEMAND)
    arcs = [(i, j) for i in V for j in V if i != j]
    distance((i, j)) =
        round(hypot((A_N32_K5_COORDINATES[i] .- A_N32_K5_COORDINATES[j])...))
    lp = Model(HiGHS.Optimizer)
    set_silent(lp)
    @variable(lp, x[arcs] >= 0)
    @objective(lp, Min, sum(distance(a) * x[a] for a in arcs))
    for i in V
        visits = i == 1 ? 5 : 1
        @constraint(lp, sum(x[a] for a in arcs if a[1] == i) == visits)
        @constraint(lp, sum(x[a] for a in arcs if a[2] == i) == visits)
    end
    optimum = Dict{VariableRef,Float64}()
    for route in A_N32_K5_ROUTES, a in zip([1; route], [route; 1])
        optimum[x[a]] = 1.0
    end
    edge_of = Dict(x[a] => a for a in arcs)
    separators = [
        inequality => CVRPSEPSeparator(inequality, edge_of, A_N32_K5_DEMAND, 100; max_routes = 5)
        for inequality in (ROUNDED_CAPACITY, FRAMED_CAPACITY, STRENGTHENED_COMB, MULTISTAR)
    ]
    nb_cuts = Dict(inequality => 0 for (inequality, _) in separators)

    @testset "[cvrpsep] cuts of A-n32-k5 are valid and violated" begin
        @test sum(distance(a) for a in arcs if haskey(optimum, x[a])) ≈ 784 atol=1e-6
        for (_, separate) in separators
            @test isempty(separate(optimum, ROOT_NODE))
        end
        for _ in 1:15
            optimize!(lp)
            @test termination_status(lp) == MOI.OPTIMAL
            point = Dict(var => value(var) for var in keys(edge_of))
            for (inequality, separate) in separators, cut in separate(point, ROOT_NODE)
                nb_cuts[inequality] += 1
                @test _activity(cut, optimum) >= cut.set.lower - 1e-6
                @test _activity(cut, point) < cut.set.lower - 1e-6
                @constraint(lp, sum(c * var for (var, c) in cut.coefficients) in cut.set)
            end
        end
        optimize!(lp)
        @test termination_status(lp) == MOI.OPTIMAL
        @test objective_value(lp) <= 784 + 1e-6
    end
    @testset "[cvrpsep] $inequality cuts are found" for (inequality, nb) in nb_cuts
        @test nb > 0
    end
end

function test_cvrpsep()
    test_cvrpsep_cut_translation()
    test_cvrpsep_rounded_capacity()
    test_cvrpsep_invalid_data()
    test_cvrpsep_cutting_planes()
end
