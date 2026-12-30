# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.Reformulation: compute_dual_bound_pure_master_contribution,
    project_to_original, _SpSolution

# The contribution of `y` is its reduced cost times the bound that reduced cost
# points to: the lower bound when it is positive, the upper one when negative.
function test_reformulation_pure_master_contribution()
    # Every `assign` dual at 1 + 1e-12 gives `y` the reduced cost -3e-12, the
    # noise a solver leaves on a basic variable.
    noise = 1 + 1e-12
    # (name, bounds of `y`, contribution for the duals 0, 1, 2 and `noise`),
    # that is for the reduced costs 3, 0, -3 and about -3e-12.
    cases = [
        ("lower bound only", y -> set_lower_bound(y, 2), (6.0, 0.0, -Inf, 0.0)),
        ("non-negative", y -> set_lower_bound(y, 0), (0.0, 0.0, -Inf, 0.0)),
        (
            "both bounds",
            y -> (set_lower_bound(y, 2); set_upper_bound(y, 7)),
            (6.0, 0.0, -21.0, 0.0),
        ),
        ("fixed at -2", y -> fix(y, -2), (-6.0, 0.0, 6.0, 0.0)),
        ("fixed at 0", y -> fix(y, 0), (0.0, 0.0, 0.0, 0.0)),
        ("fixed at 4", y -> fix(y, 4), (12.0, 0.0, -12.0, 0.0)),
    ]
    for (name, set_bounds!, expected) in cases
        @testset "[pure_master_contribution] $name" begin
            decomp = build_pure_master_y_decomp(set_bounds!)
            for (dual, value) in zip((0.0, 1.0, 2.0, noise), expected)
                contribution = compute_dual_bound_pure_master_contribution(
                    decomp, _ -> dual
                )
                @test contribution ≈ value atol=1e-10
            end
        end
    end
end

# In maximization, the contribution is the largest of the two bound products.
function test_reformulation_pure_master_contribution_max()
    @testset "[pure_master_contribution] maximization" begin
        decomp = build_pure_master_y_decomp(
            y -> (set_lower_bound(y, 2); set_upper_bound(y, 7)); sense=MOI.MAX_SENSE
        )
        # Reduced costs 3, 0 and -3, by hand: 3 × 7, 0 and -3 × 2.
        for (dual, value) in ((0.0, 21.0), (1.0, 0.0), (2.0, -6.0))
            contribution = compute_dual_bound_pure_master_contribution(
                decomp, _ -> dual
            )
            @test contribution ≈ value atol=1e-10
        end
    end
end

# Issue #177: the hash of a JuMP variable depends on the address of its model,
# so it changes from one run to the next. Here the test chooses the hash.
struct _ProjectionKey
    id::Int
    hash::UInt
end

Base.hash(key::_ProjectionKey, ::UInt) = key.hash

function test_reformulation_projection_order()
    # A `Dict` iterates over these keys by increasing hash.
    for (name, hashes) in [
        ("increasing hashes", UInt[1, 2, 3]),
        ("decreasing hashes", UInt[3, 2, 1])
    ]
        @testset "[project_to_original] order, $name" begin
            sp1 = PricingSubproblemId(1)
            zs = MOI.VariableIndex.(1:3)
            builder = DWReformulationBuilder{_ProjectionKey}(minimize=true)
            add_subproblem!(builder, sp1, 0.0, 0.0, 1.0)
            for (i, z) in enumerate(zs)
                add_sp_variable!(builder, sp1, z, 1.0)
                add_mapping!(builder, _ProjectionKey(i, hashes[i]), sp1, z)
            end
            pool = ColumnPool()
            sol = _SpSolution(sp1, 3.0, [(z, 1.0) for z in zs])
            record_column!(pool, MOI.VariableIndex(101), sp1, sol, 3.0)

            x = project_to_original(build(builder), pool, _ -> 0.5)
            @test [key.id for key in keys(x)] == [1, 2, 3]
        end
    end
end

function test_reformulation_id_order()
    @testset "[reformulation] the order of subproblem ids is that of their values" begin
        ids = Dict(PricingSubproblemId(i) => nothing for i in 1:20)
        values = Dict(i => nothing for i in 1:20)
        @test [id.value for id in keys(ids)] == collect(keys(values))
    end

    @testset "[reformulation] the hash of a row depends on its index and its kind" begin
        row = TaggedCI(3, Vertigo.Reformulation.SAF_EQ)
        @test hash(row, zero(UInt)) == hash(3, hash(0x00, zero(UInt)))
        @test hash(row) != hash(TaggedCI(3, Vertigo.Reformulation.SAF_LEQ))
        @test hash(row) != hash(TaggedCI(4, Vertigo.Reformulation.SAF_EQ))
    end
end

# Three kinds of rows and variable bounds, so that several constraint types are
# read: x is basic, z sits on its bound of 0, the rows `leq` and `eq` are active.
function test_reformulation_read_solutions()
    for sense in (MOI.MIN_SENSE, MOI.MAX_SENSE)
        @testset "[reformulation] solutions and duals match those of the solver, $sense" begin
            sign = sense == MOI.MIN_SENSE ? 1 : -1
            model = Model(HiGHS.Optimizer)
            set_silent(model)
            @variable(model, x >= 0)
            @variable(model, 0 <= y <= 10)
            @variable(model, z >= 0)
            leq = @constraint(model, y <= 3)
            geq = @constraint(model, x >= 1)
            eq = @constraint(model, x + y + z == 8)
            @objective(model, sense, sign * (2x + y + 4z))
            optimize!(model)
            @test termination_status(model) == MOI.OPTIMAL

            backend = JuMP.backend(model)
            # y = 3 is the cheapest, x takes the rest.
            @test get_primal_solution(backend) == Dict(index(x) => 5.0, index(y) => 3.0)
            # One more unit of `eq` costs 2, one of `leq` saves 1, and z costs 4 - 2.
            # A cost is a loss in a maximization.
            @test Vertigo.Reformulation.get_dual_solution(backend) == Dict(
                TaggedCI(index(eq)) => 2.0sign,
                TaggedCI(index(leq)) => -1.0sign,
                TaggedCI(index(LowerBoundRef(z))) => 2.0sign
            )
        end
    end
end
