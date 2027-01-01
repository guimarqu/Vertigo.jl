# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.ColGen: ActiveNonRobustCut, declare_cut_type!, compute_reduced_costs!,
    update_reduced_costs!, column_reduced_cost, _insert_column!, check_misprice,
    _lagrangian_subgradient, setup_reformulation!
using Vertigo: active_cuts
using Vertigo.BranchCutPrice: _add_cut!, _new_violated_cuts, _separated_point, _violation

# 1 for a solution with two of the items or more: `floor(number of items / 2)`.
struct _PairCut
    items::Vector{Int}
end

Vertigo.non_robust_cut_coefficient(cut::_PairCut, taken::Vector{Bool}) =
    count(taken[cut.items]) ÷ 2

# 1 for a solution that is not empty. Its view is a number, not a vector.
struct _UseCut end

Vertigo.non_robust_cut_coefficient(::_UseCut, nb_items::Int) = nb_items > 0 ? 1 : 0

# A solution in the format of the pricer. `calls` records what Vertigo reads.
struct _ItemSet
    items::Vector{Int}
    reduced_cost::Union{Nothing,Float64}
    calls::Vector{Any}
end

_ItemSet(items, reduced_cost = nothing) = _ItemSet(items, reduced_cost, [])

Vertigo.pricer_reduced_cost(set::_ItemSet) = set.reduced_cost

function Vertigo.sparse_solution(set::_ItemSet)
    push!(set.calls, :sparse)
    return [i => 1.0 for i in set.items]
end

function Vertigo.column_repr_for_non_robust_cut(::Type{_PairCut}, set::_ItemSet)
    push!(set.calls, _PairCut)
    return [i in set.items for i in 1:3]
end

function Vertigo.column_repr_for_non_robust_cut(::Type{_UseCut}, set::_ItemSet)
    push!(set.calls, _UseCut)
    return length(set.items)
end

# Subproblem 1 of `_oracle_instance`, whose variables cost 1 each, priced by a
# function that records its queries and returns `answer`. The master has a cut
# on the items 1, 2, 3 and another on 1, 2, both <= 1, and no `_UseCut`.
function _cut_instance(answer; sense = MIN_SENSE, config = ColGenConfig())
    decomp, sp_map, x, _ = _oracle_instance(; sense)
    queries = OracleQuery[]
    set_pricer!(decomp, [x[1, j] for j in 1:3]) do query
        push!(queries, query)
        return answer
    end
    ws = ColGenWorkspace(decomp, config)
    declare_cut_type!(ws, _PairCut)
    declare_cut_type!(ws, _UseCut)
    set = sense == MIN_SENSE ? MOI.LessThan(1.0) : MOI.GreaterThan(1.0)
    rows = map(([1, 2, 3], [1, 2])) do items
        row = TaggedCI(MOI.add_constraint(
            master_model(decomp), zero(MOI.ScalarAffineFunction{Float64}), set
        ))
        push!(ws.non_robust_cuts[_PairCut], ActiveNonRobustCut(row, _PairCut(items)))
        row
    end
    return (; ws, sp_id = sp_map[1], rows, queries)
end

# The dual of each cover row, and the one of each cut. At 2, a variable costs -1.
function _cut_duals(instance, cover, σ)
    rows = get_master(instance.ws).coupling_constraint_ids
    duals = Dict{TaggedCI,Float64}(row => cover for row in rows)
    merge!(duals, Dict(zip(instance.rows, σ)))
    return _make_dual_sol(0.0, duals; cc_ids = rows)
end

# Price subproblem 1 at `priced_duals`, as the column generation loop does.
function _price_with_cuts(instance, priced_duals, master_duals = priced_duals)
    (; ws, sp_id) = instance
    update_reduced_costs!(ws, Phase0(), compute_reduced_costs!(ws, Phase0(), priced_duals))
    sp = PricingSubproblem(sp_model(ws.decomp, sp_id))
    optimizer = get_pricing_subprob_optimizer(ExactStage(), sp)
    return optimize_pricing_problem!(ws, sp_id, sp, optimizer, master_duals, true)
end

function test_non_robust_cuts_query()
    @testset "[non_robust_cuts] the pricer receives the duals its costs come from" begin
        instance = _cut_instance(OracleAnswer([], 0.0))
        # Smoothing prices at other duals than those of the master LP.
        _price_with_cuts(
            instance, _cut_duals(instance, 2.0, (-0.5, 0.0)),
            _cut_duals(instance, 5.0, (-4.0, -4.0))
        )
        query = only(instance.queries)
        @test query.costs == [-1.0, -1.0, -1.0]
        # The second cut has a dual of 0.
        (cut, σ) = only(@inferred active_cuts(query, _PairCut))
        @test cut.items == [1, 2, 3]
        @test σ == -0.5
        @test isempty(active_cuts(query, _UseCut))
        @test_throws ArgumentError active_cuts(query, Int)
    end
end

function test_non_robust_cuts_value()
    # Items 1 and 2 cost -1 each and are in both cuts: -2 + 3 + 0.5 = 1.5 in
    # minimization. In maximization, they bring -1 each: -2 - 3 - 0.5 = -5.5.
    cases = [("minimization", MIN_SENSE, (-3.0, -0.5), 1.5),
        ("maximization", MAX_SENSE, (3.0, 0.5), -5.5)]
    for (name, sense, σ, value) in cases
        @testset "[non_robust_cuts] value of a solution, $name" begin
            set = _ItemSet([1, 2])
            instance = _cut_instance(OracleAnswer([set], value); sense)
            result = _price_with_cuts(instance, _cut_duals(instance, 2.0, σ))
            @test result.primal_bound ≈ value atol=1e-10
            @test only(result.primal_sols).solution.obj_value ≈ value atol=1e-10
            # No cut of the other type has a dual.
            @test set.calls == [:sparse, _PairCut]
        end
    end
end

function test_non_robust_cuts_reads()
    @testset "[non_robust_cuts] nothing is read from a column that does not improve" begin
        # -2 + 3 = 1.
        set = _ItemSet([1, 2], 1.0)
        instance = _cut_instance(OracleAnswer([set], 1.0))
        duals = _cut_duals(instance, 2.0, (-3.0, 0.0))
        column = only(_price_with_cuts(instance, duals).primal_sols)
        @test column_reduced_cost(instance.ws, Phase0(), column, duals) ≈ 1.0 atol=1e-10
        @test isempty(set.calls)
    end

    for (name, given) in [("with its reduced cost", -1.5), ("without it", nothing)]
        @testset "[non_robust_cuts] each view is read once from a new column, $name" begin
            # -2 + 0.5 = -1.5.
            set = _ItemSet([1, 2], given)
            instance = _cut_instance(OracleAnswer([set], -1.5))
            (; ws, rows) = instance
            duals = _cut_duals(instance, 2.0, (-0.5, 0.0))
            column = only(_price_with_cuts(instance, duals).primal_sols)
            @test column_reduced_cost(ws, Phase0(), column, duals) ≈ -1.5 atol=1e-10
            col_var = _insert_column!(ws, Phase0(), column)

            # One view per declared type, with or without a cut.
            @test length(set.calls) == 3
            @test Set(set.calls) == Set([:sparse, _PairCut, _UseCut])
            views = ws.pool.cut_views
            @test views[(_PairCut, Vector{Bool})] == Dict(col_var => [true, true, false])
            @test views[(_UseCut, Int)] == Dict(col_var => 2)
            # The cut with a dual of 0 gets its coefficient too.
            for row in rows
                f = with_typed_ci(
                    ci -> MOI.get(master_model(ws.decomp), MOI.ConstraintFunction(), ci), row
                )
                @test f.terms == [MOI.ScalarAffineTerm(1.0, col_var)]
            end
        end
    end
end

function test_non_robust_cuts_stabilization()
    # π^sep has no dual on the cuts, so that items 1 and 2 are worth -2 there.
    # At π^out they are worth -2 + 3 = 1 with the cut of dual -3, a misprice,
    # and -1.5 with a dual of -0.5.
    for (σ, is_misprice) in [(-3.0, true), (-0.5, false)]
        @testset "[non_robust_cuts] misprice: $is_misprice with a dual of $σ" begin
            config = ColGenConfig(smoothing_alpha = 0.5)
            instance = _cut_instance(OracleAnswer([_ItemSet([1, 2], -2.0)], -2.0); config)
            (; ws) = instance
            stab = setup_stabilization!(ws, get_master(ws))
            stab.last_phase = Phase0()
            separation_duals = _cut_duals(instance, 2.0, (0.0, 0.0))
            columns = _price_with_cuts(instance, separation_duals).primal_sols
            out_duals = _cut_duals(instance, 2.0, (σ, 0.0))
            @test check_misprice(stab, GeneratedColumns(columns), out_duals) == is_misprice
        end
    end

    @testset "[non_robust_cuts] subgradient on the rows of the cuts" begin
        instance = _cut_instance(OracleAnswer([_ItemSet([1, 2], -1.5)], -1.5))
        (; ws, sp_id, rows) = instance
        duals = _cut_duals(instance, 2.0, (-0.5, 0.0))
        column = only(_price_with_cuts(instance, duals).primal_sols)
        solutions = Dict(sp_id => Vertigo.ColGen.load_solution!(column))
        g = _lagrangian_subgradient(ws, Phase0(), duals, solutions)
        # Right-hand side 1, minus the coefficient 1 of the improving column.
        @test g[rows[1]] ≈ 0.0 atol=1e-10
        @test g[rows[2]] ≈ 0.0 atol=1e-10
    end
end

function test_non_robust_cuts_artificial_vars()
    # No column satisfies a new `>=` cut: Phase 0 would be infeasible without them.
    for (sense, art_vars) in [(MIN_SENSE, :leq_art_vars), (MAX_SENSE, :geq_art_vars)]
        @testset "[non_robust_cuts] each cut has an artificial variable, $sense" begin
            (; ws, rows) = _cut_instance(OracleAnswer([], 0.0); sense)
            setup_reformulation!(ws, Phase0())
            @test issubset(rows, keys(getproperty(ws, art_vars)))
        end
    end
end

function test_non_robust_cuts_errors()
    @testset "[non_robust_cuts] refuses a reduced cost that forgets the cuts" begin
        # -2 without the cut, -1.5 with it.
        instance = _cut_instance(OracleAnswer([_ItemSet([1, 2], -2.0)], -2.0))
        duals = _cut_duals(instance, 2.0, (-0.5, 0.0))
        column = only(_price_with_cuts(instance, duals).primal_sols)
        @test_throws "gave the reduced cost -2.0 to a solution worth -1.5" (
            column_reduced_cost(instance.ws, Phase0(), column, duals)
        )
    end

    @testset "[non_robust_cuts] refuses a column without a view" begin
        instance = _cut_instance(OracleAnswer([], 0.0))
        (; ws, sp_id) = instance
        z = first(subproblem_variables(ws.decomp, sp_id))
        solution = Vertigo.Reformulation._SpSolution(sp_id, -1.0, [(z, 1.0)])
        column = Vertigo.ColGen.PricingPrimalSolution(sp_id, solution)
        @test_throws "has no view" _insert_column!(ws, Phase0(), column)
    end

    @testset "[non_robust_cuts] names the missing method" begin
        # No method reads a view from sparse pairs.
        instance = _cut_instance(OracleAnswer([[1 => 1.0, 2 => 1.0]], -1.5))
        duals = _cut_duals(instance, 2.0, (-0.5, 0.0))
        error = try
            _price_with_cuts(instance, duals)
        catch e
            e
        end
        @test error isa MethodError
        @test error.f === Vertigo.column_repr_for_non_robust_cut
    end
end

# A search on the master with three columns of subproblem 1: items {1, 2},
# {1, 3} and {3}.
function _space_with_columns()
    decomp, sp_map, x, _ = _oracle_instance()
    sets = [_ItemSet([1, 2]), _ItemSet([1, 3]), _ItemSet([3])]
    set_pricer!(query -> OracleAnswer(sets, -Inf), decomp, [x[1, j] for j in 1:3])
    set_pricer!(query -> OracleAnswer([], 0.0), decomp, [x[2, j] for j in 1:3])
    family = CutFamily(:pairs, (_, _) -> []; cut_type = _PairCut)
    space = BranchCutPriceWorkspace(decomp, BranchCutPriceConfig(cut_families = [family]))
    instance = (; ws = space.ws, sp_id = sp_map[1], rows = [])
    columns = map(_price_with_cuts(instance, _cut_duals(instance, 2.0, ())).primal_sols) do column
        _insert_column!(space.ws, Phase0(), column)
    end
    foreach(set -> empty!(set.calls), sets)
    return space, columns, sets
end

function test_non_robust_cuts_separation()
    @testset "[non_robust_cuts] a cut reads its coefficients from the pool" begin
        space, (a, b, c), sets = _space_with_columns()
        # Deleted from the master, but still in the pool.
        MOI.delete(space.backend, b)
        row = _add_cut!(space, NonRobustCut(_PairCut([1, 2, 3]), MOI.LessThan(1.0)))
        f = with_typed_ci(ci -> MOI.get(space.backend, MOI.ConstraintFunction(), ci), row)
        @test f.terms == [MOI.ScalarAffineTerm(1.0, a)]
        # The solutions of the pricer are not read again.
        @test all(set -> isempty(set.calls), sets)
        @test only(space.ws.non_robust_cuts[_PairCut]).constraint_index == row
    end

    @testset "[non_robust_cuts] violation over the columns used" begin
        space, (a, b, c), _ = _space_with_columns()
        point = _separated_point(space, Dict(a => 0.75, b => 0.75, c => 0.25))
        cut(items, rhs) = NonRobustCut(_PairCut(items), MOI.LessThan(rhs))
        # Coefficients (1, 1, 0): activity 1.5, norm √2.
        @test _violation(space, cut([1, 2, 3], 1.0), point) ≈ 0.5 / sqrt(2) atol=1e-10
        @test _violation(space, cut([1, 2, 3], 1.5), point) ≈ 0.0 atol=1e-10
        # Coefficients (1, 0, 0): activity 0.75, norm 1.
        @test _violation(space, cut([1, 2], 0.25), point) ≈ 0.5 atol=1e-10
        # Without coefficients, 0 <= -1 is violated by 1.
        @test _violation(space, cut([2, 3], -1.0), point) ≈ 1.0 atol=1e-10

        cuts = [cut([1, 2, 3], 1.5), cut([1, 2, 3], 1.0), cut([1, 2], 0.25)]
        @test _new_violated_cuts(space, cuts, point) == cuts[[3, 2]]
    end
end

function test_non_robust_cuts_pricing()
    test_non_robust_cuts_query()
    test_non_robust_cuts_value()
    test_non_robust_cuts_reads()
    test_non_robust_cuts_stabilization()
    test_non_robust_cuts_artificial_vars()
    test_non_robust_cuts_errors()
    test_non_robust_cuts_separation()
end
