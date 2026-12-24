# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# ── Fenchel cut separation for GAP ──────────────────────────────

"""
    _enumerate_feasible_configs(Q, total_weight)

Enumerate all machine configurations h ∈ {0,1}^M such that
h'Q >= total_weight (enough capacity to serve all tasks).
"""
function _enumerate_feasible_configs(
    Q::Vector{Float64}, total_weight::Float64
)
    M = length(Q)
    configs = Vector{Int}[]
    for mask in 1:(2^M - 1)
        h = [(mask >> (m - 1)) & 1 for m in 1:M]
        if sum(h[m] * Q[m] for m in 1:M) >= total_weight
            push!(configs, h)
        end
    end
    return configs
end

"""
    _make_fenchel_separator(inst)

Build a Fenchel cut separator for a GAP instance with opening
costs. Enumerates feasible machine configurations once, then
solves a dual separation LP at each call.
"""
function _make_fenchel_separator(
    inst::GAPInstanceWithOpeningCosts
)
    M = inst.n_machines
    total_weight = sum(inst.weight)
    configs = _enumerate_feasible_configs(
        inst.capacity, total_weight
    )

    sep_model = Model(HiGHS.Optimizer)
    set_silent(sep_model)
    @variable(sep_model, ψ[1:M] >= 0)
    for h in configs
        @constraint(
            sep_model,
            sum(ψ[m] * h[m] for m in 1:M) >= 1
        )
    end

    return CustomCutSeparator(
        function (x)
            ȳ = [get(x, (:y, m, 0), 0.0) for m in 1:M]
            @objective(
                sep_model, Min,
                sum(ȳ[m] * ψ[m] for m in 1:M)
            )
            optimize!(sep_model)
            T = Tuple{Symbol,Int,Int}
            if termination_status(sep_model) != OPTIMAL
                return SeparatedCut{T}[]
            end
            obj = objective_value(sep_model)
            if obj < 1.0 - 1e-6
                coeffs = Dict{T,Float64}()
                for m in 1:M
                    v = value(ψ[m])
                    if abs(v) > 1e-10
                        coeffs[(:y, m, 0)] = v
                    end
                end
                return [SeparatedCut{T}(
                    coeffs, MOI.GreaterThan(1.0)
                )]
            end
            return SeparatedCut{T}[]
        end
    )
end

# ── Unit test for Fenchel separation ─────────────────────────────

function test_fenchel_separation()
    @testset "[fenchel] dual separation LP" begin
        # 3 machines, capacities large enough that any 2
        # suffice: Q = [10, 10, 10], total_weight = 15
        Q = [10.0, 10.0, 10.0]
        total_w = 15.0
        configs = _enumerate_feasible_configs(Q, total_w)

        sep = Model(HiGHS.Optimizer)
        set_silent(sep)
        @variable(sep, ψ[1:3] >= 0)
        for h in configs
            @constraint(
                sep,
                sum(ψ[m] * h[m] for m in 1:3) >= 1
            )
        end

        # Fractional solution: all machines half-open
        ȳ = [0.5, 0.5, 0.5]
        @objective(sep, Min, sum(ȳ[m] * ψ[m] for m in 1:3))
        optimize!(sep)

        @test termination_status(sep) == OPTIMAL
        obj = objective_value(sep)
        # Any 2 machines suffice → ψ'h >= 1 for all
        # pairs. With ȳ = 0.5 each, violated if obj < 1.
        @test obj < 1.0 - 1e-6

        ψ_vals = [value(ψ[m]) for m in 1:3]
        @test all(v -> v >= -1e-10, ψ_vals)
    end
end

# ── E2e test: BCP with Fenchel cuts on GAP ──────────────────────

function test_fenchel_cut_gap()
    @testset "[bcp+cuts] GAP with Fenchel cuts" begin
        inst = gap_fenchel_instance()
        decomp = build_gap_fenchel_decomp(inst)
        separator = _make_fenchel_separator(inst)

        bcp_ws = BranchCutPriceWorkspace(
            decomp,
            BranchCutPriceConfig(
                separator=separator,
                max_cut_rounds=20,
                min_gap_improvement=0.0,
                node_limit=20,
                log_level=2
            )
        )
        output = run_branch_and_price(bcp_ws)

        @test output.status == Vertigo.OPTIMAL
        @test !isnothing(output.incumbent)
        @test abs(
            output.incumbent.obj_value - 440.55
        ) <= 1e-2
    end
end

# ── E2e test: cut that contains a pure master variable ──────────

function test_pure_master_cut()
    for sense in (MOI.MIN_SENSE, MOI.MAX_SENSE), smoothing_alpha in (0.0, 0.5)
        @testset "[bcp+cuts] pure master cut, $sense, smoothing $smoothing_alpha" begin
            # Issue #229. The root LP takes x = 2/3, of cost 2. The cut
            # x + w >= 1 is valid, since x = w = 0 does not satisfy `cover`,
            # and brings the LP to the optimum: w = 1, of cost 2.5.
            sign = sense == MOI.MIN_SENSE ? 1 : -1
            model = Model(HiGHS.Optimizer)
            set_silent(model)
            @variable(model, x[k in 1:1], Bin)
            @variable(model, w, Bin)
            @constraint(model, cover, 3 * x[1] + 2 * w >= 2)
            @objective(model, sense, sign * (3 * x[1] + 2.5 * w))
            decomp, _ = @dantzig_wolfe model begin
                x[k] => subproblem(k)
                w => master()
                cover => master()
            end
            nb_cuts = Ref(0)
            separator = CustomCutSeparator(function (values)
                if get(values, x[1], 0.0) + values[w] >= 1 - 1e-6
                    return SeparatedCut{VariableRef}[]
                end
                nb_cuts[] += 1
                cut = Dict(x[1] => 1.0, w => 1.0)
                return [SeparatedCut{VariableRef}(cut, MOI.GreaterThan(1.0))]
            end)
            config = BranchCutPriceConfig(;
                separator, max_cut_rounds = 5, min_gap_improvement = 0.0,
                rmp_heuristic = false, colgen = ColGenConfig(; smoothing_alpha)
            )

            output = run_branch_and_price(BranchCutPriceWorkspace(decomp, config))

            @test output.status == Vertigo.OPTIMAL
            @test output.incumbent.obj_value ≈ sign * 2.5 atol=1e-6
            @test output.best_dual_bound ≈ sign * 2.5 atol=1e-4
            @test output.root_lp_value ≈ sign * 2.5 atol=1e-6
            @test nb_cuts[] == 1
        end
    end
end

# ── Wrapper ──────────────────────────────────────────────────────

function test_cut_col_gen_e2e()
    @testset "[bcp+cuts] Fenchel cut integration" begin
        test_fenchel_separation()
        test_fenchel_cut_gap()
        test_pure_master_cut()
    end
end
