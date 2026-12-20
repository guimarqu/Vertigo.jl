# Copyright (c) 2026 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

# HiGHS seen as a solver without incremental changes, like cuOpt: it only loads
# whole models. JuMP then adds a cache in front of it, and every change of the
# model drops the results of the last solve.
struct NonIncrementalOptimizer <: MOI.AbstractOptimizer
    inner::HiGHS.Optimizer
end

NonIncrementalOptimizer() = NonIncrementalOptimizer(HiGHS.Optimizer())

MOI.supports_incremental_interface(::NonIncrementalOptimizer) = false
MOI.is_empty(opt::NonIncrementalOptimizer) = MOI.is_empty(opt.inner)
MOI.empty!(opt::NonIncrementalOptimizer) = MOI.empty!(opt.inner)
MOI.copy_to(opt::NonIncrementalOptimizer, src::MOI.ModelLike) = MOI.copy_to(opt.inner, src)
MOI.optimize!(opt::NonIncrementalOptimizer) = MOI.optimize!(opt.inner)

function MOI.supports_constraint(
    opt::NonIncrementalOptimizer, F::Type{<:MOI.AbstractFunction},
    S::Type{<:MOI.AbstractSet}
)
    return MOI.supports_constraint(opt.inner, F, S)
end

const _ModelOrOptimizerAttribute = Union{MOI.AbstractModelAttribute,MOI.AbstractOptimizerAttribute}

MOI.supports(opt::NonIncrementalOptimizer, attr::_ModelOrOptimizerAttribute) =
    MOI.supports(opt.inner, attr)
MOI.get(opt::NonIncrementalOptimizer, attr::_ModelOrOptimizerAttribute) =
    MOI.get(opt.inner, attr)
MOI.set(opt::NonIncrementalOptimizer, attr::MOI.AbstractOptimizerAttribute, value) =
    MOI.set(opt.inner, attr, value)
MOI.get(opt::NonIncrementalOptimizer, attr::MOI.AbstractVariableAttribute, var::MOI.VariableIndex) =
    MOI.get(opt.inner, attr, var)
MOI.get(opt::NonIncrementalOptimizer, attr::MOI.AbstractConstraintAttribute, ci::MOI.ConstraintIndex) =
    MOI.get(opt.inner, attr, ci)

# The solver under the bridges and the caches of a model.
_solver(opt) = opt
_solver(opt::MOI.Bridges.LazyBridgeOptimizer) = _solver(opt.model)
_solver(opt::MOI.Utilities.CachingOptimizer) = _solver(opt.optimizer)

# Issue #178.
function test_non_incremental_solver_decomposition()
    reform_models(decomp) = [master_model(decomp); collect(values(sp_models(decomp)))]

    @testset "[non_incremental] the solver of the model is recovered under its cache" begin
        model = _small_assignment_model(; model = Model(NonIncrementalOptimizer))
        decomp = _decompose_small_assignment(model)
        @test all(m -> _solver(m) isa NonIncrementalOptimizer, reform_models(decomp))
    end
    @testset "[non_incremental] @dantzig_wolfe takes the solver" begin
        # Not the solver of the model, to see which one is used.
        model = _small_assignment_model(; model = Model(HiGHS.Optimizer))
        decomp, _ = @dantzig_wolfe model optimizer = NonIncrementalOptimizer begin
            x[k, _] => subproblem(k)
            assign[_] => master()
            knapsack[k] => subproblem(k)
        end
        @test all(m -> _solver(m) isa NonIncrementalOptimizer, reform_models(decomp))
    end
    @testset "[non_incremental] @dantzig_wolfe refuses another option" begin
        @test_throws "Expected optimizer = ..." (
            Vertigo.DML.parse_optimizer_option(:(solver = HiGHS.Optimizer))
        )
    end
end

# Issue #179: a phase stopped by the iteration limit ends right after adding
# columns, when the master has lost its results.
function test_non_incremental_solver_column_generation()
    solve(limit) = run_col_gen(
        _decompose_small_assignment(
            _small_assignment_model(; model = Model(NonIncrementalOptimizer))
        ),
        ColGenConfig(silent = true, max_cg_iterations = limit)
    )
    # The master LP is worth 4, see `_small_assignment_model`.
    @testset "[non_incremental] column generation stopped at iteration 1" begin
        output = solve(1)
        @test output.status == iteration_limit
        # The restricted master is above, the dual bound below.
        @test output.master_lp_obj >= 4.0 - 1e-6
        @test output.incumbent_dual_bound <= 4.0 + 1e-6
    end
    @testset "[non_incremental] column generation converges" begin
        output = solve(1000)
        @test output.status == optimal
        @test output.incumbent_dual_bound ≈ 4.0 atol = 1e-4
    end
end

# Branch-and-price stops nodes by their bound, also after adding columns.
function test_non_incremental_solver_branch_and_price()
    @testset "[non_incremental] branch-and-price" begin
        model = _fractional_master_model(; model = Model(NonIncrementalOptimizer))
        decomp, _ = @dantzig_wolfe model begin
            x[k, _] => subproblem(k)
            assign[_] => master()
            knapsack[k] => subproblem(k)
        end
        output = run_branch_and_price(BranchCutPriceWorkspace(
            decomp, BranchCutPriceConfig(rmp_heuristic = false)
        ))
        @test output.status == Vertigo.OPTIMAL
        # See `_fractional_master_model`.
        @test output.incumbent.obj_value ≈ 23.0 atol = 1e-6
        @test output.nodes_explored > 1
    end
end

function test_non_incremental_solver_e2e()
    test_non_incremental_solver_decomposition()
    test_non_incremental_solver_column_generation()
    test_non_incremental_solver_branch_and_price()
end
