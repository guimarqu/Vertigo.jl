# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

function test_cut_column_terms_empty_pool()
    @testset "[cut_column_terms] empty pool" begin
        ws, refs = build_insert_columns_context()
        model = master_model(ws.decomp)

        cut_coeffs = Dict{Tuple{Int,Int},Float64}((1, 1) => 3.0)

        terms = Vertigo.BranchCutPrice._cut_column_terms(
            ws.decomp, ws.pool, model, cut_coeffs
        )

        @test isempty(terms)
    end
end

function test_cut_column_terms_single_column()
    @testset "[cut_column_terms] single column" begin
        ws, refs = build_insert_columns_context()
        model = master_model(ws.decomp)

        # Insert one column: z1=1.0
        col_var = MOI.add_variable(model)
        sol = Vertigo.Reformulation._SpSolution(
            PricingSubproblemId(1), 3.0, [(refs.z1, 1.0)]
        )
        record_column!(
            ws.pool, col_var, PricingSubproblemId(1), sol, 3.0
        )

        # Cut on original var (1,1) with coeff 3.0
        cut_coeffs = Dict{Tuple{Int,Int},Float64}((1, 1) => 3.0)

        terms = Vertigo.BranchCutPrice._cut_column_terms(
            ws.decomp, ws.pool, model, cut_coeffs
        )

        @test length(terms) == 1
        @test terms[1].variable == col_var
        @test terms[1].coefficient ≈ 3.0
    end
end

function test_cut_column_terms_two_columns()
    @testset "[cut_column_terms] two columns" begin
        ws, refs = build_insert_columns_context()
        model = master_model(ws.decomp)

        # col_a: z1=1.0 → maps to (1,1)
        col_a = MOI.add_variable(model)
        sol_a = Vertigo.Reformulation._SpSolution(
            PricingSubproblemId(1), 3.0, [(refs.z1, 1.0)]
        )
        record_column!(
            ws.pool, col_a, PricingSubproblemId(1), sol_a, 3.0
        )

        # col_b: z2=2.0 → maps to (1,2)
        col_b = MOI.add_variable(model)
        sol_b = Vertigo.Reformulation._SpSolution(
            PricingSubproblemId(1), 10.0, [(refs.z2, 2.0)]
        )
        record_column!(
            ws.pool, col_b, PricingSubproblemId(1), sol_b, 10.0
        )

        # Cut on (1,2) with coeff 5.0
        # col_a: z1→(1,1), no contribution
        # col_b: z2→(1,2), coeff = 5.0 * 2.0 = 10.0
        cut_coeffs = Dict{Tuple{Int,Int},Float64}((1, 2) => 5.0)

        terms = Vertigo.BranchCutPrice._cut_column_terms(
            ws.decomp, ws.pool, model, cut_coeffs
        )

        @test length(terms) == 1
        @test terms[1].variable == col_b
        @test terms[1].coefficient ≈ 10.0
    end
end

function test_cut_column_terms_mixed_sp_vars()
    @testset "[cut_column_terms] mixed SP variables" begin
        ws, refs = build_insert_columns_context()
        model = master_model(ws.decomp)

        # One column with z1=1.0, z2=2.0
        col_var = MOI.add_variable(model)
        sol = Vertigo.Reformulation._SpSolution(
            PricingSubproblemId(1), 13.0,
            [(refs.z1, 1.0), (refs.z2, 2.0)]
        )
        record_column!(
            ws.pool, col_var, PricingSubproblemId(1), sol, 13.0
        )

        # Cut coefficients: (1,1) → 3.0, (1,2) → 5.0
        # Expected: 3.0*1.0 + 5.0*2.0 = 13.0
        cut_coeffs = Dict{Tuple{Int,Int},Float64}(
            (1, 1) => 3.0, (1, 2) => 5.0
        )

        terms = Vertigo.BranchCutPrice._cut_column_terms(
            ws.decomp, ws.pool, model, cut_coeffs
        )

        @test length(terms) == 1
        @test terms[1].variable == col_var
        @test terms[1].coefficient ≈ 13.0
    end
end

function test_cut_column_terms_skips_invalid_column()
    @testset "[cut_column_terms] skips invalid column" begin
        ws, refs = build_insert_columns_context()
        model = master_model(ws.decomp)

        # Record a column with a variable NOT added to the model
        fake_var = MOI.VariableIndex(999)
        sol = Vertigo.Reformulation._SpSolution(
            PricingSubproblemId(1), 3.0, [(refs.z1, 1.0)]
        )
        record_column!(
            ws.pool, fake_var, PricingSubproblemId(1), sol, 3.0
        )

        cut_coeffs = Dict{Tuple{Int,Int},Float64}((1, 1) => 3.0)

        terms = Vertigo.BranchCutPrice._cut_column_terms(
            ws.decomp, ws.pool, model, cut_coeffs
        )

        @test isempty(terms)
    end
end

function test_cut_column_terms()
    test_cut_column_terms_empty_pool()
    test_cut_column_terms_single_column()
    test_cut_column_terms_two_columns()
    test_cut_column_terms_mixed_sp_vars()
    test_cut_column_terms_skips_invalid_column()
end
