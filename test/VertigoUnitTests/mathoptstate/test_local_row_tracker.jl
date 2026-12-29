# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

using Vertigo.MathOptState: active_rows, delete_oldest_relaxed_rows!, relaxed_rows

# ────────────────────────────────────────────────────────────────────────────────────────
# Helpers
# ────────────────────────────────────────────────────────────────────────────────────────

"""Count active rows via the helper (set-type-agnostic)."""
function count_active_rows(helper::LocalRowTrackerHelper)
    return length(active_rows(helper))
end

"""Retrieve the constraint function and set for a given row id."""
function get_row_constraint(backend, helper::LocalRowTrackerHelper, row_id::Int)
    tagged = active_rows(helper)[row_id]
    return with_typed_ci(tagged) do ci
        f = MOI.get(backend, MOI.ConstraintFunction(), ci)
        s = MOI.get(backend, MOI.ConstraintSet(), ci)
        (f, s)
    end
end

"""Build a node-level (local) diff pair for adding a single row."""
function _local_add_diff(row::LocalRow)
    fwd = LocalRowChangeDiff([AddLocalRowChange(row)], [])
    bwd = LocalRowChangeDiff([], [RemoveLocalRowChange(row)])
    return (fwd, bwd)
end

# ────────────────────────────────────────────────────────────────────────────────────────
# Build a simple backend: min x + y + z, x,y,z >= 0
# ────────────────────────────────────────────────────────────────────────────────────────

function _build_simple_backend()
    m = MOI.instantiate(HiGHS.Optimizer)
    MOI.set(m, MOI.Silent(), true)
    x, y, z = MOI.add_variables(m, 3)
    MOI.add_constraint(m, x, MOI.GreaterThan(0.0))
    MOI.add_constraint(m, y, MOI.GreaterThan(0.0))
    MOI.add_constraint(m, z, MOI.GreaterThan(0.0))
    obj = MOI.ScalarAffineFunction(
        [MOI.ScalarAffineTerm(1.0, x), MOI.ScalarAffineTerm(1.0, y), MOI.ScalarAffineTerm(1.0, z)],
        0.0,
    )
    MOI.set(m, MOI.ObjectiveFunction{MOI.ScalarAffineFunction{Float64}}(), obj)
    MOI.set(m, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    return m, [x, y, z]
end

# ────────────────────────────────────────────────────────────────────────────────────────
# Verify helper state after recover_state!
# ────────────────────────────────────────────────────────────────────────────────────────

function _verify_node_state(backend, helper, expected_count, expected_row_ids, rows_by_id)
    @test count_active_rows(helper) == expected_count
    @test Set(keys(active_rows(helper))) == Set(expected_row_ids)
    for id in expected_row_ids
        row = rows_by_id[id]
        (f, s) = get_row_constraint(backend, helper, id)
        # Check set matches
        @test s == row.set
        # Check each term coefficient matches (order may differ, so match by variable)
        actual_coeff = Dict(t.variable => t.coefficient for t in f.terms)
        for term in row.terms
            @test haskey(actual_coeff, term.variable)
            @test actual_coeff[term.variable] ≈ term.coefficient atol=1e-9
        end
    end
end

# ────────────────────────────────────────────────────────────────────────────────────────
# Test 1 — simple tree with local rows (4 nodes)
# ────────────────────────────────────────────────────────────────────────────────────────
#
#      1 (root, no row)
#     / \
#    2   3
#    |
#    4
#
# Expected active rows:
#   node1 = {}
#   node2 = {r1}
#   node3 = {r2}
#   node4 = {r1, r3}

function test_local_row_tracker_simple_tree()
    @testset "[local_row_tracker] simple tree (4 nodes)" begin
        backend, vars = _build_simple_backend()
        tracker = LocalRowTracker()
        helper = transform_model!(tracker, backend)

        x, y, z = vars

        # Rows
        r1 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(1.0, x), MOI.ScalarAffineTerm(1.0, y)],
            MOI.GreaterThan(1.0),
        )
        r2 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(2.0, y), MOI.ScalarAffineTerm(1.0, z)],
            MOI.LessThan(5.0),
        )
        r3 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(1.0, x), MOI.ScalarAffineTerm(3.0, z)],
            MOI.GreaterThan(0.5),
        )
        rows_by_id = Dict(r1.id => r1, r2.id => r2, r3.id => r3)

        # Build node-level local diffs
        (c1_fwd, c1_bwd) = _local_add_diff(r1)
        (c2_fwd, c2_bwd) = _local_add_diff(r2)
        (c3_fwd, c3_bwd) = _local_add_diff(r3)

        # Node 1 — root, no rows
        state1 = root_state(tracker, backend)

        # Node 2 — child of 1, adds r1
        fwd2 = merge_forward_change_diff(forward(state1), c1_fwd)
        bwd2 = merge_backward_change_diff(backward(state1), c1_bwd)
        state2 = new_state(tracker, fwd2, bwd2)

        # Node 3 — child of 1, adds r2
        fwd3 = merge_forward_change_diff(forward(state1), c2_fwd)
        bwd3 = merge_backward_change_diff(backward(state1), c2_bwd)
        state3 = new_state(tracker, fwd3, bwd3)

        # Node 4 — child of 2, adds r3
        fwd4 = merge_forward_change_diff(forward(state2), c3_fwd)
        bwd4 = merge_backward_change_diff(backward(state2), c3_bwd)
        state4 = new_state(tracker, fwd4, bwd4)

        states = [state1, state2, state3, state4]
        expected = [
            (0, Int[]),
            (1, [r1.id]),
            (1, [r2.id]),
            (2, [r1.id, r3.id]),
        ]

        # Start at root
        prev = state1
        for (next_idx, (exp_count, exp_ids)) in enumerate(expected)
            next = states[next_idx]
            recover_state!(backend, prev, next, helper)
            _verify_node_state(backend, helper, exp_count, exp_ids, rows_by_id)
            prev = next
        end
    end
end

# ────────────────────────────────────────────────────────────────────────────────────────
# Test 2 — exhaustive permutations (4-node tree)
# ────────────────────────────────────────────────────────────────────────────────────────

function test_local_row_tracker_permutations_4()
    @testset "[local_row_tracker] permutations exhaustive (4 nodes)" begin
        backend, vars = _build_simple_backend()
        tracker = LocalRowTracker()
        helper = transform_model!(tracker, backend)

        x, y, z = vars

        r1 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(1.0, x), MOI.ScalarAffineTerm(1.0, y)],
            MOI.GreaterThan(1.0),
        )
        r2 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(2.0, y), MOI.ScalarAffineTerm(1.0, z)],
            MOI.LessThan(5.0),
        )
        r3 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(1.0, x), MOI.ScalarAffineTerm(3.0, z)],
            MOI.GreaterThan(0.5),
        )
        rows_by_id = Dict(r1.id => r1, r2.id => r2, r3.id => r3)

        (c1_fwd, c1_bwd) = _local_add_diff(r1)
        (c2_fwd, c2_bwd) = _local_add_diff(r2)
        (c3_fwd, c3_bwd) = _local_add_diff(r3)

        state1 = root_state(tracker, backend)

        fwd2 = merge_forward_change_diff(forward(state1), c1_fwd)
        bwd2 = merge_backward_change_diff(backward(state1), c1_bwd)
        state2 = new_state(tracker, fwd2, bwd2)

        fwd3 = merge_forward_change_diff(forward(state1), c2_fwd)
        bwd3 = merge_backward_change_diff(backward(state1), c2_bwd)
        state3 = new_state(tracker, fwd3, bwd3)

        fwd4 = merge_forward_change_diff(forward(state2), c3_fwd)
        bwd4 = merge_backward_change_diff(backward(state2), c3_bwd)
        state4 = new_state(tracker, fwd4, bwd4)

        states = [state1, state2, state3, state4]
        expected = [
            (0, Int[]),
            (1, [r1.id]),
            (1, [r2.id]),
            (2, [r1.id, r3.id]),
        ]

        # Track the actual current model state across all permutations
        current_state = state1
        for perm in _all_permutations(4)
            for idx in perm
                next = states[idx]
                recover_state!(backend, current_state, next, helper)
                (exp_count, exp_ids) = expected[idx]
                _verify_node_state(backend, helper, exp_count, exp_ids, rows_by_id)
                current_state = next
            end
        end
    end
end

# ────────────────────────────────────────────────────────────────────────────────────────
# Test 3 — deeper tree (5 nodes) with permutations
# ────────────────────────────────────────────────────────────────────────────────────────
#
#      1
#      |
#      2 (add r1)
#      |
#      3 (add r2)
#     / \
#    4   5
#  (+r3) (+r4)
#
# Expected:
#   node1 = {}
#   node2 = {r1}
#   node3 = {r1, r2}
#   node4 = {r1, r2, r3}
#   node5 = {r1, r2, r4}

function test_local_row_tracker_deeper_tree()
    @testset "[local_row_tracker] deeper tree (5 nodes) with permutations" begin
        backend, vars = _build_simple_backend()
        tracker = LocalRowTracker()
        helper = transform_model!(tracker, backend)

        x, y, z = vars

        r1 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(1.0, x)],
            MOI.GreaterThan(0.1),
        )
        r2 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(1.0, y)],
            MOI.GreaterThan(0.2),
        )
        r3 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(1.0, z)],
            MOI.LessThan(3.0),
        )
        r4 = LocalRow(
            next_id!(tracker),
            [MOI.ScalarAffineTerm(2.0, x), MOI.ScalarAffineTerm(1.0, z)],
            MOI.GreaterThan(0.5),
        )
        rows_by_id = Dict(r1.id => r1, r2.id => r2, r3.id => r3, r4.id => r4)

        (c1_fwd, c1_bwd) = _local_add_diff(r1)
        (c2_fwd, c2_bwd) = _local_add_diff(r2)
        (c3_fwd, c3_bwd) = _local_add_diff(r3)
        (c4_fwd, c4_bwd) = _local_add_diff(r4)

        # node1 — root
        state1 = root_state(tracker, backend)

        # node2 — child of 1, adds r1
        fwd2 = merge_forward_change_diff(forward(state1), c1_fwd)
        bwd2 = merge_backward_change_diff(backward(state1), c1_bwd)
        state2 = new_state(tracker, fwd2, bwd2)

        # node3 — child of 2, adds r2
        fwd3 = merge_forward_change_diff(forward(state2), c2_fwd)
        bwd3 = merge_backward_change_diff(backward(state2), c2_bwd)
        state3 = new_state(tracker, fwd3, bwd3)

        # node4 — child of 3, adds r3
        fwd4 = merge_forward_change_diff(forward(state3), c3_fwd)
        bwd4 = merge_backward_change_diff(backward(state3), c3_bwd)
        state4 = new_state(tracker, fwd4, bwd4)

        # node5 — child of 3, adds r4
        fwd5 = merge_forward_change_diff(forward(state3), c4_fwd)
        bwd5 = merge_backward_change_diff(backward(state3), c4_bwd)
        state5 = new_state(tracker, fwd5, bwd5)

        states = [state1, state2, state3, state4, state5]
        expected = [
            (0, Int[]),
            (1, [r1.id]),
            (2, [r1.id, r2.id]),
            (3, [r1.id, r2.id, r3.id]),
            (3, [r1.id, r2.id, r4.id]),
        ]

        # Track the actual current model state across all permutations
        current_state = state1
        for perm in _all_permutations(5)
            for idx in perm
                next = states[idx]
                recover_state!(backend, current_state, next, helper)
                (exp_count, exp_ids) = expected[idx]
                _verify_node_state(backend, helper, exp_count, exp_ids, rows_by_id)
                current_state = next
            end
        end
    end
end

# ────────────────────────────────────────────────────────────────────────────────────────
# Test 4 — relaxed rows
# ────────────────────────────────────────────────────────────────────────────────────────

function test_local_row_tracker_relaxes_rows()
    for (set, relaxed_set) in (
        (MOI.GreaterThan(1.0), MOI.GreaterThan(-Inf)),
        (MOI.LessThan(3.0), MOI.LessThan(Inf))
    )
        @testset "[local_row_tracker] a removed $(typeof(set)) row stays without its bound" begin
            backend, (x, y, _) = _build_simple_backend()
            helper = LocalRowTrackerHelper()
            row = LocalRow(1, [MOI.ScalarAffineTerm(1.0, x)], set)

            apply_change!(backend, AddLocalRowChange(row), helper)
            tagged_ci = active_rows(helper)[1]
            apply_change!(backend, RemoveLocalRowChange(row), helper)
            @test isempty(active_rows(helper))
            @test relaxed_rows(helper)[1] == tagged_ci
            @test with_typed_ci(ci -> MOI.get(backend, MOI.ConstraintSet(), ci), tagged_ci) == relaxed_set

            # A coefficient set in between is still there when the bound comes back.
            with_typed_ci(tagged_ci) do ci
                MOI.modify(backend, ci, MOI.ScalarCoefficientChange(y, 2.0))
            end
            apply_change!(backend, AddLocalRowChange(row), helper)
            @test active_rows(helper)[1] == tagged_ci
            @test isempty(relaxed_rows(helper))
            f, active_set = get_row_constraint(backend, helper, 1)
            @test active_set == set
            @test Dict(t.variable => t.coefficient for t in f.terms) == Dict(x => 1.0, y => 2.0)
        end
    end
end

function test_local_row_tracker_deletes_oldest_relaxed_rows()
    @testset "[local_row_tracker] the rows relaxed for the longest time are deleted" begin
        backend, (x, _, _) = _build_simple_backend()
        helper = LocalRowTrackerHelper()
        rows = [
            LocalRow(id, [MOI.ScalarAffineTerm(1.0, x)], MOI.LessThan(Float64(id)))
            for id in 1:5
        ]
        for row in rows
            apply_change!(backend, AddLocalRowChange(row), helper)
        end
        # Row 1 is used again: it becomes the last one relaxed.
        for id in [1, 2, 3, 4]
            apply_change!(backend, RemoveLocalRowChange(rows[id]), helper)
        end
        apply_change!(backend, AddLocalRowChange(rows[1]), helper)
        apply_change!(backend, RemoveLocalRowChange(rows[1]), helper)

        delete_oldest_relaxed_rows!(backend, helper, 4)
        @test collect(keys(relaxed_rows(helper))) == [2, 3, 4, 1]

        # Above 3 rows, half of 3 stays, rounded down.
        relaxed = copy(relaxed_rows(helper))
        delete_oldest_relaxed_rows!(backend, helper, 3)
        @test collect(keys(relaxed_rows(helper))) == [1]
        in_model(tagged_ci) = with_typed_ci(ci -> MOI.is_valid(backend, ci), tagged_ci)
        @test [in_model(relaxed[id]) for id in 1:4] == [true, false, false, false]
        @test in_model(active_rows(helper)[5])
    end
end

# ────────────────────────────────────────────────────────────────────────────────────────
# Entry point
# ────────────────────────────────────────────────────────────────────────────────────────

function test_local_row_tracker()
    test_local_row_tracker_simple_tree()
    test_local_row_tracker_permutations_4()
    test_local_row_tracker_deeper_tree()
    test_local_row_tracker_relaxes_rows()
    test_local_row_tracker_deletes_oldest_relaxed_rows()
end
