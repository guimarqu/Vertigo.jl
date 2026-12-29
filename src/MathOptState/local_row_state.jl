# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    LocalRow{S<:MOI.AbstractScalarSet}

A row that enters and leaves the optimization model with the nodes of a tree search,
such as a branching constraint.

# Fields
- `id::Int`: Unique identifier of the row. It stays the same when the constraint is
  deleted and built again, unlike the index of the constraint.
- `terms::Vector{MOI.ScalarAffineTerm{Float64}}`: The affine terms of the row.
- `set::S`: The set defining the sense and RHS (e.g., `MOI.GreaterThan(rhs)`).
"""
struct LocalRow{S<:MOI.AbstractScalarSet}
    id::Int
    terms::Vector{MOI.ScalarAffineTerm{Float64}}
    set::S
end

"""
    AddLocalRowChange <: AbstractAtomicChange

Atomic change that adds a local row to the optimization model.
"""
struct AddLocalRowChange <: AbstractAtomicChange
    row::LocalRow
end

"""
    RemoveLocalRowChange <: AbstractAtomicChange

Atomic change that removes a local row from the optimization model.
"""
struct RemoveLocalRowChange <: AbstractAtomicChange
    row::LocalRow
end

"""
    LocalRowChangeDiff <: AbstractMathOptStateDiff

A collection of local row additions and removals representing the difference
between two tree nodes.

# Fields
- `add_rows::Vector{AddLocalRowChange}`: Rows to add.
- `remove_rows::Vector{RemoveLocalRowChange}`: Rows to remove.
"""
struct LocalRowChangeDiff <: AbstractMathOptStateDiff
    add_rows::Vector{AddLocalRowChange}
    remove_rows::Vector{RemoveLocalRowChange}
end

"""
    LocalRowChangeDiff()

Create an empty local row change diff with no additions or removals.
"""
LocalRowChangeDiff() = LocalRowChangeDiff(
    Vector{AddLocalRowChange}(),
    Vector{RemoveLocalRowChange}(),
)

"""
    LocalRowTrackerHelper

Maintains a mapping from row ids to the constraint indices of the local rows in the
model.

# Fields
- `active_rows::Dict{Int,TaggedCI}`: Rows of the current node.
- `relaxed_rows::OrderedDict{Int,TaggedCI}`: Rows kept without their bound, those
  relaxed for the longest time first.
"""
struct LocalRowTrackerHelper
    active_rows::Dict{Int,TaggedCI}
    relaxed_rows::OrderedDict{Int,TaggedCI}
end

"""
    LocalRowTrackerHelper()

Create a helper with no rows.
"""
LocalRowTrackerHelper() = LocalRowTrackerHelper(
    Dict{Int,TaggedCI}(), OrderedDict{Int,TaggedCI}()
)

"""
    active_rows(helper::LocalRowTrackerHelper) -> Dict{Int,TaggedCI}

Return the constraint index of each row of the current node, by row id. Do not
change it: `apply_change!` keeps it up to date.
"""
active_rows(helper::LocalRowTrackerHelper) = helper.active_rows

"""
    relaxed_rows(helper::LocalRowTrackerHelper) -> OrderedDict{Int,TaggedCI}

Return the constraint index of each row kept without its bound, by row id. Do not
change it: `apply_change!` keeps it up to date.
"""
relaxed_rows(helper::LocalRowTrackerHelper) = helper.relaxed_rows

"""
    has_row(helper::LocalRowTrackerHelper, row_id) -> Bool

Whether the model has the row, with or without its bound.
"""
function has_row(helper::LocalRowTrackerHelper, row_id)
    return haskey(helper.active_rows, row_id) || haskey(helper.relaxed_rows, row_id)
end

"""
    LocalRowTracker <: AbstractMathOptStateTracker

Tracker for local rows added and removed during B&B tree navigation.

Uses a monotonically increasing counter to assign unique ids to rows.
"""
struct LocalRowTracker <: AbstractMathOptStateTracker
    next_row_id::Base.RefValue{Int}
end

"""
    LocalRowTracker()

Create a new `LocalRowTracker` with the counter initialised to zero.
"""
LocalRowTracker() = LocalRowTracker(Ref(0))

"""
    next_id!(tracker::LocalRowTracker) -> Int

Increment and return the next unique row id.
"""
function next_id!(tracker::LocalRowTracker)
    tracker.next_row_id[] += 1
    return tracker.next_row_id[]
end

"""
    apply_change!(backend, change::AddLocalRowChange, helper::LocalRowTrackerHelper)

Give its bound back to the row, or add it if the backend does not have it.
"""
function apply_change!(
    backend, change::AddLocalRowChange, helper::LocalRowTrackerHelper
)
    row = change.row
    if haskey(helper.relaxed_rows, row.id)
        tagged_ci = pop!(helper.relaxed_rows, row.id)
        with_typed_ci(ci -> MOI.set(backend, MOI.ConstraintSet(), ci, row.set), tagged_ci)
    else
        f = MOI.ScalarAffineFunction(row.terms, 0.0)
        tagged_ci = TaggedCI(MOI.add_constraint(backend, f, row.set))
    end
    helper.active_rows[row.id] = tagged_ci
    return
end

"""
    apply_change!(backend, change::RemoveLocalRowChange, helper::LocalRowTrackerHelper)

Relax the row: it stays in the backend and constrains nothing.
"""
function apply_change!(
    backend, change::RemoveLocalRowChange, helper::LocalRowTrackerHelper
)
    row = change.row
    tagged_ci = pop!(helper.active_rows, row.id)
    with_typed_ci(tagged_ci) do ci
        MOI.set(backend, MOI.ConstraintSet(), ci, _relaxed_set(row.set))
    end
    helper.relaxed_rows[row.id] = tagged_ci
    return
end

_relaxed_set(::MOI.LessThan) = MOI.LessThan(Inf)
_relaxed_set(::MOI.GreaterThan) = MOI.GreaterThan(-Inf)

"""
    delete_oldest_relaxed_rows!(backend, helper::LocalRowTrackerHelper, max_rows)

If there are more than `max_rows` relaxed rows, delete those relaxed for the
longest time. Half of `max_rows` stay, so that rows are not deleted at each node.
"""
function delete_oldest_relaxed_rows!(backend, helper::LocalRowTrackerHelper, max_rows)
    nb_relaxed = length(helper.relaxed_rows)
    if nb_relaxed > max_rows
        for row_id in collect(keys(helper.relaxed_rows))[1:nb_relaxed-max_rows÷2]
            tagged_ci = pop!(helper.relaxed_rows, row_id)
            with_typed_ci(ci -> MOI.delete(backend, ci), tagged_ci)
        end
    end
    return
end

"""
    apply_change!(backend, diff::LocalRowChangeDiff, helper::LocalRowTrackerHelper)

Apply a full diff: remove first, then add.

Removals precede additions to avoid constraint conflicts when re-entering a node.
"""
function apply_change!(
    backend, diff::LocalRowChangeDiff, helper::LocalRowTrackerHelper
)
    for change in diff.remove_rows
        apply_change!(backend, change, helper)
    end
    for change in diff.add_rows
        apply_change!(backend, change, helper)
    end
    return
end

"""
    merge_forward_change_diff(parent::LocalRowChangeDiff, local_diff::LocalRowChangeDiff)

Merge two forward diffs: parent rows first, local rows appended.

Forward traversal accumulates rows from root downward, so the parent's operations
must appear before the child's.
"""
function merge_forward_change_diff(
    parent::LocalRowChangeDiff, local_diff::LocalRowChangeDiff
)
    return LocalRowChangeDiff(
        vcat(parent.add_rows, local_diff.add_rows),
        vcat(parent.remove_rows, local_diff.remove_rows),
    )
end

"""
    merge_backward_change_diff(parent::LocalRowChangeDiff, local_diff::LocalRowChangeDiff)

Merge two backward diffs: local unwind first, parent unwind appended.

Backward traversal unwinds the child before unwinding the parent.
"""
function merge_backward_change_diff(
    parent::LocalRowChangeDiff, local_diff::LocalRowChangeDiff
)
    return LocalRowChangeDiff(
        vcat(local_diff.add_rows, parent.add_rows),
        vcat(local_diff.remove_rows, parent.remove_rows),
    )
end

"""
    root_state(tracker::LocalRowTracker, backend)

Create the root state with empty forward and backward diffs (no local rows at the root).
"""
function root_state(tracker::LocalRowTracker, backend)
    empty = LocalRowChangeDiff()
    return ModelState(empty, empty)
end

"""
    new_state(tracker::LocalRowTracker, forward_diff, backward_diff)

Wrap forward and backward diffs into a `ModelState`.
"""
function new_state(tracker::LocalRowTracker, forward_diff, backward_diff)
    return ModelState(forward_diff, backward_diff)
end

"""
    transform_model!(tracker::LocalRowTracker, backend)

Initialise and return a `LocalRowTrackerHelper` with no rows.

No model transformation is needed for local rows — they are managed entirely
through `apply_change!` during tree navigation.
"""
function transform_model!(tracker::LocalRowTracker, backend)
    return LocalRowTrackerHelper()
end
