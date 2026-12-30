# Copyright (c) 2025 Nablarise. All rights reserved.
# Author: Guillaume Marques <guillaume@nablarise.com>
# SPDX-License-Identifier: MIT

"""
    create_branching_children(id_counter, parent, orig_var, x_val,
                              dual_bound, local_row_tracker)

Create left and right child nodes by branching on original variable
`orig_var`. Each child adds a robust branching constraint as a
`LocalRow` via tuple diffs `(DomainChangeDiff, LocalRowChangeDiff)`.

Left child:  Σ_j λ_j · a_{i,j} ≤ ⌊x_val⌋
Right child: Σ_j λ_j · a_{i,j} ≥ ⌈x_val⌉

The rows have no terms: `_build_missing_rows!` computes them when a node that needs
them is entered.
"""
function create_branching_children(
    id_counter, parent, orig_var, x_val,
    dual_bound, local_row_tracker
)
    floor_val = floor(x_val)
    ceil_val = ceil(x_val)

    no_terms() = MOI.ScalarAffineTerm{Float64}[]

    # Left child: ≤ floor(x_val)
    id_left = MathOptState.next_id!(local_row_tracker)
    left_row = MathOptState.LocalRow(
        id_left, no_terms(), MOI.LessThan(floor_val)
    )
    left_fwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalRowChangeDiff(
            [MathOptState.AddLocalRowChange(left_row)],
            MathOptState.RemoveLocalRowChange[]
        )
    )
    left_bwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalRowChangeDiff(
            MathOptState.AddLocalRowChange[],
            [MathOptState.RemoveLocalRowChange(left_row)]
        )
    )

    # Right child: ≥ ceil(x_val)
    id_right = MathOptState.next_id!(local_row_tracker)
    right_row = MathOptState.LocalRow(
        id_right, no_terms(), MOI.GreaterThan(ceil_val)
    )
    right_fwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalRowChangeDiff(
            [MathOptState.AddLocalRowChange(right_row)],
            MathOptState.RemoveLocalRowChange[]
        )
    )
    right_bwd = (
        MathOptState.DomainChangeDiff(),
        MathOptState.LocalRowChangeDiff(
            MathOptState.AddLocalRowChange[],
            [MathOptState.RemoveLocalRowChange(right_row)]
        )
    )

    left = TreeSearch.child_node(
        id_counter, parent, left_fwd, left_bwd;
        dual_bound = dual_bound,
        user_data = BPNodeData()
    )
    right = TreeSearch.child_node(
        id_counter, parent, right_fwd, right_bwd;
        dual_bound = dual_bound,
        user_data = BPNodeData()
    )
    return [left, right], [(id_left, orig_var), (id_right, orig_var)]
end
