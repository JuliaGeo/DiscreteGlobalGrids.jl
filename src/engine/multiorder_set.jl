# The multi-order face of `Hierarchy.MultiLevelSet`: what a coverage result is
# expanded to. The set itself — its collection surface, `iscontained`, its
# geometry and trees — is the hierarchy layer's (`src/hierarchy/multilevel.jl`).

"""
    curve_keys(set::MultiLevelSet) -> Vector{Int}

Return stored-cell sort keys. For sorted-subtree systems, each key is the start
of the cell's reference-level descendant range. Otherwise it is the cell's
index within its own level and is not comparable across levels.
"""
curve_keys(set::MultiLevelSet) = set.sorted ? set.keys :
    Int[_member_key(set, i) for i in 1:length(set.cells)]

# One member's key, without materialising the vector on an unsorted system.
@inline function _member_key(set::MultiLevelSet, i::Int)
    set.sorted && return @inbounds set.keys[i]
    c = set.cells[i]
    return something(globalindex(levelgrid(set.system, level(c)), c), 0)
end

"""
    level_ranges(set::MultiLevelSet, l::Integer) -> Vector{UnitRange{Int}}

Expand the set to sorted, disjoint index ranges in `levelgrid(sys, l)`,
merging adjacent ranges. Requires sorted subtrees and `l` no shallower than any
cell in the set.

!!! warning "Two things the expansion is not"
    Not universal: it throws where [`has_sorted_subtrees`](@ref) is `false`
    (A5). Branch on the trait, or expand with `descendants(sys, c, l)`.

    Not a covering. A cell is in the set because the *cell* is inside the
    target; under non-congruent refinement its descendants need not be, so the
    expansion can name leaves the target does not touch — most visibly inside a
    hole. See [`MultiOrderCoverage`](@ref).
"""
function level_ranges(set::MultiLevelSet, l::Integer)
    has_sorted_subtrees(set.system) || throw(ArgumentError(
        "$(typeof(set.system)) has no descendant ranges, so a multi-order set " *
        "cannot be expanded to index ranges"))
    target = Int(l)
    out = UnitRange{Int}[]
    for c in set.cells
        level(c) <= target || throw(ArgumentError(
            "cannot expand to level $target: the set contains a level-$(level(c)) cell"))
        r = descendant_range(set.system, c, target)
        if !isempty(out) && first(r) == last(out[end]) + 1
            out[end] = first(out[end]):last(r)
        else
            push!(out, r)
        end
    end
    return out
end

"""
    cellindices(set::MultiLevelSet, l::Integer) -> Vector{<:AbstractCellID}

The set expanded to level `l` as typed ids, ascending — [`level_ranges`](@ref)
resolved through `cell_id`. O(cells at `l`), so reach for the ranges instead
wherever the indices are what is wanted.
"""
function cellindices(set::MultiLevelSet, l::Integer)
    grid = levelgrid(set.system, Int(l))
    out = first(cellidtypes(set.system))[]
    for r in level_ranges(set, l), i in r
        push!(out, cell_id(grid, i))
    end
    return out
end
