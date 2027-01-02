# ===========================================================================
# A multi-level cell set: an ordinary grid whose cells come from several levels
# of one system. Parent system, not parent grid.
#
# Two layouts:
#  - sorted (has_sorted_subtrees): cells in curve order at the reference level,
#    keys[i] = first(descendant_range(sys, cells[i], ref)), strictly ascending.
#    localindex is one descendant_range + a binary search; the tree is the
#    window-mode HierarchyCursor; cellat goes through the reference level.
#  - unsorted: cells sorted by (level, id) with a level-offset table; localindex
#    is a binary search in that level's run; the tree is the SelectionCursor.
# ===========================================================================

"""
    MultiLevelSet(sys, cells; check = true, reference_level = nothing, contained = nothing)

A grid over cells drawn from several levels of system `sys`. Law: no member is
an ancestor of another (checked in O(n) on sorted systems). Geometry forwards
to `levelgrid(sys, level(c))`; identity is the typed id; it answers `system`
and refuses `globalindex`; its tessellation trait is the system's refinement
trait; it is non-conforming (hanging vertices) so it has no dual.

Members are stored in descendant-range order at the reference level on a
system with sorted subtrees, and in `(level, id)` order otherwise.

The **reference level** is the depth the set speaks about: the level its keys,
[`expand_to_reference`](@ref) and analytic location are stated at. It defaults
to the deepest member's level; `reference_level` names a deeper one (a
coverage refined to level 12 that happened to emit nothing deeper than 9 still
speaks about level 12). An empty set needs it, having no member to read it
from.

`contained` is an optional flag per member, in the order of `cells`: whether
the member was proven to lie inside the target of the coverage that built the
set ([`iscontained`](@ref)). Default: no member is flagged.

The set is a grid and is addressed by index: `1:ncells(set)`, with
`cell_id(set, i)` the `i`th member's id. It is not a container of ids;
[`cell_ids`](@ref)`(set)` is the members' ids as a vector, in index order.

Two regrid behaviours, both available:

- **direct**: pass the set itself; each member is one column (one polygon).
  New behaviour, 2-7x faster; differs from the expansion where a coarse
  member's polygon differs from the union of its fine descendants
  (non-congruent systems, densified boundaries).
- **expanded**: pass [`expand_to_reference`](@ref)`(set)`, the subset of the
  reference level holding every member's descendants; bit-identical to today's
  expansion path. [`aggregation_pairs`](@ref) maps its columns back to members.
"""
struct MultiLevelSet{S,ID}
    system::S
    cells::Vector{ID}
    keys::Vector{Int}         # sorted layout; empty otherwise
    offsets::Vector{Int}      # unsorted layout: run of level l is offsets[l-l0+1]:offsets[l-l0+2]-1
    reference_level::Int
    sorted::Bool
    contained::BitVector      # parallel to `cells`
end
GridInterface.isgrid(::MultiLevelSet) = true

function MultiLevelSet(sys, cells::AbstractVector; check::Bool=true,
        reference_level::Union{Nothing,Integer}=nothing,
        contained::Union{Nothing,AbstractVector{Bool}}=nothing)
    ID = eltype(cells)
    if isempty(cells)
        reference_level === nothing && throw(ArgumentError(
            "an empty multi-level set has no member to read its reference level from; pass `reference_level`"))
        ref = Int(reference_level)
    else
        deepest = maximum(level, cells)
        ref = reference_level === nothing ? deepest : Int(reference_level)
        ref >= deepest || throw(ArgumentError(
            "reference level $ref is above the deepest member's level $deepest"))
    end
    flags = contained === nothing ? falses(length(cells)) : contained
    length(flags) == length(cells) || throw(ArgumentError(
        "`contained` needs one flag per cell: got $(length(flags)) for $(length(cells)) cells"))
    if has_sorted_subtrees(sys)
        keys = [first(descendant_range(sys, c, ref)) for c in cells]
        perm = sortperm(keys)
        cs = Vector{ID}(cells[perm]); ks = keys[perm]
        s = MultiLevelSet{typeof(sys),ID}(sys, cs, ks, Int[], ref, true, BitVector(flags[perm]))
        check && (isantichain(s) || throw(ArgumentError("a member is an ancestor of another (or duplicated)")))
        return s
    end
    l0 = first(levels(sys))
    perm = sortperm(cells; by=c -> (level(c), c))
    cs = Vector{ID}(cells[perm])
    offsets = zeros(Int, max(ref - l0 + 2, 1))
    for c in cs
        offsets[level(c)-l0+2] += 1
    end
    offsets[1] = 1
    offsets = cumsum(offsets)
    s = MultiLevelSet{typeof(sys),ID}(sys, cs, Int[], offsets, ref, false, BitVector(flags[perm]))
    check && (isantichain(s) || throw(ArgumentError("a member is an ancestor of another (or duplicated)")))
    return s
end

# --- the members' ids --------------------------------------------------------

"""
    cell_ids(set::MultiLevelSet) -> Vector

The members' typed ids in index order: `cell_ids(set)[i] == cell_id(set, i)`.
The set is a grid, not a container of ids, so this is the one way to the ids
as a collection. It is the stored vector, not a copy: do not mutate it.
"""
function cell_ids end
cell_ids(s::MultiLevelSet) = s.cells

function Base.show(io::IO, s::MultiLevelSet)
    print(io, "MultiLevelSet(", nameof(typeof(s.system)), ", ", length(s.cells), " cells")
    isempty(s.cells) || print(io, ", levels ", minimum(level, s.cells), ":", maximum(level, s.cells))
    print(io, ")")
end
Base.show(io::IO, ::MIME"text/plain", s::MultiLevelSet) = show(io, s)

"""
    iscontained(set::MultiLevelSet, i::Integer) -> Bool

Whether the set's `i`th cell was **proven** to lie inside the target of the
coverage that built the set: `Within` was asked of it and held. A set built
any other way flags no member. `false` on a coverage result means one of two
things, told apart by the cell's level:

  - above the traversal's maximum depth, the cell was asked and the target's
    boundary crosses it — exact, in both directions.
  - at the maximum depth, the cell was never asked: the traversal ran out of
    depth and emitted it to cover. It may or may not fit.

In `level` mode the maximum depth *is* the reference level. In `maxcells` mode
the maximum depth is the `maxlevel` cap, and a budget that stopped short of it
— the ordinary case — carries an exact flag on every member.

The asymmetry is the contract: `Within` allocates ~48 KB per call against
~600 B for `Intersects`, and labelling thousands of reference-level cells
exactly changes no member of the set. `true` implies inside; code needing
exact containment asks `Within` of the few cells it cares about.

`argmin(level, cell_ids(set))` is therefore not "the coarsest cell inside the target":
every emission can be unproven. [`coarsest_contained`](@ref) reads this flag.
"""
iscontained(s::MultiLevelSet, i::Integer) = s.contained[i]

"""
    coarsest_contained(set::MultiLevelSet) -> cell id or `nothing`

The shallowest cell of `set` **proven** inside the coverage target, or
`nothing` when none was — see [`iscontained`](@ref) for what "proven" leaves
out. Maximum-depth cells are never tested, so a set of nothing but those
answers `nothing` even where some fit. A budget set answers `nothing` while
nothing has been refined far enough to fit inside the target; the answer
appears as the budget grows.

```julia
set = MultiLevelSet(sys, tile; level = 12)
cell = coarsest_contained(set)          # `nothing`, or a cell that fits in `tile`
```

Ties go to the first such cell in the set's own order.
"""
function coarsest_contained(s::MultiLevelSet)
    best = nothing
    for i in eachindex(s.cells)
        s.contained[i] || continue
        (best === nothing || level(s.cells[i]) < level(best)) && (best = s.cells[i])
    end
    return best
end

"""
    isantichain(s::MultiLevelSet) -> Bool

No member is an ancestor of another. O(n) from the keys on sorted systems,
O(n · depth) with `ancestor` otherwise.
"""
function isantichain(s::MultiLevelSet)
    if s.sorted
        for i in 2:length(s.cells)
            prev = descendant_range(s.system, s.cells[i-1], s.reference_level)
            s.keys[i] > last(prev) || return false
        end
        return true
    end
    members = Set(s.cells)
    length(members) == length(s.cells) || return false
    for c in s.cells, l in first(levels(s.system)):level(c)-1
        ancestor(s.system, c, l) in members && return false
    end
    return true
end

system(s::MultiLevelSet) = s.system
gridrelation(::MultiLevelSet) = ParentSystem()
ncells(s::MultiLevelSet) = length(s.cells)
Base.@propagate_inbounds function cell_id(s::MultiLevelSet, i::Integer)
    @boundscheck (1 <= i <= length(s.cells)) || throw(BoundsError(s, i))
    return @inbounds s.cells[i]
end
cellidtypes(s::MultiLevelSet{S,ID}) where {S,ID} = (ID,)

@inline _lg(s::MultiLevelSet, c) = levelgrid(s.system, level(c))
_refgrid(s::MultiLevelSet) = levelgrid(s.system, s.reference_level)

GOC.best_manifold(s::MultiLevelSet) = best_manifold(_refgrid(s))
cellshape(s::MultiLevelSet) = cellshape(_refgrid(s))
edgekind(s::MultiLevelSet) = edgekind(_refgrid(s))
has_expensive_cell_geometry(s::MultiLevelSet) = has_expensive_cell_geometry(_refgrid(s))
tessellation(s::MultiLevelSet) = has_congruent_refinement(s.system) ? Tessellating() : Overlapping()
conformity(s::MultiLevelSet) = NonConforming()
winding(s::MultiLevelSet, ::Connectivity) = tessellation(s) isa Tessellating ? CounterClockwise() : Unordered()
# Members of different levels have no neighbour arithmetic in common.
has_analytic_neighbors(::MultiLevelSet) = false
# Analytic through the reference level. Under non-congruent refinement members
# overlap and this is the hierarchy's answer (one containing member, not
# necessarily the lowest index); the PRD lets an analytic answer win there.
has_analytic_location(s::MultiLevelSet) = s.sorted && has_analytic_location(_refgrid(s))

# The verbs left to GridInterface, which a `GridInterface.GridAndCache` computes from what it holds.
GridInterface.derivedverbs(::MultiLevelSet) = (GridInterface.cellsize, grid_extent, GridInterface.cellsat,
    GridInterface.query, GridInterface.query_candidates, GridInterface.halo, GridInterface.border,
    GridInterface.interior, GridInterface.Structured.blockextent)

# Geometry: one forwarding step, type stable iff `levelgrid(sys, ::Int)` has one
# concrete return type for every level.
for f in (:cell_boundary, :cell_geometry, :cell_centroid, :cell_area, :cell_extent, :cell_corners)
    @eval Base.@propagate_inbounds function $f(s::MultiLevelSet, i::Integer)
        c = cell_id(s, i)
        return $f(_lg(s, c), c)
    end
end
# The typed-id forms read the id's own level grid, with no membership lookup.
for f in (:cell_boundary, :cell_geometry, :cell_centroid, :cell_area, :cell_extent, :cell_corners)
    @eval $f(s::MultiLevelSet, c::AbstractCellID) = $f(_lg(s, c), c)
end
function cell_contains(s::MultiLevelSet, i::Integer, p)
    c = cell_id(s, i)
    g = _lg(s, c)
    return cell_contains(g, localindex(g, c), p)
end

function localindex(s::MultiLevelSet, c)
    level(c) <= s.reference_level || return nothing
    if s.sorted
        k = first(descendant_range(s.system, c, s.reference_level))
        i = searchsortedfirst(s.keys, k)
        (i <= length(s.cells) && @inbounds(s.cells[i]) == c) || return nothing
        return i
    end
    l0 = first(levels(s.system))
    li = level(c) - l0 + 1
    (1 <= li < length(s.offsets)) || return nothing
    lo, hi = s.offsets[li], s.offsets[li+1] - 1
    i = searchsortedfirst(s.cells, c, lo, hi, Base.Order.By(x -> (level(x), x)))
    (i <= hi && @inbounds(s.cells[i]) == c) || return nothing
    return i
end
localindex(s::MultiLevelSet, c::Integer) = throw(ArgumentError("a multi-level set does not use Int indices as ids; pass a typed id"))

"""
    member_at_reference(s, p) -> Union{Int,Nothing}

The member whose subtree holds reference-level index `p`.
"""
@inline function member_at_reference(s::MultiLevelSet, p::Int)
    i = searchsortedlast(s.keys, p)
    i >= 1 || return nothing
    return p <= last(descendant_range(s.system, @inbounds(s.cells[i]), s.reference_level)) ? i : nothing
end

# Analytic location (sorted layout over an analytic reference level): locate
# at the reference level, then map to the member. Exact geometrically only
# under congruent refinement; elsewhere it is the hierarchy's answer, which
# wins over the geometric tie rule (PRD).
function cellat(s::MultiLevelSet, p)
    if has_analytic_location(s)
        q = cellat(_refgrid(s), p)
        q === nothing && return nothing
        return member_at_reference(s, q)
    end
    return fallback_cellat(best_manifold(s), s, p)
end

# --- frontier and tree ------------------------------------------------------
fr_keys(s::MultiLevelSet) = s.keys
fr_system(s::MultiLevelSet) = s.system
fr_ref(s::MultiLevelSet) = s.reference_level
fr_n(s::MultiLevelSet) = length(s.cells)
@inline fr_level(s::MultiLevelSet, k) = level(@inbounds s.cells[k])
@inline fr_id(s::MultiLevelSet, k) = @inbounds s.cells[k]
@inline fr_emit(s::MultiLevelSet, k) = k
@inline fr_extent(s::MultiLevelSet, k) = cell_extent(s, k)

# `has_sorted_subtrees` is a type-level fact for every system seen so far, so
# this branch folds and the return type is concrete.
treeify(s::MultiLevelSet, bucket::Integer) =
    has_sorted_subtrees(s.system) ? HierarchyCursor(s; bucket) : SelectionCursor(s; bucket)

"""
    MLSFrontier(set, indices, emit)

A window of a sorted multi-level set (ascending set indices): the frontier
behind `treeify(subset(set, …))` (emits local indices) and
`subtree(set, cells)` (emits set indices). Window mode, O(1) to build.
"""
struct MLSFrontier{M,V<:AbstractVector{Int},B}
    s::M
    pos::V
end
MLSFrontier(s, pos, emit::Bool) = MLSFrontier{typeof(s),typeof(pos),emit}(s, pos)
fr_keys(F::MLSFrontier) = view(F.s.keys, F.pos)
fr_system(F::MLSFrontier) = F.s.system
fr_ref(F::MLSFrontier) = F.s.reference_level
fr_n(F::MLSFrontier) = length(F.pos)
@inline fr_level(F::MLSFrontier, k) = level(@inbounds F.s.cells[F.pos[k]])
@inline fr_id(F::MLSFrontier, k) = @inbounds F.s.cells[F.pos[k]]
@inline fr_emit(F::MLSFrontier{M,V,true}, k) where {M,V} = @inbounds F.pos[k]
@inline fr_emit(F::MLSFrontier{M,V,false}, k) where {M,V} = k
@inline fr_emitted(F::MLSFrontier{M,V,true}, ks::AbstractVector{Int}) where {M,V} = view(F.pos, ks)
@inline fr_extent(F::MLSFrontier, k) = cell_extent(F.s, @inbounds F.pos[k])

function _mls_cursor(m::MultiLevelSet, pos, emit::Bool; root=nothing, bucket=1)
    m.sorted || return fallback_subtree(best_manifold(m), m, pos, bucket)
    return HierarchyCursor(MLSFrontier(m, pos, emit); root, bucket)
end

treeify(s::Subset{<:MultiLevelSet}, n::Integer) =
    s.parent.sorted ? _mls_cursor(s.parent, s.cells, false; root=s.root, bucket=n) :
    fallback_treeify(best_manifold(s), s, Int(n))
subtree(m::MultiLevelSet, cells::AbstractVector{<:Integer}; leaf_capacity=Balanced()) =
    _mls_cursor(m, cells, true; bucket=GridInterface.Trees.leaf_capacity(m, leaf_capacity))
subtree(m::MultiLevelSet, s::Subset; leaf_capacity=Balanced()) = parent(s) === m ?
    _mls_cursor(m, s.cells, true; root=s.root, bucket=GridInterface.Trees.leaf_capacity(m, leaf_capacity)) :
    subtree(m, parentindices(s); leaf_capacity)

"""
    hierarchy_chunks(set::MultiLevelSet, l) -> AbstractVector of subsets

The members grouped by their level-`l` ancestor (one window of the sorted
layout per ancestor, rooted at it); a member at or above level `l` is its own
chunk, rooted at itself. Sorted systems only. Also `GridInterface.chunks(set, l)`.
"""
function hierarchy_chunks(m::MultiLevelSet, l::Integer)
    m.sorted || throw(ArgumentError("chunks of a multi-level set need sorted subtrees"))
    sys, ref = m.system, m.reference_level
    ID = eltype(m.cells)
    starts = Int[]; roots = ID[]
    n = length(m.cells)
    k = 1
    while k <= n
        c = m.cells[k]
        push!(starts, k)
        if level(c) <= l
            push!(roots, c)
            k += 1
        else
            a = ancestor(sys, c, l)
            r = descendant_range(sys, a, ref)
            push!(roots, a)
            k = searchsortedlast(m.keys, last(r), k, n, Base.Order.Forward) + 1
        end
    end
    push!(starts, n + 1)
    return WindowChunks{typeof(m),ID}(m, starts, roots)
end
chunks(m::MultiLevelSet, l::Integer) = hierarchy_chunks(m, l)
# its chunks (and any subset of it) are covered through their root cells
subset_extent(::MultiLevelSet, s::Subset) = hierarchy_extent(s)

"""
    expand_to_reference(set::MultiLevelSet) -> Subset

The **expanded** regrid behaviour: the subset of `levelgrid(system, reference
level)` holding every member's descendants, in ascending index order. Its
parent indices are a lazy concatenation of `descendant_range`s (storage O(members));
its tree is the hierarchy cursor. Sorted systems only.
"""
function expand_to_reference(m::MultiLevelSet)
    m.sorted || throw(ArgumentError("expand_to_reference needs sorted subtrees"))
    rs = UnitRange{Int}[descendant_range(m.system, c, m.reference_level) for c in m.cells]
    return Subset(_refgrid(m), RangeCat(rs))
end

"""
    aggregation_pairs(s::MultiLevelSet) -> (rows, cols)

The 0/1 expansion of members to their reference-level descendants, as
`(rows, cols)` index vectors: row = reference-level index, col = member.
(Size of the expansion, by definition.)
"""
function aggregation_pairs(s::MultiLevelSet)
    s.sorted || throw(ArgumentError("needs sorted subtrees"))
    rows = Int[]; cols = Int[]
    for (i, c) in pairs(s.cells), r in descendant_range(s.system, c, s.reference_level)
        push!(rows, r); push!(cols, i)
    end
    return rows, cols
end
