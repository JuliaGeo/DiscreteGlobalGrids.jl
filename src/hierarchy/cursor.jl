# ===========================================================================
# The generic hierarchy cursor: one tree for complete levels, sorted subsets of
# a level, and multi-level sets, written only against the hierarchy primitives.
# It is the tree a provider hands out for its level grids (`hierarchy_tree`,
# wired into `GridInterface.treeify`); a provider's own tree wins.
#
# A "frontier" supplies, for window index k in 1:n:
#   fr_keys(F)[k]  ascending index at the reference level of the first
#                  descendant of member k (window mode only)
#   fr_level(F,k)  the member's level
#   fr_id(F,k)     the member's typed id
#   fr_emit(F,k)   the cell index the leaf emits for member k
#   fr_emitted(F,ks) the cell indices emitted for window indices `ks`, lazily
#   fr_extent(F,k) the member's own extent
# ===========================================================================

# Identity-emitting frontiers answer the window itself; key-emitting ones a
# view of their keys. `subtree_indices` of a cursor is O(1) through this.
@inline fr_emitted(F, ks::AbstractVector{Int}) = ks

"""
    LevelFrontier(grid, sys, ref)

Members are every cell of a complete level grid; key == cell index.
"""
struct LevelFrontier{G,S}
    grid::G
    sys::S
    ref::Int
    n::Int
end
LevelFrontier(grid, sys, ref::Integer) = LevelFrontier(grid, sys, Int(ref), ncells(grid))
fr_keys(F::LevelFrontier) = Base.OneTo(F.n)
@inline fr_level(F::LevelFrontier, k) = F.ref
@inline fr_id(F::LevelFrontier, k) = cell_id(F.grid, k)
@inline fr_emit(F::LevelFrontier, k) = k
@inline fr_extent(F::LevelFrontier, k) = cell_extent(F.grid, k)

"""
    SubsetFrontier(grid, sys, ref, keys, emitkeys)

Members are cells of one level at reference-level indices `keys` (ascending).
Leaves emit `keys[k]` when `emitkeys` (a `subtree` of a level grid: parent
indices), else `k` (a subset grid: its own local indices). Extents are asked of
`grid` at the emitted index.
"""
struct SubsetFrontier{G,S,K<:AbstractVector{Int},B}
    grid::G
    sys::S
    ref::Int
    keys::K
end
SubsetFrontier(grid, sys, ref, keys, emitkeys::Bool) =
    SubsetFrontier{typeof(grid),typeof(sys),typeof(keys),emitkeys}(grid, sys, Int(ref), keys)
fr_keys(F::SubsetFrontier) = F.keys
@inline fr_level(F::SubsetFrontier, k) = F.ref
@inline fr_emit(F::SubsetFrontier{G,S,K,true}, k) where {G,S,K} = @inbounds F.keys[k]
@inline fr_emit(F::SubsetFrontier{G,S,K,false}, k) where {G,S,K} = k
@inline fr_emitted(F::SubsetFrontier{G,S,K,true}, ks::AbstractVector{Int}) where {G,S,K} = view(F.keys, ks)
@inline fr_id(F::SubsetFrontier, k) = cell_id(F.grid, fr_emit(F, k))
@inline fr_extent(F::SubsetFrontier, k) = cell_extent(F.grid, fr_emit(F, k))

fr_n(F) = length(fr_keys(F))
fr_system(F) = F.sys
fr_ref(F) = F.ref

"""
    GlobalKeys(grid)

Lazy `globalindex(grid, cell_id(grid, k))` over `1:ncells(grid)`: the keys of
any subset type that answers `globalindex`, without materialising them.
"""
struct GlobalKeys{G} <: AbstractVector{Int}
    grid::G
    n::Int
end
GlobalKeys(g) = GlobalKeys(g, ncells(g))
Base.size(k::GlobalKeys) = (k.n,)
Base.IndexStyle(::Type{<:GlobalKeys}) = IndexLinear()
Base.getindex(k::GlobalKeys, i::Int) = globalindex(k.grid, cell_id(k.grid, i))::Int

# The members `lo:hi` of ascending `keys` that lie in the index range `r`, as
# an inclusive window (`hi < lo` when there are none).
@inline function _key_window(keys::AbstractVector{Int}, sys, ref::Int, r, lo::Int, hi::Int)
    a = searchsortedfirst(keys, first(r), lo, hi, Base.Order.Forward)
    return (a, searchsortedlast(keys, last(r), a, hi, Base.Order.Forward))
end
@inline function _key_window(keys::AbstractUnitRange{Int}, sys, ref::Int, r, lo::Int, hi::Int)
    off = first(keys) - 1
    return (max(lo, first(r) - off), min(hi, last(r) - off))
end
# Ids ascend with the index within a level, so two ids bound the window without
# resolving an index per probe.
@inline function _key_window(keys::GlobalKeys, sys, ref::Int, r, lo::Int, hi::Int)
    complete = levelgrid(sys, ref)
    before(x, c) = isless(cell_id(keys.grid, x), c)
    after(c, x) = isless(c, cell_id(keys.grid, x))
    a = lo - 1 + searchsortedfirst(lo:hi, cell_id(complete, first(r)); lt=before)
    return (a, a - 1 + searchsortedlast(a:hi, cell_id(complete, last(r)); lt=after))
end

# --- the root index: a coarse frontier above a system's roots -----------------

"""
    RootTree(sys; fanout = 16)

A packed `fanout`-ary index over a system's root cells, in a spatial (STR)
order, with precomputed union extents per group. The generic cursor descends it
between the synthetic root and the roots, so a system with tens of thousands of
roots (CopernicusDEM: 64,800) is not a flat fan-out. Built once, O(R) node
extents; a system returns it from [`root_tree`](@ref) (caching it).
"""
struct RootTree{ID,E}
    ids::Vector{ID}               # root ids in index order
    fanout::Int
    exts::Vector{Vector{E}}       # exts[L][k]: extent of group k at index level L (L = 1 groups roots)
    top::E                        # extent of everything
end

function RootTree(sys; fanout::Integer=16)
    f = Int(fanout)
    f >= 2 || throw(ArgumentError("fanout must be at least 2"))
    rc = rootcells(sys)
    E = typeof(descendant_extent(sys, first(rc)))
    ext0 = E[descendant_extent(sys, c) for c in rc]
    order = _str_order(ext0, f)
    ids = collect(rc)[order]
    cur = ext0[order]
    exts = Vector{E}[]
    while length(cur) > f
        nxt = E[reduce(Extents.union, @view cur[j:min(j + f - 1, end)]) for j in 1:f:length(cur)]
        push!(exts, nxt)
        cur = nxt
    end
    return RootTree{eltype(ids),E}(ids, f, exts, reduce(Extents.union, cur))
end
_ngroups(ri::RootTree, L) = L == 0 ? length(ri.ids) : length(ri.exts[L])

# sort-tile-recursive order on extent centres (longitude/z on the sphere)
_centre2(e::SphericalCap) = (atan(Float64(e.point[2]), Float64(e.point[1])), Float64(e.point[3]))
_centre2(e::Extents.Extent) = ((e.X[1] + e.X[2]) / 2, (e.Y[1] + e.Y[2]) / 2)
function _str_order(exts, f)
    n = length(exts)
    c = map(_centre2, exts)
    p = sortperm(c; by=first)
    nslab = max(1, ceil(Int, sqrt(n / f)))
    slab = cld(n, nslab)
    for j in 1:slab:n
        r = j:min(j + slab - 1, n)
        p[r] = p[r][sortperm(c[p[r]]; by=last)]
    end
    return p
end

"""
    root_tree(sys) -> Union{Nothing, RootTree}

Root-index hook of the generic cursor. `nothing` (default): the synthetic root
fans out to `rootcells(sys)` directly (fine for 12 or 122 roots). A system with
many roots returns a cached [`RootTree`](@ref) (or a provider-built one).
"""
root_tree(sys) = nothing

# --- the window-mode cursor ------------------------------------------------

"""
    HierarchyCursor(frontier; root = nothing, bucket = 1)

STI tree descending a system's own hierarchy from `rootcells` (through the
system's [`root_tree`](@ref) when it has one), or from `root`. A node is a
system cell with the contiguous window `lo:hi` of members beneath it, found by
two binary searches over `descendant_range`; below a cell whose every
descendant is a member, windows are offsets and nothing is searched. It stops
at a cell when its window holds `<= bucket` members or exactly that cell.
Requires `has_sorted_subtrees`. Building it is O(1).

[`node_cell`](@ref) is the cell a node stands for and [`node_indices`](@ref)
the cell indices beneath it.

`S` is whether the node is synthetic (the root above the system's roots, or a
root-index group): a type-level fact, because the two take their children
from different containers (`rootcells`, the index's ids, `children`), and a
cell node must not pay for that union.
"""
struct HierarchyCursor{F,ID,E,RI,S}
    fr::F
    top::Int        # first(levels(sys)); a node at level < top is synthetic (root or group)
    level::Int
    id::ID
    lo::Int
    hi::Int
    bucket::Int
    ri::RI          # nothing, or the system's RootTree
    gl::Int         # group level in `ri` (0: a cell node or a flat synthetic root)
    gk::Int         # group number at that level
    shift::Int      # window index minus reference index where every descendant is a member, else NOSHIFT
end

const NOSHIFT = typemin(Int)
# Whether window `lo:hi` is all of the reference-index range `r`.
@inline _shift(lo::Int, hi::Int, r) = hi - lo + 1 == length(r) ? lo - Int(first(r)) : NOSHIFT
# A complete level: window indices are reference indices at the root already.
_root_shift(fr) = NOSHIFT
_root_shift(::LevelFrontier) = 0

function HierarchyCursor(fr::F; root=nothing, bucket::Integer=1) where {F}
    sys = fr_system(fr)
    top = first(levels(sys))
    bucket >= 0 || throw(ArgumentError("bucket must be non-negative"))
    E = Base.promote_op(fr_extent, F, Int)
    if root === nothing
        ri = root_tree(sys)
        id = first(rootcells(sys))
        gl = ri === nothing ? 0 : length(ri.exts) + 1
        return HierarchyCursor{F,typeof(id),E,typeof(ri),true}(fr, top, top - 1, id, 1, fr_n(fr), Int(bucket), ri, gl, 1, _root_shift(fr))
    end
    n = fr_n(fr)
    shift = _shift(1, n, descendant_range(sys, root, fr_ref(fr)))
    return HierarchyCursor{F,typeof(root),E,Nothing,false}(fr, top, level(root), root, 1, n, Int(bucket), nothing, 0, 0, shift)
end

@inline _count(n::HierarchyCursor) = n.hi - n.lo + 1
@inline _synthetic(::HierarchyCursor{F,ID,E,RI,S}) where {F,ID,E,RI,S} = S
@inline _isgroup(n::HierarchyCursor{F,ID,E,RI,true}) where {F,ID,E,RI} = n.ri !== nothing && n.gl >= 1
@inline _isgroup(::HierarchyCursor{F,ID,E,RI,false}) where {F,ID,E,RI} = false

STI.isspatialtree(::Type{<:HierarchyCursor}) = true
STI.node_extent_is_expensive(::Type{<:HierarchyCursor}) = true
function split_weight(n::HierarchyCursor)
    c = max(0, _count(n))
    _isgroup(n) || return c
    ri = n.ri
    nr = length(ri.ids)
    span = min(ri.fanout^min(n.gl, 8), nr)     # roots under one group at this level
    return max(1, (c * span) ÷ nr)
end
# A root-index group keeps its parent's window, so its leaves are gathered from
# the windows of its own roots, in index order (roots are in STR order).
function subtree_indices(n::HierarchyCursor)
    _isgroup(n) || return fr_emitted(n.fr, n.lo:n.hi)
    ri = n.ri
    nr = length(ri.ids)
    span = n.gl > length(ri.exts) ? nr : ri.fanout^n.gl   # roots under one group at this level
    out = Int[]
    for k in (n.gk - 1) * span + 1:min(n.gk * span, nr)
        c = _child(n, @inbounds ri.ids[k])
        append!(out, fr_emitted(n.fr, c.lo:c.hi))
    end
    return out
end

# Emitted cell indices ascend with the window index in every frontier, so a
# window's span is its ends; a root-index group keeps its parent's window,
# still a bound over what its roots hold.
index_span(n::HierarchyCursor) = fr_span(n.fr, n.lo, n.hi)
fr_span(F, lo::Int, hi::Int) = lo <= hi ? (fr_emit(F, lo):fr_emit(F, hi)) : (1:0)

function STI.isleaf(n::HierarchyCursor)
    k = _count(n)
    k <= 0 && return true
    _isgroup(n) && return n.gl <= length(n.ri.exts) ? false : k <= n.bucket
    k <= n.bucket && return true
    n.level >= fr_ref(n.fr) && return true
    return k == 1 && fr_level(n.fr, n.lo) <= n.level
end

# The ids children are taken from: rootcells at a flat synthetic root, the root
# index's ids below a group (every synthetic node of an indexed system is one),
# the system's children at a cell. One method per case, so that each infers
# its own container.
_child_ids(n::HierarchyCursor{F,ID,E,Nothing,true}) where {F,ID,E} = rootcells(fr_system(n.fr))
_child_ids(n::HierarchyCursor{F,ID,E,<:RootTree,true}) where {F,ID,E} = n.ri.ids
_child_ids(n::HierarchyCursor{F,ID,E,RI,false}) where {F,ID,E,RI} = children(fr_system(n.fr), n.id)
function _child_range(n::HierarchyCursor, ids)
    _isgroup(n) || return 1:length(ids)
    f = n.ri.fanout
    nk = _ngroups(n.ri, n.gl - 1)
    lo = n.gl > length(n.ri.exts) ? 1 : (n.gk - 1) * f + 1
    hi = n.gl > length(n.ri.exts) ? nk : min(n.gk * f, nk)
    return lo:hi
end
@inline function _kth_child(n::HierarchyCursor{F,ID,E,RI}, ids, k) where {F,ID,E,RI}
    if _isgroup(n) && n.gl >= 2
        return HierarchyCursor{F,ID,E,RI,true}(n.fr, n.top, n.level, n.id, n.lo, n.hi, n.bucket, n.ri, n.gl - 1, k, n.shift)
    end
    return _child(n, @inbounds ids[k])
end

@inline function _child(n::HierarchyCursor{F,ID,E,RI}, cid) where {F,ID,E,RI}
    fr = n.fr
    r = descendant_range(fr_system(fr), cid, fr_ref(fr))
    if n.shift != NOSHIFT
        lo, hi, shift = Int(first(r)) + n.shift, Int(last(r)) + n.shift, n.shift
    else
        lo, hi = _key_window(fr_keys(fr), fr_system(fr), fr_ref(fr), r, n.lo, n.hi)
        shift = _shift(lo, hi, r)
    end
    return HierarchyCursor{F,ID,E,RI,false}(fr, n.top, n.level + 1, cid, lo, hi, n.bucket, n.ri, 0, 0, shift)
end
_nonempty(n) = _count(n) > 0

function STI.getchild(n::HierarchyCursor)
    ids = _child_ids(n)
    return Iterators.filter(_nonempty, (_kth_child(n, ids, k) for k in _child_range(n, ids)))
end
STI.nchild(n::HierarchyCursor) = count(_ -> true, STI.getchild(n))
function STI.getchild(n::HierarchyCursor, i::Int)
    k = 0
    for c in STI.getchild(n)
        k += 1
        k == i && return c
    end
    throw(BoundsError(n, i))
end

# The root of a tree on the sphere stands for all of it; on the plane, for the
# union of the roots.
_root_extent(sys) = _root_extent(best_manifold(sys), sys)
_root_extent(::GOC.Spherical, sys) = SphericalCap(UnitSphericalPoint(0.0, 0.0, 1.0), nextfloat(Float64(pi)))
_root_extent(::GOC.Manifold, sys) = mapreduce(r -> descendant_extent(sys, r), Extents.union, rootcells(sys))

function STI.node_extent(n::HierarchyCursor)
    sys = fr_system(n.fr)
    if _isgroup(n)
        ri = n.ri
        return n.gl > length(ri.exts) ? ri.top : @inbounds ri.exts[n.gl][n.gk]
    end
    _synthetic(n) && return _root_extent(sys)
    if _count(n) == 1 && fr_level(n.fr, n.lo) == n.level
        return fr_extent(n.fr, n.lo)          # the node is the member: its own extent
    end
    return descendant_extent(sys, n.id)             # covering law
end

"""
    LeafEntries

Lazy `(emitted index, extent)` pairs over a leaf's window: an
`AbstractVector` with no storage.
"""
struct LeafEntries{F,E} <: AbstractVector{Tuple{Int,E}}
    fr::F
    lo::Int
    n::Int
end
Base.size(e::LeafEntries) = (e.n,)
Base.IndexStyle(::Type{<:LeafEntries}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(e::LeafEntries, i::Int)
    k = e.lo + i - 1
    return (fr_emit(e.fr, k), fr_extent(e.fr, k))
end

# A bucketed leaf (the sweep shape) builds its entries once per visit: the pair
# search reads a leaf's entries once per opposing cell, so a lazy vector would
# recompute every extent that many times. A one-cell leaf (the query shape)
# stays lazy.
function STI.child_indices_extents(n::HierarchyCursor{F,ID,E}) where {F,ID,E}
    STI.isleaf(n) || _throw_notleaf()
    entries = LeafEntries{F,E}(n.fr, n.lo, max(0, _count(n)))
    return n.bucket > 1 ? collect(entries) : entries
end

@noinline _throw_notleaf() = throw(ArgumentError("child_indices_extents is only valid for leaf nodes"))

# --- the selection-mode cursor (systems without sorted subtrees) -------------

"""
    SelectionCursor(frontier; root = nothing, bucket = 1)

The variant for systems without sorted subtrees: a node carries the window
indices of its members, and children are found by bucketing them with
`ancestor`. O(n · depth) ancestor calls and one vector per node: the one tree
in the package that is not O(1) to build.
"""
struct SelectionCursor{F,ID}
    fr::F
    top::Int
    level::Int
    id::ID
    sel::Vector{Int}
    bucket::Int
end

function SelectionCursor(fr::F; root=nothing, bucket::Integer=1) where {F}
    sys = fr_system(fr)
    top = first(levels(sys))
    bucket >= 0 || throw(ArgumentError("bucket must be non-negative"))
    sel = collect(1:fr_n(fr))
    if root === nothing
        id = first(rootcells(sys))
        return SelectionCursor{F,typeof(id)}(fr, top, top - 1, id, sel, Int(bucket))
    end
    return SelectionCursor{F,typeof(root)}(fr, top, level(root), root, sel, Int(bucket))
end

STI.isspatialtree(::Type{<:SelectionCursor}) = true
STI.node_extent_is_expensive(::Type{<:SelectionCursor}) = true
@inline _synthetic(n::SelectionCursor) = n.level < n.top
split_weight(n::SelectionCursor) = length(n.sel)
# the selection order is the members' order, not the walk's: collect leaves in
# traversal order (STI's contract), still without touching extents
subtree_indices(n::SelectionCursor) = _sel_indices!(Int[], n)
function _sel_indices!(out, n::SelectionCursor)
    if STI.isleaf(n)
        for k in n.sel; push!(out, fr_emit(n.fr, k)); end
    else
        for c in _sel_children(n); _sel_indices!(out, c); end
    end
    return out
end

# the selection's emitted extrema: O(members), on the one tree that is O(n) anyway
function index_span(n::SelectionCursor)
    isempty(n.sel) && return 1:0
    lo, hi = extrema(k -> fr_emit(n.fr, k), n.sel)
    return lo:hi
end

function STI.isleaf(n::SelectionCursor)
    k = length(n.sel)
    k <= n.bucket && return true
    n.level >= fr_ref(n.fr) && return true
    return k == 1 && fr_level(n.fr, n.sel[1]) <= n.level
end

_child_ids(n::SelectionCursor) = _synthetic(n) ? rootcells(fr_system(n.fr)) : children(fr_system(n.fr), n.id)

function _sel_children(n::SelectionCursor{F,ID}) where {F,ID}
    fr = n.fr
    sys = fr_system(fr)
    ids = collect(_child_ids(n))
    buckets = [Int[] for _ in ids]
    cl = n.level + 1
    for k in n.sel
        lk = fr_level(fr, k)
        lk < cl && continue
        a = lk == cl ? fr_id(fr, k) : ancestor(sys, fr_id(fr, k), cl)
        j = searchsortedfirst(ids, a)
        (j <= length(ids) && ids[j] == a) || throw(ArgumentError("member $(fr_id(fr, k)) is not under node $(n.id)"))
        push!(buckets[j], k)
    end
    return SelectionCursor{F,ID}[SelectionCursor{F,ID}(fr, n.top, cl, ids[j], buckets[j], n.bucket)
                                 for j in eachindex(ids) if !isempty(buckets[j])]
end
STI.getchild(n::SelectionCursor) = _sel_children(n)
STI.getchild(n::SelectionCursor, i::Int) = _sel_children(n)[i]
STI.nchild(n::SelectionCursor) = length(_sel_children(n))

function STI.node_extent(n::SelectionCursor)
    sys = fr_system(n.fr)
    _synthetic(n) && return _root_extent(sys)
    if length(n.sel) == 1 && fr_level(n.fr, n.sel[1]) == n.level
        return fr_extent(n.fr, n.sel[1])
    end
    return descendant_extent(sys, n.id)
end

function STI.child_indices_extents(n::SelectionCursor)
    STI.isleaf(n) || _throw_notleaf()
    return [(fr_emit(n.fr, k), fr_extent(n.fr, k)) for k in n.sel]
end

# --- what a node is ------------------------------------------------------------

const AnyHierarchyCursor = Union{HierarchyCursor,SelectionCursor}

"""
    node_cell(node) -> Union{AbstractCellID,Nothing}

The cell a node of a [`HierarchyCursor`](@ref) or [`SelectionCursor`](@ref)
stands for, or `nothing` above the system's roots.
"""
node_cell(n::AnyHierarchyCursor) = _synthetic(n) ? nothing : n.id

"""
    node_indices(node) -> AbstractVector{Int}

The ascending cell indices beneath a node of a [`HierarchyCursor`](@ref) or
[`SelectionCursor`](@ref): an O(1) window of the first, the stored members of
the second. `subtree_indices` gives the same indices in traversal order.
"""
node_indices(n::HierarchyCursor) = _isgroup(n) ? sort!(subtree_indices(n)) : fr_emitted(n.fr, n.lo:n.hi)
node_indices(n::SelectionCursor) = fr_emitted(n.fr, n.sel)

best_manifold(n::AnyHierarchyCursor) = best_manifold(fr_system(n.fr))

function Base.show(io::IO, n::AnyHierarchyCursor)
    print(io, nameof(typeof(n)), "(", nameof(typeof(fr_system(n.fr))), ", level=")
    _synthetic(n) ? print(io, "root") : print(io, n.level, ", id=", n.id)
    print(io, ", ncells=", split_weight(n), ")")
end
Base.show(io::IO, ::MIME"text/plain", n::AnyHierarchyCursor) = show(io, n)

# --- entry points: the tree of a level grid or a subset of one ----------------

_cursor(fr, sys; root=nothing, bucket=1) =
    has_sorted_subtrees(sys) ? HierarchyCursor(fr; root, bucket) : SelectionCursor(fr; root, bucket)

_subset_keys(g) = GlobalKeys(g)
_subset_keys(s::Subset) = gridrelation(s.parent) isa NoParent ? s.cells : GlobalKeys(s)
_subset_root(g) = nothing
_subset_root(s::Subset) = s.root

"""
    hierarchy_tree(grid; bucket = 1)

The generic hierarchy cursor over a complete level grid or a subset of one,
with up to `bucket` members per leaf: what a level grid's
`GridInterface.treeify(grid, n)` returns once wired to it, O(1) to build when
the system has sorted subtrees, with the system's [`root_tree`](@ref) above
its roots. Leaf entries are stored per visit only when `bucket > 1`: the
one-cell tree is lazy throughout.
"""
function hierarchy_tree(grid; bucket::Integer=1)
    sys = system(grid)
    ref = level(grid)
    if gridrelation(grid) isa NoParent
        return _cursor(LevelFrontier(grid, sys, ref), sys; bucket)
    end
    fr = SubsetFrontier(grid, sys, ref, _subset_keys(grid), false)
    return _cursor(fr, sys; root=_subset_root(grid), bucket)
end
