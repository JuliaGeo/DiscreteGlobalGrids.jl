# A region of one level: a `GridInterface.Subset` of a level grid. GridInterface
# answers traits, location and geometry by index for it. The methods here are the
# ones that take a typed id, which GridInterface's subsets have no form for, and
# the ones that a subset built from ids answers without an index.

# The complete level grids this package builds.
const LevelGrid = Union{HierarchicalLevelGrid,AuthalicGrid{<:HierarchicalLevelGrid}}

"""
    PartialGrid(sys, level, ids; root = nothing)

A subset of `levelgrid(sys, level)`: the `GridInterface.Subset` of that level
grid, which `GridInterface.subset(levelgrid(sys, level), indices)` and
`chunks(levelgrid(sys, level))` also return.

`ids` are strictly ascending ids at `level`, stored by reference: naming a cell
and finding one are a read and a search of `ids`, and [`parentindices`](@ref)
resolves an id to its index in the complete level when it is read. The order and
the two end ids are checked on construction; an id between them that the level
does not hold throws an `ArgumentError` when its index is read. A
[`CellVector`](@ref) is taken over as it is, windows and all.

`root` declares a cell that every member descends from. Trees start at it, and a
region that is the whole subtree of its root has its halo and border walked by
the system's own engine. [`descendant_grid`](@ref) is the constructor for a whole
subtree.
"""
const PartialGrid{G<:LevelGrid,V<:AbstractVector{Int},R} = GridInterface.Subset{G,V,R}

function PartialGrid(sys::AbstractHierarchicalGridSystem, l::Integer, ids::AbstractVector;
        root=nothing)
    complete = levelgrid(sys, Int(l))
    cells = _level_indices(complete, ids)
    root === nothing || _check_root(sys, root, Int(l), cells)
    return GridInterface.Subset(complete, cells; root)
end

"""
    IdIndices(ids, grid) <: AbstractVector{Int}

The indices in the complete level `grid` of the strictly ascending `ids`, each
resolved when it is read. Ids ascend with their indices, so a search for an index
is one for its id.
"""
struct IdIndices{ID,I<:AbstractVector{ID},G<:LevelGrid} <: AbstractVector{Int}
    ids::I
    grid::G
end

Base.size(w::IdIndices) = size(w.ids)
Base.IndexStyle(::Type{<:IdIndices}) = Base.IndexLinear()
Base.@propagate_inbounds function Base.getindex(w::IdIndices, k::Int)
    c = w.ids[k]
    i = localindex(w.grid, c)
    i === nothing && _throw_not_held(w.grid, c)
    return i
end
GridInterface.is_strictly_ascending(w::IdIndices) = Helpers.strictly_increasing(w.ids)

function Base.searchsortedfirst(w::IdIndices, i::Integer, lo::T, hi::T,
        o::Base.Order.ForwardOrdering) where {T<:Integer}
    i < 1 && return lo
    i > ncells(w.grid) && return hi + one(T)
    return searchsortedfirst(w.ids, cell_id(w.grid, Int(i)), lo, hi, o)
end
function Base.searchsortedlast(w::IdIndices, i::Integer, lo::T, hi::T,
        o::Base.Order.ForwardOrdering) where {T<:Integer}
    i < 1 && return lo - one(T)
    i > ncells(w.grid) && return hi
    return searchsortedlast(w.ids, cell_id(w.grid, Int(i)), lo, hi, o)
end

@noinline _throw_not_held(grid, c) = throw(ArgumentError(
    "$c is not a level-$(level(grid)) cell of $(nameof(typeof(system(grid))))"))

function _level_indices(complete, ids)
    sys = system(complete)
    ID = first(cellidtypes(sys))
    eltype(ids) === ID || throw(ArgumentError(
        "ids must be a $ID vector for $(typeof(sys)), got eltype $(eltype(ids))"))
    return IdIndices(ids, complete)
end

function _check_root(sys, root, l::Int, cells)
    ID = first(cellidtypes(sys))
    root isa ID || throw(ArgumentError(
        "root must be a $ID for $(typeof(sys)), got $(typeof(root))"))
    level(root) <= l || throw(ArgumentError(
        "root cell is at level $(level(root)), deeper than the grid's level $l"))
    isempty(cells) && return nothing
    under = if has_sorted_subtrees(sys)
        r = descendant_range(sys, root, l)
        first(cells) in r && last(cells) in r
    else
        all(c -> ancestor(sys, c, level(root)) == root, _member_ids(sys, l, cells))
    end
    under || throw(ArgumentError("ids must all be descendants of the root cell $root"))
    return nothing
end

_member_ids(sys, l, cells) = (cell_id(sys, l, i) for i in cells)
_member_ids(sys, l, cells::IdIndices) = cells.ids

function descendant_grid(sys::AbstractHierarchicalGridSystem, c::AbstractCellID, l::Integer)
    target = Int(l)
    target >= level(c) || throw(ArgumentError(
        "descendant_grid level $target is above the root cell's own level $(level(c))"))
    complete = levelgrid(sys, target)
    cells = has_sorted_subtrees(sys) ? descendant_range(sys, c, target) :
            _level_indices(complete, descendants(sys, c, target))
    return GridInterface.Subset(complete, cells; root=c)
end

# `AuthalicGrid`'s wrappability check.
_check_wrappable(::PartialGrid) = throw(ArgumentError(
    "wrap the SYSTEM, not the subset: `PartialGrid(AuthalicSystem(sys), level, ids)`. \
A subset is a property of the id set and the warp is a property of the system, and \
only that order keeps the tree cursor's index windows correct."))

# --- by typed id ------------------------------------------------------------

# A subset changes membership, never geometry: the complete level is the
# authority on every cell, with the system's exact areas and caps.
for f in (:cell_boundary, :cell_corners, :cell_centroid, :cell_geometry, :cell_area,
        :cell_extent)
    @eval $f(grid::PartialGrid, c::AbstractCellID) = $f(parent(grid), c)
end

# --- of a subset built from ids -----------------------------------------------

const IdGrid = PartialGrid{<:LevelGrid,<:IdIndices}

@inline function cell_id(grid::IdGrid, i::Integer)
    ids = grid.cells.ids
    checkbounds(Bool, ids, i) || _throw_bounds(grid, i)
    return @inbounds ids[i]
end
@noinline _throw_bounds(grid, i) = throw(BoundsError(grid, i))

function localindex(grid::IdGrid, c::AbstractCellID)
    target = _canonical(parent(grid), c)
    target === nothing && return nothing
    ids = grid.cells.ids
    i = searchsortedfirst(ids, target)
    return i <= length(ids) && @inbounds(ids[i]) == target ? i : nothing
end

for f in (:cell_boundary, :cell_corners, :cell_centroid, :cell_geometry, :cell_area,
        :cell_extent)
    @eval $f(grid::IdGrid, i::Integer) = $f(parent(grid), cell_id(grid, i))
end

# --- membership and bounds ------------------------------------------------------

# Membership as a predicate, so that `filter(in(sub), ring(complete, c, k))`, the
# subset law of `neighbors`, runs.
Base.in(c::AbstractCellID, grid::PartialGrid) = localindex(grid, c) !== nothing

# The k-disc bound is the system's own, which GridInterface's sum over rings
# may exceed.
maxneighbors(grid::PartialGrid, k::Integer, connectivity::Connectivity=Vertex()) =
    maxneighbors(parent(grid), k, connectivity)

function Base.show(io::IO, grid::PartialGrid)
    print(io, "PartialGrid(", nameof(typeof(system(grid))), ", level=", level(grid),
        ", ncells=", ncells(grid))
    grid.root === nothing || print(io, ", root=", grid.root)
    print(io, ")")
end

Base.show(io::IO, ::MIME"text/plain", grid::PartialGrid) = show(io, grid)
