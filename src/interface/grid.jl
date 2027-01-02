# ---------------------------------------------------------------------------
# The grid verbs. GridInterface documents the ones it owns; a docstring here
# says only what differs on this package's grids and cell containers. `Int`
# arguments are dense local indices; `AbstractCellID` arguments are cell
# identities. Points are `GO.UnitSphericalPoint`s (`GO` is `GeometryOps`); this
# package re-exports the type, so an implementor writes `UnitSphericalPoint`.
#
# A hierarchical system implements the five level-grid primitives as
# system-level methods instead; see `src/interface/system.jl`. `levelgrid`
# returns a `HierarchicalLevelGrid`, which forwards to them.
# ---------------------------------------------------------------------------

"""
    rawid(c::AbstractCellID) -> Integer

The encoded integer behind a typed cell id: the `UInt64` of an `H3Cell` or
`Z7Cell`, the linear index of a [`LevelCell`](@ref).

This is the value to write to disk, print in hex, or hand to a C library — not
an index, and not something to do arithmetic on unless the system documents
what the arithmetic means. Round-tripping it back into a typed id needs the id
type (and, for [`LevelCell`](@ref)-style schemes, the level), so `rawid` is
lossy on its own; prefer passing typed ids.
"""
function rawid end

"""
    cellidtypes(sys::AbstractHierarchicalGridSystem) -> Tuple{Vararg{Type{<:AbstractCellID}}}

The id schemes of a system, canonical first. **Required** of a system, as a
constant tuple, so that `first(cellidtypes(sys))` folds to a type. A grid of a
system answers its system's.
"""
cellidtypes

"""
    localindex(collection, c::AbstractCellID) -> Union{Int,Nothing}

On a [`CellVector`](@ref) or a cell lookup, the index of `c` in that
collection's own storage. A cell at another level is not held, so the answer is
`nothing`.
"""
localindex

"""
    globalindex(collection, c::AbstractCellID) -> Union{Int,Nothing}
    globalindex(sys::AbstractHierarchicalGridSystem, c::AbstractCellID) -> Union{Int,Nothing}

The index of `c` in the complete grid of its level, or `nothing` when
`collection` does not hold `c`. Ask the level grid, `globalindex(levelgrid(sys, l), c)`,
for the index of a cell outside a region.
"""
globalindex

# The two spaces coincide at both ends of the hierarchy, and saying so once here
# is what lets generic code ask for a local index and be right either way.
#
# A grid's dense order IS its own storage, so a grid implements `localindex` and
# reads its global index off that (`fallbacks/package_grid.jl`); a subset reads
# it off the grid it is carved out of. A system
# only ever names the complete level, so it implements `globalindex` and its
# local index is the same number.
localindex(sys::AbstractHierarchicalGridSystem, c::AbstractCellID) =
    globalindex(sys, c)

# ===========================================================================
# Geometry
# ===========================================================================

"""
    cell_geometry(set::MultiLevelSet, c::AbstractCellID)
    cell_geometry(grid, h::SubsetIndexedCell)

The polygon of a cell named by its id at any of a [`MultiLevelSet`](@ref)'s
levels, or by a handle from a [`mapneighbors`](@ref) sweep. A system takes no
cells: ask `levelgrid(sys, level(c))`.
"""
cell_geometry

# ===========================================================================
# Location
# ===========================================================================

"""
    cellat(grid, lon::Real, lat::Real)

[`cellat`](@ref) for a longitude and latitude in **degrees**. The level grids of
each system document their own tie rule for a point on a shared boundary.
"""
cellat

# ===========================================================================
# Topology
# ===========================================================================

"""
    neighbors(grid, c::AbstractCellID, k = 1; connectivity = Vertex())
    neighbors(grid, i::Int, k = 1; connectivity = Vertex()) -> AbstractVector{Int}

On this package's grids and cell containers the cell may be named by its id, and
the answer then holds ids. `k` is an `Integer` or a `Val`: with `Val(k)` on a
complete level, a declared [`maxring`](@ref) sizes the container at compile time
and nothing is allocated.

# Order

Every ring is counter-clockwise seen from outside the sphere, and a disc is its
rings concatenated outward:

    neighbors(grid, c, k) == vcat(ring(grid, c, 1), ..., ring(grid, c, k))

Ring 1 starts at a direction each system documents, and the outer rings of the
same call start on that spoke. The start depends on the system and the cell
alone, never on the subset or table a ring is read through. [`adjacency`](@ref),
[`member_neighbors`](@ref) and the rings [`mapneighbors`](@ref) passes to its
callback keep this order. [`halo`](@ref) is ascending instead.

# Subsets

A [`PartialGrid`](@ref), a [`CellVector`](@ref) and a cell lookup answer the
complete level's neighbourhood clipped to their members, in the same order:

    ring(sub, c, k) == filter(in(sub), ring(levelgrid(system(sub), level(sub)), c, k))

Distance is measured in the complete level, so a hole does not lengthen the path
around itself. `c` outside the subset throws an `ArgumentError`.
"""
neighbors

"""
    ring(grid, c::AbstractCellID, k; connectivity = Vertex())
    ring(grid, i::Int, k; connectivity = Vertex()) -> AbstractVector{Int}

The cells exactly `k` steps from a cell, with [`neighbors`](@ref)' ids, order,
`Val` form and subset rule. `ring(grid, c, 0)` is `c` alone. Rings of different
`k` may come in containers of different capacity, so concatenate them with
`reduce(vcat, rings; init = ids)` for an empty `Vector` of ids.
"""
ring

"""
    one_ring(grid, c, connectivity) -> ordered neighbours of `c`

The `k == 1` primitive: `c`'s immediate neighbours, in the order
[`winding`](@ref)`(grid, connectivity)` declares. An internal hook, not part of
the public API.

A system implements this one method and inherits `neighbors` and `ring` at every
`k`. A system that can also compute a k-ring directly implements
[`shell!`](@ref DiscreteGlobalGrids.Fallbacks.shell!). The
generic method is GridInterface's geometric neighbour search, which builds the
grid's tree on each call when the grid has no hierarchy, unless its `treeify`
returns a stored one. A grid with native adjacency overrides it.

**A system that overrides this owes a matching [`winding`](@ref) declaration.**
The order is stated once, there, rather than in prose here: it is what the shell
walk reads to carry rotational order outward to `k >= 2` without measuring it,
so a wrong declaration is a wrong answer rather than a slow one. Declaring
nothing leaves the default [`Unordered()`](@ref Unordered), which is always safe
— the walk then measures azimuth instead.

Where the turn *starts* is the system's own business and is not part of that
declaration: the shell walk pins the starting cell of each outer ring
separately, and nothing here promises a relationship between the start of one
cell's ring and the start of its neighbour's.

The return may be any ordered, indexable collection with the grid's cell-id
`eltype`; a fixed-capacity `SmallVector` sized by [`maxneighbors`](@ref) is
what keeps the one-ring sweeps allocation-free.
"""
function one_ring end

"""
    halo(region; connectivity = Vertex(), cells = false)

The cells outside `region` that touch one of its members, each once, as ascending
**global** indices, or as ids with `cells = true`. The answer is an iterator, and
the walk is serial and lazy: a subtree, or a region of runs of cells, takes
O(depth) memory. For scattered cells, and for a system without sorted subtrees,
the call collects the halo and the iterator reads it out.

A region is a [`PartialGrid`](@ref), an [`AbstractCellVector`](@ref), an
[`AbstractCellLookup`](@ref), or a complete grid, whose halo is empty. A cell
punched out of the middle of a region is in its halo. A [`MultiLevelSet`](@ref)
has no `halo`: use [`member_neighbors`](@ref).
[`sizehint`](@ref DiscreteGlobalGrids.Engine.sizehint) estimates the size.
"""
halo

"""
    border(region; connectivity = Vertex(), cells = false)

The members of `region` with a neighbour outside it, lazily, as ascending local
indices, or as ids with `cells = true`. The regions are [`halo`](@ref)'s. A
region holding a whole rooted subtree walks its system's `O(border)` automaton;
any other region scans its cells.
"""
border

"""
    interior(region; connectivity = Vertex(), cells = false)

The members of `region` that [`border`](@ref) leaves out, with its regions,
keywords and cost.
"""
interior

"""
    region(x) -> CellVector

The compressed [`CellVector`](@ref) a region is answered as — the container the
four region verbs, the neighbourhood sweeps, regridding and plotting are all
written against.

On a [`CellVector`](@ref) or a [`CellLookup`](@ref DiscreteGlobalGrids.CellLookups.CellLookup) this is the identity: they
already are that container. On a stored axis
([`ChunkedCellVector`](@ref DiscreteGlobalGrids.ChunkedLookups.ChunkedCellVector), [`ChunkedCellLookup`](@ref DiscreteGlobalGrids.ChunkedLookups.ChunkedCellLookup)) it is the conversion,
built on first call and kept, so the cost is paid once however many verbs are
asked afterwards. What that costs depends on the encoding and is documented on
`CellVector(::ChunkedCellVector)`.

Index order is preserved: local index `k` of the result is local index `k` of `x`,
which is what lets a result computed through it be written back against `x`'s
own axis without a permutation.
"""
function region end

"""
    adjacency(region; halo = 0, connectivity = Vertex(), threaded = true) -> AdjacencyTable
    adjacency(region, halo_indices::AbstractVector{<:Integer}; connectivity = Vertex(), threaded = true)

The one-ring of every cell of `region` at once, cached: `adj[p]` is the ring of
in-region local index `p` as a non-allocating view, in the counter-clockwise order
[`neighbors`](@ref) states. `length(adj)` is the region size, which is what an
entry is compared against to tell a region slot from a halo slot.

The region types are [`halo`](@ref)'s, the complete grid included —
`adjacency(levelgrid(sys, l))` is a whole level's adjacency.

# The three row shapes

  - `halo = 0` — rings CLIPPED to the region. Members outside it are dropped,
    the survivors keep their order, and the row length is the in-region degree.
  - `halo = 1` — rings COMPLETE, addressing a `[region; halo]` buffer: `1:n`
    names a cell of the region and `n + j` the `j`-th cell of `halo(region)`
    under the same connectivity. The halo is walked once, here, and the table
    keeps it — see [`haloindices`](@ref).
  - `halo = :mark` — rings COMPLETE, with `0` where a member is outside the
    region. Slot geometry with no halo to walk, materialise or fetch, which is
    what a direction codec reads.

`halo` above 1 throws. A row exists only for an in-region local index, so a wider
receptive field is a wider region: `adjacency(grow(region, n); halo = 1)`.

# The anchor

Every row is a window onto the canonical ring the COMPLETE level answers —
`neighbors(levelgrid(system, level), cell)` — whose start is a deterministic
property of the system and the cell alone. The
complete-width shapes preserve SLOT INDICES — slot `k` of a row is ring member
`k`, in every table of every region containing that cell — so a direction code
is a property of the cell, persistable and stable across tables. The clipped
shape preserves ORDER but not slots: dropping a member shifts the ones after it,
and recovering slot identity from a clipped row is deliberately impossible.
Reach for `:mark` when the slot is the answer.

The second form takes a halo the caller already walked, as strictly ascending
complete-level global indices, and builds the `halo = 1` table against it. A
neighbour in neither half is an `ArgumentError` naming the cell, not a short
row. The list need not be minimal, only ascending and covering.

`threaded` builds contiguous chunks in separate tasks and accepts `Bool` or
GeometryOps' `True()`/`False()`; the result is identical either way.
"""
function adjacency end

"""
    neighborcount(grid, c::AbstractCellID; connectivity::Connectivity = Vertex()) -> Int

Return `length(neighbors(grid, c))`. Systems may compute structural degrees
without constructing the ring. Subsets count only neighbours within the subset,
and an out-of-set cell throws as [`neighbors`](@ref) does.

A subset cell is interior exactly when
`length(neighbors(sub, c)) == neighborcount(complete, c)`, so a border scan needs
one ring and one count rather than two rings.
"""
function neighborcount end

# ===========================================================================
# Trees
# ===========================================================================

"""
    treeify(grid)
    treeify(manifold::GeometryOpsCore.Manifold, grid)

The tree of a grid of this package. With a hierarchy it is the system's own,
built in `O(1)`, with one cell per leaf unless a leaf size or a
`GridInterface.LeafHint` says otherwise. Its node extents are `SphericalCap`s
from [`descendant_extent`](@ref). Without a hierarchy it is GridInterface's
R-tree.
"""
treeify

# ---------------------------------------------------------------------------
# Grids whose cells are raster tiles
# ---------------------------------------------------------------------------

"""
    raster_tiles(grid, inds::AbstractUnitRange) -> tiles or `nothing`

The raster tiles covering the grid indices `inds`, or `nothing` (the default)
when this grid's cells are not pixels of raster tiles.

  - A **tile** is a rectangle of pixels: `raster_shape` gives its extent in rows
    and columns, `raster_localindex` names each pixel's index in `grid`, and
    `raster_cap` bounds any sub-rectangle of it.
  - Together the tiles must hold every cell of `inds` exactly once and no cell
    outside it.
  - The result is an indexable collection of **tile handles**. A handle is
    opaque to the caller, which only passes it back to the three hooks below, so
    a grid may carry in it whatever those need — an identifier, the rectangle's
    origin, its offset in the grid.
  - Implemented by grids over a collection of raster tiles; [`treeify`](@ref)
    builds a tiled raster tree for them.
"""
function raster_tiles end

raster_tiles(grid, ::AbstractUnitRange{<:Integer}) = nothing

"""
    raster_shape(grid, tile) -> (nrows, ncols)

The tile's rectangle, in pixel rows and columns. Both are positive. Rows and
columns are numbered `0:nrows-1` and `0:ncols-1` in every other hook.
"""
function raster_shape end

"""
    raster_localindex(grid, tile, j, i) -> Int

The index **in `grid`** of the pixel at row `j` and column `i` of `tile`, both
0-based. It is the tile's offset in the grid plus the pixel's row-major index
within the tile, so a tile's pixels occupy one contiguous block of grid indices
in row-major order.
"""
function raster_localindex end

"""
    raster_cap(grid, tile, j0, j1, i0, i1) -> SphericalCap

A cap containing the geometry of every pixel in the closed sub-rectangle
`j0:j1` x `i0:i1` of `tile`. It must cover the pixels' boundaries, not merely
their centres, and `raster_cap(grid, tile, 0, nrows-1, 0, ncols-1)` therefore
bounds the whole tile.
"""
function raster_cap end

# ===========================================================================
# Queries
# ===========================================================================

"""
    query(grid, pred) -> Vector{Int}

On this package's grids and cell containers a target may be a geometry or an
`Extents.Extent` in lon/lat degrees, or a `SphericalCap`. [`cell_ids`](@ref)
lists the predicates and answers the same cells as ids.
"""
query
