# ---------------------------------------------------------------------------
# Core grid, system, and cell-id types. `rawid` is declared here for
# `LevelCell`; its contract is documented in `interface/grid.jl`. `level` is
# `Hierarchy`'s function, imported by the module.
# ---------------------------------------------------------------------------

function rawid end

"""
    abstract type AbstractGrid

One finite collection of unit-sphere cells: a complete DGGS level, a regional
subset, or a standalone structured grid. A grid need not cover the sphere;
[`treeify`](@ref)'s root extent defines its coverage.

# Index types and index spaces

A grid defines the canonical dense order `1:ncells(grid)`. The same cell can be
named three ways, differing in what kind of index it is and which space that
index counts in:

  - a **cell id** — an [`AbstractCellID`](@ref): a typed identity, and the
    only one of the three that names the cell with no collection at all;
  - a **local index** (a **storage index**) — a bare `Int` into this
    collection's own order, `1:ncells(grid)`;
  - a **global index** — a bare `Int` into the complete grid at that level.

On a complete grid the local and global indices of a cell coincide, because its
storage IS the level. On a subset they do not, and code that confuses them reads
one cell's data for another. Never store a bare `Int` without knowing which of
the two it is.

The canonical order is the grid's own choice, but it must be stable for the
lifetime of the grid object and consistent with [`cell_id`](@ref) /
[`localindex`](@ref DiscreteGlobalGrids.localindex), which are inverses of each other over it.

# Required interface

A grid type writes exactly four methods:

| method | contract |
|---|---|
| [`ncells(grid)`](@ref ncells) | number of cells |
| [`cell_id(grid, i)`](@ref cell_id) | local index → canonical cell id |
| [`cell_boundary(grid, c)`](@ref cell_boundary) | exact boundary ring, unit-sphere points |
| [`cell_centroid(grid, c)`](@ref cell_centroid) | representative interior point |

Everything else—[`localindex`](@ref DiscreteGlobalGrids.localindex), [`cell_geometry`](@ref),
[`cell_area`](@ref), [`cell_extent`](@ref),
[`cellat`](@ref), [`neighbors`](@ref), [`ring`](@ref), [`treeify`](@ref),
and [`query`](@ref)—is provided generically and may be optimized without
changing semantics. The generic [`localindex`](@ref DiscreteGlobalGrids.localindex) scans `1:ncells(grid)`
linearly, so a grid that can search should override it.

A hierarchical system needs no grid type: it answers this interface with the
five level-grid primitives listed under
[`AbstractHierarchicalGridSystem`](@ref), which [`HierarchicalLevelGrid`](@ref)
forwards to. That list is five rather than four because a linear scan is not an
acceptable [`globalindex`](@ref DiscreteGlobalGrids.globalindex) for a complete level.

A grid produced by a hierarchical system reports it through [`system`](@ref)
and [`level`](@ref); a standalone grid returns `nothing` from both and stops at
the base interface.

See also [`AbstractHierarchicalGridSystem`](@ref), [`AbstractCellID`](@ref).
"""
abstract type AbstractGrid end

# A grid is one argument to every cell verb, never a container to iterate over:
# `cell_centroid.(grid, cells)` broadcasts the cells, not the grid.
Base.broadcastable(g::AbstractGrid) = Ref(g)

# Every grid here is a GridInterface grid: the contract is duck-typed, and this
# is the declaration that lets a consumer written against GridInterface accept
# one. The `Int` arguments of that contract are the local indices above.
GridInterface.isgrid(::AbstractGrid) = true

"""
    abstract type AbstractHierarchicalGridSystem

A family of grid levels related by analytic parent/child structure. The system
names cells; [`levelgrid`](@ref) returns a complete level grid. Hierarchical
methods accelerate base-grid operations without changing their results.

# Required interface

Identity and hierarchy:

| method | contract |
|---|---|
| [`cellidtypes(sys)`](@ref cellidtypes) | id types as a constant tuple, canonical first |
| [`levels(sys)`](@ref levels) | valid level range |
| [`rootcells(sys)`](@ref rootcells) | top-level cells, ascending |
| [`Base.parent(sys, c)`](@ref parent) | analytic parent, no lookup tables |
| [`children(sys, c)`](@ref children) | analytic children, no lookup tables |

`parent` is a method on `Base.parent`, so it is spelled `Base.parent(sys, c)`
at the definition site and reached unqualified from any session.

The five level-grid primitives, which answer the [`AbstractGrid`](@ref)
interface for the complete level:

| method | contract |
|---|---|
| [`ncells(sys, l)`](@ref ncells) | number of cells at level `l` |
| [`cell_id(sys, l, i)`](@ref cell_id) | index → canonical typed id |
| [`globalindex(sys, c)`](@ref globalindex) | id → global index, or `nothing` |
| [`cell_boundary(sys, c)`](@ref cell_boundary) | exact boundary ring, unit-sphere points |
| [`cell_centroid(sys, c)`](@ref cell_centroid) | representative interior point |

[`maxneighbors(sys, connectivity)`](@ref maxneighbors) **sizes the
neighbourhood family**: [`neighbors`](@ref), [`ring`](@ref) on a subset and
[`adjacency`](@ref) use it for their fixed-capacity containers. It defaults to `nothing` — no bound declared — and
the same verbs then buffer in heap `Vector`s: identical answers, one
allocation per cell. Declaring the bound is the fast path.

# Defaults an implementor may override

| method | default |
|---|---|
| [`levelgrid(sys, l)`](@ref levelgrid) | `HierarchicalLevelGrid(sys, l)`, checked against [`levels`](@ref) |
| [`descendant_extent(sys, c)`](@ref descendant_extent) | the cell's bounding cap, inflated — covers descendant *geometry*, not descendant caps; see the covering law |
| [`cap_inflation(sys)`](@ref cap_inflation) | `1.2` |
| [`has_sorted_subtrees(sys)`](@ref has_sorted_subtrees) | `false`; declaring it `true` obliges [`descendant_range`](@ref DiscreteGlobalGrids.descendant_range) |
| [`has_congruent_refinement(sys)`](@ref has_congruent_refinement) | `false`; `true` asserts that children tile their parent |

# Grid methods and system methods

Identity and geometry dispatch on the **system**: the tables above are all
`(sys, ...)` methods, and the level-grid primitives are what
[`HierarchicalLevelGrid`](@ref) forwards the base interface to.

Everything else dispatches on the **grid**. A system's fast paths —
[`cellat`](@ref), [`neighbors`](@ref), [`ring`](@ref), [`cell_area`](@ref),
[`treeify`](@ref), the subtree engines — attach to
`HierarchicalLevelGrid{typeof(sys)}`, for which each system here keeps a local
alias:

    import DiscreteGlobalGrids as DGG
    const MySystemLevelGrid = DGG.HierarchicalLevelGrid{MySystem}

    DGG.cellat(g::MySystemLevelGrid, p::DGG.UnitSphericalPoint) = ...   # an index
    DGG.has_analytic_location(::MySystemLevelGrid) = true

Every fast path is optional, and must return what the generic implementation
would have returned.

See also [`AbstractGrid`](@ref), [`AbstractQuadFaceGridSystem`](@ref),
[`descendant_extent`](@ref).
"""
abstract type AbstractHierarchicalGridSystem <: Hierarchy.AbstractHierarchicalGridSystem end
# A subtype of the generic layer's supertype, not that type itself: the
# defaults this package writes for its own systems (`children`, `parent`,
# `ancestor` and `descendant_range` from the level-grid primitives, the
# `HierarchicalLevelGrid` default of `levelgrid`, the cap `descendant_extent`)
# would otherwise apply to every hierarchical system, which is piracy once
# `Hierarchy` is lifted out. The supertype makes a system broadcast as one
# value, so `ancestor.(sys, cells, 3)` needs no `Ref`, and answers
# `Hierarchy.issystem`.

"""
    abstract type AbstractQuadFaceGridSystem <: AbstractHierarchicalGridSystem

A system whose cells are an aligned `2^level × 2^level` lattice on each of
`nbasefaces(sys)` congruent faces, named by the dense 0-based id
`face * 4^level + curvecode` and indexed at `id + 1`. S2, HEALPix and ISEA4R
are that one family.

A subtype inherits every method that identity alone determines: the hierarchy
block ([`rootcells`](@ref), [`parent`](@ref), [`children`](@ref),
[`ancestor`](@ref), [`descendant_range`](@ref DiscreteGlobalGrids.descendant_range), [`descendants`](@ref)), the
level-grid arithmetic ([`ncells`](@ref), [`cell_id`](@ref),
[`globalindex`](@ref DiscreteGlobalGrids.globalindex), [`cellidtypes`](@ref),
[`has_sorted_subtrees`](@ref)), and the subtree engines
([`border_engine`](@ref)/`interior_engine`/`halo_engine`), which read a subtree as
the square lattice block it is.

It must still provide its own face layout and projection: [`levels`](@ref),
[`maxneighbors`](@ref), [`cell_boundary`](@ref), [`cell_centroid`](@ref),
[`descendant_extent`](@ref), [`cellat`](@ref), [`one_ring`](@ref), the lattice codec
hooks [`lattice_decode`](@ref)/`lattice_cell`/`face_orientation`, and the three
declarations `nbasefaces`, `systemname`, `idname`. A system whose curve carries
orientation state also overrides `subtree_curve` and `subtree_orientation`.

See also [`AbstractHierarchicalGridSystem`](@ref).
"""
abstract type AbstractQuadFaceGridSystem <: AbstractHierarchicalGridSystem end

"""
    abstract type AbstractCellID

A typed, self-describing name for one cell of one system.

A cell id is an identity, not an offset into any collection, and names the
same cell in complete grids, subsets, or without a grid at all.

# Required of every subtype

  - **isbits.** Indices must be immutable and allocation-free.
  - **[`level(c)`](@ref level) is total.** Every id encodes its level.
  - **[`rawid(c)`](@ref rawid)** returns the encoded integer.
  - **A total order.** `Base.isless` must implement canonical cell order, with
    consistent `==` and `hash`.

One scheme per system is canonical (`first(cellidtypes(sys))`); alternates
are reached through [`convertid`](@ref) and listed by [`cellidtypes`](@ref).

This is `GridInterface.AbstractCellID`, imported: every id here is a typed
id of that contract, and `cell_boundary(grid, c)` with a typed `c` is the
same method whichever package the caller imported the verb from.
"""
AbstractCellID

"""
    LevelCell(level, cell_number) <: AbstractCellID

An id consisting of an explicit `level` and a system-defined `cell_number`
within that level.

The system documents whether `cell_number` is zero- or one-based. It must
increase in canonical cell order; `LevelCell` orders lexicographically by
`(level, cell_number)`.

`cell_number` is part of the id, not an index into a collection. Use
[`globalindex`](@ref DiscreteGlobalGrids.globalindex) for the index in the complete grid and
[`localindex`](@ref DiscreteGlobalGrids.localindex) for the index in a subset's own storage.

Construction does not validate the level or the cell number. Validation occurs when an
id is used with a system or grid.

```jldoctest
julia> c = LevelCell(3, 17); (level(c), rawid(c))
(3, 17)
```
"""
struct LevelCell <: AbstractCellID
    # `Int32` rather than `Int8`: a level is compared and incremented against
    # `Int`s everywhere, and an 8-bit field would silently wrap at 127 for a
    # system with no last level. The struct is 8-byte aligned either way, so
    # the two narrower choices cost exactly the same 16 bytes.
    level::Int32
    cell_number::Int64
end

level(c::LevelCell) = Int(c.level)
rawid(c::LevelCell) = c.cell_number

Base.isless(a::LevelCell, b::LevelCell) =
    isless((a.level, a.cell_number), (b.level, b.cell_number))

Base.show(io::IO, c::LevelCell) = print(io, "LevelCell(", c.level, ", ", c.cell_number, ")")

"""
    abstract type AbstractCellVector{ID} <: AbstractVector{ID}

An ascending collection of cells from one system and one level, addressed by
local index. This is the **region** contract in vector form: the four region verbs
([`halo`](@ref), [`border`](@ref), [`interior`](@ref), [`adjacency`](@ref)),
the neighbourhood sweeps, regridding and plotting are all written against it,
so a new backing gets the whole surface by subtyping rather than by
reimplementing it.

Two backings ship. [`CellVector`](@ref) COMPUTES its ids from compressed
index windows; [`ChunkedCellVector`](@ref DiscreteGlobalGrids.ChunkedLookups.ChunkedCellVector) reads the ids a store WROTE, from
its chunk manifest. What differs is where element `k` comes from and what it
costs, not what it means.

# Required interface

| method | contract |
|---|---|
| [`system(cv)`](@ref system) | the grid system the cells belong to |
| [`level(cv)`](@ref level) | the single level they are all at |
| `Base.size(cv)` | `(n,)` — the number of cells |
| `Base.getindex(cv, k::Int)` | local index `k` → typed cell id, `1`-based |
| [`localindex(cv, c)`](@ref localindex) | cell id → local index, or `nothing` |

`getindex` and `localindex` are inverses over `1:length(cv)`, and the ids
they range over are strictly ascending. A subtype that cannot promise ascent is
not a cell vector; it is an unordered list of cells.

# Cost is a property of the backing, not of the contract

`localindex` is closed-form arithmetic on one backing and may decode a stored
chunk on another. Generic code that resolves indices in an order the backing
did not choose is correct on both and cheap on only one, which is what
[`chunkplan`](@ref DiscreteGlobalGrids.chunkplan) exists to fix: it names the traversal order that keeps a
chunk-backed vector reading each chunk once.

See also [`AbstractCellLookup`](@ref), the `DimensionalData` face of the same
contract, and [`PartialGrid`](@ref), the grid-shaped sibling.
"""
abstract type AbstractCellVector{ID} <: AbstractVector{ID} end

# The connectivity and winding vocabulary is GridInterface's, imported: one
# `Vertex()` serves `neighbors` whichever package a caller spelled it from. The
# docstrings below are this package's reading of the same types.

"""
    abstract type Connectivity

How two cells must meet to count as adjacent. See [`neighbors`](@ref).

Concrete singletons: [`Vertex`](@ref) (Moore, the default) and [`Edge`](@ref)
(von Neumann).
"""
Connectivity

"""
    Vertex() <: Connectivity

Moore connectivity: cells are adjacent when they share at least a vertex. This
is the default connectivity.

`Vertex()` and [`Edge()`](@ref Edge) coincide where exactly three cells meet at
each vertex. Higher-valence vertices add corner-only neighbours. This includes
A5's 4-valent corners and ISEA4R's 4-valent lattice corners and 5-valent
icosahedral vertices.
"""
Vertex

"""
    Edge() <: Connectivity

von Neumann connectivity: two cells are adjacent only if they share a whole
**edge**. The opt-in restriction of the [`Vertex()`](@ref Vertex) default.
"""
Edge

"""
    abstract type Winding

The order a system's [`one_ring`](@ref) arrives in, declared rather than
promised in prose. See [`winding`](@ref).

**What reads it.** The shell walk behind `neighbors(grid, c, k)` and
`ring(grid, c, k)` for `k >= 2` has to know the rotational order of each ring.
A declared turn ([`CounterClockwise`](@ref), [`Clockwise`](@ref)) lets it
propagate that order outward from the one-rings it already has. Otherwise it
measures the order geometrically instead — a [`cell_centroid`](@ref) per cell of
every ring, plus a sort.

Concrete singletons: [`CounterClockwise`](@ref), [`Clockwise`](@ref),
[`CustomOrder`](@ref) and [`Unordered`](@ref).
"""
Winding

"""
    CounterClockwise() <: Winding

`one_ring` is one counter-clockwise turn seen from **outside** the sphere,
starting at the system's own start direction. The order [`neighbors`](@ref)
states, and the one every system in this package declares.
"""
CounterClockwise

"""
    Clockwise() <: Winding

`one_ring` is one clockwise turn seen from outside the sphere. A rotational
winding like [`CounterClockwise`](@ref), read in the other direction: the shell
walk reverses it and is otherwise unchanged, so declaring this costs nothing
against declaring the counter-clockwise turn.
"""
Clockwise

"""
    CustomOrder() <: Winding

`one_ring` has a deterministic order the shell walk may **not** carry outward.
Callers may rely on it being stable between calls; `k >= 2` is measured by
azimuth as under [`Unordered`](@ref).

Weaker than [`CounterClockwise`](@ref), and not the same as having no turn.
A5 is the case: its one-rings *are* counter-clockwise when measured, but its
shells are not rotational copies of them — its rings grow `8, 18, 29, 39` rather
than linearly — so there is no outward order to propagate and the geometric sort
is the answer rather than a fallback. A system whose one-ring is genuinely
unsorted wants [`Unordered`](@ref) instead.
"""
CustomOrder

"""
    Unordered() <: Winding

`one_ring` promises no order at all, not even stability between calls. The
weakest declaration, and the safe default for a system that has not stated
otherwise. The shell walk measures azimuth, as it does for
[`CustomOrder`](@ref).
"""
Unordered
