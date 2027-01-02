# ---------------------------------------------------------------------------
# Core system and cell-id types. `rawid` is declared here for `LevelCell`; its
# contract is documented in `interface/grid.jl`. `level` and
# `AbstractHierarchicalGridSystem` are `Hierarchy`'s, imported by the module.
# ---------------------------------------------------------------------------

function rawid end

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

# What a cell of any GridInterface grid may be named by. An `Integer` is the id of
# a cell only where the verb takes ids alone (`localindex`, `in`, `At`); where a
# verb also takes local indices (`neighbors`, `ring`), an `Int` is an index.
const CellName = Union{AbstractCellID,Integer}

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
