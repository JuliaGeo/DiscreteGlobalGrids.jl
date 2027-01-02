# ===========================================================================
# GridInterface: the answers this package's grids give in GridInterface's
# spelling where that differs from their own.
#
# The verbs themselves are GridInterface's bindings (see the import block in
# `DiscreteGlobalGrids.jl`), so a method such as `ncells(::HierarchicalLevelGrid)`
# is already a GridInterface method. What is left here is
#
#   - the traits a GridInterface consumer reads (`cellshape`, `isglobal`, …),
#     where the per-system declarations live in `systems/*/system.jl`;
#   - the index (`::Integer`) forms of the geometry verbs, which this
#     package spells with a typed id;
#   - the wiring of GridInterface's verbs to the generic hierarchy layer
#     (`Hierarchy`) for this package's grids: chunks by level and the covering
#     extent of a subset. Their trees are this package's own cursors.
# ===========================================================================

import GridInterface: cellshape, edgekind, tessellation, has_analytic_location,
    has_analytic_neighbors, has_expensive_cell_geometry,
    isglobal, gridrelation, cell_geometry, cell_contains,
    has_analytic_vertices, has_analytic_vertex_numbering, nvertices, vertex_key,
    vertex_index, vertex_cells, vertex_point, VertexKey,
    ConvexCells, SimpleCells, GeneralCells, GeodesicEdges, CurvedEdges,
    Tessellating, Overlapping

# --- identity ---------------------------------------------------------------

# Every grid here names its cells with typed ids, never with its indices, so
# an `Integer` is not an id of any declared scheme.
localindex(::HierarchicalLevelGrid, ::Integer) = nothing

# A non-`Int` index is the `Int` one (a grid that answers no `Int` form at
# all gets the `MethodError` it would have had, not a loop).
cell_id(grid::HierarchicalLevelGrid, i::Integer) =
    i isa Int ? throw(MethodError(cell_id, (grid, i))) : cell_id(grid, Int(i))

# Scheme conversion is the system's.
convertid(::Type{T}, grid::HierarchicalLevelGrid, c::AbstractCellID) where {T<:AbstractCellID} =
    c isa T ? c : convertid(T, system(grid), c)

# --- traits -----------------------------------------------------------------

isglobal(::HierarchicalLevelGrid) = true

"""
    has_analytic_location(grid) -> Bool

Declared per system on its level grids. A [`PartialGrid`](@ref) answers its
complete level's: it locates a point there and keeps the cell if it is a member,
rather than building a tree over its own cells.
"""
has_analytic_location
has_analytic_neighbors(::HierarchicalLevelGrid) = true
# Every boundary here is computed (a projection or a library call) except the
# lon/lat lattice's.
has_expensive_cell_geometry(grid::HierarchicalLevelGrid) = !(system(grid) isa CopernicusDEMSystem)

# A boundary is one simple ring; a system whose cells are convex says so.
cellshape(::HierarchicalLevelGrid) = SimpleCells()
tessellation(::HierarchicalLevelGrid) = Tessellating()

# The verbs left to GridInterface, which a `GridInterface.GridAndCache` computes from what it holds.
GridInterface.derivedverbs(::HierarchicalLevelGrid) = (cell_contains, subtree, GridInterface.grid_extent,
    GridInterface.cellsat, GridInterface.query_candidates, GridInterface.Structured.blockextent)
# A leaf of the lon/lat lattice's tree bounds a block of pixels by its box.
GridInterface.has_cell_extent_leaves(grid::HierarchicalLevelGrid) = !(system(grid) isa CopernicusDEMSystem)

# --- geometry, by index ---------------------------------------------------

for f in (:cell_boundary, :cell_corners, :cell_centroid, :cell_area)
    @eval $f(grid::HierarchicalLevelGrid, i::Integer) = $f(grid, cell_id(grid, Int(i)))
end
cell_geometry(grid::HierarchicalLevelGrid, i::Integer) = cell_geometry(grid, cell_id(grid, Int(i)))

cell_extent(grid::HierarchicalLevelGrid, i::Integer) = cell_extent(grid, cell_id(grid, Int(i)))

# --- regions of a complete level ---------------------------------------------

# A complete level has no outside and no border, and its interior is every
# index: GridInterface's answers for a grid with no parent, given here so the
# whole-grid forms are the same values a wrapper of the grid gives (the lazy
# region iterators are for subsets, where there is something to walk).
halo(grid::HierarchicalLevelGrid; connectivity::Connectivity=Vertex(), cells::Bool=false) =
    cells ? first(cellidtypes(system(grid)))[] : Int[]
border(grid::HierarchicalLevelGrid; connectivity::Connectivity=Vertex(), cells::Bool=false) =
    cells ? first(cellidtypes(system(grid)))[] : Int[]
interior(grid::HierarchicalLevelGrid; connectivity::Connectivity=Vertex(), cells::Bool=false) =
    cells ? (cell_id(grid, i) for i in 1:ncells(grid)) : Base.OneTo(ncells(grid))

# --- chunks -------------------------------------------------------------------

# Target cell count for the default chunking. This affects memory use, not
# accuracy.
const DEFAULT_CHUNK_CELLS = 4096

# The ancestor level closest to `target` cells per chunk for a grid of `n`
# cells at level `lvl`; a partition by that level's ancestors is
# GridInterface's default chunking of a level grid (`chunks(grid)`), and
# `mockchunks(grid, LevelChunks(l))` names any other level.
function _chunklevel(sys::AbstractHierarchicalGridSystem, lvl::Int, n::Int, target::Int)
    best, bestscore = lvl, Inf
    for a in levels(sys)
        a > lvl && break
        score = abs(log(n / ncells(levelgrid(sys, a))) - log(target))
        score < bestscore && ((best, bestscore) = (a, score))
    end
    return best
end

_chunk_level(sys::AbstractHierarchicalGridSystem, l::Int) =
    _chunklevel(sys, l, ncells(levelgrid(sys, l)), DEFAULT_CHUNK_CELLS)

function _level_chunks(grid)
    sys = system(grid)
    (sys === nothing || !has_sorted_subtrees(sys) || level(grid) === nothing) && return nothing
    return Hierarchy.hierarchy_chunks(grid, _chunk_level(sys, Int(level(grid))))
end
for G in (:HierarchicalLevelGrid, :PartialGrid, :AuthalicGrid)
    @eval chunks(grid::$G) = _level_chunks(grid)
end

# GridInterface's verbs on the hierarchy: a grid here (or a generic subset of
# one) chunks by level as `chunks(grid, l)`, and a generic subset of one is
# covered through the hierarchy (its root cell, or the common ancestor of its
# members) rather than by the union of its members' extents.
chunks(grid::HierarchicalLevelGrid, l::Integer) = Hierarchy.hierarchy_chunks(grid, l)
chunks(grid::AuthalicGrid, l::Integer) = Hierarchy.hierarchy_chunks(grid, l)
chunks(s::GridInterface.Subset{<:PackageGrid}, l::Integer) = Hierarchy.hierarchy_chunks(s, l)
GridInterface.subset_extent(::Union{HierarchicalLevelGrid,AuthalicGrid}, s::GridInterface.Subset) =
    Hierarchy.hierarchy_extent(s)
