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
localindex(::PackageGrid, ::Integer) = nothing

# A non-`Int` index is the `Int` one (a grid that answers no `Int` form at
# all gets the `MethodError` it would have had, not a loop).
cell_id(grid::PackageGrid, i::Integer) =
    i isa Int ? throw(MethodError(cell_id, (grid, i))) : cell_id(grid, Int(i))

# Scheme conversion is the system's.
convertid(::Type{T}, grid::PackageGrid, c::AbstractCellID) where {T<:AbstractCellID} =
    c isa T ? c : convertid(T, system(grid), c)
convertid(::Type{T}, grid::AuthalicGrid, c::AbstractCellID) where {T<:AbstractCellID} =
    convertid(T, grid.grid, c)

# --- traits -----------------------------------------------------------------

isglobal(::HierarchicalLevelGrid) = true
isglobal(grid::AuthalicGrid) = isglobal(grid.grid)

"""
    has_analytic_location(grid) -> Bool

Declared per system on its level grids. A [`PartialGrid`](@ref) answers its
complete level's: it locates a point there and keeps the cell if it is a member,
rather than building a tree over its own cells.
"""
has_analytic_location(grid::PartialGrid) = has_analytic_location(grid.complete)
has_analytic_location(grid::AuthalicGrid) = has_analytic_location(grid.grid)
has_analytic_neighbors(::PackageGrid) = true
has_analytic_neighbors(grid::AuthalicGrid) = has_analytic_neighbors(grid.grid)
# Every boundary here is computed (a projection or a library call) except the
# lon/lat lattice's.
has_expensive_cell_geometry(grid::PackageGrid) = !(system(grid) isa CopernicusDEMSystem)
has_expensive_cell_geometry(grid::AuthalicGrid) = has_expensive_cell_geometry(grid.grid)

# The per-system shape declarations (`systems/*/system.jl`) name the level
# grid; the subset grids and the authalic wrapper carry their parent's.
# A boundary is one simple ring; a system whose cells are convex says so.
cellshape(::PackageGrid) = SimpleCells()
cellshape(grid::PartialGrid) = cellshape(grid.complete)
cellshape(grid::AuthalicGrid) = cellshape(grid.grid)
edgekind(grid::PartialGrid) = edgekind(grid.complete)
edgekind(grid::AuthalicGrid) = edgekind(grid.grid)
tessellation(::HierarchicalLevelGrid) = Tessellating()
tessellation(grid::PartialGrid) = tessellation(grid.complete)
tessellation(grid::AuthalicGrid) = tessellation(grid.grid)

# --- geometry, by index ---------------------------------------------------

for f in (:cell_boundary, :cell_corners, :cell_centroid, :cell_area)
    @eval $f(grid::PackageGrid, i::Integer) = $f(grid, cell_id(grid, Int(i)))
end
cell_geometry(grid::PackageGrid, i::Integer) = cell_geometry(grid, cell_id(grid, Int(i)))

cell_extent(grid::PackageGrid, i::Integer) = cell_extent(grid, cell_id(grid, Int(i)))

# The authalic wrapper warps what it wraps index by index, since a grid of
# another package need not name its cells with typed ids.
for f in (:cell_boundary, :cell_corners)
    @eval $f(grid::AuthalicGrid, i::Integer) =
        map(p -> Fallbacks.geodetic_point(grid.transform, p), $f(grid.grid, i))
end
cell_centroid(grid::AuthalicGrid, i::Integer) =
    Fallbacks.geodetic_point(grid.transform, cell_centroid(grid.grid, i))
cell_geometry(grid::AuthalicGrid, i::Integer) = Fallbacks._cell_polygon(cell_boundary(grid, i))
cell_area(grid::AuthalicGrid, i::Integer) =
    Float64(GO.area(GOCore.best_manifold(grid), cell_geometry(grid, i)))
cell_extent(grid::AuthalicGrid, i::Integer) = level(grid) === nothing ?
    Fallbacks.points_cap(cell_boundary(grid, i)) : cell_extent(grid, cell_id(grid, Int(i)))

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

# The authalic wrapper is the same complete level under a latitude warp.
halo(grid::AuthalicGrid; kw...) = halo(grid.grid; kw...)
border(grid::AuthalicGrid; kw...) = border(grid.grid; kw...)
interior(grid::AuthalicGrid; kw...) = interior(grid.grid; kw...)

# --- rooted chunks: this package's O(border) subtree engines --------------------

# GridInterface's primitive `halo(parent, cells, k)` / `border(parent, cells)`
# on a level grid: when `cells` is the descendant range of one cell (a
# rooted chunk, which is what `chunks(grid)` hands out), the subtree engine
# answers in O(border) instead of the generic O(|set|) neighbour merge. Any other
# set, radius or connectivity falls through to the generic method. (Not
# CopernicusDEM: its 1° tiles hold about a million cells and the subtree halo
# engine does not finish there; the generic merge does.)
function _rooted_subtree(lg::HierarchicalLevelGrid, r::AbstractUnitRange{<:Integer})
    sys = system(lg)
    (isempty(r) || !has_sorted_subtrees(sys) || sys isa CopernicusDEMSystem) && return nothing
    c = cell_id(lg, Int(first(r)))
    for l in levels(sys)
        l > lg.level && break
        a = ancestor(sys, c, l)
        descendant_range(sys, a, lg.level) == r && return descendant_grid(sys, a, lg.level)
    end
    return nothing
end
const _GENERIC_HALO = Tuple{Any,AbstractVector{<:Integer},Integer}
const _GENERIC_BORDER = Tuple{Any,AbstractVector{<:Integer}}
function halo(lg::HierarchicalLevelGrid, cells::AbstractUnitRange{<:Integer}, k::Integer=1;
        connectivity::Connectivity=Vertex())
    pg = k == 1 && connectivity isa Vertex ? _rooted_subtree(lg, cells) : nothing
    pg === nothing && return invoke(halo, _GENERIC_HALO, lg, cells, k; connectivity)
    return sort!(collect(Int, halo(pg)))
end
function border(lg::HierarchicalLevelGrid, cells::AbstractUnitRange{<:Integer};
        connectivity::Connectivity=Vertex())
    pg = connectivity isa Vertex ? _rooted_subtree(lg, cells) : nothing
    pg === nothing && return invoke(border, _GENERIC_BORDER, lg, cells; connectivity)
    return sort!(collect(Int, border(pg)))
end

# --- vertices through the authalic wrapper -----------------------------------

# A vertex is combinatorial: the wrapper has its parent's keys and numbering,
# and a vertex point is the parent's corner through the same warp
# `cell_corners` applies, so the two agree bit for bit. Only parents that
# declare analytic vertices are forwarded; the rest keep GridInterface's
# geometric table over the warped corners.
const _AnalyticVertexParent = HierarchicalLevelGrid{<:HEALPixSystem}
const _AuthalicAnalyticVertices = AuthalicGrid{<:_AnalyticVertexParent}
has_analytic_vertices(grid::_AuthalicAnalyticVertices) = has_analytic_vertices(grid.grid)
has_analytic_vertex_numbering(grid::_AuthalicAnalyticVertices) = has_analytic_vertex_numbering(grid.grid)
nvertices(grid::_AuthalicAnalyticVertices) = nvertices(grid.grid)
vertex_key(grid::_AuthalicAnalyticVertices, i::Integer, k::Integer) = vertex_key(grid.grid, i, k)
vertex_key(grid::_AuthalicAnalyticVertices, v::Integer) = vertex_key(grid.grid, v)
vertex_index(grid::_AuthalicAnalyticVertices, key::VertexKey) = vertex_index(grid.grid, key)
vertex_cells(grid::_AuthalicAnalyticVertices, key::VertexKey) = vertex_cells(grid.grid, key)
vertex_point(grid::_AuthalicAnalyticVertices, key::VertexKey) =
    Fallbacks.geodetic_point(grid.transform, vertex_point(grid.grid, key))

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

function chunks(grid::PackageGrid)
    sys = system(grid)
    (sys === nothing || !has_sorted_subtrees(sys) || level(grid) === nothing) && return nothing
    return Hierarchy.hierarchy_chunks(grid, _chunk_level(sys, Int(level(grid))))
end

# GridInterface's verbs on the hierarchy: a grid here (or a generic subset of
# one) chunks by level as `chunks(grid, l)`, and a generic subset of one is
# covered through the hierarchy (its root cell, or the common ancestor of its
# members) rather than by the union of its members' extents.
chunks(grid::PackageGrid, l::Integer) = Hierarchy.hierarchy_chunks(grid, l)
chunks(s::GridInterface.Subset{<:PackageGrid}, l::Integer) = Hierarchy.hierarchy_chunks(s, l)
GridInterface.subset_extent(::PackageGrid, s::GridInterface.Subset) = Hierarchy.hierarchy_extent(s)
