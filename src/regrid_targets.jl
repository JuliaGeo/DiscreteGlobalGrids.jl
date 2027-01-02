# The regridding face: what a `to` or `from` of this package resolves to, and
# how a result over one of its grids is labelled. The grids themselves are the
# regridding sources and destinations — `GlobalRegridding` reads them through
# GridInterface's verbs — so this file holds only the spellings that are not
# grids yet and the two output hooks.

import GlobalRegridding as GR
import DimensionalData as DD

# Resolving `to` and `from`

"""
    GridInterface.gridify(cells::Union{AbstractCellLookup,AbstractCellVector}) -> grid

The grid of the cells a
[`CellLookup`](@ref DiscreteGlobalGrids.CellLookups.CellLookup) or a
[`CellVector`](@ref) names: a [`PartialGrid`](@ref), or for a grid with no
system that grid itself or a `GridInterface.Subset` of it.
"""
GridInterface.gridify(cells::Union{AbstractCellLookup,AbstractCellVector}) =
    GridInterface.gridify(region(cells))

GridInterface.gridify(sys::AbstractHierarchicalGridSystem) = throw(ArgumentError(
    "`$(typeof(sys).name.name)()` names no cells until a level is chosen; " *
    "name it with `levelgrid(sys, l)`."))

"""
    GlobalRegridding.targetgrid(sys::AbstractHierarchicalGridSystem, source_grid)

The level grid of `sys` whose cells are closest in size to those of `source_grid`.
"""
GR.targetgrid(sys::AbstractHierarchicalGridSystem, source_grid) =
    levelgrid(sys, levelfor(sys, source_grid))

"""
    GlobalRegridding.targetgrid(cells::Union{AbstractCellLookup,AbstractCellVector}, source_grid)

The grid of `cells`. A regrid onto it returns a `Cells` axis over `cells`,
whichever package the grid comes from.
"""
GR.targetgrid(cells::Union{AbstractCellLookup,AbstractCellVector}, source_grid) =
    _celltarget(GridInterface.gridify(cells), region(cells))
_celltarget(grid::PackageGrid, cv) = grid
_celltarget(grid, cv) = CellAxisGrid(grid, cv)

# A grid of another package that a `CellVector` names, with the vector its
# results are labelled by.
struct CellAxisGrid{G,CV<:CellVector} <: GridInterface.AbstractWrappedGrid
    grid::G
    cells::CV
end
Base.parent(grid::CellAxisGrid) = grid.grid
GridInterface.derivedverbs(grid::CellAxisGrid) = GridInterface.derivedverbs(grid.grid)
GR.destinationdims(grid::CellAxisGrid, ::DD.Lookups.Sampling) = (Cells(CellLookup(grid.cells)),)

# A `Cells` axis already names the cells a regrid would otherwise look for a
# raster lattice in, so a source given no `from` can point at the grid itself.
GR.dimsource(lk::AbstractCellLookup) = cellset(lk)

# Labelling the output

"""
    GlobalRegridding.destinationdims(grid, sampling)

Return the single [`Cells`](@ref DiscreteGlobalGrids.CellLookups.Cells) dimension a result over a grid of this package carries: a
[`CellLookup`](@ref DiscreteGlobalGrids.CellLookups.CellLookup) over the destination's own cells, in its local index order.

A cell holds one value however that value was measured, so the lookup is the
same whichever `sampling` the method asks for. Being the grid's only axis, it
is the whole of the destination's shape, and a regrid needs no reshape to put a
result on it.
"""
GR.destinationdims(grid::Union{HierarchicalLevelGrid,GridInterface.Subset{<:PackageGrid}},
    ::DD.Lookups.Sampling) = (Cells(CellLookup(CellVector(grid))),)
GR.destinationdims(grid::AuthalicGrid, ::DD.Lookups.Sampling) =
    (Cells(CellLookup(CellVector(grid))),)

# `GlobalRegridding` samples a wrapper through the grid it wraps, which here
# would interpolate between authalic sites: the warped grid is sampled itself.
GR.samplerstate(method::GR.AbstractRegriddingMethod, grid::AuthalicGrid) =
    invoke(GR.samplerstate, Tuple{GR.AbstractRegriddingMethod,Any}, method, grid)
GR._chartgrid(grid::AuthalicGrid) = grid

# `CR.Regridder(dst, src)` on a grid of this package reads it as the
# GridInterface grid it is (`ncells`, `cell_geometry`, `cell_area`) and sweeps
# `treeify(grid; leaf_capacity = ForSweeps())`, this package's own cursors,
# whose task weight is SpatialTreeInterface's `split_weight`: no forwarding.
