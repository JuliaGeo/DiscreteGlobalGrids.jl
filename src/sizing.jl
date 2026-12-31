# Cell size at a level, and the level that matches a target resolution. Included
# after `regrid_targets.jl` because a target resolution may be spelled as a
# raster or any GridInterface grid a regrid accepts.
#
# Units. A grid's manifold is its unit of length, so every number that enters
# or leaves here is in the units of a manifold: `cellsize(grid)` in
# `best_manifold(grid).radius`, a target width given to `levelfor(sys, width)`
# in `best_manifold(sys).radius`. In between, widths are compared as angles, each
# divided by its own radius, so two grids on different spheres are compared by
# the angle their cells subtend.

"""
    cellsize(grid) -> Float64
    cellsize(sys::AbstractHierarchicalGridSystem, l::Integer) -> Float64

A ballpark width of a cell, in the length unit of the grid's manifold; use
[`cell_area`](@ref) to measure a cell.

A complete level answers `sqrt(4π / ncells(grid)) * radius`, the side of a
square with the mean cell's area. A [`PartialGrid`](@ref), a cell vector, a cell
lookup and an [`AuthalicGrid`](@ref) answer the value of the level they are drawn
from, wherever on the sphere their cells lie. `cellsize(sys, l)` is
`cellsize(levelgrid(sys, l))`. A raster answers from its pixel spacing:
`cellsize(GlobalRegridding.RasterGrid(A))`.

See also [`levelfor`](@ref), which asks the question the other way round.
"""
cellsize

cellsize(grid::HierarchicalLevelGrid) = sqrt(4π / ncells(grid)) * _radius(grid)
cellsize(grid::PartialGrid) = cellsize(grid.complete)
cellsize(grid::AuthalicGrid) = cellsize(grid.grid)
cellsize(s::GridInterface.Subset{<:AbstractGrid}) = cellsize(parent(s))
cellsize(cv::CellVector) = cellsize(cv.grid)
cellsize(cv::AbstractCellVector) = cellsize(system(cv), level(cv))
cellsize(lk::AbstractCellLookup) = cellsize(parent(lk))
cellsize(sys::AbstractHierarchicalGridSystem, l::Integer) = cellsize(levelgrid(sys, l))

# The length unit of whatever lies on a manifold: a grid or a system.
_radius(x) = Float64(GOCore.best_manifold(x).radius)

"""
    levelfor(sys::AbstractHierarchicalGridSystem, target) -> Int

The level of `sys` whose [`cellsize`](@ref) comes closest to `target`, so that
`levelgrid(sys, levelfor(sys, target))` is the grid of `sys` nearest `target` in
resolution.

`target` is either a cell size (a `Real`) in the length unit of the system's
manifold, or something with a `cellsize`: a raster (a
`DimensionalData.AbstractDimArray`, through its X/Y lookups), an
[`AbstractGrid`](@ref), or any other GridInterface grid. A grid target is
compared by the angle its cells subtend, so it need not lie on the system's
manifold.

Levels are compared in ratio rather than in difference, so a target falling
between two levels takes the geometrically nearer of the two. A target coarser
than every level of `sys`, or finer than every level, takes that end of
[`levels`](@ref).
"""
function levelfor(sys::AbstractHierarchicalGridSystem, target)
    goal = _targetangle(target, sys)
    goal > 0 || throw(ArgumentError("a target cell size must be positive, got $target"))
    best, bestscore = first(levels(sys)), Inf
    for l in levels(sys)
        angle = cellsize(sys, l) / _radius(sys)
        score = abs(log(angle) - log(goal))
        score < bestscore && ((best, bestscore) = (l, score))
        # Cells shrink with depth; the first level at or below the target
        # brackets it, and nothing deeper can score better.
        angle <= goal && break
    end
    return best
end

# A target's cell width in radians. A width is in the system's length unit; a
# grid is measured in its own.
_targetangle(width::Real, sys) = width / _radius(sys)
_targetangle(A::DD.AbstractDimArray, sys) = _targetangle(GR.RasterGrid(A), sys)
function _targetangle(grid, sys)
    GridInterface.isgrid(grid) || throw(ArgumentError(
        "a target is a cell size in the system's length unit, a raster, a " *
        "grid, or a system and level; got $(typeof(grid))"))
    return cellsize(grid) / _radius(grid)
end
