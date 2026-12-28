# The grid interface

```@meta
CurrentModule = DiscreteGlobalGrids
```

Use this interface to locate cells, read their geometry and navigate between
levels. An [`AbstractGrid`](@ref) is a finite collection of cells; an
[`AbstractHierarchicalGridSystem`](@ref) defines grids and their hierarchy.
[`levelgrid`](@ref) returns one complete level of a system.

A bare `Int` addresses a local index in `1:ncells(grid)`. An
[`AbstractCellID`](@ref) identifies a cell and carries its level. Keep
that distinction when working with subsets, where local indices change.
[Grids and cell indices](../abstractions.md) introduces these concepts.
The [architecture guide](../architecture.md) explains the design.

## What a grid answers

Locate a cell with longitude and latitude in degrees. Geometry methods return
unit-sphere points. `cell_area` is in the square of the radius unit of the
grid's manifold (see [The manifold is the unit of length](@ref)). Convert a point to
geographic coordinates when the next consumer expects longitude and latitude:

```@example grid-basics
import DiscreteGlobalGrids as DGG
import GeometryOps as GO
sys = DGG.HEALPixSystem()
grid = DGG.levelgrid(sys, 2)
i = DGG.cellat(grid, 8.5, 47.4)        # an index into 1:ncells(grid)
cell = DGG.cell_id(grid, i)            # the typed cell id
togeographic = GO.GeographicFromUnitSphere()
centroid_lonlat = togeographic(DGG.cell_centroid(grid, cell))
boundary_lonlat = togeographic.(DGG.cell_boundary(grid, cell))
(; centroid_lonlat, boundary_points=length(boundary_lonlat))
```

The converted pairs are `(longitude, latitude)` in degrees, with longitude
in `[-180, 180]`. Coordinate conversion does not change the latitude frame;
see [Choosing a grid](../tutorials/choosing_a_grid.md) for authalic and geodetic data.

```@docs
ncells
levelgrid
cell_boundary
cell_corners
cell_centroid
cell_geometry
cell_area
cell_extent
cellat
system
level
```

## Cell size, and choosing a level

`cellsize` measures a typical cell width, in the radius unit of the
grid's manifold; `levelfor` finds the
closest level for a requested width or another dataset's resolution. Both take
an `over` area of interest, within which `levelfor` measures both sides.

```@docs
cellsize
levelfor
```

## The hierarchy

Larger level numbers mean finer cells. Choose the output needed by your task:

| Operation | Result |
| --- | --- |
| `parent(sys, cell)` / `children(sys, cell)` | Immediate coarser / finer relatives |
| `ancestor(sys, cell, l)` | One ancestor at `l <= level(cell)` |
| `descendants(sys, cell, l)` | All descendants at `l >= level(cell)` |
| `descendant_range(sys, cell, l)` | Their complete-level indices, only with sorted subtrees |
| `descendant_grid(sys, cell, l)` | A regional grid holding those descendants |

```@example grid-basics
coarse = parent(sys, cell)
leaves = DGG.descendants(sys, coarse, 3)
indices = DGG.descendant_range(sys, coarse, 3)
regional = DGG.descendant_grid(sys, coarse, 3)
@assert length(leaves) == length(indices) == DGG.ncells(regional)
(; parent_level=DGG.level(coarse), fine_cells=length(leaves))
```

`descendant_range` requires `has_sorted_subtrees(sys)`. A5 does not provide
that property. Hierarchical descendants need not geometrically tile their
parent; that stronger property is `has_congruent_refinement(sys)`.
See [Region boundaries](boundaries.md) to compute on a subtree region.


```@docs
levels
rootcells
children
Base.parent(::AbstractHierarchicalGridSystem, ::AbstractCellID)
ancestor
descendants
descendant_range
```

## Trees over a grid

[`treeify`](@ref) exposes a grid as a spatial tree for queries and regridding.
A hierarchical grid's tree is its system's own hierarchy, built in O(1), with
node geometry computed as the traversal reaches it. `treeify(grid, n)` puts up
to `n` cells in a leaf, and GridInterface's `subtree(grid, cells)` restricts
that tree to a subset by index spans. [Trees](../architecture.md#Trees)
describes the hooks behind both.

```@docs
treeify
```

## Identifiers

```@docs
cell_id
localindex
globalindex
LevelCell
rawid
convertid
cellidtypes
```

## Grids that stand for a system

[`levelgrid`](@ref) returns a [`HierarchicalLevelGrid`](@ref).
[`AuthalicSystem`](@ref) adapts supported systems to geodetic latitude while
preserving cell ids and hierarchy. See [Choosing a
grid](../tutorials/choosing_a_grid.md) for coordinate guidance and the
[gallery](../all_dggs.md) for the available systems.

```@docs
HierarchicalLevelGrid
AuthalicSystem
AuthalicGrid
```

## The types the contract is stated in

```@docs
AbstractGrid
PartialGrid
AbstractHierarchicalGridSystem
AbstractQuadFaceGridSystem
AbstractCellID
```

Implementation traits and traversal helpers are in the
[Grid extension reference](../internals/grid-contracts.md).

## The manifold is the unit of length

Every system holds a manifold, and every grid of it — a level grid, a subset, a
multi-level set, a dual — reports that manifold from `best_manifold`. Its
radius is the unit every measure is in: `cell_area` in `radius²`, `cellsize`
and the widths `levelfor` takes in `radius`. Each shipped system
stores its manifold in a `manifold` field, whose constructor default is
`Spherical()` as GeometryOpsCore constructs it (so its radius is GeometryOpsCore's
default, the Earth's mean radius in metres); pass a different manifold to work
in other units.

`GeometryOpsCore.best_manifold(sys)` is a required method of a system. There is
no fallback: a system that does not define it, or a standalone grid with no
system that does not define `best_manifold(grid)`, throws an `ArgumentError`
that names the method to write.

```@example grid-basics
import GeometryOpsCore
unit = DGG.HEALPixSystem(; manifold = GeometryOpsCore.Spherical(; radius = 1.0))
DGG.cell_area(grid, cell), DGG.cell_area(DGG.levelgrid(unit, 2), cell)
```

Points, boundaries and extents do not carry the radius: they are unit-sphere
points and angular caps on every manifold. Two grids regrid only when they lie
on the same manifold.

## Index

```@index
Pages = ["api/grid-interface.md"]
```
