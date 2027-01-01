# Grid extension reference

```@meta
CurrentModule = DiscreteGlobalGrids
```

Use these contracts when implementing a grid or optimizing a system.
[Writing a grid system](../extending.md) provides a complete example.
User operations remain in [The grid interface](../api/grid-interface.md).

## Tree node access

```@docs
DiscreteGlobalGrids.Engine.node_cell
DiscreteGlobalGrids.Engine.node_indices
```

A tree node also answers the hooks GridInterface's generic verbs read;
[Trees](../architecture.md#Trees) lists what each cursor returns.

| hook | answers |
|---|---|
| `treeify(grid, n::Integer)` | the grid's own tree with up to `n` cells per leaf; the one builder every intent and `subtree(grid, cells)` reach |
| `GridInterface.index_span(node)` | a bound on the grid indices beneath the node, which the generic `subtree` prunes by |
| `SpatialTreeInterface.node_extent_is_expensive(::Type{<:Node})` | whether a dual-tree sweep should carry child extents across visits |

## Hierarchy traits

These declarations let generic algorithms use a system's hierarchy, cell
ordering and point-location methods efficiently.

```@docs
has_sorted_subtrees
has_congruent_refinement
has_analytic_location
descendant_extent
```

## Geometry and traversal hooks

These helpers support grid implementations: coordinate transforms, boundary
rings, spatial bounds and traversal engines.

```@docs
DiscreteGlobalGrids.one_ring
DiscreteGlobalGrids.Fallbacks.shell!
DiscreteGlobalGrids.cap_inflation
DiscreteGlobalGrids.authalic_sphere
DiscreteGlobalGrids.Fallbacks.authalic_stretch
DiscreteGlobalGrids.Fallbacks.authalic_shift
DiscreteGlobalGrids.Helpers.AuthalicTransform
DiscreteGlobalGrids.Helpers.authalic_radius
DiscreteGlobalGrids.Helpers.EllipsoidShapeError
DiscreteGlobalGrids.Fallbacks.closed_ring
DiscreteGlobalGrids.border_engine
DiscreteGlobalGrids.lattice_decode
```

## GridInterface names

The parts of GridInterface's contract that the docstrings above refer to.

```@docs
GridInterface.Geometry.cell_boundary!
GridInterface.Geometry.cell_contains
GridInterface.Geometry.CurvedEdges
GridInterface.Indices.OUTSIDE
GridInterface.Indices.parentindices
GridInterface.Subsets.Subset
GridInterface.Subsets.subset_extent
GridInterface.Trees.grid_extent
```
