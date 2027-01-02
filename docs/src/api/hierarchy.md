```@meta
CurrentModule = DiscreteGlobalGrids.Hierarchy
```

# The generic hierarchy layer

GridInterface describes one grid at a time. `DiscreteGlobalGrids.Hierarchy`
adds the family of grids around it: a hierarchical system with one grid per
level and parent and child cells, the generic tree of a level grid, chunks by
level, and grids of cells from several levels. It is written only against
GridInterface and the primitives on this page, and it names no system of this
package, so any hierarchical provider can use it.

```@docs
Hierarchy
```

## The contract

On the level grid:

| method | tag | if you leave it out |
|---|---|---|
| [`system`](@ref)`(grid)` | If you opt in | `nothing`: the grid is standalone |
| [`level`](@ref)`(grid)` | If you opt in | `nothing` |

On the system type, the methods [`AbstractHierarchicalGridSystem`](@ref) lists
below: a subtype gets its defaults, and a type that joins with
`Hierarchy.issystem(::MySystem) = true` writes them all. Without
[`has_sorted_subtrees`](@ref) the hierarchy tree is O(n · depth) to build and
[`hierarchy_chunks`](@ref) is refused. Two methods are only faster forms:

| method | if you leave it out |
|---|---|
| [`ancestor`](@ref)`(sys, id, l)` | walks `parent` up one level at a time |
| [`root_tree`](@ref)`(sys)` | `nothing`: the tree fans out to every root directly, fine for 12 or 122 roots, a flat fan-out for tens of thousands |

The system verbs
are documented with the rest of the [grid interface](grid-interface.md).

GridInterface's own verbs reach this layer through methods the provider adds
for its level-grid type, as the module docstring above shows: `treeify`
through [`hierarchy_tree`](@ref), `chunks(grid, l)` through
[`hierarchy_chunks`](@ref), and the extent of a subset through
[`hierarchy_extent`](@ref). This package's grids are wired that way. The
conformance laws for a hierarchical system are the
`DiscreteGlobalGridsConformanceTesting` package, in this repository under
`lib/`: `test_system(sys)` asserts them and `check_system(sys)` returns the
report. See [Writing a grid system](../extending.md).

```@docs
AbstractHierarchicalGridSystem
issystem
ParentSystem
```

## Chunks by level

```@docs
hierarchy_chunks
LevelChunks
hierarchy_extent
Hierarchy.AncestorChunks
Hierarchy.WindowChunks
```

## The hierarchy cursor

The generic tree of a level grid, a subset of one, or a multi-level set,
written against the hierarchy primitives.

```@docs
hierarchy_tree
HierarchyCursor
SelectionCursor
RootTree
root_tree
Hierarchy.LevelFrontier
Hierarchy.SubsetFrontier
Hierarchy.GlobalKeys
Hierarchy.LeafEntries
```

## Multi-level sets

```@docs
MultiLevelSet
expand_to_reference
aggregation_pairs
Hierarchy.isantichain
Hierarchy.member_at_reference
Hierarchy.MLSFrontier
```
