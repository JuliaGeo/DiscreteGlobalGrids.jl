"""
    DiscreteGlobalGrids.Hierarchy

The generic hierarchy layer: hierarchical grid systems (one grid per level with
parent and child cells, [`AbstractHierarchicalGridSystem`](@ref)), the generic
tree of a level grid ([`HierarchyCursor`](@ref)), chunks by level
([`hierarchy_chunks`](@ref), [`LevelChunks`](@ref)), and grids of cells from
several levels ([`MultiLevelSet`](@ref)). Written only against GridInterface's
single-level grid contract and the hierarchy primitives below; it knows no
system of this package, so any hierarchical provider can use it.

A level grid finds its hierarchy through [`system`](@ref) and [`level`](@ref).
GridInterface's verbs reach the generic machinery through methods the provider
adds for its own level-grid type, which is how this package wires its grids:

    GridInterface.treeify(g::MyLevelGrid, n::Integer) = Hierarchy.hierarchy_tree(g; bucket = Int(n))
    GridInterface.chunks(g::MyLevelGrid, l::Integer) = Hierarchy.hierarchy_chunks(g, l)
    GridInterface.subset_extent(::MyLevelGrid, s::GridInterface.Subset) = Hierarchy.hierarchy_extent(s)

(a provider with its own tree keeps its `treeify`). [`MultiLevelSet`](@ref) and the wrappers GridInterface owns are wired
here.
"""
module Hierarchy

import GridInterface
import GridInterface: AbstractWrappedGrid, Extents, GOC, RangeCat, STI, SphericalCap, UnitSphericalPoint,
    split_weight, subtree_indices, best_manifold, fallback_cellat, fallback_subtree, ncells
import GridInterface.Indices: AbstractCellID, GridRelation, NoParent, cell_id, cellidtypes, globalindex,
    gridrelation, localindex, parentindices
import GridInterface.Geometry: Overlapping, Tessellating, cell_area, cell_boundary, cell_centroid, cell_contains,
    cell_corners, cell_extent, cell_geometry, has_expensive_cell_geometry, cellshape, edgekind, tessellation
import GridInterface.Trees: Balanced, fallback_treeify, grid_extent, leaf_capacity, index_span,
    subtree, treeify
import GridInterface.Location: cellat, has_analytic_location
import GridInterface.Vertices: NonConforming, conformity
import GridInterface.Neighbors: Connectivity, CounterClockwise, Unordered, has_analytic_neighbors, winding
import GridInterface.Subsets: ChunkedGrid, Subset, chunkat, chunks, mockchunks, subset_extent

include("hierarchy/identity.jl")
include("hierarchy/hierarchy.jl")
include("hierarchy/cursor.jl")
include("hierarchy/multilevel.jl")

export level, system, ParentSystem
export AbstractHierarchicalGridSystem, issystem, levels, rootcells, children, levelgrid
export has_sorted_subtrees, descendant_range, descendant_extent, has_congruent_refinement, ancestor
export RootTree, root_tree, HierarchyCursor, SelectionCursor, hierarchy_tree, node_cell, node_indices
export hierarchy_chunks, LevelChunks, hierarchy_extent
export cell_ids
export MultiLevelSet, expand_to_reference, aggregation_pairs, iscontained, coarsest_contained

end
