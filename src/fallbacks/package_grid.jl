# The grid types of this package, as one dispatch target: that of the verbs
# GridInterface does not have. A verb it does have gets its method on the level
# grid, which GridInterface's subset and wrapper forward to.
const PackageGrid = Union{HierarchicalLevelGrid,PartialGrid,AuthalicGrid}

# A grid is one argument to every cell verb, never a container to iterate over:
# `cell_centroid.(grid, cells)` broadcasts the cells, not the grid.
Base.broadcastable(grid::HierarchicalLevelGrid) = Ref(grid)

GridInterface.isgrid(::HierarchicalLevelGrid) = true

globalindex(grid::HierarchicalLevelGrid, c::AbstractCellID) = localindex(grid, c)

# The static bounds and the winding are the system's.
maxneighbors(grid::HierarchicalLevelGrid, connectivity::Connectivity) =
    maxneighbors(system(grid), connectivity)
maxneighbors(grid::HierarchicalLevelGrid, k::Integer, connectivity::Connectivity=Vertex()) =
    maxneighbors(system(grid), k, connectivity)
Base.@constprop :aggressive maxring(grid::HierarchicalLevelGrid, k::Integer,
    connectivity::Connectivity=Vertex()) = maxring(system(grid), k, connectivity)
winding(grid::HierarchicalLevelGrid, connectivity::Connectivity) =
    winding(system(grid), connectivity)
