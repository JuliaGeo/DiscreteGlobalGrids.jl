# The grid types of this package, as one dispatch target: the methods it adds to
# GridInterface's verbs are for these, and every other grid keeps its own.

const PackageGrid = Union{HierarchicalLevelGrid,PartialGrid,AuthalicGrid}

# A grid is one argument to every cell verb, never a container to iterate over:
# `cell_centroid.(grid, cells)` broadcasts the cells, not the grid.
Base.broadcastable(grid::PackageGrid) = Ref(grid)

GridInterface.isgrid(::PackageGrid) = true

globalindex(grid::PackageGrid, c::AbstractCellID) = localindex(grid, c)

# The static bounds and the winding are the system's.
maxneighbors(grid::PackageGrid, connectivity::Connectivity) =
    maxneighbors(system(grid), connectivity)
maxneighbors(grid::PackageGrid, k::Integer, connectivity::Connectivity=Vertex()) =
    maxneighbors(system(grid), k, connectivity)
Base.@constprop :aggressive maxring(grid::PackageGrid, k::Integer,
    connectivity::Connectivity=Vertex()) = maxring(system(grid), k, connectivity)
winding(grid::PackageGrid, connectivity::Connectivity) =
    winding(system(grid), connectivity)

# The wrapper changes no adjacency, and what it wraps need not have a system.
maxneighbors(grid::AuthalicGrid, connectivity::Connectivity) =
    maxneighbors(grid.grid, connectivity)
maxneighbors(grid::AuthalicGrid, k::Integer, connectivity::Connectivity=Vertex()) =
    maxneighbors(grid.grid, k, connectivity)
Base.@constprop :aggressive maxring(grid::AuthalicGrid, k::Integer,
    connectivity::Connectivity=Vertex()) = maxring(grid.grid, k, connectivity)
winding(grid::AuthalicGrid, connectivity::Connectivity) = level(grid) === nothing ?
    winding(grid.grid, connectivity) : winding(system(grid), connectivity)
