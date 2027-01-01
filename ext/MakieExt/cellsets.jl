# ## Grids

Makie.convert_arguments(P::Makie.PointBased, grid::DGG.PackageGrid) = _convert_grid(P, grid)
Makie.convert_arguments(P::Type{<:Makie.Poly}, grid::DGG.PackageGrid) = _convert_grid(P, grid)

# Any GridInterface grid on the sphere, in lon/lat degrees.
_convert_grid(P, grid) = Makie.convert_arguments(P, GO.transform(
    GO.GeographicFromUnitSphere(), (DGG.cell_geometry(grid, i) for i in 1:DGG.ncells(grid))))

# ## Multi-order queries and results

function Makie.convert_arguments(P::Makie.PointBased, set::DGG.MultiLevelSet)
    Makie.convert_arguments(P, GO.transform(GO.GeographicFromUnitSphere(), [DGG.cell_geometry(set, i) for i in 1:DGG.ncells(set)]))
end

function Makie.convert_arguments(P::Type{<:Makie.Poly}, set::DGG.MultiLevelSet)
    Makie.convert_arguments(P, GO.transform(GO.GeographicFromUnitSphere(), [DGG.cell_geometry(set, i) for i in 1:DGG.ncells(set)]))
end

# ## Cell collections

function Makie.convert_arguments(P::Makie.PointBased, vector::DGG.AbstractCellVector)
    _convert_grid(P, DGG.GridInterface.gridify(vector))
end

function Makie.convert_arguments(P::Type{<:Makie.Poly}, vector::DGG.AbstractCellVector)
    _convert_grid(P, DGG.GridInterface.gridify(vector))
end

function Makie.convert_arguments(P::Makie.PointBased, lookup::DGG.AbstractCellLookup)
    Makie.convert_arguments(P, parent(lookup))
end

function Makie.convert_arguments(P::Type{<:Makie.Poly}, lookup::DGG.AbstractCellLookup)
    Makie.convert_arguments(P, parent(lookup))
end

# The subtree iterators carry the system and leaf level which a plain vector of
# cell ids lacks, so they can be read unambiguously as partial grids.
const SubtreeIterator = Union{DGG.EdgeCellIterator,DGG.InnerCellIterator}

_partial_grid(iterator::SubtreeIterator) =
    DGG.PartialGrid(iterator.system, iterator.level, collect(iterator))

function Makie.convert_arguments(P::Makie.PointBased, iterator::SubtreeIterator)
    Makie.convert_arguments(P, _partial_grid(iterator))
end

function Makie.convert_arguments(P::Type{<:Makie.Poly}, iterator::SubtreeIterator)
    Makie.convert_arguments(P, _partial_grid(iterator))
end
