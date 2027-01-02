# Construction and sizing: building a level grid and asking how big its cells
# are, as in the system table of `all_dggs.md`, `cellsize` on the index page,
# and `levelfor` and `AuthalicSystem` in the "choosing a grid" tutorial.
module Construction

using BenchmarkTools
import DiscreteGlobalGrids as DGG
import GeometryOps as GO
using ..Harness: bench
using ..Inputs: SYSTEMS, system

const GROUP = BenchmarkGroup()

# One row of the system table: a level grid, its cell count, and the sizing queries.
function sizing(sys)
    grid = DGG.levelgrid(sys, 3)
    return (DGG.ncells(grid), DGG.levels(sys), DGG.cellsize(sys, 5), DGG.cellsize(grid),
            DGG.levelfor(sys, 25_000))
end

# The sphere and ellipsoid readings of one grid, and how far their centroids sit apart.
function authalic(sys)
    sphere = DGG.levelgrid(sys, 4)
    ellipsoid = DGG.levelgrid(DGG.AuthalicSystem(sys), 4)
    cells = DGG.CellVector(sphere)
    lonlat = GO.GeographicFromUnitSphere()
    shift = last.(lonlat.(DGG.cell_centroid.(ellipsoid, cells))) .-
            last.(lonlat.(DGG.cell_centroid.(sphere, cells)))
    return maximum(abs, shift)
end

GROUP["sizing"] = BenchmarkGroup()
for (name, sys) in SYSTEMS
    GROUP["sizing"][name] = bench(sizing, () -> sys)
end
GROUP["authalic"] = BenchmarkGroup()
GROUP["authalic"]["IGeo7"] = bench(authalic, () -> system("IGeo7"))

end # module Construction
