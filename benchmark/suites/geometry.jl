# Cell geometry: `cell_centroid`, `cell_boundary`, `cell_geometry` and
# `cell_area` from `grid-interface.md`, and the per-level area spread the
# "choosing a grid" tutorial plots. Each benchmark sweeps every cell of a level.
module Geometry

using BenchmarkTools
import DiscreteGlobalGrids as DGG
import GeoInterface as GI
import GeometryOps as GO
using ..Harness: bench
using ..Inputs: system

const GROUP = BenchmarkGroup()

const GRIDS = ("HEALPix" => 4, "IGeo7" => 4, "H3" => 2, "A5" => 3)
const AREA_SYSTEMS = ("IGeo7", "A5", "H3", "HEALPix", "ISEA4R")

const LONLAT = GO.GeographicFromUnitSphere()

centroids(grid) = sum(c -> LONLAT(DGG.cell_centroid(grid, c))[2], DGG.CellVector(grid))
boundaries(grid) = sum(c -> length(LONLAT.(DGG.cell_boundary(grid, c))), DGG.CellVector(grid))
polygons(grid) = sum(c -> GI.npoint(DGG.cell_geometry(grid, c)), DGG.CellVector(grid))
areas(grid) = extrema(DGG.cell_area(grid, c) for c in DGG.CellVector(grid))

for (label, work) in ("cell_centroid" => centroids, "cell_boundary" => boundaries,
                      "cell_geometry" => polygons)
    GROUP[label] = BenchmarkGroup()
    for (name, level) in GRIDS
        GROUP[label][name] = bench(work, () -> DGG.levelgrid(system(name), level))
    end
end
GROUP["cell_area"] = BenchmarkGroup()
for name in AREA_SYSTEMS
    # The level whose cells are about 500 km across, as the tutorial picks it.
    GROUP["cell_area"][name] = bench(areas,
        () -> (sys = system(name); DGG.levelgrid(sys, DGG.levelfor(sys, 500_000))))
end

end # module Geometry
