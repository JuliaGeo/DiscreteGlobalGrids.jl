# Neighbours: `neighbors`, `ring` and the k-disc `neighbors(grid, cell, k)` of
# the README and `neighbors.md`, and `neighborcount` by connectivity from the
# "choosing a grid" tutorial. Each benchmark sweeps every cell of a level.
module Neighbors

using BenchmarkTools
import DiscreteGlobalGrids as DGG
using ..Harness: bench
using ..Inputs: system

const GROUP = BenchmarkGroup()

const GRIDS = ("HEALPix" => 4, "IGeo7" => 4, "H3" => 2)

# An index in gives indices out, so the sweeps run over `1:ncells`.
onering(grid) = sum(cell -> length(DGG.neighbors(grid, cell)), 1:DGG.ncells(grid))
ring2(grid) = sum(cell -> length(DGG.ring(grid, cell, 2)), 1:DGG.ncells(grid))
disc2(grid) = sum(cell -> length(DGG.neighbors(grid, cell, 2)), 1:DGG.ncells(grid))

edgecount(grid) = count(c -> DGG.neighborcount(grid, c; connectivity = DGG.Edge()) == 5,
                        DGG.CellVector(grid))
vertexcount(grid) = sum(c -> DGG.neighborcount(grid, c; connectivity = DGG.Vertex()),
                        DGG.CellVector(grid))

for (label, work) in ("neighbors" => onering, "ring2" => ring2, "disc2" => disc2)
    GROUP[label] = BenchmarkGroup()
    for (name, level) in GRIDS
        GROUP[label][name] = bench(work, () -> DGG.levelgrid(system(name), level))
    end
end
GROUP["neighborcount"] = BenchmarkGroup()
GROUP["neighborcount"]["IGeo7 edge"] = bench(edgecount, () -> DGG.levelgrid(system("IGeo7"), 4))
GROUP["neighborcount"]["HEALPix vertex"] = bench(vertexcount, () -> DGG.levelgrid(system("HEALPix"), 4))

end # module Neighbors
