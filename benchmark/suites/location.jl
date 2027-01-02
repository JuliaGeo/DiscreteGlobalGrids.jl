# Point location: `cellat(grid, lon, lat)` and the typed id of the cell it
# finds, the first thing the README and the index page show.
module Location

using BenchmarkTools
import DiscreteGlobalGrids as DGG
using ..Harness: bench
using ..Inputs: SYSTEMS, cached, lattice

const GROUP = BenchmarkGroup()

# Levels with cells of roughly the same size across systems.
const LEVELS = Dict("IGeo7" => 4, "H3" => 3, "HEALPix" => 6, "A5" => 4, "S2" => 5, "ISEA4R" => 5)

points() = cached(lattice, :lattice)

# 16,200 points to their cell ids.
locate((grid, pts)) = [DGG.cell_id(grid, DGG.cellat(grid, lon, lat)) for (lon, lat) in pts]

GROUP["cellat"] = BenchmarkGroup()
for (name, sys) in SYSTEMS
    GROUP["cellat"][name] = bench(locate, () -> (DGG.levelgrid(sys, LEVELS[name]), points()))
end

end # module Location
