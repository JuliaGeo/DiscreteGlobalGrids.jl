# Stencils: `mapneighbors` over a field, as in the stencils tutorial and
# `neighbors.md` (smoothing, repeated diffusion, a wider disc, the adjacency
# table), and the `needs` records of `neighbor-fields.md` and the hydrology
# tutorial (`Value`, `Centroid`, `cellfield`, `LocalIndex()`).
module Stencils

using BenchmarkTools
import DimensionalData as DD
import DiscreteGlobalGrids as DGG
using DiscreteGlobalGrids: Centroid, Value, cellfield
using LinearAlgebra: dot, normalize
using Statistics: mean
using ..Harness: bench
using ..Inputs: cached, noise, system

const GROUP = BenchmarkGroup()

# A noisy wave on every cell of HEALPix level 5 (12,288 cells), as a `DimArray`.
function wave()
    cached(:stencils_wave) do
        grid = DGG.levelgrid(system("HEALPix"), 5)
        lookup = DGG.CellLookup(grid)
        values = [3 * p[1] * p[3] + noise(i) for (i, p) in enumerate(DGG.cell_centroid.(grid, lookup))]
        DD.DimArray(values, DGG.Cells(lookup); name = :value)
    end
end

average(_, x, nbs) = (x + sum(nbs)) / (1 + length(nbs))
smooth(A) = DGG.mapneighbors(average, A; pass = DGG.Values())
diffuse(A) = foldl((v, _) -> smooth(v), 1:10; init = A)
wide(A) = DGG.mapneighbors(average, A; pass = DGG.Values(), neighborhood = DGG.Disc(3))
laplacian(A) = DGG.mapneighbors((_, v, nbs) -> mean(nbs) - v, A; pass = DGG.Values())
table(A) = DGG.adjacency(A, DGG.Cells)
# The same smoothing over a bare `CellVector` and a plain vector of values.
oncells((cells, values)) = DGG.mapneighbors(average, cells, values)

GROUP["mapneighbors"] = BenchmarkGroup()
GROUP["mapneighbors"]["smooth"] = bench(smooth, wave)
GROUP["mapneighbors"]["diffuse 10 steps"] = bench(diffuse, wave)
GROUP["mapneighbors"]["Disc(3)"] = bench(wide, wave)
GROUP["mapneighbors"]["laplacian"] = bench(laplacian, wave)
GROUP["mapneighbors"]["CellVector"] = bench(oncells,
    () -> (DGG.CellVector(DGG.levelgrid(system("HEALPix"), 5)), parent(wave())))
GROUP["adjacency"] = BenchmarkGroup()
GROUP["adjacency"]["HEALPix"] = bench(table, wave)

# A cone-shaped "elevation" on one level-5 subtree of IGeo7 (2,401 cells).
function cone()
    cached(:stencils_cone) do
        sys = system("IGeo7")
        cells = DGG.CellVector(DGG.descendant_grid(sys, DGG.cell_id(DGG.levelgrid(sys, 1), 3), 5))
        sink = DGG.cell_centroid(sys, cells[1])
        dem = [1000 * acos(clamp(dot(sink, DGG.cell_centroid(sys, c)), -1.0, 1.0)) for c in cells]
        (; sys, cells, dem, centroids = [DGG.cell_centroid(sys, c) for c in cells])
    end
end

# The steepest descent from a cell: the drop per radian and the direction of it.
function steepest(center, rings)
    z, p = center
    zs, ps = rings
    best, dir = 0.0, zero(p)
    for (zn, pn) in zip(zs, ps)
        c = clamp(dot(p, pn), -1.0, 1.0)
        drop = (z - zn) / acos(c)
        drop > best && ((best, dir) = (drop, normalize(pn - c * p)))
    end
    return (best, dir)
end

# The neighbour a cell drains to, by local index, and the fall to it.
function downhill((z, _), (zs, ids))
    isnan(z) && return (0, NaN32)
    dest, fall = 0, 0.0f0
    for k in eachindex(zs)
        isnan(zs[k]) && continue
        z - zs[k] > fall && ((dest, fall) = (ids[k], z - zs[k]))
    end
    return (dest, dest == 0 ? NaN32 : fall)
end

with_centroid(st) = DGG.mapneighbors(steepest, st.cells; needs = (Value(st.dem), Centroid()))
with_cellfield(st) = DGG.mapneighbors(steepest, st.cells;
    needs = (Value(st.dem), Value(cellfield(DGG.cell_centroid, st.cells))))
with_known(st) = DGG.mapneighbors(steepest, st.cells;
    needs = (Value(st.dem), Value(cellfield(DGG.cell_centroid, st.cells; known = st.centroids))))

function elevation()
    cached(:stencils_elevation) do
        lookup = DGG.CellLookup(DGG.levelgrid(system("HEALPix"), 5))
        DD.DimArray([Float32(100 * sin(i / 7) + 50 * cos(i / 13)) for i in 1:length(lookup)],
            DGG.Cells(lookup); name = :elevation)
    end
end
flow(A) = DGG.mapneighbors(downhill, A; needs = (Value(vec(A)), DGG.LocalIndex()))

GROUP["needs"] = BenchmarkGroup()
GROUP["needs"]["Value and Centroid"] = bench(with_centroid, cone)
GROUP["needs"]["Value and cellfield"] = bench(with_cellfield, cone)
GROUP["needs"]["Value and known cellfield"] = bench(with_known, cone)
GROUP["needs"]["Value and LocalIndex"] = bench(flow, elevation)

end # module Stencils
