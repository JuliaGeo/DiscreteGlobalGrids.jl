# Storage, through the Zarr extension: `dggwrite` and `dggread` of a cell cube,
# selection on the stored cell axis and the chunk manifest (`store-io.md`, the
# store I/O tutorial), and `mapneighbors!` over a Zarr-backed field with a chunk
# plan (`chunk-sweep.md`, the out-of-core tutorial). Stores live in a temporary
# directory that is removed when the process exits.
module IO

using BenchmarkTools
import DimensionalData as DD
import DiscreteGlobalGrids as DGG
using Zarr: Zarr
using ..Harness: bench
using ..Inputs: cached, system

const GROUP = BenchmarkGroup()

const CHUNK = 128

# Two level-5 subtrees of IGeo7 (4,802 cells) with two variables, and a store of them.
function cube()
    cached(:io_cube) do
        sys = system("IGeo7")
        roots = DGG.CellVector(DGG.levelgrid(sys, 1))[1:2]
        cells = sort!(reduce(vcat, [collect(DGG.descendants(sys, c, 5)) for c in roots]))
        lookup = DGG.CellLookup(DGG.CellVector(sys, 5, cells))
        n = length(cells)
        stack = DD.DimStack((; elevation = Float32.(1:n), slope = Float32.(0.5 .* (1:n))),
            (DGG.Cells(lookup),))
        dir = mktempdir()
        path = DGG.dggwrite(joinpath(dir, "cube.zarr"), stack; chunks = CHUNK)
        elevation = DGG.dggread(path)[:elevation]
        cell = cells[300]
        target = DGG.cell_extent(DGG.levelgrid(sys, 2), DGG.ancestor(sys, cell, 2))
        (; stack, dir, path, elevation, axis = DD.lookup(elevation, DGG.Cells), cell, target, n)
    end
end

write(st; kwargs...) = DGG.dggwrite(joinpath(mktempdir(st.dir), "cube.zarr"), st.stack; chunks = CHUNK, kwargs...)

function select(st)
    A = st.elevation
    return (A[DGG.Cells(DD.At(st.cell))], A[DGG.Cells(DD.Contains(st.cell))],
            A[DGG.Cells(DD.Contains((67.5, 66.7)))], length(A[DGG.Cells(DGG.Covering(st.target))]))
end

function manifest(st)
    m = DGG.chunkmanifest(st.axis, CHUNK)
    return (DGG.nchunks(m), sum(i -> DGG.chunkof(m, i), 1:st.n))
end

GROUP["store"] = BenchmarkGroup()
GROUP["store"]["dggwrite"] = bench(write, cube)
GROUP["store"]["dggwrite, merge = :rank"] = bench(st -> write(st; merge = :rank), cube)
GROUP["store"]["dggread"] = bench(st -> collect(parent(DGG.dggread(st.path)[:elevation])), cube)
GROUP["store"]["Cells selectors"] = bench(select, cube)
GROUP["store"]["chunkmanifest"] = bench(manifest, cube)

# A field with gaps on every cell of IGeo7 level 5 (168,072 cells), stored in 4,096-cell chunks.
function field()
    cached(:io_field) do
        lookup = DGG.CellLookup(DGG.levelgrid(system("IGeo7"), 5))
        values = Float32[i % 11 == 0 ? NaN32 : 100 * sin(i / 50) + 30 * cos(i / 7) for i in 1:length(lookup)]
        dir = mktempdir()
        path = DGG.dggwrite(joinpath(dir, "soil.zarr"),
            DD.DimArray(values, DGG.Cells(lookup); name = :soilw); chunks = 4096)
        A = DD.rebuild(DGG.dggread(path)[:soilw]; metadata = DD.NoMetadata())
        (; A, dir, dest = similar(A), plan = DGG.chunkplan(A; halo = 1))
    end
end

# The largest step from a cell to any of its neighbours.
function roughness(_, value, values)
    isnan(value) && return NaN32
    biggest = 0.0f0
    for v in values
        isnan(v) || (biggest = max(biggest, abs(value - v)))
    end
    return biggest
end

function tozarr(st)
    out = Zarr.zcreate(Float32, length(st.A); path = joinpath(mktempdir(st.dir), "rough.zarr"),
        chunks = (4096,), fill_value = NaN32)
    return DGG.mapneighbors!(out, roughness, st.A)
end

function ontasks(st)
    @sync for piece in Base.split(st.plan, 4)
        Threads.@spawn DGG.mapneighbors!(st.dest, roughness, st.A, piece)
    end
    return st.dest
end

GROUP["out of core"] = BenchmarkGroup()
GROUP["out of core"]["mapneighbors! Zarr to memory"] = bench(st -> DGG.mapneighbors!(st.dest, roughness, st.A), field)
GROUP["out of core"]["mapneighbors! Zarr to Zarr"] = bench(tozarr, field)
GROUP["out of core"]["chunkplan"] = bench(st -> DGG.chunkplan(st.A; halo = 1), field)
GROUP["out of core"]["mapneighbors! over a split plan"] = bench(ontasks, field)

end # module IO
