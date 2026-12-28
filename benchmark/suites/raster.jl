# Raster work, through the Rasters extension: a `Raster` cube with missing
# values onto a grid and back (the regridding tutorial), onto a multi-level
# coverage (the multi-order tutorial), and `rasterize`, `extract`, `zonal` and
# the `Cells` selectors on the result (`raster-work.md`, the zonal tutorial).
module RasterWork

using BenchmarkTools
import DimensionalData as DD
import DiscreteGlobalGrids as DGG
import Extents
using Rasters: Rasters, Raster, Ti, X, Y
using Statistics: mean
using ..Harness: bench
using ..Inputs: CALIFORNIA, LARGE, REGIONS, TEXAS, cached, regional_elevation, soilcube, system,
    transect

const GROUP = BenchmarkGroup()

# The tutorial regrids a 0.5-degree, 12-month cube, which takes seconds; the
# default is 2 degrees and three months.
const STEP, MONTHS = LARGE ? (0.5, 12) : (2.0, 3)

function cube()
    cached(:raster_cube) do
        c = soilcube(; step = STEP, months = MONTHS)
        soil = Raster(c.data, (X(c.lon), Y(c.lat), Ti(1:MONTHS)); name = :soilw,
            missingval = missing, crs = Rasters.EPSG(4326))
        sys = system("HEALPix")
        grid = DGG.levelgrid(sys, DGG.levelfor(sys, soil))
        igeo7 = system("IGeo7")
        grid7 = DGG.levelgrid(igeo7, DGG.levelfor(igeo7, soil))
        plan = DGG.plan_regrid(soil; to = grid)
        onhealpix = DGG.regrid(soil, plan)
        (; soil, sys, grid, grid7, plan, onhealpix, buffer = similar(onhealpix))
    end
end

GROUP["cube"] = BenchmarkGroup()
GROUP["cube"]["levelfor"] = bench(st -> DGG.levelfor(st.sys, st.soil), cube)
GROUP["cube"]["regrid to HEALPix"] = bench(st -> DGG.regrid(st.soil; to = st.grid), cube)
GROUP["cube"]["regrid to HEALPix, Weighted(1)"] = bench(cube) do st
    DGG.regrid(st.soil; to = st.grid, missingpolicy = DGG.Weighted(1.0))
end
GROUP["cube"]["plan_regrid to HEALPix"] = bench(st -> DGG.plan_regrid(st.soil; to = st.grid), cube)
GROUP["cube"]["regrid! with plan"] = bench(st -> DGG.regrid!(st.buffer, st.soil, st.plan), cube)
GROUP["cube"]["regrid HEALPix back to raster"] = bench(cube) do st
    DGG.regrid(st.onhealpix; to = st.soil, from = st.grid)
end
GROUP["cube"]["regrid to IGeo7"] = bench(st -> DGG.regrid(st.soil; to = st.grid7), cube)

# A regional raster onto the multi-level coverage of a polygon.
function patch()
    cached(:raster_patch) do
        e = regional_elevation()
        elevation = Raster(e.data, (X(e.lon), Y(e.lat)); name = :elv, missingval = missing,
            crs = Rasters.EPSG(4326))
        moc = DGG.MultiLevelSet(system("HEALPix"), CALIFORNIA; level = 9)
        moc7 = DGG.MultiLevelSet(system("IGeo7"), CALIFORNIA; level = 6)
        (; elevation, moc, moc7, onmoc = DGG.regrid(elevation; to = moc))
    end
end

function pick(st)
    la = st.onmoc[DGG.Cells(DD.Contains((-118.24, 34.05)))]
    sierra = st.onmoc[DGG.Cells(DGG.Covering(Extents.Extent(X = (-119.5, -118.0), Y = (36.5, 38.0))))]
    return (la, length(sierra))
end

GROUP["coverage"] = BenchmarkGroup()
GROUP["coverage"]["regrid to HEALPix MultiLevelSet"] = bench(st -> DGG.regrid(st.elevation; to = st.moc), patch)
GROUP["coverage"]["regrid to IGeo7 MultiLevelSet"] = bench(st -> DGG.regrid(st.elevation; to = st.moc7), patch)
GROUP["coverage"]["Contains and Covering selectors"] = bench(pick, patch)

# A one-month field on HEALPix level 6, and points and polygons to burn into it.
function zones()
    cached(:raster_zones) do
        c = soilcube(; step = 1.0, months = 1)
        tavg = Raster(c.data[:, :, 1], (X(c.lon), Y(c.lat)); name = :tmp, missingval = missing,
            crs = Rasters.EPSG(4326))
        grid = DGG.levelgrid(system("HEALPix"), 6)
        points = transect()
        sums = DGG.rasterize(sum, points; to = grid, fill = collect(1:length(points)))
        (; grid, cells = DGG.CellVector(grid), field = DGG.regrid(tavg; to = grid), points, sums)
    end
end

function selectors(st)
    field = st.field
    return (length(field[DGG.Cells(DGG.Covering(TEXAS))]), length(field[DGG.Cells(DGG.CentroidIn(TEXAS))]),
            length(field[DGG.Cells(DGG.Within(TEXAS))]), field[DGG.Cells(DD.Contains((-97.74, 30.27)))])
end

GROUP["rasterize"] = BenchmarkGroup()
GROUP["rasterize"]["count points"] = bench(st -> DGG.rasterize(count, st.points; to = st.grid), zones)
GROUP["rasterize"]["sum point values"] = bench(zones) do st
    DGG.rasterize(sum, st.points; to = st.grid, fill = collect(1:length(st.points)))
end
GROUP["rasterize"]["polygons, collecting ids"] = bench(zones) do st
    DGG.rasterize(REGIONS; to = st.grid, op = vcat, fill = [[i] for i in eachindex(REGIONS)],
        eltype = Vector{Int}, init = Int[], missingval = Int[], boundary = :intersects)
end
GROUP["extract"] = BenchmarkGroup()
GROUP["extract"]["points"] = bench(st -> DGG.extract(st.sums, st.points; id = true, index = true), zones)
GROUP["extract"]["polygon"] = bench(st -> DGG.extract(st.field, TEXAS; index = true, skipmissing = true), zones)
GROUP["zonal"] = BenchmarkGroup()
GROUP["zonal"]["mean of four polygons"] = bench(zones) do st
    DGG.zonal(mean, st.field; of = [TEXAS, CALIFORNIA, REGIONS...], emptyval = NaN)
end
GROUP["zonal"]["mean of one polygon"] = bench(st -> DGG.zonal(mean, st.field; of = TEXAS, emptyval = NaN), zones)
GROUP["Cells selector"] = BenchmarkGroup()
GROUP["Cells selector"]["polygon and point selectors"] = bench(selectors, zones)
GROUP["Cells selector"]["covering_indices"] = bench(st -> DGG.covering_indices(st.cells, TEXAS), zones)

end # module RasterWork
