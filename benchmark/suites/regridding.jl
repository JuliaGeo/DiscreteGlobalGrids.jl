# Regridding between grids: `regrid`, `plan_regrid` and `regrid!` with the
# `Conservative`, `BarycentricPoint` and `NearestCell` methods, as in the
# README, `regridding-methods.md` and the "between grids" tutorial. Sources are
# plain arrays and `DimArray`s; `raster.jl` covers `Raster` sources.
module Regridding

using BenchmarkTools
import DimensionalData as DD
import DiscreteGlobalGrids as DGG
import GeometryOps as GO
using ..Harness: bench
using ..Inputs: LARGE, cached, fieldvalue, island, system

const GROUP = BenchmarkGroup()

# README: a 10-degree lon/lat `DimArray` onto HEALPix level 4.
function lonlat()
    cached(:regridding_lonlat) do
        grid = DGG.levelgrid(system("HEALPix"), 4)
        lon = collect(-175.0:10.0:175.0)
        lat = collect(-85.0:10.0:85.0)
        raster = DD.DimArray([cosd(y) * cosd(x) for x in lon, y in lat], (DD.X(lon), DD.Y(lat)))
        (; grid, raster, plan = DGG.plan_regrid(raster; to = grid, method = DGG.Conservative()))
    end
end

GROUP["lonlat to HEALPix"] = BenchmarkGroup()
GROUP["lonlat to HEALPix"]["regrid conservative"] = bench(lonlat) do st
    DGG.regrid(st.raster; to = st.grid, method = DGG.Conservative())
end
GROUP["lonlat to HEALPix"]["plan_regrid conservative"] = bench(lonlat) do st
    DGG.plan_regrid(st.raster; to = st.grid, method = DGG.Conservative())
end
GROUP["lonlat to HEALPix"]["regrid with plan"] = bench(st -> DGG.regrid(st.raster, st.plan), lonlat)

# `regridding-methods.md`: IGeo7 level 3 onto HEALPix level 5, by area and by point.
peak(p) = 2000 * p[3] + 800 * p[1] * p[2]
function crossed()
    cached(:regridding_crossed) do
        src = DGG.levelgrid(system("IGeo7"), 3)
        dst = DGG.levelgrid(system("HEALPix"), 5)
        (; src, dst, elevation = [peak(DGG.cell_centroid(src, c)) for c in DGG.CellVector(src)])
    end
end

GROUP["IGeo7 to HEALPix"] = BenchmarkGroup()
GROUP["IGeo7 to HEALPix"]["regrid conservative"] = bench(crossed) do st
    DGG.regrid(st.elevation; to = st.dst, from = st.src)
end
GROUP["IGeo7 to HEALPix"]["regrid barycentric"] = bench(crossed) do st
    DGG.regrid(st.elevation; to = st.dst, from = st.src, method = DGG.BarycentricPoint(),
        missingpolicy = DGG.Weighted(1))
end

# `regridding.md`: HEALPix level 4 onto its own level 6, nearest cell.
function refined()
    cached(:regridding_refined) do
        source = DGG.levelgrid(system("HEALPix"), 4)
        target = DGG.levelgrid(system("HEALPix"), 6)
        values = [Float64(i % 17) for i in 1:DGG.ncells(source)]
        plan = DGG.plan_regrid(values; from = source, to = target, method = DGG.NearestCell())
        (; source, target, values, plan, dest = zeros(DGG.ncells(target)))
    end
end

GROUP["HEALPix to HEALPix"] = BenchmarkGroup()
GROUP["HEALPix to HEALPix"]["regrid nearest"] = bench(refined) do st
    DGG.regrid(st.values; from = st.source, to = st.target, method = DGG.NearestCell())
end
GROUP["HEALPix to HEALPix"]["plan_regrid nearest"] = bench(refined) do st
    DGG.plan_regrid(st.values; from = st.source, to = st.target, method = DGG.NearestCell())
end
GROUP["HEALPix to HEALPix"]["regrid! with plan"] = bench(st -> DGG.regrid!(st.dest, st.values, st.plan), refined)

# The "between grids" tutorial: a monthly field on HEALPix onto IGeo7. The
# tutorial runs HEALPix 6 to IGeo7 5 over 12 months; the default is one level
# coarser on both sides and three months.
const FROM_LEVEL, TO_LEVEL, MONTHS = LARGE ? (6, 5, 12) : (5, 4, 3)

function monthly()
    cached(:regridding_monthly) do
        healpix = DGG.levelgrid(system("HEALPix"), FROM_LEVEL)
        igeo7 = DGG.levelgrid(system("IGeo7"), TO_LEVEL)
        lookup = DGG.CellLookup(healpix)
        lonlat = GO.GeographicFromUnitSphere().(DGG.cell_centroid.(healpix, lookup))
        data = Union{Missing,Float32}[island(x, y) ? Float32(fieldvalue(x, y, t)) : missing
                                      for (x, y) in lonlat, t in 1:MONTHS]
        soil = DD.DimArray(data, (DGG.Cells(lookup), DD.Ti(1:MONTHS)); name = :soilw)
        plan = DGG.plan_regrid(soil; to = igeo7, from = healpix)
        (; healpix, igeo7, soil, plan, dest = DGG.regrid(soil[Ti = 1], plan))
    end
end

function seasonal(st)
    total = 0.0
    for month in 1:MONTHS
        DGG.regrid!(st.dest, st.soil[Ti = month], st.plan)
        total += sum(skipmissing(st.dest))
    end
    return total
end

GROUP["HEALPix to IGeo7"] = BenchmarkGroup()
GROUP["HEALPix to IGeo7"]["regrid conservative, monthly cube"] = bench(monthly) do st
    DGG.regrid(st.soil; to = st.igeo7, from = st.healpix)
end
GROUP["HEALPix to IGeo7"]["regrid barycentric, one month"] = bench(monthly) do st
    DGG.regrid(st.soil[Ti = 1]; to = st.igeo7, from = st.healpix, method = DGG.BarycentricPoint())
end
GROUP["HEALPix to IGeo7"]["plan_regrid conservative"] = bench(monthly) do st
    DGG.plan_regrid(st.soil; to = st.igeo7, from = st.healpix)
end
GROUP["HEALPix to IGeo7"]["regrid! with plan, every month"] = bench(seasonal, monthly)

end # module Regridding
