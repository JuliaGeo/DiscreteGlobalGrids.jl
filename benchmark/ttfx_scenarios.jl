# The time-to-first-execution scenarios, and the process that measures one.
#
# `ttfx.jl` starts this file in a fresh process per measurement:
#
#     julia --project=benchmark benchmark/ttfx_scenarios.jl scenario <name>
#     julia --project=benchmark benchmark/ttfx_scenarios.jl precompile
#
# Nothing is loaded here before the timed `using DiscreteGlobalGrids`, which is
# why this file imports no package and prints plain tab-separated lines.

# name => (what it shows, the imports beyond DiscreteGlobalGrids, the call).
# Scenarios carry their own small inputs so that nothing else is loaded.
const SCENARIOS = [
    "load" => (; shows = "`using DiscreteGlobalGrids` alone", imports = :(nothing), call = :(nothing)),
    "cellat" => (; shows = "build a HEALPix level and find the cell under a point",
        imports = :(nothing),
        call = quote
            grid = DGG.levelgrid(DGG.HEALPixSystem(), 4)
            DGG.cell_id(grid, DGG.cellat(grid, 8.5, 47.4))
        end),
    "region query" => (; shows = "the IGeo7 cells that intersect an extent",
        imports = :(import Extents),
        call = quote
            grid = DGG.levelgrid(DGG.IGeo7System(), 6)
            DGG.cell_ids(grid, DGG.Intersects(Extents.Extent(X = (5, 12), Y = (45, 50))))
        end),
    "conservative regrid" => (; shows = "a 10-degree lon/lat `DimArray` onto HEALPix level 4",
        imports = :(import DimensionalData as DD),
        call = quote
            lon = collect(-175.0:10.0:175.0)
            lat = collect(-85.0:10.0:85.0)
            raster = DD.DimArray([cosd(y) * cosd(x) for x in lon, y in lat], (DD.X(lon), DD.Y(lat)))
            DGG.regrid(raster; to = DGG.levelgrid(DGG.HEALPixSystem(), 4), method = DGG.Conservative())
        end),
    "stencil" => (; shows = "`mapneighbors` smoothing of a field on HEALPix level 5",
        imports = :(import DimensionalData as DD),
        call = quote
            lookup = DGG.CellLookup(DGG.levelgrid(DGG.HEALPixSystem(), 5))
            field = DD.DimArray([sin(i / 7) for i in 1:length(lookup)], DGG.Cells(lookup))
            DGG.mapneighbors((c, x, nbs) -> (x + sum(nbs)) / (1 + length(nbs)), field; pass = DGG.Values())
        end),
]

const COLUMNS = (:using, :imports, :first, :compile, :second)

# One measurement, in this process. Prints the columns, tab separated.
function measure_scenario(name)
    scenario = last(SCENARIOS[findfirst(==(name) ∘ first, SCENARIOS)])
    t_using = @elapsed @eval Main using DiscreteGlobalGrids
    t_imports = @elapsed Core.eval(Main, scenario.imports)
    Core.eval(Main, :(import DiscreteGlobalGrids as DGG))
    Core.eval(Main, :(scenario() = $(scenario.call)))
    cold = @timed invokelatest(Main.scenario)
    warm = @timed invokelatest(Main.scenario)
    println("TTFX\t", join((t_using, t_imports, cold.time, cold.compile_time, warm.time), '\t'))
end

# Rebuild the caches of the two packages of this repository, timing each.
function measure_precompile()
    for name in ("GlobalRegridding", "DiscreteGlobalGrids")
        t = @elapsed Base.compilecache(Base.identify_package(name))
        println("PRECOMPILE\t", name, '\t', t)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    ARGS[1] == "precompile" ? measure_precompile() : measure_scenario(ARGS[2])
end
