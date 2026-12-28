# Inputs shared by every benchmark group and by the TTFX scenarios.
#
# Everything here is synthetic and deterministic: closed-form fields on regular
# lattices and hand-written polygons, standing in for the datasets the tutorials
# download (NaturalEarth outlines, the CPC soil-moisture climatology, a DEM).
# Nothing touches the network and nothing draws from an RNG, so two revisions
# and two Julia versions benchmark byte-identical inputs.

module Inputs

import DiscreteGlobalGrids as DGG
import Extents
import GeoInterface as GI

# `DGG_BENCH_LARGE=true` runs the regridding and raster benchmarks at the sizes
# the tutorials use (a 0.5-degree, 12-month cube; HEALPix 6 to IGeo7 5). The
# default sizes keep every benchmark under about a second for CI.
const LARGE = lowercase(get(ENV, "DGG_BENCH_LARGE", "false")) in ("1", "true", "yes")

# A coarse outline of California (lon, lat), standing in for NaturalEarth's polygon.
const CALIFORNIA = GI.Polygon([[(-124.2, 41.99), (-120.0, 41.99), (-120.0, 39.0), (-114.6, 35.0),
    (-114.6, 32.7), (-117.1, 32.5), (-118.5, 34.0), (-120.6, 34.5), (-121.9, 36.6),
    (-122.5, 37.8), (-123.8, 39.8), (-124.4, 40.4), (-124.2, 41.99)]])

# A rough Texas, for the zonal statistics.
const TEXAS = GI.Polygon([[(-106.6, 31.9), (-103.0, 32.0), (-103.0, 36.5), (-100.0, 36.5),
    (-100.0, 34.5), (-94.0, 33.6), (-93.5, 31.0), (-93.8, 29.7), (-97.2, 26.0),
    (-99.5, 27.5), (-101.4, 29.8), (-103.2, 29.0), (-104.5, 29.7), (-106.6, 31.9)]])

const EUROPE_BOX = Extents.Extent(X = (5, 12), Y = (45, 50))

# Two overlapping boxes, for rasterizing polygons whose cells collect several ids.
const REGIONS = [GI.Polygon([[(-5.0, 5.0), (15.0, 5.0), (15.0, 30.0), (-5.0, 30.0), (-5.0, 5.0)]]),
                 GI.Polygon([[(5.0, 15.0), (25.0, 15.0), (25.0, 40.0), (5.0, 40.0), (5.0, 15.0)]])]

# A 2-degree lattice of (lon, lat) points covering the globe: 16,200 points.
lattice(step = 2.0) = [(lon, lat) for lon in (-180 + step / 2):step:(180 - step / 2)
                                  for lat in (-90 + step / 2):step:(90 - step / 2)]

# 200 points on a line across North Africa and the Mediterranean.
transect() = [GI.Point((10.0 + 0.37 * k, 25.0 + 0.11 * k)) for k in 0:199]

# Deterministic pseudo-noise in (-1, 1), indexed by position.
noise(i) = sin(12.9898 * i) * 43758.5453 % 1.0

# A smooth global field with a "land mask" (false is missing), shaped like soil moisture.
fieldvalue(lon, lat, t = 1) = 300 + 200 * cosd(lat) * cosd(lon + 30 * t) + 50 * sind(3 * lat)
island(lon, lat) = sind(2 * lon) * cosd(lat) + 0.3 * sind(5 * lat) > 0.1

"""
    soilcube(; step, months)

A global lon/lat cube of `Union{Missing,Float32}` with `months` time steps and
missing values over its "ocean": the shape of the CPC soil-moisture climatology
the regridding tutorials download. Returns `(; lon, lat, data)`.
"""
function soilcube(; step = 1.0, months = 12)
    lon = collect((-180 + step / 2):step:(180 - step / 2))
    lat = collect((90 - step / 2):-step:(-90 + step / 2))
    data = Array{Union{Missing,Float32}}(undef, length(lon), length(lat), months)
    for t in 1:months, (j, y) in enumerate(lat), (i, x) in enumerate(lon)
        data[i, j, t] = island(x, y) ? Float32(fieldvalue(x, y, t)) : missing
    end
    return (; lon, lat, data)
end

"""
    regional_elevation()

A 1/6-degree "elevation" patch over California with a few missing pixels.
Returns `(; lon, lat, data)`.
"""
function regional_elevation()
    lon = collect((-125.5 + 1 / 12):(1 / 6):-113.5)
    lat = collect((42.5 - 1 / 12):(-1 / 6):32.0)
    data = Union{Missing,Float32}[
        sind(40x) * cosd(30y) > -0.8 ? Float32(1500 + 1000 * sind(40x) * cosd(30y)) : missing
        for x in lon, y in lat]
    return (; lon, lat, data)
end

# The systems the docs compare, by the name the benchmark tables print.
const SYSTEMS = (
    "IGeo7" => DGG.IGeo7System(),
    "H3" => DGG.H3System(),
    "HEALPix" => DGG.HEALPixSystem(),
    "A5" => DGG.A5System(),
    "S2" => DGG.S2System(),
    "ISEA4R" => DGG.ISEA4RSystem(),
)
system(name) = last(SYSTEMS[findfirst(==(name) ∘ first, SYSTEMS)])

# Inputs are built once, on first use, and shared by every sample of every
# benchmark that names the same key. BenchmarkTools runs a `setup` expression
# before each sample, so a benchmark's `setup` is a lookup here, not a rebuild.
const CACHE = Dict{Symbol,Any}()
cached(build, key::Symbol) = get!(build, CACHE, key)

end # module Inputs
