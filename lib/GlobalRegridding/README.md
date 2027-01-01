# GlobalRegridding.jl

Remap data from one grid to another, using a variety of methods.

GlobalRegridding currently focuses on spherical regridding, with
plans to generalize to planar regridding. It supports conservative area
weighting, point sampling, and interpolation. It computes results eagerly or
reads them on demand in chunks.

This is an extension of the concept from [ConservativeRegridding.jl](https://github.com/JuliaGeo/ConservativeRegridding.jl),
but meant to also support:
- derivative-aware and interpolating regridding, which requires neighbourhood information,
- chunk-aware regridding for big data,
- lazy and cached regridding for reuse across multidimensional datasets.


A source or destination is any GridInterface grid (`GridInterface.isgrid`): cells, trees, chunks,
point location and neighbours are read through GridInterface's verbs.  In here, we define the `RasterGrid`, a one-face
`GridInterface.Structured` grid over a raster's lattice whose chunks are its DiskArrays tiles; it assumes longitude and
latitude in degrees.  Other packages like [DiscreteGlobalGrids.jl](../../README.md) supply grids of their own.

## Quick start

Use Julia 1.11 or later; the allocation-free fast paths are guaranteed on 1.12 and later. In the REPL, type:
```julia
using Pkg
Pkg.add("GlobalRegridding")
```
to add the package.  Then, load via `using GlobalRegridding`.



Choose a method with the `method` keyword.  Currently, three methods are implemented,
though we'll add more in the future:

- `Conservative()` constructs weights by the overlap of the source and destination cells.  This is the same as ConservativeRegridding's default method.
- `NearestCell()` samples the source cell containing the destination cell's centroid.  This is a nearest neighbor interpolation.
- `BarycentricPoint()` interpolates the value at the destination cell's centroid by a weighted average of the source cell values, following [Barycentric interpolation](https://en.wikipedia.org/wiki/Barycentric_coordinate_system).

Point methods do not preserve integrals. This example uses `Conservative()` to
coarsen a global raster from 10° to 20° cells:

```julia
using GlobalRegridding
using DimensionalData

lon = collect(-175.0:10.0:175.0)
lat = collect(-85.0:10.0:85.0)
data = DimArray([cosd(y) * cosd(x) for x in lon, y in lat],
                (X(lon), Y(lat)))
target = RasterGrid(DimArray(zeros(18, 9),
    (X(collect(-170.0:20.0:170.0)), Y(collect(-80.0:20.0:80.0)))))

result = regrid(data; to = target, method = Conservative())
size(result)  # (18, 9)

# Keep the weights for repeated use on the same grids.
plan = plan_regrid(data; to = target, method = Conservative())
result = regrid(data, plan)
```

`RasterGrid` reads the CRS of the X/Y lookups, so a `Rasters.Raster` and a
`DimArray` with `Projected` lookups both work: a geographic CRS is treated as
longitude and latitude. Proj normalizes angular units and prime meridians to
Greenwich degrees, preserving the datum and latitude convention; datum shifts
and authalic latitude conversion require an explicit chart. Projected CRSs are
charted through Proj when both Rasters and Proj are loaded. With Rasters alone,
CRSs requiring Proj interpretation throw an `ArgumentError`. Lookups with no CRS are assumed
geographic; pass `native_to_unit_sphere` to chart them otherwise. For
plain arrays, supply a source grid with `from`. Put spatial dimensions first,
in the source grid's cell order.
Dimensional results use the destination's axes and retain non-spatial dimensions,
such as time.

## API

| API | Purpose |
| --- | --- |
| `regrid(data; to, from, method, ...)` | Build a plan and return the regridded data. Only `to` is required. |
| `plan_regrid(data; to, ...)` | Build a reusable plan without reading source values. |
| `regrid(data, plan)` | Apply an existing plan to compatible data. |
| `regrid!(dest, data, plan)` | Write results into a preallocated array. |
| `RasterGrid(data_or_dims; ...)` | Describe raster cells from a dimensional array or a tuple of dimensions. |

See the [API docstrings](src/api.jl) for all keywords.

A package whose grids need more than the GridInterface verbs extends the
execution hooks, plain public functions with `Any` defaults whose docstrings
state their contracts: `chunkranges` and `isknownempty` for
storage reads; `samplerstate`, `weightsat!`, `dualcellat` and `supportradius`
for point sampling; `chunkindex`, `candidatechunks!`, `overlappairs` and
`locatecell` for discovery; `destinationdims`, `dimsource`, `rebuildoutput` and
the missing-value hooks for labelling results; and `targetgrid` for a `to`
that needs the source grid. Any other object a `to` or `from` may name, apart from a
raster, has a `GridInterface.gridify` method.

## How it works

1. Source and destination grids describe cell geometry, cell order, chunks, and
   spatial indexes on a common sphere through GridInterface's verbs.
2. The method builds weights from geometry. `Conservative()` uses spherical
   polygon intersection areas; point methods use source samples.
3. A plan applies these weights to each field or time slice. Eager plans store
   one sparse weight block. Lazy plans build and cache blocks as needed.

The default `Weighted(0.5)` policy returns means normalized by the weight
of the source cells that have data. It marks results as missing when that weight
falls below 50% of the source-covered weight, or is zero. `missing`, `NaN`, and
declared nodata values do not contribute. `Extensive()` returns unnormalized weighted
sums; with `Conservative()`, these represent integrals over the source
cells that have data.

Chunked sources default to lazy execution; set `lazy = true` to request it
explicitly. A chunk dependency graph identifies which source chunks each
destination chunk needs. For lazy execution, `chunks` sets destination tiling
and `budget` sets a memory target in bytes. Use `storage = Spilled(dir)` to store
weights on disk.

## AI disclosure

This package was created with the help of AI agents, including Claude and Codex, and will continue to be developed with these agents.