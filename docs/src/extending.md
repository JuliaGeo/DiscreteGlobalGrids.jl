# Writing a grid system

```@meta
CurrentModule = DiscreteGlobalGrids
```

To add a grid system and reuse the package's algorithms, define methods on two
types: a cell id (`<: AbstractCellID`) and a system
(`<: AbstractHierarchicalGridSystem`). Point location, neighbourhoods, queries,
regridding, and plotting then use the shared grid interface. Store I/O also
requires the optional encoding and metadata hooks described below.

Fourteen methods are required. Three describe the cell id, an immutable
`isbits` struct subtyping `AbstractCellID`:

| method | contract |
|---|---|
| `level(c)` | the level the cell belongs to |
| `rawid(c)` | the integer the id stores; together with `level` it round-trips the id |
| `Base.isless(a, b)` | canonical cell order, which every sorted structure downstream uses |

Eleven describe the system:

| method | contract |
|---|---|
| `GeometryOpsCore.best_manifold(sys)` | the manifold the system lies on, usually a stored `manifold` field whose constructor default is `GeometryOpsCore.Spherical()`; there is no fallback. Its radius is the unit of length: `cellsize` in that unit, `cell_area` in its square |
| `cellidtypes(sys)` | the id types the system hands out, as a tuple, canonical first |
| `levels(sys)` | a `UnitRange`, coarsest level first |
| `ncells(sys, l)` | how many cells level `l` has |
| [`cell_id`](@ref)`(sys, l, i)` | dense index → id |
| [`globalindex`](@ref DiscreteGlobalGrids.globalindex)`(sys, c)` | id → dense index, or `nothing` for a cell outside the level |
| `cell_boundary(sys, c)` | the cell's ring as unit-sphere points, counter-clockwise, the first not repeated at the end |
| `cell_centroid(sys, c)` | a point strictly inside the cell |
| `rootcells(sys)` | the coarsest level's cells, ascending |
| `Base.parent(sys, c)` | the cell one level up that contains `c` |
| `children(sys, c)` | the cells one level down that `c` contains, ascending |

Everything beyond those fourteen has a default or a generic implementation, and
falls into three groups:

| group | methods | what writing them buys |
|---|---|---|
| declarations | `has_congruent_refinement`, [`has_sorted_subtrees`](@ref), [`has_analytic_location`](@ref) (on the level grid), [`maxneighbors`](@ref), `maxring`, `winding`, `cap_inflation`, [`descendant_extent`](@ref) | the engines take a faster route once a system promises the property holds |
| store I/O | `idrank`, `idselect`, `isvalidid`, `idcell`, `register_grid!` | `dggwrite` and `dggread` |
| fast paths | `cellat`, `localindex`, `one_ring`, `shell!`, `cell_area`, `cell_extent`, `cell_geometry`, `ancestor`, `descendants` | speed; the generic implementations already answer every one of them |

Trees need no method of their own: `treeify` builds the system's hierarchy
cursor from `children` and [`descendant_extent`](@ref), and GridInterface's
`subtree(grid, cells)` restricts it to any subset; see
[Trees](architecture.md#Trees).

This page implements the fourteen for a longitude/latitude lattice, runs the
conformance suites over it, exercises the package's high-level API, and then
adds selected optional hooks.

## Define the cell id

Level `l` of the lattice is `8·2^l` columns by `4·2^l` rows of equal-angle
boxes, so a cell is named by its level, row and column. Ordering the ids by
that triple orders the cells west to east, then south to north, then coarse to
fine — the canonical order the interface asks for.

```@example extending
import DiscreteGlobalGrids as DGG
import GeometryOps as GO

struct LonLatCell <: DGG.AbstractCellID
    level::Int
    row::Int
    col::Int
end

ncolumns(l::Integer) = 8 << l
nrows(l::Integer) = 4 << l

DGG.level(c::LonLatCell) = c.level
DGG.rawid(c::LonLatCell) = (c.row - 1) * ncolumns(c.level) + c.col
Base.isless(a::LonLatCell, b::LonLatCell) =
    isless((a.level, a.row, a.col), (b.level, b.row, b.col))

LonLatCell(4, 49, 68)
```

`LonLatCell` is immutable and holds three `Int`s, so `==` and `hash` come from
Julia's defaults and already agree with `isless`.

## Define the system

The lattice is fixed by the level, so the only state the system carries is the
manifold it lies on. A system must say which manifold that is: `best_manifold`
is a required method, and there is no default. The manifold's radius is the
unit of length, so `cell_area` is in the square of it and `cellsize` in it.
Like the shipped systems, `LonLatSystem` stores the manifold in a field whose
constructor default is `Spherical()` as GeometryOpsCore constructs it. These
methods name the manifold and tie an id to an index in the level:

```@example extending
import GeometryOpsCore

struct LonLatSystem <: DGG.AbstractHierarchicalGridSystem
    manifold::GeometryOpsCore.Spherical{Float64}
end
LonLatSystem(; manifold = GeometryOpsCore.Spherical()) = LonLatSystem(manifold)

GeometryOpsCore.best_manifold(sys::LonLatSystem) = sys.manifold

DGG.cellidtypes(::LonLatSystem) = (LonLatCell,)
DGG.levels(::LonLatSystem) = 0:12

DGG.ncells(::LonLatSystem, l::Integer) = ncolumns(l) * nrows(l)

function DGG.cell_id(::LonLatSystem, l::Integer, i::Integer)
    row, col = fldmod1(Int(i), ncolumns(l))
    return LonLatCell(Int(l), row, col)
end

DGG.globalindex(::LonLatSystem, c::LonLatCell) =
    (1 <= c.row <= nrows(c.level) && 1 <= c.col <= ncolumns(c.level)) ?
        DGG.rawid(c) : nothing

DGG.cell_id(LonLatSystem(), 4, 5000)
```

### Draw a cell on the unit sphere

`cell_boundary` returns the cell's ring on the unit sphere and `cell_centroid` a
point inside it. A cell's east and west edges are meridians, which are great
circles, so their endpoints describe them; its north and south edges are
parallels, which are small circles, so each is densified into `PARALLEL_STEPS`
segments.

```@example extending
const TO_SPHERE = GO.UnitSpherical.UnitSphereFromGeographic()
const PARALLEL_STEPS = 8

# (west, east, south, north), in degrees.
function cellbox(c::LonLatCell)
    dlon, dlat = 360 / ncolumns(c.level), 180 / nrows(c.level)
    return (-180 + (c.col - 1) * dlon, -180 + c.col * dlon,
            -90 + (c.row - 1) * dlat, -90 + c.row * dlat)
end

function DGG.cell_boundary(::LonLatSystem, c::LonLatCell)
    w, e, s, n = cellbox(c)
    ring = GO.UnitSpherical.UnitSphericalPoint{Float64}[]
    for k in 0:PARALLEL_STEPS                       # south parallel, west to east
        push!(ring, TO_SPHERE((w + (e - w) * k / PARALLEL_STEPS, s)))
    end
    for k in 0:PARALLEL_STEPS                       # north parallel, east to west
        push!(ring, TO_SPHERE((e - (e - w) * k / PARALLEL_STEPS, n)))
    end
    # A cell touching a pole collapses its polar edge to one point.
    return [p for (i, p) in enumerate(ring) if i == 1 || !(p ≈ ring[i - 1])]
end

function DGG.cell_centroid(::LonLatSystem, c::LonLatCell)
    w, e, s, n = cellbox(c)
    return TO_SPHERE(((w + e) / 2, (s + n) / 2))
end

DGG.cell_centroid(LonLatSystem(), LonLatCell(4, 49, 68))
```

### Link parents to children

Queries descend the hierarchy to a region without materialising the levels above
it, so `parent` and `children` are arithmetic on the id: no lookup table, no
geometry. Both ends of the level range throw an `ArgumentError`, and `children`
comes back ascending.

```@example extending
DGG.rootcells(::LonLatSystem) =
    [LonLatCell(0, r, k) for r in 1:nrows(0) for k in 1:ncolumns(0)]

function Base.parent(::LonLatSystem, c::LonLatCell)
    c.level == 0 && throw(ArgumentError("a root cell has no parent: $c"))
    return LonLatCell(c.level - 1, cld(c.row, 2), cld(c.col, 2))
end

function DGG.children(sys::LonLatSystem, c::LonLatCell)
    c.level == last(DGG.levels(sys)) &&
        throw(ArgumentError("a cell at the deepest level has no children: $c"))
    l = c.level + 1
    return [LonLatCell(l, 2c.row - 1, 2c.col - 1), LonLatCell(l, 2c.row - 1, 2c.col),
            LonLatCell(l, 2c.row,     2c.col - 1), LonLatCell(l, 2c.row,     2c.col)]
end

# The four children tile their parent exactly.
DGG.has_congruent_refinement(::LonLatSystem) = true

DGG.children(LonLatSystem(), LonLatCell(0, 3, 8))
```

## Run the conformance suites

The grid verbs this page implemented are GridInterface's, so GridInterface's
conformance package, `GridInterfaceConformance` (in the GridInterface.jl
repository under `lib/`), checks the grids; the hierarchy laws on top of it are
the generic hierarchy layer's ([`Hierarchy`](@ref "The generic hierarchy layer")), in this repository's
`DiscreteGlobalGridsConformanceTesting` package under `lib/`. Together they check two things.

**That the interface works.** `cell_id` and `localindex` are inverses; every
boundary ring is closed and winds counter-clockwise; every centroid lies inside
its own cell; `parent` and `children` are inverses and throw at both ends of the
hierarchy; every descendant's boundary lies inside every ancestor's extent.

**That what the system declares about itself is true.** `levels` is ascending
and every level's grid names its system and level; `best_manifold(sys)` is
defined, and every level grid and derived grid reports that same manifold; `cap_inflation` is at least 1; a system declaring
[`has_sorted_subtrees`](@ref) answers [`descendant_range`](@ref DiscreteGlobalGrids.descendant_range); a declared
[`maxneighbors`](@ref) is a real ceiling; a declared `winding` matches the order
the boundaries actually run in.

Each law group is gated on the traits the grid declares, and the report names
the verbs the generic fallbacks answered. `test_grid` checks one grid:

```julia
using GridInterfaceConformance
sys = LonLatSystem()
grid = DGG.levelgrid(sys, 4)
test_grid(grid)
```

```@setup extending
sys = LonLatSystem()
grid = DGG.levelgrid(sys, 4)
```

`test_system` (from `DiscreteGlobalGridsConformanceTesting`) checks the hierarchy, one
level grid and a sample multi-level set, at the levels given:

```julia
using DiscreteGlobalGridsConformanceTesting
test_system(sys; levels = (2, 3))
```

Several methods remain unwritten, and the fallback list identifies them:
`cellat`, `ancestor`, `descendants`, `neighbors`, `ring`, and
`descendant_range`. The rest of this page uses generic fallbacks, then adds the
closed-form methods this lattice can answer directly.

`test/fallbacks/generic_fallbacks.jl` in this repository hides a system's fast
paths from dispatch and re-runs the same laws against the generic
implementations underneath them.

## Locate a point, measure a cell, draw the grid

`cellat` is answered by the generic fallback, which descends the hierarchy from
the root cells, and names the cell by its index; `cell_id` turns that into the
typed id:

```@example extending
DGG.cell_id(grid, DGG.cellat(grid, 10.5, 46.5))
```

`cell_area` is answered too, by taking the spherical area of the ring
`cell_boundary` returned, on the manifold `best_manifold(sys)` returns, so the area is in the square of
that manifold's radius unit. Equal-angle cells cover different areas at different
latitudes:

```@example extending
equator = DGG.cellat(grid, 0.0, 0.5)
polar = DGG.cellat(grid, 0.0, 89.5)
DGG.cell_area(grid, equator) / DGG.cell_area(grid, polar)
```

The same ratio over the whole level:

```@example extending
using GeoMakie, GLMakie
using DiscreteGlobalGridsVisualization: dggpoly, dggpoly!
GLMakie.activate!(inline = true)

cells = DGG.CellVector(grid)
areas = [DGG.cell_area(grid, c) / 1e6 for c in cells]   # m² to km²: the metres are the unit of the manifold's radius

fig = Figure(size = (760, 400))
ax = GeoAxis(fig[1, 1]; dest = "+proj=moll", xticklabelsvisible = false,
    title = "LonLatSystem level 4, cell area")
plt = dggpoly!(ax, cells; color = areas, colormap = :viridis,
    strokecolor = ("#ffffff", 0.35), strokewidth = 0.15)
Colorbar(fig[1, 2], plt; label = "km²")
fig
```

`levelfor` picks the level whose cells come nearest a size you name, and
`cellsize` answers the reverse question:

```@example extending
DGG.levelfor(sys, 100_000), round(Int, DGG.cellsize(sys, 4))
```

## Query and regrid on the lattice

`Intersects` selects the cells that meet a region; `Within`, the cells wholly
inside it:

```@example extending
import Extents
alps = Extents.Extent(X = (5.0, 16.0), Y = (44.0, 48.0))
length(DGG.cell_ids(grid, DGG.Intersects(alps))),
    length(DGG.cell_ids(grid, DGG.Within(alps)))
```

`regrid` puts a raster on the lattice with the same call every other page in
these docs uses, and returns a `Raster` whose one spatial dimension is `Cells`:

```@example extending
using Rasters
lon, lat = -179.5:1.0:179.5, -89.5:1.0:89.5
ras = Raster([20 - 0.4abs(y) + 3sind(x) for x in lon, y in lat],
    (X(lon; sampling = Rasters.Intervals(Rasters.Center())),
     Y(lat; sampling = Rasters.Intervals(Rasters.Center()))))
field = DGG.regrid(ras; to = grid)
```

`plan_regrid` is the same work stopped one step short, so the weights can be
reused across many rasters:

```@example extending
DGG.plan_regrid(ras; to = grid)
```

That `Cells` dimension carries the lookup, so the raster answers a lon/lat point
through the same generic `cellat`:

```@example extending
import DimensionalData as DD
field[DGG.Cells(DD.Contains((10.5, 46.5)))]
```

and a region selector:

```@example extending
field[DGG.Cells(DGG.Covering(alps))]
```

```@example extending
fig2 = Figure(size = (760, 400))
ax2 = GeoAxis(fig2[1, 1]; dest = "+proj=moll", xticklabelsvisible = false,
    title = "A one-degree raster, regridded")
plt2 = dggpoly!(ax2, field; color = Float32.(parent(field)),
    colormap = :thermal, strokewidth = 0)
Colorbar(fig2[1, 2], plt2; label = "field")
fig2
```

## Run a stencil, and see the pole

`neighbors` runs a geometric search here, from the generic fallback.
`ring(g, c, k)` is the `k`-th ring alone and `neighbors(g, c, k)` is everything
out to it:

```@example extending
c = DGG.cell_id(grid, DGG.cellat(grid, 10.5, 46.5))
length(DGG.neighbors(grid, c)),
    length(DGG.ring(grid, c, 2)),
    length(DGG.neighbors(grid, c, 2))
```

A stencil runs on that unchanged. `mapneighbors` calls a kernel once per cell
with `f(cell, value, neighbours)` and threads by default:

```@example extending
smoothed = DGG.mapneighbors((c, x, nbs) -> (x + sum(nbs)) / (1 + length(nbs)),
    cells, parent(field))
extrema(parent(field)), extrema(smoothed)
```

Adjacency is `Vertex()` by default: cells that touch at a corner are neighbours.
Every cell of a polar row touches the pole, so each one is a neighbour of every
other cell in that row.

```@example extending
table = DGG.adjacency(grid)
sort(unique(length.(table)))
```

The polar rows have substantially more vertex neighbours because every cell in
the row touches the pole. Vertex adjacency therefore differs from the usual
interior neighbourhood, and every neighbourhood sweep sees that topology:

```@example extending
extrema(DGG.mapneighbors((c, x, nbs) -> length(nbs), cells, parent(field)))
```

A stencil written for this grid therefore needs a special case at the pole,
where a DGGS such as IGeo7 keeps every cell's neighbour count bounded.

## Answer point location in closed form

The lattice inverts analytically: longitude and latitude give the column and row
directly. Writing `cellat` on the level grid replaces the tree descent, and
[`has_analytic_location`](@ref) on the level grid tells the engines that the
closed form exists.

```@example extending
const LonLatGrid = DGG.HierarchicalLevelGrid{LonLatSystem}
const FROM_SPHERE = GO.UnitSpherical.GeographicFromUnitSphere()

function DGG.cellat(g::LonLatGrid, p::DGG.UnitSphericalPoint)
    lon, lat = FROM_SPHERE(p)
    l = DGG.level(g)
    col = clamp(floor(Int, (lon + 180) * ncolumns(l) / 360) + 1, 1, ncolumns(l))
    row = clamp(floor(Int, (lat + 90) * nrows(l) / 180) + 1, 1, nrows(l))
    return DGG.localindex(g, LonLatCell(l, row, col))     # `cellat` answers an index
end

DGG.has_analytic_location(::LonLatGrid) = true

DGG.cell_id(grid, DGG.cellat(grid, 10.5, 46.5))
```

An optional method must return what the generic implementation returns, and the
conformance suite is where that is checked. The `cellat` law group now checks
the direct-location implementation:

```julia
test_grid(grid)
```

## Write and read a DGGS store

A DGGS store holds cell ids as integers a reader walks without the system in
hand, so `dggwrite` asks for four more methods and for a store name. Called
before they exist, it reports which:

```@example extending
using Zarr
try
    DGG.dggwrite(joinpath(mktempdir(), "lonlat.zarr"), DD.DimStack((; field)))
catch err
    showerror(stdout, err)
end
```

The four methods go on the level grid, and each is a one-liner here because
`rawid` is already the level's dense index:

| method | answers |
|---|---|
| `idrank(g, id)` | the zero-based rank of an integer id, total over the integer type |
| `idselect(g, r)` | the id at a rank |
| `isvalidid(g, id)` | whether an integer names a cell of this grid |
| `idcell(g, id)` | the typed id an integer stands for |

```@example extending
DGG.idrank(g::LonLatGrid, id::Integer)  = clamp(Int(id) - 1, 0, DGG.ncells(g))
DGG.idselect(g::LonLatGrid, r::Integer) = Int(r) + 1
DGG.isvalidid(g::LonLatGrid, id::Integer) = 1 <= id <= DGG.ncells(g)
DGG.idcell(g::LonLatGrid, id::Integer)  = DGG.cell_id(g, Int(id))

DGG.register_grid!("lonlat",
    DGG.GridReference("lonlat", LonLatSystem(), :linear, (:linear,)))
nothing # hide
```

With those, the round trip works and the system comes back out of the file:

```@example extending
path = DGG.dggwrite(joinpath(mktempdir(), "lonlat.zarr"), DD.DimStack((; field)))
store = DGG.dggread(path)
DD.lookup(store[:field], DGG.Cells)
```

The store answers the same region selector the in-memory raster did:

```@example extending
store[:field][DGG.Cells(DGG.Covering(alps))]
```

## Fast paths left to write

Four groups are still generic on this system, roughly in order of payoff:

  - **`one_ring`** — lattice arithmetic, replacing the geometric search under
    `neighbors` and `ring` at every radius. [`maxneighbors`](@ref) declares the ceiling that lets the whole
    neighbourhood family use stack-allocated containers; the polar row's large
    neighbourhood is the bound this lattice would have to declare, so a small
    interior-cell bound is out of reach.
  - **[`descendant_range`](@ref DiscreteGlobalGrids.descendant_range) with `has_sorted_subtrees(sys) = true`** — a
    range test for subtree membership, which the halo and grow engines use in
    place of scanning a level. Row-major order scatters a subtree across rows;
    a Morton or Hilbert index would make it contiguous, so this system keeps
    [`has_sorted_subtrees`](@ref) at `false`.
  - **[`descendant_extent`](@ref)** — a tight bound per cell, replacing the inflated
    bounding cap the default computes.
  - **`ancestor` and `descendants`** — arithmetic on the row and column,
    replacing a walk up `parent` or down `children`.

Re-run both suites after each: the skips turn into checks, as `cellat` did.

## Further contracts

The [Grid extension reference](internals/grid-contracts.md) collects traits,
coordinate helpers, and tree hooks. [Collection and traversal contracts](internals/collection-contracts.md)
records compressed-storage costs and subtree bounds. [System capabilities and
traversal costs](internals/system-capabilities.md) describes shipped optimizations
and their limits. These contracts supplement the user-facing API reference.
