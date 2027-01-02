# test/fallbacks/runtests.jl — the generic substrate (src/fallbacks/)
#
# Three self-contained mocks, chosen so that every path through the substrate
# is reachable without a real grid system:
#
#   * `SortedMock` — an equirectangular quadtree with `has_sorted_subtrees`,
#     so the cursor descends in WINDOW mode and `descendant_range` is live.
#     Children are geometrically nested in their parents, which makes the
#     covering law easy to assert against.
#   * `UnsortedMock` — the same geometry with the trait off and no
#     `descendant_range` method at all, so the cursor must take SELECTION
#     mode. Every traversal answer must match `SortedMock`'s exactly; that
#     equality verifies both cursor modes.
#   * `OctantGrid` — eight spherical triangles, no system at all: the
#     standalone-grid path (GridInterface's tree and neighbours) with
#     areas that are known in closed form (pi/2 steradians each).
#
# The mocks cover a band of the sphere (latitude -45..45), not the whole of it,
# because partial coverage is a first-class property of the base interface and
# `cellat` outside the coverage has to answer `nothing` rather than guess.

module TestFallbacks

using Test
using DiscreteGlobalGrids
import DiscreteGlobalGrids as DGG
# Internal since the export was dropped; the fallback is what this file tests.
using DiscreteGlobalGrids: cell_geometry
const FB = DGG.Fallbacks
const EN = DGG.Engine
import GeometryOps as GO
import GeometryOpsCore as GOCore
import GeoInterface as GI
import Extents
import ConservativeRegridding
import GridInterface
import GeometryOps: SpatialTreeInterface as STI

const US = GO.UnitSpherical
const P = GO.UnitSphericalPoint

# The eager references: `border`/`interior` over a rooted subtree, collected.
eager_border(sys, c, l; kw...) =
    collect(border(descendant_grid(sys, c, l); cells = true, kw...))
eager_interior(sys, c, l; kw...) =
    collect(interior(descendant_grid(sys, c, l); cells = true, kw...))

# ===========================================================================
# Mock hierarchical system: an equirectangular quadtree
#
# Level 0 is 4 longitude sectors x 2 latitude bands (8 roots) covering
# latitude -45..45; each cell splits into 2x2, with child `4id + k` taking the
# `(k & 1, k >> 1)` half in (lon, lat). Ids are `LevelCell(level, id)` with a
# 0-based dense index, so an index in a level grid is `id + 1`.
# ===========================================================================

struct SortedMock <: AbstractHierarchicalGridSystem end
struct UnsortedMock <: AbstractHierarchicalGridSystem end

# The same hierarchy again, with one geometric difference: every cell's box is
# grown by `0.01 * (level + 1)` degrees, so a child sticks out past its parent's
# edge by 0.01 degrees. That is the aperture-7 pathology in miniature — children
# are NOT contained in their parents — and it is what makes `descendant_extent` (which
# still covers, with room to spare: see the covering-law testset) the only sound
# thing to prune a subtree with.
struct OverhangMock <: AbstractHierarchicalGridSystem end

const MockSystem = Union{SortedMock,UnsortedMock,OverhangMock}

# A system defines its manifold. The mocks' closed-form areas are solid angles,
# so they lie on the unit sphere.
GOCore.best_manifold(::MockSystem) = GO.Spherical(; radius=1.0)

const ROOTS = 8
const RADIX = 4
const MAXLEVEL = 6

mock_ncells(l::Int) = ROOTS * RADIX^l

DGG.cellidtypes(::MockSystem) = (LevelCell,)
DGG.levels(::MockSystem) = 0:MAXLEVEL
DGG.maxneighbors(::MockSystem, ::Connectivity) = 8
DGG.has_sorted_subtrees(::SortedMock) = true
DGG.has_sorted_subtrees(::OverhangMock) = true

# The mocks write the five level-grid primitives and take the default level grid.
const MockGrid{S<:MockSystem} = HierarchicalLevelGrid{S}
# Every mock cell is a geodesic quadrilateral at most 90 x 45 degrees: convex, as
# the real systems declare their shapes. Undeclared, ConservativeRegridding
# would clip it with the general clipper.
GridInterface.cellshape(::MockGrid) = GridInterface.ConvexCells()

DGG.ncells(::MockSystem, l::Integer) = mock_ncells(Int(l))
DGG.cell_id(::MockSystem, l::Integer, i::Int) = LevelCell(l, i - 1)
DGG.globalindex(::MockSystem, c::LevelCell) =
    0 <= rawid(c) < mock_ncells(level(c)) ? Int(rawid(c)) + 1 : nothing

DGG.rootcells(::MockSystem) = [LevelCell(0, i) for i in 0:(ROOTS-1)]

function Base.parent(::MockSystem, c::LevelCell)
    level(c) > 0 || throw(ArgumentError("the root cell $c has no parent"))
    return LevelCell(level(c) - 1, rawid(c) ÷ RADIX)
end

function DGG.children(::MockSystem, c::LevelCell)
    level(c) < MAXLEVEL || throw(ArgumentError("$c is at maxlevel"))
    return [LevelCell(level(c) + 1, rawid(c) * RADIX + k) for k in 0:(RADIX-1)]
end

# `descendant_range` returns one-based indices, not raw ids.
function DGG.descendant_range(::Union{SortedMock,OverhangMock}, c::LevelCell, l::Integer)
    Int(l) >= level(c) || throw(ArgumentError("level $l is above the cell's own"))
    span = RADIX^(Int(l) - level(c))
    lo = Int(rawid(c)) * span
    return (lo+1):(lo+span)
end

# A second naming scheme, wired onto `UnsortedMock` ALONE so that `SortedMock`
# stays the single-scheme mock the assertions above it are written against.
# `MockPairCell` names a cell by (root, offset within that root's subtree)
# rather than by a dense id — and, crucially for the `_canonical` regression
# tests, its converter REJECTS an offset that names no cell. A system converter
# is allowed to throw for a value that is simply not a cell; `localindex`/
# `globalindex` are not allowed to let that throw escape.
struct MockPairCell <: AbstractCellID
    level::Int
    root::Int
    within::Int
end
DGG.level(c::MockPairCell) = c.level
DGG.rawid(c::MockPairCell) = c.root * RADIX^c.level + c.within
Base.isless(a::MockPairCell, b::MockPairCell) = isless(rawid(a), rawid(b))

DGG.cellidtypes(::UnsortedMock) = (LevelCell, MockPairCell)

function DGG.convertid(::Type{LevelCell}, ::UnsortedMock, c::MockPairCell)
    span = RADIX^c.level
    0 <= c.root < ROOTS ||
        throw(ArgumentError("root $(c.root) is outside 0:$(ROOTS - 1)"))
    0 <= c.within < span ||
        throw(ArgumentError("offset $(c.within) is outside 0:$(span - 1)"))
    return LevelCell(c.level, c.root * span + c.within)
end

function DGG.convertid(::Type{MockPairCell}, ::UnsortedMock, c::LevelCell)
    root, within = divrem(Int(rawid(c)), RADIX^level(c))
    return MockPairCell(level(c), root, within)
end

"Longitude/latitude box (degrees) of a mock cell."
function mock_box(c::LevelCell)
    l = level(c)
    span = RADIX^l
    root, within = divrem(Int(rawid(c)), span)
    x = 0
    y = 0
    for bit in 0:(l-1)
        x |= ((within >> (2bit)) & 1) << bit
        y |= ((within >> (2bit + 1)) & 1) << bit
    end
    w = 90.0 / (1 << l)
    h = 45.0 / (1 << l)
    lon = -180.0 + 90.0 * (root % 4) + x * w
    lat = -45.0 + 45.0 * (root ÷ 4) + y * h
    return (lon, lat, lon + w, lat + h)
end

sph(lon, lat) = P(cosd(lat) * cosd(lon), cosd(lat) * sind(lon), sind(lat))

function DGG.cell_boundary(::MockSystem, c::LevelCell)
    lon0, lat0, lon1, lat1 = mock_box(c)
    return [sph(lon0, lat0), sph(lon1, lat0), sph(lon1, lat1), sph(lon0, lat1)]
end

function DGG.cell_centroid(::MockSystem, c::LevelCell)
    lon0, lat0, lon1, lat1 = mock_box(c)
    return sph((lon0 + lon1) / 2, (lat0 + lat1) / 2)
end

# Every cell's box grows by `OVERHANG_STEP * (level + 1)` degrees, so a child's
# outer edge lands `OVERHANG_STEP` degrees beyond its parent's: the children are
# strictly not contained in the parent, and a target sitting in that sliver
# meets the child while missing the parent entirely.
#
# The growth is tiny next to the default `descendant_extent`'s 1.2x cap inflation
# (checked in the covering-law testset), so the extents still cover — which is
# exactly the situation the substrate has to survive.
const OVERHANG_STEP = 0.01

overhang_pad(l::Int) = OVERHANG_STEP * (l + 1)

function DGG.cell_boundary(::OverhangMock, c::LevelCell)
    lon0, lat0, lon1, lat1 = mock_box(c)
    pad = overhang_pad(level(c))
    lon0 -= pad; lat0 -= pad; lon1 += pad; lat1 += pad
    return [sph(lon0, lat0), sph(lon1, lat0), sph(lon1, lat1), sph(lon0, lat1)]
end

const SORTED = SortedMock()
const UNSORTED = UnsortedMock()
const OVERHANG = OverhangMock()

# ===========================================================================
# Mock standalone grid: the eight octants of the sphere
# ===========================================================================

const AXES = (P(1.0, 0.0, 0.0), P(0.0, 1.0, 0.0), P(0.0, 0.0, 1.0))

struct OctantCell <: AbstractCellID
    code::Int          # 0:7, bits = (sign x, sign y, sign z), 0 = positive
end
DGG.level(c::OctantCell) = 0
DGG.rawid(c::OctantCell) = c.code
Base.isless(a::OctantCell, b::OctantCell) = isless(a.code, b.code)

# A GridInterface grid that is no type of this package: it answers by index.
struct OctantGrid end
GridInterface.isgrid(::OctantGrid) = true
GridInterface.cellshape(::OctantGrid) = GridInterface.ConvexCells()
# The mocks' closed-form areas are solid angles, so they lie on the unit sphere.
GOCore.best_manifold(::OctantGrid) = GO.Spherical(; radius=1.0)

DGG.ncells(::OctantGrid) = 8
DGG.cell_id(::OctantGrid, i::Int) = (1 <= i <= 8 || throw(BoundsError(OctantGrid(), i));
OctantCell(i - 1))
DGG.localindex(::OctantGrid, c::OctantCell) = c.code + 1

octant_signs(c::OctantCell) = ((c.code & 1) == 0 ? 1.0 : -1.0,
    (c.code & 2) == 0 ? 1.0 : -1.0,
    (c.code & 4) == 0 ? 1.0 : -1.0)

function DGG.cell_boundary(::OctantGrid, i::Integer)
    sx, sy, sz = octant_signs(OctantCell(i - 1))
    v = [P(sx, 0.0, 0.0), P(0.0, sy, 0.0), P(0.0, 0.0, sz)]
    # Counter-clockwise seen from outside: flip when the signs multiply to -1.
    return sx * sy * sz > 0 ? v : reverse(v)
end

function DGG.cell_centroid(::OctantGrid, i::Integer)
    sx, sy, sz = octant_signs(OctantCell(i - 1))
    return P(sx, sy, sz) / sqrt(3)
end

# The collection whose `neighbors` and `ring` take a typed id.
byid(grid) = grid
byid(grid::OctantGrid) = CellVector(grid)

# ===========================================================================
# A two-cell standalone grid for the degenerate lon/lat extent branches
# ===========================================================================

struct ExtentCell <: AbstractCellID
    i::Int
end
DGG.level(c::ExtentCell) = 0
DGG.rawid(c::ExtentCell) = c.i
Base.isless(a::ExtentCell, b::ExtentCell) = isless(a.i, b.i)

struct ExtentGrid end
GridInterface.isgrid(::ExtentGrid) = true
GridInterface.cellshape(::ExtentGrid) = GridInterface.SimpleCells()
DGG.ncells(::ExtentGrid) = 2
DGG.cell_id(::ExtentGrid, i::Int) = ExtentCell(i)

function DGG.cell_boundary(::ExtentGrid, i::Integer)
    if i == 1                    # a polar cap: a ring at 60N, pole enclosed
        return [sph(lon, 60.0) for lon in 0.0:30.0:330.0]
    end                            # a box straddling the antimeridian
    return [sph(170.0, 10.0), sph(-170.0, 10.0), sph(-170.0, 20.0), sph(170.0, 20.0)]
end

DGG.cell_centroid(::ExtentGrid, i::Integer) =
    i == 1 ? sph(0.0, 90.0) : sph(180.0, 15.0)

# ===========================================================================
# Helpers
# ===========================================================================

all_cells(grid) = [cell_id(grid, i) for i in 1:ncells(grid)]

lonlat_ring(points) = GI.Polygon([GI.LinearRing([points..., points[1]])])

"""
Every cell of `grid` whose polygon relates to `geom` under `predicate` — the
oracle the tree descent is checked against, with no pruning and no sandwich.

`predicate` is the `pred_*` **constructor**, not an instance: GeometryOps'
predicates are mutable accumulators, so reusing one across cells silently
corrupts every answer after the first.
"""
function brute_force(grid, geom, predicate=GO.pred_intersects)
    prepared = GO.prepare(GO.RelateNG(; manifold=GO.Spherical()), geom)
    return [c for c in all_cells(grid)
            if GO.relate_predicate(prepared, predicate(), cell_geometry(grid, c))]
end

"Walk every node of a spatial tree, applying `f(node)`."
function walk(f, node)
    f(node)
    STI.isleaf(node) && return nothing
    for child in STI.getchild(node)
        walk(f, child)
    end
    return nothing
end

leaf_indices(tree) = STI.query(tree, _ -> true)

"`q`'s offset from `p`, projected into the tangent plane at `p`."
function tangent_offset(p, q)
    u = (q[1] - p[1], q[2] - p[2], q[3] - p[3])
    r = u[1] * p[1] + u[2] * p[2] + u[3] * p[3]
    return (u[1] - r * p[1], u[2] - r * p[2], u[3] - r * p[3])
end

"""
The signed volume `dot(cross(a, b), p)` of the tangent-plane offsets `a`, `b` of
`qa` and `qb` about `p`. Positive exactly when the step from `qa` to `qb` is
counter-clockwise **seen from outside** the sphere, which is the winding
[`neighbors`](@ref) promises. Built from the offsets directly rather than from
any azimuth, so it is an independent check on the implementation.
"""
function turn_sign(p, qa, qb)
    a = tangent_offset(p, qa)
    b = tangent_offset(p, qb)
    c = (a[2] * b[3] - a[3] * b[2],
        a[3] * b[1] - a[1] * b[3],
        a[1] * b[2] - a[2] * b[1])
    return c[1] * p[1] + c[2] * p[2] + c[3] * p[3]
end

"""
The counter-clockwise-seen-from-outside angle in `[0, 2pi)` from `qa` to `qb`
about `p`. Same independence as [`turn_sign`](@ref): no tangent basis, just the
dot and signed cross products of the two offsets.
"""
function ccw_angle(p, qa, qb)
    a = tangent_offset(p, qa)
    b = tangent_offset(p, qb)
    c = (a[2] * b[3] - a[3] * b[2],
        a[3] * b[1] - a[1] * b[3],
        a[1] * b[2] - a[2] * b[1])
    sine = c[1] * p[1] + c[2] * p[2] + c[3] * p[3]
    cosine = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
    return mod(atan(sine, cosine), 2 * Float64(pi))
end

# ===========================================================================

@testset "geometry generics" begin
    grid = levelgrid(SORTED, 2)
    c = cell_id(grid, 17)

    ring = cell_boundary(grid, c)
    @test length(ring) == 4
    @test all(p -> isapprox(sum(abs2, p), 1.0; atol=1e-12), ring)

    poly = cell_geometry(grid, c)
    @test GI.trait(poly) isa GI.PolygonTrait
    closed = collect(GI.getpoint(GI.getexterior(poly)))
    @test length(closed) == 5
    @test closed[1] == closed[end]
    @test closed[1:4] == ring

    # The index form is the id form at `cell_id(grid, i)`.
    @test collect(GI.getpoint(GI.getexterior(cell_geometry(grid, 17)))) == closed
    @test ncells === GridInterface.ncells

    # Areas: an octant is exactly pi/2 steradians, and eight of them are the
    # sphere. This is the closed-form check on the spherical area path.
    octants = OctantGrid()
    for c in all_cells(octants)
        @test cell_area(octants, c) ≈ pi / 2 rtol = 1e-12
    end
    @test sum(cell_area(octants, c) for c in all_cells(octants)) ≈ 4pi rtol = 1e-12

    # The mock covers the band |lat| <= 45, whose exact area is
    # 2*pi*(sin 45 - sin -45). Its cells' top and bottom edges are great-circle
    # arcs rather than parallels, and a long arc bulges further poleward than
    # the two short arcs that replace it one level down — so a level's total
    # area decreases monotonically towards the band as the level refines, and
    # is never below it. That is the closed-form check on `cell_area` for
    # cells this package's own geometry produces.
    total(l) = sum(cell_area(levelgrid(SORTED, l), c)
                   for c in all_cells(levelgrid(SORTED, l)))
    band = 2pi * 2 * sind(45)
    @test total(0) > total(2) > total(4) > band
    @test total(4) ≈ band rtol = 1e-2
    @test all(c -> 0 < cell_area(grid, c) < 4pi, all_cells(grid))
end

# The private lon/lat box (GridInterface's `cell_extent` is a cap).
@testset "lon/lat extent" begin
    lonlat_extent = DGG.Fallbacks._lonlat_extent
    grid = levelgrid(SORTED, 0)
    # Root cell 0 is lon -180..-90, lat -45..0. Its top edge is a great-circle
    # arc between two points at lat 0, which is the equator, so no bulge; the
    # bottom edge bulges *south*, past -45.
    ext = lonlat_extent(grid, cell_id(grid, 1))
    @test ext.X == (-180.0, -90.0)
    @test ext.Y[2] ≈ 0.0 atol = 1e-12
    @test ext.Y[1] < -45.0          # the great-circle bottom edge dips below

    # Northern band: the top edge bulges north past 45.
    north = lonlat_extent(grid, cell_id(grid, 5))
    @test north.Y[2] > 45.0
    @test north.Y[1] ≈ 0.0 atol = 1e-12

    degenerate = ExtentGrid()
    polar = lonlat_extent(degenerate, cell_id(degenerate, 1))
    @test polar.X == (-180.0, 180.0)     # a pole has no longitude
    @test polar.Y[2] == 90.0
    @test polar.Y[1] ≈ 60.0 rtol = 1e-6

    dateline = lonlat_extent(degenerate, cell_id(degenerate, 2))
    @test dateline.X == (-180.0, 180.0)  # antimeridian crossing is conservative
    @test dateline.Y[1] ≈ 10.0 rtol = 1e-3
    @test dateline.Y[2] > 20.0           # great-circle bulge again
end

@testset "a grid's BoundsError names its valid indices" begin
    grid = levelgrid(SORTED, 3)
    n = ncells(grid)
    message = try
        cell_id(grid, n + 1)
    catch err
        sprint(showerror, err)
    end
    # The regression: `summary` falls back to the grid's parameterised type and
    # the range the index had to be in never appears.
    @test occursin("1:$n", message)
    @test occursin("level-3", message)
end

@testset "identity generics" begin
    grid = levelgrid(SORTED, 3)
    @test cellidtypes(grid) == (LevelCell,)
    @test cellidtypes(SORTED) == (LevelCell,)
    @test cell_id(grid, 5, LevelCell) === cell_id(grid, 5)
    @test_throws ArgumentError convertid(OctantCell, SORTED, cell_id(grid, 1))

    # Bijection over the whole level.
    for i in (1, 2, 100, ncells(grid))
        @test globalindex(grid, cell_id(grid, i)) == i
    end
    # A cell from another level is simply not in this grid.
    @test globalindex(grid, LevelCell(2, 0)) === nothing

    # The generic linear-scan `globalindex` on a grid with no override.
    octants = OctantGrid()
    @test cellidtypes(octants) == (OctantCell,)
    for i in 1:8
        @test globalindex(octants, cell_id(octants, i)) == i
    end

    # ancestor / descendants
    c = LevelCell(3, 100)
    @test ancestor(SORTED, c, 3) === c
    @test ancestor(SORTED, c, 2) === parent(SORTED, c)
    @test ancestor(SORTED, c, 0) === LevelCell(0, 100 ÷ 64)
    @test_throws ArgumentError ancestor(SORTED, c, 4)

    @test descendants(SORTED, LevelCell(0, 3), 0) == [LevelCell(0, 3)]
    @test descendants(SORTED, LevelCell(0, 3), 2) ==
          [LevelCell(2, i) for i in 48:63]
    # The unsorted mock has no `descendant_range`, so this is the
    # children-expansion path — and it must agree.
    @test descendants(UNSORTED, LevelCell(0, 3), 2) ==
          descendants(SORTED, LevelCell(0, 3), 2)
    @test_throws ArgumentError descendants(SORTED, LevelCell(2, 0), 1)

    # `descendant_range` is a MethodError for a system without the trait — the
    # trait and the method are declared together or not at all.
    @test_throws MethodError descendant_range(UNSORTED, LevelCell(0, 0), 2)
end

@testset "index resolution: `nothing`, never a throw" begin
    # `localindex`/`globalindex` return `nothing` for unsupported ids even when
    # the underlying `convertid` call throws an `ArgumentError`.

    # --- (a) a FOREIGN id type ------------------------------------------------
    # Taken at the grid's OWN level, so the level guard is not what saves it:
    # `OctantCell` is level 0, and this is the level-0 grid.
    roots = levelgrid(SORTED, 0)
    @test level(OctantCell(3)) == level(roots) == 0
    @test !(OctantCell in cellidtypes(SORTED))
    @test globalindex(roots, OctantCell(3)) === nothing
    # ... and on a PartialGrid, which binary-searches but routes through the
    # same `_canonical`.
    part0 = PartialGrid(SORTED, 0, [LevelCell(0, i) for i in (1, 3, 5)])
    @test localindex(part0, OctantCell(3)) === nothing
    # ... and on a standalone grid, which has no system to ask at all.
    @test globalindex(OctantGrid(), LevelCell(0, 1)) === nothing

    # --- (b) an OUT-OF-RANGE id in a scheme the system DOES support ------------
    # `UnsortedMock` names cells two ways, and the second scheme's converter
    # rejects an offset that is not a cell. That rejection is correct; letting
    # it out of `localindex`/`globalindex` is not.
    @test cellidtypes(UNSORTED) == (LevelCell, MockPairCell)
    @test first(cellidtypes(UNSORTED)) === LevelCell
    @test convertid(LevelCell, UNSORTED, MockPairCell(2, 0, 3)) === LevelCell(2, 3)
    @test convertid(MockPairCell, UNSORTED, LevelCell(2, 40)) === MockPairCell(2, 2, 8)

    ids = [LevelCell(2, i) for i in (3, 5, 8, 40, 41, 100)]
    partial = PartialGrid(UNSORTED, 2, ids)
    @test localindex(partial, MockPairCell(2, 0, 3)) == 1
    @test localindex(partial, MockPairCell(2, 0, 5)) == 2
    @test localindex(partial, MockPairCell(2, 2, 8)) == 4      # 2*16 + 8 = 40
    # In range, correctly converted, simply not one of this grid's cells.
    @test localindex(partial, MockPairCell(2, 0, 4)) === nothing

    # The regression, both halves: the converter throws, `localindex`/`globalindex` do not.
    @test_throws ArgumentError convertid(LevelCell, UNSORTED, MockPairCell(2, 0, 99))
    @test_throws ArgumentError convertid(LevelCell, UNSORTED, MockPairCell(2, 99, 0))
    @test localindex(partial, MockPairCell(2, 0, 99)) === nothing
    @test localindex(partial, MockPairCell(2, 99, 0)) === nothing
    # ... on the complete level grid too, through the generic linear scan.
    @test globalindex(levelgrid(UNSORTED, 2), MockPairCell(2, 0, 5)) == 6
    @test globalindex(levelgrid(UNSORTED, 2), MockPairCell(2, 0, 99)) === nothing

    # --- and `convertid` itself still throws ------------------------------------
    # The fix belongs at the `localindex`/`globalindex` boundary; pushing it down
    # into `convertid` would turn "I cannot name this" into a silent `nothing`.
    @test_throws ArgumentError convertid(OctantCell, UNSORTED, LevelCell(2, 0))
    @test_throws ArgumentError convertid(LevelCell, UNSORTED, OctantCell(1))
end

@testset "default descendant_extent and the covering law" begin
    for l in 0:2, i in 1:mock_ncells(l)
        c = LevelCell(l, i - 1)
        extent = descendant_extent(SORTED, c)
        @test extent isa US.SphericalCap
        # Every descendant's every vertex, two levels down.
        for deeper in l:min(l + 2, MAXLEVEL)
            grid = levelgrid(SORTED, deeper)
            for d in descendants(SORTED, c, deeper)
                @test all(p -> US._contains(extent, p), cell_boundary(grid, d))
            end
        end
    end
    # The default is the cell's own cap inflated by `cap_inflation`, so it is
    # strictly bigger than the tight cap the cursor uses for leaves.
    grid = levelgrid(SORTED, 2)
    c = cell_id(grid, 7)
    @test descendant_extent(SORTED, c).radius > DGG.cell_extent(grid, c).radius
end

@testset "cursor: window mode" begin
    grid = levelgrid(SORTED, 3)
    tree = treeify(grid)
    @test tree isa DGG.Hierarchy.HierarchyCursor
    @test STI.isspatialtree(typeof(tree))
    @test STI.node_extent_is_expensive(typeof(tree))
    @test STI.split_weight(tree) == ncells(grid)
    @test GOCore.best_manifold(tree) == GO.Spherical(; radius=1.0)

    # The tree's leaves are exactly the grid's indices, once each.
    @test leaf_indices(tree) == collect(1:ncells(grid))

    # Constant type below the root, and windows that partition their parent.
    cells1 = first(STI.getchild(tree))
    nodes = 0
    walk(tree) do node
        nodes += 1
        node.level < 0 || @test typeof(node) === typeof(cells1)
        STI.isleaf(node) && return
        window = EN.node_indices(node)
        covered = Int[]
        for child in STI.getchild(node)
            append!(covered, EN.node_indices(child))
        end
        @test sort(covered) == collect(window)
        @test STI.nchild(node) == length(collect(STI.getchild(node)))
    end
    @test nodes > ncells(grid)   # internal nodes exist

    # Node extents cover every leaf under the node — the property the whole
    # traversal rests on.
    walk(tree) do node
        extent = STI.node_extent(node)
        for i in EN.node_indices(node)
            for p in cell_boundary(grid, cell_id(grid, i))
                @test US._contains(extent, p)
            end
        end
    end

    # Leaf entries are (index, tight cap) pairs.
    leaf = tree
    while !STI.isleaf(leaf)
        leaf = first(STI.getchild(leaf))
    end
    entries = STI.child_indices_extents(leaf)
    @test length(entries) == 1
    index, cap = only(entries)
    @test index == first(EN.node_indices(leaf))
    @test cap == DGG.cell_extent(grid, cell_id(grid, index))
    @test_throws ArgumentError STI.child_indices_extents(tree)

    # The frontier's work estimate is the node's own leaf window.
    @test STI.split_weight(tree) == ncells(grid)
    @test STI.split_weight(leaf) == 1
end

@testset "cursor: selection mode" begin
    sorted = treeify(levelgrid(SORTED, 2))
    unsorted = treeify(levelgrid(UNSORTED, 2))
    @test sorted isa DGG.Hierarchy.HierarchyCursor
    @test unsorted isa DGG.Hierarchy.SelectionCursor
    # Without `descendant_range` the cursor has to carry an explicit selection,
    # and at the root that selection is the whole grid, in index order.
    @test unsorted.sel == collect(1:ncells(levelgrid(UNSORTED, 2)))

    # The two modes must agree on everything a traversal can observe.
    @test leaf_indices(unsorted) == leaf_indices(sorted)
    walk(unsorted) do node
        @test typeof(node) === typeof(unsorted)
    end

    # Same node set, same windows, level by level.
    function levels_of(tree)
        out = Dict{Int,Vector{Vector{Int}}}()
        walk(tree) do node
            push!(get!(out, node.level, Vector{Int}[]), sort(collect(EN.node_indices(node))))
        end
        return Dict(k => sort(v) for (k, v) in out)
    end
    @test levels_of(unsorted) == levels_of(sorted)

    # The two modes must also agree on the answers a caller actually sees, not
    # only on the shape of the tree they descend. Both grids are the same
    # geometry, so every id must match exactly.
    gs = levelgrid(SORTED, 2)
    gu = levelgrid(UNSORTED, 2)
    for i in 1:ncells(gs)
        c = cell_id(gs, i)
        @test neighbors(gu, c) == neighbors(gs, c)
        @test neighbors(gu, c; connectivity=Edge()) ==
              neighbors(gs, c; connectivity=Edge())
    end
    # `cellat` answers an index; the two mocks are compared by the cell it names.
    idat(g, lon, lat) = (i = cellat(g, lon, lat); i === nothing ? nothing : cell_id(g, i))
    for lon in -175.0:12.5:175.0, lat in -44.0:8.0:44.0
        @test idat(gu, lon, lat) === idat(gs, lon, lat)
    end
    # ... including where the answer is "no cell here".
    @test cellat(gu, 0.0, 70.0) === cellat(gs, 0.0, 70.0) === nothing
end

@testset "PartialGrid" begin
    ids = [LevelCell(2, i) for i in (3, 5, 8, 40, 41, 100)]
    grid = PartialGrid(SORTED, 2, ids)

    @test GridInterface.isgrid(grid)
    @test ncells(grid) == 6
    @test system(grid) === SORTED
    @test level(grid) == 2
    @test cell_id(grid, 3) === LevelCell(2, 8)
    @test localindex(grid, LevelCell(2, 8)) == 3
    @test localindex(grid, LevelCell(2, 9)) === nothing
    @test localindex(grid, LevelCell(3, 8)) === nothing
    @test cell_boundary(grid, ids[1]) == cell_boundary(levelgrid(SORTED, 2), ids[1])
    @test cell_centroid(grid, ids[1]) == cell_centroid(levelgrid(SORTED, 2), ids[1])
    @test occursin("PartialGrid", sprint(show, grid))

    # A grid of ids searches as the indices it stands for do.
    indices = GridInterface.parentindices(grid)
    plain = collect(indices)
    @test plain == [localindex(levelgrid(SORTED, 2), c) for c in ids]
    for i in -1:ncells(levelgrid(SORTED, 2))+1, r in (1:6, 2:4, 3:2)
        @test searchsortedfirst(indices, i) == searchsortedfirst(plain, i)
        @test searchsortedlast(indices, i) == searchsortedlast(plain, i)
        args = (first(r), last(r), Base.Order.Forward)
        @test searchsortedfirst(indices, i, args...) == searchsortedfirst(plain, i, args...)
        @test searchsortedlast(indices, i, args...) == searchsortedlast(plain, i, args...)
    end
    @test_throws BoundsError cell_id(grid, 0)
    @test_throws BoundsError cell_id(grid, 7)

    # A cell the region does not hold has no index in it, local or global, by any
    # of the region's types.
    for region in (grid, CellVector(grid), PartialGrid(CellVector(grid)))
        @test globalindex(region, LevelCell(2, 8)) == plain[3]
        @test globalindex(region, LevelCell(2, 9)) === nothing
        @test globalindex(region, LevelCell(3, 8)) === nothing
    end

    # --- validation --------------------------------------------------------
    @test_throws ArgumentError PartialGrid(SORTED, 2, [LevelCell(2, 5), LevelCell(2, 3)])
    @test_throws ArgumentError PartialGrid(SORTED, 2, [LevelCell(2, 5), LevelCell(2, 5)])
    @test_throws ArgumentError PartialGrid(SORTED, 2, [OctantCell(1)])
    @test_throws ArgumentError PartialGrid(SORTED, 2, [LevelCell(3, 5)])
    @test_throws ArgumentError PartialGrid(SORTED, 9, ids)
    # An end id the level does not hold is refused at once, one in between when its
    # index is read.
    @test_throws ArgumentError PartialGrid(SORTED, 2, [LevelCell(2, 3), LevelCell(2, 10^6)])
    igeo7, Z7 = DGG.IGeo7System(), DGG.IGeo7.Z7Cell
    # Digit 2 is deleted below the pentagon of base cell 0.
    deleted = Z7(2 * DGG.rawid(Z7("0001")) - DGG.rawid(Z7("0000")))
    @test localindex(levelgrid(igeo7, 2), deleted) === nothing
    between = PartialGrid(igeo7, 2, [Z7("0001"), deleted, Z7("0003")])
    @test localindex(between, Z7("0003")) == 3
    @test_throws ArgumentError collect(GridInterface.parentindices(between))
    # ... and root membership, which is what keeps a chunk's descent windowed.
    @test_throws ArgumentError PartialGrid(SORTED, 2, ids; root=LevelCell(0, 0))
    @test PartialGrid(SORTED, 2, [LevelCell(2, i) for i in 0:3];
        root=LevelCell(0, 0)) isa PartialGrid
    @test_throws ArgumentError PartialGrid(SORTED, 1, ids; root=LevelCell(2, 0))

    # --- the subtree constructor: lazy where the system allows it ----------
    sub = descendant_grid(SORTED, LevelCell(1, 5), 4)
    @test ncells(sub) == RADIX^3
    @test GridInterface.parentindices(sub) isa UnitRange{Int}
    @test cell_ids(sub) == descendants(SORTED, LevelCell(1, 5), 4)
    @test cell_id(sub, 1) === LevelCell(4, 5 * 64)

    materialised = descendant_grid(UNSORTED, LevelCell(1, 5), 4)
    @test GridInterface.parentindices(materialised) ==
          [localindex(levelgrid(UNSORTED, 4), c) for c in cell_ids(materialised)]
    @test cell_ids(materialised) == cell_ids(sub)

    # GridInterface's own subsets and chunks of a level grid are this type.
    complete = levelgrid(SORTED, 4)
    @test GridInterface.subset(complete, [3, 9]) isa PartialGrid
    chunk = first(GridInterface.chunks(complete, 1))
    @test chunk isa PartialGrid
    @test chunk.root === LevelCell(1, 0)
    @test collect(halo(chunk)) == collect(halo(descendant_grid(SORTED, LevelCell(1, 0), 4)))

    # The subtree level cannot be above the root's own.
    @test_throws ArgumentError descendant_grid(SORTED, LevelCell(2, 5), 1)
end

@testset "cursor over a PartialGrid" begin
    # A sparse selection: six cells scattered over a level-4 grid.
    ids = [LevelCell(4, i) for i in (0, 1, 2, 300, 1000, 2047)]
    grid = PartialGrid(SORTED, 4, ids)
    tree = treeify(grid)
    @test tree isa DGG.Hierarchy.HierarchyCursor
    @test STI.split_weight(tree) == 6
    @test leaf_indices(tree) == collect(1:6)

    # Every node's window is a slice of the id vector, and children partition it.
    walk(tree) do node
        STI.isleaf(node) && return
        covered = Int[]
        for child in STI.getchild(node)
            append!(covered, EN.node_indices(child))
        end
        @test sort(covered) == collect(EN.node_indices(node))
    end

    # An internal node carries the system's own `descendant_extent`, however sparse
    # its window: the cursor adds no tightening.
    walk(tree) do node
        STI.isleaf(node) && return
        node.level < 0 && return
        @test STI.node_extent(node) == descendant_extent(SORTED, node.id)
    end

    # ... and every node covers what it claims to.
    walk(tree) do node
        extent = STI.node_extent(node)
        for i in EN.node_indices(node)
            for p in cell_boundary(grid, cell_id(grid, i))
                @test US._contains(extent, p)
            end
        end
    end

    # A rooted chunk starts descent at its own root, not at the sphere.
    chunk = descendant_grid(SORTED, LevelCell(1, 5), 4)
    rooted = treeify(chunk)
    @test rooted.level == 1
    @test rooted.id === LevelCell(1, 5)
    @test rooted.shift != DGG.Hierarchy.NOSHIFT   # every descendant is stored
    @test leaf_indices(rooted) == collect(1:ncells(chunk))
    walk(rooted) do node
        @test node.shift == rooted.shift
    end

    # Bucketed descent stops early and scans.
    bucketed = treeify(descendant_grid(SORTED, LevelCell(1, 5), 4), 16)
    @test leaf_indices(bucketed) == collect(1:ncells(chunk))
    leaves = 0
    walk(bucketed) do node
        STI.isleaf(node) && (leaves += 1)
    end
    @test leaves == ncells(chunk) ÷ 16

    # The selection-mode cursor over the same subset agrees.
    unsorted_ids = [LevelCell(4, i) for i in (0, 1, 2, 300, 1000, 2047)]
    unsorted = treeify(PartialGrid(UNSORTED, 4, unsorted_ids))
    @test unsorted isa DGG.Hierarchy.SelectionCursor
    @test leaf_indices(unsorted) == collect(1:6)
end

@testset "the tree of a grid with no system" begin
    grid = OctantGrid()
    tree = treeify(grid)
    @test STI.isspatialtree(typeof(tree))
    @test leaf_indices(tree) == collect(1:8)
    @test system(grid) === nothing && level(grid) === nothing

    # Node extents cover their leaves.
    walk(tree) do node
        extent = STI.node_extent(node)
        if STI.isleaf(node)
            for (index, _) in STI.child_indices_extents(node)
                for p in cell_boundary(grid, cell_id(grid, index))
                    @test all(k -> extent[k][1] <= p[k] <= extent[k][2], 1:3)
                end
            end
        end
    end

    # A bigger grid actually branches.
    big = treeify(levelgrid(SORTED, 2))
    @test STI.nchild(big) > 0

    # `treeify` is idempotent on a cursor.
    @test treeify(big) === big
    @test treeify(GO.Spherical(), big) === big
end

@testset "cellat" begin
    grid = levelgrid(SORTED, 2)
    for i in 1:ncells(grid)
        c = cell_id(grid, i)
        @test cellat(grid, cell_centroid(grid, c)) === i
    end
    # The lon/lat wrapper takes degrees.
    @test cellat(grid, -179.0, -44.0) === cellat(grid, sph(-179.0, -44.0))
    # Outside the mock's -45..45 band: a real `nothing`, not an error.
    @test cellat(grid, 0.0, 80.0) === nothing
    @test cellat(grid, 0.0, -80.0) === nothing

    # A standalone grid.
    octants = OctantGrid()
    for i in 1:ncells(octants)
        @test cellat(octants, cell_centroid(octants, cell_id(octants, i))) === i
    end
    # A boundary point belongs to exactly one cell, deterministically the first
    # in canonical order among the cells that legitimately claim it. The
    # candidate set is recomputed here by exhaustive scan, so this pins the
    # tie-break rule rather than restating the call.
    corner = P(1.0, 0.0, 0.0)
    verdicts = [(c, FB.point_in_cell(cell_boundary(octants, c), corner))
                for c in sort(all_cells(octants))]
    claimants = [c for (c, v) in verdicts if v === true]
    undecided = [c for (c, v) in verdicts if v === nothing]
    @test length(claimants) + length(undecided) > 1     # genuinely shared
    onedge = cell_id(octants, cellat(octants, corner))
    @test onedge === (isempty(claimants) ? first(undecided) : first(claimants))
    @test onedge === OctantCell(0)
end

@testset "cellat over a subset of a level the system does not locate" begin
    # The mocks name no cell for a point on their own, so a subset of one of
    # their levels must keep searching its own cells: a search over the whole
    # level would cost more and then discard everything outside the subset.
    @test !DGG.has_analytic_location(levelgrid(SORTED, 2))
    @test !DGG.has_analytic_location(levelgrid(UNSORTED, 2))

    searched(g, p) = GridInterface.fallback_cellat(GridInterface.best_manifold(g), g, p)
    grid = levelgrid(SORTED, 2)
    held = [cell_id(grid, i) for i in 1:3:ncells(grid)]
    pg = PartialGrid(SORTED, 2, held)
    for c in held
        p = cell_centroid(grid, c)
        @test cellat(pg, p) === localindex(pg, c)
        @test cellat(pg, p) === searched(pg, p)
    end

    # A cell of the level the subset does not hold is outside coverage...
    for i in 2:3:ncells(grid)
        @test cellat(pg, cell_centroid(grid, cell_id(grid, i))) === nothing
    end
    # ...as is a point outside the band these mocks cover at all, and every
    # point at all when the subset is empty.
    @test cellat(pg, 0.0, 80.0) === nothing
    @test cellat(PartialGrid(SORTED, 2, LevelCell[]), 0.0, 0.0) === nothing
end

@testset "geometric neighbors and ring" begin
    octants = OctantGrid()
    # An octant shares an edge with the three octants one sign flip away, and
    # exactly one vertex with the three two flips away; the antipode shares
    # nothing.
    for c in all_cells(octants)
        moore = neighbors(byid(octants), c)
        vonneumann = neighbors(byid(octants), c; connectivity=Edge())
        @test length(moore) == 6
        @test length(vonneumann) == 3
        # NOT `issorted`: the order is rotational now, and only the membership
        # is asserted here. The winding itself is pinned in the
        # "rotational neighbour order" testset below.
        @test allunique(moore)
        @test allunique(vonneumann)
        @test vonneumann ⊆ moore
        @test !(c in moore)
        @test all(d -> count_ones(xor(c.code, d.code)) == 1, vonneumann)
        @test OctantCell(xor(c.code, 7)) ∉ moore
    end

    # Symmetry, both connectivities.
    for c in all_cells(octants), conn in (Vertex(), Edge())
        for d in neighbors(byid(octants), c; connectivity=conn)
            @test c in neighbors(byid(octants), d; connectivity=conn)
        end
    end

    # k = 0 is empty, rings shell out, and the disc is the union of the shells.
    c = OctantCell(0)
    @test isempty(neighbors(byid(octants), c, 0))
    @test ring(byid(octants), c, 0) == [c]
    @test ring(byid(octants), c, 1) == neighbors(byid(octants), c, 1)
    @test ring(byid(octants), c, 2) == [OctantCell(7)]
    # The disc is the rings concatenated OUTWARD — no sort, or the shells would
    # interleave and `ring` would stop being the tail block.
    @test vcat(ring(byid(octants), c, 1), ring(byid(octants), c, 2)) ==
          neighbors(byid(octants), c, 2)
    @test length(neighbors(byid(octants), c, 3)) == 7
    @test_throws ArgumentError neighbors(byid(octants), c, -1)
    @test_throws ArgumentError ring(byid(octants), c, -1)

    # The mock grid: an interior cell has 8 Moore and 4 edge neighbours...
    grid = levelgrid(SORTED, 1)
    interior = LevelCell(1, 2)            # lon -180..-135, lat -22.5..0
    @test length(neighbors(grid, interior; connectivity=Edge())) == 4
    @test length(neighbors(grid, interior)) == 8
    @test all(d -> d != interior, neighbors(grid, interior))
    # ... and a cell on the coverage edge simply has fewer: neighbours outside
    # the grid are ABSENT from the result, never padded.
    edge = LevelCell(1, 5)                # lon -45..0, lat -45..-22.5
    @test length(neighbors(grid, edge; connectivity=Edge())) == 3
    @test length(neighbors(grid, edge)) == 5
    # Longitude wraps across the antimeridian even though the grid's own
    # coordinates jump from 180 to -180 there.
    @test LevelCell(1, 15) in neighbors(grid, interior)   # lon 135..180
end

@testset "rotational neighbour order" begin
    # The order is contract, not convenience: it is what makes index `j` of
    # a ring name a fixed direction. These are the three laws that pin it.
    octants = OctantGrid()
    g1 = levelgrid(SORTED, 1)
    g2 = levelgrid(SORTED, 2)

    subjects = vcat([(octants, c) for c in all_cells(octants)],
        [(g1, c) for c in all_cells(g1)],
        [(g2, LevelCell(2, i)) for i in (0, 21, 42, 100)])

    for (g, c) in subjects, conn in (Vertex(), Edge())
        # 1. Shell concatenation: the disc IS the rings, outward, never sorted.
        for k in 0:2
            disc = neighbors(byid(g), c, k; connectivity=conn)
            rings = [ring(byid(g), c, j; connectivity=conn) for j in 1:k]
            @test disc == reduce(vcat, rings; init=typeof(c)[])
            @test allunique(disc)
            @test !(c in disc)
        end
        # 2. The tail-block law, element for element — and its corollary, that
        #    the head of a disc is the next smaller disc, so a coarser
        #    neighbourhood extends a finer one by appending.
        for k in 1:2
            shell = ring(byid(g), c, k; connectivity=conn)
            disc = neighbors(byid(g), c, k; connectivity=conn)
            isempty(shell) && continue
            @test disc[(end-length(shell)+1):end] == shell
            @test disc[1:(end-length(shell))] ==
                  neighbors(byid(g), c, k - 1; connectivity=conn)
        end
        # 3. Every shell is ordered by azimuth about the subject's centroid,
        #    measured from ONE spoke — ring 1's first cell — so ring 2 does not
        #    get a zero direction of its own. Recomputed here from the offsets
        #    rather than from the fallback's frame.
        r1 = ring(byid(g), c, 1; connectivity=conn)
        if !isempty(r1)
            p = cell_centroid(g, c)
            spoke = cell_centroid(g, first(r1))
            @test ccw_angle(p, spoke, spoke) == 0.0
            # A cell lying ON the spoke begins its ring rather than ending
            # it: `FB.SPOKE_ATOL` is the package's rule and it is mirrored here
            # because it is the order policy under test, not an implementation
            # detail of it. Ring 2 of this mock has such a cell.
            phase(q) = (a = ccw_angle(p, spoke, q);
                a >= 2 * Float64(pi) - FB.SPOKE_ATOL ? 0.0 : a)
            for k in 1:2
                shell = ring(byid(g), c, k; connectivity=conn)
                @test issorted([phase(cell_centroid(g, d)) for d in shell])
            end
        end
    end

    # 4. Ring 1 winds counter-clockwise SEEN FROM OUTSIDE, all the way round:
    #    the signed volume of consecutive tangent offsets about the subject's
    #    centroid is positive at every step, the wrap from last back to first
    #    included. Only a ring that actually encircles its subject can close, so
    #    the closure check is on cells with a full complement of neighbours —
    #    every octant, and the mock's interior cells. (A coverage-edge cell's
    #    ring is a partial arc; it still winds, but it does not come round.)
    encircling = vcat([(octants, c, conn) for c in all_cells(octants)
                       for conn in (Vertex(), Edge())],
        [(g1, c, conn) for c in all_cells(g1) for conn in (Vertex(), Edge())
         if length(neighbors(g1, c; connectivity=conn)) == (conn isa Edge ? 4 : 8)])
    @test count(t -> t[1] === g1, encircling) > 0     # the filter is not empty
    for (g, c, conn) in encircling
        r = ring(byid(g), c, 1; connectivity=conn)
        @test length(r) >= 3
        p = cell_centroid(g, c)
        qs = [cell_centroid(g, d) for d in r]
        for i in eachindex(qs)
            @test turn_sign(p, qs[i], qs[i == length(qs) ? 1 : i+1]) > 0
        end
    end

    # ... and a partial arc still winds, step by step, even though it does not
    # close: this is the coverage-edge cell the testset above measured at 5.
    let c = LevelCell(1, 5), p = cell_centroid(g1, c)
        r = ring(g1, c, 1)
        @test length(r) == 5
        qs = [cell_centroid(g1, d) for d in r]
        # Azimuths ascend from the spoke — the arc's own consecutive steps are
        # counter-clockwise wherever they turn by less than half a circle.
        @test any(i -> turn_sign(p, qs[i], qs[i+1]) > 0, 1:(length(qs)-1))
    end
end

@testset "query: correctness against brute force" begin
    grid = levelgrid(SORTED, 3)

    # A box, an antimeridian-crossing box, a thin sliver, and a triangle.
    targets = Dict(
        "box" => lonlat_ring([sph(10.0, 10.0), sph(40.0, 10.0), sph(40.0, 30.0), sph(10.0, 30.0)]),
        "antimeridian" => lonlat_ring([sph(170.0, -10.0), sph(-170.0, -10.0),
            sph(-170.0, 10.0), sph(170.0, 10.0)]),
        "sliver" => lonlat_ring([sph(-100.0, -5.0), sph(100.0, -5.0),
            sph(100.0, -4.0), sph(-100.0, -4.0)]),
        "triangle" => lonlat_ring([sph(-30.0, -20.0), sph(0.0, 20.0), sph(30.0, -20.0)]),
    )

    for (name, target) in targets
        expected = brute_force(grid, target)
        got = cell_ids(grid, Intersects(target))
        @test issorted(got)
        @test got == expected
        # `query` is the same answer in indices, for DE9IM.jl's predicate and
        # for GridInterface's alike, and `cell_ids` reads either family.
        indices = query(grid, Intersects(target))
        @test indices isa Vector{Int} && issorted(indices)
        @test [cell_id(grid, i) for i in indices] == got
        @test query(grid, GridInterface.Intersects(target)) == indices
        @test cell_ids(grid, GridInterface.Intersects(target)) == got
        @test query(grid, Disjoint(target)) == setdiff(1:ncells(grid), indices)

        # `Disjoint` against its own oracle — the engine computes it as the
        # complement of `Intersects`, so checking it against that complement
        # would only restate the implementation.
        @test cell_ids(grid, Disjoint(target)) == brute_force(grid, target, GO.pred_disjoint)

        # `Within` and `Covers` against their own oracles.
        @test cell_ids(grid, Within(target)) ==
              brute_force(grid, target, GO.pred_contains)
        @test cell_ids(grid, Covers(target)) ==
              brute_force(grid, target, GO.pred_coveredby)
        @test cell_ids(grid, Touches(target)) ==
              brute_force(grid, target, GO.pred_touches)
        @test cell_ids(grid, Within(target)) ⊆ got
    end

    # The border sandwich is an optimisation, so switching it off must not change
    # a single answer: this is the same query with the arcs suppressed.
    target = targets["triangle"]
    prepared = GO.prepare(GO.RelateNG(; manifold=GO.Spherical()), target)
    plain = EN.GeometryTarget(prepared, EN._geometry_cap(prepared, target), nothing)
    @test EN._matching_indices(grid, Intersects(target), plain) == query(grid, Intersects(target))

    # The system-level form answers at the requested level.
    @test cell_ids(SORTED, Intersects(targets["box"]); level=3) == cell_ids(grid, Intersects(targets["box"]))
    @test cell_ids(SORTED, Intersects(targets["box"]); level=1) ==
          cell_ids(levelgrid(SORTED, 1), Intersects(targets["box"]))

    # Selection mode gives the same answers as window mode.
    for (_, target) in targets
        @test cell_ids(levelgrid(UNSORTED, 2), Intersects(target)) ==
              cell_ids(levelgrid(SORTED, 2), Intersects(target))
    end

    # A lon/lat target (2-D coordinates, degrees) is lifted to the sphere at
    # the boundary of the call and must give exactly the same answer as the
    # same ring already expressed in unit-sphere xyz.
    lonlat_box = GI.Polygon([GI.LinearRing([(10.0, 10.0), (40.0, 10.0),
        (40.0, 30.0), (10.0, 30.0), (10.0, 10.0)])])
    @test cell_ids(grid, Intersects(lonlat_box)) == cell_ids(grid, Intersects(targets["box"]))

    # A standalone grid, same oracle.
    octants = OctantGrid()
    small = lonlat_ring([sph(10.0, 10.0), sph(20.0, 10.0), sph(20.0, 20.0), sph(10.0, 20.0)])
    @test cell_ids(octants, Intersects(small)) == brute_force(octants, small)
    @test length(cell_ids(octants, Intersects(small))) == 1
end

@testset "cellsize: a standalone grid" begin
    @test cellsize(OctantGrid()) ≈ sqrt(4π / 8)
end

@testset "query: CentroidIn" begin
    grid = levelgrid(SORTED, 3)
    # GridInterface's `query` answers the centroid rule in ascending indices;
    # the comparisons below read them as ids, beside the id-answering DE9IM forms.
    centroid_ids(region) = (is = query(grid, CentroidIn(region));
        @assert issorted(is) && eltype(is) == Int; [cell_id(grid, i) for i in is])
    # The oracle: the point form of `brute_force`, over every centroid.
    centroid_oracle(grid, geom) = (prepared = GO.prepare(GO.RelateNG(; manifold=GO.Spherical()), geom);
        [c for c in all_cells(grid)
         if GO.relate_predicate(prepared, GO.pred_intersects(), cell_centroid(grid, c))])
    lonlat(p) = (atand(p[2], p[1]), asind(p[3]))

    # The centroid rule sits strictly between `Within` and `Intersects` on a box
    # whose edges cross cells: a border cell is kept or dropped by where its
    # centroid falls, never by its footprint.
    box = lonlat_ring([sph(10.0, 10.0), sph(40.0, 10.0), sph(40.0, 30.0), sph(10.0, 30.0)])
    @test query(grid, CentroidIn(box)) isa Vector{Int}
    @test issorted(query(grid, CentroidIn(box)))
    centred = centroid_ids(box)
    @test centred == centroid_oracle(grid, box)
    @test cell_ids(grid, Within(box)) ⊊ centred ⊊ cell_ids(grid, Intersects(box))
    @test CentroidIn(box).region === box

    # The rule is boundary-inclusive: a polygon with a cell's centroid as a
    # vertex keeps that cell, while `Within` cannot.
    c = LevelCell(3, 100)
    p = cell_centroid(grid, c)
    lon, lat = lonlat(p)
    through = lonlat_ring([p, sph(lon + 20.0, lat), sph(lon + 20.0, lat + 10.0)])
    @test c in centroid_ids(through)
    @test c ∉ cell_ids(grid, Within(through))
    @test centroid_ids(through) == centroid_oracle(grid, through)

    # A hole around a centroid drops that cell, which still meets the outer ring.
    inner = first(cell_ids(grid, Within(box)))
    lon, lat = lonlat(cell_centroid(grid, inner))
    hole = GI.LinearRing([sph(lon - 1.0, lat - 1.0), sph(lon - 1.0, lat + 1.0),
        sph(lon + 1.0, lat + 1.0), sph(lon + 1.0, lat - 1.0), sph(lon - 1.0, lat - 1.0)])
    holed = GI.Polygon([GI.getring(box, 1), hole])
    @test inner ∉ centroid_ids(holed)
    @test inner in cell_ids(grid, Intersects(holed))
    @test centroid_ids(holed) == centroid_oracle(grid, holed)

    # A region the grid's centroids never reach selects nothing.
    far = lonlat_ring([sph(-100.0, -5.0), sph(-99.9, -5.0), sph(-99.9, -4.9)])
    @test centroid_ids(far) == centroid_oracle(grid, far)

    # An `Extents.Extent` in lon/lat degrees and a spherical cap are regions too.
    extent = Extents.Extent(X=(10.0, 40.0), Y=(10.0, 30.0))
    in_extent(c) = (ll = lonlat(cell_centroid(grid, c));
        10.0 <= ll[1] <= 40.0 && 10.0 <= ll[2] <= 30.0)
    @test centroid_ids(extent) == filter(in_extent, all_cells(grid))
    cap = US.SphericalCap(sph(20.0, 20.0), deg2rad(10.0))
    @test centroid_ids(cap) == [c for c in all_cells(grid)
        if US.spherical_distance(cell_centroid(grid, c), cap.point) <= cap.radius]
    @test !isempty(centroid_ids(cap))
    @test cell_ids(SORTED, CentroidIn(cap); level=3) == centroid_ids(cap)

    # The region is required.
    @test_throws ArgumentError query(grid, CentroidIn(nothing))
end

@testset "query: a grid whose answers are held takes the same targets" begin
    poly = GI.Polygon([[(5.0, 5.0), (40.0, 5.0), (40.0, 35.0), (5.0, 35.0), (5.0, 5.0)]])
    full = levelgrid(DGG.H3System(), 2)
    for grid in (full, GridInterface.subset(full, 1:2000), DGG.AuthalicGrid(full))
        held = GridInterface.GridAndCache(grid, cell_geometry, GridInterface.cell_extent, GridInterface.treeify)
        recent = GridInterface.GridAndCache(grid, cell_geometry => GridInterface.Recent(8))
        for target in (poly, DGG.Within(poly), DGG.Disjoint(poly), DGG.CentroidIn(poly))
            expected = DGG.query(grid, target)
            @test !isempty(expected)
            @test DGG.query(held, target) == expected
            @test DGG.query(recent, target) == expected
        end
    end
end

@testset "query: predicate direction" begin
    # The engine prepares the TARGET and asks GeometryOps for the converse
    # relation, so a swapped mapping would be invisible to an oracle built the
    # same way. These oracles instead call the unprepared, direction-explicit
    # form with the cell first, exactly as `Within(target)` reads: "cell within
    # target".
    grid = levelgrid(SORTED, 3)
    target = lonlat_ring([sph(-30.0, -20.0), sph(30.0, -20.0), sph(30.0, 20.0),
        sph(-30.0, 20.0)])
    alg = GO.RelateNG(; manifold=GO.Spherical())

    for (predicate, relation) in ((Within, GO.within), (Contains, GO.contains),
        (Covers, GO.covers), (CoveredBy, GO.coveredby),
        (Intersects, GO.intersects), (Touches, GO.touches),
        (Overlaps, GO.overlaps), (Disjoint, GO.disjoint))
        expected = [c for c in all_cells(grid)
                    if relation(alg, cell_geometry(grid, c), target)]
        @test cell_ids(grid, predicate(target)) == expected
    end

    # ... and the asymmetric pair really is asymmetric on this target, so the
    # loop above has something to catch: cells are far smaller than the target.
    @test !isempty(cell_ids(grid, Within(target)))
    @test isempty(cell_ids(grid, Contains(target)))
    @test !isempty(cell_ids(grid, Overlaps(target)))

    # `Equals` needs a target that is one cell exactly, and then it must find
    # that cell and no other.
    twin = cell_geometry(grid, LevelCell(3, 100))
    @test cell_ids(grid, Equals(twin)) == [LevelCell(3, 100)]
end

@testset "query: targets and predicate errors" begin
    grid = levelgrid(SORTED, 2)
    box = lonlat_ring([sph(10.0, 10.0), sph(40.0, 10.0), sph(40.0, 30.0), sph(10.0, 30.0)])

    # An `Extents.Extent` in lon/lat degrees densifies to the same answer as
    # the equivalent polygon, up to the sag of the densified parallels.
    from_extent = cell_ids(grid, Intersects(Extents.Extent(X=(10.0, 40.0), Y=(10.0, 30.0))))
    @test from_extent ⊇ cell_ids(grid, Within(box))
    @test !isempty(from_extent)

    # A spherical cap target, answered exactly and without polygonising it.
    cap = US.SphericalCap(sph(20.0, 20.0), deg2rad(10.0))
    hits = cell_ids(grid, Intersects(cap))
    @test !isempty(hits)
    missed = cell_ids(grid, Disjoint(cap))
    near_checked = 0
    far_checked = 0
    for c in all_cells(grid)
        # Two one-sided oracles, both proofs. A cell with a point inside the
        # cap meets it; a cell whose every point is outside — bounded below by
        # the centroid distance less the circumradius — does not.
        centroid = cell_centroid(grid, c)
        boundary = cell_boundary(grid, c)
        if US.spherical_distance(cap.point, centroid) <= cap.radius ||
           any(p -> US.spherical_distance(cap.point, p) <= cap.radius, boundary)
            near_checked += 1
            @test c in hits
            @test !(c in missed)
        elseif US.spherical_distance(cap.point, centroid) >
               cap.radius + maximum(p -> US.spherical_distance(centroid, p), boundary)
            far_checked += 1
            @test !(c in hits)
            @test c in missed
        end
    end
    @test near_checked > 0 && far_checked > 0
    @test cell_ids(grid, Within(cap)) ⊆ hits
    @test_throws ArgumentError cell_ids(grid, Touches(cap))

    # Unimplemented predicate, unusable target, band extent.
    @test_throws ArgumentError cell_ids(grid, Crosses(box))
    @test_throws ArgumentError cell_ids(grid, Intersects(nothing))
    @test_throws ArgumentError cell_ids(grid, Intersects(Extents.Extent(X=(-180.0, 180.0), Y=(-10.0, 10.0))))
    # ... but a full-longitude extent reaching a pole IS a cap: cells that
    # reach past 40N are in the answer, cells that stay well south of it not.
    polar = cell_ids(grid, Intersects(Extents.Extent(X=(-180.0, 180.0), Y=(40.0, 90.0))))
    high = 0
    low = 0
    for c in all_cells(grid)
        lats = [asind(p[3]) for p in cell_boundary(grid, c)]
        if minimum(lats) > 41.0 || maximum(lats) > 41.0
            high += 1
            @test c in polar
        elseif maximum(lats) < 39.0
            low += 1
            @test !(c in polar)
        end
    end
    @test high > 0 && low > 0

    # An empty grid answers empty rather than erroring.
    empty_grid = PartialGrid(SORTED, 2, LevelCell[])
    @test isempty(cell_ids(empty_grid, Intersects(box)))
    @test isempty(cell_ids(empty_grid, Disjoint(box)))
end

@testset "ConservativeRegridding end to end" begin
    # The whole `Trees` surface, exercised by the consumer it exists for:
    # `best_manifold` picks the manifold, `treeify` builds both cursors,
    # the dual depth-first search walks them against each other with
    # `node_extent`/`child_indices_extents`, and `cell_geometry` resolves the pairs.
    src = levelgrid(SORTED, 2)
    dst = levelgrid(SORTED, 3)
    regridder = ConservativeRegridding.Regridder(dst, src)

    # A constant field is the sharp check: it comes back unchanged exactly when
    # the intersection weights of every destination cell sum to its own area —
    # i.e. when the dual tree walk found every overlapping source cell and got
    # each intersection area right. A single missed pair shows up immediately.
    out = zeros(ncells(dst))
    ConservativeRegridding.regrid!(out, regridder, fill(3.5, ncells(src)))
    @test all(v -> isapprox(v, 3.5; rtol=1e-10), out)

    # A varying field must stay a convex combination of its sources.
    ramp = Float64.(1:ncells(src))
    ConservativeRegridding.regrid!(out, regridder, ramp)
    @test minimum(out) >= minimum(ramp) - 1e-8
    @test maximum(out) <= maximum(ramp) + 1e-8

    # Most destination cells sit strictly inside one parent and take its value
    # exactly. The rest do not, and that is the mock's geometry rather than the
    # regridder's doing: a cell's edges are great-circle arcs, and the long arc
    # bounding a level-2 cell bulges further poleward than the two short arcs
    # bounding its children, so the lens between them belongs to a different
    # parent than to the children that tile it.
    exact = count(1:ncells(dst)) do i
        p = parent(SORTED, cell_id(dst, i))
        isapprox(out[i], ramp[globalindex(src, p)]; rtol=1e-8)
    end
    @test exact > ncells(dst) ÷ 2
end

@testset "multi-order coverage" begin
    target = lonlat_ring([sph(-20.0, -20.0), sph(20.0, -20.0), sph(20.0, 20.0), sph(-20.0, 20.0)])
    coverage = target

    set = MultiLevelSet(SORTED, coverage; level=4)
    @test set isa MultiLevelSet
    @test ncells(set) > 0
    @test eltype(cell_ids(set)) === LevelCell
    @test occursin("MultiLevelSet", sprint(show, set))
    @test DGG.system(set) === SORTED

    cells = cell_ids(set)
    # The ids are the members in index order, and the stored vector itself.
    @test all(cell_id(set, i) === cells[i] for i in 1:ncells(set))
    @test cell_ids(set) === cells
    # The set is a grid, not a container of ids.
    @test !hasmethod(iterate, Tuple{typeof(set)})
    @test !hasmethod(length, Tuple{typeof(set)})
    @test !hasmethod(getindex, Tuple{typeof(set),Int})
    # A vector of ids is still the set's own members, not a region.
    @test cell_ids(MultiLevelSet(SORTED, cells)) == cells
    # Every grid answers its ids in index order.
    level2 = levelgrid(SORTED, 2)
    @test cell_ids(level2) == [cell_id(level2, i) for i in 1:ncells(level2)]
    part = descendant_grid(SORTED, LevelCell(1, 5), 3)
    @test cell_ids(part) == [cell_id(part, i) for i in 1:ncells(part)]
    @test allunique(cells)
    # Mixed levels, coarsest possible: at least one cell above the max depth.
    @test minimum(level, cells) < 4
    @test maximum(level, cells) <= 4

    # Curve order, checked against the intervals themselves rather than against
    # the stored keys: the cells' level-4 index intervals ascend and are
    # pairwise disjoint, which is both the curve order and the guarantee that no
    # cell is an ancestor of another (that would double-count a region).
    intervals = [descendant_range(SORTED, c, 4) for c in cells]
    @test issorted(intervals; by=first)
    for k in 2:length(intervals)
        @test first(intervals[k]) > last(intervals[k-1])
    end
    for a in cells, b in cells
        a === b && continue
        level(a) < level(b) && @test ancestor(SORTED, b, level(a)) !== a
    end

    # Per-level expansion: sorted, disjoint, merged index ranges.
    ranges = level_ranges(set, 4)
    @test issorted(first.(ranges))
    for k in 2:length(ranges)
        @test first(ranges[k]) > last(ranges[k-1]) + 1   # merged, so never adjacent
    end
    indices = reduce(vcat, collect.(ranges))
    @test allunique(indices)
    @test issorted(indices)
    # Merging changed the shape of the answer and nothing else.
    @test indices == sort!(reduce(vcat, collect.(intervals)))

    # The coverage brackets the two single-level queries at that depth: every
    # cell wholly inside the target is in it, and nothing outside the target is.
    grid = levelgrid(SORTED, 4)
    inside = cell_ids(grid, Within(target))
    touching = cell_ids(grid, Intersects(target))
    expanded = DGG.cell_ids(set, 4)
    @test inside ⊆ expanded
    @test expanded ⊆ touching

    # Expansion to a coarser level than the set's own cells is refused.
    @test_throws ArgumentError level_ranges(set, 1)
    # ... and a system without descendant ranges has no index ranges at all,
    # though it must still find the same cells: the two mocks are the same
    # hierarchy over the same geometry, so their coverages have to agree.
    unsorted_set = MultiLevelSet(UNSORTED, coverage; level=2)
    @test ncells(unsorted_set) > 0
    @test_throws ArgumentError level_ranges(unsorted_set, 2)
    @test sort!(reduce(vcat, [descendants(UNSORTED, c, 2) for c in cell_ids(unsorted_set)])) ==
          DGG.cell_ids(MultiLevelSet(SORTED, coverage; level=2), 2)

    @test_throws ArgumentError MultiLevelSet(SORTED, coverage; level=MAXLEVEL + 1)

    # A cap target works the same way. Oracle: a cell whose centroid is inside
    # the cap certainly meets it and so must be covered, and a cell further off
    # than the cap's radius plus its own circumradius certainly does not.
    cap = US.SphericalCap(sph(0.0, 0.0), deg2rad(15.0))
    cap_set = MultiLevelSet(SORTED, cap; level=3)
    @test ncells(cap_set) > 0
    covered = DGG.cell_ids(cap_set, 3)
    grid3 = levelgrid(SORTED, 3)
    checked_near = 0
    checked_far = 0
    for c in all_cells(grid3)
        centroid = cell_centroid(grid3, c)
        d = US.spherical_distance(centroid, cap.point)
        circum = maximum(p -> US.spherical_distance(centroid, p), cell_boundary(grid3, c))
        if d < cap.radius
            checked_near += 1
            @test c in covered
        elseif d > cap.radius + circum
            checked_far += 1
            @test !(c in covered)
        end
    end
    @test checked_near > 0 && checked_far > 0
end

@testset "query: zero-radius caps contain their center" begin
    grid = levelgrid(HEALPixSystem(), 3)
    p = sph(12.3, 45.6)
    c = cell_id(grid, cellat(grid, p))
    cap = US.SphericalCap(p, 0.0)
    @test cell_centroid(grid, c) != p
    @test cell_ids(grid, Intersects(cap)) == [c]
    @test c ∉ cell_ids(grid, Disjoint(cap))
    @test length(cell_ids(grid, Disjoint(cap))) == ncells(grid) - 1
    @test !EN._cell_meets_cap(cap, grid, c, true)
    @test EN._cell_meets_cap(cap, grid, c, false)
end

@testset "query: caps wider than a hemisphere" begin
    # A cap of radius > pi/2 is not convex, so containment cannot be read off
    # the vertices; it is decided through the complement cap instead. "All of
    # the world except one region" is an ordinary enough target for this to be
    # worth getting right rather than refusing.
    grid = levelgrid(SORTED, 2)
    wide = US.SphericalCap(sph(0.0, 0.0), deg2rad(100.0))
    anti = sph(180.0, 0.0)

    # Oracle: sample every edge densely and ask whether all of it is inside.
    # Equivalent to containment here because a cell this size cannot swallow
    # the 80-degree complement cap.
    function boundary_inside(grid, c, cap)
        ring, n = FB.open_ring(cell_boundary(grid, c))
        for i in 1:n
            a, b = ring[i], ring[i == n ? 1 : i+1]
            for t in range(0.0, 1.0; length=33)
                x = (1 - t) * a[1] + t * b[1]
                y = (1 - t) * a[2] + t * b[2]
                z = (1 - t) * a[3] + t * b[3]
                s = sqrt(x * x + y * y + z * z)
                US.spherical_distance(cap.point, P(x / s, y / s, z / s)) <= cap.radius ||
                    return false
            end
        end
        return true
    end

    inside = cell_ids(grid, Within(wide))
    @test inside == [c for c in all_cells(grid) if boundary_inside(grid, c, wide)]
    @test !isempty(inside)                       # ... and the oracle is not trivial
    @test length(inside) < ncells(grid)
    @test inside ⊆ cell_ids(grid, Intersects(wide))

    # A cap covering the whole sphere holds every cell; the query engine must
    # not trip over the degenerate complement.
    @test cell_ids(grid, Within(FB.full_sphere_cap())) == all_cells(grid)
    @test cell_ids(grid, Within(US.SphericalCap(sph(0.0, 0.0), Float64(pi)))) == all_cells(grid)

    # Exercise both coverage paths: coarse cells emitted whole and boundary
    # cells reached by recursive descent.
    set = MultiLevelSet(SORTED, wide; level=3)
    cells = cell_ids(set)
    @test minimum(level, cells) < 3              # emitted coarse
    @test maximum(level, cells) == 3             # recursed to the border
    @test allunique(cells)

    covered = DGG.cell_ids(set, 3)
    deep = levelgrid(SORTED, 3)
    met = 0
    missed = 0
    for c in all_cells(deep)
        boundary = cell_boundary(deep, c)
        centroid = cell_centroid(deep, c)
        if any(p -> US.spherical_distance(wide.point, p) <= wide.radius, boundary)
            met += 1                              # a vertex inside: the cell meets it
            @test c in covered
        elseif US.spherical_distance(anti, centroid) +
               maximum(p -> US.spherical_distance(centroid, p), boundary) <
               Float64(pi) - wide.radius
            missed += 1                           # wholly inside the complement
            @test !(c in covered)
        end
    end
    @test met > 0 && missed > 0
end

@testset "multi-order coverage: children that overhang their parents" begin
    # The regression test for the substrate's one real soundness trap. Under a
    # non-congruent refinement a cell can be disjoint from the target while one
    # of its children meets it, so the exact intersection test may decide what
    # is EMITTED and never what is DESCENDED into. Pruning a subtree on the
    # parent's own geometry drops that child silently — no error, just a
    # coverage with a hole in it.

    # First: the mock is legitimate. Its extents still cover every descendant...
    for l in 0:2, c in all_cells(levelgrid(OVERHANG, l))
        extent = descendant_extent(OVERHANG, c)
        for deeper in l:min(l + 2, MAXLEVEL)
            grid = levelgrid(OVERHANG, deeper)
            for d in descendants(OVERHANG, c, deeper)
                @test all(p -> US._contains(extent, p), cell_boundary(grid, d))
            end
        end
    end
    # ... and its children really do escape their parents.
    let p = LevelCell(1, 2), g1 = levelgrid(OVERHANG, 1), g2 = levelgrid(OVERHANG, 2)
        outside = 0
        for child in children(OVERHANG, p), v in cell_boundary(g2, child)
            FB.point_in_cell(cell_boundary(g1, p), v) === false && (outside += 1)
        end
        @test outside > 0
    end

    # A sliver in the gap between the level-1 cell's east edge (-135 + 0.02) and
    # its children's (-135 + 0.03): inside two of the children, outside the
    # parent, and inside the neighbouring level-1 cell to the east.
    target = lonlat_ring([sph(-134.977, -12.0), sph(-134.973, -12.0),
        sph(-134.973, -11.0), sph(-134.977, -11.0)])

    grid1 = levelgrid(OVERHANG, 1)
    grid2 = levelgrid(OVERHANG, 2)
    met1 = cell_ids(grid1, Intersects(target))
    touching = cell_ids(grid2, Intersects(target))
    @test !isempty(touching)

    # The witness: level-2 cells that meet the target although their parents do
    # not. Without these the testset would pass for the wrong reason.
    witness = [c for c in touching if !(parent(OVERHANG, c) in met1)]
    @test !isempty(witness)
    @test LevelCell(2, 9) in witness
    @test !(LevelCell(1, 2) in met1)

    set = MultiLevelSet(OVERHANG, target; level=2)
    expanded = DGG.cell_ids(set, 2)
    # The coverage covers every cell that meets the target, overhang included.
    @test touching ⊆ expanded
    @test witness ⊆ expanded
end

@testset "the generic border and interior scans" begin
    # Every shipped system specializes `border_engine`, so this testset and A5's
    # are the only exercises the generic scan in `src/fallbacks/subtree.jl`
    # gets. Without it, the correct-for-everyone implementation a new system
    # inherits before it writes an automaton is dead code.
    #
    # The mock's subtree at depth `d` is a `2^d x 2^d` block of the lon/lat
    # lattice, so its border is contained in the block's boundary ring — at most
    # `4 * 2^d - 4` cells. Not exactly that many: the mock's roots tile a
    # bounded lon/lat domain rather than a closed surface, so a block on the
    # domain's outer edge has cells with nothing beyond them, and those are not
    # exposed. The bound is still an independent geometric fact (an interior
    # lattice cell cannot be on the border), and the definitional loops below pin
    # the exact answer.
    for sys in (SORTED, UNSORTED)
        root = LevelCell(0, 3)

        # A depth-0 subtree is the cell itself, and it is all border.
        @test eager_border(sys, root, 0) == [root]
        @test isempty(eager_interior(sys, root, 0))

        for d in 1:2
            bnd = eager_border(sys, root, d)
            inner = eager_interior(sys, root, d)
            kids = descendants(sys, root, d)

            @test !isempty(bnd)
            @test length(bnd) <= 4 * 2^d - 4
            @test allunique(bnd)
            @test issorted(bnd)

            # Border and interior partition the subtree, disjointly.
            @test isempty(intersect(Set(bnd), Set(inner)))
            @test union(Set(bnd), Set(inner)) == Set(kids)
            @test length(bnd) + length(inner) == length(kids)

            # Every border cell really does have a neighbour outside the subtree,
            # and no interior cell does — the definition, spelled out.
            inside = Set(kids)
            grid = levelgrid(sys, d)
            for c in bnd
                @test any(nb -> !(nb in inside), neighbors(grid, c, 1))
            end
            for c in inner
                @test all(nb -> nb in inside, neighbors(grid, c, 1))
            end
        end

        # Edge() is the narrower adjacency, so its border can only be a subset of
        # Vertex()'s — a cell exposed only diagonally drops out.
        @test issubset(Set(eager_border(sys, root, 2; connectivity=Edge())),
            Set(eager_border(sys, root, 2)))

        # Asking below the cell's own level is an error, not an empty answer.
        @test_throws ArgumentError eager_border(sys, LevelCell(2, 0), 1)
        @test_throws ArgumentError eager_interior(sys, LevelCell(2, 0), 1)
    end
end

end # module TestFallbacks

# ---------------------------------------------------------------------------
# The allocation-free primitives the substrate is built out of
# (`src/Helpers/small_list.jl`, `src/Helpers/ids.jl`).
#
# Tests for the allocation-free helper primitives shared by every system. The
# authalic-math helpers are covered in `test/fallbacks/authalic.jl`.
# ---------------------------------------------------------------------------

module HelpersUtilTests

using Test
using DiscreteGlobalGrids.Helpers

@testset "shared helpers" begin
    empty = empty_small_list(Val(3), 0)
    @test isempty(empty)
    @test isbitstype(typeof(empty))

    full = small_push(small_push(small_push(empty, 2), 1), 2)
    @test collect(full) == [2, 1, 2]
    @test collect(small_sort(full)) == [1, 2, 2]
    @test_throws BoundsError small_push(full, 3)
    @test_throws BoundsError full[4]

    # The stack half of the list, which the subtree walks in
    # `src/fallbacks/subtree_iterators.jl` push, peek, advance and pop once per
    # tree node. Both stay allocation-free, and both refuse an empty list rather
    # than reading or writing past its end.
    @test collect(small_pop(full)) == [2, 1]
    @test collect(small_pop(small_pop(full))) == [2]
    @test isempty(small_pop(small_pop(small_pop(full))))
    @test_throws BoundsError small_pop(empty)

    @test collect(small_setlast(full, 9)) == [2, 1, 9]
    @test collect(small_setlast(small_pop(full), 9)) == [2, 9]
    @test_throws BoundsError small_setlast(empty, 1)

    # The accumulator half: a slot found by a linear scan rather than by being
    # the top, which is how the halo walk's per-face rectangle table merges.
    @test collect(small_setindex(full, 9, 1)) == [9, 1, 2]
    @test collect(small_setindex(full, 9, 2)) == [2, 9, 2]
    @test collect(small_setindex(full, 9, 3)) == [2, 1, 9]
    @test_throws BoundsError small_setindex(full, 9, 0)
    @test_throws BoundsError small_setindex(full, 9, 4)
    @test_throws BoundsError small_setindex(empty, 9, 1)
    let list = full
        small_setindex(list, 9, 2)               # warm up
        @test (@allocated small_setindex(list, 9, 2)) == 0
    end

    # A pop leaves the dropped slot's contents in place; `len` is what puts it
    # out of reach, and a later push must overwrite rather than resurrect it.
    @test collect(small_push(small_pop(full), 7)) == [2, 1, 7]

    @test isbitstype(typeof(small_pop(full)))
    @test isbitstype(typeof(small_setlast(full, 9)))
    let stack = full
        small_pop(small_setlast(stack, 9))            # warm up
        @test (@allocated small_pop(small_setlast(stack, 9))) == 0
    end

    @test strictly_increasing(Int[])
    @test strictly_increasing([1, 2, 3])
    @test !strictly_increasing([1, 1, 2])
    @test !strictly_increasing([2, 1])

    @test sorted_index([1, 3, 5], 3) == 2
    @test sorted_index([1, 3, 5], 2) == 0
    @test to_uint64_id("ff") == 0xff
    @test to_uint64_id("0xFF") == 0xff
end

end # module HelpersUtilTests

include("neighborhood_hooks.jl")
