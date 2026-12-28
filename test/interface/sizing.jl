# Cell size at a level, and the level a target resolution wants.
#
# Two systems carry the whole file. HEALPix is exactly equal-area, so its sizes
# are closed form and an area of interest cannot move them. CopernicusDEM's
# level-0 cells are 1° lon/lat boxes whose area falls off as cos(latitude), so
# it is the system where an area of interest has to move them.

module SizingTests

using Test
using DiscreteGlobalGrids
import DiscreteGlobalGrids as DGG
import GeometryOpsCore as GOCore
import DimensionalData as DD
import Extents
import GlobalRegridding as GR
import GridInterface

const HP = HEALPixSystem()
const COP = DGG.CopernicusDEMSystem(90)
# The default manifold is the `Spherical()` GeometryOpsCore constructs; its
# radius is read from the manifold, never written here.
const DEFAULT = GOCore.Spherical()
const R = GOCore.best_manifold(HP).radius
const UNIT = GOCore.Spherical(; radius = 1.0)
const HP1 = HEALPixSystem(; manifold = UNIT)

_axis(D, centres, step) = D(DD.Sampled(collect(centres); span = DD.Regular(step),
    sampling = DD.Intervals(DD.Center()), order = DD.ForwardOrdered()))

function globalraster(step)
    lon = (-180 + step / 2):step:180
    lat = (-90 + step / 2):step:90
    return DD.DimArray([x + y for x in lon, y in lat],
        (_axis(DD.X, lon, step), _axis(DD.Y, lat, step)))
end

@testset "cellsize is the cell's own width, in the manifold's radius" begin
    # HEALPix level `l` is exactly 12·4^l cells of 4π/(12·4^l) steradians each.
    for l in (0, 3, 9)
        @test cellsize(HP, l) ≈ sqrt(4pi / (12 * 4^l)) * R
    end
    # A grid and its `(system, level)` spelling are the same grid.
    @test cellsize(levelgrid(HP, 4)) == cellsize(HP, 4)
    # This is GridInterface's `cellsize`, in the grid's own length unit.
    @test cellsize === GridInterface.Geometry.cellsize
    @test GridInterface.Geometry.cellsize(levelgrid(HP, 4)) == cellsize(HP, 4)
end

@testset "the manifold is the unit of length" begin
    # The default is GeometryOpsCore's own `Spherical()`, for a system and for a
    # `RasterGrid` alike, so a raster and a grid regrid without being told.
    # Nothing here names a radius of its own.
    @test !isdefined(DGG, :EARTH) && !isdefined(GR, :EARTH)
    @test R == DEFAULT.radius
    for sys in (DGG.systems()..., COP, DGG.AuthalicSystem(DGG.IGeo7System()))
        @test GOCore.best_manifold(sys) === DEFAULT
        @test GOCore.best_manifold(levelgrid(sys, 1)) === DEFAULT
    end
    @test GOCore.best_manifold(GR.RasterGrid(globalraster(10.0))) === DEFAULT
    @test GOCore.best_manifold(GR.RasterGrid(globalraster(10.0); manifold = UNIT)) === UNIT

    # Another manifold changes the units and nothing else: areas scale by
    # `radius²`, widths by `radius`, and the cells, points and extents are the
    # same cells, points and extents.
    g, g1 = levelgrid(HP, 3), levelgrid(HP1, 3)
    @test GOCore.best_manifold(HP1) === UNIT === GOCore.best_manifold(g1)
    c = cell_id(g, 17)
    @test cell_area(g1, c) ≈ 4pi / ncells(g1)
    @test cell_area(g, c) ≈ R^2 * cell_area(g1, c)
    @test cellsize(HP1, 3) * R ≈ cellsize(HP, 3)
    @test cell_centroid(g, c) == cell_centroid(g1, c)
    @test cell_extent(g, c) == cell_extent(g1, c)
    @test cell_boundary(g, c) == cell_boundary(g1, c)
    # A width is in the system's own unit, so the same angle picks the same level.
    @test levelfor(HP1, 25_000 / R) == levelfor(HP, 25_000) == 8
    # A grid target is compared by angle, whatever sphere it lies on.
    @test levelfor(HP, g1) == levelfor(HP1, g) == 3

    # A grid derived from another lies on its parent's manifold, and its
    # measures are in the same units. The generic ring area scales too.
    for sys in (HP1, DGG.H3System(; manifold = UNIT), DGG.AuthalicSystem(DGG.IGeo7System(; manifold = UNIT)))
        grid = levelgrid(sys, 1)
        sub = PartialGrid(sys, 1, [cell_id(grid, i) for i in 1:5])
        set = MultiLevelSet(sys, Extents.Extent(X = (0.0, 20.0), Y = (0.0, 20.0)); level = 1)
        child = descendant_grid(sys, cell_id(levelgrid(sys, 0), 1), 1)
        for derived in (grid, sub, set, child, GridInterface.dual(levelgrid(sys, 0)))
            @test GOCore.best_manifold(derived) === UNIT
        end
        @test cell_area(sub, cell_id(sub, 1)) == cell_area(grid, cell_id(grid, 1))
    end
    cop1 = DGG.CopernicusDEMSystem(90; manifold = UNIT)
    @test GOCore.best_manifold(levelgrid(cop1, 0)) === UNIT
    @test cell_area(levelgrid(COP, 0), LevelCell(0, 100)) ≈ R^2 * cell_area(levelgrid(cop1, 0), LevelCell(0, 100))
    # Every registered system, analytic area or ring area, scales the same way.
    for sys in DGG.systems()
        gd, gu = levelgrid(sys, 1), levelgrid(typeof(sys)(; manifold = UNIT), 1)
        @test cell_area(gd, cell_id(gd, 3)) ≈ R^2 * cell_area(gu, cell_id(gu, 3))
        @test sum(cell_area(gu, cell_id(gu, i)) for i in 1:ncells(gu)) ≈ 4pi rtol = 1e-3
    end
    h, h1 = levelgrid(DGG.H3System(), 1), levelgrid(DGG.H3System(; manifold = UNIT), 1)
    @test sum(cell_area(h1, cell_id(h1, i)) for i in 1:ncells(h1)) ≈ 4pi
    @test cell_area(h, cell_id(h, 9)) ≈ R^2 * cell_area(h1, cell_id(h1, 9))

    # A raster handed over as data has no unit of its own and takes the grid's;
    # one written out as a `RasterGrid` keeps its own, and a mismatch is refused.
    r10 = globalraster(10.0)
    @test length(DGG.regrid(r10; to = levelgrid(HP1, 1))) == ncells(levelgrid(HP1, 1))
    @test parent(DGG.regrid(r10; to = levelgrid(HP1, 1))) ≈ parent(DGG.regrid(r10; to = levelgrid(HP, 1)))
    @test_throws "one manifold" DGG.regrid(r10; to = levelgrid(HP1, 1), from = GR.RasterGrid(r10))

    # Systems on different spheres are different systems, and say so.
    @test HP != HP1 && HP == HEALPixSystem()
    @test sprint(show, HP) == "HEALPixSystem()"
    @test sprint(show, HP1) == "HEALPixSystem(; manifold = Spherical(; radius = 1.0))"
end

@testset "levelfor takes the level bracketing the target" begin
    r = globalraster(1.0)
    # A 1° raster's median cell is the box at ±45°, ~93.5 km on a side. That
    # falls between HEALPix level 7 (~51 km) and level 6 (~102 km) and is the
    # nearer to level 6 in ratio; either neighbouring level is a factor of two
    # off.
    @test levelfor(HP, r) == 6
    @test cellsize(HP, 7) < cellsize(GR.RasterGrid(r)) < cellsize(HP, 6)
    # A width and a raster of that size choose the same level, and a
    # level's own size chooses that level back.
    @test levelfor(HP, cellsize(GR.RasterGrid(r))) == 6
    for l in (2, 6, 11)
        @test levelfor(HP, cellsize(HP, l)) == l
    end
end

const ARCTIC = Extents.Extent(X = (-10.0, 10.0), Y = (75.0, 85.0))
const EQUATOR = Extents.Extent(X = (-10.0, 10.0), Y = (-5.0, 5.0))

@testset "an area of interest moves the size where cell area varies" begin
    arctic, equator = ARCTIC, EQUATOR
    # 1° boxes shrink as cos(latitude): ~111 km at the equator and ~47 km at
    # 80° N, against a ~93.5 km global median (the box at ±45°).
    @test cellsize(COP, 0; over = arctic) < 0.6 * cellsize(COP, 0)
    @test cellsize(COP, 0; over = equator) > 1.1 * cellsize(COP, 0)
    # Equal-area cells cannot move, so the same calls on HEALPix return the
    # global number exactly: the area of interest selects cells, it does not
    # measure itself.
    @test cellsize(HP, 5; over = arctic) == cellsize(HP, 5)
    @test cellsize(HP, 5; over = equator) == cellsize(HP, 5)
end

# A 1° lon/lat box at latitude φ has area (π/180)^2·cos φ steradians, so the
# HEALPix level nearest a box centred on φ follows from cos φ alone.
boxlevel(φ) = argmin(l -> abs(log(4pi / (12 * 4^l)) - log((pi / 180)^2 * cosd(φ))), 0:29)

@testset "levelfor measures a spatial target within the area of interest" begin
    r = globalraster(1.0)
    grid = levelgrid(COP, 0)
    # The arctic boxes are ~47 km across and the equatorial ones ~111 km, one
    # HEALPix level apart, and each region takes the level its own boxes want.
    @test boxlevel(80) == 7 > boxlevel(0) == 6
    @test levelfor(HP, r; over = ARCTIC) == 7
    @test levelfor(HP, r; over = EQUATOR) == 6
    @test levelfor(HP, grid; over = ARCTIC) == 7
    @test levelfor(HP, grid; over = EQUATOR) == 6
    # A regrid-side spelling of the same cells — the raster's grid, or the
    # grid chunked at another level — agrees with the raster and grid spellings.
    for space in (GR.RasterGrid(r), GridInterface.mockchunks(grid, DGG.Hierarchy.LevelChunks(0)))
        @test levelfor(HP, space; over = ARCTIC) == 7
        @test levelfor(HP, space; over = EQUATOR) == 6
    end
    # `cellsize` is not extended to types this package does not own: a raster
    # is measured as its grid, by GridInterface's own method.
    for T in (typeof(r), typeof(GR.RasterGrid(r)))
        @test parentmodule(which(cellsize, Tuple{T}).module) === GridInterface
    end
    # A chunked wrapper reads the grid it wraps, with an area of interest and without.
    chunked = GridInterface.mockchunks(grid, DGG.Hierarchy.LevelChunks(0))
    @test cellsize(chunked; over = ARCTIC) == cellsize(grid; over = ARCTIC)
    @test cellsize(chunked) == cellsize(grid)
end

@testset "a target given as a width has one size everywhere" begin
    r = globalraster(1.0)
    for over in (ARCTIC, EQUATOR)
        @test levelfor(HP, 25_000; over) == levelfor(HP, 25_000) == 8
        @test levelfor(HP, cellsize(GR.RasterGrid(r)); over) == levelfor(HP, cellsize(GR.RasterGrid(r))) == 6
    end
    # Without an area of interest the global median still decides.
    @test levelfor(HP, r) == levelfor(HP, GR.RasterGrid(r)) == 6
end

@testset "an area of interest the target misses is an error" begin
    step = 1.0
    lon = (-180 + step / 2):step:180
    lat = (step / 2):step:90
    north = DD.DimArray([x + y for x in lon, y in lat],
        (_axis(DD.X, lon, step), _axis(DD.Y, lat, step)))
    south = Extents.Extent(X = (-10.0, 10.0), Y = (-60.0, -50.0))
    @test_throws ArgumentError levelfor(HP, north; over = south)
    @test_throws "the target does not meet the area of interest" levelfor(
        HP, north; over = south)
    @test levelfor(HP, north; over = ARCTIC) == 7
end

@testset "AOI sizing samples the subset's stored cells" begin
    world = Extents.Extent(X = (-180.0, 180.0), Y = (-90.0, 90.0))
    grid = levelgrid(HP, 10)
    sub = PartialGrid(HP, 10, [cell_id(grid, 1)])
    @test length(cell_ids(sub, Intersects(world))) == 1
    @test cellsize(sub; over = world) == cellsize(sub)
    @test cellsize(GridInterface.mockchunks(sub, DGG.Hierarchy.LevelChunks(0)); over = world) ==
          cellsize(sub)
    @test levelfor(HP, sub; over = world) == 10

    band = PartialGrid(COP, 0, cell_ids(levelgrid(COP, 0), Intersects(ARCTIC)))
    @test cellsize(band; over = world) == cellsize(band)
    @test_throws "no cell of the grid meets" cellsize(band; over = EQUATOR)

    many = CellVector(levelgrid(HP, 4))[1:400]
    partial = PartialGrid(many)
    chosen = setdiff(1:length(many), DGG._sampleindices(length(many), 4))[end]
    point = cell_centroid(partial, many[chosen])
    cap = DGG.GO.UnitSpherical.SphericalCap(point, 1e-8)
    sampled = DGG._aoicells(partial, cap, 4)
    @test many[chosen] in sampled
    @test all(in(cell_ids(partial, Intersects(cap))), sampled)
    @test cellsize(partial; over = cap, samples = 4) == cellsize(partial)
end

end # module SizingTests
