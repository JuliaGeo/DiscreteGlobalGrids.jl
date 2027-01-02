# HEALPix system tests:
#
#   1. ORACLE. Codecs, point location, and pixel centers are checked
#      against Healpix.jl, an independent implementation of the same standard:
#      The implementation itself never calls Healpix.jl — `src/systems/HEALPix/`
#      is pure Julia, so Healpix.jl provides an independent oracle.
#
#      Sample coverage. The pixel-indexed suites iterate `pixel_sample`,
#      which is EXHAUSTIVE only at the levels whose whole pixel count fits under
#      the cap it is called with, and a seeded, reproducible draw of that many
#      pixels above it. At the default cap of 64 that means levels 0 (12 pixels)
#      and 1 (48) are every pixel and levels 2 (192) through 6 (49,152) are a
#      64-pixel draw — about 0.13% of level 6. A larger cap moves the cutover
#      up: at `n = 512` (the subtree-cap suite) levels 0-2 are exhaustive and
#      3-6 are sampled. So read these as a fixed, re-runnable cross-section of a
#      level, not as a proof over it. Where a property IS checked over a whole
#      level or a whole subtree the testset iterates the range directly —
#      `neighbours`, the level sums in `cell_area`, `the full sphere is
#      partitioned`, and the border walk's brute-force comparison.
#
#   2. CONTRACT. GridInterface's conformance suites (`GridInterfaceConformance`),
#      with default kwargs.
#
#   3. STRUCTURAL. The things the oracle has no opinion about because they are
#      this package's own design: the exact subtree cap's covering margin, the
#      Morton border walk, the `Edge()` restriction, and the 0-based/1-based
#      conventions.
#
# `test/runtests.jl` includes this file; it also runs standalone:
#     julia --project=test --startup-file=no test/systems/HEALPix/runtests.jl

module HEALPixSystemTests

using Test
using Random

using DiscreteGlobalGrids
import DiscreteGlobalGrids as DGG
using DiscreteGlobalGrids: cell_geometry
const HP = DiscreteGlobalGrids.HEALPix

include("../../conformance_helpers.jl")
using .ConformanceHelpers: conformance_grid, conformance_system

import GeometryOps as GO
const US = GO.UnitSpherical

# The independent implementation. Note the capitalisation: `Healpix` is the
# registered package, `HP` is this package's own submodule.
import Healpix

const SYS = HP.HEALPixSystem()
# Closed-form solid angles are asserted on the unit sphere: a system built on
# `Spherical(; radius = 1.0)` reports `cell_area` in steradians. The default
# manifold's scaling by `radius²` is pinned in `test/interface/sizing.jl`.
const SYS1 = HP.HEALPixSystem(; manifold = DGG.GOCore.Spherical(; radius = 1.0))

# The eager references: `border`/`interior` over a rooted subtree, collected.
eager_border(sys, c, l; kw...) =
    collect(DGG.border(DGG.descendant_grid(sys, c, l); cells = true, kw...))
eager_interior(sys, c, l; kw...) =
    collect(DGG.interior(DGG.descendant_grid(sys, c, l); cells = true, kw...))

"""
A deterministic pixel sample: ALL `12 * 4^level` pixels when the level fits
under `n`, a seeded draw of at most `n` of them when it does not.

The cutover is per-`n`, and worth knowing before reading any "checked at levels
0-6" claim as exhaustive. At the default `n = 64` it is every pixel at level 0
(12) and level 1 (48), and a draw from level 2 (192) up — 64 of 49,152, about
0.13%, at level 6. Callers passing a larger `n` push the cutover up
correspondingly. The draw is `unique`d before sorting, so it can return fewer
than `n` ids.
"""
function pixel_sample(level::Integer, n::Integer = 64)
    npix = 12 * 4^level
    npix <= n && return collect(0:(npix - 1))
    rng = MersenneTwister(911_017 + level)
    return sort!(unique(rand(rng, 0:(npix - 1), n)))
end

@testset "HEALPix system (T6)" begin

# =========================================================================
# 1. Oracle: the codecs against Healpix.jl
# =========================================================================

@testset "codecs vs Healpix.jl" begin
    for level in 0:6
        nside = 1 << level
        res = Healpix.Resolution(nside)
        @testset "level $level (nside $nside)" begin
            for p in pixel_sample(level)
                # nested -> xyf, and back
                mine = HP.nested_to_xyf(p, nside)
                @test mine == Healpix.pix2xyfNest(res, p + 1)
                @test HP.xyf_to_nested(mine..., nside) == p

                # nested <-> ring. Healpix.jl numbers pixels 1-based in BOTH
                # schemes; ours is 0-based nested and 1-based ring, so exactly
                # one `+ 1` appears here and it is on the nested side.
                r = HP.nested_to_ring(p, nside)
                @test r == Healpix.nest2ring(res, p + 1)
                @test HP.ring_to_nested(r, nside) == p

                # ring -> xyf, and back
                rxyf = HP.ring_to_xyf(r, nside)
                @test rxyf == Healpix.pix2xyfRing(res, r)
                @test HP.xyf_to_ring(rxyf..., nside) == r
                @test HP.xyf_to_ring(mine..., nside) == r
            end
        end
    end
end

@testset "codecs at a deep level" begin
    # The Int64 codec well past anything exhaustive, to catch a shift that only
    # overflows when the Morton code is wide.
    for level in (12, 20, 29)
        nside = 1 << level
        npix = 12 * Int64(4)^level
        rng = MersenneTwister(4242 + level)
        for _ in 1:64
            p = rand(rng, 0:(npix - 1))
            ix, iy, f = HP.nested_to_xyf(p, nside)
            @test 0 <= ix < nside && 0 <= iy < nside && 0 <= f <= 11
            @test HP.xyf_to_nested(ix, iy, f, nside) == p
        end
    end
    # Healpix.jl agrees at level 12 too (its own Resolution tops out at 29).
    let level = 12, nside = 1 << level, res = Healpix.Resolution(nside)
        rng = MersenneTwister(99)
        for _ in 1:64
            p = rand(rng, 0:(12 * 4^level - 1))
            @test HP.nested_to_xyf(p, nside) == Healpix.pix2xyfNest(res, p + 1)
            @test HP.nested_to_ring(p, nside) == Healpix.nest2ring(res, p + 1)
        end
    end
end

# =========================================================================
# 2. Oracle: point location and centres
# =========================================================================

# Points deliberately placed ON a cell boundary: the poles, the antimeridian,
# the ±2/3 belt boundaries where `point_to_xyf` switches branch, and the 0.99
# cancellation-guard latitude.
BELT = asind(2 / 3)
GUARD = asind(0.99)
DEGENERATE_POINTS = [
    (0.0, 90.0), (0.0, -90.0), (180.0, 0.0), (-180.0, 0.0), (0.0, 0.0),
    (45.0, BELT), (45.0, -BELT), (123.0, GUARD), (-77.0, -GUARD),
    (359.9, 89.99), (0.0, BELT + 1e-9), (0.0, BELT - 1e-9)]

@testset "cellat vs Healpix.vec2pixNest (interior points)" begin
    # `vec2pixNest`, not `ang2pixNest`, is the sharp oracle: it takes the same
    # Cartesian point as the package implementation, so both see
    # bit-identical input and no difference can be blamed on the (lon, lat)
    # conversion. Points in the interior of a cell must agree exactly.
    rng = MersenneTwister(20260813)
    sample = [(360 * rand(rng) - 180, asind(2 * rand(rng) - 1)) for _ in 1:400]
    for level in 0:8
        res = Healpix.Resolution(1 << level)
        grid = levelgrid(SYS, level)
        @testset "level $level" begin
            for (lon, lat) in sample
                p = US.UnitSphereFromGeographic()((lon, lat))
                expected = Healpix.vec2pixNest(res, p[1], p[2], p[3]) - 1
                @test HP.point_to_nested(p, level) == expected
                @test cellat(grid, p) == localindex(grid, LevelCell(level, expected))
            end
        end
    end
end

@testset "cellat on cell boundaries: deterministic, incident, self-consistent" begin
    # A point exactly on a shared boundary is legitimately contained by every
    # cell that meets there, so "which one" is a TIE, and the interface asks
    # only that the answer be deterministic and documented — not that it match
    # another implementation. Healpix.jl breaks two of these ties the other way:
    # (1, 0, 0) and (45°, -asin(2/3)) are exact 4-way lattice corners, and both
    # libraries are self-consistent (each maps its own chosen pixel's centre
    # back to that pixel). So this asserts the properties that are actually
    # contractual, and does NOT assert equality with Healpix.jl.
    for level in 0:8
        grid = levelgrid(SYS, level)
        for (lon, lat) in DEGENERATE_POINTS
            p = US.UnitSphereFromGeographic()((lon, lat))
            i = cellat(grid, p)
            @test i isa Int                               # an index of the grid
            c = cell_id(grid, i)
            @test DGG.level(c) == level
            @test cellat(grid, p) == i                    # deterministic
            @test globalindex(grid, c) !== nothing       # a real cell of the grid
            # The point lies inside the selected cell's extent, and that cell's
            # center round-trips through `cellat`.
            cap = descendant_extent(SYS, c)
            @test US.spherical_distance(cap.point, p) <= cap.radius
            @test cellat(grid, cell_centroid(grid, c)) == i
        end
    end
end

@testset "cellat vs Healpix.ang2pixNest (lon/lat entry point)" begin
    # The (lon, lat) wrapper against Healpix.jl's own (θ, φ) entry point. Only
    # the random sample: a point placed exactly on a pixel boundary is a tie
    # that the two paths' different roundings of `z` may break differently, and
    # that is a property of input conversion, not point-location behavior. Ties
    # are covered above, where both sides get the identical Cartesian point.
    rng = MersenneTwister(31337)
    for level in 0:8
        res = Healpix.Resolution(1 << level)
        grid = levelgrid(SYS, level)
        for _ in 1:200
            lon = 360 * rand(rng) - 180
            lat = asind(2 * rand(rng) - 1)
            expected = Healpix.ang2pixNest(res, deg2rad(90 - lat), deg2rad(mod(lon, 360))) - 1
            @test cellat(grid, lon, lat) == localindex(grid, LevelCell(level, expected))
        end
    end
end

@testset "cell_centroid vs Healpix.pix2vecNest" begin
    # Every pixel at levels 0-1, where the whole level fits under the default
    # `pixel_sample` cap of 64; a seeded 64-pixel draw at levels 2-6. See
    # `pixel_sample` for the cutover.
    worst = 0.0
    for level in 0:6
        nside = 1 << level
        res = Healpix.Resolution(nside)
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level)
            mine = cell_centroid(grid, LevelCell(level, p))
            theirs = Healpix.pix2vecNest(res, p + 1)
            worst = max(worst, maximum(abs.(Tuple(mine) .- Tuple(theirs))))
        end
    end
    @info "cell_centroid vs Healpix.pix2vecNest: worst coordinate deviation" worst
    @test worst < 1e-14
end

@testset "cell corners vs Healpix.boundariesRing" begin
    # The four CORNERS of the ring, in the same (north, west, south, east)
    # order `boundariesRing` emits. `cell_boundary` densifies each edge into
    # `BOUNDARY_SEGMENTS` segments, so the corners are every 8th vertex.
    step = HP.BOUNDARY_SEGMENTS
    worst = 0.0
    for level in 2:6
        nside = 1 << level
        res = Healpix.Resolution(nside)
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 32)
            mine = cell_boundary(grid, LevelCell(level, p))
            @test length(mine) == 4 * step
            # (4, 3) matrix, one row per corner
            theirs = Healpix.boundariesRing(res, Healpix.nest2ring(res, p + 1), 1, Float64)
            for k in 1:4
                corner = mine[1 + (k - 1) * step]
                worst = max(worst, maximum(abs.(Tuple(corner) .- Tuple(theirs[k, :]))))
            end
        end
    end
    @info "cell corners vs Healpix.boundariesRing: worst coordinate deviation" worst
    @test worst < 1e-14
end

@testset "densified edge points lie on the true chart edge" begin
    # The densification is not an interpolation of the corners: every vertex is
    # the chart evaluated at a lattice-fraction point, so it is ON the true
    # pixel edge, not on the chord. Checked by evaluating the chart directly.
    for level in (0, 2, 5)
        nside = 1 << level
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 16)
            ix, iy, f = HP.nested_to_xyf(p, nside)
            ring = cell_boundary(grid, LevelCell(level, p))
            @test ring == HP._perimeter_points(ix, iy, f, nside, HP.BOUNDARY_SEGMENTS)
            @test all(q -> abs(hypot(q[1], q[2], q[3]) - 1) < 1e-15, ring)
        end
    end
end

@testset "shared edges are bit-identical between neighbours" begin
    # What makes the tessellation exact rather than merely consistent: a
    # densification point of one pixel is the SAME Float64 triple in its
    # neighbour's ring. Checked within a face, where the two pixels share the
    # chart and the argument arithmetic must agree bitwise.
    #
    # Hashing raw boundary points is safe here, which is not true everywhere:
    # S2 and ISEA4R must normalise through a `vkey` because a coordinate of
    # `-0.0` is `==` but not `isequal` to `0.0`, so a hashed container splits a
    # coincident pair. HEALPix emits no signed zero at level 4, and these tests
    # use face-interior cells. S2 normalizes its signed-zero coordinates.
    level = 4
    nside = 1 << level
    grid = levelgrid(SYS, level)
    shared = 0
    for ix in 1:6, iy in 1:6
        a = LevelCell(level, HP.xyf_to_nested(ix, iy, 0, nside))
        b = LevelCell(level, HP.xyf_to_nested(ix - 1, iy, 0, nside))
        ra = Set(cell_boundary(grid, a))
        rb = Set(cell_boundary(grid, b))
        common = intersect(ra, rb)
        # the shared edge contributes its BOUNDARY_SEGMENTS start points plus
        # the far corner, which is the next edge's start in the other ring
        @test length(common) >= HP.BOUNDARY_SEGMENTS
        shared += length(common)
    end
    @test shared > 0
end

# =========================================================================
# 3. Structural: id conventions
# =========================================================================

@testset "0-based nested ids, 1-based indices" begin
    for level in (0, 1, 4)
        grid = levelgrid(SYS, level)
        @test ncells(grid) == 12 * 4^level
        @test cell_id(grid, 1) == LevelCell(level, 0)          # index 1 -> id 0
        @test cell_id(grid, ncells(grid)) == LevelCell(level, 12 * 4^level - 1)
        @test rawid(cell_id(grid, 1)) == 0
        for i in (1, 7, ncells(grid))
            @test globalindex(grid, cell_id(grid, i)) == i
        end
        # A cell from another level is simply not in this grid.
        @test globalindex(grid, LevelCell(level + 1, 0)) === nothing
        # An id no pixel has is not in it either.
        @test globalindex(grid, LevelCell(level, 12 * 4^level)) === nothing
        @test globalindex(grid, LevelCell(level, -1)) === nothing
        @test_throws BoundsError cell_id(grid, 0)
        @test_throws BoundsError cell_id(grid, ncells(grid) + 1)
    end
end

@testset "ring convertid round-trip" begin
    @test first(cellidtypes(SYS)) === LevelCell
    @test cellidtypes(SYS) == (LevelCell, HP.HEALPixRingCell)
    for level in 0:5
        nside = 1 << level
        res = Healpix.Resolution(nside)
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 32)
            c = LevelCell(level, p)
            r = convertid(HP.HEALPixRingCell, SYS, c)
            @test DGG.level(r) == level
            # 1-BASED on the ring side: equal to Healpix.jl's own ring number.
            @test rawid(r) == Healpix.nest2ring(res, p + 1)
            @test convertid(LevelCell, SYS, r) == c
            @test convertid(LevelCell, SYS, c) === c
            # A ring-named cell still finds its index in the nested grid.
            @test globalindex(grid, r) == globalindex(grid, c)
        end
        # A ring id outside the grid answers `nothing`, not an error: the
        # conversion would throw, so the range guard has to run before it.
        npix = 12 * 4^level
        @test globalindex(grid, HP.HEALPixRingCell(level, 0)) === nothing
        @test globalindex(grid, HP.HEALPixRingCell(level, npix + 1)) === nothing
        @test globalindex(grid, HP.HEALPixRingCell(level, -5)) === nothing
        @test globalindex(grid, HP.HEALPixRingCell(level + 1, 1)) === nothing
        # ... and one that IS in range still resolves.
        @test globalindex(grid, HP.HEALPixRingCell(level, npix)) !== nothing
    end
end

# =========================================================================
# 4. Structural: hierarchy arithmetic
# =========================================================================

@testset "hierarchy arithmetic" begin
    @test length(rootcells(SYS)) == 12
    @test issorted(rootcells(SYS))
    @test levels(SYS) == 0:29
    @test last(levels(SYS)) == 29
    @test has_sorted_subtrees(SYS)
    @test maxneighbors(SYS) == 8
    @test maxneighbors(SYS, Vertex()) == 8
    @test maxneighbors(SYS, Edge()) == 4

    @test_throws ArgumentError parent(SYS, LevelCell(0, 0))
    @test_throws ArgumentError children(SYS, LevelCell(29, 0))
    @test_throws ArgumentError levelgrid(SYS, -1)
    @test_throws ArgumentError levelgrid(SYS, 30)

    for level in 0:4, p in pixel_sample(level, 24)
        c = LevelCell(level, p)
        kids = children(SYS, c)
        @test length(kids) == 4                    # always 4: no pentagons here
        @test kids == [LevelCell(level + 1, 4p + k) for k in 0:3]
        @test all(k -> parent(SYS, k) == c, kids)
        # `ancestor` in one shift agrees with walking `parent`
        walked = c
        for l in (level - 1):-1:0
            walked = parent(SYS, walked)
            @test ancestor(SYS, c, l) == walked
        end
        @test ancestor(SYS, c, level) == c
        @test_throws ArgumentError ancestor(SYS, c, level + 1)
    end
end

@testset "descendant_range is exact and hole-free" begin
    for level in 0:3, p in pixel_sample(level, 16)
        c = LevelCell(level, p)
        @test descendant_range(SYS, c, level) == (p + 1):(p + 1)
        @test_throws ArgumentError descendant_range(SYS, c, level - 1)
        for d in 1:3
            target = level + d
            r = descendant_range(SYS, c, target)
            grid = levelgrid(SYS, target)
            @test length(r) == 4^d
            # Every index in the range is a descendant, and every descendant
            # is in the range — the two-sided contract.
            actual = [globalindex(grid, x) for x in descendants(SYS, c, target)]
            @test sort(actual) == collect(r)
            # `descendants` reads consecutive ids off the range rather than
            # recursing on `children`; both must agree, and it must be sorted.
            ds = descendants(SYS, c, target)
            @test issorted(ds)
            @test ds == [LevelCell(target, i - 1) for i in r]
            @test all(x -> ancestor(SYS, cell_id(grid, x), level) == c, r)
        end
        # Sibling ranges tile the parent's, in order.
        if level < 3
            kid_ranges = [descendant_range(SYS, k, level + 1) for k in children(SYS, c)]
            @test reduce(vcat, collect.(kid_ranges)) ==
                  collect(descendant_range(SYS, c, level + 1))
        end
    end
end

# =========================================================================
# 5. Structural: the exact subtree cap
# =========================================================================

@testset "corner_cap covers the pixel" begin
    # Sound iff the centre's distance over the whole chart square peaks at a
    # corner. A 65 x 65 lattice plus the 32-sample boundary checks that per
    # pixel: exactly at levels 0-12, within a hundredth of the margin deeper
    # (rounding). Mutants: zero margin fails at 29; a dropped corner, the identity.
    #
    # `pixel_sample(level, 256)`: every pixel at levels 0-2, a seeded draw above.
    # Every face's four corner pixels are added: the chart changes formula there.
    m = 64
    worst_overshoot = -Inf
    worst_excess_exact = -Inf
    worst_excess_deep = -Inf
    max_radius = 0.0
    for level in vcat(0:6, 8, 10, 12, 16, 20, 24, 29)
        nside = 1 << level
        ids = Set(pixel_sample(level, 256))
        for f in 0:11, ix in (0, nside - 1)
            push!(ids, HP.xyf_to_nested(ix, ix, f, nside))
            push!(ids, HP.xyf_to_nested(ix, nside - 1 - ix, f, nside))
        end
        excess = -Inf
        for p in ids
            ix, iy, f = HP.nested_to_xyf(p, nside)
            cap = descendant_extent(SYS, LevelCell(level, p))
            @test cap == DGG.cell_extent(levelgrid(SYS, level), LevelCell(level, p))
            max_radius = max(max_radius, cap.radius)
            centre = HP.pixel_center(ix, iy, f, nside)
            corners = HP.pixel_corners(ix, iy, f, nside)
            dcorner = maximum(q -> US.spherical_distance(centre, q), corners)
            @test cap.radius == nextfloat(dcorner * (1 + HP.CORNER_CAP_MARGIN))
            samples = HP._perimeter_points(ix, iy, f, nside, 8)
            for i in 0:m, j in 0:m
                push!(samples, HP.xyf_to_point((ix + i / m) / nside, (iy + j / m) / nside, f))
            end
            for q in samples
                d = US.spherical_distance(centre, q)
                worst_overshoot = max(worst_overshoot, d - cap.radius)
                excess = max(excess, d / dcorner - 1)
            end
        end
        if level <= 12
            worst_excess_exact = max(worst_excess_exact, excess)
        else
            worst_excess_deep = max(worst_excess_deep, excess)
        end
    end
    @info "corner_cap vs dense chart lattice" worst_overshoot worst_excess_exact worst_excess_deep max_radius
    @test worst_overshoot < 0                 # every sample inside the cap
    @test worst_excess_exact <= 0             # the corner is the maximum
    @test worst_excess_deep < HP.CORNER_CAP_MARGIN / 100
    @test max_radius <= π / 2                 # geodesically convex, as the harness asserts
end

@testset "descendant_extent covers deep descendants" begin
    # The covering law stated directly: descendants many levels down, boundary
    # points in the ANCESTOR's extent. The conformance suite does this on a
    # sample; here it is exhaustive over a whole subtree.
    for (level, p, depth) in ((0, 0, 5), (0, 4, 5), (0, 11, 5), (2, 37, 4), (3, 500, 3))
        c = LevelCell(level, p)
        cap = descendant_extent(SYS, c)
        target = level + depth
        grid = levelgrid(SYS, target)
        worst = -Inf
        for pos in descendant_range(SYS, c, target)
            d = cell_id(grid, pos)
            for q in cell_boundary(grid, d)
                worst = max(worst, US.spherical_distance(cap.point, q) - cap.radius)
            end
            # a descendant's own extent is contained in its ancestor's, too
            dcap = descendant_extent(SYS, d)
            @test US.spherical_distance(cap.point, dcap.point) + dcap.radius <=
                  cap.radius + 1e-12
        end
        @test worst < 0
    end
end

# =========================================================================
# 6. Structural: neighbours
# =========================================================================

@testset "neighbours" begin
    for level in 0:4
        grid = levelgrid(SYS, level)
        npix = 12 * 4^level
        counts = Dict{Int,Int}()
        for p in 0:(npix - 1)
            c = LevelCell(level, p)
            vs = collect(neighbors(grid, c, 1))
            es = collect(neighbors(grid, c, 1; connectivity = Edge()))

            @test eltype(vs) === LevelCell
            @test allunique(vs)
            @test allunique(es)
            @test !(c in vs)
            @test issubset(Set(es), Set(vs))        # Edge() restricts Vertex()
            # `<=` and not `==`, deliberately: the Vertex() degree genuinely
            # varies (6 at every level-0 base pixel, 7 at the 24 degree-3
            # pixels, 8 everywhere else), so 8 is the `maxneighbors` bound
            # restated per cell. The exact distribution is pinned by the
            # `counts` histogram at the end of this testset, which is the real
            # assertion; this line only catches an over-long list.
            @test length(vs) <= 8
            # Edge() IS exactly 4 at every pixel of every level. The only
            # pixels short of eight Moore neighbours are the 24 degree-3 pixels
            # (one missing entry) and the level-0 base pixels (two missing),
            # and every dropped entry is a DIAGONAL — W/N/E/S in the compass
            # tuple, the corner-only directions — never one of the four
            # edge-adjacent SW/NW/NE/SE. So nothing can thin the Edge() cycle.
            @test length(es) == 4
            counts[length(vs)] = get(counts, length(vs), 0) + 1

            # symmetry, both connectivities, exhaustively over the level
            for n in vs
                @test c in collect(neighbors(grid, n, 1))
            end
            for n in es
                @test c in collect(neighbors(grid, n, 1; connectivity = Edge()))
            end
            @test isempty(collect(neighbors(grid, c, 0)))
            @test collect(ring(grid, c, 0)) == [c]
        end
        # The 24 pixels on a degree-3 base-tiling vertex have seven neighbours.
        #
        # Level 0 is its own case, and measured rather than assumed: with
        # nside == 1 a base pixel IS a face, every lattice offset wraps through
        # the face tables, and all twelve come out with exactly six neighbours
        # — the polar faces (0-3, 8-11) losing the `E` and `W` diagonals and
        # the equatorial faces (4-7) losing `N` and `S`. So the base tiling is
        # 6-regular, and the "24 pixels with 7" rule starts at level 1.
        if level == 0
            @test counts == Dict(6 => 12)
        else
            @test counts[7] == 24
            @test counts[8] == npix - 24
            @test length(counts) == 2
        end
    end
end

@testset "neighbour order is CCW seen from outside" begin
    # The rotational-order contract, measured rather than asserted by eye: sum
    # the signed azimuth steps of the neighbour centres around the cell centre.
    # A closed loop winding counter-clockwise seen from outside totals +2π; the
    # raw compass tuple, which runs the other way, totals -2π and is the
    # regression this pins (see `_neighbor_cycle`).
    #
    # `e1 × e2 == centre` is what makes the frame right-handed SEEN FROM
    # OUTSIDE; building it the other way would make every sign below flip and
    # the test would happily pass on a clockwise implementation.
    function basis(c)
        a = abs(c[3]) < 0.9 ? (0.0, 0.0, 1.0) : (1.0, 0.0, 0.0)
        e1 = (a[2] * c[3] - a[3] * c[2], a[3] * c[1] - a[1] * c[3], a[1] * c[2] - a[2] * c[1])
        n = sqrt(sum(e1 .^ 2)); e1 = e1 ./ n
        e2 = (c[2] * e1[3] - c[3] * e1[2], c[3] * e1[1] - c[1] * e1[3], c[1] * e1[2] - c[2] * e1[1])
        return e1, e2
    end
    azim(c, e1, e2, p) = atan(sum((p .- c) .* e2), sum((p .- c) .* e1))
    wrap(d) = (d = mod(d, 2π); d > π ? d - 2π : d)
    function winding(grid, c, cells)
        ctr = Tuple(cell_centroid(grid, c))
        e1, e2 = basis(ctr)
        as = [azim(ctr, e1, e2, Tuple(cell_centroid(grid, x))) for x in cells]
        return sum(wrap(as[mod1(i + 1, length(as))] - as[i]) for i in eachindex(as))
    end

    # Every base face, so polar (0-3, 8-11) and equatorial (4-7) are both
    # covered, and every k=1 ring at several levels.
    for level in 0:3, conn in (Vertex(), Edge())
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 96)
            c = LevelCell(level, p)
            ns = collect(neighbors(grid, c, 1; connectivity = conn))
            length(ns) < 3 && continue
            @test winding(grid, c, ns) ≈ 2π atol = 1e-6
        end
    end
    # Outer rings are wound geometrically; they must come out CCW too.
    for level in (3, 4), k in 2:3
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 24)
            c = LevelCell(level, p)
            shell = collect(ring(grid, c, k))
            length(shell) < 3 && continue
            @test winding(grid, c, shell) ≈ 2π atol = 1e-6
        end
    end
end

@testset "neighbours starts at SW and Edge() preserves the cycle" begin
    # The documented starting direction, read straight off the compass tuple:
    # under Vertex() the first neighbour is the SW entry (tuple slot 1) and the
    # cycle is the tuple reversed; under Edge() it is the same cycle restricted.
    for level in 1:3
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 64)
            c = LevelCell(level, p)
            raw = HP.nested_neighbors(p, level)
            for (conn, slots) in ((Vertex(), (1, 8, 7, 6, 5, 4, 3, 2)),
                                  (Edge(), (1, 7, 5, 3)))
                expected = [LevelCell(level, raw[m]) for m in slots if raw[m] >= 0]
                @test collect(neighbors(grid, c, 1; connectivity = conn)) == expected
            end
            # Edge() is Vertex() with entries removed, order preserved.
            vs = collect(neighbors(grid, c, 1))
            es = collect(neighbors(grid, c, 1; connectivity = Edge()))
            @test es == filter(in(Set(es)), vs)
        end
    end
end

@testset "Edge() neighbours share an edge, corner-only ones share a point" begin
    # This test identifies which four of the eight vertex neighbours share edges.
    # Every other property asserted in this section — Edge() ⊆ Vertex(),
    # allunique, symmetry, cardinality, CCW winding, and even the slot-tuple
    # test above, which reads its expectation from the same literal it is
    # checking and so restates rather than checks it — is satisfied just as
    # happily by the WRONG cycle `(2, 4, 6, 8)` as by the correct `(1, 7, 5,
    # 3)`. A HEALPix pixel is a diamond rotated 45° against the lattice, so the
    # compass entries whose labels LOOK like edge directions (W, N, E, S) are
    # the corner-only ones; only geometry can tell the two apart.
    #
    # So measure it: an `Edge()` neighbour must share a whole densified edge
    # with the cell, a corner-only neighbour (`Vertex()` minus `Edge()`)
    # exactly one lattice point.
    #
    # The comparison is an exact `Set` intersection of the two `cell_boundary`
    # vectors, which is legitimate because shared lattice points come out
    # BIT-identical — that is what "shared edges are bit-identical between
    # neighbours" above establishes, and it holds where both pixels share a
    # face and therefore the same chart arithmetic. Hence the restriction to
    # FACE-INTERIOR pixels (`1 <= ix, iy <= nside - 2`), whose entire 3x3
    # neighbourhood lies on the one face; across a seam the two sides evaluate
    # different closed forms and bit-identity is not guaranteed.
    checked = 0
    for level in 2:4
        nside = 1 << level
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 64)
            ix, iy, _ = HP.nested_to_xyf(p, nside)
            (1 <= ix <= nside - 2 && 1 <= iy <= nside - 2) || continue
            c = LevelCell(level, p)
            ring_c = Set(cell_boundary(grid, c))
            vs = collect(neighbors(grid, c, 1))
            es = collect(neighbors(grid, c, 1; connectivity = Edge()))
            # face-interior, so nothing is missing from either list
            @test length(vs) == 8
            @test length(es) == 4
            for n in es
                shared = intersect(ring_c, Set(cell_boundary(grid, n)))
                @test length(shared) >= 2                       # an EDGE, not a point
                # and in fact the whole edge: its BOUNDARY_SEGMENTS start
                # points plus the far corner, which the other ring supplies.
                @test length(shared) == HP.BOUNDARY_SEGMENTS + 1
            end
            for n in setdiff(vs, es)
                shared = intersect(ring_c, Set(cell_boundary(grid, n)))
                @test length(shared) == 1                       # a single CORNER
            end
            checked += 1
        end
    end
    @test checked > 0        # the face-interior filter did not empty the loop
end

@testset "ring 1 starts where the docstring says" begin
    # ORACLE PIN on the documented START of the rotational order.
    #
    # The neighbouring testsets check the CYCLE (CCW winding, Edge() preserving
    # the cycle, the slot tuple), and the conformance harness's winding law is
    # start-invariant by construction — every rotation of a CCW cycle is still
    # a CCW cycle. So the START itself is documented and otherwise unpinned,
    # and a rotation would pass everything while silently rotating the weight
    # vector of any stencil that has baked "slot 1 is SW" into itself.
    #
    # Values produced by the implementation and checked against the documented
    # rule (the compass cycle from the SW neighbour), not from Healpix.jl,
    # whose `neighbours` has its own ordering.
    grid = levelgrid(SYS, 3)
    c = cell_id(grid, 100)
    @test rawid(c) == 99
    @test [rawid(x) for x in neighbors(grid, c, 1)] ==
          [98, 96, 97, 100, 102, 108, 105, 104]
    # Edge() drops the four diagonals and keeps the survivors in cycle order,
    # starting on the same spoke.
    @test [rawid(x) for x in neighbors(grid, c, 1; connectivity = Edge())] ==
          [98, 97, 102, 105]

    # ORACLE PIN on the OUTER rings' start, which the winding law cannot see
    # either. Ring 2 begins on the SAME spoke ring 1 does — the direction
    # through the SW neighbour, not this cell's own west corner, which is what
    # it used to be. Hand-checked for this cell: ring 1's compass bearings run
    # SW(221.3) S(180) SE(138.7) E(86.7) NE(33.9) N(350.2) NW(326.1) W(273.3),
    # decreasing through one turn, which is counter-clockwise seen from
    # outside and the same sense `cell_boundary` winds in here; ring 2's first
    # entry sits at 198.5, the first bearing counter-clockwise past 221.3.
    @test [rawid(x) for x in ring(grid, c, 2)] ==
          [373, 351, 74, 75, 78, 79, 101, 103, 109, 111, 110, 107, 106, 383, 381, 375]
end

@testset "ring is the tail block of neighbors" begin
    # The composition contract: neighbors(k) is rings 1..k concatenated
    # outward, so ring(k) is exactly the trailing block.
    for level in (2, 3, 4), conn in (Vertex(), Edge())
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 24)
            c = LevelCell(level, p)
            acc = LevelCell[]
            for k in 1:3
                shell = collect(ring(grid, c, k; connectivity = conn))
                append!(acc, shell)
                disc = collect(neighbors(grid, c, k; connectivity = conn))
                @test disc == acc                              # concatenated outward
                @test disc[(end - length(shell) + 1):end] == shell   # tail block
                @test allunique(disc)
                @test !(c in disc)
            end
        end
    end
end

@testset "ring shells and neighbour discs agree" begin
    for level in (2, 3), conn in (Vertex(), Edge())
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 24)
            c = LevelCell(level, p)
            seen = Set{LevelCell}()
            for k in 1:3
                shell = Set(ring(grid, c, k; connectivity = conn))
                @test isempty(intersect(shell, seen))
                union!(seen, shell)
                @test Set(neighbors(grid, c, k; connectivity = conn)) == seen
            end
            @test !(c in seen)
        end
    end
end

# The direct ring must be the walk's, cell for cell and in its order, or decline.
function direct_ring_mismatches(grid, cells, k, conn)
    walk(c) = DGG.Fallbacks._walk_ring!(LevelCell[], grid, c, k, conn, nothing)
    direct = wrong = 0
    for c in cells
        out = LevelCell[c]
        if DGG.shell!(out, grid, c, k, conn)
            direct += 1
            wrong += out != [c; walk(c)]       # appended, `c` kept
        else
            wrong += out != [c]                # declined, untouched
        end
        wrong += ring(grid, c, k; connectivity = conn) != walk(c)
    end
    return direct, wrong
end

@testset "the direct ring is the walk's ring" begin
    for conn in (Vertex(), Edge())
        for l in 0:4, k in 2:4
            grid = levelgrid(SYS, l)
            direct, wrong = direct_ring_mismatches(grid,
                [cell_id(grid, i) for i in 1:ncells(grid)], k, conn)
            @test wrong == 0
            @test (direct > 0) == (2k <= 2^l)
        end
        # Deep: every face's corner pixels, a pixel off each, and random cells.
        l = 12
        grid = levelgrid(SYS, l)
        n = 4^l
        corners = [LevelCell(l, f * n + p) for f in 0:11
                   for p in (0, 1, 3, (n - 1) ÷ 3, 2 * (n - 1) ÷ 3, n - 4, n - 1)]
        rng = Xoshiro(20)
        for k in (2, 5, 16)
            cells = [corners; [cell_id(grid, rand(rng, 1:ncells(grid))) for _ in 1:200]]
            direct, wrong = direct_ring_mismatches(grid, cells, k, conn)
            @test wrong == 0
            @test 200 <= direct < length(cells)
        end
    end
end

# =========================================================================
# 7. Structural: the Morton border walk
# =========================================================================

@testset "the Morton border walk" begin
    for level in 0:2, p in pixel_sample(level, 12)
        c = LevelCell(level, p)
        @test eager_border(SYS, c, level) == [c]
        for depth in 1:5
            target = level + depth
            border = eager_border(SYS, c, target)
            s = 1 << depth
            @test length(border) == 4s - 4
            @test issorted(border) && allunique(border)

            # Against the definition: a descendant is on the border iff it has a
            # neighbour outside the subtree. Computed here by neighbour query,
            # which is precisely what the border walk exists not to do.
            grid = levelgrid(SYS, target)
            inside = Set(descendant_range(SYS, c, target))
            brute = LevelCell[]
            for pos in inside
                d = cell_id(grid, pos)
                any(n -> !(globalindex(grid, n) in inside),
                    neighbors(grid, d, 1)) && push!(brute, d)
            end
            @test border == sort!(brute)
            # and the same answer under Edge() connectivity
            brute_e = LevelCell[]
            for pos in inside
                d = cell_id(grid, pos)
                any(n -> !(globalindex(grid, n) in inside),
                    neighbors(grid, d, 1; connectivity = Edge())) && push!(brute_e, d)
            end
            @test border == sort!(brute_e)
        end
    end
    @test_throws ArgumentError eager_border(SYS, LevelCell(3, 0), 2)
end

# =========================================================================
# 8. Geometry sanity
# =========================================================================

@testset "cell_area is exactly equal-area" begin
    # The override: the closed form, identical for every pixel of a level, and
    # summing to the whole sphere.
    for level in 0:5
        grid = levelgrid(SYS1, level)
        expected = 4π / (12 * 4^level)
        for p in pixel_sample(level, 64)
            @test cell_area(grid, LevelCell(level, p)) == expected
        end
        # Exact in closed form; the running sum carries O(ncells * eps) of
        # accumulation error, which is why the tolerance is not 0.
        @test ncells(grid) * cell_area(grid, cell_id(grid, 1)) ≈ 4π rtol = 1e-15
        total = sum(cell_area(grid, cell_id(grid, i)) for i in 1:ncells(grid))
        @test total ≈ 4π rtol = 1e-10
    end
end

@testset "boundary polygon area approaches the exact area" begin
    # The densified ring is an approximation of the equal-area truth, and this
    # pins how good it is. A POSITIVE signed area is also the orientation
    # check: counter-clockwise seen from outside, as `cell_boundary` requires.
    # The bound is the `BOUNDARY_SEGMENTS = 8` column of the table in
    # `system.jl`; if that constant changes, this number moves with it.
    for level in 0:5
        grid = levelgrid(SYS, level)
        exact = 4π / (12 * 4^level)
        worst = 0.0
        for p in pixel_sample(level, 64)
            poly = cell_geometry(grid, LevelCell(level, p))
            a = GO.area(GO.Spherical(radius = 1.0), poly)
            @test a > 0                       # counter-clockwise from outside
            worst = max(worst, abs(a - exact) / exact)
        end
        @test worst < 3e-3
    end
end

@testset "the full sphere is partitioned by the polygons" begin
    # Total DENSIFIED POLYGON area over a whole level, against 4π: the cells
    # tile the sphere with no gaps or overlaps, to the densification's accuracy.
    for level in (1, 2, 3)
        grid = levelgrid(SYS, level)
        total = sum(GO.area(GO.Spherical(radius = 1.0),
                            cell_geometry(grid, cell_id(grid, i)))
                    for i in 1:ncells(grid))
        @test isapprox(total, 4π; rtol = 3e-3)
    end
end

@testset "cellat inverts cell_centroid everywhere" begin
    for level in 0:5
        grid = levelgrid(SYS, level)
        for p in pixel_sample(level, 256)
            c = LevelCell(level, p)
            @test cellat(grid, cell_centroid(grid, c)) == localindex(grid, c)
        end
    end
end

# =========================================================================
# 9. Contract: the conformance suites, default kwargs
# =========================================================================

@testset "conformance" begin
    for l in (0, 1)
        conformance_grid(levelgrid(SYS, l); name = "HEALPix level $l")
    end
    conformance_system(SYS; levels = (3,), name = "HEALPix")
end

end # @testset "HEALPix system (T6)"

end # module HEALPixSystemTests
