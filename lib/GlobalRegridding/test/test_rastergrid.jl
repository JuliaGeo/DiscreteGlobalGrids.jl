# Raster geometry, orientation, and chunking.

import DimensionalData as DD
import DiskArrays
import ConservativeRegridding as CR
import GridInterface
import GridInterfaceConformance
import GeometryOps: SpatialTreeInterface as STI

const GEOGRAPHIC_TO_UNIT_SPHERE = GO.UnitSpherical.UnitSphereFromGeographic()
const UNIT_SPHERE_TO_GEOGRAPHIC = GO.UnitSpherical.GeographicFromUnitSphere()
geographic_point(lon, lat) = GEOGRAPHIC_TO_UNIT_SPHERE((lon, lat))

# Disk-backed test array with explicit chunking and read counts.
mutable struct CountingChunked{T,N,A<:AbstractArray{T,N}} <: DiskArrays.AbstractDiskArray{T,N}
    data::A
    chunks::DiskArrays.GridChunks{N,NTuple{N,DiskArrays.RegularChunks}}
    reads::Int
end

CountingChunked(a::AbstractArray, cs::Tuple) =
    CountingChunked(a, DiskArrays.GridChunks(a, cs), 0)

Base.size(x::CountingChunked) = size(x.data)
DiskArrays.haschunks(::CountingChunked) = DiskArrays.Chunked()
DiskArrays.eachchunk(x::CountingChunked) = x.chunks
function DiskArrays.readblock!(x::CountingChunked, out, r::AbstractUnitRange...)
    x.reads += 1
    out .= view(x.data, r...)
    return out
end

# Equivalent global 8×4 rasters with different lookup layouts.
raster_lon() = -157.5:45.0:157.5
raster_lat() = -67.5:45.0:67.5

rg_forward() = RasterGrid(DD.DimArray(zeros(8, 4),
    (DD.X(raster_lon()), DD.Y(raster_lat()))))

cellring(space, i) = collect(GI.getpoint(GI.getexterior(getcell(space, i))))

extentcovers(cap::GR.Cap, p) = GR.US._contains(cap, p)
extentcovers(ext, p) = ext.X[1] <= p[1] <= ext.X[2] &&
                        ext.Y[1] <= p[2] <= ext.Y[2] &&
                        ext.Z[1] <= p[3] <= ext.Z[2]

# Rotation-invariant ring key that preserves winding.
function ringkey(space, i)
    r = cellring(space, i)[1:end-1]
    k = argmin([(p[1], p[2], p[3]) for p in r])
    return circshift(r, 1 - k)
end

# Match cells across spaces by centroid.
function same_cells(a, b)
    ncells(a) == ncells(b) || return false
    index = Dict(round.(Tuple(cellcentroid(a, i)), digits = 10) => i for i in 1:ncells(a))
    for j in 1:ncells(b)
        key = round.(Tuple(cellcentroid(b, j)), digits = 10)
        haskey(index, key) || return false
        ringkey(a, index[key]) == ringkey(b, j) || return false
    end
    return true
end

# Direct chart constructions used as references for edge-table fast paths: the
# lattice corners of cell `(i, j)` through the chart itself.

@noinline function reference_corners(space, i, j)
    t = space.native_to_unit_sphere
    function vertex(a, b)
        ex, ey = GR._storagevertex(space, a, b)
        return t((space.xedges[ex], space.yedges[ey]))
    end
    return (vertex(i, j), vertex(i + 1, j), vertex(i + 1, j + 1), vertex(i, j + 1))
end

@noinline function reference_cellring(corners::NTuple{4,USPoint})
    ring = USPoint[]
    for p in corners
        (isempty(ring) || ring[end] != p) && push!(ring, p)
    end
    length(ring) > 1 && ring[end] == ring[1] && pop!(ring)
    push!(ring, ring[1])
    return ring
end

@noinline function reference_cell(space, i)
    a, b = GR._latticeindex(space, GR.cellsubscript(space, i)...)
    return reference_cellring(reference_corners(space, a, b))
end

# Bitwise comparison includes signed zero and NaN payloads.
bitequal(a::USPoint, b::USPoint) = all(a[k] === b[k] for k in 1:3)

@noinline function child_construction_allocated(tree)
    STI.getchild(tree, 1)
    return @allocated STI.getchild(tree, 1)
end

# Wrapper that forces per-point chart evaluation.
struct OpaqueChart end
(::OpaqueChart)(x, y) = geographic_point(x, y)
GR._spherical_step_bounds_radians(::OpaqueChart, dx, dy) =
    (deg2rad(Float64(dx)), deg2rad(Float64(dy)))

# Smooth injective chart whose sine term vanishes at the four outer corners and
# at the old fixed-quarter samples, while intermediate perimeter vertices bow
# well outside that finite sampled cap.
struct InjectiveWarp end
(::InjectiveWarp)(xy) = geographic_point(
    xy[1], xy[2] + 30.0 * sinpi(4.0 * (xy[1] + 50.0) / 100.0))

struct LargeIndexChart end
(::LargeIndexChart)(xy) = geographic_point((xy[1] - 35_000.5) / 1_000, xy[2])

# Sample great-circle edges to test coverage between corners.
function ring_samples(space, i, nseg = 6)
    ring = cellring(space, i)
    out = USPoint[]
    for k in 1:(length(ring)-1)
        p, q = ring[k], ring[k+1]
        for t in range(0, 1; length = nseg + 1)
            v = (1 - t) .* Tuple(p) .+ t .* Tuple(q)
            n = sqrt(sum(v .^ 2))
            n > 0 && push!(out, USPoint(v[1] / n, v[2] / n, v[3] / n))
        end
    end
    return out
end

# Verify every cursor extent covers the declared geodesic boundaries of all its
# leaves, rather than checking only the immediate leaf extent.
function tree_covers_dense(space, node, ancestors = ())
    extent = STI.node_extent(node)
    chain = (ancestors..., extent)
    if STI.isleaf(node)
        for (i, extent) in STI.child_indices_extents(node), p in ring_samples(space, i)
            (extentcovers(extent, p) && all(e -> extentcovers(e, p), chain)) ||
                return false
        end
        return true
    end
    return all(child -> tree_covers_dense(space, child, chain), STI.getchild(node))
end

# Corner-only companion for the existing structural tests.
function tree_covers(space, node, ancestors = ())
    extent = STI.node_extent(node)
    chain = (ancestors..., extent)
    if STI.isleaf(node)
        for (i, extent) in STI.child_indices_extents(node), p in cellring(space, i)
            (extentcovers(extent, p) && all(e -> extentcovers(e, p), chain)) ||
                return false
        end
        return true
    end
    return all(child -> tree_covers(space, child, chain), STI.getchild(node))
end

function chunks_cover_dense(space)
    caps = chunkextents(space)
    return all(GR.US._contains(caps[c], p)
        for c in 1:nchunks(space)
        for i in ownedindices(space, c)
        for p in ring_samples(space, i))
end

@testset "RasterGrid" begin

    @testset "cell geometry" begin
        space = rg_forward()
        sphere = manifold(space)
        oriented = GOCore.Spherical(; radius = 1.0, oriented = true)

        @test ncells(space) == 32
        @test hascellchart(space)
        @test space.native_to_unit_sphere isa GO.UnitSpherical.UnitSphereFromGeographic
        @test space.unit_sphere_to_native isa GO.UnitSpherical.GeographicFromUnitSphere

        # The internal contract is one coordinate. An explicit projected-native
        # transform stays unwrapped; its inverse restores native coordinates.
        projected_forward = xy -> geographic_point(xy[1] / 1_000, xy[2] / 1_000)
        projected_inverse = p -> begin
            lon, lat = UNIT_SPHERE_TO_GEOGRAPHIC(p)
            (1_000lon, 1_000lat)
        end
        projected = RasterGrid(DD.DimArray(zeros(4, 2),
            (DD.X(5_000.0:10_000.0:35_000.0), DD.Y(5_000.0:10_000.0:15_000.0)));
            native_to_unit_sphere = projected_forward,
            unit_sphere_to_native = projected_inverse)
        @test projected.native_to_unit_sphere === projected_forward
        @test projected.unit_sphere_to_native === projected_inverse
        @test projected.tables === nothing
        @test projected.xperiod === nothing
        @test cellat(projected, cellcentroid(projected, 1)) == 1

        default_array = DD.DimArray(zeros(8, 4), (DD.X(raster_lon()), DD.Y(raster_lat())))
        no_inverse = RasterGrid(default_array;
            unit_sphere_to_native = nothing)
        @test !hascellchart(no_inverse)
        # Without an inverse chart a point is located by the structured
        # grid's lattice walk rather than refused.
        @test !GridInterface.has_analytic_location(no_inverse)
        @test all(cellat(no_inverse, cellcentroid(no_inverse, i)) == i
                  for i in 1:ncells(no_inverse))

        @test_throws ArgumentError RasterGrid(default_array;
            native_to_unit_sphere = GEOGRAPHIC_TO_UNIT_SPHERE,
            transform = GEOGRAPHIC_TO_UNIT_SPHERE)
        @test_throws ArgumentError RasterGrid(default_array;
            native_to_unit_sphere = 1)
        @test_throws ArgumentError RasterGrid(default_array;
            native_to_unit_sphere = identity)

        # The cells tile the sphere: edges are shared exactly, so no gap or
        # overlap survives the sum.
        @test sum(GO.area(sphere, getcell(space, i)) for i in 1:ncells(space)) ≈ 4pi * sphere.radius^2

        # Rings are counter-clockwise from outside.
        @test all(GO.area(oriented, getcell(space, i)) < 2pi for i in 1:ncells(space))

        # Point location inverts centroids.
        @test all(cellat(space, cellcentroid(space, i)) == i for i in 1:ncells(space))

        # Interval bounds and midpointed points describe the same cells.
        intervals = RasterGrid(DD.DimArray(zeros(8, 4), (
            DD.X(DD.Lookups.Sampled(-180.0:45.0:135.0;
                sampling = DD.Lookups.Intervals(DD.Lookups.Start()))),
            DD.Y(DD.Lookups.Sampled(-90.0:45.0:45.0;
                sampling = DD.Lookups.Intervals(DD.Lookups.Start()))))))
        @test intervals.xedges == space.xedges
        @test intervals.yedges == space.yedges

        # A raster need not cover the sphere, and says so.
        patch = RasterGrid(DD.DimArray(zeros(4, 2), (DD.X(5.0:10.0:35.0), DD.Y(5.0:10.0:15.0))))
        @test cellat(patch, geographic_point(20.0, 10.0)) isa Int
        @test cellat(patch, geographic_point(20.0, -10.0)) === nothing
        @test cellat(patch, geographic_point(-20.0, 10.0)) === nothing

        # A raster numbered 0–360 still answers for a negative longitude.
        wrapped = RasterGrid(DD.DimArray(zeros(8, 4), (DD.X(22.5:45.0:337.5), DD.Y(raster_lat()))))
        @test cellat(wrapped, geographic_point(-170.0, 0.0)) ==
              GR.localindex(wrapped, 5, 3)
    end

    @testset "lookup order" begin
        # Lookup order and array orientation do not change cell geometry.
        forward = rg_forward()
        sphere = manifold(forward)
        oriented = GOCore.Spherical(; radius = 1.0, oriented = true)

        variants = (
            "reverse lat" => (DD.X(raster_lon()), DD.Y(reverse(raster_lat()))),
            "reverse lon" => (DD.X(reverse(raster_lon())), DD.Y(raster_lat())),
            "reverse both" => (DD.X(reverse(raster_lon())), DD.Y(reverse(raster_lat()))),
        )
        for (name, ds) in variants
            other = RasterGrid(DD.DimArray(zeros(8, 4), ds))
            @test same_cells(forward, other)
            @test all(GO.area(oriented, getcell(other, i)) < 2pi for i in 1:ncells(other))
            @test sum(GO.area(sphere, getcell(other, i)) for i in 1:ncells(other)) ≈ 4pi * sphere.radius^2
            @test all(cellat(other, cellcentroid(other, i)) == i for i in 1:ncells(other))
        end

        # Y-major storage: the same cells, and the flattening follows the array.
        transposed = RasterGrid(DD.DimArray(zeros(4, 8), (DD.Y(raster_lat()), DD.X(raster_lon()))))
        @test !transposed.xfast
        @test same_cells(forward, transposed)
        @test all(cellat(transposed, cellcentroid(transposed, i)) == i
                  for i in 1:ncells(transposed))
        @test GR.localindex(transposed, 3, 2) == 2 + (3 - 1) * 4
    end

    @testset "chunks" begin
        parent_x = CountingChunked(zeros(8, 4), (4, 2))
        space = RasterGrid(DD.DimArray(parent_x, (DD.X(raster_lon()), DD.Y(raster_lat()))))

        @test nchunks(space) == 4
        @test space.xchunks == [1:4, 5:8]
        @test space.ychunks == [1:2, 3:4]
        # Chunks partition cell indices.
        covered = reduce(vcat, [collect(ownedindices(space, c)) for c in 1:nchunks(space)])
        @test sort(covered) == collect(1:ncells(space))
        @test ownedindices(space, 1) == [1, 2, 3, 4, 9, 10, 11, 12]

        # Geometry queries never read raster values.
        celltree(space)
        chunkextents(space)
        chunkextent(space, 1)
        GR.chunkindex(space)
        foreach(i -> getcell(space, i), 1:ncells(space))
        @test parent_x.reads == 0

        # Full-width chunks are contiguous in index order.
        rows = RasterGrid(DD.DimArray(CountingChunked(zeros(8, 4), (8, 2)),
            (DD.X(raster_lon()), DD.Y(raster_lat()))))
        @test ownedindices(rows, 2) isa AbstractUnitRange
        @test ownedindices(rows, 2) == 17:32
        @test !(ownedindices(space, 1) isa AbstractUnitRange)

        # Y-major arrays make full Y columns contiguous.
        cols = RasterGrid(DD.DimArray(CountingChunked(zeros(4, 8), (4, 2)),
            (DD.Y(raster_lat()), DD.X(raster_lon()))))
        @test nchunks(cols) == 4
        @test ownedindices(cols, 2) isa AbstractUnitRange
        @test ownedindices(cols, 2) == 9:16

        # An unchunked parent is one whole-domain chunk.
        @test nchunks(rg_forward()) == 1
        @test ownedindices(rg_forward(), 1) == 1:32

        # `chunkat` inverts `ownedindices` without data reads.
        for s in (space, rows, cols, rg_forward())
            @test all(chunkat(s, i) == c
                      for c in 1:nchunks(s) for i in ownedindices(s, c))
        end
        @test parent_x.reads == 0
        @test_throws BoundsError chunkat(space, 0)
        @test_throws BoundsError chunkat(space, ncells(space) + 1)

        # The point form is `cellat` composed with it, and answers nothing
        # exactly where `cellat` does.
        @test chunkat(space, cellcentroid(space, 12)) == chunkat(space, 12)
        patch = RasterGrid(DD.DimArray(zeros(4, 2),
            (DD.X(0.0:10.0:30.0), DD.Y(0.0:10.0:10.0))))
        @test chunkat(patch, geographic_point(0.0, -80.0)) === nothing

        # Regional chunk extents cover their cell geometry.
        region = RasterGrid(DD.DimArray(CountingChunked(zeros(8, 4), (4, 2)),
            (DD.X(-35.0:10.0:35.0), DD.Y(-15.0:10.0:15.0))))
        caps = chunkextents(region)
        @test all(GR.US._contains(caps[c], p)
                  for c in 1:nchunks(region)
                  for i in ownedindices(region, c)
                  for p in cellring(region, i))
        @test maximum(cap.radius for cap in caps) < pi / 2

        # Chunk discovery packs each DiskArrays tile's `grid_extent` (the
        # raster's analytic block extent) into the generic chunk index, while
        # ownership comes from the DiskArrays ranges above. It neither builds
        # nor queries the old flat chunk tree, and reads no data.
        index = GR.chunkindex(space)
        @test index isa GR.FlexibleRTrees.RTree
        @test index.data == chunkextents(space)
        whole = SphericalCap(geographic_point(0.0, 0.0), Float64(pi))
        @test GR.candidatechunks!(Int[], index, whole) == collect(1:nchunks(space))

        # Any source boundary point reached by a query cap implies that its
        # DiskArrays chunk survived the hierarchy. This is the geometric
        # no-false-negative law, without demanding cap-overcoverage identity.
        for dcap in chunkextents(space)
            candidates = GR.candidatechunks!(Int[], index, dcap)
            for s in 1:nchunks(space)
                touched = any(GR.US._contains(dcap, p)
                    for i in ownedindices(space, s) for p in cellring(space, i))
                touched && @test s in candidates
            end
        end

        # Y-major numbering follows the array, and arbitrary callable chart
        # transforms stay attached to the zero-copy view rather than becoming
        # global lookup state.
        yindex = GR.chunkindex(cols)
        @test GR.candidatechunks!(Int[], yindex, whole) == collect(1:nchunks(cols))
        shift = 17.0
        shifted = (x, y) -> geographic_point(x + shift, y)
        shiftedspace = RasterGrid(DD.DimArray(CountingChunked(zeros(8, 4), (2, 2)),
            (DD.X(raster_lon()), DD.Y(raster_lat()))); native_to_unit_sphere = shifted)
        shiftedindex = GR.chunkindex(shiftedspace)
        @test shiftedspace.native_to_unit_sphere isa GR._TwoArgumentNativeToUnitSphere
        @test shiftedspace.native_to_unit_sphere.f === shifted
        @test cellcentroid(shiftedspace, 1) == shifted(raster_lon()[1], raster_lat()[1])
        @test GR.facevertex(shiftedspace, 1, 1, 1) ==
              shifted(shiftedspace.xedges[1], shiftedspace.yedges[1])
        @test !isempty(cellring(shiftedspace, 1))
        @test GR.candidatechunks!(Int[], shiftedindex, whole) ==
              collect(1:nchunks(shiftedspace))
        selective = SphericalCap(cellcentroid(shiftedspace, 1), 0.0)
        @test chunkat(shiftedspace, 1) in
              GR.candidatechunks!(Int[], shiftedindex, selective)
        @test parent_x.reads == 0
    end

    @testset "trees" begin
        space = rg_forward()
        regional = RasterGrid(DD.DimArray(zeros(8, 4),
            (DD.X(-35.0:10.0:35.0), DD.Y(-15.0:10.0:15.0))))

        # The covering law, at every level of the derived-extent tree.
        @test tree_covers(space, celltree(space))
        @test tree_covers(regional, celltree(regional))
        @test tree_covers(space, celltree(space, 1))
        @test tree_covers(space, celltree(space, [1, 9, 17, 25]))

        # The cursor is a GridInterface quadtree over the raster itself.
        tree = celltree(space)
        @test (length(tree.irange), length(tree.jrange)) == GR.rastersize(space)
        @test tree.grid === space

        # Split weights are the node's own window: children partition the parent.
        @test GridInterface.split_weight(tree) == ncells(space)
        @test sum(GridInterface.split_weight, STI.getchild(tree)) == GridInterface.split_weight(tree)
        @test all(c -> GridInterface.split_weight(c) < GridInterface.split_weight(tree), STI.getchild(tree))
        @test GridInterface.split_weight(celltree(space, [1, 9, 17, 25])) == 4

        # Tree intersections account for every fine cell exactly once.
        coarse = RasterGrid(DD.DimArray(zeros(4, 2), (DD.X(-135.0:90.0:135.0), DD.Y(-45.0:90.0:45.0))))
        areas = CR.intersection_areas(manifold(space), GOCore.False(), coarse, space;
            dst_tree = celltree(coarse), src_tree = celltree(space), progress = false)
        @test size(areas) == (ncells(coarse), ncells(space))
        @test sum(areas) ≈ 4pi * GOCore.Spherical().radius^2
        @test all(≈(4pi * GOCore.Spherical().radius^2 / ncells(coarse)), sum(areas; dims = 2))
        @test vec(sum(areas; dims = 1)) ≈
              [GO.area(manifold(space), getcell(space, i)) for i in 1:ncells(space)]

        # And unchanged when the source's latitude lookup runs the other way.
        flipped = RasterGrid(DD.DimArray(zeros(8, 4),
            (DD.X(raster_lon()), DD.Y(reverse(raster_lat())))))
        flipped_areas = CR.intersection_areas(manifold(space), GOCore.False(), coarse, flipped;
            dst_tree = celltree(coarse), src_tree = celltree(flipped), progress = false)
        @test sum(flipped_areas) ≈ 4pi * GOCore.Spherical().radius^2
        @test all(≈(4pi * GOCore.Spherical().radius^2 / ncells(coarse)), sum(flipped_areas; dims = 2))
    end

    @testset "restricted CR cursors keep the raster's local numbering" begin
        function leafindices!(out, node)
            if STI.isleaf(node)
                append!(out, first.(collect(STI.child_indices_extents(node))))
            else
                for child in STI.getchild(node)
                    leafindices!(out, child)
                end
            end
            return out
        end

        xfast = RasterGrid(DD.DimArray(CountingChunked(zeros(8, 4), (4, 2)),
            (DD.X(raster_lon()), DD.Y(raster_lat()))))
        yfast = RasterGrid(DD.DimArray(CountingChunked(zeros(4, 8), (2, 4)),
            (DD.Y(raster_lat()), DD.X(raster_lon()))))

        for space in (xfast, yfast)
            whole = subtree(space, 1:ncells(space))
            @test whole isa GridInterface.Structured.TopDownQuadtreeCursor
            @test whole.grid === space
            @test whole.leafsize == (4, 4)
            @test (length(whole.irange), length(whole.jrange)) == GridInterface.Structured.facesize(space, 1)
            @test GridInterface.split_weight(whole) == ncells(space)
            @test sort!(leafindices!(Int[], whole)) == collect(1:ncells(space))

            # One rectangular DiskArrays chunk keeps the raster's local leaf IDs even
            # though `ncells(cursor)` and split weight describe only its range.
            inds = ownedindices(space, 2)
            chunk = subtree(space, inds)
            @test chunk isa GridInterface.Structured.TopDownQuadtreeCursor
            @test chunk.grid === space
            @test chunk.leafsize == (4, 4)
            @test GridInterface.split_weight(chunk) == length(inds)
            @test sort!(leafindices!(Int[], chunk)) == sort!(collect(inds))
        end

        # Direct one-child construction is allocation-free once compiled.
        whole = celltree(xfast)
        @test child_construction_allocated(whole) == 0

        # Scattered indices use the common packed fallback.
        @test subtree(xfast, [1, 4, 9, 25]) isa GR.FlexibleRTrees.RTree
    end


    @testset "edge tables" begin
        # Edge tables match direct chart evaluation bit for bit.
        spaces = (
            "forward" => rg_forward(),
            "reverse lat" => RasterGrid(DD.DimArray(zeros(8, 4),
                (DD.X(raster_lon()), DD.Y(reverse(raster_lat()))))),
            "transposed" => RasterGrid(DD.DimArray(zeros(4, 8),
                (DD.Y(raster_lat()), DD.X(raster_lon())))),
            "0..360" => RasterGrid(DD.DimArray(zeros(8, 4),
                (DD.X(22.5:45.0:337.5), DD.Y(raster_lat())))),
            "fine" => RasterGrid(DD.DimArray(zeros(72, 36),
                (DD.X(-177.5:5.0:177.5), DD.Y(-87.5:5.0:87.5)))),
        )
        for (name, space) in spaces
            @test space.tables isa GR.GeographicEdgeTables
            @test all(1:ncells(space)) do i
                r, ref = cellring(space, i), reference_cell(space, i)
                length(r) == length(ref) && all(bitequal(r[k], ref[k]) for k in eachindex(r))
            end
            @test all(GR.US._contains(convert(GR.Cap, GridInterface.cell_extent(space, i)), p)
                for i in 1:ncells(space) for p in ring_samples(space, i))
        end

        # Fixed-size ring construction handles repeated corners.
        pts = (USPoint(1.0, 0.0, 0.0), USPoint(0.0, 1.0, 0.0), USPoint(0.0, 0.0, 1.0))
        @test all(Iterators.product(1:3, 1:3, 1:3, 1:3)) do (a, b, c, d)
            corners = (pts[a], pts[b], pts[c], pts[d])
            GR._cellring(corners) == reference_cellring(corners)
        end
        # A cell against the pole loses one corner to the repeat; one away from
        # it keeps all four and closes with a fifth point.
        @test length(cellring(rg_forward(), 1)) == 4
        @test length(cellring(rg_forward(), 9)) == 5

        # Untabulated charts use the equivalent per-point path.
        opaque = RasterGrid(DD.DimArray(zeros(8, 4), (DD.X(raster_lon()), DD.Y(raster_lat())));
            transform = OpaqueChart(), inverse = UNIT_SPHERE_TO_GEOGRAPHIC, xperiod = 360.0,
            ybounds = (-90.0, 90.0))
        @test opaque.tables === nothing
        @test opaque.native_to_unit_sphere isa GR._TwoArgumentNativeToUnitSphere
        @test chartspacing(opaque) == (deg2rad(45.0), deg2rad(45.0))
        delegated = GridInterface.Structured._blockextent(GOCore.best_manifold(opaque),
            GR._RasterPerimeter(opaque), 1, 2:7, 2:3)
        routed = GR.blockextent(opaque, 1, 2:7, 2:3)
        @test routed.point == delegated.point
        @test routed.radius == delegated.radius
        @test all(GR.US._contains(convert(GR.Cap, GridInterface.cell_extent(opaque, i)), p)
            for i in 1:ncells(opaque) for p in ring_samples(opaque, i))
    end

    @testset "wide chunk extents" begin
        # Full-longitude bands use bounded caps instead of the whole sphere.
        bands = RasterGrid(DD.DimArray(zeros(36, 18),
                (DD.X(-175.0:10.0:175.0), DD.Y(-85.0:10.0:85.0)));
            chunks = ([1:36], [3(k-1)+1:3k for k in 1:6]))
        caps = chunkextents(bands)
        north = geographic_point(0.0, 90.0)
        south = geographic_point(0.0, -90.0)

        # Band caps cover bowed geodesic edges.
        @test all(GR.US._contains(caps[c], p)
                  for c in 1:nchunks(bands)
                  for i in ownedindices(bands, c)
                  for p in ring_samples(bands, i))

        # Band caps exclude the opposite pole.
        @test all(cap.radius < Float64(pi) for cap in caps)
        @test !GR.US._contains(caps[1], north)
        @test !GR.US._contains(caps[3], north)
        @test !GR.US._contains(caps[4], south)
        @test !GR.US._contains(caps[6], south)
        # A band away from the equator is bounded by its own pole exactly.
        @test caps[1].radius ≈ deg2rad(30) rtol = 1e-3

        # A band straddling the equator legitimately stays large — no cap holds
        # the whole equator and less than a hemisphere — but it is still a cap.
        straddling = RasterGrid(DD.DimArray(zeros(36, 18),
                (DD.X(-175.0:10.0:175.0), DD.Y(-85.0:10.0:85.0)));
            chunks = ([1:36], [1:6, 7:12, 13:18]))
        mid = chunkextents(straddling)[2]
        @test mid.radius < Float64(pi)
        @test all(GR.US._contains(mid, p)
                  for i in ownedindices(straddling, 2) for p in ring_samples(straddling, i))

        # Pole-to-pole stripes use a mid-meridian cap.
        stripes = RasterGrid(DD.DimArray(zeros(36, 18),
                (DD.X(-175.0:10.0:175.0), DD.Y(-85.0:10.0:85.0)));
            chunks = ([6(k-1)+1:6k for k in 1:6], [1:18]))
        stripecaps = chunkextents(stripes)
        @test all(cap.radius < Float64(pi) for cap in stripecaps)
        @test all(GR.US._contains(stripecaps[c], p)
                  for c in 1:nchunks(stripes)
                  for i in ownedindices(stripes, c)
                  for p in ring_samples(stripes, i))
        # A stripe does not reach the meridian opposite it.
        @test !GR.US._contains(stripecaps[1], geographic_point(0.0, 0.0))

        # Every node of the tree covers too — the extents the descent prunes on
        # are the same construction — and here against the filled-in geometry.
        @test tree_covers_dense(bands, celltree(bands))
        @test all(tree_covers_dense(bands, celltree(bands, c)) for c in 1:nchunks(bands))
    end

    @testset "range extent coverage laws" begin
        # Antimeridian-crossing native coordinates remain a narrow geographic
        # rectangle and earn the mid-meridian optimization.
        antimeridian_data = CountingChunked(zeros(4, 4), (2, 2))
        antimeridian = RasterGrid(DD.DimArray(antimeridian_data,
            (DD.X(172.5:5.0:187.5), DD.Y(-15.0:10.0:15.0))))
        anticap = STI.node_extent(celltree(antimeridian))
        @test anticap.radius < pi / 2
        @test tree_covers_dense(antimeridian, celltree(antimeridian))
        @test chunks_cover_dense(antimeridian)
        @test antimeridian_data.reads == 0

        # The generic path must see every actual perimeter vertex. This is the
        # injective-warp regression that the deleted fixed sampling missed.
        warped_data = CountingChunked(zeros(8, 4), (4, 2))
        warped = RasterGrid(DD.DimArray(warped_data,
                (DD.X(-43.75:12.5:43.75), DD.Y(-15.0:10.0:15.0)));
            native_to_unit_sphere = InjectiveWarp())
        @test warped.tables === nothing
        nrectangles = 0
        for ilo in 1:8, ihi in ilo:8, jlo in 1:4, jhi in jlo:4
            cap = GR.blockextent(warped, 1, ilo:ihi, jlo:jhi)
            @test all(GR.US._contains(cap, p)
                for iy in jlo:jhi, ix in ilo:ihi
                for p in ring_samples(warped, GR.localindex(warped, ix, iy)))
            nrectangles += 1
        end
        @test nrectangles == 360
        @test tree_covers_dense(warped, celltree(warped))
        @test chunks_cover_dense(warped)

        # A point that escaped the old whole-range cap must not prune its owning
        # DiskArrays chunk from candidate discovery.
        escaped = GR.facevertex(warped, 1, 2, 5)
        old_fixed_samples = map(0:15) do j
            edge, step = divrem(j, 4)
            u = step / 4
            xy = edge == 0 ? (-50.0 + 100u, -20.0) :
                 edge == 1 ? (50.0, -20.0 + 40u) :
                 edge == 2 ? (50.0 - 100u, 20.0) :
                 (-50.0, 20.0 - 40u)
            warped.native_to_unit_sphere(xy)
        end
        old_centre = LinearAlgebra.normalize(sum(old_fixed_samples))
        old_radius = GR._padcap(maximum(
            p -> GR.US.spherical_distance(old_centre, p), old_fixed_samples))
        @test GR.US.spherical_distance(old_centre, escaped) > old_radius
        escaped_query = SphericalCap(escaped, 0.0)
        owning = chunkat(warped, GR.localindex(warped, 1, 4))
        @test owning in GR.candidatechunks!(Int[], GR.chunkindex(warped), escaped_query)
        @test warped_data.reads == 0

        # Ranges beyond the Int16/UInt16 boundary exercise the CR perimeter
        # iterator with ordinary Int indexing and declared RasterGrid polygons.
        large = RasterGrid(DD.DimArray(zeros(70_000, 2),
                (DD.X(1.0:70_000.0), DD.Y(-5.0:10.0:5.0)));
            native_to_unit_sphere = LargeIndexChart())
        large_cap = GR.blockextent(large, 1, 65_537:69_999, 1:2)
        @test all(GR.US._contains(large_cap, p)
            for ix in (65_537, 67_768, 69_999), iy in 1:2
            for p in ring_samples(large, GR.localindex(large, ix, iy)))

        # The earned geographic range path remains allocation-free once
        # compiled; general coverage is delegated even when it is less cheap.
        geographic = rg_forward()
        GR.blockextent(geographic, 1, 2:7, 2:3)
        @test (@allocated GR.blockextent(geographic, 1, 2:7, 2:3)) == 0
    end

    @testset "conformance" begin
        lat(step) = (-90 + step / 2):step:(90 - step / 2)
        lon180(step) = (-180 + step / 2):step:(180 - step / 2)
        lon360(step) = (step / 2):step:(360 - step / 2)
        grid(x, y) = RasterGrid(DD.DimArray(zeros(length(x), length(y)), (DD.X(x), DD.Y(y))))
        lonlat(space, c) = UNIT_SPHERE_TO_GEOGRAPHIC(cellcentroid(space, c))
        failing(rep) = ["$(r.family) / $(r.law): $(r.detail)" for r in rep.results if r.status === :fail]

        global10 = grid(lon180(10.0), lat(10.0))
        polecentred = grid(lon180(10.0), -90.0:10.0:90.0)
        east360 = grid(lon360(10.0), lat(10.0))
        descending = grid(lon180(10.0), reverse(lat(10.0)))
        westward = grid(reverse(lon180(10.0)), lat(10.0))
        ymajor = RasterGrid(DD.DimArray(zeros(18, 36), (DD.Y(lat(10.0)), DD.X(lon180(10.0)))))
        regional = grid(-35.0:10.0:35.0, -15.0:10.0:15.0)

        # Every law GridInterface states, on each layout a raster comes in.
        for (name, space) in (
                "global 1°" => grid(lon180(1.0), lat(1.0)),
                "global 10°" => global10,
                "pole-centred" => polecentred,
                "0..360" => east360,
                "descending latitude" => descending,
                "descending latitude, 0..360" => grid(lon360(10.0), reverse(lat(10.0))),
                "descending longitude" => westward,
                "Y-major" => ymajor,
                "regional" => regional,
                "coarse" => rg_forward())
            rep = GridInterfaceConformance.check_grid(space; name)
            @test failing(rep) == String[]
            @test isempty(intersect(rep.fallbacks, [:cellat, :neighbors, :cell_geometry, :cell_extent]))
        end

        # A regional raster reaching a pole passes every law. Its pole is an
        # open fan of the whole polar row, counter-clockwise about the north
        # pole seen from outside: its cells' longitudes increase.
        polar = grid(-35.0:10.0:35.0, 55.0:10.0:85.0)
        rep = GridInterfaceConformance.check_grid(polar; name = "regional to the pole")
        @test failing(rep) == String[]
        V = GridInterface.GridAndVertices(polar)
        pole = only(v for v in 1:GridInterface.nvertices(V) if length(GridInterface.vertex_cells(V, v)) > 4)
        fan = collect(GridInterface.vertex_cells(V, pole))
        @test GridInterface.vertex_isopen(V, pole)
        @test fan == [GR.localindex(polar, ix, 4) for ix in 1:8]
        @test issorted([lonlat(polar, c)[1] for c in fan])

        # The poles: a polar cell is a triangle with the pole as one corner, has
        # a neighbour across each of its three edges, and touches every other
        # cell of its row at the pole.
        nx, ny = 36, 18
        for (c, pole) in ((GR.localindex(global10, 5, 1), geographic_point(0.0, -90.0)),
                          (GR.localindex(global10, 5, ny), geographic_point(0.0, 90.0)))
            @test length(cellcorners(global10, c)) == 3
            @test length(cellring(global10, c)) == 4
            @test any(p -> p == pole, cellcorners(global10, c))
            @test GridInterface.cell_contains(global10, c, pole)
            @test length(GridInterface.neighbors(global10, c; connectivity = GridInterface.Edge())) == 3
            vertex = collect(GridInterface.neighbors(global10, c))
            @test length(vertex) == nx - 1 + 3
            @test allunique(vertex) && !(c in vertex)
        end
        @test GridInterface.maxneighbors(global10, GridInterface.Vertex()) === nothing
        @test GridInterface.maxneighbors(regional, GridInterface.Vertex()) == 8
        @test GridInterface.isglobal(global10) && GridInterface.isglobal(descending) &&
              GridInterface.isglobal(ymajor)
        @test !GridInterface.isglobal(regional) && !GridInterface.isglobal(polar)
        @test polecentred.yedges[1] == -90.0 && polecentred.yedges[end] == 90.0
        @test length(cellcorners(polecentred, 1)) == 3
        # The pole itself belongs to a cell of the polar row.
        @test GR.cellsubscript(global10, cellat(global10, geographic_point(0.0, 90.0)))[2] == ny
        @test GR.cellsubscript(global10, cellat(global10, geographic_point(0.0, -90.0)))[2] == 1

        # The antimeridian: the first and last columns are neighbours on a
        # raster spanning the period, whatever its origin, and not on a region.
        for space in (global10, east360, descending, ymajor)
            west = GR.localindex(space, 1, 9)
            east = GR.localindex(space, nx, 9)
            @test east in GridInterface.neighbors(space, west; connectivity = GridInterface.Edge())
            @test west in GridInterface.neighbors(space, east; connectivity = GridInterface.Edge())
            @test length(GridInterface.neighbors(space, west)) == 8
        end
        @test !(GR.localindex(regional, 8, 2) in GridInterface.neighbors(regional, GR.localindex(regional, 1, 2)))
        @test length(GridInterface.neighbors(regional, GR.localindex(regional, 1, 2))) == 5

        # Edge neighbours are counter-clockwise from the one across the ring's
        # first edge, so a cell's neighbours come south, east, north, west in
        # every layout.
        for space in (global10, east360, descending, westward, ymajor)
            c = cellat(space, geographic_point(5.0, 5.0))
            edges = collect(GridInterface.neighbors(space, c; connectivity = GridInterface.Edge()))
            @test [round.(lonlat(space, q); digits = 6) for q in edges] ==
                  [(5.0, -5.0), (15.0, 5.0), (5.0, 15.0), (-5.0, 5.0)]
        end

        # Points exactly on a cell edge, on the antimeridian and at the poles
        # land in a cell that contains them.
        for space in (global10, east360, descending, westward, ymajor),
                p in (geographic_point(10.0, 0.0), geographic_point(5.0, 10.0),
                      geographic_point(10.0, 10.0), geographic_point(180.0, 5.0),
                      geographic_point(-180.0, 5.0), geographic_point(180.0, -10.0),
                      geographic_point(0.0, 90.0), geographic_point(0.0, -90.0),
                      geographic_point(180.0, 90.0))
            c = cellat(space, p)
            @test c isa Int
            @test GridInterface.cell_contains(space, c, p)
        end
        # The outer edges, where the inverse chart lands an ulp outside the
        # axes, belong to the end cells.
        for (lon, column) in ((-40.0, 1), (40.0, 8)), lat in (0.0, 5.0, -20.0, 20.0)
            c = cellat(regional, geographic_point(lon, lat))
            @test c isa Int && GR.cellsubscript(regional, c)[1] == column
            @test GridInterface.cell_contains(regional, c, geographic_point(lon, lat))
        end
        @test cellat(regional, geographic_point(5.0, 25.0)) === nothing
        @test cellat(regional, geographic_point(45.0, 5.0)) === nothing

        # A point just outside the chart can lie under the geodesic bulge of a
        # boundary cell's edge: it is inside that cell, and located there.
        top = cellat(regional, geographic_point(5.0, 15.0))
        mid = LinearAlgebra.normalize(geographic_point(0.0, 20.0) + geographic_point(10.0, 20.0))
        bulged = LinearAlgebra.normalize(0.01 * cellcentroid(regional, top) + 0.99 * mid)
        @test UNIT_SPHERE_TO_GEOGRAPHIC(bulged)[2] > 20.0
        @test GridInterface.cell_contains(regional, top, bulged)
        @test cellat(regional, bulged) == top

        # A descending or Y-major lookup keeps the cells, their neighbours and
        # their storage chunks; only the lattice is reordered to ascend.
        for space in (descending, westward, ymajor)
            @test !GridInterface.Structured.facecolumnmajor(space, 1)
            xs, ys = GridInterface.Structured.faceaxes(space, 1)
            @test issorted(xs) && issorted(ys)
            @test same_cells(global10, space)
            for c in (1, 100, ncells(space))
                f = cellat(global10, cellcentroid(space, c))
                @test Set(round.(Tuple(cellcentroid(space, q)); digits = 10)
                          for q in GridInterface.neighbors(space, c)) ==
                      Set(round.(Tuple(cellcentroid(global10, q)); digits = 10)
                          for q in GridInterface.neighbors(global10, f))
            end
        end
        @test GridInterface.Structured.facecolumnmajor(global10, 1)
        chunked = RasterGrid(DD.DimArray(CountingChunked(zeros(36, 18), (12, 6)),
            (DD.X(lon180(10.0)), DD.Y(reverse(lat(10.0))))))
        @test nchunks(chunked) == 9
        for c in 1:nchunks(chunked)
            owned = ownedindices(chunked, c)
            xr, yr = GR.chunkbox(chunked, c)
            @test collect(owned) == vec([GR.localindex(chunked, ix, iy) for ix in xr, iy in yr])
            tree = celltree(chunked, c)
            @test tree isa GridInterface.Structured.TopDownQuadtreeCursor
            @test sort!(collect(GridInterface.subtree_indices(tree))) == collect(owned)
            @test all(chunkat(chunked, i) == c for i in owned)
        end
        @test chunks_cover_dense(chunked)
    end
end
