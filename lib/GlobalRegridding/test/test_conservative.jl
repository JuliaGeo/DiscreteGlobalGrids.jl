# Conservative weight construction.

import ConservativeRegridding as CR
import GridInterface
import DimensionalData as DD
import DiscreteGlobalGrids as DGG
import GeometryOps: SpatialTreeInterface as STI
import LinearAlgebra
import Random

"""
    DensifiedCellSpace(lon, lat, n)

A one-cell graticule box whose parallel edges have `n` segments, producing a
non-convex spherical ring for clipping tests.
"""
struct DensifiedCellSpace
    lon::Tuple{Float64,Float64}
    lat::Tuple{Float64,Float64}
    n::Int
end
GridInterface.isgrid(::DensifiedCellSpace) = true

GridInterface.ncells(::DensifiedCellSpace) = 1
GOCore.best_manifold(::DensifiedCellSpace) = GOCore.Spherical()

function GridInterface.cell_geometry(space::DensifiedCellSpace, i::Integer)
    i == 1 || throw(BoundsError(space, i))
    lon0, lon1 = space.lon
    lat0, lat1 = space.lat
    ring = USPoint[]
    for k in 0:space.n          # south edge, west to east
        push!(ring, toy_point(lon0 + (lon1 - lon0) * k / space.n, lat0))
    end
    for k in 0:space.n          # north edge, east to west
        push!(ring, toy_point(lon1 - (lon1 - lon0) * k / space.n, lat1))
    end
    push!(ring, ring[1])
    return GI.Polygon([GI.LinearRing(ring)])
end

"""
    CellCountSpace(space)

Wrap a lon/lat grid and count both restricted-tree builds and cell
syntheses. The tile's tree is the toy's quadtree, whose node extents come
from the lattice's vertices, so the cell count is exactly what a weight build
synthesizes. Block builders may run on `Threads.@spawn` tasks, hence the
atomic counters.
"""
struct CellCountSpace{S<:ToyLonLatSpace} <: GridInterface.AbstractWrappedGrid
    space::S
    cells::Threads.Atomic{Int}
    builds::Threads.Atomic{Int}
end

CellCountSpace(space::ToyLonLatSpace) =
    CellCountSpace(space, Threads.Atomic{Int}(0), Threads.Atomic{Int}(0))
Base.parent(cs::CellCountSpace) = cs.space
GridInterface.overriddenverbs(::CellCountSpace) = (GridInterface.cell_geometry, GridInterface.subtree, GridInterface.treeify)

GridInterface.cell_geometry(cs::CellCountSpace, i::Integer) =
    (Threads.atomic_add!(cs.cells, 1); GridInterface.cell_geometry(cs.space, i))

GridInterface.subtree(cs::CellCountSpace, inds::AbstractVector{<:Integer}; kw...) =
    (Threads.atomic_add!(cs.builds, 1); GridInterface.subtree(cs.space, inds; kw...))
GridInterface.subtree(cs::CellCountSpace, s::GridInterface.Subset; kw...) =
    (Threads.atomic_add!(cs.builds, 1); GridInterface.subtree(cs.space, s; kw...))
GridInterface.treeify(cs::CellCountSpace; leaf_capacity = GridInterface.Balanced()) =
    (Threads.atomic_add!(cs.builds, 1); GridInterface.treeify(cs.space; leaf_capacity))
GridInterface.treeify(cs::CellCountSpace, hint::GridInterface.LeafHint) =
    (Threads.atomic_add!(cs.builds, 1); GridInterface.treeify(cs.space, hint))
GridInterface.treeify(cs::CellCountSpace, n::Integer) =
    (Threads.atomic_add!(cs.builds, 1); GridInterface.treeify(cs.space, n))

"""
    T5PairOnly()
    T5SeamOnly()

Methods that know nothing of locators: one supplies only the five-argument
`pairblock`, the other only the six-argument sampling seam of `weightblock`.
"""
struct T5PairOnly <: AbstractRegriddingMethod end

GR.pairblock(::T5PairOnly, dst, dst_inds, src, src_inds) =
    WeightBlock(fill(2.0, length(dst_inds), length(src_inds)), nothing)

struct T5SeamOnly <: AbstractRegriddingMethod end

GR.outputsampling(::T5SeamOnly) = DD.Lookups.Points()

GR.weightblock(::DD.Lookups.Points, ::T5SeamOnly, dst, dst_inds,
    src, src_inds) =
    WeightBlock(fill(3.0, length(dst_inds), length(src_inds)), nothing)
GR.has_own_weightblock(::DD.Lookups.Points, ::T5SeamOnly) = true

# Helpers

# Which of a tile's rows hold a polygon.
filledrows(cache::GR.DestinationCache) =
    reduce(vcat, map(cache.cells.entries.cell_geometry.pages) do slot
        page = @atomic slot.page
        n = GridInterface.Caches.PAGE
        page === nothing ? falses(n) : page.states .== GridInterface.Caches.FILLED
    end)[eachindex(cache.inds)]

conservative_block(dst, dst_inds, src, src_inds) =
    WeightBlock(
        buildweights!(WeightCOO(length(dst_inds)), Conservative(),
            dst, dst_inds, src, src_inds),
        length(dst_inds), length(src_inds))

# The generic coordinate-list assembly, reached past a method's own `pairblock`.
generic_pairblock(method, dst, dst_inds, src, src_inds) =
    invoke(GR.pairblock,
        Tuple{AbstractRegriddingMethod,Any,Any,Any,Any},
        method, dst, dst_inds, src, src_inds)

cellareas(space, inds) = [GO.area(manifold(space), getcell(space, i)) for i in inds]

"""
    T3AdoptMethod(inner)

Forward `pairblock` to `inner`, counting the forwards, and count the generic
assemblies that reach `buildweights!` anyway.
"""
struct T3AdoptMethod{M<:AbstractRegriddingMethod} <: AbstractRegriddingMethod
    inner::M
    builds::Base.RefValue{Int}
    fallbacks::Base.RefValue{Int}
end

T3AdoptMethod(inner::AbstractRegriddingMethod) =
    T3AdoptMethod(inner, Ref(0), Ref(0))

function GR.pairblock(method::T3AdoptMethod, dst_space, dst_inds,
    src_space, src_inds)
    method.builds[] += 1
    return GR.pairblock(method.inner, dst_space, dst_inds, src_space, src_inds)
end

function buildweights!(coo::WeightCOO, method::T3AdoptMethod,
    dst_space, dst_inds, src_space, src_inds)
    method.fallbacks[] += 1
    return buildweights!(coo, method.inner, dst_space, dst_inds, src_space, src_inds)
end

"""
    T3CooMethod(inner)

Forward only `buildweights!` to `inner`, counting the calls, as a third-party
emitter that knows nothing but that hook.
"""
struct T3CooMethod{M<:AbstractRegriddingMethod} <: AbstractRegriddingMethod
    inner::M
    builds::Base.RefValue{Int}
end

T3CooMethod(inner::AbstractRegriddingMethod) = T3CooMethod(inner, Ref(0))

function buildweights!(coo::WeightCOO, method::T3CooMethod,
    dst_space, dst_inds, src_space, src_inds)
    method.builds[] += 1
    return buildweights!(coo, method.inner, dst_space, dst_inds, src_space, src_inds)
end

@testset "Conservative weights" begin
    @test Conservative() isa AbstractRegriddingMethod

    @testset "identity" begin
        space = ToyLonLatSpace(4, 2)
        inds = ownedindices(space, 1)
        block = conservative_block(space, inds, space, inds)
        areas = cellareas(space, inds)
        W = Matrix(block.weights)

        # Self-regridding produces an area-valued diagonal.
        @test size(W) == (8, 8)
        @test LinearAlgebra.diag(W) ≈ areas rtol = 1e-8
        @test vec(sum(W; dims = 2)) ≈ areas rtol = 1e-8

        # Full-coverage denominators equal destination areas.
        @test block.denom ≈ areas rtol = 1e-8
        @test sum(W) ≈ 4pi * GOCore.Spherical().radius^2 rtol = 1e-8
    end

    @testset "refinement" begin
        coarse = ToyLonLatSpace(4, 2)
        fine = ToyLonLatSpace(8, 4)
        dst_inds = ownedindices(fine, 1)
        src_inds = ownedindices(coarse, 1)
        block = conservative_block(fine, dst_inds, coarse, src_inds)
        W = Matrix(block.weights)
        areas = cellareas(fine, dst_inds)

        # Each fine cell lies in one coarse cell.
        @test size(W) == (32, 8)
        @test all(count(>(1e-12), view(W, j, :)) == 1 for j in 1:32)
        @test vec(sum(W; dims = 2)) ≈ areas rtol = 1e-8

        # Refinement preserves total area.
        @test sum(W) ≈ 4pi * GOCore.Spherical().radius^2 rtol = 1e-8
        @test block.denom ≈ areas rtol = 1e-8
    end

    @testset "chunked source partitions the block" begin
        fine = ToyLonLatSpace(8, 4)
        whole = ToyLonLatSpace(4, 2)
        chunked = ToyLonLatSpace(4, 2; chunks = (2, 2))
        dst_inds = ownedindices(fine, 1)

        reference = conservative_block(fine, dst_inds, whole, ownedindices(whole, 1))

        # Non-contiguous chunks still use chunk-local block indices.
        @test nchunks(chunked) == 2
        parts = [ownedindices(chunked, c) for c in 1:nchunks(chunked)]
        @test !(parts[1] isa AbstractUnitRange)
        @test sort(vcat(parts...)) == collect(1:8)

        assembled = zeros(32, 8)
        denom = zeros(32)
        for inds in parts
            block = conservative_block(fine, dst_inds, chunked, inds)
            @test size(block) == (32, length(inds))
            assembled[:, inds] .+= Matrix(block.weights)
            denom .+= block.denom
        end

        @test assembled ≈ Matrix(reference.weights) rtol = 1e-8
        @test denom ≈ reference.denom rtol = 1e-8

        # The seam every builder reaches partitions the same way. Each entry is
        # computed in exactly one part, so the columns reassemble exactly.
        seamwhole = GR.weightblock(Conservative(), fine, dst_inds, whole,
            ownedindices(whole, 1))
        seam = zeros(32, 8)
        seamdenom = zeros(32)
        for inds in parts
            block = GR.weightblock(Conservative(), fine, dst_inds, chunked, inds)
            @test size(block) == (32, length(inds))
            seam[:, inds] .+= Matrix(block.weights)
            seamdenom .+= block.denom
        end
        @test seam == Matrix(seamwhole.weights)
        @test seamdenom ≈ seamwhole.denom rtol = 1e-12
        @test Matrix(seamwhole.weights) == Matrix(reference.weights)
        @test seamwhole.denom == reference.denom
    end

    @testset "cells across the antimeridian" begin
        fine = ToyLonLatSpace(8, 4)
        # Unit-sphere geometry handles cells crossing 180°.
        band = ToyLonLatSpace(2, 2; lon = (135.0, 225.0), lat = (-45.0, 45.0))
        dst_inds = ownedindices(fine, 1)
        src_inds = ownedindices(band, 1)
        block = conservative_block(fine, dst_inds, band, src_inds)
        W = Matrix(block.weights)
        areas = cellareas(band, src_inds)

        # Band cells coincide with four destination cells.
        @test count(>(1e-12), W) == 4
        for k in 1:4
            j = cellat(fine, cellcentroid(band, k))
            @test W[j, k] ≈ areas[k] rtol = 1e-8
        end
        @test sum(W) ≈ sum(areas) rtol = 1e-8
    end

    @testset "non-convex cells" begin
        dense = DensifiedCellSpace((0.0, 90.0), (0.0, 45.0), 12)
        tiling = ToyLonLatSpace(16, 8)
        exact = GO.area(manifold(dense), getcell(dense, 1))
        tiling_inds = ownedindices(tiling, 1)

        # A non-convex source intersects a full tiling to its own area.
        as_source = conservative_block(tiling, tiling_inds, dense, 1:1)
        @test sum(as_source.weights) ≈ exact rtol = 1e-6

        # So does a non-convex destination.
        as_destination = conservative_block(dense, 1:1, tiling, tiling_inds)
        @test sum(as_destination.weights) ≈ exact rtol = 1e-6
    end

    @testset "the block is the assembled matrix, entry for entry" begin
        # Direct sparse-block copying preserves entries exactly.
        coarse = ToyLonLatSpace(4, 2)
        fine = ToyLonLatSpace(8, 4)
        dst_inds, src_inds = ownedindices(coarse, 1), ownedindices(fine, 1)
        block = conservative_block(coarse, dst_inds, fine, src_inds)
        areas = CR.intersection_areas(manifold(coarse), GOCore.False(), coarse, fine;
            dst_tree = subtree(coarse, dst_inds), src_tree = subtree(fine, src_inds),
            progress = false)
        @test block.weights == areas
        # Denominators use the same stored entries.
        @test block.denom == vec(sum(areas; dims = 2))
    end

    @testset "banded chunk extents" begin
        # Full-longitude row chunks retain bounded caps.
        banded = ToyLonLatSpace(16, 8; chunks = (16, 2))
        caps = chunkextents(banded)
        @test all(cap.radius < Float64(pi) for cap in caps)

        # Caps cover geodesic edges, not only corners.
        function samples(space, i, nseg = 6)
            ring = collect(GI.getpoint(GI.getexterior(getcell(space, i))))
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
        @test all(US._contains(caps[c], p)
                  for c in 1:nchunks(banded)
                  for i in ownedindices(banded, c)
                  for p in samples(banded, i))

        # Opposite poles lie outside the band caps.
        @test !US._contains(caps[1], toy_point(0.0, 90.0))
        @test !US._contains(caps[4], toy_point(0.0, -90.0))

        # Regional chunks retain convex caps.
        region = ToyLonLatSpace(8, 4; lon = (-40.0, 40.0), lat = (-20.0, 20.0),
            chunks = (4, 2))
        @test all(c -> c.radius < Float64(pi) / 2, chunkextents(region))
    end

    @testset "threaded and serial builds agree bit for bit" begin
        # Threaded and serial intersection assembly must be bit-identical.
        dst = RasterGrid(DD.DimArray(zeros(30, 15), (DD.X(range(-174.0, 174.0; length = 30)),
            DD.Y(range(-84.0, 84.0; length = 15)))))
        src = RasterGrid(DD.DimArray(zeros(48, 24), (DD.X(range(-176.25, 176.25; length = 48)),
            DD.Y(range(-86.25, 86.25; length = 24)))))
        ndst, nsrc = ncells(dst), ncells(src)
        block = conservative_block(dst, 1:ndst, src, 1:nsrc)

        m = manifold(dst)
        # One operator per call: the inner one carries a mutable clipping cache.
        blockop() = GR.BlockAreaOperator(CR.DefaultIntersectionOperator(m),
            GR.indexmap(1:ndst), GR.indexmap(1:nsrc), src, dst)
        assemble(threaded) = WeightBlock(
            GR._fillcoo!(WeightCOO(ndst),
                CR.intersection_areas(m, threaded, dst, src;
                    dst_tree = subtree(dst, 1:ndst), src_tree = subtree(src, 1:nsrc),
                    intersection_operator = blockop(), progress = false)),
            ndst, nsrc)
        reference = assemble(GOCore.False())

        # Sequential borrowers reuse retained, correctly typed buffers.
        cache = GR._with_sparse_scratch(Float64) do cache
            push!(cache.candidate_pairs, (0, 0))
            push!(cache.rows, 0); push!(cache.cols, 0); push!(cache.vals, 0.0)
            cache
        end
        buffers = (cache.candidate_pairs, cache.rows, cache.cols, cache.vals)
        production = GR._intersectionareas(m,
            dst, subtree(dst, 1:ndst), src, subtree(src, 1:nsrc), blockop())
        @test all(isempty, buffers)
        @test buffers === (cache.candidate_pairs, cache.rows, cache.cols, cache.vals)
        @test cache === GR._with_sparse_scratch(identity, Float64)

        # Two live borrowers can never own the same cache.  Holding both until
        # the parent observes them also proves an empty pool grows instead of
        # making the second borrower wait.
        ready = Channel{Any}(2)
        release = Channel{Nothing}(2)
        jobs = map(1:2) do _
            Threads.@spawn GR._with_sparse_scratch(Float64) do borrowed
                put!(ready, borrowed)
                take!(release)
                borrowed
            end
        end
        concurrent = (take!(ready), take!(ready))
        @test concurrent[1] !== concurrent[2]
        put!(release, nothing); put!(release, nothing)
        fetch.(jobs)

        # Pools are separated by the exact output value type.
        cache32 = GR._with_sparse_scratch(identity, Float32)
        @test eltype(cache32.vals) === Float32
        @test cache32 !== cache

        # A failed borrower returns its cache through the production helper's
        # `finally`, ready for the next acquire.
        failed = Ref{Any}()
        @test_throws ErrorException GR._with_sparse_scratch(Float64) do borrowed
            failed[] = borrowed
            error("deliberate assembly failure")
        end
        @test failed[] === GR._with_sparse_scratch(identity, Float64)

        @test GR.SparseArrays.nnz(block.weights) > 2000

        # The explicitly threaded build and the production build — whichever way
        # the thread count sends the latter — both equal the serial reference.
        for other in (assemble(GOCore.True()), WeightBlock(production,
                GR._blockdenom(production, ndst)), block)
            @test other.weights.colptr == reference.weights.colptr
            @test other.weights.rowval == reference.weights.rowval
            @test all(other.weights.nzval .=== reference.weights.nzval)
            @test all(other.denom .=== reference.denom)
        end
    end

    @testset "a pair whose descent finds nothing" begin
        # Deep disjoint trees assemble an empty block.
        north = RasterGrid(DD.DimArray(zeros(8, 8),
            (DD.X(range(-3.5, 3.5; length = 8)), DD.Y(range(66.5, 73.5; length = 8)))))
        south = RasterGrid(DD.DimArray(zeros(8, 8),
            (DD.X(range(-3.5, 3.5; length = 8)), DD.Y(range(-73.5, -66.5; length = 8)))))
        @test !STI.isleaf(celltree(north))
        @test !STI.isleaf(celltree(south))

        block = conservative_block(north, 1:64, south, 1:64)
        @test GR.SparseArrays.nnz(block.weights) == 0
        @test block.denom == zeros(64)
    end

    @testset "a prepared destination changes no weight" begin
        # Both destination kinds: a raster lattice and a cell space.
        raster = RasterGrid(DD.DimArray(zeros(12, 6),
            (DD.X(range(-165.0, 165.0; length = 12)),
                DD.Y(range(-75.0, 75.0; length = 6)))); chunks = ([1:6, 7:12], [1:3, 4:6]))
        cells = ToyLonLatSpace(12, 6; chunks = (6, 3))
        for (dst, src) in ((raster, raster),
            (cells, ToyLonLatSpace(16, 8; chunks = (8, 4))))
            inds = ownedindices(dst, 3)
            sinds = ownedindices(src, 2)
            cache = GR.DestinationCache(dst, inds)
            prepared = GR.pairblock(Conservative(), dst, cache, src, sinds)
            plain = GR.pairblock(Conservative(), dst, inds, src, sinds)
            @test prepared.weights == plain.weights
            @test prepared.weights.colptr == plain.weights.colptr
            @test GR.SparseArrays.rowvals(prepared.weights) ==
                  GR.SparseArrays.rowvals(plain.weights)
            @test all(GR.SparseArrays.nzrange(prepared.weights, c) ==
                      GR.SparseArrays.nzrange(plain.weights, c)
                      for c in axes(prepared.weights, 2))
            @test all(prepared.weights.nzval .=== plain.weights.nzval)
            @test all(prepared.denom .=== plain.denom)
            @test prepared.reference === prepared.denom

            # And the generic coordinate-list route, which prepares nothing.
            reference = generic_pairblock(Conservative(), dst, inds, src, sinds)
            @test prepared.weights.rowval == reference.weights.rowval
            @test all(prepared.weights.nzval .=== reference.weights.nzval)

            # An empty source keeps the degenerate contract of the index form.
            empty_prepared = GR.pairblock(Conservative(), dst, cache, src, 1:0)
            empty_plain = GR.pairblock(Conservative(), dst, inds, src, 1:0)
            @test empty_prepared.denom == empty_plain.denom
            @test size(empty_prepared) == size(empty_plain)
        end
    end

    @testset "a prepared destination is built once and synthesized once" begin
        # A non-chunk range on a fallback space forces the restricted tree.
        xd = DD.X(-168.75:22.5:168.75)
        yd = DD.Y(-78.75:22.5:78.75)
        src = RasterGrid(DD.DimArray(zeros(16, 8), (xd, yd));
            chunks = ([1:8, 9:16], [1:4, 5:8]))
        dst = CellCountSpace(ToyLonLatSpace(8, 4; chunks = (8, 2)))
        inds = 5:20
        # The source's northern half, so the tile holds southern destination
        # cells neither chunk reaches.
        s1, s2 = ownedindices(src, 3), ownedindices(src, 4)

        cache = GR.DestinationCache(dst, inds)
        @test cache.inds === inds
        @test length(filledrows(cache)) == length(inds)
        @test !any(filledrows(cache))
        @test dst.builds[] == 1
        built = dst.cells[]

        # One task: two that read an empty row at once both synthesize it.
        sh1, sh2 = Base.ScopedValues.@with GR.OUTER_PARALLEL => true (
            GR.pairblock(Conservative(), dst, cache, src, s1),
            GR.pairblock(Conservative(), dst, cache, src, s2))

        # One restricted tree for the tile, whatever its block count.
        @test dst.builds[] == 1
        # One synthesis per prepared row, over both blocks together.
        @test dst.cells[] - built == count(filledrows(cache))
        # Every row a block weighs was prepared.
        @test all(filledrows(cache)[r] for r in GR.SparseArrays.rowvals(sh1.weights))
        @test all(filledrows(cache)[r] for r in GR.SparseArrays.rowvals(sh2.weights))
        # Rows the tile holds but neither source chunk reaches are never
        # synthesized.
        @test count(filledrows(cache)) == 12
        @test !any(filledrows(cache)[1:4])

        # Fresh preparations per block: the unprepared reference.
        b1 = dst.builds[]
        fr1 = GR.pairblock(Conservative(), dst, inds, src, s1)
        fr2 = GR.pairblock(Conservative(), dst, inds, src, s2)
        @test dst.builds[] - b1 == 2

        for (a, b) in ((sh1, fr1), (sh2, fr2))
            @test a.weights.colptr == b.weights.colptr
            @test a.weights.rowval == b.weights.rowval
            @test all(a.weights.nzval .=== b.weights.nzval)
            @test all(a.denom .=== b.denom)
        end
    end

    @testset "concurrent blocks share one prepared destination" begin
        xd = DD.X(-168.75:22.5:168.75)
        yd = DD.Y(-78.75:22.5:78.75)
        src = RasterGrid(DD.DimArray(zeros(16, 8), (xd, yd));
            chunks = ([1:8, 9:16], [1:4, 5:8]))
        dst = CellCountSpace(ToyLonLatSpace(8, 4; chunks = (8, 2)))
        inds = 1:32
        chunkinds = [ownedindices(src, s) for s in 1:nchunks(src)]

        cache = GR.DestinationCache(dst, inds)
        built = dst.cells[]
        tasks = map(chunkinds) do sinds
            Base.ScopedValues.@with GR.OUTER_PARALLEL => true begin
                Threads.@spawn GR.pairblock(Conservative(), dst, cache, src, sinds)
            end
        end
        blocks = [fetch(t)::WeightBlock for t in tasks]

        @test dst.builds[] == 1
        @test dst.cells[] - built >= count(filledrows(cache))
        # The whole tile is covered here, so every row was prepared.
        @test count(filledrows(cache)) == length(inds)

        for (block, sinds) in zip(blocks, chunkinds)
            reference = GR.pairblock(Conservative(), dst, inds, src, sinds)
            @test block.weights.colptr == reference.weights.colptr
            @test block.weights.rowval == reference.weights.rowval
            @test all(block.weights.nzval .=== reference.weights.nzval)
            @test all(block.denom .=== reference.denom)
        end
    end

    @testset "prepared geometry is charged to the budget, never to a tile's size" begin
        cells = ToyLonLatSpace(32, 16)
        raster = RasterGrid(DD.DimArray(zeros(12, 6),
            (DD.X(range(-165.0, 165.0; length = 12)),
                DD.Y(range(-75.0, 75.0; length = 6)))))
        ncell = Int(ncells(cells))

        # A raster cell is cheap to synthesize; an unknown space's is not.
        @test !GridInterface.has_expensive_cell_geometry(raster)
        @test GridInterface.has_expensive_cell_geometry(cells)
        @test GR.preparesdestination(Conservative(), cells)
        @test !GR.preparesdestination(Conservative(), raster)
        @test !GR.preparesdestination(BarycentricPoint(), cells)

        # Only a destination whose geometry is kept charges for it.
        percell = GR.destcellbytes(Conservative(), cells, ncell)
        @test percell > GR.DEST_BYTES_PER_CELL
        @test GR.destcellbytes(Conservative(), raster, Int(ncells(raster))) ==
              GR.DEST_BYTES_PER_CELL
        @test GR.destcellbytes(BarycentricPoint(), cells, ncell) ==
              GR.DEST_BYTES_PER_CELL

        # A tile is sized by the executor's own per-cell cost alone, whatever
        # the destination's geometry costs to keep.
        budget = 1 << 20
        @test GR._defaulttilesizes(1 << 20, 1, budget) ==
              [fld(GR.destcellbudget(budget), GR.DEST_BYTES_PER_CELL)]

        # Preparing takes what is left of the tile's share, and is refused
        # where it does not fit. A tile at the size cap cannot hold it.
        capped = only(GR._defaulttilesizes(1 << 20, 1, budget))
        @test !GR.destcellsfit(Conservative(), cells, capped, budget)
        @test GR.destcellsfit(Conservative(), cells,
            fld(GR.destcellbudget(budget), percell), budget)

        # The budget decides the polygon slots and nothing else. A refused tile
        # still has its tree hoisted: the tree is a function of the index set
        # alone, every block of the tile clips against the same one, and
        # rebuilding it per block is the cost preparing exists to remove.
        @test GR.preparedestination(Conservative(), cells, 1:ncell, 1 << 10).cells.entries.cell_geometry isa
              GridInterface.RecentCache
        @test GR.preparedestination(Conservative(), cells, 1:ncell,
            GR.DEFAULT_BUDGET).cells.entries.cell_geometry isa GridInterface.OnReadCache
        # A cheap destination and a point method keep no polygon at any budget,
        # and still share the tile's tree.
        @test GR.preparedestination(Conservative(), raster, 1:24,
            GR.DEFAULT_BUDGET).cells.entries.cell_geometry isa GridInterface.RecentCache
        @test GR.preparedestination(BarycentricPoint(), cells, 1:ncell,
            GR.DEFAULT_BUDGET).cells.entries.cell_geometry isa GridInterface.RecentCache
        # Either preparation answers with the tree it holds, built once.
        for prep in (GR.preparedestination(Conservative(), cells, 1:ncell, 1 << 10),
            GR.preparedestination(Conservative(), cells, 1:ncell, GR.DEFAULT_BUDGET))
            @test GR._destinationtree(cells, prep) === prep.tree
            @test prep.inds == 1:ncell
        end
        # An empty tile has no cell to probe, and prepares nothing.
        @test GR.DestinationCache(cells, 1:0) === nothing
        @test GR.preparedestination(Conservative(), cells, 1:0,
            GR.DEFAULT_BUDGET) === 1:0
    end

    @testset "the tree-only preparation reaches the index set's weights" begin
        dst = ToyLonLatSpace(8, 4)
        src = ToyLonLatSpace(16, 8)
        inds, sinds = 1:Int(ncells(dst)), 1:Int(ncells(src))

        # A budget too small for the polygons still hoists the tree.
        prepared = GR.preparedestination(Conservative(), dst, inds, 1 << 10)
        @test prepared.cells.entries.cell_geometry isa GridInterface.RecentCache

        block = GR.pairblock(Conservative(), dst, prepared, src, sinds)
        reference = GR.pairblock(Conservative(), dst, inds, src, sinds)
        @test block.weights.colptr == reference.weights.colptr
        @test block.weights.rowval == reference.weights.rowval
        @test all(block.weights.nzval .=== reference.weights.nzval)
        @test all(block.denom .=== reference.denom)

        # A degenerate side takes the generic route, as the index set does.
        @test GR.pairblock(Conservative(), dst, prepared, src, 1:0).weights ==
              GR.pairblock(Conservative(), dst, inds, src, 1:0).weights

        # A method with no prepared-geometry spelling names the tile's cells.
        method = T3CooMethod(Conservative())
        @test GR.pairblock(method, dst, prepared, src, sinds).weights ==
              GR.pairblock(method, dst, inds, src, sinds).weights
    end

    @testset "a method that reads no prepared geometry takes the tile's cells" begin
        dst = ToyLonLatSpace(4, 2)
        src = ToyLonLatSpace(8, 4)
        inds, sinds = 1:8, 1:32
        cache = GR.DestinationCache(dst, inds)

        method = T3CooMethod(Conservative())
        block = GR.pairblock(method, dst, cache, src, sinds)
        reference = GR.pairblock(method, dst, inds, src, sinds)
        @test block.weights == reference.weights
        @test all(block.denom .=== reference.denom)
        # It names the tile's cells through the space, and fills no slot.
        @test !any(filledrows(cache))
    end

    @testset "a prepared destination adds nothing to the clipping loop" begin
        dst = ToyLonLatSpace(8, 4)
        src = ToyLonLatSpace(16, 8)
        inds, sinds = 1:Int(ncells(dst)), 1:Int(ncells(src))
        m = manifold(dst)

        cache = GR.DestinationCache(dst, inds)
        foreach(row -> GridInterface.cell_geometry(cache.cells, row), eachindex(inds))
        @test count(filledrows(cache)) == length(inds)

        operator(dstcells) = CR.task_local_operator(
            GR.BlockAreaOperator(GR._intersectionoperator(m, src, dst), cache.map,
                GR.indexmap(sinds), GR._sourcecells(src), dstcells))
        cachedop = operator(cache.cells)
        memoop = operator(GR._destinationcells(dst, inds))
        rows, cols, vals = Int[], Int[], Float64[]
        sizehint!(rows, 8)
        sizehint!(cols, 8)
        sizehint!(vals, 8)
        item = (1, 1)
        # Warm both operators' memos and both vectors' capacity.
        # The engine hands the operator the two grids; their trees only drive
        # the candidate search.
        cachedop(rows, cols, vals, item, src, dst)
        memoop(rows, cols, vals, item, src, dst)
        cachedbytes = @allocated cachedop(rows, cols, vals, item, src, dst)
        memobytes = @allocated memoop(rows, cols, vals, item, src, dst)
        @test cachedbytes == 0
        @test cachedbytes <= memobytes
        @test length(rows) == 4
    end

    @testset "a scattered index set's tree preserves indices and weights" begin
        space = ToyLonLatSpace(8, 4)
        inds = [1, 4, 7, 10, 13, 18, 23, 28, 31]

        function leafindices!(out, node)
            if STI.isleaf(node)
                append!(out, first(e) for e in STI.child_indices_extents(node))
            else
                foreach(child -> leafindices!(out, child), STI.getchild(node))
            end
            return out
        end

        function candidates(tree, other)
            out = Tuple{Int,Int}[]
            STI.dual_depth_first_search(GO.Extents.intersects, tree, other) do i, j
                push!(out, (i, j))
            end
            return sort!(out)
        end

        other_space = ToyLonLatSpace(16, 8)
        other = celltree(other_space)
        # The grid's own restricted tree: its leaves emit exactly `inds`.
        # On a structured grid that is the quadtree masked to `inds`, whose
        # weights are its windows' (an upper bound on the members below).
        tree = subtree(space, inds)
        @test sort!(leafindices!(Int[], tree)) == sort(inds)
        @test GridInterface.split_weight(tree) >= length(inds)
        STI.isleaf(tree) || @test sum(GridInterface.split_weight, STI.getchild(tree)) ==
                                  GridInterface.split_weight(tree)
        reference_weights = CR.intersection_areas(manifold(space), GOCore.False(),
            other_space, space; dst_tree = other, src_tree = tree, progress = false)
        # The generic packed R-tree over the same cells, at any node capacity,
        # names the same leaves and clips to the same weights.
        reference_pairs = nothing
        for capacity in (2, 3, 16)
            packed = GridInterface.fallback_subtree(manifold(space), space, inds, capacity)
            @test sort!(leafindices!(Int[], packed)) == sort(inds)
            @test GridInterface.split_weight(packed) == length(inds)
            pairs = candidates(packed, other)
            weights = CR.intersection_areas(manifold(space), GOCore.False(), other_space, space;
                dst_tree = other, src_tree = packed, progress = false)
            @test weights == reference_weights
            if reference_pairs === nothing
                reference_pairs = pairs
            else
                @test pairs == reference_pairs
            end
        end
    end

    @testset "packed fallback and native cursor blocks are identical" begin
        dst = ToyLonLatSpace(8, 4)
        src = ToyLonLatSpace(16, 8)
        native_dst, native_src = celltree(dst), celltree(src)
        fallback_dst = GridInterface.fallback_subtree(manifold(dst), dst, 1:ncells(dst), 3)
        fallback_src = GridInterface.fallback_subtree(manifold(src), src, 1:ncells(src), 2)

        m = manifold(dst)
        reference = CR.intersection_areas(m, GOCore.False(), dst, src;
            dst_tree = native_dst, src_tree = native_src, progress = false)
        serial = CR.intersection_areas(m, GOCore.False(), dst, src;
            dst_tree = fallback_dst, src_tree = fallback_src, progress = false)
        threaded = CR.intersection_areas(m, GOCore.True(), dst, src;
            dst_tree = fallback_dst, src_tree = fallback_src, progress = false)
        @test serial == reference
        @test threaded == serial
    end

    @testset "recent cells change nothing, and hits return the built value" begin
        space = ToyLonLatSpace(16, 8)
        cells = GR._sourcecells(space)
        slots = cells.entries.cell_geometry.n
        a = getcell(cells, 5)
        @test a == getcell(space, 5)
        # A hit returns the stored object; a colliding key rebuilds.
        @test getcell(cells, 5) === a
        @test getcell(cells, 5 + slots) == getcell(space, 5 + slots)
        @test getcell(cells, 5) !== a
        @test getcell(cells, 5) == a
        # A raster's cheap cells are held too, and read through its chunking.
        raster = RasterGrid(DD.DimArray(zeros(12, 6), (DD.X(range(-165.0, 165.0; length = 12)),
            DD.Y(range(-75.0, 75.0; length = 6)))))
        @test getcell(GR._sourcecells(GR._withchunks(raster)), 7) == getcell(raster, 7)
        @test GR._sourcecells(GR._withchunks(raster)).entries.cell_geometry isa GridInterface.RecentCache
    end

    @testset "every conservative block adopts the assembled matrix unchanged" begin
        dst = ToyLonLatSpace(4, 2)
        src = ToyLonLatSpace(8, 4)

        # The seam, against the generic coordinate-list assembly it replaces.
        fast = GR.pairblock(Conservative(), dst, 1:8, src, 1:32)
        slow = generic_pairblock(Conservative(), dst, 1:8, src, 1:32)
        @test fast.weights.colptr == slow.weights.colptr
        @test fast.weights.rowval == slow.weights.rowval
        @test all(fast.weights.nzval .=== slow.weights.nzval)
        @test all(fast.denom .=== slow.denom)
        # Both routes report denominators, and both reference them rather than
        # the row sums a method reporting none would leave.
        @test fast.reference === fast.denom
        @test slow.reference === slow.denom

        # The eager whole domain is that seam and nothing else.
        eager = GR.wholeblock(Conservative(), dst, src)
        @test eager.weights.colptr == fast.weights.colptr
        @test eager.weights.rowval == fast.weights.rowval
        @test all(eager.weights.nzval .=== fast.weights.nzval)
        @test all(eager.denom .=== fast.denom)

        # So is a chunked plan's pair, over a source chunk that is neither the
        # whole domain nor contiguous.
        chunked = ToyLonLatSpace(8, 4; chunks = (4, 2))
        plan = ChunkedPlan(Conservative(), Weighted(0.5), dst, chunked;
            storage = PerChunk())
        for s in 1:nchunks(chunked)
            sinds = ownedindices(chunked, s)
            pair = GR.buildblock(plan, 1:8, sinds)
            reference = generic_pairblock(Conservative(), dst, 1:8, chunked, sinds)
            @test pair.weights.colptr == reference.weights.colptr
            @test pair.weights.rowval == reference.weights.rowval
            @test all(pair.weights.nzval .=== reference.weights.nzval)
            @test all(pair.denom .=== reference.denom)
            @test pair.reference === pair.denom
        end
    end

    @testset "a plan resolves each space's chunk list once" begin
        dst = CountingSpace(ToyLonLatSpace(8, 4; chunks = (4, 2)))
        src = CountingSpace(ToyLonLatSpace(16, 8; chunks = (4, 4)))
        plan = ChunkedPlan(Conservative(), Weighted(0.5), dst, src; storage = PerChunk())
        bare = ChunkedPlan(Conservative(), Weighted(0.5), dst.space, src.space;
            storage = PerChunk())
        dst.chunkreads[] = src.chunkreads[] = 0
        for d in 1:nchunks(dst.space), s in GR.sourcesof(GR.dependencies(plan), d)
            pair = GR.buildblock(plan, d, Int(s))
            reference = GR.buildblock(bare, d, Int(s))
            @test pair.weights == reference.weights
            @test all(pair.denom .=== reference.denom)
        end
        @test dst.chunkreads[] == 0
        @test src.chunkreads[] == 0
    end

    @testset "a conservative pair assembles no coordinate list" begin
        dst = ToyLonLatSpace(24, 12)
        src = ToyLonLatSpace(96, 48)
        di, si = 1:Int(ncells(dst)), 1:Int(ncells(src))
        # Serial assembly, so the two routes differ by what they allocate and
        # by nothing else.
        Base.ScopedValues.@with GR.OUTER_PARALLEL => true begin
            adopted = GR.pairblock(Conservative(), dst, di, src, si)
            generic_pairblock(Conservative(), dst, di, src, si)
            nz = GR.SparseArrays.nnz(adopted.weights)
            adoptbytes = @allocated GR.pairblock(Conservative(), dst, di, src, si)
            coobytes = @allocated generic_pairblock(Conservative(), dst, di, src, si)
            # A coordinate list holds a row, a column and a value for every
            # entry, before the second matrix assembled from it.
            @test coobytes - adoptbytes >= 24 * nz
        end
    end

    @testset "a wrapper takes the build it forwards" begin
        dst = ToyLonLatSpace(4, 2)
        src = ToyLonLatSpace(8, 4)
        field = collect(reshape(1.0:32.0, 8, 4))
        reference = GR.pairblock(Conservative(), dst, 1:8, src, 1:32)

        # Forwarding `pairblock` takes the inner method's own assembly and
        # never reaches the generic route.
        adopt = T3AdoptMethod(Conservative())
        block = GR.wholeblock(adopt, dst, src)
        @test block.weights.colptr == reference.weights.colptr
        @test block.weights.rowval == reference.weights.rowval
        @test all(block.weights.nzval .=== reference.weights.nzval)
        @test all(block.denom .=== reference.denom)
        @test adopt.builds[] == 1
        @test adopt.fallbacks[] == 0

        # Forwarding `buildweights!` alone keeps the generic route, for the
        # same values.
        emit = T3CooMethod(Conservative())
        generic = GR.wholeblock(emit, dst, src)
        @test emit.builds[] == 1
        @test generic.weights == reference.weights
        @test generic.denom == reference.denom
        @test generic.reference === generic.denom

        # One block carries one denominator, computed where it was built: a
        # reused plan applies the stored one and builds nothing further.
        counted = T3AdoptMethod(Conservative())
        plan = plan_regrid(field; to = dst, from = src, method = counted, lazy = false)
        @test counted.builds[] == 1
        @test plan.block.reference === plan.block.denom
        first = regrid(field, plan)
        @test regrid(field, plan) == first
        @test counted.builds[] == 1
        @test counted.fallbacks[] == 0
        @test first == regrid(field; to = dst, from = src, lazy = false)

        # A chunked plan makes the same choice for both wrappers.
        chunkedadopt = T3AdoptMethod(Conservative())
        chunkedemit = T3CooMethod(Conservative())
        adoptpair = GR.buildblock(ChunkedPlan(chunkedadopt, Weighted(0.5), dst, src;
            storage = PerChunk()), 1, 1)
        emitpair = GR.buildblock(ChunkedPlan(chunkedemit, Weighted(0.5), dst, src;
            storage = PerChunk()), 1, 1)
        @test adoptpair.weights == emitpair.weights
        @test adoptpair.denom == emitpair.denom
        @test chunkedadopt.builds[] == 1
        @test chunkedadopt.fallbacks[] == 0
        @test chunkedemit.builds[] == 1
    end

    @testset "empty sides keep the denominator asymmetry" begin
        dst = ToyLonLatSpace(4, 2)
        src = ToyLonLatSpace(8, 4)

        # No destination returns before denominators are declared, no source
        # after, so the two sides report differently. Both are the generic
        # route's answer, entry for entry.
        nodst = GR.weightblock(Conservative(), dst, 1:0, src, 1:32)
        @test size(nodst) == (0, 32)
        @test nodst.denom === nothing
        @test isempty(nodst.reference)

        nosrc = GR.weightblock(Conservative(), dst, 1:8, src, 1:0)
        @test size(nosrc) == (8, 0)
        @test nosrc.denom == zeros(8)
        @test nosrc.reference === nosrc.denom

        for (di, si) in ((1:0, 1:32), (1:8, 1:0), (1:0, 1:0))
            seam = GR.weightblock(Conservative(), dst, di, src, si)
            plain = generic_pairblock(Conservative(), dst, di, src, si)
            @test size(seam) == size(plain)
            @test typeof(seam.denom) === typeof(plain.denom)
            @test seam.denom == plain.denom
            @test seam.weights == plain.weights
        end
    end

    @testset "disjoint chunks keep zero denominators" begin
        north = ToyLonLatSpace(3, 1; lat = (60.0, 90.0))
        south = ToyLonLatSpace(3, 1; lat = (-90.0, -60.0))
        block = conservative_block(north, 1:3, south, 1:3)

        # Disjoint conservative blocks retain zero denominators.
        @test GR.SparseArrays.nnz(block.weights) == 0
        @test block.denom == zeros(3)

        # An adopted assembly with nothing in it reports them too, rather than
        # falling back on the row sums of no weights.
        seam = GR.weightblock(Conservative(), north, 1:3, south, 1:3)
        @test GR.SparseArrays.nnz(seam.weights) == 0
        @test seam.denom == zeros(3)
        @test seam.reference === seam.denom
    end

    @testset "the analytic locator builds the tree locator's block" begin
        healpix = DGG.levelgrid(DGG.HEALPixSystem(), 3)
        igeo7 = DGG.levelgrid(DGG.IGeo7System(), 2)
        rng = Random.MersenneTwister(7)

        function identical(a, b)
            @test a.weights.colptr == b.weights.colptr
            @test a.weights.rowval == b.weights.rowval
            @test all(a.weights.nzval .=== b.weights.nzval)
            @test all(a.denom .=== b.denom)
        end

        # The `(src, dst)` pairs a block holds weights for, in space indices.
        function weightedpairs(block, dinds, sinds)
            W = block.weights
            return Set((sinds[col], dinds[W.rowval[t]])
                for col in axes(W, 2) for t in GR.SparseArrays.nzrange(W, col))
        end

        for (dst, src) in ((igeo7, healpix), (healpix, igeo7))
            ndst, nsrc = ncells(dst), ncells(src)
            whole = 1:ndst
            chunk = (ndst ÷ 3):(2ndst ÷ 3)
            scattered = sort!(Random.randperm(rng, ndst)[1:ndst ÷ 4])
            for dinds in (whole, chunk, scattered), threaded in (false, true)
                # Tree nodes and walk caps bound cells differently, so the two
                # candidate sets differ; both must hold every weighted pair.
                tree = GR.overlappairs(TreeLocator(), dst, dinds, src, 1:nsrc; threaded)
                walk = GR.overlappairs(AnalyticLocator(), dst, dinds, src, 1:nsrc; threaded)
                weighted = weightedpairs(
                    GR.pairblock(Conservative(), dst, dinds, src, 1:nsrc), dinds, 1:nsrc)
                @test weighted ⊆ Set(walk)
                @test weighted ⊆ Set(tree)
                @test allunique(walk)
                @test walk == GR.overlappairs(AnalyticLocator(), dst, dinds, src, 1:nsrc;
                    threaded = false)

                # `pairblock` reads the module's threading policy, so both
                # states of it are exercised through `OUTER_PARALLEL`.
                GR.@with GR.OUTER_PARALLEL => !threaded begin
                    identical(GR.pairblock(Conservative(), dst, dinds, src, 1:nsrc, AnalyticLocator()),
                        GR.pairblock(Conservative(), dst, dinds, src, 1:nsrc))
                    coo = WeightCOO(length(dinds))
                    buildweights!(coo, Conservative(), dst, dinds, src, 1:nsrc, AnalyticLocator())
                    identical(WeightBlock(coo, length(dinds), nsrc),
                        GR.pairblock(Conservative(), dst, dinds, src, 1:nsrc))
                end
            end

            # Restricted source sets, contiguous and scattered.
            srange = (nsrc ÷ 5):(nsrc ÷ 2)
            sscattered = sort!(Random.randperm(rng, nsrc)[1:nsrc ÷ 3])
            for sinds in (srange, sscattered), dinds in (whole, scattered)
                identical(GR.pairblock(Conservative(), dst, dinds, src, sinds, AnalyticLocator()),
                    GR.pairblock(Conservative(), dst, dinds, src, sinds))
            end

            # A prepared destination takes the locator too.
            cache = GR.DestinationCache(dst, chunk)
            identical(GR.pairblock(Conservative(), dst, cache, src, 1:nsrc, AnalyticLocator()),
                GR.pairblock(Conservative(), dst, chunk, src, 1:nsrc))

            # The plan carries the locator down to every block.
            data = rand(rng, nsrc)
            plain = plan_regrid(data; from = src, to = dst, lazy = false)
            analytic = plan_regrid(data; from = src, to = dst, lazy = false,
                locator = AnalyticLocator())
            @test analytic.locator === AnalyticLocator()
            @test plain.locator === nothing
            @test GR._candidatelocator(dst, src) === TreeLocator()
            @test typeof(analytic) === typeof(plain)
            identical(analytic.block, plain.block)
            @test occursin("AnalyticLocator", sprint(show, analytic))
            @test !occursin("Locator", sprint(show, plain))
            lazyplan = plan_regrid(data; from = src, to = dst, lazy = true,
                locator = AnalyticLocator())
            @test lazyplan.locator === AnalyticLocator()
            # The plan stores each grid with its chunk list.
            @test parent(lazyplan.dst_space) === dst && parent(lazyplan.src_space) === src
            treeplan = plan_regrid(data; from = src, to = dst, lazy = true)
            @test nchunks(dst) > 2 && nchunks(src) > 2
            for key in ((1, 1), (nchunks(dst), 2), (2, nchunks(src)))
                identical(GR.buildblock(lazyplan, key...), GR.buildblock(treeplan, key...))
            end
        end

        @testset "locatecell agrees between locators" begin
            for space in (healpix, igeo7)
                n = ncells(space)
                inds = (n ÷ 4):(3n ÷ 4)
                # Both systems' chart edges are curves the polygon replaces by
                # chords. The tree answers by chord polygon and the walk by the
                # system's true cell, so for a point in the sliver between the
                # two the tree names the neighbour whose chord polygon holds it.
                points = Random.Xoshiro(11)
                for _ in 1:400
                    p = GO.UnitSphericalPoint(LinearAlgebra.normalize(randn(points, 3)))
                    tree = GR.locatecell(TreeLocator(), space, 1:n, p)
                    walk = GR.locatecell(AnalyticLocator(), space, 1:n, p)
                    @test walk != 0
                    @test walk == cellat(space, p)
                    if tree != walk
                        @test tree in cellneighbors(space, walk)
                        @test GR._cellcontains(getcell(space, tree), p) === true
                    end
                    restricted = GR.locatecell(TreeLocator(), space, inds, p)
                    @test restricted == (tree in inds ? tree - first(inds) + 1 : 0)
                    @test GR.locatecell(AnalyticLocator(), space, inds, p) ==
                          (walk in inds ? walk - first(inds) + 1 : 0)
                end
                @test GR.locatecell(AnalyticLocator(), space, 1:n, cellcentroid(space, 5)) == 5
                @test GR.locatecell(TreeLocator(), space, 1:n, cellcentroid(space, 5)) == 5
                @test GR.locatecell(TreeLocator(), space, 6:n, cellcentroid(space, 5)) == 0
            end
        end

        @testset "the walk assembles through ConservativeRegridding's public engine" begin
            # `_intersectionareas(::AnalyticLocator)` hands the walked pairs to
            # the positional-pairs form of CR's public `intersection_areas`, so
            # nothing it reaches is private and a CR change must fail here.
            for name in (:intersection_areas, :SparseMatrixAssemblyCache, :InPlace,
                         :work_items, :output_matrix_size, :task_local_operator)
                @test Base.ispublic(CR, name)
            end
            @test hasmethod(CR.intersection_areas, Tuple{GOCore.Spherical{Float64},
                GOCore.True,Any,Any,Vector{Tuple{Int,Int}}})
            @test hasmethod(CR.intersection_areas, Tuple{GOCore.Spherical{Float64},
                GOCore.False,Any,Any,Vector{Tuple{Int,Int}}})
        end

        @testset "a method that knows no locator keeps its own build" begin
            n = ncells(healpix)
            for (method, value) in ((T5PairOnly(), 2.0), (T5SeamOnly(), 3.0))
                for locator in (nothing, TreeLocator(), AnalyticLocator())
                    block = GR.weightblock(method, healpix, 1:4, igeo7, 1:3, locator)
                    @test Matrix(block.weights) == fill(value, 4, 3)
                    @test Matrix(GR.wholeblock(method, healpix, igeo7, locator).weights) ==
                          fill(value, n, ncells(igeo7))
                end
                @test Matrix(GR.buildblock(
                    GR.ChunkedPlan(method, Weighted(0.5), healpix, igeo7;
                        locator = AnalyticLocator()), 1, 1).weights) ==
                      fill(value, length(ownedindices(healpix, 1)),
                          length(ownedindices(igeo7, 1)))
            end
        end

        @testset "an analytic locator walks a raster" begin
            geographic(nx, ny; lat = (-90.0, 90.0)) = RasterGrid(DD.DimArray(zeros(nx, ny),
                (DD.X(range(-180 + 180 / nx, 180 - 180 / nx; length = nx)),
                    DD.Y(range(lat[1] + (lat[2] - lat[1]) / 2ny,
                        lat[2] - (lat[2] - lat[1]) / 2ny; length = ny)))))
            coarse = geographic(24, 12)
            fine = geographic(48, 24)
            @test hasanalyticlocation(coarse)
            @test hasanalyticlocation(fine)

            # Two rasters: the coarser is walked, the finer supplies the seeds.
            @test GR._walksdestination(coarse, 1:ncells(coarse), fine, 1:ncells(fine))
            @test !GR._walksdestination(fine, 1:ncells(fine), coarse, 1:ncells(coarse))
            for (dst, src) in ((coarse, fine), (fine, coarse)), threaded in (false, true)
                GR.@with GR.OUTER_PARALLEL => threaded begin
                    identical(GR.pairblock(Conservative(), dst, 1:ncells(dst), src, 1:ncells(src),
                            AnalyticLocator()),
                        GR.pairblock(Conservative(), dst, 1:ncells(dst), src, 1:ncells(src)))
                end
            end

            # Raster and HEALPix: the raster is walked when it is the coarser side.
            @test ncells(coarse) < ncells(healpix) < ncells(fine)
            @test GR._walksdestination(coarse, 1:ncells(coarse), healpix, 1:ncells(healpix))
            @test !GR._walksdestination(fine, 1:ncells(fine), healpix, 1:ncells(healpix))
            for (dst, src) in ((coarse, healpix), (healpix, coarse), (fine, healpix), (healpix, fine))
                identical(GR.pairblock(Conservative(), dst, 1:ncells(dst), src, 1:ncells(src),
                        AnalyticLocator()),
                    GR.pairblock(Conservative(), dst, 1:ncells(dst), src, 1:ncells(src)))
            end

            # The cap over the corners covers the ring the clipper measures. A
            # cell against a pole is a triangle with the pole as one corner.
            polar(space, i) = any(p -> abs(p[3]) == 1.0, cellcorners(space, i))
            for space in (fine, geographic(12, 4; lat = (70.0, 90.0)),
                    geographic(12, 4; lat = (-90.0, -70.0)))
                @test all(1:ncells(space)) do i
                    cap = cellcap(space, i)
                    all(GI.getpoint(getcell(space, i))) do q
                        GR.US._contains(cap, USPoint(GI.x(q), GI.y(q), GI.z(q)))
                    end
                end
                @test all(i -> length(cellcorners(space, i)) == (polar(space, i) ? 3 : 4),
                    1:ncells(space))
                @test count(i -> polar(space, i), 1:ncells(space)) == (space === fine ? 96 : 12)
            end

            @testset "lattice neighbours" begin
                nx, ny = 48, 24
                interior = GR.localindex(fine, 5, 5)
                ring = cellneighbors(fine, interior)
                @test length(ring) == 8
                @test Set(ring) == Set(GR.localindex(fine, 5 + dx, 5 + dy)
                    for dx in -1:1, dy in -1:1 if (dx, dy) != (0, 0))
                # A polar cell touches every other cell of its row at the pole.
                @test length(cellneighbors(fine, GR.localindex(fine, 5, 1))) == nx - 1 + 3
                corner = cellneighbors(fine, GR.localindex(fine, 1, 1))
                @test length(corner) == nx - 1 + 3
                @test GR.localindex(fine, nx, 1) in corner
                @test GR.localindex(fine, nx, 2) in corner
                @test GR.localindex(fine, 1, 1) ∉ corner
                @test all(i -> all(j -> i in cellneighbors(fine, j), cellneighbors(fine, i)),
                    1:ncells(fine))
                f(s, i) = (cellneighbors(s, i); @allocated cellneighbors(s, i))
                @test f(fine, interior) == 0

                # Without the period the columns stop at the antimeridian, and
                # these rows stop short of the poles: a corner cell has three
                # neighbours.
                open = RasterGrid(DD.DimArray(zeros(nx, ny),
                    (DD.X(range(-175, 175; length = nx)), DD.Y(range(-85, 85; length = ny))));
                    xperiod = nothing)
                @test length(cellneighbors(open, GR.localindex(open, 1, 1))) == 3
                @test length(cellneighbors(open, GR.localindex(open, nx, ny))) == 3
                @test length(cellneighbors(open, GR.localindex(open, 1, 5))) == 5
                @test GR.localindex(open, nx, 5) ∉ cellneighbors(open, GR.localindex(open, 1, 5))
            end

            @testset "locatecell agrees between locators" begin
                n = ncells(fine)
                inds = (n ÷ 4):(3n ÷ 4)
                # A graticule cell's parallels are curves the polygon replaces
                # by chords, so as for the DGG systems a point in the sliver
                # between them may be named to a neighbour by the tree.
                points = Random.Xoshiro(13)
                for _ in 1:400
                    p = GO.UnitSphericalPoint(LinearAlgebra.normalize(randn(points, 3)))
                    tree = GR.locatecell(TreeLocator(), fine, 1:n, p)
                    walk = GR.locatecell(AnalyticLocator(), fine, 1:n, p)
                    @test walk != 0
                    @test walk == cellat(fine, p)
                    if tree != walk
                        @test tree in cellneighbors(fine, walk)
                        @test GR._cellcontains(getcell(fine, tree), p) === true
                    end
                    @test GR.locatecell(AnalyticLocator(), fine, inds, p) ==
                          (walk in inds ? walk - first(inds) + 1 : 0)
                end
                @test GR.locatecell(AnalyticLocator(), fine, 1:n, cellcentroid(fine, 5)) == 5
            end

            @testset "a raster without an inverse chart is not walked" begin
                blind = RasterGrid(DD.DimArray(zeros(24, 12),
                    (DD.X(range(-172.5, 172.5; length = 24)),
                        DD.Y(range(-82.5, 82.5; length = 12))));
                    unit_sphere_to_native = nothing)
                @test !hasanalyticlocation(blind)
                @test_throws ArgumentError GR.overlappairs(AnalyticLocator(),
                    blind, 1:ncells(blind), blind, 1:ncells(blind); threaded = false)
                @test_throws ArgumentError GR.pairblock(Conservative(),
                    blind, 1:ncells(blind), blind, 1:ncells(blind), AnalyticLocator())
                # Paired with a walkable side, the other side is walked.
                @test !GR._walksdestination(blind, 1:ncells(blind), healpix, 1:ncells(healpix))
                identical(GR.pairblock(Conservative(), blind, 1:ncells(blind), healpix,
                        1:ncells(healpix), AnalyticLocator()),
                    GR.pairblock(Conservative(), blind, 1:ncells(blind), healpix, 1:ncells(healpix)))
            end
        end
    end
end
