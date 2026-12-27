# Compare the indexed `neighbors` iterator with per-cell neighbour calls.

module NeighborhoodTests

using Test
import DiscreteGlobalGrids as DGG
import DimensionalData as DD
import Extents
using SmallCollections: SmallVector

using DiscreteGlobalGrids: levelgrid, ncells, cell_id, localindex, globalindex,
    neighbors, ring, neighborcount, level, rawid, has_sorted_subtrees,
    cellidtypes, cell_centroid, cell_boundary, cell_area, cell_extent,
    cell_geometry, PartialGrid, subtree,
    CellVector, CellLookup, MultiOrderCoverage, AuthalicSystem, Vertex, Edge,
    query, system, SubsetIndexedCell, Cells

include(joinpath(@__DIR__, "..", "..", "helpers.jl"))
using .DGGTestHelpers: syslabel, sweepcovers

const FB = DGG.Fallbacks
const EN = DGG.Engine

# ---------------------------------------------------------------------------
# Systems and subset shapes covered by the sweep.
# ---------------------------------------------------------------------------

const SWEEP = [
    (DGG.IGeo7System(), 1, 3, 8),
    (DGG.H3System(), 1, 3, 7),
    (DGG.HEALPixSystem(), 1, 4, 11),
    (DGG.A5System(), 1, 3, 11),
    (DGG.S2System(), 1, 4, 11),
    (DGG.ISEA4RSystem(), 1, 4, 11),
    (AuthalicSystem(DGG.IGeo7System()), 1, 3, 8),
]

@testset "the sweep covers every registered system" begin
    sweepcovers(SWEEP)
end

const TILE = Extents.Extent(X=(10.0, 11.0), Y=(46.0, 47.0))

rooted(sys, base, depth) =
    CellVector(subtree(sys, cell_id(levelgrid(sys, base), 3), base + depth))

nwindows(cv) = EN.nwindows(EN.windows(cv))

# Measure behind a typed function barrier. At testset top level, Julia boxes
# even a native SmallVector return and reports that box as an
# allocation; a hot caller specializes on the lookup type.
lookup_neighbor_bytes(lk, conn) =
    @allocated neighbors(lk, 1; connectivity = conn)

@testset "$(syslabel(sys))" for (sys, base, depth, covlvl) in SWEEP
    sub = rooted(sys, base, depth)
    coverage = CellVector(query(sys, MultiOrderCoverage(TILE); level=covlvl))
    # The coverage must exercise window transitions.
    @test nwindows(coverage) > 1

    @testset "$label" for (label, cv) in
                          ("one rooted subtree" => sub,
                           "multi-window coverage" => coverage)
        for conn in (Vertex(), Edge())
            # Cells and ring order match the per-cell form.
            res = collect(neighbors(cv; connectivity = conn))
            @test length(res) == length(cv)
            @test all(eachindex(res)) do k
                c = cv[k]
                cv[localindex(res[k][1])] == c &&
                    [cv[localindex(h)] for h in res[k][2]] ==
                    collect(neighbors(cv, c; connectivity = conn))
            end
            # Every handle carries the local index resolved from its cell.
            @test all(neighbors(cv; connectivity = conn)) do (c, nbrs)
                localindex(cv, convert(eltype(cv), c)) == localindex(c) &&
                    all(h -> localindex(cv, convert(eltype(cv), h)) == localindex(h), nbrs)
            end
        end
    end

    # Compare stored indices explicitly because handle equality uses cell ids.
    @testset "the grid and lookup forms are the vector's" begin
        same(a, b) = convert(eltype(sub), a) == convert(eltype(sub), b) && localindex(a) == localindex(b)
        agree(x, y) = length(x) == length(y) &&
                      all(same(cx, cy) && length(nx) == length(ny) &&
                          all(splat(same), zip(nx, ny))
                          for ((cx, nx), (cy, ny)) in zip(x, y))
        pg = subtree(sys, cell_id(levelgrid(sys, base), 3), base + depth)
        @test agree(collect(neighbors(pg)), collect(neighbors(sub)))
        @test agree(collect(neighbors(CellLookup(sub))), collect(neighbors(sub)))
    end

    @testset "compressed lookup keeps the indexed one-ring inline" begin
        lk = CellLookup(coverage)
        capacity = DGG.maxneighbors(sys)
        for conn in (Vertex(), Edge())
            got = neighbors(lk, 1; connectivity = conn)
            want = [localindex(lk, c) for c in
                    neighbors(coverage, coverage[1]; connectivity = conn)]
            @test got isa SmallVector{capacity,Int}
            @test collect(got) == want

            # The lookup call is the shape used by
            # `neighbors(lookup(cube)[1], i)`. Warm it before measuring.
            neighbors(lk, 1; connectivity = conn)
            # `--check-bounds=yes` deliberately prevents scalar replacement
            # inside inline builders and boxes the isbits result. The package's
            # normal bounds mode keeps this hot call allocation-free.
            @test lookup_neighbor_bytes(lk, conn) == 0 skip =
                Base.JLOptions().check_bounds == 1
        end
    end
end

@testset "an empty subset iterates to nothing" begin
    sys = DGG.IGeo7System()
    empty = CellVector(PartialGrid(sys, 3, first(cellidtypes(sys))[]))
    @test isempty(collect(neighbors(empty)))
end

# ---------------------------------------------------------------------------
# System-generic handle behavior.
# ---------------------------------------------------------------------------

@testset "a handle is its cell everywhere but at the fast path" begin
    sys = DGG.IGeo7System()
    cv = rooted(sys, 1, 3)
    h, nbrs = first(neighbors(cv))
    c = cv[localindex(h)]

    @test h == c && c == h && h == first(neighbors(cv))[1]
    @test hash(h) == hash(c)
    @test convert(typeof(c), h) === c
    @test level(h) == level(c)
    @test isbitstype(typeof(h)) && sizeof(typeof(h)) == 16

    # `show` names the wrapper and the index: printing as the bare cell is
    # what leaves a caller with no way to guess what it is holding.
    s = sprint(show, h)
    @test occursin("SubsetIndexedCell", s) && occursin(sprint(show, c), s)
    @test occursin("index $(localindex(h))", s)
    @test sprint(show, MIME"text/plain"(), h) == s

    # Read-only verbs answer for the cell, so a handle needs no unwrapping.
    grid = levelgrid(sys, level(c))
    @test all((cell_centroid, cell_boundary, cell_area, cell_extent,
        cell_geometry, globalindex, neighbors, neighborcount)) do f
        f(grid, h) == f(grid, c)
    end
    @test localindex(cv, h) == localindex(cv, c)
    @test ring(grid, h, 2) == ring(grid, c, 2)
    @test rawid(h) == rawid(c)

    A = DD.DimArray(collect(1.0:length(cv)), (Cells(CellLookup(cv)),))
    # Handles read and write their stored index.
    @test A[h] == parent(A)[localindex(h)]
    A[h] = -1.0
    @test parent(A)[localindex(h)] == -1.0
    # An in-range index is used without resolving the cell id.
    wrong = SubsetIndexedCell(c, 7)
    @test A[wrong] == parent(A)[7]
    # Bare cells use the selector path.
    @test A[DD.At(c)] == A[h]
end

# The multi-window sweep allocates nothing after warmup.
@testset "the sweep allocates nothing" begin
    sys = DGG.IGeo7System()
    coverage = CellVector(query(sys, MultiOrderCoverage(TILE); level=8))
    @test nwindows(coverage) > 1
    sweeploop(it) = (n = 0; for (c, nbrs) in it
        n += localindex(c)
        for h in nbrs
            n += localindex(h)
        end
    end; n)
    it = neighbors(coverage)
    sweeploop(it)
    @test @allocated(sweeploop(it)) == 0 broken = VERSION < v"1.12"
end

end # module NeighborhoodTests
