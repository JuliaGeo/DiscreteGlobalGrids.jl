# A GridInterface grid of another package: everything that does not move between
# levels works on it. Both grids here are 24 x 12 lon/lat lattices, so cells,
# neighbours and areas are known without asking them. `TileGrid` names its cells
# with typed ids; `RegularGrid` is GridInterface's own and names them by index.

module TestStandaloneGrid

using Test
using DiscreteGlobalGrids
import DiscreteGlobalGrids as DGG
import DimensionalData as DD
import Extents
import GeometryOps as GO
import GeometryOpsCore as GOCore
import GridInterface
import Statistics: mean
using GridInterface.Structured: RegularGrid

const NLON, NLAT, STEP = 24, 12, 15.0

struct TileCell <: AbstractCellID
    n::Int
end
DGG.rawid(c::TileCell) = c.n
Base.isless(a::TileCell, b::TileCell) = isless(a.n, b.n)

struct TileGrid end
GridInterface.isgrid(::TileGrid) = true
GridInterface.cellshape(::TileGrid) = GridInterface.ConvexCells()
GOCore.best_manifold(::TileGrid) = GO.Spherical(; radius=1.0)
DGG.ncells(::TileGrid) = NLON * NLAT
DGG.cell_id(::TileGrid, i::Int) = TileCell(i + 100)

# Column 0:23 and row 0:11 of a cell, and back.
colrow(c::TileCell) = (j = c.n - 101; (j % NLON, j ÷ NLON))
tile(i, j) = TileCell(101 + mod(i, NLON) + NLON * j)
sph(lon, lat) = GO.UnitSphericalPoint(cosd(lat) * cosd(lon), cosd(lat) * sind(lon), sind(lat))

function DGG.cell_boundary(::TileGrid, k::Integer)
    i, j = colrow(TileCell(k + 100))
    w, s = -180 + STEP * i, -90 + STEP * j
    e, n = w + STEP, s + STEP
    j == 0 && return [sph(0.0, -90.0), sph(e, n), sph(w, n)]
    j == NLAT - 1 && return [sph(w, s), sph(e, s), sph(0.0, 90.0)]
    return [sph(w, s), sph(e, s), sph(e, n), sph(w, n)]
end
function DGG.cell_centroid(::TileGrid, k::Integer)
    i, j = colrow(TileCell(k + 100))
    return sph(-180 + STEP * (i + 0.5), -90 + STEP * (j + 0.5))
end

# The cells within `k` lattice steps, away from the poles.
block(c, k) = ((i, j) = colrow(c);
Set(tile(i + di, j + dj) for di in -k:k, dj in -k:k if (di, dj) != (0, 0)))

const GRID = TileGrid()
const VECTOR = CellVector(GRID)
const CENTRE = tile(12, 6)
const BOX = Extents.Extent(X=(1.0, 59.0), Y=(1.0, 44.0))
const INBOX = [tile(i, j) for j in 6:8 for i in 12:15]

@testset "identity, search and adjacency" begin
    @test system(GRID) === nothing && level(GRID) === nothing
    @test cellidtypes(GRID) == (TileCell,)
    @test all(i -> DGG.localindex(GRID, cell_id(GRID, i)) == i, 1:ncells(GRID))
    @test DGG.localindex(GRID, TileCell(1)) === nothing
    @test sum(cell_area(GRID, cell_id(GRID, i)) for i in 1:ncells(GRID)) ≈ 4pi
    @test cell_id(GRID, cellat(VECTOR, 7.0, 7.0)) == CENTRE
    @test DGG.cell_ids(GRID, Intersects(BOX)) ⊇ INBOX
    @test DGG.cell_ids(GRID, CentroidIn(BOX)) == INBOX

    @test Set(neighbors(VECTOR, CENTRE)) == block(CENTRE, 1)
    @test Set(neighbors(VECTOR, CENTRE; connectivity=Edge())) ==
          Set([tile(11, 6), tile(13, 6), tile(12, 5), tile(12, 7)])
    for d in (neighbors(VECTOR, CENTRE, 2), neighbors(VECTOR, CENTRE, Val(2)))
        @test Set(d) == block(CENTRE, 2)
    end
    for r in (ring(VECTOR, CENTRE, 2), ring(VECTOR, CENTRE, Val(2)))
        @test Set(r) == setdiff(block(CENTRE, 2), block(CENTRE, 1))
    end
end

@testset "cell vectors and regions" begin
    cv = CellVector(GRID)
    @test collect(cv) == [cell_id(GRID, i) for i in 1:ncells(GRID)]
    @test system(cv) === nothing && level(cv) === nothing
    @test cellset(cv) === GRID
    @test occursin("TileGrid", repr(cv))

    region = covering(cv, BOX)
    @test region isa CellVector
    @test collect(region) == DGG.cell_ids(GRID, Intersects(BOX))
    @test cellat(region, 7.0, 7.0) == DGG.localindex(region, CENTRE)
    @test cellat(region, -90.0, 7.0) === nothing

    # Rows 6:8 of columns 12:15, cut from the grid by index.
    sub = cv[sort([DGG.localindex(GRID, c) for c in INBOX])]
    @test collect(sub) == INBOX
    outside = Set(tile(i, j) for i in 11:16, j in 5:9 if !(tile(i, j) in INBOX))
    @test Set(halo(sub; cells=true)) == outside
    @test cv[collect(halo(sub))] == collect(halo(sub; cells=true))
    @test issorted(collect(halo(sub)))
    @test [sub[k] for k in interior(sub)] == [tile(13, 7), tile(14, 7)]
    @test sort([collect(border(sub)); collect(interior(sub))]) == eachindex(sub)
    @test Set(grow(sub, 1)) == union(outside, INBOX)
    @test Set(neighbors(sub, tile(12, 6))) ==
          Set([tile(13, 6), tile(12, 7), tile(13, 7)])
    @test isempty(halo(GRID)) && isempty(border(GRID))

    @test union(cv[1:3], cv[3:5]) == cv[1:5] == vcat(cv[1:2], cv[3:5])
    @test intersect(cv[1:4], cv[3:9]) == cv[3:4]
    @test issubset(sub, cv) && !issubset(cv, sub)
    # The subset round-trips through the grid that describes it.
    @test cellset(sub) isa GridInterface.Subset
    @test CellVector(cellset(sub)) == sub

    table = adjacency(sub)
    for k in eachindex(sub)
        @test Set(sub[j] for j in table[k]) == Set(neighbors(sub, sub[k]))
    end
end

@testset "a DimensionalData cube" begin
    values = Float64[c.n for c in CellVector(GRID)]
    A = DD.DimArray(values, (Cells(CellLookup(GRID)),))
    @test occursin("TileGrid", repr(MIME"text/plain"(), A))
    @test A[Cells(DD.At(CENTRE))] == CENTRE.n
    @test A[Cells(DD.Contains((7.0, 7.0)))] == CENTRE.n
    @test_throws DD.Lookups.SelectorError A[Cells(DD.At(TileCell(1)))]
    @test A[Cells(CentroidIn(BOX))] == [c.n for c in INBOX]
    covered = A[Cells(Covering(BOX))]
    @test parent(DD.lookup(covered, Cells)) == covering(CellVector(GRID), BOX)
    @test DD.lookup(A .- A, Cells) == DD.lookup(A, Cells)
    @test vcat(A[1:4], A[5:9]) == A[1:9]

    # The neighbour mean over the whole grid and over a selection.
    smooth = mapneighbors((c, x, xs) -> mean(xs), A; pass=Values())
    @test DD.dims(smooth) == DD.dims(A)
    @test smooth[Cells(DD.At(CENTRE))] ≈ mean(c.n for c in block(CENTRE, 1))
    wide = mapneighbors((c, hs) -> length(hs), A; neighborhood=Disc(2))
    @test wide[Cells(DD.At(CENTRE))] == 24
    clipped = mapneighbors((c, hs) -> length(hs), covered)
    north = mapneighbors(((x,), (ps,)) -> count(p -> p[3] > x[3], ps), A;
        needs=(DGG.Centroid(),))
    @test north[Cells(DD.At(CENTRE))] == 3
    @test clipped[1] == length(neighbors(parent(DD.lookup(covered, Cells)), CENTRE))
end

@testset "regridding" begin
    ones288 = DD.DimArray(ones(ncells(GRID)), (Cells(CellLookup(GRID)),))
    h = levelgrid(HEALPixSystem(; manifold=GO.Spherical(; radius=1.0)), 2)
    @test all(≈(1.0), regrid(ones288; to=h, from=GRID))
    # Back again: a cell vector or lookup as the target labels the result.
    there = regrid(ones288; to=h, from=GRID)
    back = regrid(there; to=CellLookup(GRID), from=h)
    @test all(≈(1.0), back)
    @test DD.lookup(back, Cells) == CellLookup(GRID)
    @test parent(regrid(there; to=GRID, from=h)) == parent(back)
    sub = CellVector(GRID)[100:150]
    @test parent(DD.lookup(regrid(there; to=sub, from=h), Cells)) == sub
end

# GridInterface's own spherical lattice, whose ids are its indices.
const LATTICE = RegularGrid(GO.Spherical(; radius=1.0), -180.0:STEP:180.0, -90.0:STEP:90.0)

@testset "RegularGrid: the same cells as the tiles" begin
    index(c::TileCell) = c.n - 100
    cv = CellVector(LATTICE)
    k = index(CENTRE)
    @test cv isa DGG.AbstractCellVector{Int} && cv == 1:ncells(LATTICE)
    @test DGG.localindex(cv, k) == k && k in cv && !(0 in cv)
    @test cellset(cv) === LATTICE && system(cv) === nothing && level(cv) === nothing
    @test CellVector(GridInterface.Subset(LATTICE, 5:9)) == cv[5:9]

    # Queries.
    @test covering(cv, BOX) == index.(collect(covering(VECTOR, BOX)))
    for pred in (Intersects(BOX), Within(BOX), CentroidIn(BOX), Disjoint(BOX))
        @test DGG.cell_ids(LATTICE, pred) == index.(DGG.cell_ids(GRID, pred))
        @test DGG.predicate_indices(cv, pred) == DGG.predicate_indices(VECTOR, pred)
    end
    @test cellat(cv, 7.0, 7.0) == k

    # Set operations, tree and point location on a subset, whose ids and local
    # indices differ.
    ids = index.(INBOX)
    sub = cv[ids]
    @test collect(sub) == ids
    @test DGG.localindex(sub, k) == 1 && cellat(sub, 7.0, 7.0) == 1
    @test DGG.localindex(sub, 1) === nothing && !(1 in sub)
    @test union(cv[1:3], cv[3:5]) == cv[1:5] == vcat(cv[1:2], cv[3:5])
    @test intersect(sub, cv[1:k+1]) == [k, k + 1] && issubset(sub, cv)
    grid = GridInterface.gridify(sub)
    @test grid isa GridInterface.Subset && CellVector(grid) == sub
    @test GO.SpatialTreeInterface.isspatialtree(typeof(treeify(grid)))

    # Neighbours: an `Int` is a local index.
    @test Set(neighbors(cv, k)) == Set(index.(block(CENTRE, 1)))
    @test Set(neighbors(cv, k; connectivity=Edge())) == Set([k - 1, k + 1, k - NLON, k + NLON])
    @test Set(neighbors(cv, k, 2)) == Set(index.(block(CENTRE, 2)))
    @test ring(cv, k, 2) == neighbors(cv, k, 2)[9:end]
    @test sub[neighbors(sub, 1)] ⊆ index.(block(CENTRE, 1)) && length(neighbors(sub, 1)) == 3

    # Regions, against the tiles'.
    tiles = VECTOR[ids]
    for conn in (Vertex(), Edge())
        @test collect(halo(sub; connectivity=conn)) == collect(halo(tiles; connectivity=conn))
        @test collect(border(sub; connectivity=conn)) == collect(border(tiles; connectivity=conn))
        @test collect(interior(sub; connectivity=conn)) == collect(interior(tiles; connectivity=conn))
    end
    @test collect(halo(sub; cells=true)) == collect(halo(sub))
    @test grow(sub, 2) == index.(collect(grow(tiles, 2)))
    table = adjacency(sub; halo=1)
    @test DGG.haloindices(table) == collect(halo(sub))
    @test all(j -> Set(filter(<=(length(sub)), table[j])) == Set(neighbors(sub, j)), eachindex(sub))

    # A `Cells` array: selection, sweeps, zonal reads.
    A = DD.DimArray(collect(1.0:ncells(LATTICE)), (Cells(CellLookup(LATTICE)),))
    @test A[Cells(DD.At(k))] == A[Cells(DD.Contains((7.0, 7.0)))] == k
    B = A[Cells(CentroidIn(BOX))]
    @test DD.lookup(B, Cells) == CellLookup(sub) && B[Cells(DD.At(k))] == k
    @test_throws DD.Lookups.SelectorError B[Cells(DD.At(1))]
    @test vcat(A[1:4], A[5:9]) == A[1:9]
    @test mapneighbors((c, x, xs) -> mean(xs), A; pass=Values())[k] ≈
          mean(index(c) for c in block(CENTRE, 1))
    @test mapneighbors((c, hs) -> length(hs), A; neighborhood=Ring(2))[k] == 16
    north = mapneighbors(((x,), (ps,)) -> count(p -> p[3] > x[3], ps), B;
        needs=(DGG.Centroid(),))
    @test north[1] == 2
    @test only(DGG.extract(A, [(7.0, 7.0)])).layer == k

    # Regridding from it, onto it and onto a part of it.
    h = levelgrid(HEALPixSystem(; manifold=GO.Spherical(; radius=1.0)), 2)
    there = regrid(DD.DimArray(ones(length(cv)), (Cells(CellLookup(cv)),)); to=h, from=LATTICE)
    @test all(≈(1.0), there)
    for target in (cv, sub, CellLookup(sub))
        back = regrid(there; to=target, from=h)
        @test all(≈(1.0), back)
        @test DD.lookup(back, Cells) == (target isa CellLookup ? target : CellLookup(target))
    end
    @test levelfor(HEALPixSystem(), LATTICE) == 2

    # The authalic wrapper warps it like any grid.
    warped = AuthalicGrid(LATTICE)
    @test cellat(warped, cell_centroid(warped, k)) == k
    @test neighbors(warped, k) == neighbors(LATTICE, k)
    @test sum(i -> cell_area(warped, i), 1:ncells(warped)) ≈ 4pi
    @test length(CellVector(warped)) == ncells(LATTICE)
end

# Integer ids that are not indices: geometry must be read by index.
struct NumberedGrid end
GridInterface.isgrid(::NumberedGrid) = true
GridInterface.cellshape(::NumberedGrid) = GridInterface.ConvexCells()
GOCore.best_manifold(::NumberedGrid) = GO.Spherical(; radius=1.0)
DGG.ncells(::NumberedGrid) = ncells(GRID)
DGG.cell_id(::NumberedGrid, i::Integer) = UInt64(i + 1000)
DGG.localindex(::NumberedGrid, c::Integer) = c in 1001:1288 ? Int(c) - 1000 : nothing
for f in (:cell_boundary, :cell_centroid)
    @eval DGG.$f(::NumberedGrid, i::Integer) = $f(GRID, i)
end

@testset "integer ids that are not indices" begin
    cv = CellVector(NumberedGrid())
    @test eltype(cv) === UInt64 && DGG.localindex(cv, 1005) == 5
    @test DGG.predicate_indices(cv, CentroidIn(BOX)) == DGG.predicate_indices(VECTOR, CentroidIn(BOX))
    for k in (1, 2)
        @test neighbors(cv, 150, k) == neighbors(VECTOR, 150, k)
    end
    @test DGG.cellfield(cell_centroid, cv) == DGG.cellfield(cell_centroid, VECTOR)
    A = DD.DimArray(1:length(cv), (Cells(CellLookup(cv)),))
    @test A[Cells(DD.At(UInt64(1150)))] == 150
end

end # module
