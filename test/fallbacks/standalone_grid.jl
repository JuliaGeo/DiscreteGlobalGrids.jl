# A grid with no hierarchical system: everything that does not move between
# levels works on it from the four required methods. The grid is a 24 x 12
# lon/lat lattice, so cells, neighbours and areas are known without asking it.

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

const NLON, NLAT, STEP = 24, 12, 15.0

struct TileCell <: AbstractCellID
    n::Int
end
DGG.rawid(c::TileCell) = c.n
Base.isless(a::TileCell, b::TileCell) = isless(a.n, b.n)

struct TileGrid <: AbstractGrid end
GOCore.best_manifold(::TileGrid) = GO.Spherical(; radius=1.0)
DGG.ncells(::TileGrid) = NLON * NLAT
DGG.cell_id(::TileGrid, i::Int) = TileCell(i + 100)

# Column 0:23 and row 0:11 of a cell, and back.
colrow(c::TileCell) = (j = c.n - 101; (j % NLON, j ÷ NLON))
tile(i, j) = TileCell(101 + mod(i, NLON) + NLON * j)
sph(lon, lat) = GO.UnitSphericalPoint(cosd(lat) * cosd(lon), cosd(lat) * sind(lon), sind(lat))

function DGG.cell_boundary(::TileGrid, c::TileCell)
    i, j = colrow(c)
    w, s = -180 + STEP * i, -90 + STEP * j
    e, n = w + STEP, s + STEP
    j == 0 && return [sph(0.0, -90.0), sph(e, n), sph(w, n)]
    j == NLAT - 1 && return [sph(w, s), sph(e, s), sph(0.0, 90.0)]
    return [sph(w, s), sph(e, s), sph(e, n), sph(w, n)]
end
function DGG.cell_centroid(::TileGrid, c::TileCell)
    i, j = colrow(c)
    return sph(-180 + STEP * (i + 0.5), -90 + STEP * (j + 0.5))
end

# The cells within `k` lattice steps, away from the poles.
block(c, k) = ((i, j) = colrow(c);
Set(tile(i + di, j + dj) for di in -k:k, dj in -k:k if (di, dj) != (0, 0)))

const GRID = TileGrid()
const CENTRE = tile(12, 6)
const BOX = Extents.Extent(X=(1.0, 59.0), Y=(1.0, 44.0))
const INBOX = [tile(i, j) for j in 6:8 for i in 12:15]

@testset "identity, search and adjacency" begin
    @test system(GRID) === nothing && level(GRID) === nothing
    @test cellidtypes(GRID) == (TileCell,)
    @test all(i -> DGG.localindex(GRID, cell_id(GRID, i)) == i, 1:ncells(GRID))
    @test DGG.localindex(GRID, TileCell(1)) === nothing
    @test sum(cell_area(GRID, cell_id(GRID, i)) for i in 1:ncells(GRID)) ≈ 4pi
    @test cell_id(GRID, cellat(GRID, 7.0, 7.0)) == CENTRE
    @test DGG.cell_ids(GRID, Intersects(BOX)) ⊇ INBOX
    @test DGG.cell_ids(GRID, CentroidIn(BOX)) == INBOX

    @test Set(neighbors(GRID, CENTRE)) == block(CENTRE, 1)
    @test Set(neighbors(GRID, CENTRE; connectivity=Edge())) ==
          Set([tile(11, 6), tile(13, 6), tile(12, 5), tile(12, 7)])
    for d in (neighbors(GRID, CENTRE, 2), neighbors(GRID, CENTRE, Val(2)))
        @test Set(d) == block(CENTRE, 2)
    end
    for r in (ring(GRID, CENTRE, 2), ring(GRID, CENTRE, Val(2)))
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
    # Back again: the result carries this grid's own axis.
    there = regrid(ones288; to=h, from=GRID)
    back = regrid(there; to=GRID, from=h)
    @test all(≈(1.0), back)
    @test DD.lookup(back, Cells) == CellLookup(GRID)
    sub = CellVector(GRID)[100:150]
    @test parent(DD.lookup(regrid(there; to=sub, from=h), Cells)) == sub
end

end # module
