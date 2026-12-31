module NeighborhoodHookTests

using Test
using DiscreteGlobalGrids
import DiscreteGlobalGrids as DGG
import SmallCollections: SmallVector

struct HookGrid{G,W} <: AbstractGrid
    base::G
    order::W
    calls::Base.RefValue{Int}
    boundaries::Base.RefValue{Int}
end
HookGrid(base, order) = HookGrid(base, order, Ref(0), Ref(0))
DGG.ncells(g::HookGrid) = ncells(g.base)
DGG.cell_id(g::HookGrid, i::Int) = cell_id(g.base, i)
DGG.localindex(g::HookGrid, c::AbstractCellID) = DGG.localindex(g.base, c)
DGG.cell_centroid(g::HookGrid, c::AbstractCellID) = cell_centroid(g.base, c)
function DGG.cell_boundary(g::HookGrid, c::AbstractCellID)
    g.boundaries[] += 1
    return cell_boundary(g.base, c)
end
DGG.winding(g::HookGrid, ::Connectivity) = g.order
DGG.maxring(g::HookGrid, k::Integer, conn::Connectivity) = maxring(g.base, k, conn)
function DGG.one_ring(g::HookGrid, c::AbstractCellID, conn::Connectivity)
    g.calls[] += 1
    out = DGG.one_ring(g.base, c, conn)
    g.order isa Clockwise && length(out) > 1 && (out = reverse(out, 2, length(out)))
    return out
end

# A grid with no `one_ring`, which keeps its tree so that a walk does not rebuild it.
struct GeometricGrid{G} <: AbstractGrid
    base::G
    trees::Vector{Any}
end
DGG.ncells(g::GeometricGrid) = ncells(g.base)
DGG.GOCore.best_manifold(g::GeometricGrid) = DGG.GOCore.best_manifold(g.base)
DGG.cell_id(g::GeometricGrid, i::Int) = cell_id(g.base, i)
DGG.cell_centroid(g::GeometricGrid, c::AbstractCellID) = cell_centroid(g.base, c)
DGG.cell_boundary(g::GeometricGrid, c::AbstractCellID) = cell_boundary(g.base, c)
function DGG.treeify(g::GeometricGrid)
    isempty(g.trees) && push!(g.trees, invoke(DGG.treeify, Tuple{AbstractGrid}, g))
    return only(g.trees)
end

@testset "one_ring supplies every generic neighborhood" begin
    base = levelgrid(HEALPixSystem(), 3)
    for order in (CounterClockwise(), Clockwise(), Unordered()), conn in (Vertex(), Edge())
        grid = HookGrid(base, order)
        c = cell_id(base, 1)
        for k in 1:3
            @test neighbors(grid, c, k; connectivity = conn) == neighbors(base, c, k; connectivity = conn)
            @test ring(grid, c, k; connectivity = conn) == ring(base, c, k; connectivity = conn)
            @test ring(grid, c, Val(k); connectivity = conn) == ring(base, c, k; connectivity = conn)
            @test neighbors(grid, c, Val(k); connectivity = conn) == neighbors(base, c, k; connectivity = conn)
        end
        @test grid.calls[] > 0
        @test grid.boundaries[] == 0
        @test neighbors(grid, c, 3; connectivity = conn) ==
              reduce(vcat, [ring(grid, c, k; connectivity = conn) for k in 1:3]; init = LevelCell[])
    end
end

function one_ring_bytes(verb::F, grid, cell) where {F}
    verb(grid, cell, 1)
    return @allocated verb(grid, cell, 1)
end

@testset "clockwise one-rings preserve fixed-capacity storage" begin
    grid = HookGrid(levelgrid(HEALPixSystem(), 3), Clockwise())
    baseline = HookGrid(grid.base, CounterClockwise())
    c = cell_id(grid, 1)
    for verb in (neighbors, ring)
        ids = verb(grid, c, 1)
        indices = verb(grid, 1, 1)
        @test ids isa SmallVector{8,LevelCell}
        @test indices isa SmallVector{8,Int}
        @test cell_id.(grid, indices) == ids
        @test one_ring_bytes(verb, grid, c) <= one_ring_bytes(verb, baseline, c)
        @test one_ring_bytes(verb, grid, 1) <= one_ring_bytes(verb, baseline, 1)
    end
end

@testset "geometric neighborhood walks read the grid's own tree" begin
    grid = GeometricGrid(levelgrid(HEALPixSystem(), 1), [])
    c = cell_id(grid, 1)
    for verb in (neighbors, ring), k in 1:2
        @test Set(verb(grid, c, k)) == Set(verb(grid.base, c, k))
        @test length(grid.trees) == 1
    end
end

end
