module NeighborhoodHookTests

using Test
using DiscreteGlobalGrids
import DiscreteGlobalGrids as DGG
import SmallCollections: SmallVector

# A system over another one's cells, counting what the walks ask of it.
abstract type HookedSystem <: AbstractHierarchicalGridSystem end
DGG.cellidtypes(s::HookedSystem) = DGG.cellidtypes(s.base)
DGG.levels(s::HookedSystem) = DGG.levels(s.base)
DGG.rootcells(s::HookedSystem) = DGG.rootcells(s.base)
DGG.children(s::HookedSystem, c::LevelCell) = DGG.children(s.base, c)
Base.parent(s::HookedSystem, c::LevelCell) = parent(s.base, c)
DGG.descendant_extent(s::HookedSystem, c::LevelCell) = DGG.descendant_extent(s.base, c)
DGG.GOCore.best_manifold(s::HookedSystem) = DGG.GOCore.best_manifold(s.base)
DGG.ncells(s::HookedSystem, l::Integer) = ncells(s.base, l)
DGG.cell_id(s::HookedSystem, l::Integer, i::Int) = cell_id(s.base, l, i)
DGG.globalindex(s::HookedSystem, c::LevelCell) = DGG.globalindex(s.base, c)
DGG.cell_centroid(s::HookedSystem, c::LevelCell) = cell_centroid(s.base, c)

struct HookSystem{S,W} <: HookedSystem
    base::S
    order::W
    calls::Base.RefValue{Int}
    boundaries::Base.RefValue{Int}
end
HookSystem(base, order) = HookSystem(base, order, Ref(0), Ref(0))
function DGG.cell_boundary(s::HookSystem, c::LevelCell)
    s.boundaries[] += 1
    return cell_boundary(s.base, c)
end
DGG.winding(s::HookSystem, ::Connectivity) = s.order
DGG.maxring(s::HookSystem, k::Integer, conn::Connectivity) = maxring(s.base, k, conn)
function DGG.one_ring(g::HierarchicalLevelGrid{<:HookSystem}, c::LevelCell, conn::Connectivity)
    s = system(g)
    s.calls[] += 1
    out = DGG.one_ring(levelgrid(s.base, level(g)), c, conn)
    s.order isa Clockwise && length(out) > 1 && (out = reverse(out, 2, length(out)))
    return out
end

# A system with no `one_ring`, which keeps its tree so that a walk does not rebuild it.
struct GeometricSystem{S} <: HookedSystem
    base::S
    trees::Vector{Any}
end
DGG.cell_boundary(s::GeometricSystem, c::LevelCell) = cell_boundary(s.base, c)
function DGG.treeify(g::HierarchicalLevelGrid{<:GeometricSystem})
    trees = system(g).trees
    isempty(trees) && push!(trees, invoke(DGG.treeify, Tuple{HierarchicalLevelGrid}, g))
    return only(trees)
end

@testset "one_ring supplies every generic neighborhood" begin
    base = levelgrid(HEALPixSystem(), 3)
    for order in (CounterClockwise(), Clockwise(), Unordered()), conn in (Vertex(), Edge())
        sys = HookSystem(HEALPixSystem(), order)
        grid = levelgrid(sys, 3)
        c = cell_id(base, 1)
        for k in 1:3
            @test neighbors(grid, c, k; connectivity = conn) == neighbors(base, c, k; connectivity = conn)
            @test ring(grid, c, k; connectivity = conn) == ring(base, c, k; connectivity = conn)
            @test ring(grid, c, Val(k); connectivity = conn) == ring(base, c, k; connectivity = conn)
            @test neighbors(grid, c, Val(k); connectivity = conn) == neighbors(base, c, k; connectivity = conn)
        end
        @test sys.calls[] > 0
        @test sys.boundaries[] == 0
        @test neighbors(grid, c, 3; connectivity = conn) ==
              reduce(vcat, [ring(grid, c, k; connectivity = conn) for k in 1:3]; init = LevelCell[])
    end
end

function one_ring_bytes(verb::F, grid, cell) where {F}
    verb(grid, cell, 1)
    return @allocated verb(grid, cell, 1)
end

@testset "clockwise one-rings preserve fixed-capacity storage" begin
    grid = levelgrid(HookSystem(HEALPixSystem(), Clockwise()), 3)
    baseline = levelgrid(HookSystem(HEALPixSystem(), CounterClockwise()), 3)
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
    base = levelgrid(HEALPixSystem(), 1)
    grid = levelgrid(GeometricSystem(HEALPixSystem(), []), 1)
    c = cell_id(grid, 1)
    for verb in (neighbors, ring), k in 1:2
        @test Set(verb(grid, c, k)) == Set(verb(base, c, k))
        @test length(system(grid).trees) == 1
    end
end

end
