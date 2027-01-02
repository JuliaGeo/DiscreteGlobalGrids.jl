# The generic hierarchy layer, `DiscreteGlobalGrids.Hierarchy`, on toy systems
# independent of any real DGGS: the system protocol, the hierarchy cursor and
# its frontiers, chunks by level and multi-level sets. Moved here with the
# hierarchy from GridInterface's own test suite. The hierarchy conformance laws
# are the package `lib/DiscreteGlobalGridsConformanceTesting`, whose own tests
# prove them on these toy systems and on its mocks.
module HierarchyTests

using Test
include("grids.jl")
const STI = GridInterface.STI
using GridInterface.Structured

leaves(tree) = (out = Int[]; STI.depth_first_search(i -> (push!(out, i); nothing), _ -> true, tree); sort!(out))

# Zero-allocation checks hold from Julia 1.12 on. An older compiler leaves a
# few bytes behind the same code, so there a non-zero count is recorded as
# broken and a count of zero still passes.
const ZERO_ALLOC = VERSION >= v"1.12"
macro test_noalloc(ex)
    check = :($(Expr(:macrocall, Symbol("@allocated"), __source__, ex)) == 0)
    return esc(Expr(:macrocall, Symbol("@test"), __source__, check, :(broken = !ZERO_ALLOC && !$(copy(check)))))
end

@testset "Hierarchy" begin

@testset "typed ids of a level grid" begin
    sys = QuadSystem(4); lg = levelgrid(sys, 2)
    @test cell_id(lg, 5) == QuadCell(2, 4)
    @test localindex(lg, QuadCell(2, 4)) == 5
    @test localindex(lg, QuadCell(1, 0)) === nothing
    @test level(cell_id(lg, 1)) == 2
    @test cell_id(lg, 3, QuadCell) == QuadCell(2, 2)
end

@testset "location and neighbours of a level grid" begin
    lg = levelgrid(QuadSystem(4), 3)
    @test cellat(lg, (0.3, 0.7)) == GridInterface.fallback_cellat(GOC.Planar(), lg, (0.3, 0.7))
    @test_noalloc cellat(lg, (0.3, 0.7))
    lg = levelgrid(QuadSystem(3), 2)
    @test sort(neighbors(lg, 1)) == sort(GridInterface.fallback_neighbors(GOC.Planar(), lg, 1, Vertex()))
end

@testset "tree" begin
    sys = QuadSystem(5); lg = levelgrid(sys, 4)
    ct = treeify(lg)
    @test ct isa HierarchyCursor
    @test leaves(ct) == 1:ncells(lg)
    @test_noalloc treeify(lg)
    @test leaves(subtree(lg, [3, 40, 41, 200])) == [3, 40, 41, 200]
    s = subset(lg, 17:32)
    @test leaves(treeify(s)) == 1:16
end

@testset "subtree_indices under a root index" begin
    # STI's default: leaf indices depth-first, in traversal order
    walk(n) = STI.isleaf(n) ? Int[i for (i, _) in STI.child_indices_extents(n)] :
              reduce(vcat, (walk(c) for c in STI.getchild(n)); init=Int[])
    allnodes(n) = STI.isleaf(n) ? Any[n] : reduce(vcat, (allnodes(c) for c in STI.getchild(n)); init=Any[n])
    agrees(t) = all(n -> collect(subtree_indices(n)) == walk(n), allnodes(t))
    rq = RootedQuad(QuadSystem(5)); lg = levelgrid(rq.q, 3)
    t = H.HierarchyCursor(H.LevelFrontier(lg, rq, 3))
    groups = filter(n -> n.gl >= 1, allnodes(t))      # the top node and four groups of four roots
    @test length(groups) == 5
    for g in groups
        @test collect(subtree_indices(g)) == walk(g)
        @test length(subtree_indices(g)) == (g.gl == 2 ? 64 : 16)
    end
    @test agrees(t)
    @test sort(subtree_indices(t)) == 1:64
    keys = [3, 9, 17, 18, 40, 41, 60]
    for emit in (false, true)
        st = H.HierarchyCursor(H.SubsetFrontier(lg, rq, 3, keys, emit))
        @test agrees(st)
        @test sort(subtree_indices(st)) == (emit ? keys : 1:7)
    end
    m = MultiLevelSet(rq, [QuadCell(2, 0), QuadCell(3, 4), QuadCell(3, 5), QuadCell(3, 6), QuadCell(3, 7),
                           QuadCell(2, 2), QuadCell(2, 9), QuadCell(3, 60)])
    mt = treeify(m)
    @test mt isa HierarchyCursor && any(n -> n.gl >= 1, allnodes(mt))
    @test agrees(mt)
    @test sort(subtree_indices(mt)) == 1:ncells(m)
    @test agrees(subtree(m, [2, 5, 7]))
    gt = GridAndCache(lg, treeify => Given(t))
    @test subtree_indices(treeify(gt)) == subtree_indices(t) && split_weight(treeify(gt)) == split_weight(t) == 64
end

@testset "chunks of a level grid" begin
    lg = levelgrid(QuadSystem(3), 2)
    ch = chunks(lg)
    @test length(ch) == 4
    @test sort(reduce(vcat, [collect(parentindices(c)) for c in ch])) == 1:16
    @test grid_extent(ch[2]) == Extents.Extent(X=(0.5, 1.0), Y=(0.0, 0.5))
end

@testset "hierarchy and multi-level sets" begin
    sys = QuadSystem(6)
    @test ancestor(sys, QuadCell(3, 27), 1) == QuadCell(1, 27 >> 4)
    @test descendant_range(sys, QuadCell(1, 2), 3) == 33:48
    @test @inferred(levelgrid(sys, 3)) isa QuadLevelGrid
    cells = [QuadCell(1, 0), QuadCell(1, 1), QuadCell(2, 8), QuadCell(2, 9), QuadCell(3, 40), QuadCell(3, 41),
             QuadCell(3, 42), QuadCell(3, 43), QuadCell(2, 11), QuadCell(1, 3)]
    m = MultiLevelSet(sys, cells)
    @test ncells(m) == 10
    @test H.isantichain(m)
    @test_throws ArgumentError MultiLevelSet(sys, [QuadCell(1, 0), QuadCell(2, 1)])
    @test localindex(m, QuadCell(3, 42)) !== nothing
    @test cell_id(m, localindex(m, QuadCell(2, 11))) == QuadCell(2, 11)
    @test system(m) === sys && gridrelation(m) isa ParentSystem
    @test_throws ArgumentError globalindex(m, QuadCell(1, 0))
    @test tessellation(m) isa Tessellating
    @test conformity(m) isa NonConforming
    @test_throws ArgumentError dual(m)
    @test leaves(treeify(m)) == 1:10
    @test has_analytic_location(m)
    @test cellat(m, (0.1, 0.1)) == localindex(m, QuadCell(1, 0))
    @test cellat(m, (0.6, 0.6)) == localindex(m, QuadCell(1, 3))
    @test cell_area(m, localindex(m, QuadCell(3, 40))) ≈ 1 / 64
    @test sum(cell_area(m, i) for i in 1:ncells(m)) ≈ 1.0
    @test @inferred(cell_centroid(m, 3)) isa Tuple{Float64,Float64}
    sweep(m) = (s = 0.0; for i in 1:ncells(m); s += cell_centroid(m, i)[1]; end; s)
    sweep(m)
    @test_noalloc sweep(m)
    @test_noalloc treeify(m)
end

@testset "chunks by level: lazy, chunkat, subsets and multi-level sets" begin
    sys = QuadSystem(6); lg = levelgrid(sys, 4)
    ch = chunks(lg, 1)
    @test length(ch) == 4 && chunkat(ch, 200) == 4 && 200 in parentindices(ch[4])
    @test_noalloc chunks(lg, 2)
    sub = subset(lg, 60:140)
    sc = hierarchy_chunks(sub, 1)
    @test sum(ncells, sc) == 81
    m = MultiLevelSet(sys, [QuadCell(1, 0), QuadCell(2, 4), QuadCell(2, 5), QuadCell(2, 6), QuadCell(2, 7), QuadCell(1, 2), QuadCell(1, 3)])
    mc = chunks(m, 2)
    @test sum(ncells, mc) == 7 && length(mc) == 7                              # a coarse member is its own chunk
    em = expand_to_reference(m)
    @test ncells(em) == sum(c -> length(descendant_range(sys, c, m.reference_level)), m.cells) && parent(em) isa QuadLevelGrid
    @test leaves(subtree(lg, subset(lg, 17:32))) == 17:32
    @test system(lg) === sys && level(lg) == 4
end

@testset "restriction: the level grid's own tree over a subset of its cells" begin
    sys = QuadSystem(5); g = levelgrid(sys, 4)
    walk(n) = STI.isleaf(n) ? Int[i for (i, _) in STI.child_indices_extents(n)] :
              reduce(vcat, (walk(c) for c in STI.getchild(n)); init=Int[])
    depth(n) = STI.isleaf(n) ? 0 : 1 + maximum(depth, STI.getchild(n))
    entries(n) = STI.isleaf(n) ? collect(STI.child_indices_extents(n)) :
                 reduce(vcat, (entries(c) for c in STI.getchild(n)); init=Tuple{Int,Any}[])
    # spans: the hierarchy cursor answers
    t = treeify(g)
    @test index_span(t) == 1:ncells(g)
    @test all(c -> index_span(c) == subtree_indices(c), STI.getchild(t))
    # a chunk roots at its own node (the chunk's root cell): the span is the chunk
    c = chunks(g, 2)[3]
    st = subtree(g, c)
    @test st.cells === parentindices(c) && index_span(st) == parentindices(c)
    @test st.node.id == c.root && index_span(st.node) == parentindices(c) && depth(st) < depth(t)
    @test split_weight(st) == ncells(c) && subtree_indices(st) == parentindices(c) && walk(st) == parentindices(c)
    @test_noalloc subtree(g, c)
    # a vector of members prunes by span and filters leaves; emitted in leaf order
    v = [3, 40, 41, 200, 201, 202, 203, 255]
    sv = subtree(g, v)
    @test sort!(walk(sv)) == v && sort(subtree_indices(sv)) == v && split_weight(sv) == split_weight(sv.node)
    @test STI.nchild(sv) == 2 && all(c -> !isempty(walk(c)), STI.getchild(sv))      # quarters 1 and 4 hold members
    @test STI.getchild(sv, 2) == collect(STI.getchild(sv))[2]
    @test sort!(walk(subtree(g, [255, 3, 40]))) == [3, 40, 255]                          # unsorted members are sorted
    @test index_span(subtree(g, 201:204)) == 201:204 && STI.isleaf(subtree(g, 201:204))
    @test STI.nchild(subtree(g, Int[])) == 0 && isempty(walk(subtree(g, Int[])))
    # a subset's own tree is the parent's, restricted, emitting the subset's local indices
    s = subset(g, v)
    ts = treeify(s)
    @test ts isa MaskedCursor{<:HierarchyCursor} && sort!(walk(ts)) == 1:length(v) && sort(subtree_indices(ts)) == 1:length(v)
    @test index_span(ts) == 1:length(v) && all(e -> e[2] == cell_extent(s, e[1]), entries(ts))
    r = subset(g, 17:32)
    tr = treeify(r)
    @test index_span(tr) == 1:16 && walk(tr) == 1:16 && subtree_indices(tr) == 1:16 && split_weight(tr) == 16
    ss = subset(r, [2, 5, 9])           # a subset of a subset restricts twice
    @test sort!(walk(treeify(ss))) == 1:3 && index_span(treeify(ss)) == 1:3
    @test leaves(subtree(r, ss)) == [2, 5, 9]
    @test GridInterface.Trees.own_tree(g, 4) isa HierarchyCursor
end

@testset "restriction laws over the hierarchy cursors" begin
    holds(e::Extents.Extent, v) = e.X[1] - 1e-9 <= GI.x(v) <= e.X[2] + 1e-9 && e.Y[1] - 1e-9 <= GI.y(v) <= e.Y[2] + 1e-9
    bounds(e, grid, p) = all(v -> holds(e, v), cell_boundary(grid, p))
    # (a) the leaves emit exactly `want`, once each; (b) every node and leaf extent
    # bounds its members' cells; (c) `subtree_indices` is the members in traversal
    # order; (d) `split_weight` bounds the members and never grows going down.
    function laws(t, want, grid, pos)
        ok = true
        function visit(n, w0)
            es = STI.isleaf(n) ? collect(STI.child_indices_extents(n)) : nothing
            mem = es === nothing ? reduce(vcat, (visit(c, split_weight(n)) for c in STI.getchild(n)); init=Int[]) :
                  Int[k for (k, _) in es]
            w, ext = split_weight(n), STI.node_extent(n)
            ok &= collect(subtree_indices(n)) == mem && length(mem) <= w <= w0
            ok &= all(k -> bounds(ext, grid, pos(k)), mem)
            es === nothing || (ok &= all(((k, e),) -> bounds(e, grid, pos(k)), es))
            return mem
        end
        mem = visit(t, typemax(Int))
        return ok && sort(mem) == want && allunique(mem)
    end
    function cellsets(grid)
        N = ncells(grid)
        scatter(m, k) = sort!(unique([mod(i * 7919 + k * 104729, N) + 1 for i in 1:m]))
        sets = Any[1:N, 2:N÷3, N÷2:N, [N ÷ 2], N:N, scatter(5, 1), scatter(N ÷ 4, 2), scatter(N ÷ 2, 3), Int[], 1:0]
        ch = chunks(grid)
        ch === nothing || append!(sets, (ch[1], ch[length(ch)], collect(parentindices(ch[(length(ch) + 1) ÷ 2]))))
        return sets
    end
    sys = QuadSystem(5); qg = levelgrid(sys, 4)
    for cs in cellsets(qg), hint in (ForQueries(), Balanced(), ForSweeps())
        cells = collect(Int, GridInterface.isgrid(cs) ? parentindices(cs) : cs)
        @test laws(subtree(qg, cs; leaf_capacity=hint), cells, qg, identity)
        GridInterface.isgrid(cs) && continue
        # (e) a subset's own tree emits its local indices, which name the parent's cells
        s = subset(qg, cells)
        @test laws(treeify(s; leaf_capacity=hint), collect(1:length(cells)), qg, k -> cells[k])
        @test all(k -> cell_extent(s, k) == cell_extent(qg, cells[k]), unique([1, length(cells)]) ∩ (1:length(cells)))
    end
    # the same laws over a selection cursor, which no test system's own tree is
    sel = H.SelectionCursor(H.LevelFrontier(qg, sys, 4); bucket=4)
    for cs in cellsets(qg)
        cells = collect(Int, GridInterface.isgrid(cs) ? parentindices(cs) : cs)
        @test laws(MaskedCursor{false}(sel, cells), cells, qg, identity)
        @test laws(MaskedCursor{true}(sel, cells), collect(1:length(cells)), qg, k -> cells[k])
    end
end

@testset "intents and wrappers over a level grid" begin
    maxleaf(t) = STI.isleaf(t) ? length(STI.child_indices_extents(t)) : maximum(maxleaf, STI.getchild(t); init=0)
    sys = QuadSystem(5); g = levelgrid(sys, 4)
    @test leaf_capacity(g, Balanced()) == 4 && leaf_capacity(g, ForSweeps()) == 8 && leaf_capacity(g, ForQueries()) == 1
    ts = treeify(g; leaf_capacity=ForSweeps())
    @test ts isa HierarchyCursor && ts.bucket == 8
    @test maxleaf(ts) <= leaf_capacity(g, ForSweeps()) && leaves(ts) == 1:ncells(g)
    @test maxleaf(treeify(g; leaf_capacity=ForQueries())) == 1
    @test maxleaf(treeify(g, 3)) <= 3 && leaves(treeify(g, 3)) == 1:ncells(g)
    @test treeify(g).bucket == 4 && treeify(g, Balanced()) == treeify(g)
    @test_noalloc treeify(g; leaf_capacity=ForSweeps())
    # a bucketed leaf builds its entries once per visit; a one-cell leaf stays lazy
    firstleaf(t) = STI.isleaf(t) ? t : firstleaf(first(STI.getchild(t)))
    @test STI.child_indices_extents(firstleaf(ts)) isa Vector
    @test STI.child_indices_extents(firstleaf(treeify(g; leaf_capacity=ForQueries()))) isa H.LeafEntries
    # a cell node's children infer concretely (the root takes its ids from `rootcells`)
    @test isconcretetype(only(Base.return_types(STI.getchild, (typeof(firstleaf(ts)),))))
    # subtree takes the same keyword, on every route: the grid's own tree, restricted
    @test subtree(g, 5:40) isa MaskedCursor{<:HierarchyCursor}
    @test subtree(g, 5:40).node.bucket == 4 && subtree(g, 5:40; leaf_capacity=ForSweeps()).node.bucket == 8
    @test subtree(g, 5:40; leaf_capacity=3).node.bucket == 3 && leaves(subtree(g, 5:40; leaf_capacity=3)) == 5:40
    @test subtree(g, subset(g, 17:32); leaf_capacity=ForSweeps()).node.bucket == 8
    @test subtree(g, chunks(g, 2)[3]; leaf_capacity=ForSweeps()).node.bucket == 8
    # subtree of a multi-level set takes the capacity on the fallback too
    m = MultiLevelSet(sys, [QuadCell(1, 0), QuadCell(1, 1), QuadCell(1, 2), QuadCell(2, 12), QuadCell(2, 13), QuadCell(2, 14), QuadCell(2, 15)])
    @test leaves(treeify(m; leaf_capacity=ForSweeps())) == 1:7 && maxleaf(treeify(m; leaf_capacity=ForQueries())) == 1
    @test subtree(m, [2, 5, 7]; leaf_capacity=ForSweeps()).bucket == 8 && leaves(subtree(m, [2, 5, 7]; leaf_capacity=2)) == [2, 5, 7]
    # a held tree: the same one for every hint and an integer
    t = treeify(g)
    gt = GridAndCache(g, treeify => Given(t))
    held = treeify(gt)
    @test subtree_indices(held) == subtree_indices(t) && STI.node_extent(held) == STI.node_extent(t) && maxleaf(held) == maxleaf(t)
    for h in (Balanced(), ForSweeps(), ForQueries(), 2)
        @test treeify(gt; leaf_capacity=h) === held
        @test treeify(gt, h) === held
    end
    @test maxleaf(treeify(GridAndCache(g, treeify => ForSweeps()))) == maxleaf(treeify(g, ForSweeps()))
    @test issystem(sys) && !issystem(g)
    @test grid_extent(gt) == grid_extent(g) && cellat(gt, (0.3, 0.7)) == cellat(g, (0.3, 0.7))
    # mockchunks: chunks is the mock, chunkat agrees, everything else forwards
    spec(f, T, args...) = Base.unwrap_unionall(which(f, Tuple{T,args...}).sig).parameters[2]
    c = mockchunks(g, LevelChunks(2))
    @test c isa ChunkedGrid && chunks(c) == chunks(g, 2) && length(chunks(c)) == 16 && length(chunks(g)) == 4
    @test chunkat(c, 100) == chunkat(chunks(g, 2), 100) == 7 && chunkat(g, 100) == 2
    @test spec(chunks, typeof(c)) === ChunkedGrid
    # `level` and `system` reach through GridInterface's wrappers (hand-written forwards)
    for (f, args) in ((ncells, ()), (cell_id, (5,)), (cell_centroid, (7,)), (cell_extent, (9,)), (cell_area, (1,)),
                      (cellat, ((0.3, 0.7),)), (level, ()), (system, ()), (cellshape, ()), (best_manifold, ()),
                      (localindex, (QuadCell(4, 7),)), (maxneighbors, (Edge(),)), (grid_extent, ()))
        @test f(c, args...) == f(g, args...)
    end
    @test level(gt) == level(g) && system(gt) === system(g)
    @test collect(neighbors(c, 6)) == collect(neighbors(g, 6)) && collect(ring(c, 6, 2)) == collect(ring(g, 6, 2))
    @test collect(cell_boundary(c, 3)) == collect(cell_boundary(g, 3)) && cell_id(c, 2, QuadCell) == cell_id(g, 2)
    @test leaves(treeify(c)) == 1:ncells(g) && leaves(subtree(c, [2, 9])) == [2, 9]
    # composition: a held tree on mockchunks(subset(g, cells), LevelChunks(k))
    s = subset(g, 17:48)
    cs = mockchunks(s, LevelChunks(3))
    tcs = treeify(cs; leaf_capacity=ForSweeps())     # a tree over the subset's local indices
    gts = GridAndCache(cs, treeify => Given(tcs))
    @test subtree_indices(treeify(gts)) == subtree_indices(tcs) && leaves(treeify(gts)) == 1:32 && chunks(gts) === chunks(cs) && length(chunks(gts)) == 8
    @test ncells(gts) == 32 && cell_id(gts, 1) == cell_id(s, 1) && parentindices(gts) == 17:48
    @test gridrelation(gts) isa ParentGrid && globalindex(gts, cell_id(gts, 3)) == 19
    @test cell_boundary(gts, 2) == cell_boundary(g, 18) && halo(gts) == halo(s)
end

end

end # module HierarchyTests
