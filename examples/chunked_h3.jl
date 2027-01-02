# Demo: chunked data — one grid, one tree, per data chunk (H3).
#
# A datacube stored as H3 level-6 cells grouped by their level-2 ancestor wants
# a grid per chunk: built in O(1), numbered 1:ncells so a cell's index into the
# grid is its index into the chunk's data array, and never naming a cell the chunk does not own.
#
#     grid = DGG.descendant_grid(DGG.H3System(), chunk, LEAF_LEVEL)
#
# is the whole constructor. On a system with sorted subtrees the ids are the
# lazy `descendant_range` window, so nothing is materialised at all.
#
# Environment: needs nothing beyond DiscreteGlobalGrids and its dependencies:
#
#     julia -t 4 --project=. examples/chunked_h3.jl
#
# It ends in PASS/FAIL assertions and exits non-zero if any of them fail.

import DiscreteGlobalGrids as DGG
import GeometryOps as GO
import Extents

const FAILURES = Ref(0)
function check(name, ok; detail="")
    ok || (FAILURES[] += 1)
    println(ok ? "PASS  " : "FAIL  ", rpad(name, 56), detail)
    return ok
end
note(text) = println("      ", text)

# Median-of-5 wall time and the allocated bytes of one call.
timed(f) = (sort([(@timed f()).time for _ in 1:5])[3], (@timed f()).bytes)

const SYS = DGG.H3System()
const CHUNK_LEVEL = 2
const LEAF_LEVEL = 6
# A fixed level-2 hexagon over the western Alps — nothing about the demo depends
# on which cell it is, only that it is the same one on every run.
const CHUNK = (g -> DGG.cell_id(g, DGG.cellat(g, 10.0, 45.0)))(DGG.levelgrid(SYS, CHUNK_LEVEL))

println("="^78)
println("chunked_h3.jl — H3 level-$CHUNK_LEVEL chunk $CHUNK, leaves at level $LEAF_LEVEL")
println("julia $(VERSION)  threads=$(Threads.nthreads())")
println("="^78)

# --------------------------------------------------------------------------
# 1. The grid holds exactly the chunk, and numbers it from 1.
# --------------------------------------------------------------------------

grid = DGG.descendant_grid(SYS, CHUNK, LEAF_LEVEL)
tree = DGG.treeify(grid)

expected = length(DGG.descendant_range(SYS, CHUNK, LEAF_LEVEL))
check("ncells == the chunk's descendant range", DGG.ncells(grid) == expected;
    detail="$(DGG.ncells(grid)) cells")
check("every cell is a chunk descendant",
    all(DGG.ancestor(SYS, DGG.cell_id(grid, i), CHUNK_LEVEL) == CHUNK
        for i in 1:DGG.ncells(grid)))
check("indices are chunk-local and round trip",
    all(DGG.localindex(grid, DGG.cell_id(grid, i)) == i
        for i in (1, 2, 1200, expected)))
check("the tree's leaf i is the grid's index i",
    DGG.ncells(tree) == expected &&
    all(DGG.cell_geometry(grid, i) == DGG.cell_geometry(grid, DGG.cell_id(grid, i))
        for i in (1, 2, 1200, expected)))

# The globe at the same level is O(1) to build too, but its indices are global
# ordinals, so a per-chunk data array no longer indexes through it.
globe = DGG.levelgrid(SYS, LEAF_LEVEL)
check("chunk index 1 is not globe index 1",
    DGG.cell_id(grid, 1) != DGG.cell_id(globe, 1);
    detail="$(DGG.cell_id(grid, 1)) vs $(DGG.cell_id(globe, 1))")
note("globe at level $LEAF_LEVEL: $(DGG.ncells(globe)) cells " *
     "($(round(Int, DGG.ncells(globe) / expected))x the chunk)")

# --------------------------------------------------------------------------
# 2. Queries answer in the chunk's own index space.
#
# `query` returns typed ids; `localindex` is what turns one into an index into
# the chunk's data array. A query whose target is nowhere near the chunk is
# pruned at the grid's root extent and comes back empty.
# --------------------------------------------------------------------------

near = Extents.Extent(X=(9.9, 10.1), Y=(44.9, 45.1))
far = Extents.Extent(X=(-150.5, -149.5), Y=(-40.5, -39.5))

hits = DGG.cell_ids(grid, DGG.Intersects(near))
indices = [DGG.localindex(grid, c) for c in hits]
check("in-chunk query hits index the chunk", !isempty(hits) &&
                                             all(p -> p isa Int && 1 <= p <= expected, indices);
    detail="$(length(hits)) cells")
check("hits really do meet the target",
    all(DGG.cell_id(grid, p) in hits for p in indices))
check("out-of-chunk query returns nothing",
    isempty(DGG.cell_ids(grid, DGG.Intersects(far))))

# `cellat` is the point form of the same question, and answers `nothing` outside
# the chunk's coverage rather than pointing at some other chunk's cell.
check("cellat inside the chunk finds a cell",
    DGG.cellat(grid, 10.0, 45.0) !== nothing)
check("cellat outside the chunk is nothing",
    DGG.cellat(grid, -150.0, -40.0) === nothing)

# --------------------------------------------------------------------------
# 3. Halo exchange needs BOTH faces of the chunk boundary.
#
# `border` is the cells this chunk SENDS: its own cells with a neighbour
# somewhere else, and H3 walks them in O(border). `halo` is the other half —
# the cells this chunk FETCHES, which belong to the neighbouring chunks and are
# not in this grid at all. Neither derives the other: the border is inside, the
# halo is outside, and an exchange that only knew the border would know what to
# pack and not what to unpack.
#
# `halo` answers in indices on the GLOBE, which is exactly what a fetch list
# is: no ids are materialised on the way there, and the walk is ascending, so a
# receiver can merge it against sorted storage without a sort of its own.
# --------------------------------------------------------------------------

border = collect(DGG.border(grid; cells=true))
check("border is a strict subset of the chunk", 0 < length(border) < expected;
    detail="$(length(border)) of $expected cells ($(round(100 * length(border) / expected; digits=1))%)")
check("every border cell has a neighbour outside the chunk",
    all(any(DGG.ancestor(SYS, nb, CHUNK_LEVEL) != CHUNK
            for nb in DGG.neighbors(globe, c)) for c in border))
check("border and interior partition the chunk",
    length(border) + length(collect(DGG.interior(grid))) == expected)

fetch_indices = collect(DGG.halo(grid))
check("the halo is outside the chunk, and reaches it",
    all(DGG.localindex(grid, DGG.cell_id(globe, p)) === nothing
        for p in fetch_indices) &&
    all(any(DGG.localindex(grid, nb) !== nothing
            for nb in DGG.neighbors(globe, DGG.cell_id(globe, p)))
        for p in fetch_indices);
    detail="$(length(fetch_indices)) cells to fetch")
check("the fetch list is ascending, so no receiver has to sort it",
    issorted(fetch_indices) && allunique(fetch_indices))
check("the send and fetch lists are disjoint and adjacent",
    isempty(intersect(Set(border), Set(DGG.cell_id(globe, p) for p in fetch_indices))) &&
    all(any(DGG.cell_id(globe, p) in Set(DGG.neighbors(globe, c)) for c in border)
        for p in fetch_indices))
halo_it = DGG.halo(grid)
check("sizehint bounds it, and is not a count",
    DGG.sizehint(halo_it) >= length(fetch_indices);
    detail="hint $(DGG.sizehint(halo_it)) for $(length(fetch_indices)) cells")

# --------------------------------------------------------------------------
# 4. O(chunk), not O(globe).
#
# The same construction one level coarser covers 7x the cells. On H3 the ids are
# a lazy window over the level grid, so even the 7x chunk allocates nothing much.
# --------------------------------------------------------------------------

coarse = parent(SYS, CHUNK)
build_fine = () -> DGG.descendant_grid(SYS, CHUNK, LEAF_LEVEL)
build_coarse = () -> DGG.descendant_grid(SYS, coarse, LEAF_LEVEL)
build_fine();
build_coarse();                       # warm up

fine_time, fine_bytes = timed(build_fine)
coarse_time, coarse_bytes = timed(build_coarse)
n_coarse = DGG.ncells(build_coarse())

println()
println("  chunk        cells        build        bytes")
println("  level $CHUNK_LEVEL    $(lpad(expected, 9))   $(lpad(round(fine_time * 1e6; digits=2), 8)) us   $(lpad(fine_bytes, 10))")
println("  level $(CHUNK_LEVEL - 1)    $(lpad(n_coarse, 9))   $(lpad(round(coarse_time * 1e6; digits=2), 8)) us   $(lpad(coarse_bytes, 10))")
println("  globe        $(lpad(DGG.ncells(globe), 9))")

check("cell count scales 7x with one coarser level", n_coarse == 7 * expected)
check("build cost does not scale with the chunk", coarse_bytes <= 4 * fine_bytes;
    detail="$(fine_bytes) -> $(coarse_bytes) bytes for 7x the cells")

# --------------------------------------------------------------------------
# 5. The same two lines on every system.
#
# `descendant_grid(sys, cell, leaf)` is generic: sorted-subtree systems get the O(1)
# lazy window, and A5 — which does not claim sorted subtrees — falls back to
# materialising `descendants`. The call site does not change either way.
# --------------------------------------------------------------------------

println()
println("  system            chunk cells   ids materialised")
for sys in (DGG.systems()..., DGG.AuthalicSystem(DGG.H3System()))
    base = sys isa DGG.AuthalicSystem ? parent(sys) : sys
    root_level, leaf_level = 2, base isa Union{DGG.H3System,DGG.IGeo7System} ? 5 : 6
    rootgrid = DGG.levelgrid(sys, root_level)
    chunk = DGG.cell_id(rootgrid, DGG.cellat(rootgrid, 10.0, 45.0))
    g = DGG.descendant_grid(sys, chunk, leaf_level)
    lazy = !DGG.has_sorted_subtrees(sys)
    name = sys isa DGG.AuthalicSystem ?
           "Authalic($(nameof(typeof(base))))" : string(nameof(typeof(sys)))
    println("  ", rpad(name, 18), lpad(DGG.ncells(g), 11), "   ", lazy ? "yes" : "no")
    check("$name: chunk grid is rooted and local",
        DGG.ncells(g) > 0 && DGG.localindex(g, DGG.cell_id(g, 1)) == 1)
end

println()
note("call site, verbatim:  grid = DGG.descendant_grid(sys, chunk, LEAF_LEVEL)")
note("`treeify(grid)` is the tree; `localindex(grid, c)` is the data index")

println()
println(FAILURES[] == 0 ? "ALL CHECKS PASSED" : "$(FAILURES[]) CHECK(S) FAILED")
exit(FAILURES[] == 0 ? 0 : 1)
