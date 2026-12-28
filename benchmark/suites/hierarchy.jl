# The hierarchy: `parent`, `children`, `descendants`, `descendant_range` and
# `descendant_grid` from the README and `grid-interface.md`, and the subtree
# edges of `boundaries.md` (`border`, `interior`, `halo`, `grow`).
module Hierarchy

using BenchmarkTools
import DiscreteGlobalGrids as DGG
using ..Harness: bench
using ..Inputs: system

const GROUP = BenchmarkGroup()

# Per system: the level whose every cell takes the one-step moves, and the
# (from, to) levels of the three-level descents. Chosen so that each sweep
# visits tens of thousands of cells or more, whatever the aperture.
const SWEEPS = ("HEALPix" => (step = 7, descent = (5, 8)),
                "IGeo7" => (step = 5, descent = (3, 6)),
                "H3" => (step = 3, descent = (2, 5)))

function steps(name, levels)
    sys = system(name)
    return (sys, DGG.CellVector(DGG.levelgrid(sys, levels.step)))
end
function descents(name, levels)
    sys = system(name)
    from, to = levels.descent
    return (sys, DGG.CellVector(DGG.levelgrid(sys, from)), to)
end

parents((sys, cells)) = sum(c -> DGG.level(parent(sys, c)), cells)
children((sys, cells)) = sum(c -> length(DGG.children(sys, c)), cells)
descendants((sys, cells, to)) = sum(c -> length(DGG.descendants(sys, c, to)), cells)
descendant_ranges((sys, cells, to)) = sum(c -> length(DGG.descendant_range(sys, c, to)), cells)
descendant_grids((sys, cells, to)) = sum(c -> DGG.ncells(DGG.descendant_grid(sys, c, to)), cells)

for (label, work, input) in (("parent", parents, steps), ("children", children, steps),
                             ("descendants", descendants, descents),
                             ("descendant_range", descendant_ranges, descents),
                             ("descendant_grid", descendant_grids, descents))
    GROUP[label] = BenchmarkGroup()
    for (name, levels) in SWEEPS
        GROUP[label][name] = bench(work, () -> input(name, levels))
    end
end

# The level-5 subtrees under the first four level-1 cells of IGeo7.
function subtrees()
    sys = system("IGeo7")
    roots = DGG.CellVector(DGG.levelgrid(sys, 1))[1:4]
    return [DGG.descendant_grid(sys, root, 5) for root in roots]
end

border(regions) = sum(r -> length(collect(DGG.border(r; cells = true))), regions)
interior(regions) = sum(r -> length(collect(DGG.interior(r; cells = true))), regions)
halo(regions) = sum(r -> length(collect(DGG.halo(r; cells = true))), regions)
grow(regions) = sum(r -> length(DGG.grow(r, 1)), regions)

GROUP["subtree"] = BenchmarkGroup()
for (label, work) in ("border" => border, "interior" => interior, "halo" => halo, "grow" => grow)
    GROUP["subtree"][label] = bench(work, subtrees)
end

end # module Hierarchy
