# Partitioning (`partitioning.md`): `partition` of a hand-written
# `PartitionProblem`, and of the chunk dependency graph of a lazy regrid plan.
module Partitioning

using BenchmarkTools
import DiscreteGlobalGrids as DGG
import GridInterface
using ..Harness: bench
using ..Inputs: cached, system

const GROUP = BenchmarkGroup()

function small(_)
    problem = DGG.PartitionProblem([[1], [1], [2], [2]]; ids = [11, 12, 21, 22],
        sourceids = [101, 102], weights = [1.0, 1.0, 1.0, 1.0])
    assignment = DGG.partition(problem, 2)
    return (DGG.partchunks(assignment, 1), DGG.partsources(assignment, 2),
            DGG.partweights(DGG.partition(problem, 2; capacities = [1, 2])))
end

# HEALPix level 4 in level-1 chunks onto level 6 in level-3 chunks.
function chunked()
    cached(:partitioning_chunked) do
        source = DGG.levelgrid(system("HEALPix"), 4)
        target = DGG.levelgrid(system("HEALPix"), 6)
        from = GridInterface.mockchunks(source, DGG.Hierarchy.LevelChunks(1))
        to = GridInterface.mockchunks(target, DGG.Hierarchy.LevelChunks(3))
        values = ones(DGG.ncells(source))
        plan = DGG.plan_regrid(values; from, to, method = DGG.NearestCell(), lazy = true)
        (; from, to, values, plan)
    end
end

lazyplan(st) = DGG.plan_regrid(st.values; from = st.from, to = st.to, method = DGG.NearestCell(), lazy = true)

function assign(st)
    assignment = DGG.partition(st.plan, 4)
    return sum(p -> length(DGG.partindices(assignment, p)), 1:4)
end

GROUP["partition"] = BenchmarkGroup()
GROUP["partition"]["four-chunk problem"] = bench(small, () -> nothing)
GROUP["partition"]["lazy regrid plan, 4 parts"] = bench(assign, chunked)
GROUP["plan_regrid"] = BenchmarkGroup()
GROUP["plan_regrid"]["lazy, chunked HEALPix"] = bench(lazyplan, chunked)

end # module Partitioning
