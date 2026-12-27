"""
    DiscreteGlobalGridsConformanceTesting

Executable laws of `DiscreteGlobalGrids.Hierarchy`: a system, its level grids
and its multi-level sets. They run GridInterfaceConformance's grid laws and add
the hierarchy's own under two further families, `:hierarchy` and `:multilevel`.

    rep = check_system(sys; name = "HEALPix")   # hierarchy + performance + laziness laws
    test_system(sys; levels = 2:5)              # same, plus the grid laws on those levels, as @testset/@test
    rep = check_multilevel(set)                 # a multi-level set
    rep = check_hierarchical_grid(grid)         # check_grid plus the hierarchy's identity laws

A report is a `GridInterfaceConformance.ConformanceReport`, so `print_report`
and `family_status` read it. Sampling is seeded, as there. The `Mocks`
submodule holds a conforming hierarchical `CubeSystem` and two single-fault
system wrappers: the suite's own tests, and a provider's example of what the
hierarchy family catches.

Written only against `Hierarchy`, GridInterface and GridInterfaceConformance.
"""
module DiscreteGlobalGridsConformanceTesting

using Test
import Random
import GridInterface as GrI
using GridInterface: ncells, cell_id, localindex, cell_centroid, best_manifold, tessellation, Tessellating, treeify
import DiscreteGlobalGrids.Hierarchy as H
import GridInterfaceConformance as GIC
using GridInterfaceConformance: ConformanceReport, LawResult, check_grid, check_laziness, print_report, emit_tests,
    law!, guarded!, metric!, info!, skip!, sample_indices, sampling_rng, extent_contains_extent,
    extent_contains_point, _cellpts, _merge!, _max_leaf, _inferred_ok, DEFAULT_SEED
import Extents

export check_system, test_system, check_multilevel, check_hierarchical_grid, FAMILIES, Mocks

include("hierarchy.jl")
include("mocks.jl")

end # module DiscreteGlobalGridsConformanceTesting
