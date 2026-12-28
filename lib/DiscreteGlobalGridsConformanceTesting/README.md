# DiscreteGlobalGridsConformanceTesting.jl

Check that a hierarchical grid system follows the `DiscreteGlobalGrids.Hierarchy` contract.

This companion to [DiscreteGlobalGrids.jl](../../README.md) provides the
executable laws of a system, its level grids and its multi-level sets, for
anyone writing a system. A level grid is a GridInterface grid, so its laws are
[GridInterfaceConformance](https://github.com/JuliaGeo/GridInterface.jl/tree/gridinterface/lib/GridInterfaceConformance)'s;
this package runs those and adds the hierarchy's own. Keeping the laws in a
separate package keeps Julia's `Test` library out of the main package's
dependencies.

## Quick start

Use Julia 1.11 or later. Install the packages in the environment you use for tests:

```julia
using Pkg
Pkg.add(url = "https://github.com/JuliaGeo/DiscreteGlobalGrids.jl")
Pkg.add(url = "https://github.com/JuliaGeo/DiscreteGlobalGrids.jl",
        subdir = "lib/DiscreteGlobalGridsConformanceTesting")
```

This example checks the S2 system:

```julia
import DiscreteGlobalGrids as DGG
using DiscreteGlobalGridsConformanceTesting

sys = DGG.S2System()
test_system(sys; levels = (2, 3))
```

Replace `sys` with your own system. `test_system` emits an ordinary Julia test
set with one `@test` per law, grouped by family, and a `@test_skip` for each
suite the system does not claim. For a grid with no hierarchy, use
`GridInterfaceConformance.test_grid` alone.

The shipped systems each have a few known gaps, so `test_system` reports
failures on them: on S2, an allocating extent sweep and the order of the Edge
neighbours. DiscreteGlobalGrids' own suites record those as broken through
`test/conformance_helpers.jl`.

To read the result rather than assert on it, take the report:

```julia
using GridInterfaceConformance: print_report, family_status

rep = check_system(sys; name = "S2")
print_report(rep)
family_status(rep)
```

## API

| API | Purpose |
| --- | --- |
| `check_system(sys; ...)` | The hierarchy, performance and laziness laws of a system, the grid laws on one level grid, and the multi-level-set laws on a small set built from the system. Returns a report and never throws. |
| `test_system(sys; levels, ...)` | `check_system`, then the grid laws on up to two further levels, emitted as a test set. |
| `check_hierarchical_grid(grid; ...)` | `GridInterfaceConformance.check_grid` on a level grid, a subset of one or a multi-level set, plus the identity laws the hierarchy adds. |
| `check_multilevel(set; ...)` | The multi-level-set laws, plus `check_hierarchical_grid`. |
| `FAMILIES` | The families a hierarchy report holds: GridInterfaceConformance's, then `:hierarchy` and `:multilevel`. |
| `Mocks` | A conforming `CubeSystem` and the single-fault wrappers `BrokenCovering(sys)` and `BrokenDescendantRange(sys)`. |

Every entry point takes `nsamples`, and `seed` or `rng`, to control sampling.
The default seed is printed in the report header, so a failure reproduces. See
the docstrings for the rest.

## What it checks

The hierarchy family checks that the levels ascend, that the root cells are the
coarsest level, that `parent` and `children` are inverses, and that the
children of every cell at one level partition the next. It checks that the
system defines its manifold: `GeometryOpsCore.best_manifold(sys)` is a required
method with no fallback, it must return a GeometryOpsCore manifold, and every
level grid and every grid derived from one (a subset, a multi-level set) must
report that same manifold. The manifold's radius is the unit of length, so
lengths and `cellsize` are in that unit and areas in its square; a system
usually stores it in a `manifold` field whose constructor default is
`Spherical()` as GeometryOpsCore constructs it. Where a system declares
sorted subtrees it checks `descendant_range` against a recursion over
`children`. It checks that each cell's `descendant_extent` contains the geometry
of its descendants, on a bushy walk from the roots and on a chain to the deepest
level. The performance family checks that `levelgrid` and the hierarchy verbs
infer to one concrete type.

The multi-level family checks that no member of a set is an ancestor of
another, that the set's tessellation trait matches the system's refinement
trait, and that the set refuses a dual.

The package's own tests run these laws on the toy systems in
`test/hierarchy/grids.jl` and on the mocks, each of which fails exactly its
family. See [Writing a grid system](../../docs/src/extending.md) for the
implementation guide.

## License

This package uses the repository's [MIT license](LICENSE.md).

## AI disclosure

This package was created with the help of AI agents, including Claude and Codex,
and will continue to be developed with these agents.
