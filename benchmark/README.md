# Benchmarks

Two measurements of DiscreteGlobalGrids, both built from the examples in the
documentation:

- **The suite** (`benchmarks.jl`, `suites/`): steady-state time and memory of
  about 130 workloads, in a `BenchmarkTools.BenchmarkGroup` called `SUITE`.
- **Time to first execution** (`ttfx.jl`): what a fresh session pays to load
  the package and get its first result, for five first uses.

CI runs both on every pull request that touches the package and reports them
against the pull request's base; see [CI](#ci).

## Running

From the repository root:

```sh
julia --project=benchmark -e 'using Pkg; Pkg.instantiate()'   # once, in a fresh checkout

julia --project=benchmark benchmark/run.jl                    # the whole suite, about three minutes
julia --project=benchmark benchmark/run.jl regridding         # one group
julia --project=benchmark benchmark/run.jl cellat/H3 "io/store"   # anything whose path matches
julia --project=benchmark benchmark/run.jl --list             # the benchmark paths

julia --project=benchmark benchmark/ttfx.jl                   # time to first execution
julia --project=benchmark benchmark/ttfx.jl --precompile      # and precompilation time
```

`run.jl` writes `results.json` (readable with `BenchmarkTools.load`),
`meta.json` and a table in `results.md`; `ttfx.jl` writes `ttfx.json` and
`ttfx.md`. Both write to `benchmark/results/`, which git ignores, unless given
`--output DIR`. Set the thread count as usual (`-t 2`, `JULIA_NUM_THREADS`);
CI uses two.

The regridding and raster groups run at reduced sizes so that every benchmark
stays well under a second per call. `DGG_BENCH_LARGE=true` runs them at the sizes the
tutorials use (a 0.5-degree, 12-month cube; HEALPix level 6 to IGeo7 level 5),
where single benchmarks take seconds.

`SUITE` is an ordinary benchmark group, so it also works without `run.jl`:

```julia
include("benchmark/benchmarks.jl")
run(SUITE["location"]; verbose = true)
```

What `run.jl` adds is that one failing benchmark does not stop the others: it
is reported and the process exits 1 at the end (`--allow-failures` exits 0).

`benchmark/` is a member of the package's workspace, so it resolves through the
root manifest and loads the checkout it sits in. In a development workspace
that puts several of these repositories under one manifest, that manifest is
the one used, and Pkg operations (`Pkg.instantiate`, `Pkg.precompile`,
`Pkg.test`) can refuse because the `[sources]` here name git branches while the
manifest holds local paths. Skip the instantiate step there; running the
scripts is unaffected, because they only load packages.

## Comparing two revisions

Run the suite once per revision into two directories, then compare them:

```sh
git worktree add ../dgg-base main

# The base runs this checkout's suite, in its own environment.
rm -rf ../dgg-base/benchmark && cp -R benchmark ../dgg-base/benchmark
julia --project=../dgg-base/benchmark -e 'using Pkg; Pkg.instantiate()'
julia --project=../dgg-base/benchmark ../dgg-base/benchmark/run.jl --output /tmp/dgg/base --allow-failures
julia --project=../dgg-base/benchmark ../dgg-base/benchmark/ttfx.jl --output /tmp/dgg/base

julia --project=benchmark benchmark/run.jl --output /tmp/dgg/head
julia --project=benchmark benchmark/ttfx.jl --output /tmp/dgg/head

julia --project=benchmark benchmark/compare.jl /tmp/dgg/base /tmp/dgg/head --base main --head mine
```

`compare.jl` prints markdown: a summary, a table of the benchmarks whose time
moved by more than 15% (`--tolerance`) or whose memory moved by more than 5%,
the full table, and the time-to-first-execution table. Ratios are head over
base, on the minimum time. Benchmarks that only one side could run are listed
separately, so the suite can be compared against a revision that lacks part of
the API. For a change to one function, `git stash` and two runs of a single
group into two directories is enough.

Compare runs from the same machine, taken close together. Memory and allocation
counts are deterministic; time is not, and on a busy machine a 15% difference
means little.

## CI

`.github/workflows/Benchmarks.yml` runs on pull requests that change `src/`,
`ext/`, `lib/GlobalRegridding/`, `benchmark/` or `Project.toml`, and by hand
from the Actions tab (with a base to compare against, and optionally the large
sizes). In one job on one runner it checks out the pull request and its base,
gives the base a copy of the pull request's `benchmark/` directory, instantiates
both, runs the suite and `ttfx.jl --precompile` on each, and writes
`compare.jl`'s output to the job summary. The raw results are uploaded as the
`benchmark-results` artifact.

A slower benchmark does not fail the job: hosted runners are too noisy for a
threshold to be fair, so the job reports and a person decides. A benchmark that
throws on the pull request's side does fail it.

Both environments are instantiated the way the test jobs instantiate theirs:
`benchmark/` belongs to the package's workspace, so Pkg resolves the root
manifest with the root `[sources]`, and GridInterface, GeometryOps and
ConservativeRegridding come from the branches named there. Each revision reads
its own `Project.toml`, so a pull request that moves a `[sources]` entry is
measured with the new source and its base with the old one.

## What the suite covers

Each group follows what one part of the documentation teaches. Inputs are
synthetic and deterministic (`inputs.jl`): closed-form fields on regular
lattices and hand-written polygons stand in for the datasets the tutorials
download. No benchmark uses the network or an RNG.

| Group | File | Covers |
|:---|:---|:---|
| `construction` | `suites/construction.jl` | `levelgrid`, `ncells`, `cellsize`, `levelfor` for the six systems; `AuthalicSystem` |
| `location` | `suites/location.jl` | `cellat` and `cell_id` for 16,200 points, per system |
| `neighbors` | `suites/neighbors.jl` | `neighbors`, `ring`, the k-disc and `neighborcount` over every cell of a level |
| `geometry` | `suites/geometry.jl` | `cell_centroid`, `cell_boundary`, `cell_geometry`, `cell_area` over every cell of a level |
| `hierarchy` | `suites/hierarchy.jl` | `parent`, `children`, `descendants`, `descendant_range`, `descendant_grid`; `border`, `interior`, `halo`, `grow` of a subtree |
| `regions` | `suites/regions.jl` | `cell_ids` with `Intersects` and `Within` of an extent, a polygon and a spherical cap; the `Cells` selector; `MultiLevelSet`, `expand`, `compact` |
| `stencils` | `suites/stencils.jl` | `mapneighbors` over a field (smoothing, diffusion, `Disc(3)`), `adjacency`, and `needs` records (`Value`, `Centroid`, `cellfield`, `LocalIndex()`) |
| `regridding` | `suites/regridding.jl` | `regrid`, `plan_regrid`, `regrid!` with `Conservative`, `BarycentricPoint` and `NearestCell`, between lon/lat, HEALPix and IGeo7 |
| `raster` | `suites/raster.jl` | the Rasters extension: a `Raster` cube onto a grid and back, onto a `MultiLevelSet`; `rasterize`, `extract`, `zonal`, the polygon selectors |
| `io` | `suites/io.jl` | the Zarr extension: `dggwrite`, `dggread`, selection on a stored axis, `chunkmanifest`; `mapneighbors!` over a Zarr-backed field with a `chunkplan` |
| `partitioning` | `suites/partitioning.jl` | `partition` of a `PartitionProblem` and of a lazy regrid plan's chunk graph |

To add a benchmark, write its workload as a named function in the group's file
and register it with `bench(work, input)`, where `input` returns the workload's
argument. Build anything expensive inside `cached(key) do ... end` so that it is
built once and stays out of the timing. Aim for a millisecond to a few hundred
milliseconds per call; the whole suite should stay within a few minutes.

## What time to first execution measures

`ttfx.jl` starts one fresh `julia` process per measurement and reports the
median over the repetitions (`--reps`, default 3) of:

| Column | What it is |
|:---|:---|
| `using DiscreteGlobalGrids` | loading the package and its dependencies from precompiled caches |
| Other imports | loading what else the scenario needs (DimensionalData, Extents), usually nothing because the package already loaded it |
| First call | the scenario's first call, compilation included |
| Compile time | the part of the first call Julia spent compiling, summed over threads |
| Second call | the same call again, which is the steady-state cost |

The scenarios (`ttfx_scenarios.jl`) are loading alone, `cellat` on a HEALPix
level, a region query on IGeo7, the README's conservative regrid, and a
`mapneighbors` stencil.

Not measured: downloading, resolving and precompiling dependencies. Every
scenario runs once untimed before the first measurement so that stale caches
are rebuilt outside the timing. `--precompile` times precompilation on its own,
for `GlobalRegridding` and `DiscreteGlobalGrids` only, by rebuilding their
caches with `Base.compilecache`; the extensions and the dependencies outside
this repository are not included in that figure.

## Profiling a regression

When a benchmark gets slower, `profile.jl` shows where its time and memory go:

```sh
julia --project=benchmark benchmark/profile.jl "IGeo7 to HEALPix/regrid conservative"
```

It follows the headless method of the
[profile-performance skill](https://raw.githubusercontent.com/timholy/claude_config/main/skills/profile-performance/SKILL.md),
which is the method the first old-against-new comparison of this package used:

1. **Warm up.** Run the workload once and discard it, so that nothing below
   measures the compiler.
2. **Baseline.** A BenchmarkTools trial with every input interpolated: minimum
   and median time, memory, allocations, and the share of time in GC. A high GC
   share means the allocation profile (step 4) is where the win is.
3. **CPU profile.** A sampled profile, read as data through FlameGraphs rather
   than as a picture: functions ranked by self cost, by inclusive cost, and the
   frames flagged as runtime dispatch, which are the usual targets. The row
   `(C and runtime frames)` is everything without a Julia function name, which
   includes the samples of threads that had nothing to do.
4. **Allocation profile.** `Profile.Allocs`, aggregated by allocated type and
   by call site.
5. **Type instabilities.** `profile.jl` stops at step 4. For a frame it flags as
   runtime dispatch, call the function with representative arguments under
   `@code_warntype` (or `Test.@inferred`) and look for `Any`, a `Union` or a
   `Core.Box`.

Run it on both revisions and compare the two outputs; after a fix, rerun the
benchmark on both and confirm the change with `compare.jl`.

## Experiments

`experiments/` holds standalone investigations that are not part of the suite
and do not run in CI. Each prints its own table and records, in its header, the
figures from when it was written.

| File | Question |
|:---|:---|
| `experiments/hex_border.jl` | What do the `border`, `interior` and `halo` walks of a subtree cost on H3 and IGeo7, by depth? |
| `experiments/needs_centroid.jl` | What does `Centroid()` cost a `mapneighbors` sweep, against a value-only sweep and a precomputed field? |
| `experiments/conservative_roundtrip_baseline.jl` | Time and peak memory of conservative weights for a 3600x1800 to 360x180 raster regrid, direct and chunked (needs about 3 GB) |
