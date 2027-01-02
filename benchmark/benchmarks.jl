# The DiscreteGlobalGrids benchmark suite.
#
# Defines `SUITE`, a `BenchmarkTools.BenchmarkGroup`, in the layout
# BenchmarkTools, PkgBenchmark and AirspeedVelocity all expect. Each group
# follows one thing the documentation teaches and lives in its own file under
# `suites/`. See `README.md` for how to run, compare and profile it.
#
#     julia --project=benchmark benchmark/run.jl            # run everything
#     julia --project=benchmark benchmark/run.jl regridding # one group

using BenchmarkTools

include("inputs.jl")

module Harness

using BenchmarkTools

"""
    bench(work, input; samples = 50, seconds = 1)

A benchmark that times `work(input())`. `input` is a zero-argument function
that returns a cached value from `Inputs.cached`, so it is built once, on the
first sample, and its cost stays outside the timing. The benchmark is defined
with one evaluation per sample and a budget of `seconds`, which bounds what the
suite costs; `run.jl` raises the evaluations of the few workloads that finish
in microseconds.
"""
function bench(work, input; samples = 50, seconds = 1)
    return @benchmarkable $work(st) setup = (st = $input()) evals = 1 samples = samples seconds = seconds
end

end # module Harness

const SUITE = BenchmarkGroup()

# Group name => file. The order is the order of the docs, and of the report.
const GROUPS = [
    "construction" => "construction.jl",
    "location" => "location.jl",
    "neighbors" => "neighbors.jl",
    "geometry" => "geometry.jl",
    "hierarchy" => "hierarchy.jl",
    "regions" => "regions.jl",
    "stencils" => "stencils.jl",
    "regridding" => "regridding.jl",
    "raster" => "raster.jl",
    "io" => "io.jl",
    "partitioning" => "partitioning.jl",
]

# A group whose file fails to load is left out and named here with its error,
# so the rest of the suite still runs against a revision that lacks part of the
# API. `run.jl` reports these as failures.
const FAILED_GROUPS = Dict{String,String}()

for (name, file) in GROUPS
    try
        # Each file evaluates to its module, which holds its benchmarks in `GROUP`.
        group = include(joinpath(@__DIR__, "suites", file))
        SUITE[name] = invokelatest(getglobal, group, :GROUP)
    catch err
        FAILED_GROUPS[name] = sprint(showerror, err)
        @error "benchmark group $name failed to load" exception = (err, catch_backtrace())
    end
end
