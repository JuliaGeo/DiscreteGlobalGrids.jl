# Run the benchmark suite and write its results.
#
#     julia --project=benchmark benchmark/run.jl [options] [filter...]
#
# A filter is a substring of a benchmark's path, such as `regridding` or
# `cellat/H3`; with several, a benchmark runs if it matches any. Options:
#
#     --output DIR        where to write results (default: benchmark/results)
#     --allow-failures    exit 0 even if a benchmark or a group failed
#     --list              print the benchmark paths and exit
#
# Writes `results.json` (a `BenchmarkTools.BenchmarkGroup` of trials, readable
# with `BenchmarkTools.load`), `meta.json` (the Julia version, thread count,
# first-call times and any failures) and `results.md` (a table).
#
# One benchmark that throws does not stop the rest: it is reported, recorded in
# `meta.json`, and the process exits 1 at the end. That is what lets this suite
# run against a revision whose API it only partly matches.

using BenchmarkTools
using Dates: now
using Printf: @sprintf
import JSON3

include(joinpath(@__DIR__, "benchmarks.jl"))
include(joinpath(@__DIR__, "report.jl"))

function main(args)
    output = joinpath(@__DIR__, "results")
    allow_failures = false
    list = false
    filters = String[]
    while !isempty(args)
        arg = popfirst!(args)
        if arg == "--output"
            output = abspath(popfirst!(args))
        elseif arg == "--allow-failures"
            allow_failures = true
        elseif arg == "--list"
            list = true
        elseif startswith(arg, "--")
            error("unknown option $arg")
        else
            push!(filters, arg)
        end
    end

    selected = [(path, b) for (path, b) in benchmarks(SUITE)
                if isempty(filters) || any(f -> occursin(f, path), filters)]
    if list
        foreach(((path, _),) -> println(path), selected)
        return 0
    end
    isempty(selected) && error("no benchmark matches $(join(filters, ", "))")

    results = BenchmarkGroup()
    firstcall = Dict{String,Float64}()
    failures = Dict{String,String}("group " * name => message for (name, message) in FAILED_GROUPS)
    started = time()
    for (i, (path, b)) in enumerate(selected)
        print(stderr, @sprintf("[%3d/%d] %-62s", i, length(selected), path))
        try
            # The first call builds the input and compiles; it is recorded, not timed.
            firstcall[path] = @elapsed BenchmarkTools.warmup(b; verbose = false)
            # A workload of a few microseconds is timed over enough evaluations
            # to fill 100 microseconds, so the clock's resolution stays out of it.
            warm = time(minimum(BenchmarkTools.warmup(b; verbose = false))) / 1e9
            b.params.evals = clamp(round(Int, 100e-6 / warm), 1, 1000)
            trial = run(b)
            place!(results, path, trial)
            println(stderr, @sprintf("%12s %12s", BenchmarkTools.prettytime(time(minimum(trial))),
                BenchmarkTools.prettymemory(memory(minimum(trial)))))
            flush(stderr)
        catch err
            err isa InterruptException && rethrow()
            failures[path] = first(sprint(showerror, err), 500)
            println(stderr, "  FAILED: ", first(failures[path], 120))
        end
    end

    mkpath(output)
    BenchmarkTools.save(joinpath(output, "results.json"), results)
    meta = (; julia = string(VERSION), threads = Threads.nthreads(), cpu = Sys.cpu_info()[1].model,
        large = Inputs.LARGE, date = string(now()), seconds = time() - started, filters,
        firstcall, failures)
    open(io -> JSON3.pretty(io, meta), joinpath(output, "meta.json"), "w")
    open(joinpath(output, "results.md"), "w") do io
        results_table(io, results, meta)
    end
    println(stderr, "\n", length(selected) - count(!startswith("group "), keys(failures)), " of ",
        length(selected), " benchmarks ran in ", round(Int, time() - started), " s; results in ", output)
    for (path, message) in sort!(collect(failures))
        println(stderr, "FAILED ", path, ": ", first(message, 300))
    end
    return isempty(failures) || allow_failures ? 0 : 1
end

exit(main(copy(ARGS)))
