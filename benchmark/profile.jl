# Profile one benchmark of the suite: where its time goes and what it allocates.
#
#     julia --project=benchmark benchmark/profile.jl PATH [--seconds S] [--top N]
#
# `PATH` is a benchmark's path as `run.jl --list` prints it, or any substring
# that matches exactly one. Prints, in order: a BenchmarkTools baseline; the
# functions with the highest self cost in a sampled CPU profile; the highest
# inclusive cost among this stack's packages; the frames where runtime dispatch
# happens; the share of samples spent in garbage collection; and the allocated
# bytes by type and by call site. `README.md` says how to read them.

using BenchmarkTools, FlameGraphs, Profile
using Printf: @printf

include(joinpath(@__DIR__, "benchmarks.jl"))
include(joinpath(@__DIR__, "report.jl"))

const PACKAGES = r"DiscreteGlobalGrids|GlobalRegridding|GridInterface|GeometryOps|ConservativeRegridding|benchmark/suites"

short(file) = replace(string(file), r"^.*/(packages|dev)/" => "", r"^.*/share/julia/" => "@julia/")

function flatten(node, rows = [])
    total, below = length(node.data.span), 0
    for child in node
        below += length(child.data.span)
        flatten(child, rows)
    end
    push!(rows, (; frame = node.data.sf, total, self = total - below, status = node.data.status))
    return rows
end

function ranked(rows, field)
    cost = Dict{Tuple{String,String},Int}()
    for r in rows
        # Frames with no name are C code and the runtime, idle threads included.
        func = string(r.frame.func)
        key = (isempty(func) ? "(C and runtime frames)" : func, short(r.frame.file))
        cost[key] = get(cost, key, 0) + getfield(r, field)
    end
    return sort!(collect(cost); by = last, rev = true)
end

function main(args)
    budget, top, wanted = 4.0, 20, String[]
    while !isempty(args)
        arg = popfirst!(args)
        arg == "--seconds" ? (budget = parse(Float64, popfirst!(args))) :
        arg == "--top" ? (top = parse(Int, popfirst!(args))) : push!(wanted, arg)
    end
    length(wanted) == 1 || error("usage: profile.jl PATH [--seconds S] [--top N]")
    all = benchmarks(SUITE)
    matches = filter(((path, _),) -> path == wanted[1], all)
    isempty(matches) && (matches = filter(((path, _),) -> occursin(wanted[1], path), all))
    length(matches) == 1 || error("\"$(wanted[1])\" matches $(length(matches)) benchmarks:\n" *
                                  join(first.(matches), "\n"))
    path, b = only(matches)

    # Warm up, then a baseline to judge any change against.
    BenchmarkTools.warmup(b; verbose = false)
    trial = run(b)
    println("== ", path)
    @printf("baseline: minimum %s, median %s, %s, %d allocations, GC %.1f%% of the median, %d samples\n",
        seconds(minimum(trial)), seconds(median(trial)), bytes(minimum(trial)), allocs(minimum(trial)),
        100 * gctime(median(trial)) / time(median(trial)), length(trial))

    # A sampled CPU profile over `budget` seconds of repeated runs.
    Profile.init(; n = 20_000_000, delay = 0.0005)
    Profile.clear()
    Profile.@profile run(b; samples = 1_000_000, seconds = budget, gctrial = false, gcsample = false)
    rows = flatten(flamegraph())
    samples = sum(r -> r.self, rows)
    share(n) = 100 * n / samples
    println("\n-- self cost: function [file], % of ", samples, " samples")
    for ((func, file), n) in first(ranked(rows, :self), top)
        @printf("%5.1f%%  %s  [%s]\n", share(n), func, file)
    end
    println("\n-- inclusive cost, frames of this stack only (recursion counts twice)")
    for ((func, file), n) in first(ranked(filter(r -> occursin(PACKAGES, string(r.frame.file)), rows), :total), top)
        @printf("%5.1f%%  %s  [%s]\n", share(n), func, file)
    end
    println("\n-- self cost of frames flagged as runtime dispatch")
    dispatch = filter(r -> r.status & FlameGraphs.runtime_dispatch != 0, rows)
    for ((func, file), n) in first(ranked(dispatch, :self), 10)
        @printf("%5.1f%%  %s  [%s]\n", share(n), func, file)
    end
    gc = sum(r -> r.self, filter(r -> r.status & FlameGraphs.gc_event != 0, rows); init = 0)
    @printf("\n-- garbage collection: %.1f%% of samples\n", share(gc))

    # Allocations of one run, sampled at one in ten.
    Profile.Allocs.clear()
    Profile.Allocs.@profile sample_rate = 0.1 run(b; samples = 1, evals = 1, gctrial = false, gcsample = false)
    bytype, bysite = Dict{Any,Int}(), Dict{Any,Int}()
    for a in Profile.Allocs.fetch().allocs
        a.type === Profile.Allocs.BufferType && continue  # a sentinel, not an object
        bytype[a.type] = get(bytype, a.type, 0) + a.size
        # The first frame that is neither C nor Base's array plumbing is the one to blame.
        i = findfirst(f -> !f.from_c && !occursin(r"boot.jl|array.jl|genericmemory.jl|essentials.jl", string(f.file)),
            a.stacktrace)
        i === nothing && continue
        f = a.stacktrace[i]
        site = (string(f.func), short(f.file), f.line)
        bysite[site] = get(bysite, site, 0) + a.size
    end
    println("\n-- allocated bytes by type (estimated from a 10% sample)")
    for (type, n) in first(sort!(collect(bytype); by = last, rev = true), 8)
        @printf("%9.2f MB  %s\n", 10n / 1e6, first(string(type), 110))
    end
    println("\n-- allocated bytes by call site")
    for ((func, file, line), n) in first(sort!(collect(bysite); by = last, rev = true), 10)
        @printf("%9.2f MB  %s  [%s:%d]\n", 10n / 1e6, func, file, line)
    end
    return 0
end

exit(main(copy(ARGS)))
