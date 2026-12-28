# Compare two runs of the suite and write the comparison as markdown.
#
#     julia --project=benchmark benchmark/compare.jl BASE_DIR HEAD_DIR [options]
#
#     --output FILE       write here instead of standard output
#     --tolerance X       the change in time that counts (default 0.15, that is 15%)
#     --base NAME         what to call the base run in the tables (default "base")
#     --head NAME         what to call the head run (default "head")
#
# Each directory is the `--output` of a `run.jl` run and, if `ttfx.jl` wrote
# there too, holds `ttfx.json`. Ratios are head over base, on the minimum time
# and the memory of the fastest sample: above 1 is slower or heavier. A missing
# or empty base directory gives the head's numbers alone.
#
# This script reports; it never fails on a regression.

using BenchmarkTools
using Printf: @sprintf
using Statistics: median
import JSON3

include(joinpath(@__DIR__, "report.jl"))

load(dir, file) = isfile(joinpath(dir, file)) ? JSON3.read(read(joinpath(dir, file), String)) : nothing
function trials(dir)
    isfile(joinpath(dir, "results.json")) || return Dict{String,Any}()
    return Dict{String,Any}(benchmarks(only(BenchmarkTools.load(joinpath(dir, "results.json")))))
end

ratio(x) = isnan(x) ? "n/a" : @sprintf("%.2f", x)
# Bold the ratios that moved by more than the tolerance, either way.
mark(x, tol) = isnan(x) ? "n/a" : x > 1 + tol || x < 1 / (1 + tol) ? "**" * ratio(x) * "**" : ratio(x)
quotient(a, b) = b == 0 ? (a == 0 ? 1.0 : NaN) : a / b
geomean(xs) = isempty(xs) ? NaN : exp(sum(log, xs) / length(xs))

function main(args)
    output, tolerance, basename, headname, dirs = nothing, 0.15, "base", "head", String[]
    while !isempty(args)
        arg = popfirst!(args)
        if arg == "--output"
            output = popfirst!(args)
        elseif arg == "--tolerance"
            tolerance = parse(Float64, popfirst!(args))
        elseif arg == "--base"
            basename = popfirst!(args)
        elseif arg == "--head"
            headname = popfirst!(args)
        elseif startswith(arg, "--")
            error("unknown option $arg")
        else
            push!(dirs, arg)
        end
    end
    length(dirs) == 2 || error("usage: compare.jl BASE_DIR HEAD_DIR [options]")
    basedir, headdir = dirs
    io = IOBuffer()
    compare_suite(io, basedir, headdir; tolerance, basename, headname)
    compare_ttfx(io, load(basedir, "ttfx.json"), load(headdir, "ttfx.json"); basename, headname)
    text = String(take!(io))
    output === nothing ? print(text) : write(output, text)
    return 0
end

function compare_suite(io, basedir, headdir; tolerance, basename, headname)
    base, head = trials(basedir), trials(headdir)
    basemeta, headmeta = load(basedir, "meta.json"), load(headdir, "meta.json")
    println(io, "## Benchmarks: ", headname, " against ", basename, "\n")
    if headmeta === nothing
        println(io, "The suite did not produce results for ", headname, ".\n")
        return
    end
    println(io, "Julia ", headmeta.julia, ", ", headmeta.threads, " threads, ", headmeta.cpu, ".\n")
    if isempty(base)
        println(io, "No results for ", basename, ", so there is nothing to compare against: either the ",
            "suite could not run there, or it shares no benchmark with it.\n")
        results_table(io, only(BenchmarkTools.load(joinpath(headdir, "results.json"))), headmeta)
        basemeta === nothing || failures_list(io, basemeta.failures, "Failed on " * basename)
        return
    end

    order = first.(benchmarks(only(BenchmarkTools.load(joinpath(headdir, "results.json")))))
    rows = map(filter(in(keys(base)), order)) do path
        b, h = minimum(base[path]), minimum(head[path])
        (; path, b, h, time = quotient(time(h), time(b)), memory = quotient(memory(h), memory(b)))
    end
    slower = filter(r -> r.time > 1 + tolerance, rows)
    faster = filter(r -> r.time < 1 / (1 + tolerance), rows)
    # A few bytes either way on a benchmark that allocates almost nothing is not a change.
    moved(r) = abs(memory(r.h) - memory(r.b)) >= 1024
    heavier = filter(r -> r.memory > 1.05 && moved(r), rows)
    lighter = filter(r -> r.memory < 1 / 1.05 && moved(r), rows)
    percent = round(Int, 100 * tolerance)
    println(io, "Ratios are ", headname, " over ", basename, ", on the minimum time and its memory; ",
        "above 1 is slower or heavier. Shared CI runners are noisy, so a time ratio within ", percent,
        "% of 1 is not a finding, and memory is the steadier signal.\n")
    println(io, "- ", length(rows), " benchmarks compared; geometric mean time ratio **",
        ratio(geomean([r.time for r in rows if isfinite(r.time) && r.time > 0])), "**")
    println(io, "- ", length(slower), " slower and ", length(faster), " faster by more than ", percent, "%")
    println(io, "- ", length(heavier), " allocate more and ", length(lighter), " allocate less, by more than 5% and 1 KiB")
    onlyhead = filter(!in(keys(base)), order)
    isempty(onlyhead) || println(io, "- ", length(onlyhead), " ran only on ", headname)
    println(io)

    function table(rows)
        println(io, "| Benchmark | ", basename, " | ", headname, " | Time ratio | ", basename, " memory | ",
            headname, " memory | Memory ratio |")
        println(io, "|:---|---:|---:|---:|---:|---:|---:|")
        for r in rows
            println(io, "| `", r.path, "` | ", seconds(r.b), " | ", seconds(r.h), " | ", mark(r.time, tolerance),
                " | ", bytes(r.b), " | ", bytes(r.h), " | ", moved(r) ? mark(r.memory, 0.05) : ratio(r.memory), " |")
        end
        println(io)
    end
    changed = filter(r -> r in slower || r in faster || r in heavier || r in lighter, rows)
    if !isempty(changed)
        println(io, "### Changed\n")
        table(sort(changed; by = r -> -r.time))
    end
    println(io, "<details><summary>All ", length(rows), " benchmarks</summary>\n")
    table(rows)
    println(io, "</details>\n")
    if !isempty(onlyhead)
        println(io, "<details><summary>Only on ", headname, "</summary>\n")
        println(io, "| Benchmark | Minimum | Memory |\n|:---|---:|---:|")
        for path in onlyhead
            println(io, "| `", path, "` | ", seconds(minimum(head[path])), " | ", bytes(minimum(head[path])), " |")
        end
        println(io, "\n</details>\n")
    end
    failures_list(io, headmeta.failures, "Failed on " * headname)
    basemeta === nothing || failures_list(io, basemeta.failures, "Failed on " * basename)
end

function compare_ttfx(io, base, head; basename, headname)
    head === nothing && return
    println(io)
    if base === nothing || isempty(base.scenarios)
        ttfx_table(io, head)
        base === nothing || failures_list(io, base.failures, "Failed on " * basename)
        return
    end
    println(io, "## Time to first execution: ", headname, " against ", basename, "\n")
    println(io, "Medians of ", head.reps, " fresh processes, in seconds. *Total* is `using` + imports + first call; ",
        "the ratio is ", headname, " over ", basename, ".\n")
    println(io, "| Scenario | `using` ", basename, " | `using` ", headname, " | First call ", basename,
        " | First call ", headname, " | Total ", basename, " | Total ", headname, " | Total ratio |")
    println(io, "|:---|---:|---:|---:|---:|---:|---:|---:|")
    for name in head.order
        haskey(head.scenarios, name) || continue
        h = head.scenarios[name]
        b = get(base.scenarios, name, nothing)
        cell(f, s) = s === nothing ? "n/a" : secs(f(s))
        total = b === nothing ? NaN : ttfx_total(h) / ttfx_total(b)
        println(io, "| ", name, " | ", cell(s -> med(s.using), b), " | ", secs(med(h.using)), " | ",
            cell(s -> med(s.first), b), " | ", secs(med(h.first)), " | ", cell(ttfx_total, b), " | ",
            secs(ttfx_total(h)), " | ", mark(total, 0.1), " |")
    end
    for (name, ts) in pairs(head.precompile)
        b = get(base.precompile, name, nothing)
        println(io, "\nPrecompiling `", name, "`: ", b === nothing ? "n/a" : secs(med(b)), " on ", basename,
            ", ", secs(med(ts)), " on ", headname, ".")
    end
    failures_list(io, head.failures, "Failed on " * headname)
    failures_list(io, base.failures, "Failed on " * basename)
end

exit(main(copy(ARGS)))
