# What `run.jl` and `compare.jl` share: walking a suite by path, and the
# markdown tables.

using BenchmarkTools
using Printf: @sprintf
using Statistics: median

# Every benchmark (or trial) of a group, as `"group/sub/name" => value`, in the
# order the suite defines its groups and then by name.
function benchmarks(group::BenchmarkGroup, prefix = "", out = Pair{String,Any}[])
    order = prefix == "" && @isdefined(GROUPS) ? first.(GROUPS) : String[]
    names = sort!(collect(keys(group)); by = k -> (something(findfirst(==(k), order), 0), string(k)))
    for name in names
        path = prefix == "" ? string(name) : string(prefix, "/", name)
        value = group[name]
        value isa BenchmarkGroup ? benchmarks(value, path, out) : push!(out, path => value)
    end
    return out
end

# Store `value` under a `"group/sub/name"` path, creating the groups on the way.
# No benchmark name holds a slash.
function place!(group::BenchmarkGroup, path, value)
    names = split(path, "/")
    node = group
    for name in names[1:(end - 1)]
        node = get!(BenchmarkGroup, node.data, String(name))
    end
    node[String(names[end])] = value
    return group
end

seconds(t) = BenchmarkTools.prettytime(time(t))
bytes(t) = BenchmarkTools.prettymemory(memory(t))

function results_table(io, results, meta)
    println(io, "### Benchmarks\n")
    println(io, "Julia ", meta.julia, ", ", meta.threads, " threads, ", meta.cpu,
        meta.large ? ", large sizes" : "", ". Times are the minimum and median over the samples.\n")
    println(io, "| Benchmark | Minimum | Median | Memory | Allocations | Samples |")
    println(io, "|:---|---:|---:|---:|---:|---:|")
    for (path, trial) in benchmarks(results)
        println(io, "| `", path, "` | ", seconds(minimum(trial)), " | ", seconds(median(trial)), " | ",
            bytes(minimum(trial)), " | ", allocs(minimum(trial)), " | ", length(trial), " |")
    end
    failures_list(io, meta.failures)
end

function failures_list(io, failures, title = "Failed")
    isempty(failures) && return
    println(io, "\n**", title, "**\n")
    for (path, message) in sort!(collect(pairs(failures)); by = string ∘ first)
        println(io, "- `", path, "`: ", replace(first(string(message), 200), "\n" => " "))
    end
end

med(xs) = isempty(xs) ? NaN : median(xs)
secs(x) = isnan(x) ? "n/a" : x < 1e-5 ? @sprintf("%.1f μs", 1e6x) : x < 0.01 ? @sprintf("%.2f ms", 1000x) : @sprintf("%.2f s", x)

# `ttfx` is the parsed `ttfx.json` of one run.
function ttfx_table(io, ttfx)
    println(io, "### Time to first execution\n")
    println(io, "Julia ", ttfx.julia, ", ", ttfx.threads, " threads, ", ttfx.cpu, ". Medians of ", ttfx.reps,
        " fresh processes. *Total* is `using` + imports + first call; compile time is summed over threads.\n")
    println(io, "| Scenario | `using DiscreteGlobalGrids` | Other imports | First call | Compile time | Second call | Total |")
    println(io, "|:---|---:|---:|---:|---:|---:|---:|")
    for name in ttfx.order
        haskey(ttfx.scenarios, name) || continue
        s = ttfx.scenarios[name]
        println(io, "| ", name, ": ", ttfx.shows[name], " | ", secs(med(s.using)), " | ", secs(med(s.imports)),
            " | ", secs(med(s.first)), " | ", secs(med(s.compile)), " | ", secs(med(s.second)), " | ",
            secs(ttfx_total(s)), " |")
    end
    if !isempty(ttfx.precompile)
        println(io, "\nPrecompilation, on its own: ",
            join(("`$name` " * secs(med(ts)) for (name, ts) in pairs(ttfx.precompile)), ", "), ".")
    end
    failures_list(io, ttfx.failures)
end

ttfx_total(s) = med(s.using) + med(s.imports) + med(s.first)
