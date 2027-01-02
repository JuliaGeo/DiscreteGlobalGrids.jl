# Time to first execution: what a new session pays before its first result.
#
#     julia --project=benchmark benchmark/ttfx.jl [options] [scenario...]
#
#     --reps N         fresh processes per scenario (default 3)
#     --output DIR     where to write `ttfx.json` and `ttfx.md` (default: benchmark/results)
#     --precompile     also time precompiling GlobalRegridding and DiscreteGlobalGrids
#     --list           print the scenario names and exit
#
# Each measurement is one fresh `julia` process on the active project, with the
# thread count of this one, that times in order:
#
#   using     `using DiscreteGlobalGrids`, from precompiled caches
#   imports   the other packages the scenario needs (DimensionalData, Extents)
#   first     the scenario's first call, compilation included
#   second    the same call again, which is the steady-state cost
#
# Precompilation is not part of any of those. Every scenario runs once, untimed,
# before the first measurement, which brings any stale cache up to date and
# warms the file cache. `--precompile` times precompilation separately, by
# rebuilding the two packages of this repository with `Base.compilecache`; the
# untimed pass then rebuilds the extensions that depend on them. Dependencies
# outside this repository are never rebuilt, and nothing is downloaded or
# resolved.

using Printf: @sprintf
using Statistics: median
import JSON3

include(joinpath(@__DIR__, "ttfx_scenarios.jl"))
include(joinpath(@__DIR__, "report.jl"))

julia(args...) = `$(Base.julia_cmd()) --startup-file=no --threads=$(Threads.nthreads()) --project=$(Base.active_project()) $(collect(args))`

function measure(marker, args...)
    out, err = IOBuffer(), IOBuffer()
    ok = success(pipeline(julia(joinpath(@__DIR__, "ttfx_scenarios.jl"), args...); stdout = out, stderr = err))
    lines = filter(startswith(marker), split(String(take!(out)), '\n'))
    ok && !isempty(lines) || return last(String(take!(err)), 600)
    return [split(line, '\t')[2:end] for line in lines]
end

function main(args)
    reps, output, precompile, names = 3, joinpath(@__DIR__, "results"), false, String[]
    while !isempty(args)
        arg = popfirst!(args)
        if arg == "--reps"
            reps = parse(Int, popfirst!(args))
        elseif arg == "--output"
            output = abspath(popfirst!(args))
        elseif arg == "--precompile"
            precompile = true
        elseif arg == "--list"
            return foreach(println ∘ first, SCENARIOS)
        elseif startswith(arg, "--")
            error("unknown option $arg")
        else
            push!(names, arg)
        end
    end
    isempty(names) && (names = first.(SCENARIOS))
    all(in(first.(SCENARIOS)), names) || error("unknown scenario; see --list")

    failures = Dict{String,String}()
    precompiled = Dict{String,Vector{Float64}}()
    if precompile
        for rep in 1:reps
            rows = measure("PRECOMPILE", "precompile")
            rows isa String && (failures["precompile"] = rows; break)
            for (name, t) in rows
                push!(get!(precompiled, name, Float64[]), parse(Float64, t))
                println(stderr, @sprintf("precompile %-22s rep %d %8.2f s", name, rep, last(precompiled[name])))
            end
        end
    end
    # The untimed pass. A scenario that fails here fails again below, and is reported there.
    foreach(name -> measure("TTFX", "scenario", name), names)

    scenarios = Dict{String,Any}()
    # Repetitions are interleaved across scenarios so that drift in the machine's
    # load lands on all of them alike.
    for rep in 1:reps, name in names
        haskey(failures, name) && continue
        rows = measure("TTFX", "scenario", name)
        if rows isa String
            failures[name] = rows
            println(stderr, "FAILED ", name, ": ", last(rows, 200))
            continue
        end
        values = parse.(Float64, only(rows))
        record = get!(() -> Dict(string(c) => Float64[] for c in COLUMNS), scenarios, name)
        foreach((c, v) -> push!(record[string(c)], v), COLUMNS, values)
        println(stderr, @sprintf("%-22s rep %d  using %6.2f s  imports %6.2f s  first %6.2f s  second %9.5f s",
            name, rep, values[1], values[2], values[3], values[5]))
    end

    result = (; julia = string(VERSION), threads = Threads.nthreads(), cpu = Sys.cpu_info()[1].model, reps,
        order = names, shows = Dict(name => last(SCENARIOS[findfirst(==(name) ∘ first, SCENARIOS)]).shows for name in names),
        scenarios, precompile = precompiled, failures)
    mkpath(output)
    open(io -> JSON3.pretty(io, result), joinpath(output, "ttfx.json"), "w")
    open(io -> ttfx_table(io, JSON3.read(JSON3.write(result))), joinpath(output, "ttfx.md"), "w")
    print(read(joinpath(output, "ttfx.md"), String))
    return isempty(failures) ? 0 : 1
end

code = main(copy(ARGS))
code isa Integer && exit(code)
