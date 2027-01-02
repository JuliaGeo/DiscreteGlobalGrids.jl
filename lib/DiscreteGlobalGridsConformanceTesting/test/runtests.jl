# The hierarchy laws prove themselves: the toy systems of DiscreteGlobalGrids'
# own hierarchy tests and the conforming `CubeSystem` pass, and every mock
# fails exactly its family and nothing else.
module TestConformance

using Test
# the toy systems (QuadSystem, RootedQuad, TinyPlanar), shared with test/hierarchy
include(joinpath(@__DIR__, "..", "..", "..", "test", "hierarchy", "grids.jl"))
using DiscreteGlobalGridsConformanceTesting
using DiscreteGlobalGridsConformanceTesting.Mocks
using GridInterfaceConformance
using GridInterfaceConformance.Mocks: BrokenIntent, LeakyWrapper

failed_families(rep) = sort!(unique!([r.family for r in rep.results if r.status === :fail]); by=string)
failed_laws(rep) = [r.law for r in rep.results if r.status === :fail]
function expect_clean(rep)
    @test isempty(failed_families(rep))
    isempty(failed_families(rep)) || print_report(rep)
end

# A captured, silenced test set: (passes, failures, skips).
function count_results(ts)
    passes = hasproperty(ts, :n_passed) ? ts.n_passed : 0
    fails = 0; skips = 0
    for r in ts.results
        if r isa Test.Pass
            passes += 1
        elseif r isa Test.Fail || r isa Test.Error
            fails += 1
        elseif r isa Test.Broken
            r.test_type === :skipped && (skips += 1)
        elseif r isa Test.AbstractTestSet
            p, f, k = count_results(r)
            passes += p; fails += f; skips += k
        end
    end
    return passes, fails, skips
end
# Julia 1.13 replaced the mutable testset stack with a scoped value entered
# through `Test.@with_testset`; a macro only reachable on one version has to be
# branched on at parse time.
@static if isdefined(Test, :push_testset)
    function with_testset(f, ts)
        Test.push_testset(ts)
        try
            f()
        finally
            Test.pop_testset()
        end
    end
else
    with_testset(f, ts) = Test.@with_testset ts f()
end
function capture(f)
    ts = Test.DefaultTestSet("capture")
    logger = Test.TestLogger()
    try
        Base.CoreLogging.with_logger(logger) do
            with_testset(ts) do
                redirect_stdout(devnull) do
                    f()
                end
            end
        end
    catch err
        err isa Test.TestSetException || rethrow()
    end
    return count_results(ts)..., [string(r.message) for r in logger.logs]
end

quad = levelgrid(QuadSystem(4), 3)
cube = CubeSystem(3)

@testset "DiscreteGlobalGridsConformanceTesting" begin

@testset "the toy systems and their grids pass" begin
    for (name, g) in (("QuadLevelGrid level 3", quad), ("CubeGrid level 2", levelgrid(cube, 2)),
                      ("mockchunks of QuadLevelGrid", mockchunks(quad, LevelChunks(2))))
        expect_clean(check_hierarchical_grid(g; name))
    end
    expect_clean(check_system(QuadSystem(5); name="QuadSystem"))
    expect_clean(check_system(cube; name="CubeSystem"))
    expect_clean(check_laziness(levelgrid(cube, 1), levelgrid(cube, 3)))
    rep = test_system(QuadSystem(5); name="QuadSystem")
    @test any(r -> r.family === :performance && occursin("laziness: cellat", r.law) && r.status === :pass, rep.results)
end

@testset "each system mock fails exactly its family" begin
    for (mock, fam) in ((BrokenCovering(cube), :hierarchy), (BrokenDescendantRange(cube), :hierarchy))
        name = string(nameof(typeof(mock)))
        rep = check_system(mock; name)
        @test failed_families(rep) == [fam]
        failed_families(rep) == [fam] || print_report(rep)
    end
    @test any(l -> occursin("partition level", l), failed_laws(check_system(BrokenCovering(cube))))
    @test any(l -> occursin("children-recursion oracle", l), failed_laws(check_system(BrokenDescendantRange(cube))))
    _, fails, _, _ = capture(() -> test_system(BrokenCovering(cube)))
    @test fails > 0
    _, fails, _, _ = capture(() -> test_system(cube; levels=1:2))
    @test fails == 0
    # the grid mocks over a level grid fail their family only
    @test failed_families(check_grid(BrokenIntent(quad))) == [:tree]
    @test any(l -> occursin("ForSweeps", l), failed_laws(check_grid(BrokenIntent(quad))))
    @test failed_laws(check_grid(LeakyWrapper(quad))) == ["a wrapper does not demote a verb its parent provides to a fallback"]
end

@testset "has_nonfallback_method on systems and level grids" begin
    @test has_nonfallback_method(cellat, quad, (0.5, 0.5))
    @test has_nonfallback_method(cell_area, GridAndCache(quad, treeify), 1)
    @test has_nonfallback_method(children, cube, CubeCell(0, 0))
    @test !has_nonfallback_method(ancestor, cube, CubeCell(1, 0), 0)                # the generic parent loop
    @test !(:cell_area in fallback_verbs(quad))
end

end

end # module TestConformance
