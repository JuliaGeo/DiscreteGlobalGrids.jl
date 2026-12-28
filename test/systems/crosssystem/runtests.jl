# Interface-wide laws run against every registered grid system. System-specific
# suites supply oracle vectors; this file checks shared hierarchy, geometry, and
# neighbour-order contracts without importing implementation modules.

module CrossSystemTests

using Test
import DiscreteGlobalGrids as DGG
import GridInterface
using DiscreteGlobalGrids: systems, levels, levelgrid, ncells, cell_id,
    cell_boundary, cell_centroid, cellat, neighbors, ring, level, children,
    descendants, descendant_grid, border, interior, Vertex, Edge, PartialGrid, localindex

include(joinpath(@__DIR__, "..", "..", "helpers.jl"))
using .DGGTestHelpers: syslabel

# A deterministic spread of cells: no RNG, so a failure names the same cell on
# every run and on every machine.
function sample_cells(grid, n::Int)
    total = ncells(grid)
    step = max(1, total ÷ n)
    return [cell_id(grid, i) for i in 1:step:total]
end


# The interface-wide locator, reached past whatever method the grid's own type
# selects: a spatial-tree query over the grid's cells, a candidate sort and an
# exact boundary test.
searched(grid, p) =
    invoke(cellat, Tuple{DGG.AbstractGrid,DGG.UnitSphericalPoint}, grid, p)

# Warm bytes for one location, behind a function so the call is concretely
# typed and `@allocated` prices the locator rather than the test's own scope.
located_bytes(grid, p) = (cellat(grid, p); @allocated cellat(grid, p))

function tangent_frame(p)
    # Any reference direction not parallel to `p`; the turn count does not
    # depend on which, only on the handedness.
    a = abs(p[3]) < 0.9 ? (0.0, 0.0, 1.0) : (1.0, 0.0, 0.0)
    radial = a[1] * p[1] + a[2] * p[2] + a[3] * p[3]
    t = (a[1] - radial * p[1], a[2] - radial * p[2], a[3] - radial * p[3])
    n = sqrt(t[1]^2 + t[2]^2 + t[3]^2)
    e1 = (t[1] / n, t[2] / n, t[3] / n)
    # `e2 = p x e1` makes (e1, e2) right-handed as seen from outside, so
    # increasing atan(u.e2, u.e1) is counter-clockwise from outside.
    e2 = (p[2] * e1[3] - p[3] * e1[2],
          p[3] * e1[1] - p[1] * e1[3],
          p[1] * e1[2] - p[2] * e1[1])
    return e1, e2
end

function azimuth(p, e1, e2, q)
    d = (q[1] - p[1], q[2] - p[2], q[3] - p[3])
    return atan(d[1] * e2[1] + d[2] * e2[2] + d[3] * e2[3],
                d[1] * e1[1] + d[2] * e1[2] + d[3] * e1[3])
end

"Net counter-clockwise turns the shell makes about `c`'s centroid, as a Float64."
function winding_turns(grid, c, shell)
    length(shell) < 3 && return 1.0
    p = cell_centroid(grid, c)
    e1, e2 = tangent_frame(p)
    as = [azimuth(p, e1, e2, cell_centroid(grid, x)) for x in shell]
    total = 0.0
    for i in eachindex(as)
        d = as[mod1(i + 1, length(as))] - as[i]
        # Fold each step into (-pi, pi]: a single traversal never turns more
        # than half a circle between adjacent members of a shell.
        while d <= -π
            d += 2π
        end
        while d > π
            d -= 2π
        end
        total += d
    end
    return total / (2π)
end

function brute_force_border(sys, c, l; connectivity = Vertex())
    lc = level(c)
    l == lc && return [c]
    grid = levelgrid(sys, l)
    inside = Set(descendants(sys, c, l))
    return [d for d in descendants(sys, c, l)
            if any(nb -> !(nb in inside), neighbors(grid, d, 1; connectivity))]
end

# The eager references: `border`/`interior` over a rooted subtree, collected.
eager_border(sys, c, l; kw...) =
    collect(border(descendant_grid(sys, c, l); cells = true, kw...))
eager_interior(sys, c, l; kw...) =
    collect(interior(descendant_grid(sys, c, l); cells = true, kw...))

# ---------------------------------------------------------------------------

@testset "cross-system" begin

    @testset "systems() registry" begin
        ss = systems()
        @test ss isa Tuple
        @test !isempty(ss)
        @test allunique(typeof.(ss))
        for sys in ss
            @test sys isa DGG.AbstractHierarchicalGridSystem
            @test !isempty(levels(sys))
            g = levelgrid(sys, first(levels(sys)))
            @test ncells(g) > 0
            @test DGG.system(g) == sys

            # `has_analytic_location` is a declaration, and a declaration can
            # drift from the methods it stands for. It must say `true` exactly
            # when `cellat` on the complete level grid reaches a method of this
            # system's own rather than the interface-wide search.
            p = cell_centroid(g, cell_id(g, 1))
            own = which(cellat, Base.typesof(g, p)).sig.parameters[2] !==
                  DGG.AbstractGrid
            @test DGG.has_analytic_location(g) == own
        end
    end

    @testset "who ships a subtree-border automaton" begin
        automaton = Set([:IGeo7System, :H3System, :HEALPixSystem, :ISEA4RSystem,
            :S2System])
        fallback = Set([:A5System])
        for sys in systems()
            n = nameof(typeof(sys))
            c = cell_id(levelgrid(sys, first(levels(sys))), 1)
            m = which(DGG.border_engine, Base.typesof(sys, c, level(c), Vertex()))
            # "Ships an automaton" is "the selected method is not the generic
            # descendant scan" — not "the method lives in the system's own
            # module", which the shared quad-face engine would fail while still
            # being an automaton.
            overrides = m.sig.parameters[2] !== DGG.AbstractHierarchicalGridSystem
            @test (n in automaton) ⊻ (n in fallback)   # nobody unaccounted for
            @test overrides == (n in automaton)
        end
    end

    for sys in systems()
        name = syslabel(sys)

        @testset "$name: rotational neighbour contract" begin
            # A level deep enough that a k=3 disc is not most of the sphere,
            # but shallow enough to stay quick.
            l = min(3, last(levels(sys)))
            grid = levelgrid(sys, l)
            for c in sample_cells(grid, 24), conn in (Vertex(), Edge())
                shells = [collect(ring(grid, c, j; connectivity = conn)) for j in 1:3]
                for k in 1:3
                    disc = collect(neighbors(grid, c, k; connectivity = conn))
                    shell = shells[k]

                    # Rings concatenated outward, element for element.
                    @test disc == reduce(vcat, shells[1:k]; init = eltype(disc)[])

                    # ...and therefore the ring is the disc's tail block. This
                    # is the law that a separate walk for `ring` breaks while
                    # still agreeing as a set.
                    if !isempty(shell)
                        @test disc[(end - length(shell) + 1):end] == shell
                    end

                    # No duplicates, and the subject is never its own neighbour.
                    @test allunique(disc)
                    @test !(c in disc)
                end

                # Each ring is ONE counter-clockwise cycle seen from outside.
                # Sorting by id would not be, and a clockwise cycle would give
                # -1. The tolerance absorbs the shells' geometric irregularity
                # near pentagons and face seams.
                for shell in shells
                    length(shell) >= 3 || continue
                    @test winding_turns(grid, c, shell) ≈ 1.0 atol = 0.05
                end
            end
        end

        @testset "$name: fallback point-in-cell accepts a cell's own centroid" begin
            l = min(2, last(levels(sys)))
            grid = levelgrid(sys, l)
            probes = sample_cells(grid, 200)

            offenders = [c for c in probes
                         if DGG.Fallbacks.point_in_cell(cell_boundary(grid, c),
                                                        cell_centroid(grid, c)) !== true]
            @test isempty(offenders)
            isempty(offenders) || @info "$name: centroid rejected" first(offenders, 5)

            wrong_side = [c for c in probes
                          if DGG.Fallbacks.point_in_cell(cell_boundary(grid, c),
                                                         -cell_centroid(grid, c)) !== false]
            @test isempty(wrong_side)

            @test all(probes) do c
                r, m = DGG.Fallbacks.open_ring(cell_boundary(grid, c))
                # inside: decided; antipode of inside: abstains outright
                DGG.Fallbacks.ring_winding_verdict(r, m, cell_centroid(grid, c)) === true &&
                DGG.Fallbacks.ring_winding_verdict(r, m, -cell_centroid(grid, c)) === nothing
            end

            # ...and the consequence, on the path this exists to exercise:
            # `invoke` reaches the generic descend-and-test locator over the
            # subset's own cells, and the centroid of a cell in the subset must
            # locate that same cell.
            subset = sort(probes)
            pg = PartialGrid(sys, l, subset)
            missed = [c for c in subset
                      if searched(pg, cell_centroid(grid, c)) !== localindex(pg, c)]
            @test isempty(missed)
            isempty(missed) || @info "$name: cellat missed its own cell" first(missed, 5)
        end

        @testset "$name: locating a point in a subset of a level" begin
            l = min(2, last(levels(sys)))
            grid = levelgrid(sys, l)
            # Every third cell, so every member has non-members beside it.
            held = [cell_id(grid, i) for i in 1:3:ncells(grid)]
            pg = PartialGrid(sys, l, held)

            # Composing the complete level's answer with membership gives what
            # searching the subset gives, on every member cell's own centroid.
            disagreed = [c for c in held
                         if cellat(pg, cell_centroid(grid, c)) !==
                            searched(pg, cell_centroid(grid, c))]
            @test isempty(disagreed)
            @test all(c -> cellat(pg, cell_centroid(grid, c)) === localindex(pg, c), held)

            # A cell of the level the subset does not hold is outside coverage.
            @test all(2:3:ncells(grid)) do i
                cellat(pg, cell_centroid(grid, cell_id(grid, i))) === nothing
            end

            # Composing costs the complete level's arithmetic and a binary
            # search, and nothing else: no tree, no candidate list, no polygon.
            @test located_bytes(pg, cell_centroid(grid, held[2])) == 0

            # The one place the two locators part company, and the reason the
            # composed answer is stated as the complete level's restricted to
            # the subset: a boundary point the complete level awards to a
            # non-member is outside coverage here, where a search over member
            # cells alone would hand back the member whose boundary it is on.
            shared = nothing
            for c in held, v in cell_boundary(grid, c)
                i = cellat(grid, v)
                i === nothing && continue
                owner = cell_id(grid, i)
                (owner == c || owner in pg) && continue
                shared = (c, v)
                break
            end
            @test shared !== nothing
            if shared !== nothing
                c, v = shared
                @test cellat(pg, v) === nothing
                @test searched(pg, v) === localindex(pg, c)
            end
        end

        @testset "$name: subtree border hook" begin
            root_level = first(levels(sys))
            grid0 = levelgrid(sys, root_level)
            probes = sample_cells(grid0, 6)
            for c in probes
                lc = level(c)

                # A depth-0 subtree is the cell itself, and it is all border.
                @test eager_border(sys, c, lc) == [c]
                @test isempty(eager_interior(sys, c, lc))

                for depth in 1:2
                    l = lc + depth
                    l <= last(levels(sys)) || continue

                    bnd = eager_border(sys, c, l)
                    inner = eager_interior(sys, c, l)
                    kids = collect(descendants(sys, c, l))

                    @test Set(bnd) == Set(brute_force_border(sys, c, l))

                    # Border and interior partition the subtree.
                    @test isempty(intersect(Set(bnd), Set(inner)))
                    @test union(Set(bnd), Set(inner)) == Set(kids)
                    @test length(bnd) + length(inner) == length(kids)

                    # The border is a small minority once there is any depth to
                    # speak of — the property that makes the hook worth having.
                    depth >= 2 && @test length(bnd) < length(kids)

                    @test allunique(bnd)
                    @test eltype(bnd) === first(DGG.cellidtypes(sys))

                    # The interface documents the border's order as ascending
                    # canonical order unless a system says otherwise, and none
                    # of the six does. Verified across all four automatons
                    # before pinning it here: the Z7 digit automaton, H3's
                    # digit-arc automaton, HEALPix's Morton border walk and
                    # ISEA4R's edge walk all emit ascending by construction
                    # (the Morton walk visits quadrants in id order precisely
                    # so that it can). A5 and S2 inherit it from the fallback,
                    # which preserves `descendants` order. Left unpinned, an
                    # automaton could start emitting a border in walk order and
                    # only the docs would be wrong.
                    @test issorted(bnd)
                    @test issorted(inner)
                end

                # Asking for a level above the cell's own is an error, not an
                # empty answer, and uniformly so across systems.
                lc > first(levels(sys)) &&
                    @test_throws ArgumentError descendant_grid(sys, c, lc - 1)
            end
        end
    end

    # GridInterface's restriction over DGG's own trees, on a sorted, a
    # seven-fold, a selection (H3) and a partial grid, every kind of cell set.
    @testset "restriction laws over the hierarchy cursors" begin
        STI = GridInterface.STI
        # A cell's vertices under a cap (each a unit vector).
        holds(cap, v) = cap.radius >= pi ||
            2 * asin(min(1.0, sqrt(sum(k -> (cap.point[k] - v[k])^2, 1:3)) / 2)) <= cap.radius + 1e-9
        bounds(e, grid, p) = all(v -> holds(e, v), GridInterface.cell_boundary(grid, p))
        # (a) the leaves emit exactly `want`, once each; (b) every node and leaf
        # cap bounds its members' cells; (c) `subtree_indices` is the members in
        # traversal order; (d) `split_weight` bounds them and never grows going
        # down. `pos(k)` is the grid index an emitted `k` names.
        function laws(t, want, grid, pos)
            ok = true
            function visit(n, w0)
                es = STI.isleaf(n) ? collect(STI.child_indices_extents(n)) : nothing
                mem = es === nothing ?
                    reduce(vcat, (visit(c, GridInterface.split_weight(n)) for c in STI.getchild(n)); init = Int[]) :
                    Int[k for (k, _) in es]
                w, ext = GridInterface.split_weight(n), STI.node_extent(n)
                ok &= collect(GridInterface.subtree_indices(n)) == mem && length(mem) <= w <= w0
                ok &= all(k -> bounds(ext, grid, pos(k)), mem)
                es === nothing || (ok &= all(((k, e),) -> bounds(e, grid, pos(k)), es))
                return mem
            end
            mem = visit(t, typemax(Int))
            return ok && sort(mem) == want && allunique(mem)
        end
        # contiguous, chunks, a deterministic scatter, single and empty
        function cellsets(grid)
            N = ncells(grid)
            scatter(m, k) = sort!(unique([mod(i * 7919 + k * 104729, N) + 1 for i in 1:m]))
            ch = GridInterface.chunks(grid, 1)
            return Any[1:N, 2:(N ÷ 3), (N ÷ 2):N, scatter(5, 1), scatter(N ÷ 4, 2),
                scatter(N ÷ 2, 3), [N ÷ 2], N:N, Int[], 1:0, ch[1], ch[length(ch)],
                collect(GridInterface.parentindices(ch[(length(ch) + 1) ÷ 2]))]
        end
        ig = levelgrid(DGG.IGeo7System(), 3)
        band = PartialGrid(DGG.IGeo7System(), 3, [cell_id(ig, i) for i in 1:ncells(ig) if 0.2 < cell_centroid(ig, cell_id(ig, i))[3] < 0.6])
        for g in (levelgrid(DGG.HEALPixSystem(), 3), ig, levelgrid(DGG.H3System(), 2), band),
            cs in cellsets(g), hint in (GridInterface.Balanced(), GridInterface.ForSweeps())
            cells = collect(Int, cs isa GridInterface.Subset ? GridInterface.parentindices(cs) : cs)
            @test laws(GridInterface.subtree(g, cs; leaf_capacity = hint), cells, g, identity)
            cs isa GridInterface.Subset && continue
            # (e) a subset's own tree emits its own indices, naming the parent's cells
            s = GridInterface.subset(g, cells)
            @test laws(GridInterface.treeify(s; leaf_capacity = hint), collect(1:length(cells)), g, k -> cells[k])
        end
    end
end

end # module CrossSystemTests
