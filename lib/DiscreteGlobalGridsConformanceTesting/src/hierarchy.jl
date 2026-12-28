"The families a hierarchy report holds: GridInterfaceConformance's, then the hierarchy's own two."
const FAMILIES = (GridInterfaceConformance.FAMILIES..., :hierarchy, :multilevel)

# A system is a subject of `has_nonfallback_method`, as a grid is.
GridInterfaceConformance.issubject(::H.AbstractHierarchicalGridSystem) = true

"""
    check_hierarchical_grid(grid; kw...) -> ConformanceReport

`GridInterfaceConformance.check_grid` on a level grid of a system, a subset of
one, or a multi-level set, plus the identity laws the hierarchy adds: every id
answers `level`, `localindex` refuses an id of another level, a multi-level set
answers `system`, and the hierarchy cursor honours `ForSweeps`. A grid that
answers no `system` gets `check_grid` alone.
"""
function check_hierarchical_grid(grid; nsamples::Int=64, seed::Integer=DEFAULT_SEED,
        rng::Union{Nothing,Random.AbstractRNG}=nothing, kw...)
    sys = H.system(grid)
    sys === nothing && return check_grid(grid; nsamples, seed, rng, kw...)
    rel = GridInterface.gridrelation(grid)
    l = H.level(grid)
    # an id of another level names no cell of a level grid (a subset's parent
    # supplies its own non-members)
    nonmember = nothing
    if !(rel isa GridInterface.ParentGrid) && l !== nothing
        for l2 in H.levels(sys)
            l2 == l && continue
            nonmember = cell_id(H.levelgrid(sys, l2), 1)
            break
        end
    end
    rep = check_grid(grid; nsamples, seed, rng, nonmember, kw...)
    n = ncells(grid)
    n == 0 && return rep
    S = sample_indices(something(rng, GridInterfaceConformance._default_rng(seed)), n, nsamples)
    guarded!(rep, :identity, "level(c) on every sampled id") do
        all(i -> H.level(cell_id(grid, i)) isa Integer, S)
    end
    rel isa H.ParentSystem && law!(rep, :subsets, "a multi-level set answers system", H.system(grid) !== nothing)
    # the generic hierarchy cursors honour the capacity (GridInterface's suite
    # holds only its own R-tree to it)
    ts = treeify(grid; leaf_capacity=GridInterface.ForSweeps())
    if ts isa Union{H.HierarchyCursor,H.SelectionCursor}
        cap = GridInterface.leaf_capacity(grid, GridInterface.ForSweeps())
        worst = _max_leaf(ts, 2000)
        law!(rep, :tree, "ForSweeps leaves of the hierarchy cursor hold at most leaf_capacity(grid, ForSweeps()) = $cap cells",
            worst <= cap, "a leaf holds $worst")
    end
    return rep
end

"""
    check_system(sys; name, levels_checked = 3, depth = 2, nsamples = 24,
                 seed = DEFAULT_SEED, rng = nothing) -> ConformanceReport

Hierarchy laws on a system, plus the hierarchy performance laws, plus
[`check_hierarchical_grid`](@ref) on a small level grid and the
multi-level-set laws on a small set built from the system.
"""
function check_system(sys; name::AbstractString=string(nameof(typeof(sys))), levels_checked::Int=3,
        depth::Int=2, nsamples::Int=24, grid_level=nothing, seed::Integer=DEFAULT_SEED,
        rng::Union{Nothing,Random.AbstractRNG}=nothing, quiet::Bool=true)
    rng, seed = sampling_rng(seed, rng)
    rep = ConformanceReport(String(name); seed)
    F = :hierarchy
    Ls = collect(H.levels(sys))
    l0 = first(Ls)
    metric!(rep, "levels", "$(first(Ls)):$(last(Ls))")
    guarded!(rep, F, "levels ascending") do
        issorted(Ls) && allunique(Ls)
    end
    guarded!(rep, F, "rootcells equal the coarsest level, ascending") do
        rc = collect(H.rootcells(sys))
        g = H.levelgrid(sys, l0)
        rc == [cell_id(g, i) for i in 1:ncells(g)] && issorted(rc)
    end
    guarded!(rep, F, "level(c) on ids of every checked level") do
        all(l -> (g = H.levelgrid(sys, l); all(i -> H.level(cell_id(g, i)) == l, sample_indices(rng, ncells(g), 8))),
            Ls[1:min(end, levels_checked + 1)])
    end
    guarded!(rep, F, "level grids answer system and level") do
        all(l -> (g = H.levelgrid(sys, l); H.system(g) == sys && H.level(g) == l), Ls[1:min(end, levels_checked + 1)])
    end
    guarded!(rep, F, "best_manifold(sys) is defined and is a GeometryOpsCore manifold") do
        m = best_manifold(sys)
        m isa GridInterface.GOC.Manifold, "best_manifold(sys) returned a $(typeof(m))"
    end
    guarded!(rep, F, "every level grid and derived grid reports best_manifold(sys)") do
        m = best_manifold(sys)
        ok = true; detail = ""
        for l in Ls[1:min(end, levels_checked + 1)]
            g = H.levelgrid(sys, l)
            n = ncells(g)
            derived = (g, GridInterface.Subset(g, 1:min(n, 4)),
                       H.MultiLevelSet(sys, [cell_id(g, i) for i in 1:min(n, 4)]))
            for d in derived
                best_manifold(d) == m && continue
                ok = false
                detail = "$(nameof(typeof(d))) at level $l is on $(best_manifold(d)), the system on $m"
            end
        end
        ok, detail
    end
    guarded!(rep, F, "ids are AbstractCellID (or declared through iscellid)") do
        c = cell_id(H.levelgrid(sys, l0), 1)
        GridInterface.iscellid(c), "$(typeof(c)) is neither an AbstractCellID nor declared with iscellid"
    end
    guarded!(rep, F, "Extents.union of node extents is defined and covers both") do
        rc = collect(H.rootcells(sys))
        length(rc) < 2 && return true
        a, b = H.descendant_extent(sys, rc[1]), H.descendant_extent(sys, rc[end])
        u = Extents.union(a, b)
        m = best_manifold(H.levelgrid(sys, l0))
        extent_contains_extent(m, u, a) && extent_contains_extent(m, u, b), "union $(u)"
    end
    H.has_sorted_subtrees(sys) && guarded!(rep, F, "chunks(levelgrid, l) partitions by ancestor (sampled)") do
        l = Ls[min(end, 2)]
        lg = H.levelgrid(sys, l)
        ch = H.hierarchy_chunks(lg, l0)
        ok = length(ch) == ncells(H.levelgrid(sys, l0))
        for i in sample_indices(rng, ncells(lg), 32)
            j = GridInterface.chunkat(ch, i)
            ok &= i in GridInterface.parentindices(ch[j])
        end
        ok
    end
    # bushy walk: roots and their descendants for `depth` levels
    walk = _bushy(sys, depth, nsamples, rng)
    guarded!(rep, F, "parent/children inverses; children ascending, one level down") do
        ok = true
        for c in walk[sample_indices(rng, length(walk), 4nsamples)]
            H.level(c) >= last(Ls) && continue
            ch = collect(H.children(sys, c))
            ok &= issorted(ch) && !isempty(ch)
            ok &= all(d -> Base.parent(sys, d) == c && H.level(d) == H.level(c) + 1, ch)
        end
        ok
    end
    guarded!(rep, F, "ancestor agrees with the parent loop") do
        all(c -> H.ancestor(sys, c, l0) == _rootof(sys, c), walk)
    end
    # the children of all level-l cells partition level l+1, and every level-(l+1)
    # cell has exactly one parent: exhaustive on small levels, sampled above
    guarded!(rep, F, "children of every level-l cell partition level l+1 (exhaustive below 50k cells, sampled above)") do
        ok = true; detail = ""
        for l in Ls[1:min(end - 1, levels_checked)]
            lg, fg = H.levelgrid(sys, l), H.levelgrid(sys, l + 1)
            if ncells(fg) <= 50_000
                seen = zeros(Int, ncells(fg))
                for i in 1:ncells(lg), d in H.children(sys, cell_id(lg, i))
                    j = localindex(fg, d)
                    j === nothing && (ok = false; detail = "child $d of $(cell_id(lg, i)) is not in level $(l + 1)"; break)
                    seen[j] += 1
                end
                ok && extrema(seen) != (1, 1) && (ok = false; detail = "level $(l + 1) is covered $(extrema(seen)) times by the children of level $l")
            else
                for j in sample_indices(rng, ncells(fg), 32)
                    d = cell_id(fg, j)
                    count(==(d), H.children(sys, Base.parent(sys, d))) == 1 || (ok = false; detail = "$d is not exactly once among its parent's children")
                end
            end
            ok || break
        end
        ok, detail
    end
    if H.has_sorted_subtrees(sys)
        guarded!(rep, F, "descendant_range is a UnitRange{Int} exact against a children-recursion oracle") do
            ok = true; detail = ""
            for c in walk[sample_indices(rng, length(walk), 12)], dl in 0:2
                l = H.level(c) + dl
                l > last(Ls) && continue
                r = H.descendant_range(sys, c, l)
                r isa UnitRange{Int} || (ok = false; detail = "descendant_range($c, $l) is a $(typeof(r))"; break)
                lg = H.levelgrid(sys, l)
                actual = _descend(sys, c, l)
                # a range wildly wider than the descendant set is itself the
                # violation; materialising it to say so would exhaust memory
                length(r) > 8 * length(actual) + 64 && (ok = false; detail = "descendant_range($c, $l) spans $(length(r)) indices for $(length(actual)) descendants"; break)
                pos = sort!([localindex(lg, d) for d in actual])
                if pos != collect(r)
                    ok = false; detail = "descendant_range($c, $l) = $r; the oracle gives $(length(pos)) indices $(isempty(pos) ? "" : extrema(pos))"
                end
            end
            ok, detail
        end
        guarded!(rep, F, "sibling ranges partition the parent's range") do
            ok = true
            for c in walk[1:min(end, 12)]
                l = H.level(c) + 2
                l > last(Ls) && continue
                rs = [H.descendant_range(sys, d, l) for d in H.children(sys, c)]
                ok &= reduce(vcat, collect.(rs)) == collect(H.descendant_range(sys, c, l))
            end
            ok
        end
    else
        skip!(rep, F, "descendant_range: system does not declare sorted subtrees")
    end
    guarded!(rep, F, "covering law on a bushy walk (descendant_extent ⊇ descendant geometry)") do
        bad = 0; m = nothing
        for c in walk[sample_indices(rng, length(walk), 12)]
            e = H.descendant_extent(sys, c)
            for dl in 0:2
                l = H.level(c) + dl
                l > last(Ls) && continue
                lg = H.levelgrid(sys, l)
                m = best_manifold(lg)
                for d in _descend(sys, c, l)[sample_indices(rng, length(_descend(sys, c, l)), 16)]
                    i = localindex(lg, d)
                    all(p -> extent_contains_point(m, e, p), _cellpts(lg, i)) || (bad += 1)
                end
            end
        end
        bad == 0, "$bad descendant cells outside their ancestor's descendant_extent"
    end
    # depth alone is not the law: from sampled roots, one random chain of
    # children to the deepest level, every cell inside every ancestor's extent
    guarded!(rep, F, "covering law on a chain to the deepest level (every ancestor's descendant_extent)") do
        bad = 0; cells = 0
        rc = collect(H.rootcells(sys))
        for r in rc[sample_indices(rng, length(rc), 6)]
            chain = [(r, H.descendant_extent(sys, r))]
            c = r
            while H.level(c) < last(Ls)
                ch = collect(H.children(sys, c))
                isempty(ch) && break
                c = ch[rand(rng, 1:length(ch))]
                push!(chain, (c, H.descendant_extent(sys, c)))
                lg = H.levelgrid(sys, H.level(c))
                m = best_manifold(lg)
                pts = _cellpts(lg, localindex(lg, c))
                cells += 1
                for (_, e) in chain
                    all(p -> extent_contains_point(m, e, p), pts) || (bad += 1; break)
                end
            end
        end
        metric!(rep, "covering chain cells", cells)
        bad == 0, "$bad cells escape an ancestor's descendant_extent"
    end
    check_system_performance!(rep, sys, walk)
    # the level grid itself, and a multi-level set
    gl = grid_level === nothing ? Ls[min(end, 3)] : grid_level
    lg = H.levelgrid(sys, gl)
    sub = check_hierarchical_grid(lg; name="$(name) level $gl", nsamples, rng)
    _merge!(rep, sub, "level $gl")
    if gl + 1 <= last(Ls)
        # without sorted subtrees a tree materialises the selection, O(ncells)
        _merge!(rep, check_laziness(lg, H.levelgrid(sys, gl + 1); name="$(name) levels $gl / $(gl + 1)",
            measure_trees=H.has_sorted_subtrees(sys)), "laziness")
    end
    mls = _sample_multilevel(sys, gl)
    if mls !== nothing
        _merge!(rep, check_multilevel(mls; name="$(name) multi-level set", rng), "multi-level")
    end
    quiet || print_report(rep)
    return rep
end

"""
    test_system(sys; levels = 2:5, kw...) -> ConformanceReport

[`check_system`](@ref), emitted as a `@testset` with one `@test` per law and a
`@test_skip` per suite the system does not claim. `levels` are the level
numbers the grid laws are run on (those the system has, up to three of them;
the hierarchy laws always walk from the roots); the remaining keywords are
[`check_system`](@ref)'s.
"""
function test_system(sys; levels=2:5, kw...)
    ls = [l for l in levels if l in H.levels(sys)]
    isempty(ls) && (ls = [H.levels(sys)[min(end, 3)]])
    rep = check_system(sys; grid_level=first(ls), kw...)
    for l in ls[2:min(end, 3)]
        _merge!(rep, check_hierarchical_grid(H.levelgrid(sys, l); name="$(rep.name) level $l", nsamples=24, seed=something(rep.seed, DEFAULT_SEED)), "level $l")
    end
    emit_tests(rep)
    return rep
end


function _bushy(sys, depth, nsamples, rng)
    out = collect(H.rootcells(sys))
    # expand only a sample of each frontier: a system may have 10^4 roots with
    # 10^5 children each (CopernicusDEM), so the full walk is not affordable
    frontier = out[sample_indices(rng, length(out), nsamples)]
    for _ in 1:depth
        next = eltype(out)[]
        for c in frontier
            H.level(c) >= last(H.levels(sys)) && continue
            append!(next, H.children(sys, c))
        end
        next = next[sample_indices(rng, length(next), nsamples)]
        append!(out, next)
        frontier = next
    end
    return out
end
_rootof(sys, c) = H.level(c) == first(H.levels(sys)) ? c : _rootof(sys, Base.parent(sys, c))
function _descend(sys, c, l)
    cs = [c]
    while H.level(first(cs)) < l
        cs = reduce(vcat, [collect(H.children(sys, x)) for x in cs])
    end
    return cs
end

# a small mixed-level set: one root refined two levels, the other roots as is
function _sample_multilevel(sys, gl)
    Ls = H.levels(sys)
    l0 = first(Ls)
    l0 + 2 > last(Ls) && return nothing
    rc = collect(H.rootcells(sys))
    cells = eltype(rc)[]
    first_children = collect(H.children(sys, rc[1]))
    append!(cells, collect(H.children(sys, first_children[1])))
    append!(cells, first_children[2:end])
    append!(cells, rc[2:end])
    return H.MultiLevelSet(sys, cells)
end

"""
    check_multilevel(set; name) -> ConformanceReport

The multi-level-set laws (antichain, tessellation trait = refinement trait,
refused globalindex and dual, tree covers every member once) plus
[`check_hierarchical_grid`](@ref).
"""
function check_multilevel(s; name::AbstractString="multi-level set", nsamples::Int=48,
        seed::Integer=DEFAULT_SEED, rng::Union{Nothing,Random.AbstractRNG}=nothing)
    rep = check_hierarchical_grid(s; name, nsamples, seed, rng)
    F = :multilevel
    sys = H.system(s)
    law!(rep, F, "no member is an ancestor of another", H.check_antichain(s))
    guarded!(rep, F, "tessellation trait equals the system's refinement trait") do
        (tessellation(s) isa Tessellating) == H.has_congruent_refinement(sys)
    end
    guarded!(rep, F, "dual refused (hanging vertices)") do
        e = try GridInterface.dual(s); nothing catch e; e end
        e isa ArgumentError
    end
    guarded!(rep, F, "levelgrid infers to one concrete type (forwarding is type stable)") do
        T = Base.return_types(H.levelgrid, Tuple{typeof(sys),Int})
        length(T) == 1 && isconcretetype(only(T)), string(T)
    end
    return rep
end

# ------------------------------------------------------------------ performance (system side)
function check_system_performance!(rep, sys, walk)
    F = :performance
    guarded!(rep, F, "levelgrid infers to one concrete type over all levels") do
        T = Base.return_types(H.levelgrid, Tuple{typeof(sys),Int})
        types = unique(typeof(H.levelgrid(sys, l)) for l in H.levels(sys))
        ok = length(T) == 1 && isconcretetype(only(T)) && length(types) == 1
        ok, "return_types $(T); runtime types $(length(types))"
    end
    guarded!(rep, F, "hierarchy verbs infer to one concrete type (children, parent, rootcells, descendant_extent, descendant_range)") do
        c = walk[min(end, 2)]
        problems = String[]
        checks = Any[("children(sys, c)", _infer_children, (typeof(sys), typeof(c))), ("parent(sys, c)", _infer_parent, (typeof(sys), typeof(c))),
            ("rootcells(sys)", _infer_rootcells, (typeof(sys),)), ("descendant_extent(sys, c)", _infer_extent_sys, (typeof(sys), typeof(c)))]
        H.has_sorted_subtrees(sys) && push!(checks, ("descendant_range(sys, c, l)", _infer_drange, (typeof(sys), typeof(c), Int)))
        for (label, f, A) in checks
            types = Base.return_types(f, Tuple{A...})
            length(types) == 1 && _inferred_ok(only(types)) || push!(problems, "$label infers $types")
        end
        isempty(problems), join(problems, "; ")
    end
    c = walk[min(end, 2)]
    H.children(sys, c); H.rootcells(sys)
    ac = @allocated H.children(sys, c)
    ar = @allocated H.rootcells(sys)
    metric!(rep, "children bytes", ac)
    metric!(rep, "rootcells bytes", ar)
    info!(rep, F, "children/rootcells allocation (reported, not failed)", "children $ac B, rootcells $ar B")
end


_infer_children(s, c) = H.children(s, c)
_infer_parent(s, c) = Base.parent(s, c)
_infer_rootcells(s) = H.rootcells(s)
_infer_extent_sys(s, c) = H.descendant_extent(s, c)
_infer_drange(s, c, l) = H.descendant_range(s, c, l)
