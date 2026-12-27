# Multi-order queries return the coarsest cells covering a region, ordered by
# descendant-range start at a reference level — the generalisation of HEALPix's
# MOC/NUNIQ.

"""
    MultiOrderCoverage(target)

Request cells at several levels through [`query`](@ref). `target` accepts a
GeoInterface geometry, a longitude/latitude extent in degrees, or a spherical cap.
Supply exactly one mode to `query`:

- `level=l`: refine boundary crossings to level `l`. Expanding the result at
  that level includes every intersecting cell. With congruent refinement, the
  expansion equals the fixed-level intersection result.
- `maxcells=n`: refine within a cell budget, optionally limited by `maxlevel`.
  If the initial seed exceeds `n`, it is returned over budget. On noncongruent
  systems, this mode does not guarantee full polygon or reference-level coverage.

HEALPix, S2, and ISEA4R have congruent refinement. IGeo7, H3, and A5 do not:
a parent's polygon can differ from the union of its descendants.
Use [`iscontained`](@ref) for proven containment and [`level_ranges`](@ref)
for represented leaves where sorted subtrees are available.
See [Multi-order coverage](@ref) for the mode comparison and examples.
"""
struct MultiOrderCoverage{T}
    target::T
end

Base.parent(coverage::MultiOrderCoverage) = coverage.target

Base.show(io::IO, coverage::MultiOrderCoverage) =
    print(io, "MultiOrderCoverage(", typeof(coverage.target).name.name, ")")

"""
    query(sys, coverage::MultiOrderCoverage; level) -> MultiLevelSet
    query(sys, coverage::MultiOrderCoverage; maxcells, maxlevel = deepest) -> MultiLevelSet

Return a mixed-level representation of the target. Supply exactly one of
`level` and `maxcells`; invalid combinations raise `ArgumentError`.

`level` fixes the finest level. Its expanded membership includes every
intersecting cell at that level and equals that set on congruent systems.
The emitted polygons need not cover the same region as their descendants.

`maxcells` is a refinement budget, not an unconditional maximum. The initial
coarsest-cell seed is returned whole if it already exceeds the budget.
Otherwise `length(result) <= maxcells`. `maxcells < 1` raises `ArgumentError`.
Set `maxlevel` with this mode to limit depth, especially for small targets.

On HEALPix, S2, and ISEA4R, the budget result covers the target and represents
all intersecting leaves at its reference level. IGeo7, H3, and A5 have no such
budget-mode guarantee: both polygon and leaf coverage can miss part of the target.
Increasing a budget does not turn empirical error measurements into a contract.

The reference level is the requested `level`, or the deepest level reached in
budget mode. It is the default for expansion and `CellLookup` construction.
[`level_ranges`](@ref) requires sorted subtrees; A5 does not support that operation.
`[cell_geometry(set, i) for i in 1:ncells(set)]` displays chosen members, and
[`iscontained`](@ref) reports cells proven to fit inside the target.

See [Multi-order coverage](@ref) for a worked comparison of the two modes.
"""
query(sys::AbstractHierarchicalGridSystem, coverage::MultiOrderCoverage;
    level::Union{Integer,Nothing}=nothing, maxcells::Union{Integer,Nothing}=nothing,
    maxlevel::Union{Integer,Nothing}=nothing) =
    _multi_order_query(sys, coverage.target, level, maxcells, maxlevel)

# One place where the two modes are told apart, so that both entry points give
# the same errors for the same keyword combinations.
function _multi_order_query(sys::AbstractHierarchicalGridSystem, target_value,
        level_kw, maxcells, maxlevel)
    if level_kw !== nothing
        maxcells === nothing || throw(ArgumentError(
            "`level` and `maxcells` are the two modes of a multi-order coverage and " *
            "cannot both be given: `level` refines to a fixed depth, `maxcells` " *
            "spends a cell budget"))
        maxlevel === nothing || throw(ArgumentError(
            "`maxlevel` bounds the budget traversal and belongs with `maxcells`; " *
            "in `level` mode the level is the bound"))
        return _multi_order(sys, target_value, Int(level_kw))
    end
    maxcells === nothing && throw(ArgumentError(
        "a multi-order coverage needs one of `level` (refine to a fixed depth) or " *
        "`maxcells` (spend a cell budget)"))
    cap = maxlevel === nothing ? last(levels(sys)) : Int(maxlevel)
    return _multi_order_budget(sys, target_value, Int(maxcells), cap)
end

# The keyword `level` shadows the `level` function, so the whole traversal
# lives here, where the maximum depth is a plain positional `Int`.
function _multi_order(sys::AbstractHierarchicalGridSystem, target_value, maxlevel::Int)
    maxlevel in levels(sys) || throw(ArgumentError(
        "level $maxlevel is outside $(typeof(sys))'s levels $(levels(sys))"))
    target = _query_target(target_value)
    cells = first(cellidtypes(sys))[]
    # Parallel to `cells`: `true` exactly where `Within` was asked and held.
    # Emissions at `maxlevel` are never asked, so `false` there means unproven,
    # not outside. `iscontained` documents the asymmetry.
    contained = BitVector()
    # One grid per level, built once: `levelgrid` is cheap but not free.
    top = first(levels(sys))
    grids = [levelgrid(sys, l) for l in top:maxlevel]
    for c in rootcells(sys)
        _coverage_visit!(cells, contained, sys, target, c, maxlevel, grids, top)
    end
    return _sorted_cell_set(sys, cells, contained, maxlevel)
end

function _coverage_visit!(cells, contained, sys, target, c, maxlevel::Int, grids, top::Int)
    # Only `descendant_extent` may prune descent — child geometry can overhang its
    # parent; exact cell geometry decides emission only. The one-distance cap
    # test runs before the boundary-arc proof, keeping the traversal
    # output-sensitive on a loose or whole-sphere cap.
    extent = descendant_extent(sys, c)
    Extents.intersects(target.cap, extent) || return nothing
    _subtree_outside(target, extent) && return nothing
    lc = level(c)
    grid = grids[lc-top+1]
    meets = _matches(DE9IM.Intersects(nothing), target, grid, c)
    if lc >= maxlevel
        # Emitted to cover, and flagged unproven WITHOUT asking `Within`: many
        # of these cells do fit, and asking costs one ~48 KB call per boundary
        # cell to label cells the traversal is done with. See `iscontained`.
        meets && (push!(cells, c); push!(contained, false))
        return nothing
    end
    # Containment is asked only of a cell already known to meet the target: it
    # is the expensive predicate, and it has no fast path of its own.
    if meets && _matches(DE9IM.Within(nothing), target, grid, c)
        push!(cells, c)                      # entirely inside: emit whole
        push!(contained, true)
        return nothing
    end
    for child in children(sys, c)
        _coverage_visit!(cells, contained, sys, target, child, maxlevel, grids, top)
    end
    return nothing
end


# The coverage traversals emit an antichain by construction (a cell is either
# emitted or descended into, never both), so the O(n) check is skipped.
_sorted_cell_set(sys::AbstractHierarchicalGridSystem, cells::Vector, contained::BitVector,
        reference_level::Int) =
    MultiLevelSet(sys, cells; check=false, reference_level, contained)
