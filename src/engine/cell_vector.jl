# `CellVector` is a strictly ascending collection of cells from one system and
# level. It stores leaf-grid index windows and resolves ids on demand.
# DimensionalData's `CellLookup` delegates to this dependency-free collection.
#
# Both window representations support these mappings:
#
#   `leafindex(w, k)`    concatenation index -> leaf grid index
#   `windowindex(w, p)`  leaf grid index -> concatenation index or `nothing`
# ---------------------------------------------------------------------------

# Parallel vectors allow both searches to use `searchsortedfirst` without
# deriving range endpoints for each lookup.
struct RangeWindows <: AbstractVector{Int}
    starts::Vector{Int}
    stops::Vector{Int}
    offsets::Vector{Int}     # offsets[j] = cells in windows 1:j
end

struct IndexWindows <: AbstractVector{Int}
    indices::Vector{Int}   # sorted, strictly ascending
end

const CellWindows = Union{RangeWindows,IndexWindows}

Base.size(w::RangeWindows) = (isempty(w.offsets) ? 0 : @inbounds(w.offsets[end]),)
Base.size(w::IndexWindows) = size(w.indices)
Base.IndexStyle(::Type{<:CellWindows}) = Base.IndexLinear()
Base.@propagate_inbounds function Base.getindex(w::CellWindows, k::Int)
    @boundscheck checkbounds(w, k)
    return leafindex(w, k)
end
GridInterface.is_strictly_ascending(::CellWindows) = true

nwindows(w::RangeWindows) = length(w.starts)
nwindows(w::IndexWindows) = length(w.indices)

@inline function leafindex(w::RangeWindows, k::Int)
    j = searchsortedfirst(w.offsets, k)
    base = j == 1 ? 0 : @inbounds w.offsets[j-1]
    return @inbounds w.starts[j] + (k - base) - 1
end

@inline leafindex(w::IndexWindows, k::Int) = @inbounds w.indices[k]

@inline function windowindex(w::RangeWindows, p::Int)
    j = searchsortedfirst(w.stops, p)
    j <= length(w.stops) || return nothing
    @inbounds start = w.starts[j]
    p >= start || return nothing
    base = j == 1 ? 0 : @inbounds w.offsets[j-1]
    return base + (p - start) + 1
end

@inline function windowindex(w::IndexWindows, p::Int)
    j = searchsortedfirst(w.indices, p)
    (j <= length(w.indices) && @inbounds(w.indices[j]) == p) || return nothing
    return j
end

leafindices(w::CellWindows) = (leafindex(w, k) for k in 1:length(w))

# Map a complete-level index interval to the contiguous logical window that a
# `CellVector` stores from it.  Tree descent asks this question for every child.
# Answering it from the run table avoids binary-searching decoded cell IDs where
# every comparison would itself decode a `CellVector` element.
@inline function subset_window_bounds(w::RangeWindows, lo::Int, hi::Int)
    lo <= hi || return (1, 0)
    first_run = searchsortedfirst(w.stops, lo)
    first_run <= length(w.stops) || return (length(w) + 1, length(w))
    @inbounds first_global = max(lo, w.starts[first_run])
    if first_global > hi
        @inbounds base = first_run == 1 ? 0 : w.offsets[first_run - 1]
        return (base + 1, base)
    end

    last_run = searchsortedlast(w.starts, hi)
    last_run >= first_run || return (1, 0)
    @inbounds last_global = min(hi, w.stops[last_run])

    @inbounds first_base = first_run == 1 ? 0 : w.offsets[first_run - 1]
    @inbounds last_base = last_run == 1 ? 0 : w.offsets[last_run - 1]
    @inbounds first_local = first_base + first_global - w.starts[first_run] + 1
    @inbounds last_local = last_base + last_global - w.starts[last_run] + 1
    return (first_local, last_local)
end

# A search of the windows in place of one over the indices they stand for.
Base.searchsortedfirst(w::IndexWindows, p::Integer) = searchsortedfirst(w.indices, p)
function Base.searchsortedfirst(w::RangeWindows, p::Integer)
    j = searchsortedfirst(w.stops, p)
    base = j == 1 ? 0 : @inbounds w.offsets[j-1]
    return j > length(w.stops) ? base + 1 : base + max(0, Int(p) - @inbounds(w.starts[j])) + 1
end

@inline function subset_window_bounds(w::IndexWindows, lo::Int, hi::Int)
    lo <= hi || return (1, 0)
    return (searchsortedfirst(w.indices, lo), searchsortedlast(w.indices, hi))
end

# Classify how much of the leaf block `lo:hi` is stored. Both representations
# inspect the first entry that reaches `lo`:
#
#   * nothing reaches `lo`, or the first thing that does starts past `hi` — the
#     block is empty of stored cells;
#   * that one run covers the whole block — the block is stored entire, and it
#     takes only one run to say so because runs are maximal and disjoint;
#   * anything else — the block is partly stored, which is all the walk needs.
#
# For `IndexWindows`, strict ascent makes the block complete exactly when
# the entry `hi - lo` slots later is `hi`.
@inline function span_windows(w::RangeWindows, lo::Int, hi::Int)
    j = searchsortedfirst(w.stops, lo)
    j <= length(w.stops) || return _SPAN_NONE
    @inbounds start = w.starts[j]
    start > hi && return _SPAN_NONE
    (start <= lo && @inbounds(w.stops[j]) >= hi) && return _SPAN_ALL
    return _SPAN_SOME
end

@inline function span_windows(w::IndexWindows, lo::Int, hi::Int)
    j = searchsortedfirst(w.indices, lo)
    j <= length(w.indices) || return _SPAN_NONE
    @inbounds p = w.indices[j]
    p > hi && return _SPAN_NONE
    if p == lo
        k = j + (hi - lo)
        (k <= length(w.indices) && @inbounds(w.indices[k]) == hi) &&
            return _SPAN_ALL
    end
    return _SPAN_SOME
end

# Runs are stored maximally, so equal `RangeWindows` have identical boundaries.
# Set operations normalize their output to preserve this invariant.
Base.:(==)(a::RangeWindows, b::RangeWindows) =
    a.starts == b.starts && a.stops == b.stops

# Compare logical indices when the window representations differ.
Base.:(==)(a::CellWindows, b::CellWindows) =
    length(a) == length(b) && all(((x, y),) -> x == y, zip(leafindices(a), leafindices(b)))

_empty_windows() = RangeWindows(Int[], Int[], Int[])

function _range_windows(ranges)
    starts, stops, offsets = Int[], Int[], Int[]
    total = 0
    for r in ranges
        isempty(r) && continue
        push!(starts, first(r))
        push!(stops, last(r))
        total += length(r)
        push!(offsets, total)
    end
    return RangeWindows(starts, stops, offsets)
end

# Run-compress sorted indices and keep the smaller representation. A range
# uses three integers; an explicit index uses one.
function _windows(indices::Vector{Int})
    isempty(indices) && return _empty_windows()
    runs = 1
    for i in 2:length(indices)
        @inbounds indices[i] > indices[i-1] || throw(ArgumentError(
            "leaf indices must be strictly ascending, got $(indices[i-1]) " *
            "then $(indices[i]) at index $i"))
        @inbounds indices[i] == indices[i-1] + 1 || (runs += 1)
    end
    3 * runs <= length(indices) || return IndexWindows(indices)
    starts = Vector{Int}(undef, runs)
    stops = Vector{Int}(undef, runs)
    offsets = Vector{Int}(undef, runs)
    j = 1
    @inbounds starts[1] = indices[1]
    for i in 2:length(indices)
        @inbounds if indices[i] != indices[i-1] + 1
            stops[j] = indices[i-1]
            offsets[j] = i - 1
            j += 1
            starts[j] = indices[i]
        end
    end
    @inbounds stops[runs] = indices[end]
    @inbounds offsets[runs] = length(indices)
    return RangeWindows(starts, stops, offsets)
end

# --- the two shapes, read as intervals -------------------------------------
#
# Set operations convert both representations to intervals. An explicit
# index becomes a one-cell interval.

intervals(w::RangeWindows) =
    [(@inbounds(w.starts[j]), @inbounds(w.stops[j])) for j in eachindex(w.starts)]

intervals(w::IndexWindows) = [(p, p) for p in w.indices]

# Convert sorted intervals to maximal windows without expanding ranges merely
# to choose a representation.
function _windows_from_intervals(ivs::Vector{Tuple{Int,Int}})
    isempty(ivs) && return _empty_windows()
    merged = Tuple{Int,Int}[]
    for (lo, hi) in ivs
        if !isempty(merged) && lo <= last(merged)[2] + 1
            merged[end] = (last(merged)[1], max(last(merged)[2], hi))
        else
            push!(merged, (lo, hi))
        end
    end
    total = sum(hi - lo + 1 for (lo, hi) in merged)
    if 3 * length(merged) <= total
        n = length(merged)
        starts, stops, offsets = Vector{Int}(undef, n), Vector{Int}(undef, n), Vector{Int}(undef, n)
        acc = 0
        for (j, (lo, hi)) in enumerate(merged)
            starts[j] = lo
            stops[j] = hi
            acc += hi - lo + 1
            offsets[j] = acc
        end
        return RangeWindows(starts, stops, offsets)
    end
    indices = Vector{Int}(undef, total)
    k = 0
    for (lo, hi) in merged, p in lo:hi
        indices[k+=1] = p
    end
    return IndexWindows(indices)
end

# ===========================================================================
# The vector
# ===========================================================================

"""
    CellVector(set::MultiLevelSet; level = set's reference level)
    CellVector(grid)
    CellVector(sys, level, ids::AbstractVector)

A read-only `AbstractVector` of canonical cell IDs at one level of one system,
or of one grid that has no system.
`cv[i]` returns an ID; [`localindex`](@ref DGG.localindex)`(cv, cell)` returns its index or
`nothing`. `collect(cv)` creates an ordinary vector. `CellVector(cv)` returns
`cv` unchanged.

The explicit-ID form requires strictly ascending IDs and validates their level.
The grid form accepts complete levels, [`PartialGrid`](@ref) regions, and any
other GridInterface grid or `GridInterface.Subset`, whose cells are named by its
own `cell_id`: a plain index for a grid that declares no ids.
The mixed-level form expands hierarchy membership at the requested level;
that membership can differ from the union of the original cell polygons.

Use [`CellLookup`](@ref DiscreteGlobalGrids.CellLookups.CellLookup)`(cv)` for a `Cells` dimension, `PartialGrid(cv)` for
a grid view, and [`cellset`](@ref)`(cv)` to inspect its recorded source.
Store field values in the same order as `cv`.

IDs are stored as compressed index windows where possible. Storage can still
grow to one index per cell, and A5 expansion visits every descendant.
See [Collection and traversal contracts](@ref) for costs and implementation details.
"""
struct CellVector{ID,W<:CellWindows,G,B} <: AbstractCellVector{ID}
    windows::W
    grid::G                  # the complete grid the windows index
    backing::B               # what it was built from, or `nothing` when derived
end

# A `CellVector` stores complete-grid index runs. Tree descent reads them
# directly: a generic `searchsorted*` over the logical vector would pay a second
# binary search per comparison.
@inline function Hierarchy._key_window(w::CellWindows, sys, ref::Int, r, lo::Int, hi::Int)
    a, b = subset_window_bounds(w, Int(first(r)), Int(last(r)))
    return (max(a, lo), min(b, hi))
end

function CellVector(windows::CellWindows, grid, backing)
    ID = first(cellidtypes(grid))
    return CellVector{ID,typeof(windows),typeof(grid),typeof(backing)}(
        windows, grid, backing)
end

# Convert the shadowing `level` keyword to a positional `Int` internally.
CellVector(set::MultiLevelSet; level::Integer=set.reference_level) =
    _cellvector(set, Int(level))

function _cellvector(set::MultiLevelSet, l::Int)
    sys = system(set)
    grid = levelgrid(sys, l)
    w = has_sorted_subtrees(sys) ?
        _range_windows(level_ranges(set, l)) :
        _windows(_selection_indices(set, grid, l))
    return CellVector(w, grid, set)
end

# Selection mode sorts leaf indices because sibling descendant lists need not
# concatenate in canonical order.
function _selection_indices(set::MultiLevelSet, grid, l::Int)
    sys = system(set)
    out = Int[]
    for c in cell_ids(set)
        level(c) <= l || throw(ArgumentError(
            "cannot expand to level $l: the set contains a level-$(level(c)) cell"))
        for d in descendants(sys, c, l)
            p = globalindex(grid, d)
            p === nothing && throw(ArgumentError(
                "descendant $d of $c is not a cell of levelgrid($sys, $l)"))
            push!(out, p)
        end
    end
    return sort!(out)
end

# The grid whose indices name `grid`'s cells across every subset of it: the
# complete level, or a grid with no level itself.
_complete_grid(grid) =
    level(grid) === nothing ? grid : levelgrid(system(grid), level(grid))

function CellVector(x)
    grid = GridInterface.gridify(x)
    complete = _complete_grid(grid)
    return CellVector(_grid_windows(grid, complete), complete, grid)
end

CellVector(sys::AbstractHierarchicalGridSystem, l::Integer, ids::AbstractVector) =
    CellVector(PartialGrid(sys, l, ids))

CellVector(cv::CellVector) = cv

CellVector(s::GridInterface.Subset) = CellVector(parent(s))[parentindices(s)]
CellVector(grid::PartialGrid) = CellVector(_cell_windows(grid.cells), parent(grid), grid)

# The windows of a subset's indices, which are its own when it was built from some.
_cell_windows(cells::CellWindows) = cells
_cell_windows(cells::AbstractUnitRange{Int}) = _range_windows((cells,))
_cell_windows(cells::AbstractVector{Int}) = _windows(convert(Vector{Int}, cells))

# What `PartialGrid(sys, level, cv)` stores.
function _level_indices(complete, cv::CellVector)
    _same_grid(cv, complete) || throw(ArgumentError("$cv is not a vector of cells of $complete"))
    return cv.windows
end

# A complete level occupies indices `1:ncells`; proper subsets are resolved
# cell by cell.
function _grid_windows(grid, complete)
    n = ncells(grid)
    n == ncells(complete) && return _range_windows((1:n,))
    return _windows(_grid_indices(grid, complete))
end

function _grid_indices(grid, complete)
    out = Vector{Int}(undef, ncells(grid))
    for i in eachindex(out)
        c = cell_id(grid, i)
        p = globalindex(complete, c)
        p === nothing && throw(ArgumentError(
            "$c is not a cell of $complete"))
        out[i] = p
    end
    return out
end

# Derived subsets keep the complete grid but replace provenance with a
# lazily constructed `PartialGrid`.
_derive(cv::CellVector, w::CellWindows) = CellVector(w, cv.grid, nothing)

# A `CellVector` IS the region container, so `region` is the identity on it.
DGG.region(cv::CellVector) = cv

windows(cv::CellVector) = cv.windows

# --- the collection surface ------------------------------------------------

Base.size(cv::CellVector) = (length(cv.windows),)
Base.IndexStyle(::Type{<:CellVector}) = Base.IndexLinear()

Base.@propagate_inbounds function Base.getindex(cv::CellVector, k::Int)
    @boundscheck checkbounds(cv, k)
    return cell_id(cv.grid, leafindex(cv.windows, k))
end

# Immutable, so the whole-vector slice is the vector rather than a copy of it.
Base.getindex(cv::CellVector, ::Colon) = cv

# Ascending unique indices remain windowed; permutations, repetitions, and
# reversals return an ordinary materialized vector.
#
# `AbstractVector`, not `AbstractArray`: indexing an array by a
# higher-dimensional index returns something of the INDEX's shape, and a window
# set has no shape to give back. Narrowing here lets `cv[matrix]` fall through
# to Base's generic, which answers with a matrix of ids — so the answer's shape
# no longer depends on whether the index happened to be ascending.
Base.getindex(cv::CellVector, idx::AbstractVector{<:Integer}) = _subset(cv, idx)

# Resolve the method ambiguity with SmallCollections vector indexing.
Base.getindex(cv::CellVector,
    i::SmallCollections.AbstractFixedOrSmallOrPackedVector{<:Integer}) = _subset(cv, i)

# Handle boolean masks inside `_subset` because `Bool <: Integer`. Validate axes
# before `findall` so masks with the wrong length or rank throw `BoundsError`.
function _subset(cv::CellVector, mask::AbstractArray{Bool})
    axes(mask) == axes(cv) || throw(BoundsError(cv, (mask,)))
    return _subset(cv, findall(mask))
end

function _subset(cv::CellVector, idx::AbstractArray{<:Integer})
    n = length(cv)
    indices = Vector{Int}(undef, length(idx))
    ascending = true
    for (j, k) in enumerate(idx)
        1 <= k <= n || throw(BoundsError(cv, (idx,)))
        indices[j] = leafindex(cv.windows, Int(k))
        j > 1 && indices[j] <= indices[j-1] && (ascending = false)
    end
    ascending || return [cv[Int(k)] for k in idx]
    return _derive(cv, _windows(indices))
end

# Ascending leaf-grid indices imply ascending canonical ids.

# Whether two collections index one complete grid, so that their windows compare.
_same_grid(a, b) = level(a) === nothing ? a.grid == b.grid :
                   system(a) == system(b) && level(a) == level(b)

_same_grid(cv::CellVector, complete::LevelGrid) = cv.grid == complete

# One grid and equal logical windows imply elementwise equality.
Base.:(==)(a::CellVector, b::CellVector) = _same_grid(a, b) && a.windows == b.windows

# --- what the vector is, in this package's own vocabulary ------------------

"""
    system(cv::CellVector)

The grid system the vector's cells are named in, or `nothing` when its grid has none.
"""
system(cv::CellVector) = system(cv.grid)

# A subset can only lose neighbours from the complete system's one-ring, so
# the system-wide bound remains valid for every compressed collection shape.
maxneighbors(cv::CellVector, connectivity::Connectivity) =
    maxneighbors(cv.grid, connectivity)
maxneighbors(cv::CellVector) = maxneighbors(cv, Vertex())

"""
    level(cv::CellVector) -> Union{Int,Nothing}

The one level every cell in the vector sits at, or `nothing` when its grid has none.
"""
level(cv::CellVector) = level(cv.grid)

"""
    cellset(cv::CellVector)
    cellset(lk::CellLookup)

Return the [`MultiLevelSet`](@ref) or grid used to build the collection.

A collection *derived* from another one, by indexing or by [`covering`](@ref),
has no such origin and reports the [`PartialGrid`](@ref) describing it instead,
or a `GridInterface.Subset` when its grid has no system.

For [`CellLookup`](@ref DiscreteGlobalGrids.CellLookups.CellLookup),
`Base.parent` returns the logical values as a [`CellVector`](@ref).
"""
cellset(cv::CellVector) = _origin(cv, cv.backing)

# Dispatch on the backing value to distinguish `Nothing` without ambiguous
# partially specified `CellVector` parameter bounds.
_origin(::CellVector, backing) = backing
_origin(cv::CellVector, ::Nothing) = GridInterface.gridify(cv)

# A subset's storage is carved out of a complete level, so its global index is
# that level's — the number two different subsets of one level agree on.
function globalindex(cv::CellVector, c::CellName)
    i = globalindex(cv.grid, c)
    return i === nothing || windowindex(cv.windows, i) === nothing ? nothing : i
end

"""
    localindex(cv::CellVector, c) -> Union{Int,Nothing}

Local index of a cell in the vector, or `nothing` when the vector does not hold
it — including when `c` is at another level. The inverse of `cv[k]`, and the
half of the bijection every selection ends at. A point's local index is
[`cellat`](@ref)`(cv, p)`.
"""
localindex(cv::CellVector, c::AbstractCellID) = _windowed_index(cv, c)
localindex(cv::CellVector, c::Integer) = _windowed_index(cv, c)

function _windowed_index(cv::CellVector, c)
    p = globalindex(cv.grid, c)
    p === nothing && return nothing
    return windowindex(cv.windows, p)
end

"""
    cellat(cv::CellVector, p::GO.UnitSphericalPoint) -> Union{Int,Nothing}
    cellat(cv::CellVector, lon::Real, lat::Real)

The local index in `cv` of the cell containing the point, or `nothing` when the
point falls outside the cells the vector holds: the one-call form of "where in
my data does this point land". Same contract as [`cellat`](@ref) on a grid,
restricted to the vector: a point inside the level grid but outside this vector
answers `nothing` rather than naming a cell that is not here. The cell is
`cv[cellat(cv, p)]`; degrees for the `(lon, lat)` method, as everywhere else.
"""
function cellat(cv::CellVector, p::GO.UnitSphericalPoint)
    # `cv.grid`'s index is the global index the windows are written in.
    i = cellat(cv.grid, p)
    i === nothing && return nothing
    return windowindex(cv.windows, i)
end

cellat(cv::CellVector, lon::Real, lat::Real) = cellat(cv, unit_point(lon, lat))

# Membership uses the O(log(number of windows)) inverse index search.
Base.in(c::CellName, cv::CellVector) = localindex(cv, c) !== nothing

# Classify a complete-grid index block directly from the windows.
subset_span(cv::CellVector, lo::Int, hi::Int) = span_windows(cv.windows, lo, hi)

"""
    PartialGrid(cv::CellVector) -> PartialGrid

The grid whose index `k` is `cv[k]`, so data indexed by the vector needs no
permutation. It is O(1): the grid stores the vector's own windows.

A vector built from a `PartialGrid` returns that grid, root included. Other
vectors return an unrooted grid because their windows do not identify an
ancestor.
"""
PartialGrid(cv::CellVector) = _partial_grid(cv, cv.backing)
_partial_grid(::CellVector, grid::PartialGrid) = grid
_partial_grid(cv::CellVector, backing) = GridInterface.Subset(cv.grid, cv.windows)

"""
    GridInterface.gridify(cv::CellVector) -> grid

The grid whose cell `k` is `cv[k]`: the [`PartialGrid`](@ref) of `cv`. When its
grid has no system, that grid itself or a `GridInterface.Subset` of it.
"""
function GridInterface.gridify(cv::CellVector)
    level(cv) === nothing || return PartialGrid(cv)
    length(cv) == ncells(cv.grid) && return cv.grid
    return GridInterface.Subset(cv.grid, _leaf_indices(cv.windows))
end

# Every global index the windows hold, ascending.
_leaf_indices(w::CellWindows) = Int[p for (lo, hi) in intervals(w) for p in lo:hi]

# One search of the windows, where GridInterface's would be a search and a read.
function localindex(grid::PartialGrid{<:Any,<:CellWindows}, c::AbstractCellID)
    i = localindex(parent(grid), c)
    return i === nothing ? nothing : windowindex(grid.cells, i)
end

# --- selecting a region ----------------------------------------------------

"""
    covering(cv::CellVector, target) -> CellVector

The cells of `cv` that the multi-order coverage ([`MultiLevelSet`](@ref)) of `target` names, at
`cv`'s own level — the region selector, as a `CellVector` again, so what a
subset *stores* is windows rather than an id vector.

`target` is anything [`query`](@ref) accepts: a GeoInterface geometry, an
`Extents.Extent` in lon/lat degrees, or a `GO.UnitSpherical.SphericalCap`.

```julia
cv    = CellVector(MultiLevelSet(sys, canton; level = 9))
basin = covering(cv, watershed)          # a CellVector again
data[covering_indices(cv, watershed)]    # the same selection as indices
```

[`covering_indices`](@ref) is the index-space form, for indexing a data
array laid out against `cv`. This is what the `DimensionalData` selector
[`Covering`](@ref DiscreteGlobalGrids.CellLookups.Covering) is spelled as
outside `DimensionalData`.

Selection visits each leaf named by the coverage, even though the result is
stored compactly. Select at the level being read to avoid unnecessary expansion.

This operation uses fixed-level coverage at `level(cv)`. Within `cv`, its
result includes the cells meeting `target`; noncongruent refinement can add
extra cells. With congruent refinement the selection equals intersection.
These are fixed-level guarantees, not guarantees for a `maxcells` query.
"""
covering(cv::CellVector, target) =
    _derive(cv, _windows(_covering_leafindices(cv, target)))

"""
    covering_indices(cv::CellVector, target) -> Vector{Int}

The indices in `cv` of the cells [`covering`](@ref) selects, ascending — for
indexing a data array laid out against `cv` without building the sub-vector.

`covering(cv, target)` and `cv[covering_indices(cv, target)]` name the same
cells; this form is the one a cube's `getindex` needs, and is what the
[`Covering`](@ref DiscreteGlobalGrids.CellLookups.Covering) selector resolves
to.
"""
function covering_indices(cv::CellVector, target)
    out = Int[]
    w = cv.windows
    _each_leaf_index(cv, target) do p
        k = windowindex(w, p)
        k === nothing || push!(out, k)
    end
    return issorted(out) ? out : sort!(out)
end

"""
    predicate_indices(cv::CellVector, pred) -> Vector{Int}

The indices in `cv` of the cells that satisfy `pred` at `cv`'s level, ascending
— `cell_ids(system(cv), pred; level = level(cv))` intersected with `cv`, answered
in index space so a data array laid out against `cv` can be indexed by it.

`pred` is any predicate [`query`](@ref) implements, over any target it accepts;
`cv[predicate_indices(cv, Within(cap))]` names the cells of `cv` lying wholly
inside `cap`. This is what a predicate used as a [`Cells`](@ref DiscreteGlobalGrids.CellLookups.Cells) selector
resolves to. Unlike [`covering_indices`](@ref), the answer is exact: it
inherits no over-covering from a coverage.
"""
function predicate_indices(cv::CellVector, pred::QueryPredicate)
    out = Int[]
    for c in cell_ids(cv.grid, pred)
        k = localindex(cv, c)
        k === nothing || push!(out, k)
    end
    return issorted(out) ? out : sort!(out)
end

function _covering_leafindices(cv::CellVector, target)
    out = Int[]
    w = cv.windows
    _each_leaf_index(cv, target) do p
        windowindex(w, p) === nothing || push!(out, p)
    end
    return issorted(out) ? out : sort!(out)
end

# A system's coverage: ranges for sorted subtrees and explicit descendants
# otherwise. A grid with no system queries its own cells.
function _each_leaf_index(f, cv::CellVector, target)
    sys, l = system(cv), level(cv)
    if l === nothing
        foreach(f, _query(cv.grid, DE9IM.Intersects(target)))
    elseif has_sorted_subtrees(sys)
        for r in level_ranges(MultiLevelSet(sys, target; level=l), l), p in r
            f(p)
        end
    else
        foreach(f, _selection_indices(MultiLevelSet(sys, target; level=l), cv.grid, l))
    end
    return nothing
end

# --- set arithmetic over the windows ---------------------------------------
#
# `intersect` preserves the left operand's ascending order; `issubset` performs
# a set comparison. Both run in O(number of windows).
#
# Across different systems or levels, only an empty left vector is a subset.
# `intersect` throws because no result system and level can be selected.
#
# `union` is not specialized because Base preserves first-appearance order,
# which need not be ascending for two ascending operands.

function _same_space(a::CellVector, b::CellVector, verb::AbstractString)
    system(a) == system(b) || throw(ArgumentError(
        "cannot $verb cell vectors from $(typeof(system(a))) and $(typeof(system(b)))"))
    level(a) == level(b) || throw(ArgumentError(
        "cannot $verb cell vectors at levels $(level(a)) and $(level(b))"))
    _same_grid(a, b) || throw(ArgumentError(
        "cannot $verb cell vectors of $(a.grid) and $(b.grid)"))
    return nothing
end

function Base.intersect(a::CellVector, b::CellVector)
    _same_space(a, b, "intersect")
    return _derive(a, _windows_from_intervals(_intersect_intervals(a.windows, b.windows)))
end

function _intersect_intervals(x::CellWindows, y::CellWindows)
    A, B = intervals(x), intervals(y)
    out = Tuple{Int,Int}[]
    i = j = 1
    while i <= length(A) && j <= length(B)
        lo = max(A[i][1], B[j][1])
        hi = min(A[i][2], B[j][2])
        lo <= hi && push!(out, (lo, hi))
        A[i][2] < B[j][2] ? (i += 1) : (j += 1)
    end
    return out
end

function Base.issubset(a::CellVector, b::CellVector)
    _same_grid(a, b) || return isempty(a)
    B = intervals(b.windows)
    j = 1
    for (lo, hi) in intervals(a.windows)
        while j <= length(B) && B[j][2] < lo
            j += 1
        end
        (j <= length(B) && B[j][1] <= lo && hi <= B[j][2]) || return false
    end
    return true
end

# --- show ------------------------------------------------------------------

Base.show(io::IO, cv::CellVector) =
    print(io, "CellVector(", _gridbrief(cv), ", ncells=", length(cv), ", ",
        nwindows(cv.windows), cv.windows isa RangeWindows ? " windows)" : " indices)")

# The space a collection's cells are drawn from, in the words of `show`.
_gridbrief(cv::CellVector) = level(cv) === nothing ? nameof(typeof(cv.grid)) :
    string(nameof(typeof(system(cv))), ", level=", level(cv))

Base.show(io::IO, ::MIME"text/plain", cv::CellVector) = show(io, cv)
