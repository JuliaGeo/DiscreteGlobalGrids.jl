# ---------------------------------------------------------------------------
# Field requests: the per-neighbour quantities a sweep streams.
#
# A request is a tuple of `AbstractNeed`s, resolved once per cell against the
# single membership clip `_indexed` already produced. Every function here
# either dispatches on one need or walks the tuple with `map`/`Base.tail`, so
# a heterogeneous request stays inferable and the rings stay stack-allocated
# wherever the plain sweep's do.
# ---------------------------------------------------------------------------

"""
    AbstractNeed

One per-neighbour quantity a neighbourhood sweep streams: [`Cell`](@ref),
[`Value`](@ref) or [`Centroid`](@ref). A request also takes GridInterface's
three selectors as they are — [`LocalIndex`](@ref)`()`, [`GlobalIndex`](@ref)`()`
and [`CellID`](@ref)`{T}()` — the same instances `neighbors(grid, i, sel)` takes.

A tuple of these is the `needs` keyword of [`mapneighbors`](@ref) and
[`foreachneighbors`](@ref). The callback is then `f(center, rings)`, where
`center` holds one entry per need for the visited cell and `rings` holds one
ring per need — field-major, so `rings[j]` is need `j`'s value for every
clipped neighbour and slot `i` of every ring names the same neighbour.
"""
abstract type AbstractNeed end

"""
    Cell()

Request each neighbour's cell identity, in the system's canonical id scheme.
The ring's element type is the collection's own (`eltype(cv)`), and the
center entry is the visited cell. Put a [`CellID`](@ref) in `needs`
(`needs = (CellID{H3Cell}(),)`) to ask for the same cell in another scheme.
"""
struct Cell <: AbstractNeed end

# The selectors a request may hold besides an `AbstractNeed` are GridInterface's
# own, the instances `neighbors(grid, i, sel)` takes:
#
#   - `LocalIndex()`: each neighbour's index in the collection the caller
#     passed — the `CellVector`, or the cube's cell axis — not any chunk a
#     sweep splits it into. The `Int`s `localindex` answers with.
#   - `GlobalIndex()`: its index in the complete grid at the collection's
#     level, the `Int`s `globalindex` answers with. The two integer spaces
#     coincide on a complete grid and differ on every subset.
#   - `CellID{T}()`, `T` an id type listed in `cellidtypes(system(cv))`: the
#     same cell re-encoded, as `convertid` answers.
#
# They are GridInterface's types and cannot subtype `AbstractNeed`, so the
# request machinery is written against the union below. Each selector is a
# singleton instance, so a request tuple holding one is concretely typed and
# the sweep resolves it without a dynamic dispatch.
const Selector = Union{LocalIndex,GlobalIndex,CellID}
const Need = Union{AbstractNeed,Selector}

"""
    LocalIndex()

In a `needs` request, each neighbour's index in the collection the sweep was
called on: an `Int` in `1:length(cv)`, the number `localindex` answers with.
`needs = (Cell(), LocalIndex())`.

It names the collection the caller passed — the `CellVector`, or the cube's
cell axis — not any chunk a sweep splits it into. This is GridInterface's
`LocalIndex`, the selector `neighbors(grid, i, LocalIndex())` takes.
"""
LocalIndex

"""
    GlobalIndex()

In a `needs` request, each neighbour's index in the complete grid at the
collection's level: the `Int` `globalindex` answers with.
`needs = (GlobalIndex(),)`.

The local and global index spaces coincide on a complete grid and differ on
every subset. This is GridInterface's `GlobalIndex`, the selector
`neighbors(grid, i, GlobalIndex())` takes.
"""
GlobalIndex

"""
    CellID{T}()
    CellID(T)

In a `needs` request, each neighbour's id in scheme `T`, as `convertid`
answers: `needs = (CellID{H3Cell}(),)`. `T` is one of
`cellidtypes(system(cv))`; any other type is refused before the sweep starts.
[`Cell`](@ref)`()` asks for the canonical scheme without naming it.

This is GridInterface's `CellID`, the selector
`neighbors(grid, i, CellID{T}())` takes.
"""
CellID

# How a need is spelled back to the caller in a message.
_spell(::LocalIndex) = "LocalIndex()"
_spell(::GlobalIndex) = "GlobalIndex()"
_spell(::CellID{T}) where {T} = "CellID{$(T isa DataType ? nameof(T) : T)}()"
_spell(n) = repr(n)

"""
    Value(data::AbstractVector)

Request each neighbour's entry in `data`, which must be laid out against the
collection: index `k` of the vector is index `k` of the collection, so
`axes(data) == (Base.OneTo(length(cv)),)`. The ring's element type is
`eltype(data)`.

Any number of `Value`s may appear in one request, each with its own element
type; the sweep reads them all from the one membership clip it already made
for the cell.
"""
struct Value{A<:AbstractVector} <: AbstractNeed
    data::A
end

Value(x) = _need_vector(x)

"""
    Centroid()

Request each neighbour's `cell_centroid` on the unit sphere, as a
`GO.UnitSphericalPoint{Float64}`. Distances and bearings need a radius and
stay downstream of the sweep.

`Centroid()` is `Value(`[`cellfield`](@ref)`(cell_centroid, cv))` asked for by
name, and the two answer identically: the sweep gives each task a bounded
window over the field, keyed by local index, and computes an entry on its
first read inside that window. The values are exactly what `cell_centroid`
answers; what the window changes is how often it is called — about once per
cell wherever the visit order keeps neighbours close in local index, which
storage order and a locality-preserving `order` do and a random permutation
does not.

Spell the field out to hand the sweep what you have already computed:
`Value(cellfield(cell_centroid, cv; known = table))` for the whole
collection, read straight through with no window at all, or a cube over a
subset for the part of it you have.
"""
struct Centroid <: AbstractNeed end

# --- resolution ------------------------------------------------------------

# A request is resolved once, at the sweep's entry: every need that names a
# quantity rather than a place to read it becomes the `Value` of a field, and
# nothing below this line knows that centroids are special. The field is built
# here, once per sweep, and shared by every task — it is pure, so that is safe.
_resolve(::Centroid, cv::CellVector) = Value(cellfield(cell_centroid, cv))
_resolve(n::Need, ::CellVector) = n

_resolveneeds(needs::Tuple, cv::CellVector) = map(n -> _resolve(n, cv), needs)

# Each task reads through its own reader: a plain vector is its own, and a
# field gets the bounded window built inside that task from its range.
_taskneed(n::Value, r::UnitRange{Int}) = Value(_taskreader(n.data, r))
_taskneed(n::Need, ::UnitRange{Int}) = n

_taskneeds(needs::Tuple, r::UnitRange{Int}) = map(n -> _taskneed(n, r), needs)

# --- element types ---------------------------------------------------------

# The element type one need's ring carries, and the type of its center entry.
_needtype(::Cell, cv::CellVector) = eltype(cv)
_needtype(::LocalIndex, ::CellVector) = Int
_needtype(::GlobalIndex, ::CellVector) = Int
_needtype(::CellID{T}, ::CellVector) where {T} = T
_needtype(n::Value, ::CellVector) = eltype(n.data)

_centertype(needs::Tuple, cv::CellVector) =
    Tuple{map(n -> _needtype(n, cv), needs)...}

_ringstype(needs::Tuple, cv::CellVector, cap) =
    Tuple{map(n -> _ringtype(cap, _needtype(n, cv)), needs)...}

# --- per-need answers ------------------------------------------------------

# The visited cell, named by its local index `k` and its handle `c`.
@inline _center(::Cell, ::CellVector, k::Int, c::SubsetIndexedCell) = c.cell
@inline _center(::LocalIndex, ::CellVector, k::Int, c) = k
@inline _center(::GlobalIndex, cv::CellVector, k::Int, c) =
    globalindex(cv.grid, c)::Int
@inline _center(::CellID{T}, cv::CellVector, k::Int, c) where {T} =
    convertid(T, system(cv), c)
# Both names for the visited cell reach the reader: `k` is what it is keyed
# by, and `c.cell` is the cell a field would otherwise decode again.
@inline _center(n::Value, ::CellVector, k::Int, c::SubsetIndexedCell) = _read(n.data, k, c.cell)

# One ring slot, named by the clipped handle the sweep produced. The handle
# carries both of the neighbour's names — its local index, which is the key a
# field's reader is built on, so a neighbour and the visit that later lands on
# it share a slot, and the cell itself, which the clip already resolved.
@inline _slot(::Cell, ::CellVector, h::SubsetIndexedCell) = h.cell
@inline _slot(::LocalIndex, ::CellVector, h::SubsetIndexedCell) = h.index
@inline _slot(::GlobalIndex, cv::CellVector, h::SubsetIndexedCell) =
    globalindex(cv.grid, h.cell)::Int
@inline _slot(::CellID{T}, cv::CellVector, h::SubsetIndexedCell) where {T} =
    convertid(T, system(cv), h.cell)
@inline _slot(n::Value, ::CellVector, h::SubsetIndexedCell) =
    _read(n.data, h.index, h.cell)

# --- rings -----------------------------------------------------------------

# One need's answers for the whole clipped ring, in the container the capacity
# witness names — the same witness `_ringstype` derives the declared type from,
# so the ring the callback receives and the type the output was sized for
# cannot disagree. A declared bound keeps the row stack-allocated.
@inline function _ring(n::Need, cv::CellVector, nbrs, cap::Val)
    out = _newring(cap, _needtype(n, cv))
    for h in nbrs
        out = _pushring(out, _slot(n, cv, h))
    end
    return out
end

@inline function _ring(n::Need, cv::CellVector, nbrs, ::Nothing)
    out = Vector{_needtype(n, cv)}(undef, length(nbrs))
    for (i, h) in enumerate(nbrs)
        @inbounds out[i] = _slot(n, cv, h)
    end
    return out
end

# The two tuples the callback receives. `map` over the request, never a loop:
# the entries have different types and the tuple must stay inferable.
@inline _centers(needs::Tuple, cv::CellVector, k::Int, c) =
    map(n -> _center(n, cv, k, c), needs)

@inline _rings(needs::Tuple, cv::CellVector, nbrs, cap) =
    map(n -> _ring(n, cv, nbrs, cap), needs)

# --- validation ------------------------------------------------------------

@noinline _need_empty() = throw(ArgumentError(
    "needs must name at least one field, got ()"))

@noinline _need_kind(n) = throw(ArgumentError(
    "each entry of needs must be Cell(), LocalIndex(), GlobalIndex(), CellID{T}(), " *
    "Value(data) or Centroid() — got $(repr(n))$(_kind_hint(n))"))

# A lone request behind a missing comma is not a tuple. Name the value, not
# just its type, and spell the form that would have worked.
_tuple_hint(n::Need) = " — did you mean `($(_spell(n)),)`?"
_tuple_hint(n::Type) = _kind_hint(n)
_tuple_hint(_) = ""

@noinline _need_tuple(needs) = throw(ArgumentError(
    "needs must be a tuple of field requests, got $(repr(needs))" *
    _tuple_hint(needs)))

# A selector is an instance, so a bare type gets pointed at the one to write.
_kind_hint(::Type{LocalIndex}) = "; a selector is an instance, write `LocalIndex()`"
_kind_hint(::Type{GlobalIndex}) = "; a selector is an instance, write `GlobalIndex()`"
_kind_hint(::Type{T}) where {T<:AbstractCellID} =
    "; a selector is an instance, write `CellID{$(nameof(T))}()`"
_kind_hint(::Type{<:CellID}) = "; a selector is an instance, write `CellID{T}()`"
_kind_hint(_) = ""

@noinline _need_vector(x) = throw(ArgumentError(
    "Value takes one vector laid out on the collection's cell axis — index " *
    "k of the vector is index k of the collection — got a $(typeof(x))"))

@noinline _need_idtype(::Type{T}, cv::CellVector) where {T} = throw(ArgumentError(
    "the id type of a CellID in needs must be one the collection's system declares: " *
    "$(system(cv)) accepts $(join(cellidtypes(system(cv)), ", ")), " *
    "got $T"))

_checkneed(n::Value, cv::CellVector) =
    (_check_data(n.data, length(cv)); _checkover(n.data, cv))

# A stored vector says which cell an entry is for by its axis index alone, so
# the layout check above is the whole contract. A field also carries the
# collection it computes against, and a sweep reads it by local index: over
# any other collection those indices name other cells and every answer would
# be silently wrong. Identity settles it in one comparison for the field a
# sweep built itself; otherwise `CellVector`'s own equality does, which is
# system, level and window bounds — O(number of windows), and O(n) over leaf
# indices only when the two window representations differ.
_checkover(::AbstractVector, ::CellVector) = nothing
_checkover(a::CellField, cv::CellVector) =
    (a.cv === cv || a.cv == cv) ? nothing : _field_collection(a.cv, cv)

# Two collections of the same length are the case the layout check cannot
# see, so the message names the cells rather than the count.
_cvbrief(cv::CellVector) = isempty(cv) ? "no cells of $(system(cv)) level $(level(cv))" :
                           "$(length(cv)) cells of $(system(cv)) level " *
                           "$(level(cv)), $(cv[1]) to $(cv[end])"

@noinline _field_collection(from::CellVector, cv::CellVector) =
    throw(ArgumentError(
        "a cell field is read by local index, so it must be over the " *
        "collection being swept, and this one is not: the field is over " *
        "$(_cvbrief(from)); the sweep is over $(_cvbrief(cv))"))
# The scheme is checked here, before the sweep starts, rather than left to the
# first `convertid` call to fail on.
_checkneed(::CellID{T}, cv::CellVector) where {T} =
    T in cellidtypes(system(cv)) ? nothing : _need_idtype(T, cv)
_checkneed(::Need, ::CellVector) = nothing
_checkneed(n, ::CellVector) = _need_kind(n)

# Recursion, not iteration: the entries have different types.
_checkeach(::Tuple{}, ::CellVector) = nothing
_checkeach(needs::Tuple, cv::CellVector) =
    (_checkneed(first(needs), cv); _checkeach(Base.tail(needs), cv))

_checkneeds(needs::Tuple, cv::CellVector) = _checkeach(needs, cv)
_checkneeds(::Tuple{}, ::CellVector) = _need_empty()
_checkneeds(needs, ::CellVector) = _need_tuple(needs)

# --- entry points ----------------------------------------------------------

# The `needs` half of `mapneighbors`/`foreachneighbors`; the `nothing` half is
# in neighborhood.jl, and `needs = nothing` reaches it by dispatch.
function _mapneighbors(f::F, cv::CellVector, needs, order, threaded,
        connectivity::Connectivity, nb::Neighborhood) where {F}
    # Check what the caller wrote, then resolve it: an error names the request
    # the caller made, not the field it would have become.
    _checkneeds(needs, cv)
    rn = _resolveneeds(needs, cv)
    cap = _capacity(cv.grid, nb, connectivity)
    T = Base.promote_op(f, _centertype(rn, cv), _ringstype(rn, cv, cap))
    outs = _outputs(T, length(cv))
    return _mapstore!(f, outs, cv, rn, connectivity, nb, order,
        GOCore.booltype(threaded), cap)
end

# Built after the output container type is known, like the other `_mapstore!`s.
# The callback is built once per task rather than once per sweep, so the
# readers it closes over belong to that task alone.
function _mapstore!(f::F, outs::O, cv::CellVector, needs::Tuple,
        conn::Connectivity, nb::Neighborhood, order, thr,
        cap::CAP) where {F,O,CAP}
    _runeach!(cv, conn, nb, order, thr, cap) do r
        tn = _taskneeds(needs, r)
        (k, c, nbrs) -> _store!(outs, k,
            f(_centers(tn, cv, k, c), _rings(tn, cv, nbrs, cap)))
    end
    return outs
end

# Which visited cells the callback is called for. A sweep over one chunk of a
# larger axis computes rings for the chunk's halo too — those cells are read to
# complete the owned cells' rings, and their own rings are incomplete — and a
# callback that runs for its effects has no result to discard afterwards, so
# the chunk route hands its owned range down here. Every other caller visits
# every cell, through a singleton the branch folds away against, so the plain
# sweep keeps its zero-allocation shape.
struct _EveryCell end

@inline (::_EveryCell)(::Int) = true

function _foreachneighbors(f::F, cv::CellVector, needs, order, threaded,
        connectivity::Connectivity, nb::Neighborhood,
        keep::K=_EveryCell()) where {F,K}
    _checkneeds(needs, cv)
    rn = _resolveneeds(needs, cv)
    # One capacity witness for the whole sweep: the clip, the rings it feeds
    # and the ring type all come from this value.
    cap = _capacity(cv.grid, nb, connectivity)
    _runeach!(cv, connectivity, nb, order, GOCore.booltype(threaded), cap) do r
        tn = _taskneeds(rn, r)
        (k, c, nbrs) -> (keep(k) && f(_centers(tn, cv, k, c),
            _rings(tn, cv, nbrs, cap)); nothing)
    end
    return nothing
end
