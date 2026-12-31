# The stored cell axis and the chunk manifest a read is planned against.
#
# One shape, three backings. The axis is always an `AbstractVector` of typed
# cell ids; what differs is where element `k` comes from:
#
#   ranges   -> rank/select arithmetic over the stored intervals   (no IO)
#   implicit -> rank/select arithmetic over the whole level        (no IO)
#   dense    -> one cached chunk of the stored id array            (one read)
#
# The manifest is the single source of truth about the chunk grid: per chunk the
# first id, the last id, and the length. Selection is two-level — binary search
# the manifest to name the one chunk an id could be in, then search inside it —
# so resolving a selector costs at most one chunk, never a scan.

"""
    ChunkedLookups

The lazy cube axis of a DGGS store: [`ChunkManifest`](@ref),
[`ChunkedCellVector`](@ref DiscreteGlobalGrids.ChunkedLookups.ChunkedCellVector), and the `DimensionalData` lookup over them,
[`ChunkedCellLookup`](@ref DiscreteGlobalGrids.ChunkedLookups.ChunkedCellLookup).

Where `CellLookup` compresses a cell set into index windows it computes
ids from, this lookup describes a set someone else has already written down,
chunk by chunk, and resolves selectors without reading more of it than the one
chunk an answer can be in.
"""
module ChunkedLookups

import ..DiscreteGlobalGrids as DGG
import ..DiscreteGlobalGrids: AbstractGrid, AbstractCellID, AbstractCellVector,
    AbstractHierarchicalGridSystem, ncells, cell_id, localindex, globalindex, cellat,
    level, system, cellidtypes, rawid, query, descendants,
    has_sorted_subtrees, level_ranges, MultiLevelSet, CellVector,
    CellLookup, Covering, covering_indices, predicate_indices, DE9IMPredicate, QueryPredicate,
    PartialGrid, cellset, covering, maxneighbors,
    neighbors, ring, neighborcount, halo, border, interior, adjacency,
    mapneighbors, foreachneighbors, region
# The window constructors the conversion below builds a `CellVector` out of.
# They are `Engine`'s internals rather than package surface: nothing outside the
# region machinery has a reason to name a window.
import ..DiscreteGlobalGrids.Engine: _range_windows, _windows, windows, RangeWindows,
    IndexWindows
# `_subset` is `CellLookups`' function, not a new one: the generic `getindex`
# on `AbstractCellLookup` calls it, so a lookup that defined its own would be
# indexed straight past its own subsetting rule.
import ..DiscreteGlobalGrids.CellLookups: AbstractCellLookup, _subset,
    _masksubset, show_selector_error

import ..Encodings
using ..Encodings: CellEncoding, DenseEncoding, RangesEncoding, ImplicitEncoding,
    cellaxis, idrank, idselect, idcount_between, isvalidid, idcell, idtype, idlevel,
    rangeindex, checkcount, storedid
# From `errors.jl`, which the including module reads before this file.
import ..DGGSFormatError

# WIRING: the scan's rejections throw `DGGSFormatError` with no store context —
# a scan sees ids, not stores. The extension that opened the store enriches them
# with the identifier and the conventions that fired, with `with_store_context`.

import DimensionalData as DD
using DimensionalData: Lookups, Dimensions

export ChunkManifest, nchunks, chunkof, chunkbounds
export ChunkedCellVector, axisindex, chunkmanifest
export ChunkedCellLookup

# ===========================================================================
# The manifest
# ===========================================================================

"""
    ChunkManifest(axis::ChunkedCellVector, chunklength::Integer)

The chunk grid of a stored array, described in cells: for chunk `c`, the first
and last cell id it holds, how many cells that is, and how many precede it.

    manifest.firstids[c]   manifest.lastids[c]
    manifest.lengths[c]    manifest.offsets[c]     # cells before chunk c

This is what the lookup owns and what every IO decision is made from — which
chunks a selection touches, where a halo's neighbours live, which chunk an id
resolves in. Chunking is a property of an ARRAY, not of the axis, so a store
whose data variables are chunked differently from its coordinate has one
manifest per chunk length; each is built by the same call.

The constructor reads only the axis's chunk boundaries, so on a computed axis
([`RangesEncoding`](@ref), [`ImplicitEncoding`](@ref)) it is closed-form
arithmetic over the stored intervals and touches no store at all, however many
cells the axis holds. On a dense axis it costs the two boundary reads per chunk
that the cache usually already holds.

The final chunk is short whenever the length is not a multiple of
`chunklength`; Zarr pads it on disk and the manifest does not. Every other
chunk holds exactly `chunklength` cells, and the constructor refuses a manifest
that says otherwise: [`chunkof`](@ref) divides by `chunklength` rather than
searching `offsets`, so a manifest read back from a sidecar under a different
chunk length would resolve every index into the wrong chunk.
"""
struct ChunkManifest{I<:Integer}
    firstids::Vector{I}
    lastids::Vector{I}
    lengths::Vector{Int}
    offsets::Vector{Int}
    chunklength::Int

    function ChunkManifest{I}(firstids::Vector{I}, lastids::Vector{I},
        lengths::Vector{Int}, offsets::Vector{Int}, chunklength::Integer) where {I}
        cl = Int(chunklength)
        _checkmanifest(firstids, lastids, lengths, offsets, cl)
        return new{I}(firstids, lastids, lengths, offsets, cl)
    end
end

ChunkManifest(firstids::Vector{I}, lastids::Vector{I}, lengths::Vector{Int},
    offsets::Vector{Int}, chunklength::Integer) where {I<:Integer} =
    ChunkManifest{I}(firstids, lastids, lengths, offsets, chunklength)

function _checkmanifest(firstids, lastids, lengths, offsets, cl::Int)
    nc = length(lengths)
    all(==(nc), (length(firstids), length(lastids), length(offsets))) ||
        throw(DGGSFormatError(check=:inconsistent_manifest,
            observed=(length(firstids), length(lastids), nc, length(offsets)),
            detail="a chunk manifest holds one firstid, lastid, length and " *
                   "offset per chunk."))
    cl > 0 || throw(DGGSFormatError(check=:inconsistent_manifest, observed=cl,
        detail="a chunk manifest's chunk length is positive."))
    for c in 1:nc
        want = c == nc ? (1 <= lengths[c] <= cl) : lengths[c] == cl
        (want && offsets[c] == (c - 1) * cl) || throw(DGGSFormatError(
            check=:inconsistent_manifest, declared=cl,
            observed=(chunk=c, length=lengths[c], offset=offsets[c]),
            detail="chunk $c holds $(lengths[c]) cells at offset $(offsets[c]), " *
                   "which is not what uniform chunks of $cl look like; only the " *
                   "last chunk may be short."))
    end
    return nothing
end

"""
    nchunks(m::ChunkManifest) -> Int

The number of chunks the axis spans.
"""
nchunks(m::ChunkManifest) = length(m.lengths)

Base.length(m::ChunkManifest) = isempty(m.lengths) ? 0 : m.offsets[end] + m.lengths[end]

Base.:(==)(a::ChunkManifest, b::ChunkManifest) =
    a.firstids == b.firstids && a.lastids == b.lastids &&
    a.lengths == b.lengths && a.offsets == b.offsets &&
    a.chunklength == b.chunklength

Base.show(io::IO, m::ChunkManifest) = print(io, "ChunkManifest(", nchunks(m),
    " chunks of ", m.chunklength, ", ", length(m), " cells)")

"""
    chunkof(m::ChunkManifest, k::Integer) -> Int

The chunk holding axis index `k`.
"""
function chunkof(m::ChunkManifest, k::Integer)
    1 <= k <= length(m) || throw(BoundsError(m, k))
    return (Int(k) - 1) ÷ m.chunklength + 1
end

"""
    chunkbounds(m::ChunkManifest, c::Integer) -> UnitRange{Int}

The axis indices chunk `c` holds.
"""
chunkbounds(m::ChunkManifest, c::Integer) =
    (m.offsets[c]+1):(m.offsets[c]+m.lengths[c])

# The prune half of the two-level search: the only chunk whose id interval can
# contain `x`, or `nothing`. `lastids` ascends because the axis is verified
# sorted, which is what makes one binary search enough.
function _prunechunk(m::ChunkManifest, x)
    c = searchsortedfirst(m.lastids, x)
    c > nchunks(m) && return nothing
    return x >= m.firstids[c] ? c : nothing
end

# ===========================================================================
# The axis
# ===========================================================================

"""
    ChunkedCellVector(grid, source, length)

The stored cell axis as a lazy `AbstractVector` of typed cell ids at one level.

Semantically it **is** the id vector the store wrote: `length` is the number of
cells, `axis[k]` is the `k`th of them, `collect(axis)` is the vector itself.
What backs it is the encoding's business — closed-form rank/select over stored
intervals, over the whole level, or a cached chunk of a stored id array — and
[`axisindex`](@ref) is the inverse in every case.

Build one with [`cellaxis`](@ref), never directly.
"""
struct ChunkedCellVector{ID,G<:AbstractGrid,S,R<:CellVector} <: AbstractCellVector{ID}
    grid::G
    source::S
    length::Int
    # The compressed twin, built on first demand by `region` and kept.
    # `R` is `_regiontype` of the source.
    region::Base.RefValue{Union{Nothing,R}}
end

function ChunkedCellVector(grid::AbstractGrid, source, n::Integer)
    ID = first(cellidtypes(system(grid)))
    R = _regiontype(source, ID, typeof(grid))
    return ChunkedCellVector{ID,typeof(grid),typeof(source),R}(
        grid, source, Int(n), Base.RefValue{Union{Nothing,R}}(nothing))
end

# The type `_regionvector` returns for each source. Computed ids are runs by
# construction; stored ids are runs or a scattered list, which only a read tells.
_regiontype(::Any, ::Type{ID}, ::Type{G}) where {ID,G} =
    CellVector{ID,RangeWindows,G,Nothing}

Base.size(axis::ChunkedCellVector) = (axis.length,)
Base.IndexStyle(::Type{<:ChunkedCellVector}) = Base.IndexLinear()

Base.@propagate_inbounds function Base.getindex(axis::ChunkedCellVector, k::Int)
    @boundscheck checkbounds(axis, k)
    return idcell(axis.grid, rawcell(axis, k))
end

"""
    rawcell(axis::ChunkedCellVector, k::Integer) -> Integer

The RAW stored id at axis index `k` — `axis[k]` without the typed wrapper,
which is what a comparison against stored bytes wants.
"""
rawcell(axis::ChunkedCellVector, k::Integer) = _rawcell(axis.source, axis, Int(k))

"""
    axisindex(axis::ChunkedCellVector, id::Integer) -> Union{Int,Nothing}

The index of raw id `id` in the axis, or `nothing` when the axis does not
hold it. The inverse of `rawcell`, and the half of the bijection every
selector ends at.

Resolution is two-level wherever the ids are stored rather than computed: the
manifest names the one chunk `id` could be in, and only that chunk is read.
"""
axisindex(axis::ChunkedCellVector, id::Integer) =
    _axisindex(axis.source, axis, id)

DGG.system(axis::ChunkedCellVector) = system(axis.grid)
DGG.level(axis::ChunkedCellVector) = level(axis.grid)

"""
    localindex(axis::ChunkedCellVector, c::AbstractCellID) -> Union{Int,Nothing}

The index of a typed cell id in the axis, or `nothing` when the axis does not
hold it — including when `c` is at another level.
"""
# The axis holds a subset of its level, so the global index is the level's — the
# number that stays valid when the cell is carried to another axis.
DGG.globalindex(axis::ChunkedCellVector, c::AbstractCellID) =
    DGG.globalindex(axis.grid, c)

function DGG.localindex(axis::ChunkedCellVector, c::AbstractCellID)
    level(c) == level(axis.grid) || return nothing
    return axisindex(axis, convert(idtype(axis.grid), rawid(c)))
end

Base.:(==)(a::ChunkedCellVector, b::ChunkedCellVector) =
    system(a) == system(b) && level(a) == level(b) && length(a) == length(b) &&
    all(k -> rawcell(a, k) == rawcell(b, k), eachindex(a))

Base.show(io::IO, axis::ChunkedCellVector) =
    print(io, "ChunkedCellVector(", typeof(system(axis)).name.name, ", level=",
        level(axis), ", ncells=", length(axis), ", ",
        Encodings.encodingname(encoding(axis)), ")")

Base.show(io::IO, ::MIME"text/plain", axis::ChunkedCellVector) = show(io, axis)

# --- ranges: arithmetic over the stored intervals --------------------------

# `rstart[i]` is the global rank of interval `i`'s first cell and `offsets[i]`
# the number of cells before it, so both directions are one binary search over
# a prefix-sum array plus one O(level) digit walk. Nothing else is stored.
struct RangesSource{I<:Integer}
    starts::Vector{I}
    stops::Vector{I}
    rstart::Vector{Int}
    offsets::Vector{Int}
end

function _rawcell(s::RangesSource, axis::ChunkedCellVector, k::Int)
    i = searchsortedlast(s.offsets, k - 1)
    return idselect(axis.grid, s.rstart[i] + (k - 1 - s.offsets[i]))
end

function _axisindex(s::RangesSource, axis::ChunkedCellVector, id::Integer)
    x = convert(idtype(axis.grid), id)
    i = searchsortedlast(s.starts, x)
    (i == 0 || x > s.stops[i]) && return nothing
    # An interval may span integers that name no cell, so membership of the
    # interval is not membership of the axis.
    isvalidid(axis.grid, x) || return nothing
    return s.offsets[i] + (idrank(axis.grid, x) - s.rstart[i]) + 1
end

encoding(::ChunkedCellVector{<:Any,<:AbstractGrid,<:RangesSource}) = RangesEncoding()

"""
    cellaxis(RangesEncoding(), grid, ranges::AbstractMatrix; declared_length=nothing)

Build the axis of a `compression: "ranges"` store from its `(n, 2)` array of
inclusive `[start, stop]` raw ids alone. Zero data IO: the length, every id, and
every index are closed-form rank/select arithmetic.

The rows are checked for shape and disjointness as they are indexed, and
`declared_length`, when given, against the closed-form count — the normative
check that the axis and the data agree, and the one that catches an
expansion-semantics disagreement before a byte is read.
"""
function Encodings.cellaxis(::RangesEncoding, grid::AbstractGrid,
    ranges::AbstractMatrix; declared_length::Union{Integer,Nothing}=nothing)
    starts, stops, rstart, offsets = rangeindex(grid, ranges)
    total = offsets[end]
    declared_length === nothing || checkcount(grid, total, declared_length)
    return ChunkedCellVector(grid, RangesSource(starts, stops, rstart, offsets), total)
end

# --- implicit: index is rank ------------------------------------------------

struct ImplicitSource end

_rawcell(::ImplicitSource, axis::ChunkedCellVector, k::Int) = idselect(axis.grid, k - 1)

function _axisindex(::ImplicitSource, axis::ChunkedCellVector, id::Integer)
    isvalidid(axis.grid, id) || return nothing
    r = idrank(axis.grid, convert(idtype(axis.grid), id))
    return r < length(axis) ? r + 1 : nothing
end

encoding(::ChunkedCellVector{<:Any,<:AbstractGrid,ImplicitSource}) = ImplicitEncoding()

"""
    cellaxis(ImplicitEncoding(), grid, n::Integer)

Build the axis of a store that writes no cell coordinate at all: index `k` is
the cell at rank `k - 1` of the level. `n` is the declared length, which must be
a prefix of the level — the whole of it, for a global store.
"""
function Encodings.cellaxis(::ImplicitEncoding, grid::AbstractGrid, n::Integer)
    0 <= n <= ncells(grid) || throw(DGGSFormatError(check=:invalid_axis_length,
        declared=Int(n), observed=ncells(grid),
        detail="an implicit axis of $n cells does not fit level $(level(grid)), " *
               "which has $(ncells(grid))."))
    return ChunkedCellVector(grid, ImplicitSource(), n)
end

# --- dense: one cached chunk of the stored ids -----------------------------

# The cache holds one decoded chunk. A read walks indices in order and a
# selector resolves inside one chunk, so a single slot serves both without a
# policy.
#
# `verify` is set when the manifest was READ rather than built: the ids behind a
# persisted sidecar may have been rewritten since, so every chunk that is
# decoded is checked against the row that described it. `store` is the label
# that error carries, because a lazy axis is touched long after the boundary
# that would otherwise have named the store had returned, and `sidecar` the name
# of the array the manifest came out of — a manifest is found by its marker, so
# the array it was found in is the only spelling the message can name.
struct DenseSource{V,I<:Integer}
    ids::V
    manifest::ChunkManifest{I}
    cached::Base.RefValue{Int}
    block::Base.RefValue{Vector{I}}
    verify::Bool
    store::Union{String,Nothing}
    sidecar::Union{String,Nothing}
end

DenseSource(ids, manifest::ChunkManifest{I}, cached, block) where {I} =
    DenseSource(ids, manifest, cached, block, false, nothing, nothing)

function _chunkblock(s::DenseSource{V,I}, c::Int) where {V,I}
    s.cached[] == c && return s.block[]
    r = chunkbounds(s.manifest, c)
    block = I[storedid(I, x) for x in s.ids[first(r):last(r)]]
    # The spot check that bounds a trusted manifest: the two ids the manifest
    # published for this chunk are the two the chunk begins and ends with. Two
    # comparisons, on data that was being read anyway.
    if s.verify
        m = s.manifest
        (length(block) == m.lengths[c] && first(block) == m.firstids[c] &&
         last(block) == m.lastids[c]) || _stalemanifest(s, c, block)
    end
    s.cached[] = c
    s.block[] = block
    return block
end

@noinline function _stalemanifest(s::DenseSource, c::Int, block)
    m = s.manifest
    throw(DGGSFormatError(check=:stale_manifest, store=s.store,
        declared=(m.firstids[c], m.lastids[c], m.lengths[c]),
        observed=isempty(block) ? (nothing, nothing, 0) :
                 (first(block), last(block), length(block)),
        detail="chunk $c of the cell axis does not hold the ids the store's " *
               "persisted chunk manifest says it does: they have been rewritten " *
               "since the manifest was written. Rewrite the store with " *
               "`dggwrite`, delete its " *
               (s.sidecar === nothing ? "chunk-manifest array" : "`$(s.sidecar)` array") *
               " to make the reader scan the ids instead, or read it once with " *
               "`validate = :scan`."))
end

_regiontype(::DenseSource, ::Type{ID}, ::Type{G}) where {ID,G} =
    Union{CellVector{ID,RangeWindows,G,Nothing},CellVector{ID,IndexWindows,G,Nothing}}

function _rawcell(s::DenseSource, axis::ChunkedCellVector, k::Int)
    c = chunkof(s.manifest, k)
    return _chunkblock(s, c)[k-s.manifest.offsets[c]]
end

function _axisindex(s::DenseSource, axis::ChunkedCellVector, id::Integer)
    x = convert(idtype(axis.grid), id)
    c = _prunechunk(s.manifest, x)
    c === nothing && return nothing
    block = _chunkblock(s, c)
    j = searchsortedfirst(block, x)
    (j <= length(block) && block[j] == x) || return nothing
    return s.manifest.offsets[c] + j
end

encoding(::ChunkedCellVector{<:Any,<:AbstractGrid,<:DenseSource}) = DenseEncoding()

"""
    cellaxis(DenseEncoding(), grid, ids::AbstractVector;
             chunklength, declared_length = length(ids), samples = nothing)

Build the axis of a store that writes one id per cell, from a single chunked
pass over the id array — not over the data. The pass does four things at once,
because it is the only pass anyone wants to pay for:

  - verifies the ids are strictly ascending, and REJECTS duplicates, naming
    both how many there are and where the first one is;
  - verifies that every id names a cell of this level, which is what catches an
    id set written at another level, or a Z7 id on a pentagon's deleted branch;
  - truncates to `declared_length`, because Zarr pads the final chunk with the
    fill value and a naive concatenation would read that padding as ids;
  - builds the [`ChunkManifest`](@ref) the lookup then resolves against.

The validation policy is a pair. By default — `validate = :strict` — every id is
checked, which is what the pass is for: the ids are all in hand already and the
digit walk is `O(level)` each. `samples = n` is the explicit opt-out, checking
`n` ids per chunk (both ends, which the manifest publishes, plus an even
interior spread) and admitting a phantom anywhere between them; that is what
`validate = :lazy` selects when a caller would rather have the axis now.

`ids` may be lazy: it is read one `chunklength` block at a time, in order.
"""
function Encodings.cellaxis(::DenseEncoding, grid::AbstractGrid,
    ids::AbstractVector; chunklength::Integer=length(ids),
    declared_length::Integer=length(ids),
    samples::Union{Integer,Nothing}=nothing)
    I = idtype(grid)
    n = Int(declared_length)
    cl = max(Int(chunklength), 1)
    0 <= n <= length(ids) || throw(DGGSFormatError(check=:declared_length_mismatch,
        declared=n, observed=length(ids),
        detail="the store declares $n cells but its id array holds $(length(ids))."))
    nc = cld(n, cl)
    firstids = Vector{I}(undef, nc)
    lastids = Vector{I}(undef, nc)
    lengths = Vector{Int}(undef, nc)
    offsets = Vector{Int}(undef, nc)
    previous = nothing
    duplicates = 0
    firstduplicate = 0
    for c in 1:nc
        lo = (c - 1) * cl + 1
        hi = min(c * cl, n)
        # `storedid` and not `convert`: width and signedness are the writer's
        # choice, and an id whose top bit is set reads back negative from a
        # signed coordinate without being another cell.
        block = I[storedid(I, x) for x in ids[lo:hi]]
        length(block) == hi - lo + 1 || throw(DGGSFormatError(
            check=:short_chunk_read, declared=hi - lo + 1, observed=length(block),
            detail="reading chunk $c of the cell axis returned $(length(block)) " *
                   "ids, not the $(hi - lo + 1) its chunk grid says it holds."))
        for (j, x) in pairs(block)
            if previous !== nothing && x <= previous
                if x == previous
                    duplicates += 1
                    firstduplicate == 0 && (firstduplicate = lo + j - 1)
                else
                    throw(DGGSFormatError(check=:unsorted_cell_axis,
                        declared=previous, observed=x,
                        detail="the cell axis is not sorted: id $x at index " *
                               "$(lo + j - 1) is below $previous at the index " *
                               "before it."))
                end
            end
            previous = x
        end
        for j in _checkslots(length(block), samples)
            isvalidid(grid, block[j]) || throw(DGGSFormatError(
                check=:id_names_no_cell, declared=level(grid), observed=block[j],
                detail="the id $(block[j]) at index $(lo + j - 1) of the cell " *
                       "axis names no cell of level $(level(grid))." *
                       _ownlevel(grid, block[j])))
        end
        firstids[c] = first(block)
        lastids[c] = last(block)
        lengths[c] = length(block)
        offsets[c] = lo - 1
    end
    duplicates == 0 || throw(DGGSFormatError(check=:duplicate_ids,
        observed=duplicates, declared=firstduplicate,
        detail="the cell axis holds $duplicates duplicate ids, the first at " *
               "index $firstduplicate; a DGGS store names each cell once."))
    manifest = ChunkManifest(firstids, lastids, lengths, offsets, cl)
    source = DenseSource(ids, manifest, Ref(0), Ref(I[]))
    return ChunkedCellVector(grid, source, n)
end

"""
    cellaxis(DenseEncoding(), grid, ids::AbstractVector, manifest::ChunkManifest;
             store = nothing, sidecar = nothing)

Build the axis of a dense store whose chunk grid was PERSISTED with it, from
that manifest alone. No id is read: this is the constructor that lets a store of
tens of millions of cells open in constant time, and the reason a writer
persists a manifest at all.

Everything the scanning method PROVES — strictly ascending, no duplicates, every
id a cell of this level — this one takes on the writer's word, which is what the
marker's `validated = "strict"` attests to. **Nothing here checks any of it**,
not in a chunk that is decoded and not in one that is not: what the spot check
below compares is a chunk's first id, its last id and its length, so ids
duplicated or unsorted or naming no cell strictly INSIDE a chunk pass through it
untouched. Declining the sidecar — `dggread(store; validate = :scan)` — is what
puts those checks back.

The word is not taken forever. Every chunk this axis later decodes — a lazy id
access, the fine search inside a selector — has those three numbers checked
against the row that described it, and a store whose ids were rewritten behind
the sidecar throws `DGGSFormatError(check = :stale_manifest)` on the first chunk
it is wrong about rather than answering out of a stale map. `store` labels that
error, because a lazy axis is touched long after the reader that opened it has
returned and no boundary is left to name the store; `sidecar` names the array
the manifest was read from, which the message tells the caller to delete.
"""
function Encodings.cellaxis(::DenseEncoding, grid::AbstractGrid,
    ids::AbstractVector, manifest::ChunkManifest;
    store::Union{AbstractString,Nothing}=nothing,
    sidecar::Union{AbstractString,Nothing}=nothing)
    I = idtype(grid)
    n = length(manifest)
    n <= length(ids) || throw(DGGSFormatError(check=:declared_length_mismatch,
        declared=n, observed=length(ids),
        detail="the persisted chunk manifest describes $n cells but the id " *
               "array holds $(length(ids))."))
    source = DenseSource(ids, manifest, Ref(0), Ref(I[]), true,
        store === nothing ? nothing : String(store),
        sidecar === nothing ? nothing : String(sidecar))
    return ChunkedCellVector(grid, source, n)
end

# What the offending id says about its OWN level, where the id scheme carries
# one ([`idlevel`](@ref)). It is information and not a ruling: the store names
# the level and this reader reads at that one, so the sentence reports a
# disagreement rather than resolving it. Empty where the scheme says nothing,
# which is most of them.
function _ownlevel(grid, x)
    own = idlevel(grid, x)
    (own === nothing || own == level(grid)) && return ""
    return " That id is itself well formed at level $own, so the store's " *
           "attributes and its ids name different levels. Ids kept at their " *
           "own level against a coarser declared one are the reference level " *
           "pattern, which a single-level axis does not express; a store " *
           "meaning level $own says so in its attributes, or is read through " *
           "an asserted `description`."
end

# Which slots of a block have their validity checked: all of them, or the
# sampled subset the opt-out asks for.
_checkslots(n::Int, ::Nothing) = Base.OneTo(n)
_checkslots(n::Int, samples::Integer) = _sampleslots(n, Int(samples))

# Spot-sample indices: both ends of the block, which are the ids the manifest
# itself publishes, and an even interior spread between them.
function _sampleslots(n::Int, samples::Int)
    n == 0 && return Int[]
    s = clamp(samples, 1, n)
    s == 1 && return [1]
    return unique!([1 + ((j - 1) * (n - 1)) ÷ (s - 1) for j in 1:s])
end

# --- the manifest, from any axis -------------------------------------------

ChunkManifest(axis::ChunkedCellVector, chunklength::Integer) =
    _boundary_manifest(axis, chunklength)

# A dense axis already scanned its own chunk grid; asking for it again is free.
function ChunkManifest(axis::ChunkedCellVector{<:Any,<:AbstractGrid,<:DenseSource},
    chunklength::Integer)
    stored = axis.source.manifest
    return Int(chunklength) == stored.chunklength ? stored :
           _boundary_manifest(axis, chunklength)
end

function _boundary_manifest(axis::ChunkedCellVector, chunklength::Integer)
    I = idtype(axis.grid)
    n = length(axis)
    cl = max(Int(chunklength), 1)
    nc = cld(n, cl)
    firstids = Vector{I}(undef, nc)
    lastids = Vector{I}(undef, nc)
    lengths = Vector{Int}(undef, nc)
    offsets = Vector{Int}(undef, nc)
    for c in 1:nc
        lo = (c - 1) * cl + 1
        hi = min(c * cl, n)
        firstids[c] = convert(I, rawcell(axis, lo))
        lastids[c] = convert(I, rawcell(axis, hi))
        lengths[c] = hi - lo + 1
        offsets[c] = lo - 1
    end
    return ChunkManifest(firstids, lastids, lengths, offsets, cl)
end

# ===========================================================================
# As a region
#
# A stored axis and a `CellVector` describe the same thing — an ascending set of
# cells at one level — in two vocabularies. The store speaks in ids; the region
# machinery speaks in indices of the complete level grid. `idrank` is the
# bridge, and it is exact: `idrank(grid, id) + 1` IS the index, so two of the
# three encodings convert by arithmetic over what they already hold.
#
# Index order is preserved by construction: index `k` of the vector is
# index `k` of the axis. That is what lets a sweep's results be written back
# against the cube's own axis without a permutation.
# ===========================================================================

"""
    CellVector(axis::ChunkedCellVector) -> CellVector

The stored axis as this package's compressed cell vector — the container every
region verb is written against.

What it costs is the ENCODING's, not the axis's length:

| encoding | cost |
|---|---|
| [`ImplicitEncoding`](@ref) | `O(1)`, no IO — the axis is a prefix of the level |
| [`RangesEncoding`](@ref) | `O(number of stored intervals)`, no IO |
| [`DenseEncoding`](@ref) | one pass over the stored id array, in chunk order |

The first two are pure arithmetic because a stored interval is a run of
consecutive RANKS, and a rank plus one is an index in the complete level grid
— which is what a window already is. No id is materialised and no chunk is read.

A dense axis has no such structure to borrow, so its ids are read once, in
ascending index order, which is the order that touches each chunk once. The
indices are then run-compressed like any other index list, so a dense store
of contiguous cells ends up exactly as compact as the ranges twin of it.

Use [`region`](@ref) rather than this constructor to get the same vector back on
every call instead of rebuilding it.
"""
CellVector(axis::ChunkedCellVector) = _regionvector(axis.source, axis)

"""
    region(axis::ChunkedCellVector) -> CellVector
    region(lk::ChunkedCellLookup) -> CellVector

The axis's compressed twin, built once and kept on the axis.

Every region verb a stored axis answers goes through this, so the dense scan
[`CellVector`](@ref)`(axis)` describes is paid on the first such call and never
again. On the two computed encodings there is nothing to amortise and the memo
just saves the arithmetic.
"""
function DGG.region(axis::ChunkedCellVector)
    cached = axis.region[]
    cached === nothing || return cached
    cv = CellVector(axis)
    axis.region[] = cv
    return cv
end

# Index `k` is rank `k - 1` of the level, so the whole axis is one window.
_regionvector(::ImplicitSource, axis::ChunkedCellVector) =
    CellVector(_range_windows((1:length(axis),)), axis.grid, nothing)

# Each stored interval is a run of consecutive ranks, so it is an index window
# outright. Runs that ABUT are merged: `RangeWindows` are maximal by invariant,
# and the intervals a `:step` writer emits routinely split one run of indices
# into many rows.
function _regionvector(s::RangesSource, axis::ChunkedCellVector)
    runs = UnitRange{Int}[]
    for i in eachindex(s.rstart)
        lo = s.rstart[i] + 1
        hi = lo + (s.offsets[i+1] - s.offsets[i]) - 1
        hi < lo && continue
        if !isempty(runs) && lo == runs[end].stop + 1
            runs[end] = runs[end].start:hi
        else
            push!(runs, lo:hi)
        end
    end
    return CellVector(_range_windows(runs), axis.grid, nothing)
end

# The one encoding that has to be read. Ascending `k` is what makes it one pass:
# the source caches the chunk it last decoded, so a forward walk decodes each
# chunk once and no chunk twice.
function _regionvector(::DenseSource, axis::ChunkedCellVector)
    n = length(axis)
    indices = Vector{Int}(undef, n)
    for k in 1:n
        @inbounds indices[k] = idrank(axis.grid, rawcell(axis, k)) + 1
    end
    return CellVector(_windows(indices), axis.grid, nothing)
end

# --- the region surface ----------------------------------------------------
#
# Delegating rather than reimplementing is the point: a stored axis answers the
# region verbs with the SAME code a computed one does, so there is one halo
# walk, one adjacency table and one neighbourhood sweep in the package.

DGG.PartialGrid(axis::ChunkedCellVector) = PartialGrid(region(axis))
cellset(axis::ChunkedCellVector) = cellset(region(axis))
windows(axis::ChunkedCellVector) = windows(region(axis))

DGG.maxneighbors(axis::ChunkedCellVector, connectivity::DGG.Connectivity) =
    maxneighbors(region(axis), connectivity)
DGG.maxneighbors(axis::ChunkedCellVector) = maxneighbors(axis, DGG.Vertex())

DGG.neighbors(axis::ChunkedCellVector, c::AbstractCellID, k::Integer=1;
    connectivity::DGG.Connectivity=DGG.Vertex()) =
    neighbors(region(axis), c, k; connectivity)
DGG.neighbors(axis::ChunkedCellVector, p::Int, k::Integer=1;
    connectivity::DGG.Connectivity=DGG.Vertex()) =
    neighbors(region(axis), p, k; connectivity)
DGG.neighbors(axis::ChunkedCellVector;
    connectivity::DGG.Connectivity=DGG.Vertex(), neighborhood=DGG.Disc(1)) =
    neighbors(region(axis); connectivity, neighborhood)
DGG.ring(axis::ChunkedCellVector, c::AbstractCellID, k::Integer;
    connectivity::DGG.Connectivity=DGG.Vertex()) =
    ring(region(axis), c, k; connectivity)
DGG.ring(axis::ChunkedCellVector, p::Int, k::Integer;
    connectivity::DGG.Connectivity=DGG.Vertex()) =
    ring(region(axis), p, k; connectivity)
DGG.neighborcount(axis::ChunkedCellVector, c::AbstractCellID;
    connectivity::DGG.Connectivity=DGG.Vertex()) =
    neighborcount(region(axis), c; connectivity)

DGG.halo(axis::ChunkedCellVector; kw...) = halo(region(axis); kw...)
DGG.border(axis::ChunkedCellVector; kw...) = border(region(axis); kw...)
DGG.interior(axis::ChunkedCellVector; kw...) = interior(region(axis); kw...)
DGG.adjacency(axis::ChunkedCellVector; kw...) = adjacency(region(axis); kw...)
DGG.adjacency(axis::ChunkedCellVector, halo_indices::AbstractVector{<:Integer}; kw...) =
    adjacency(region(axis), halo_indices; kw...)

mapneighbors(f::F, axis::ChunkedCellVector; kw...) where {F} =
    mapneighbors(f, region(axis); kw...)
mapneighbors(f::F, axis::ChunkedCellVector, data::AbstractVector; kw...) where {F} =
    mapneighbors(f, region(axis), data; kw...)
foreachneighbors(f::F, axis::ChunkedCellVector; kw...) where {F} =
    foreachneighbors(f, region(axis); kw...)
foreachneighbors(f::F, axis::ChunkedCellVector, data::AbstractVector;
    kw...) where {F} = foreachneighbors(f, region(axis), data; kw...)

covering(axis::ChunkedCellVector, target) = covering(region(axis), target)

# ===========================================================================
# Region selection
# ===========================================================================

"""
    covering_indices(axis::ChunkedCellVector, target) -> Vector{Int}

The indices in `axis` of the cells the multi-order coverage ([`MultiLevelSet`](@ref)) of `target`
names, ascending — the index-space form of the [`Covering`](@ref) selector.

The coverage is walked in ascending index order, so a chunk-backed axis
touches each chunk the region meets once.

This is the same verb [`CellVector`](@ref) answers, on a stored axis instead of
a computed one.
"""
function covering_indices(axis::ChunkedCellVector, target)
    sys = system(axis.grid)
    l = level(axis.grid)
    set = MultiLevelSet(sys, target; level=l)
    out = Int[]
    _each_leaf(sys, set, axis.grid, l) do p
        k = axisindex(axis, convert(idtype(axis.grid), rawid(cell_id(axis.grid, p))))
        k === nothing || push!(out, k)
    end
    return issorted(out) ? out : sort!(out)
end

"""
    predicate_indices(axis::ChunkedCellVector, pred) -> Vector{Int}

The indices in `axis` of the cells that satisfy `pred` at the axis's level,
ascending — the index-space form of a predicate used as a [`Cells`](@ref DiscreteGlobalGrids.CellLookups.Cells)
selector, on a stored axis instead of a computed one.

`cell_ids` answers in ascending id order, so a chunk-backed axis touches each
chunk the matching cells fall in once.
"""
function predicate_indices(axis::ChunkedCellVector, pred::QueryPredicate)
    out = Int[]
    for c in DGG.cell_ids(axis.grid, pred)
        k = DGG.localindex(axis, c)
        k === nothing || push!(out, k)
    end
    return issorted(out) ? out : sort!(out)
end

# Ranges where the system has sorted subtrees, explicit descendants otherwise —
# `CellVector` makes the same distinction for the same reason.
function _each_leaf(f, sys::AbstractHierarchicalGridSystem, set, grid, l::Int)
    if has_sorted_subtrees(sys)
        for r in level_ranges(set, l), p in r
            f(p)
        end
    else
        indices = Int[]
        for c in DGG.cell_ids(set), d in descendants(sys, c, l)
            p = globalindex(grid, d)
            p === nothing || push!(indices, p)
        end
        for p in sort!(indices)
            f(p)
        end
    end
    return nothing
end

# ===========================================================================
# The lookup
# ===========================================================================

"""
    ChunkedCellLookup(axis::ChunkedCellVector)

The `DimensionalData` lookup over a STORED cell axis. Pair it with `Cells` to
make a cube axis, exactly as [`CellLookup`](@ref DiscreteGlobalGrids.CellLookups.CellLookup) is paired:

```julia
axis = cellaxis(RangesEncoding(), grid, ranges)
A    = DimensionalData.DimArray(data, Cells(ChunkedCellLookup(axis)))
A[Cells(DimensionalData.At(cell))]
A[Cells(Covering(basin))]
```

It answers the same selectors as [`CellLookup`](@ref DiscreteGlobalGrids.CellLookups.CellLookup) — `At` and `Contains` on
a cell id, `Contains` on a lon/lat point, [`Covering`](@ref) on a region — and
differs in where the answer comes from: the axis is what a store wrote, so a
selector is resolved by the manifest first and by at most one chunk of ids
after, never by a scan.

`ForwardOrdered` is claimed on every axis, and how far it is EARNED depends on
where the axis came from. A scanned store proves it: sorted, unique and
single-level are verified id by id at open. A store opened on a persisted
manifest ([`cellaxis`](@ref)) does not — there the three are the writer's
attestation, and all that is verified per chunk, as chunks are decoded, is the
first id, the last id and the length. `dggread(store; validate = :scan)` declines
the attestation and scans.

A SUBSET is not a stored axis — indexing or selecting materialises the
cells it names. A sorted, unique subset becomes the package's own compressed
[`CellLookup`](@ref DiscreteGlobalGrids.CellLookups.CellLookup), which every later operation then treats as any other cell
axis; one that is neither becomes an `Unordered` `Categorical` lookup over the
same cells, since a cell axis is sorted by definition and this one is not.
`Base.reverse` is the everyday way to reach the second case.
"""
struct ChunkedCellLookup{ID,A<:ChunkedCellVector} <: AbstractCellLookup{ID}
    axis::A
end

ChunkedCellLookup(axis::ChunkedCellVector{ID}) where {ID} =
    ChunkedCellLookup{ID,typeof(axis)}(axis)

ChunkedCellLookup(lk::ChunkedCellLookup) = lk

Base.parent(lk::ChunkedCellLookup) = lk.axis

_subset(lk::ChunkedCellLookup, mask::AbstractArray{Bool}) = _masksubset(lk, mask)

# A subset leaves the store behind: its cells are named explicitly, which is
# what `CellVector` compresses.
function _subset(lk::ChunkedCellLookup, idx)
    axis = parent(lk)
    ids = [axis[Int(k)] for k in idx]
    issorted(ids) && allunique(ids) || return Lookups.Categorical(ids;
        order=Lookups.Unordered())
    return CellLookup(CellVector(system(axis), level(axis), ids))
end

"""
    chunkmanifest(lk::ChunkedCellLookup, chunklength) -> ChunkManifest
    chunkmanifest(axis::ChunkedCellVector, chunklength) -> ChunkManifest

The [`ChunkManifest`](@ref) of an array chunked in blocks of `chunklength`
cells along this axis. The lookup owns the chunk pattern, so this is where an
IO plan starts.
"""
chunkmanifest(axis::ChunkedCellVector, chunklength::Integer) =
    ChunkManifest(axis, chunklength)
chunkmanifest(lk::ChunkedCellLookup, chunklength::Integer) =
    ChunkManifest(parent(lk), chunklength)

encoding(lk::ChunkedCellLookup) = encoding(parent(lk))

# --- DimensionalData plumbing ----------------------------------------------

function Lookups.rebuild(lk::ChunkedCellLookup; data=nothing, kw...)
    (data === nothing || data === lk || data === parent(lk)) && return lk
    return _rebuild(lk, data)
end

_rebuild(lk::ChunkedCellLookup, ids::AbstractVector{<:AbstractCellID}) =
    issorted(ids) && allunique(ids) ?
    CellLookup(CellVector(system(lk), level(lk), collect(ids))) :
    Lookups.Categorical(collect(ids); order=Lookups.Unordered())

@noinline _rebuild(lk::ChunkedCellLookup, data) = throw(ArgumentError(
    "a ChunkedCellLookup holds the cell ids a store wrote at one level; it " *
    "cannot be rebuilt around $(typeof(data)). Replace an axis wholesale with " *
    "`set(A, Cells => NoLookup())`."))

Base.:(==)(a::ChunkedCellLookup, b::ChunkedCellLookup) = parent(a) == parent(b)

function Base.show(io::IO, lk::ChunkedCellLookup)
    axis = parent(lk)
    print(io, "ChunkedCellLookup(", typeof(system(axis)).name.name, ", level=",
        level(axis), ", ncells=", length(axis), ", ",
        Encodings.encodingname(encoding(axis)), ")")
end

Base.show(io::IO, ::MIME"text/plain", lk::ChunkedCellLookup) = show(io, lk)

# --- selectors -------------------------------------------------------------
#
# `At`, `Contains`, `Covering` and the `Near` refusal are `AbstractCellLookup`'s,
# written once against `localindex`, `cellat` and `covering_indices`. What is here is
# the pair of methods those generic ones call: resolving a lon/lat point on this
# axis, and printing a miss.

"""
    cellat(axis::ChunkedCellVector, lon::Real, lat::Real) -> Union{Int,Nothing}

The index in `axis` of the cell containing a point, or `nothing` when the axis
does not hold it.

The point is resolved through the COMPLETE level first and looked up here after,
so a point that lands inside the level but outside what the store wrote answers
`nothing` rather than the nearest stored cell.
"""
function cellat(axis::ChunkedCellVector, lon::Real, lat::Real)
    i = cellat(axis.grid, lon, lat)
    i === nothing && return nothing
    return localindex(axis, cell_id(axis.grid, i))
end

Base.showerror(io::IO, e::Lookups.SelectorError{<:ChunkedCellLookup}) =
    show_selector_error(io, e.lookup, e.selector)

end # module ChunkedLookups
