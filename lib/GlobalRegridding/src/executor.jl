# Shared accumulation, finalization, and array-shaping logic.

# Which source cells have data

# A value is data unless it is `missing`, NaN or the nodata sentinel. `false` is
# data: only a separate mask array reads a `Bool` as "has data".
@inline _has_data(::Missing) = false
@inline _has_data(x::AbstractFloat) = !isnan(x)
@inline _has_data(::Any) = true

# Cells without data contribute zero.
@inline _value(::Missing) = 0.0
@inline _value(x::AbstractFloat) = isnan(x) ? 0.0 : Float64(x)
@inline _value(x::Real) = Float64(x)

# `isequal` keeps sentinel comparisons total for `missing` values.
@inline _has_data(x, ::Nothing) = _has_data(x)
@inline _has_data(x, missingval) = _has_data(x) && !isequal(x, missingval)
@inline _value(x, ::Nothing) = _value(x)
@inline _value(x, missingval) = isequal(x, missingval) ? 0.0 : _value(x)

"""
    CheckSource()

The `mask` argument of [`applyblock!`](@ref) that tests each source value for
`missing`, NaN and the nodata sentinel. A `false` value is data.
"""
struct CheckSource end

# Whether source cell `k`, holding `x`, has data under the given mask.
@inline _has_data_at(::CheckSource, k, x, missingval) = _has_data(x, missingval)
@inline _has_data_at(mask::AbstractVector{Bool}, k, x, missingval) =
    (@inbounds mask[k]) && _has_data(x, missingval)

"""
    isknownempty(data, ndchunk::Tuple{Vararg{AbstractUnitRange}}) -> Bool

Return whether N-D storage chunk `ndchunk` has no data, without reading
it. Defaults to `false`. A `true` result permits skipping reads and
matvecs; zeros are data and must not be reported empty. Backend adapters
may specialize this hook.
"""
isknownempty(data, ndchunk::Tuple{Vararg{AbstractUnitRange}}) = false

# Skip the scan for element types whose every value is data.
_can_lack_data(::Type{T}) where {T} = !(T <: Real) || T <: AbstractFloat || Missing <: T

"""
    has_data_everywhere(src, missingval = nothing) -> Bool

Return whether every value of `src` is data: not `missing`, NaN or `missingval`.
Nothing is scanned when the element type holds neither `missing` nor NaN and no
sentinel is declared.
"""
has_data_everywhere(src::AbstractArray) =
    _can_lack_data(eltype(src)) ? all(_has_data, src) : true

has_data_everywhere(src::AbstractArray, ::Nothing) = has_data_everywhere(src)
has_data_everywhere(src::AbstractArray, missingval) =
    all(x -> _has_data(x, missingval), src)

# The blank an element type carries on its own, or `nothing` where it carries
# none: `Extensive` writes every cell, so a destination that could never be
# blanked is still a destination.
@inline _elementblank(::Type{T}) where {T} =
    Missing <: T ? missing : T <: AbstractFloat ? T(NaN) : nothing

# Use `missing` when supported and NaN otherwise.
@inline function _maskedvalue(::Type{T}) where {T}
    blank = _elementblank(T)
    blank === nothing && throw(ArgumentError(
        "`Weighted` blanks destinations below its coverage threshold and " *
        "needs a sentinel to do it, but $T holds neither `missing` nor NaN"))
    return blank
end

# The sentinel a destination of element type `T` is blanked with. A declared
# `missingval` must be a value `T` can hold, so a mismatch is the caller's to fix.
@inline _blankvalue(::Type{T}, ::Nothing) where {T} = _maskedvalue(T)
@inline _blankvalue(::Type{T}, ::Missing) where {T} =
    Missing <: T ? missing : throw(ArgumentError(
        "`missingval = missing` needs a destination that holds `missing`, " *
        "but this one holds $T"))
@inline _blankvalue(::Type{T}, missingval) where {T} = convert(T, missingval)

# Accumulation

"""
    addreference!(ref, block::WeightBlock) -> ref

Add `block`'s per-destination reference weight to `ref`, from the vector the
block stores. Blocks over one destination accumulate into one `ref`, which is
the reference the destination's values are normalized against.
"""
function addreference!(ref::AbstractVector{Float64}, block::WeightBlock)
    r = block.reference
    @inbounds for j in eachindex(ref, r)
        ref[j] += r[j]
    end
    return ref
end

"""
    applyblock!(num, cover, block::WeightBlock, src, mask = nothing, ref = nothing,
                missingval = nothing)

Add one source chunk to the weighted sums `num` and to `cover`, the weight of
the source cells that have data.

`src` follows source-chunk cell order. `mask` says which source cells have data:

  - `nothing` asserts that all of them do, and adds `ref` to `cover` when given.
  - [`CheckSource`](@ref)`()` tests each value of `src`. A `false` value is data.
  - A `Bool` vector as long as `src` holds `true` for each cell that counts.
    `missing`, NaN and sentinel values of `src` are still left out.

`missingval` is the nodata sentinel. Throws `DimensionMismatch` when the lengths
do not match the block. Allocates nothing.
"""
function applyblock!(num::AbstractVector{Float64}, cover::AbstractVector{Float64},
    block::WeightBlock, src::AbstractVector,
    mask::Union{Nothing,CheckSource,AbstractVector{Bool}} = nothing,
    ref::Union{Nothing,AbstractVector{Float64}} = nothing,
    missingval = nothing)
    W = block.weights
    Base.require_one_based_indexing(num, cover, src)
    size(W, 1) == length(num) == length(cover) || throw(DimensionMismatch(
        "block has $(size(W, 1)) destinations, accumulators have " *
        "$(length(num)) and $(length(cover))"))
    size(W, 2) == length(src) || throw(DimensionMismatch(
        "block expects $(size(W, 2)) source cells, got $(length(src))"))
    if mask === nothing
        _accumulate!(num, W, src, missingval)
        if ref === nothing
            addreference!(cover, block)
        else
            @inbounds for j in eachindex(cover, ref)
                cover[j] += ref[j]
            end
        end
    else
        _checkmask(mask, src)
        _accumulate!(num, cover, W, src, mask, missingval)
    end
    return num
end

_checkmask(::CheckSource, src) = nothing
function _checkmask(mask::AbstractVector{Bool}, src)
    Base.require_one_based_indexing(mask)
    length(mask) == length(src) || throw(DimensionMismatch(
        "has-data mask has $(length(mask)) entries, source has $(length(src))"))
    return nothing
end

# Very sparse blocks locate columns from nonzeros; denser blocks scan columns.
@inline _walknonzeros(W::SparseMatrixCSC) =
    SparseArrays.nnz(W) * 256 < size(W, 2)

# Locate the column owning nonzero index `p`.
@inline _columnof(cols::Vector{Int}, p::Int) = searchsortedlast(cols, p)

# Accumulate values when every source cell has data.
function _accumulate!(num::AbstractVector{Float64}, W::SparseMatrixCSC,
    src::AbstractVector, missingval = nothing)
    rows = SparseArrays.rowvals(W)
    vals = SparseArrays.nonzeros(W)
    cols = SparseArrays.getcolptr(W)
    if _walknonzeros(W)
        p = 1
        nz = SparseArrays.nnz(W)
        @inbounds while p <= nz
            k = _columnof(cols, p)
            p2 = cols[k+1] - 1
            x = _value(src[k], missingval)
            if !iszero(x)
                for q in p:p2
                    num[rows[q]] += vals[q] * x
                end
            end
            p = p2 + 1
        end
        return num
    end
    @inbounds for k in axes(W, 2)
        p1, p2 = cols[k], cols[k+1] - 1
        p1 > p2 && continue
        x = _value(src[k], missingval)
        iszero(x) && continue
        for p in p1:p2
            num[rows[p]] += vals[p] * x
        end
    end
    return num
end

function _accumulate!(num::AbstractVector{Float64}, W::AbstractMatrix,
    src::AbstractVector, missingval = nothing)
    @inbounds for k in axes(W, 2)
        x = _value(src[k], missingval)
        iszero(x) && continue
        for j in axes(W, 1)
            num[j] += W[j, k] * x
        end
    end
    return num
end

# Accumulate values and coverage in one pass.
function _accumulate!(num::AbstractVector{Float64}, cover::AbstractVector{Float64},
    W::SparseMatrixCSC, src::AbstractVector, mask, missingval = nothing)
    rows = SparseArrays.rowvals(W)
    vals = SparseArrays.nonzeros(W)
    cols = SparseArrays.getcolptr(W)
    if _walknonzeros(W)
        p = 1
        nz = SparseArrays.nnz(W)
        @inbounds while p <= nz
            k = _columnof(cols, p)
            p2 = cols[k+1] - 1
            s = src[k]
            if _has_data_at(mask, k, s, missingval)
                x = _value(s)
                for q in p:p2
                    j = rows[q]
                    v = vals[q]
                    num[j] += v * x
                    cover[j] += v
                end
            end
            p = p2 + 1
        end
        return num
    end
    @inbounds for k in axes(W, 2)
        p1, p2 = cols[k], cols[k+1] - 1
        p1 > p2 && continue
        s = src[k]
        _has_data_at(mask, k, s, missingval) || continue
        x = _value(s)
        for p in p1:p2
            j = rows[p]
            v = vals[p]
            num[j] += v * x
            cover[j] += v
        end
    end
    return num
end

function _accumulate!(num::AbstractVector{Float64}, cover::AbstractVector{Float64},
    W::AbstractMatrix, src::AbstractVector, mask, missingval = nothing)
    @inbounds for k in axes(W, 2)
        s = src[k]
        _has_data_at(mask, k, s, missingval) || continue
        x = _value(s)
        for j in axes(W, 1)
            v = W[j, k]
            num[j] += v * x
            cover[j] += v
        end
    end
    return num
end

# Finalization

"""
    finalize!(out, num, cover, total, policy, missingval = _maskedvalue(eltype(out))) -> out

Finalize one destination chunk after all source blocks have accumulated.

`num` is the weighted sum over the source cells that have data, `cover` the
weight of those cells, and `total` the reference weight the
applied blocks accumulated ([`addreference!`](@ref)) — the denominator the
method reported, or the row sums when it reported none.

  - [`Extensive`](@ref): `num`.
  - [`Weighted`](@ref)`(t)`: `num / cover`, blank where `cover ≤ 0` or
    `cover < t · total`.

`Weighted` always normalizes by `cover` and applies its threshold against
`total`. `missingval` is the sentinel blanked cells receive, and defaults to
`missing` when `out` holds it and NaN otherwise ([`outputmissingval`](@ref)).
`Extensive` returns raw sums and never blanks.
"""
function finalize! end

"""
    has_reference(policy::AbstractMissingPolicy) -> Bool

Return whether `policy` reads the accumulated reference weight. When false,
known-empty chunks can be skipped before their weights are built. When true the
skip is unsafe: a dropped pair's reference weight would be missing from the
coverage [`Weighted`](@ref) blanks against, changing answers.
"""
has_reference(::Extensive) = false
has_reference(policy::Weighted) = policy.threshold > 0

finalize!(out::AbstractVector, num::AbstractVector{Float64},
    cover::AbstractVector{Float64}, total::AbstractVector{Float64},
    policy::AbstractMissingPolicy) =
    finalize!(out, num, cover, total, policy, _maskedvalue(eltype(out)))

function finalize!(out::AbstractVector, num::AbstractVector{Float64},
    cover::AbstractVector{Float64}, total::AbstractVector{Float64},
    ::Extensive, missingval)
    @inbounds for j in eachindex(out, num)
        out[j] = num[j]
    end
    return out
end

function finalize!(out::AbstractVector, num::AbstractVector{Float64},
    cover::AbstractVector{Float64}, total::AbstractVector{Float64},
    policy::Weighted, missingval)
    blank = _blankvalue(eltype(out), missingval)
    t = policy.threshold
    @inbounds for j in eachindex(out, num, cover, total)
        c = cover[j]
        if c <= 0 || c < t * total[j]
            out[j] = blank
        else
            out[j] = num[j] / c
        end
    end
    return out
end

# Cell areas

"""
    cellarea(grid, i::Integer) -> Float64

Return cell `i`'s area on the grid's manifold: `GridInterface.cell_area`, which
a grid with a closed-form area answers directly and every other grid measures
off its polygon.
"""
cellarea(space, i::Integer) = Float64(GridInterface.cell_area(space, Int(i)))

# N-D shaping

"""
    spatialdims(A) -> Tuple{Vararg{Int}}

Return the dimension numbers replaced by regridding. Dimensional arrays use
the cell axis identified by [`dimsource`](@ref), or their X/Y dimensions.
Other arrays use the first two dimensions, or one for a vector. The source
cell count validates the result.
"""
spatialdims(A::AbstractArray) = ndims(A) <= 1 ? (1,) : (1, 2)

function spatialdims(A::DD.AbstractDimArray)
    ds = DD.dims(A)
    cells = findall(_iscellaxis, ds)
    if !isempty(cells)
        length(cells) == 1 || throw(ArgumentError(
            "$(length(cells)) cell dimensions found in $ds; a regrid replaces one cell axis"))
        return (only(cells),)
    end
    pos = Int[]
    for (i, d) in enumerate(ds)
        (d isa DD.Dimensions.XDim || d isa DD.Dimensions.YDim) && push!(pos, i)
    end
    isempty(pos) && return ndims(A) <= 1 ? (1,) : (1, 2)
    length(pos) == 1 && return (pos[1],)
    length(pos) == 2 && return (pos[1], pos[2])
    throw(ArgumentError("$(length(pos)) spatial dimensions found in $(DD.dims(A)); " *
                        "a regrid replaces at most two"))
end

_iscellaxis(d) = dimsource(DD.lookup(d)) !== nothing
_hascellaxis(::AbstractArray) = false
_hascellaxis(A::DD.AbstractDimArray) = any(_iscellaxis, DD.dims(A))

"""
    resolvespatialdims(data, nsrc) -> NTuple{N,Int}

The leading dimensions of `data` that flatten to the source grid's `nsrc`
cells: its cell axis or X/Y dimensions, or the first one or two dimensions of
a plain array. Throws when no leading set matches `nsrc`. Package integrations
call this to read a source the way a regrid does.
"""
function resolvespatialdims(data::AbstractArray, nsrc::Integer)
    sd = spatialdims(data)
    _spatialsize(data, sd) == nsrc && return _checkleading(data, sd)
    alt = length(sd) == 1 ? (1, 2) : (1,)
    !_hascellaxis(data) && ndims(data) >= length(alt) && _spatialsize(data, alt) == nsrc &&
        return _checkleading(data, alt)
    throw(DimensionMismatch(
        "source data of size $(size(data)) does not flatten to the source " *
        "space's $nsrc cells over dimensions $sd"))
end

_spatialsize(data, sd) = prod(ntuple(i -> size(data, sd[i]), length(sd)))

function _checkleading(data, sd)
    sd == ntuple(identity, length(sd)) || throw(ArgumentError(
        "spatial dimensions $sd of the source must come first; " *
        "`permutedims` the source so they do"))
    return sd
end

# Sizes of pass-through dimensions.
_otherdimsizes(data, sd) =
    ntuple(i -> size(data, length(sd) + i), ndims(data) - length(sd))

# Reshape the source to `ncells × nslices` in memory order.
function flatsource(data::AbstractArray, nsrc::Integer, nslices::Integer)
    raw = data isa DD.AbstractDimArray ? parent(data) : data
    has_chunks(raw) && (raw = Array(raw))
    return reshape(raw, Int(nsrc), Int(nslices))
end

# Output is floating point and preserves the source's ability to hold `missing`.
function outputeltype(::Type{Tin}) where {Tin}
    T = nonmissingtype(Tin)
    T <: Real || throw(ArgumentError("cannot regrid data of element type $Tin"))
    F = float(T)
    return Missing <: Tin ? Union{Missing,F} : F
end

"""
    outputeltype(Tin, missingval) -> Type

The floating point element type a regrid of a `Tin` source writes, wide enough
to hold `missingval`. `missing` unions itself in; every other sentinel is a
number the float type already holds, so the result stays concrete.
"""
outputeltype(::Type{Tin}, missingval) where {Tin} =
    nonmissingtype(outputeltype(Tin))

outputeltype(::Type{Tin}, ::Missing) where {Tin} =
    Union{Missing,nonmissingtype(outputeltype(Tin))}

outputeltype(::Type{Tin}, ::Nothing) where {Tin} = outputeltype(Tin)

"""
    outputmissingval(data) -> value

The sentinel a regrid of `data` blanks uncovered destination cells with, and
the `missingval` a labelled result declares. Arrays take `missing` when their
element type holds it and NaN otherwise; a `Rasters.AbstractRaster` inherits
its own `missingval`, so a regrid keeps the nodata convention it was handed.

Pass `missingval` to [`regrid`](@ref) to override it.
"""
outputmissingval(data) = _maskedvalue(outputeltype(eltype(data)))

"""
    destinationmissingval(dest) -> value

The sentinel [`regrid!`](@ref) blanks uncovered cells of `dest` with. A
preallocated destination declares its own nodata convention, so this reads
`dest` where [`outputmissingval`](@ref) reads the source.
"""
destinationmissingval(dest) = _elementblank(eltype(dest))

"""
    wrapoutput(out, data, sd, dstdims, missingval = _maskedvalue(eltype(out))) -> array

Put the destination's own axes `dstdims`, or one flat `Cell` axis when it has
none ([`destinationdims`](@ref)), before the source's unchanged non-spatial
dimensions. Sources that are not dimensional are returned unlabelled.

A destination naming one axis is already the shape the cells were written in,
so the result is labelled over the written array itself; two or more axes split
the leading cell axis by reshaping it. [`rebuildoutput`](@ref) decides what the
labelled result is, and `missingval` is the sentinel it declares.
"""
function wrapoutput(out::AbstractArray, data, sd, dstdims,
    missingval = _maskedvalue(eltype(out)))
    data isa DD.AbstractDimArray || return out
    shaped, newdims = _outputlabels(out, data, sd, dstdims)
    # Declare the value actually written, so a sentinel given in the source's
    # own type reaches the result in the destination's.
    return rebuildoutput(data, shaped, newdims, _blankvalue(eltype(out), missingval))
end

# The destination's axes and the source's pass-through dimensions, over an array
# reshaped to match them.
function _outputlabels(out::AbstractArray, data, sd, dstdims)
    ds = DD.dims(data)
    others = Tuple(ds[i] for i in eachindex(ds) if !(i in sd))
    dstdims === nothing &&
        return out, (DD.Dim{:Cell}(1:size(out, 1)), others...)
    length(dstdims) == 1 && return out, (dstdims..., others...)
    shaped = reshape(out, map(length, dstdims)..., Base.tail(size(out))...)
    return shaped, (dstdims..., others...)
end

"""
    rebuildoutput(data, out, dims, missingval) -> array

Label `out` with `dims` as the result of regridding `data`. A dimensional
source that carries nodata of its own — a `Rasters.AbstractRaster` — rebuilds
into its own array type declaring `missingval`; everything else becomes a plain
`DimArray`, which has no nodata to declare.

Both the eager and the lazy path label through here, so a reader and a
`LazyRegridArray` come back wrapped the same way.
"""
rebuildoutput(data, out::AbstractArray, dims::Tuple, missingval) =
    DD.DimArray(out, dims)

# Whole-domain apply

"""
    applyplan!(out, plan::DirectPlan, src, missingval = _maskedvalue(eltype(out))) -> out

Apply the whole-domain plan to each source column, blanking uncovered cells with
`missingval`. Accumulators are reused across slices, and the reference weights
are the block's own, so a second application of one plan allocates nothing beyond
its accumulators.
"""
function applyplan!(out::AbstractMatrix, plan::DirectPlan, src::AbstractMatrix,
    missingval = _maskedvalue(eltype(out)))
    block = plan.block
    ndst, nsrc = size(block)
    size(src, 1) == nsrc || throw(DimensionMismatch(
        "plan expects $nsrc source cells, got $(size(src, 1))"))
    size(out, 1) == ndst || throw(DimensionMismatch(
        "plan produces $ndst destination cells, output holds $(size(out, 1))"))
    size(out, 2) == size(src, 2) || throw(DimensionMismatch(
        "$(size(src, 2)) source slices into $(size(out, 2)) output slices"))
    num = zeros(Float64, ndst)
    cover = zeros(Float64, ndst)
    # The block's own reference, not a copy: applying one plan again allocates
    # no second reference vector.
    ref = block.reference
    policy = plan.missingpolicy
    mv = plan.missingval
    for s in axes(src, 2)
        fill!(num, 0.0)
        fill!(cover, 0.0)
        x = view(src, :, s)
        applyblock!(num, cover, block, x,
            has_data_everywhere(x, mv) ? nothing : CheckSource(), ref, mv)
        finalize!(view(out, :, s), num, cover, ref, policy, missingval)
    end
    return out
end
