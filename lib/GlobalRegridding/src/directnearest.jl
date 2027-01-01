# Nearest-cell regridding without stored weights.

"""
    DirectNearest()

Copy each destination cell's value from the source cell containing its centroid.

Results equal [`NearestCell`](@ref)'s. No weights are stored, so every application of a plan locates each destination cell again. Use
`NearestCell` to apply one plan to many sources or to obtain the weight matrix.

When the centroid lies outside the source or the source cell has no data, the
destination cell gets the missing value under [`Weighted`](@ref) and zero under
[`Extensive`](@ref). For a centroid on a shared cell boundary,
`GridInterface.cellat` of the source grid chooses the cell. Integrals are not
preserved.
"""
struct DirectNearest <: AbstractRegriddingMethod end

outputsampling(::DirectNearest) = DD.Lookups.Points()

supportradius(::DirectNearest, ::Any) = 0.0

# Code that asks for explicit weights gets `NearestCell`'s.
buildweights!(coo::WeightCOO, ::DirectNearest, dst_space, dst_inds,
    src_space, src_inds) =
    buildweights!(coo, NearestCell(), dst_space, dst_inds, src_space, src_inds)

# --------------------------------------------------------------------------
# Eager plan
# --------------------------------------------------------------------------

"""
    NearestDirectPlan(method, missingpolicy, dst_space, src_space, missingval, sampling)

An eager [`DirectNearest`](@ref) plan. It stores the two grids and the options,
and no weights. `missingval` is the source's nodata value. `sampling` overrides
the destination's lookup sampling, and `nothing` uses the method's own.
"""
struct NearestDirectPlan{M<:DirectNearest,P<:AbstractMissingPolicy,
                         D,S,V,
                         L<:Union{Nothing,DD.Lookups.Sampling}} <: AbstractRegriddingPlan
    method::M
    missingpolicy::P
    dst_space::D
    src_space::S
    missingval::V
    sampling::L
end

Base.show(io::IO, plan::NearestDirectPlan) =
    print(io, "NearestDirectPlan(", ncells(plan.dst_space), " ← ",
        ncells(plan.src_space), " cells, no weights)")

"""
    eagerplan(method, missingpolicy, dst_space, src_space, missingval, sampling,
              locator = nothing)

Return the plan `plan_regrid` uses for `method` when `lazy = false`.

The default is a [`DirectPlan`](@ref) over the whole domain, with weights from
[`wholeblock`](@ref). `locator` is passed to that weight build. A method that
stores no weights adds a method returning its own plan type.
"""
eagerplan(method::AbstractRegriddingMethod, missingpolicy::AbstractMissingPolicy,
    dst_space, src_space, missingval, sampling,
    locator::Union{Nothing,CandidateLocator} = nothing) =
    DirectPlan(method, missingpolicy, dst_space, src_space,
        wholeblock(method, dst_space, src_space, locator), missingval, sampling, locator)

eagerplan(method::DirectNearest, missingpolicy::AbstractMissingPolicy,
    dst_space, src_space, missingval, sampling,
    ::Union{Nothing,CandidateLocator} = nothing) =
    NearestDirectPlan(method, missingpolicy, dst_space, src_space, missingval, sampling)

destinationdims(plan::NearestDirectPlan) = destinationdims(plan.dst_space,
    something(plan.sampling, outputsampling(plan.method)))

# The value of a destination cell with no source cell or one without data.
_directblank(::Weighted, ::Type{T}, missingval) where {T} =
    _blankvalue(T, missingval)
_directblank(::Extensive, ::Type{T}, missingval) where {T} = convert(T, 0.0)

function regrid(data, plan::NearestDirectPlan; missingval = outputmissingval(data))
    sd, othersizes, src = _flatten(data, plan)
    ndst = Int(ncells(plan.dst_space))
    out = Array{outputeltype(eltype(data), missingval)}(undef, ndst, othersizes...)
    applyplan!(reshape(out, ndst, prod(othersizes)), plan, src, missingval)
    return wrapoutput(out, data, sd, destinationdims(plan), missingval)
end

function regrid!(dest, data, plan::NearestDirectPlan;
    missingval = destinationmissingval(dest))
    _, othersizes, src = _flatten(data, plan)
    ndst = Int(ncells(plan.dst_space))
    dstdims = destinationdims(plan)
    shaped = dstdims === nothing ? (ndst, othersizes...) :
             (map(length, dstdims)..., othersizes...)
    size(dest) == shaped || size(dest) == (ndst, othersizes...) ||
        throw(DimensionMismatch(
            "destination of size $(size(dest)) cannot hold a regrid of size $shaped"))
    raw = dest isa DD.AbstractDimArray ? parent(dest) : dest
    applyplan!(reshape(raw, ndst, prod(othersizes)), plan, src, missingval)
    return dest
end

"""
    applyplan!(out, plan::NearestDirectPlan, src, missingval = _maskedvalue(eltype(out))) -> out

Fill `out` (destination cells by slices) from `src` (source cells by slices).

A destination cell with no source cell, or one without data, gets
`missingval` under [`Weighted`](@ref) and zero under [`Extensive`](@ref).
Throws `DimensionMismatch` when the sizes of `out` and `src` do not match the
plan. Runs threaded unless an outer loop is already parallel.
"""
function applyplan!(out::AbstractMatrix, plan::NearestDirectPlan, src::AbstractMatrix,
    missingval = _maskedvalue(eltype(out)))
    dst_space, src_space = plan.dst_space, plan.src_space
    ndst = Int(ncells(dst_space))
    size(src, 1) == Int(ncells(src_space)) || throw(DimensionMismatch(
        "plan expects $(ncells(src_space)) source cells, got $(size(src, 1))"))
    size(out, 1) == ndst || throw(DimensionMismatch(
        "plan produces $ndst destination cells, output holds $(size(out, 1))"))
    size(out, 2) == size(src, 2) || throw(DimensionMismatch(
        "$(size(src, 2)) source slices into $(size(out, 2)) output slices"))
    sites = samplesites(dst_space)
    blank = _directblank(plan.missingpolicy, eltype(out), missingval)
    mv = plan.missingval
    if Threads.nthreads() > 1 && !OUTER_PARALLEL[]
        Threads.@threads for j in 1:ndst
            _directcell!(out, src, src_space, sites, j, blank, mv)
        end
    else
        for j in 1:ndst
            _directcell!(out, src, src_space, sites, j, blank, mv)
        end
    end
    return out
end

@inline function _directcell!(out::AbstractMatrix, src::AbstractMatrix,
    src_space, sites, j::Int, blank, mv)
    T = eltype(out)
    i = GridInterface.cellat(src_space, @inbounds sites[j])
    if i === nothing
        @inbounds for s in axes(out, 2)
            out[j, s] = blank
        end
        return out
    end
    k = Int(i)
    @inbounds for s in axes(out, 2)
        x = src[k, s]
        out[j, s] = _has_data(x, mv) ? convert(T, x) : blank
    end
    return out
end

# --------------------------------------------------------------------------
# Lazy reads
# --------------------------------------------------------------------------

"""
    _readdestination!(out, A, cellr, others, nslices)

Read destination cells `cellr` and slices `others` into `out` for a lazy
[`DirectNearest`](@ref) plan.

Each tile is read in two passes. The first locates every destination cell's
source cell and groups the destination cells by source chunk. The second loads
each source chunk once per slice group, in ascending order, and copies its
values. Throws an `ArgumentError` if a tile needs a source chunk that the plan's
dependency relation does not list for it.
"""
function _readdestination!(out::AbstractMatrix,
    A::LazyRegridArray{T,N,NS,NO,AA,P}, cellr::UnitRange{Int},
    others::NTuple{NO,UnitRange{Int}}, nslices::Int) where {T,N,NS,NO,AA,
    P<:ChunkedPlan{DirectNearest}}
    plan = A.plan
    src_space, dst_space = plan.src_space, plan.dst_space
    mv = plan.missingval
    blank = _directblank(plan.missingpolicy, T, A.missingval)
    sites = samplesites(dst_space)
    groups = _slicegroups(A, others)
    strides = _slicestrides(others)
    hold = SourceHold(_emptybuffer(A), databudget(plan.budget), A.stats)
    srcchunks = Int[]
    srcranges = NTuple{NS,UnitRange{Int}}[]
    ch = GridInterface.chunks(src_space)
    slots = zeros(Int, Int(_nchunks(src_space, ch)))
    srcidx = Int[]
    chunkof = Int[]
    perm = Int[]
    starts = Int[]
    cursor = Int[]
    vals = Matrix{T}(undef, 0, nslices)
    for t in _coveringtiles(A, cellr)
        dinds = _tileindices(A, t)
        nd = length(dinds)
        length(srcidx) == nd || (srcidx = Vector{Int}(undef, nd))
        length(chunkof) == nd || (chunkof = Vector{Int}(undef, nd))
        length(perm) == nd || (perm = Vector{Int}(undef, nd))
        size(vals) == (nd, nslices) || (vals = Matrix{T}(undef, nd, nslices))
        fill!(vals, blank)
        # Pass 1: locate.
        empty!(srcchunks)
        @inbounds for j in 1:nd
            s = GridInterface.cellat(src_space, sites[Int(dinds[j])])
            if s === nothing
                srcidx[j] = 0
                chunkof[j] = 0
            else
                si = Int(s)
                srcidx[j] = si
                c = _chunkat(src_space, si, ch)
                chunkof[j] = c
                if slots[c] == 0
                    slots[c] = 1
                    push!(srcchunks, c)
                end
            end
        end
        sort!(srcchunks)
        nc = length(srcchunks)
        @inbounds for k in 1:nc
            slots[srcchunks[k]] = k
        end
        # Reads are scheduled from the dependency relation, so a chunk outside it
        # must be an error.
        bad = _outsiderows(A, t, srcchunks)
        bad == 0 || throw(ArgumentError(_reachmessage(A, t, bad)))
        _sourceranges!(srcranges, A, srcchunks)
        # Counting sort of the tile's cells by source chunk.
        length(starts) == nc + 1 || (starts = Vector{Int}(undef, nc + 1))
        length(cursor) == nc + 1 || (cursor = Vector{Int}(undef, nc + 1))
        fill!(starts, 0)
        @inbounds for j in 1:nd
            c = chunkof[j]
            c == 0 && continue
            starts[slots[c]] += 1
        end
        acc = 1
        @inbounds for k in 1:nc
            n = starts[k]
            starts[k] = acc
            cursor[k] = acc
            acc += n
        end
        starts[nc+1] = acc
        @inbounds for j in 1:nd
            c = chunkof[j]
            c == 0 && continue
            k = slots[c]
            perm[cursor[k]] = j
            cursor[k] += 1
        end
        @inbounds for k in 1:nc
            slots[srcchunks[k]] = 0
        end
        # Pass 2: gather.
        keep = _canhold(hold, srcranges, groups, sizeof(eltype(hold.scratch)))
        for k in 1:nc
            s = srcchunks[k]
            sr = srcranges[k]
            ncell = prod(map(length, sr))
            cmap = indexmap(_ownedindices(src_space, s, ch))
            rng = starts[k]:(starts[k+1]-1)
            for (gi, group) in enumerate(groups)
                gr = _grouprange(others, group)
                if isknownempty(A.source, (sr..., gr...))
                    A.stats.skipped += 1
                    continue
                end
                buf = _sourcefor!(hold, A, (s, gi), sr, gr, group, keep)
                _scattergroup!(vals, buf, ncell, group, strides, srcidx, perm, rng,
                    cmap, mv, blank)
            end
        end
        _writedirect!(out, vals, dinds, cellr)
    end
    return out
end

# Copy one source chunk's values to the destination cells `perm[rng]`.
function _scattergroup!(vals::Matrix{T}, buf::AbstractArray, ncell::Int,
    group::NTuple{NO,UnitRange{Int}}, strides::NTuple{NO,Int}, srcidx::Vector{Int},
    perm::Vector{Int}, rng::UnitRange{Int}, cmap, mv, blank) where {T,NO}
    src = reshape(buf, ncell, :)
    kk = 0
    for I in CartesianIndices(group)
        kk += 1
        col = 1
        @inbounds for d in 1:NO
            col += (I[d] - 1) * strides[d]
        end
        @inbounds for q in rng
            j = perm[q]
            c = blocklocalindex(cmap, srcidx[j])
            x = src[c, kk]
            vals[j, col] = _has_data(x, mv) ? convert(T, x) : blank
        end
    end
    return vals
end

# Write the tile's values that fall inside `cellr` to `out`.
function _writedirect!(out::AbstractMatrix, vals::Matrix, dinds,
    cellr::AbstractUnitRange)
    lo, hi = first(cellr), last(cellr)
    off = lo - 1
    for col in axes(vals, 2)
        @inbounds for (j, p) in enumerate(dinds)
            lo <= p <= hi || continue
            out[p-off, col] = vals[j, col]
        end
    end
    return out
end
