# Conservative weights from spherical intersection areas.

# Candidate discovery descends the grids' trees: the whole grid's sweep tree,
# or the grid's `subtree` over a chunk or any other index set (`_subtree`,
# spaces.jl): its own tree restricted, or a typed chunk's own tree. Leaves
# emit the grids' indices; the block operator maps them to its rows and
# columns through the index maps.

# Held cell polygons

# How each side's cells are read, as the policy of a `GridInterface.GridAndCache`.
# Candidate pairs leave a leaf pairing in index runs: the destination repeats within a
# pairing and the source's few leaf cells cycle across consecutive ones, so a handful of
# recent cells serves most reads. Each assembly task holds its own.
const RECENT_CELLS = GridInterface.Recent(64)

_sourcecells(space) = GridInterface.GridAndCache(space, GridInterface.cell_geometry => RECENT_CELLS)
# The cells `inds` as a grid of their own, whose index is the block row.
_destinationcells(space, inds, policy = RECENT_CELLS) =
    GridInterface.GridAndCache(GridInterface.subset(space, inds), GridInterface.cell_geometry => policy)

"""
    DestinationCache(space, inds, policy = GridInterface.OnRead()) -> DestinationCache or `nothing`

What every block of one destination tile shares: the tile's index set, its
chunk-local index map, its restricted tree, and its cells as a grid whose polygons
are held under `policy`.

  - Under `OnRead()` a polygon is synthesized when a block first measures it, so a
    cell no source overlaps never is. Two tasks that read an empty row at once both
    synthesize it, and one result is kept. Under `Recent(n)` each assembly task holds `n`
    of its own, and the tile shares its tree alone.
  - `nothing` for an empty tile.
"""
struct DestinationCache{I,M,C}
    inds::I
    map::M
    # Untyped on purpose: a compile barrier. `subtree` returns one of several
    # tree types for a grid, and the whole-tile assemblies that read this field
    # would otherwise compile once per type. The clipping loop never reads it.
    tree::Any
    cells::C
end

DestinationCache(space, inds, policy = GridInterface.OnRead()) =
    isempty(inds) ? nothing :
    DestinationCache(inds, indexmap(inds),
        _subtree(space, inds; leaf_capacity = GridInterface.ForSweeps()),
        _destinationcells(space, inds, policy))

Base.show(io::IO, c::DestinationCache) = print(io, "DestinationCache(", length(c.inds), " cells)")

"""
    preparesdestination(method, dst_grid) -> Bool

Whether a build of `method` over `dst_grid` keeps the tile's destination cell
polygons, given room for them.

An area method reads a destination cell's polygon once per overlapping source
leaf, so it keeps them where synthesizing one is expensive
(`GridInterface.has_expensive_cell_geometry`). A point method evaluates at a
destination's sample site and reads no cell polygon, so it keeps none.
"""
preparesdestination(::AbstractRegriddingMethod, ::Any) = false
preparesdestination(::Conservative, dst_space) =
    GridInterface.has_expensive_cell_geometry(dst_space)

"""
    preparedestination(method, dst_space, dst_inds, budget) -> DestinationCache or dst_inds

The destination a tile's builds address: a [`DestinationCache`](@ref), or
`dst_inds` itself for an empty tile.

  - Every polygon a block reads is kept where `method` reads them
    ([`preparesdestination`](@ref)) and `budget` holds them
    ([`destcellsfit`](@ref)), and a few recent ones otherwise. The weights are the
    same, entry for entry.
  - Only a tile with more than one block repays a preparation, so a single-block
    build — the eager whole domain included — takes the index set.
"""
function preparedestination(method::AbstractRegriddingMethod,
    dst_space, dst_inds, budget::Integer)
    isempty(dst_inds) && return dst_inds
    keep = preparesdestination(method, dst_space) &&
           destcellsfit(method, dst_space, length(dst_inds), budget)
    return DestinationCache(dst_space, dst_inds, keep ? GridInterface.OnRead() : RECENT_CELLS)
end

# What a block's destination was named by, an index set or a tile's cache, answers:
# its indices, their index map, the tree, and the cells the clipping loop reads. The
# tree is opaque to inference, so a block's assembly compiles for the one tree type the
# run reaches, behind one dynamic dispatch per block.
_destinationinds(dst_inds) = dst_inds
_destinationinds(cache::DestinationCache) = cache.inds
_destinationmap(dst_inds) = indexmap(dst_inds)
_destinationmap(cache::DestinationCache) = cache.map
_destinationtree(dst_space, dst_inds) =
    Base.inferencebarrier(_subtree(dst_space, dst_inds; leaf_capacity = GridInterface.ForSweeps()))
_destinationtree(::Any, cache::DestinationCache) = cache.tree
_destinationcells(::Any, cache::DestinationCache) = cache.cells

# Intersection operator

# The pair-area operator of a block between two grids.
_intersectionoperator(manifold, src_space, dst_space) =
    ConservativeRegridding.DefaultIntersectionOperator(
        ConservativeRegridding.intersection_algorithm(manifold, src_space, dst_space))

"""
    BlockAreaOperator(inner, dstmap, srcmap, src, dst)

Measure intersections with `inner` and map the grids' indices to chunk-local
block rows and columns (the engine's trees only drive the candidate search).

`src` is the source grid, read by its own indices, and `dst` the destination's
cells, read by block row. Each assembly task takes its own recent cells of both
(`GridInterface.task_local_grid`) and its own clipping cache.
"""
struct BlockAreaOperator{O,DM,SM,S,D}
    inner::O
    dstmap::DM
    srcmap::SM
    src::S
    dst::D
end

ConservativeRegridding.IntersectionReturnStyle(::BlockAreaOperator) =
    ConservativeRegridding.InPlace()

ConservativeRegridding.output_matrix_size(op::BlockAreaOperator, src, dst) =
    (length(op.dstmap), length(op.srcmap))

ConservativeRegridding.task_local_operator(op::BlockAreaOperator) =
    BlockAreaOperator(ConservativeRegridding.task_local_operator(op.inner), op.dstmap, op.srcmap,
        GridInterface.task_local_grid(op.src), GridInterface.task_local_grid(op.dst))

# The source is the subject and the destination is the clip ring. A block emits
# weights only for the pairs both of its chunks contain.
@inline function (op::BlockAreaOperator)(rows, cols, vals, item, _, _)
    i1, i2 = item
    row = blocklocalindex(op.dstmap, i2)
    col = blocklocalindex(op.srcmap, i1)
    (row == 0 || col == 0) && return nothing
    area = op.inner(GridInterface.cell_geometry(op.src, i1), GridInterface.cell_geometry(op.dst, row))
    area > 0 || return nothing
    push!(rows, row)
    push!(cols, col)
    push!(vals, area)
    return nothing
end

# Conservative method

"""
    buildweights!(coo, ::Conservative, dst_space, dst_inds, src_space, src_inds,
                  locator = nothing)

Append spherical intersection areas for the two chunks. Each destination
denominator accumulates its covered area. A conservative block always carries a
denominator, including when coverage is zero. Source and destination manifolds
must match. Intersection discovery and clipping may run in parallel. `locator`
forces how candidate pairs are discovered ([`CandidateLocator`](@ref)); the
weights do not depend on it.

This is the generic [`WeightCOO`](@ref) route, which any method may build
through. [`pairblock`](@ref)`(::Conservative, …)` is the route a conservative
plan takes, and reaches the same weights without a coordinate list.
"""
function buildweights!(coo::WeightCOO, ::Conservative,
    dst_space, dst_inds, src_space, src_inds,
    locator::Union{Nothing,CandidateLocator} = nothing)
    isempty(dst_inds) && return coo
    markdenominated!(coo)
    isempty(src_inds) && return coo

    return _fillcoo!(coo, _measure(locator, dst_space, dst_inds, src_space, src_inds))
end

"""
    pairblock(::Conservative, dst_space, dst, src_space, src_inds[, locator]) -> WeightBlock

Adopt the assembled sparse matrix of intersection areas as the block's weights,
reading each destination's denominator off it once. Every conservative block —
the eager whole domain and a chunk pair alike — is built here. `locator`
forces how the candidate pairs are discovered ([`CandidateLocator`](@ref)) and
leaves the weights unchanged.

  - The values, their CSC layout, and the denominator accumulation order are the
    generic [`WeightCOO`](@ref) route's, bit for bit.
  - `dst` is the destination's index set, whose tree is built here, or a tile's
    [`DestinationCache`](@ref), which brings its tree and polygons. The weights
    are the same, entry for entry.
"""
pairblock(::Conservative, dst_space, dst_inds, src_space, src_inds,
    locator::Union{Nothing,CandidateLocator} = nothing) =
    _conservativeblock(locator, dst_space, dst_inds, src_space, src_inds)
pairblock(::Conservative, dst_space, dst::DestinationCache, src_space, src_inds,
    locator::Union{Nothing,CandidateLocator} = nothing) =
    _conservativeblock(locator, dst_space, dst, src_space, src_inds)

function _conservativeblock(locator, dst_space, dst, src_space, src_inds)
    dst_inds = _destinationinds(dst)
    # A degenerate side keeps the generic route's exact semantics, including
    # which of the two sides reports a denominator.
    (isempty(dst_inds) || isempty(src_inds)) && return invoke(pairblock,
        Tuple{AbstractRegriddingMethod,Any,Any,Any,Any},
        Conservative(), dst_space, dst_inds, src_space, src_inds)
    block = _measure(locator, dst_space, dst, src_space, src_inds)
    return WeightBlock(block, _blockdenom(block, length(dst_inds)))
end

# The block's intersection areas, `dst` named by index set or by a tile's cache.
function _measure(locator, dst_space, dst, src_space, src_inds)
    m = _sharedmanifold(dst_space, src_space)
    # The wrappers' types are known only when they are built: one dynamic dispatch per
    # block, and no inference over the types they might have had.
    op = Base.inferencebarrier(BlockAreaOperator)(_intersectionoperator(m, src_space, dst_space),
        _destinationmap(dst), indexmap(src_inds),
        _sourcecells(src_space), _destinationcells(dst_space, dst))
    return _intersectionareas(m, locator, dst_space, dst, src_space, src_inds, op)
end

# A method that reads no prepared geometry still takes the destination a tile
# prepared, and names its cells.
pairblock(method::AbstractRegriddingMethod, dst_space,
    dst::DestinationCache, src_space, src_inds) =
    pairblock(method, dst_space, dst.inds, src_space, src_inds)

pairblock(method::AbstractRegriddingMethod, dst_space,
    dst::DestinationCache, src_space, src_inds,
    locator::Union{Nothing,CandidateLocator}) =
    pairblock(method, dst_space, dst.inds, src_space, src_inds, locator)

function _sharedmanifold(dst_space, src_space)
    m = GOCore.best_manifold(dst_space)
    m == GOCore.best_manifold(src_space) || throw(ArgumentError(
        "conservative weights need one manifold on both sides: destination is " *
        "$(m), source is $(GOCore.best_manifold(src_space))"))
    return m
end

# `_fillcoo!`'s denominator pass, over an adopted matrix. Assembly types the
# block only as `SparseMatrixCSC`, so the loop needs its own dispatch to specialise.
function _blockdenom(block::SparseArrays.AbstractSparseMatrixCSC, ndst::Int)
    denom = zeros(Float64, ndst)
    rows = SparseArrays.rowvals(block)
    vals = SparseArrays.nonzeros(block)
    @inbounds for col in axes(block, 2), t in SparseArrays.nzrange(block, col)
        w = vals[t]
        w > 0 || continue
        denom[rows[t]] += w
    end
    return denom
end

"""
    _intersectionareas(manifold, locator, dst_grid, dst, src_grid, src_inds, op)
    _intersectionareas(manifold, dst_grid, dst_tree, src_grid, src_tree, op) -> SparseMatrixCSC

Compute intersection areas, threaded when more than one thread is available
and no outer loop is already parallel ([`OUTER_PARALLEL`](@ref)). `dst` is the
destination's index set or its [`preparedestination`](@ref) result.

Both routes run `ConservativeRegridding.intersection_areas` over the two grids
with the block operator. A [`TreeLocator`](@ref) hands the engine the two
grids' restricted trees, whose leaves emit the grids' indices, and the
engine's dual-tree search names the candidate pairs. An
[`AnalyticLocator`](@ref) discovers the pairs itself with
[`overlappairs`](@ref) and hands them to the engine's positional-pairs form.
Either way the operator reads cells through its own two grids and maps indices to block rows and columns. The two routes assemble the
same matrix, entry for entry.
"""
_intersectionareas(m::GOCore.Manifold, ::Nothing, dst_space, dst, src_space, src_inds, op) =
    _intersectionareas(m, _candidatelocator(dst_space, src_space), dst_space, dst,
        src_space, src_inds, op)

function _intersectionareas(m::GOCore.Manifold, ::TreeLocator, dst_space,
    dst, src_space, src_inds, op)
    return _intersectionareas(m, dst_space, _destinationtree(dst_space, dst),
        src_space, _subtree(src_space, src_inds; leaf_capacity = GridInterface.ForSweeps()), op)
end

function _intersectionareas(m::GOCore.Manifold, locator::AnalyticLocator,
    dst_space, dst, src_space, src_inds, op)
    threaded = _innerthreaded()
    pairs = overlappairs(locator, dst_space, _destinationinds(dst), src_space, src_inds;
        threaded = threaded isa GOCore.True)
    ValType = ConservativeRegridding.output_eltype(op, src_space, dst_space)
    return _with_sparse_scratch(ValType) do cache
        ConservativeRegridding.intersection_areas(
            m, threaded, dst_space, src_space, pairs;
            intersection_operator = op, npartitions = Threads.nthreads() * 4, cache)
    end
end

function _intersectionareas(m::GOCore.Manifold, dst_space, dst_tree,
    src_space, src_tree, op)
    threaded = _innerthreaded()
    ValType = ConservativeRegridding.output_eltype(op, src_space, dst_space)
    return _with_sparse_scratch(ValType) do cache
        ConservativeRegridding.intersection_areas(
            m, threaded, dst_space, src_space;
            intersection_operator = op, dst_tree, src_tree, cache)
    end
end

# Assembly scratch is module-owned because the block-build call chain has no
# operation context.  The freelist grows on an empty acquire rather than
# waiting for another build, and its retained size is therefore bounded by the
# peak number of overlapping builds for each value type.
struct _SparseScratchKey{T} end

mutable struct _SparseScratchPool{T}
    lock::ReentrantLock
    free::Vector{ConservativeRegridding.SparseMatrixAssemblyCache{T}}
end

_SparseScratchPool(::Type{T}) where {T} =
    _SparseScratchPool{T}(ReentrantLock(),
        ConservativeRegridding.SparseMatrixAssemblyCache{T}[])

const _SPARSE_SCRATCH_POOL_LOCK = ReentrantLock()
const _SPARSE_SCRATCH_POOLS = Dict{DataType,Any}()

function _sparse_scratch_pool(::Type{T}) where {T}
    key = _SparseScratchKey{T}
    lock(_SPARSE_SCRATCH_POOL_LOCK)
    try
        return get!(_SPARSE_SCRATCH_POOLS, key) do
            _SparseScratchPool(T)
        end::_SparseScratchPool{T}
    finally
        unlock(_SPARSE_SCRATCH_POOL_LOCK)
    end
end

function _acquire_sparse_scratch(pool::_SparseScratchPool{T}) where {T}
    lock(pool.lock)
    try
        return isempty(pool.free) ?
            ConservativeRegridding.SparseMatrixAssemblyCache(T) : pop!(pool.free)
    finally
        unlock(pool.lock)
    end
end

function _release_sparse_scratch!(pool::_SparseScratchPool{T},
    cache::ConservativeRegridding.SparseMatrixAssemblyCache{T}) where {T}
    lock(pool.lock)
    try
        push!(pool.free, cache)
    finally
        unlock(pool.lock)
    end
    return cache
end

function _with_sparse_scratch(f, ::Type{T}) where {T}
    pool = _sparse_scratch_pool(T)
    cache = _acquire_sparse_scratch(pool)
    try
        return f(cache)
    finally
        _release_sparse_scratch!(pool, cache)
    end
end

# Copy stored entries directly to avoid `findnz` allocations.
function _fillcoo!(coo::WeightCOO, block::SparseArrays.AbstractSparseMatrixCSC)
    rows = SparseArrays.rowvals(block)
    vals = SparseArrays.nonzeros(block)
    @inbounds for col in axes(block, 2), t in SparseArrays.nzrange(block, col)
        w = vals[t]
        w > 0 || continue
        addweight!(coo, rows[t], col, w)
        adddenom!(coo, rows[t], w)
    end
    return coo
end

function _fillcoo!(coo::WeightCOO, block::AbstractMatrix)
    @inbounds for col in axes(block, 2), row in axes(block, 1)
        w = block[row, col]
        w > 0 || continue
        addweight!(coo, row, col, w)
        adddenom!(coo, row, w)
    end
    return coo
end
