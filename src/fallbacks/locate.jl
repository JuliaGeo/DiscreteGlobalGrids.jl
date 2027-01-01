# Generic location and adjacency operations: the one-ring of a system that
# writes none, and the shell walk that carries a one-ring out to distance `k`.

# The lon/lat form of `cellat`, in degrees.
cellat(grid::PackageGrid, lon::Real, lat::Real) = cellat(grid, unit_point(lon, lat))

# The one-ring of a system that writes none: GridInterface's geometric
# neighbours, in GridInterface's order.
function one_ring(grid, c::AbstractCellID, connectivity::Connectivity)
    i = _index_of(grid, c)
    js = GridInterface.fallback_neighbors(GOCore.best_manifold(grid), grid, i, connectivity)
    return typeof(c)[cell_id(grid, j) for j in js]
end

# The walks below run on whatever names a cell to `grid`'s own geometry verbs: a
# typed id on a grid of this package, a local index on any other.
one_ring(grid, i::Int, connectivity::Connectivity) = neighbors(grid, i; connectivity)

function _index_of(grid, c)
    i = localindex(grid, c)
    i === nothing && throw(ArgumentError("cell $c is not a cell of $grid"))
    return i
end

"""
    cellkey(grid, i::Int)
    idkey(grid, c)

What `cell_centroid(grid, key)` and the other geometry verbs read for the cell
at local index `i`, or for the cell with id `c`: the id on a grid of this
package, the local index on any other GridInterface grid.
"""
@inline cellkey(grid::PackageGrid, i::Int) = cell_id(grid, i)
cellkey(grid, i::Int) = i
@inline idkey(grid::PackageGrid, c) = c
idkey(grid, c) = _index_of(grid, c)

@inline _counterclockwise(ring, ::Winding) = ring

function _counterclockwise(ring, ::Clockwise)
    out = collect(ring)
    length(out) > 1 && reverse!(out, 2, length(out))
    return out
end

@inline _counterclockwise(ring::SmallCollections.SmallVector, ::Clockwise) =
    length(ring) <= 1 ? ring : reverse(ring, 2, length(ring))

@inline _ordered_one_ring(grid, c, connectivity) =
    _counterclockwise(one_ring(grid, c, connectivity), winding(grid, connectivity))

"""
    checked_steps(k) -> Int

`k` as an `Int`, or an `ArgumentError` naming it. The one place the neighbourhood
family's non-negativity precondition is written.
"""
function checked_steps(k::Integer)
    steps = Int(k)
    steps >= 0 || throw(ArgumentError("k must be non-negative, got $steps"))
    return steps
end

# ===========================================================================
# The direct shell: what a system with a closed-form k-ring implements
# ===========================================================================

"""
    shell!(out, grid, c, k::Int, connectivity) -> Bool

Append the cells at adjacency distance exactly `k >= 2` from `c` to `out`, in the
order [`ring`](@ref) states, and return `true`; or return `false` with `out`
untouched, and the walk over [`one_ring`](@ref) answers instead. The default
returns `false`.

[`neighbors`](@ref) and [`ring`](@ref) are written over this hook in both their
`Integer` and `Val` forms, and own `k <= 1`. `out` is a `Vector`, or, for a
`Val` radius with a declared [`maxring`](@ref), a
`SmallCollections.MutableSmallVector` with room for the shell.
"""
@inline shell!(out, grid, c, ::Int, ::Connectivity) = false

# ===========================================================================
# The shell walk: ring `k` from one-rings
# ===========================================================================

# Linear membership over a shell. Shells are `O(k)` and hold no duplicates, so
# this beats hashing at every size the walk reaches.
@inline function _member(v, y)
    for x in v
        x == y && return true
    end
    return false
end

# --- fixed-capacity shell buffers -------------------------------------------
#
# `static_capacity(maxring(...), ID)` decides once whether a walk's working
# buffers live on the stack. `MutableSmallVector` rather than `SmallVector`:
# both are allocation-free while they do not escape, but the immutable `push`
# recopies the whole inline buffer, which is 8x slower by the 60 elements a
# level-4 hexagonal disc reaches.

@inline _shellbuf(::Val{N}, ::Type{T}) where {N,T} =
    SmallCollections.MutableSmallVector{N,T}()
@inline _shellbuf(::Nothing, ::Type{T}) where {T} = T[]

@inline _freeze(v::SmallCollections.MutableSmallVector) =
    SmallCollections.SmallVector(v)
@inline _freeze(v::Vector) = v

@inline function _refill!(dst, src)
    empty!(dst)
    for x in src
        push!(dst, x)
    end
    return nothing
end

@inline _absorb!(::Nothing, shell) = nothing
@inline function _absorb!(out, shell)
    for y in shell
        push!(out, y)
    end
    return nothing
end
# One growth per shell. The loop is written out so that a stack `shell` does not
# escape into a call.
@inline function _absorb!(out::Vector, shell)
    n = length(out)
    resize!(out, n + length(shell))
    for i in 1:length(shell)
        @inbounds out[n + i] = shell[i]
    end
    return nothing
end

# Append the cells the frontier `prev1` adds to the next shell. Each one-ring is
# already a turn, so its new cells come off it in order once the arc starts just
# past the inward neighbours, which are contiguous in the turn.
@inline function _fill_shell!(next, grid, connectivity, prev2, prev1)
    for f in prev1
        R = _ordered_one_ring(grid, f, connectivity)
        m = length(R)
        m == 0 && continue
        a = 0
        for i in 1:m
            _member(prev2, @inbounds R[i]) && (a = i)
        end
        for t in 1:m
            y = @inbounds R[mod1(a + t, m)]
            (_member(prev2, y) || _member(prev1, y) || _member(next, y)) &&
                continue
            push!(next, y)
        end
    end
    return nothing
end

"""
    _walk(grid, c, ring1, steps, connectivity, cap, out) -> final shell

Shells `1:steps` about `c`, from its one-ring `ring1` outward. `out` accumulates
every shell in order, and is skipped when it is `nothing`. The returned shell is
a live buffer.

A declared [`winding`](@ref) carries the turn outward through the one-rings;
without one, each outer shell is sorted by measured azimuth. `cap` sizes the
carried walk's buffers. Neither declaration changes the answer.
"""
@inline _walk(grid, c, ring1, steps::Int, connectivity, cap, out) =
    _carried(winding(grid, connectivity)) ?
    _wound_walk(grid, c, ring1, steps, connectivity, cap, out) :
    _measured_walk(grid, c, ring1, steps, connectivity, out)

function _measured_walk(grid, c::T, ring1, steps::Int, connectivity, out) where {T}
    shell = collect(T, ring1)
    _absorb!(out, shell)
    (steps == 1 || isempty(shell)) && return shell
    # One spoke, through the first cell of ring 1, for the whole disc.
    centre = cell_centroid(grid, c)
    frame = _ring_frame(grid, centre, first(shell))
    seen = Set{T}((c,))
    union!(seen, shell)
    for _ in 2:steps
        next = T[]
        for x in shell, y in _ordered_one_ring(grid, x, connectivity)
            y in seen && continue
            push!(seen, y)
            push!(next, y)
        end
        _wind!(next, grid, centre, frame)
        _absorb!(out, next)
        shell = next
        isempty(shell) && break
    end
    return shell
end

@inline function _wound_walk(grid, c::T, ring1, steps::Int, connectivity, cap,
        out) where {T}
    prev1 = _shellbuf(cap, T)
    _refill!(prev1, ring1)
    _absorb!(out, prev1)
    (steps == 1 || isempty(prev1)) && return prev1
    centre = cell_centroid(grid, c)
    frame = _ring_frame(grid, centre, @inbounds prev1[1])
    prev2 = _shellbuf(cap, T)
    push!(prev2, c)
    next = _shellbuf(cap, T)
    for _ in 2:steps
        empty!(next)
        _fill_shell!(next, grid, connectivity, prev2, prev1)
        _pin_phase!(next, grid, centre, frame)
        _absorb!(out, next)
        isempty(next) && return next
        # Shift by copying rather than by rebinding. A three-way rotation makes
        # the buffers indistinguishable to escape analysis, which puts all of
        # them on the heap; holding each one's identity fixed keeps them on the
        # stack, and the copy is O(shell) against one one-ring per member.
        _refill!(prev2, prev1)
        _refill!(prev1, next)
    end
    return prev1
end

# --- the static walk: one fresh buffer per shell ----------------------------
#
# `K` is a type parameter, so this walk unrolls: shell `j` is built once into
# its own buffer and never written again. A buffer that is read, refilled and
# then returned is one the compiler cannot keep on the stack, which is where
# the three-buffer rotation above lands every shell; a buffer with one writer
# and one reader stays an alloca. Every exit freezes the shell it returns, so
# all of them hand back one isbits type.

@inline function _static_shells!(grid, connectivity, centre, frame, prev2, prev1,
        ::Val{J}, ::Val{K}, cap, out) where {J,K}
    next = _shellbuf(cap, eltype(prev1))
    _fill_shell!(next, grid, connectivity, prev2, prev1)
    _pin_phase!(next, grid, centre, frame)
    _absorb!(out, next)
    (J == K || isempty(next)) && return _freeze(next)
    return _static_shells!(grid, connectivity, centre, frame, prev1, next,
        Val(J + 1), Val(K), cap, out)
end

@inline function _static_walk(grid, c::T, ring1, ::Val{K}, connectivity, cap,
        out) where {T,K}
    # Not `_refill!`, whose `empty!` puts the buffer on the heap.
    prev1 = _shellbuf(cap, T)
    for x in ring1
        push!(prev1, x)
    end
    _absorb!(out, prev1)
    (K == 1 || isempty(prev1)) && return _freeze(prev1)
    centre = cell_centroid(grid, c)
    frame = _ring_frame(grid, centre, @inbounds prev1[1])
    prev2 = _shellbuf(cap, T)
    push!(prev2, c)
    return _static_shells!(grid, connectivity, centre, frame, prev2, prev1, Val(2),
        Val(K), cap, out)
end

# ===========================================================================
# Radius two and out: the direct shell, or the walk
# ===========================================================================

# The capacity's type depends on a run-time `steps`, so these two are reached by
# a dynamic dispatch: a function barrier the walk's buffers do not cross. Only
# `out`, whose type does not move with `steps`, comes back.
function _walk_ring!(out::Vector, grid, c, steps::Int, connectivity, cap)
    ring1 = _ordered_one_ring(grid, c, connectivity)
    shell = _walk(grid, c, ring1, steps, connectivity, cap, nothing)
    shell isa typeof(out) && return shell
    _absorb!(out, shell)
    return out
end

function _walk_disc!(out::Vector, grid, c, ring1, steps::Int, connectivity, cap)
    _walk(grid, c, ring1, steps, connectivity, cap, out)
    return out
end

# Rings `1:steps` into `out` by the direct shell, or `false` with `out` part
# filled.
@inline function _direct_disc!(out, grid, c, ring1, steps::Int, connectivity)
    _absorb!(out, ring1)
    for j in 2:steps
        shell!(out, grid, c, j, connectivity) || return false
    end
    return true
end

Base.@constprop :aggressive function _outer_ring(grid, c::T,
        steps::Int, connectivity::Connectivity) where {T}
    out = T[]
    shell!(out, grid, c, steps, connectivity) && return out
    cap = static_capacity(maxring(grid, steps, connectivity), T)
    return _walk_ring!(out, grid, c, steps, connectivity, cap)
end

Base.@constprop :aggressive function _outer_disc(grid, c::T,
        steps::Int, connectivity::Connectivity) where {T}
    out = T[]
    bound = maxneighbors(grid, steps, connectivity)
    bound === nothing || sizehint!(out, bound)
    ring1 = _ordered_one_ring(grid, c, connectivity)
    _direct_disc!(out, grid, c, ring1, steps, connectivity) && return out
    empty!(out)
    cap = static_capacity(maxring(grid, steps, connectivity), T)
    return _walk_disc!(out, grid, c, ring1, steps, connectivity, cap)
end

# `K` is a type parameter, so `maxring` and `static_capacity` fold to a concrete
# `Val{N}` here rather than to the abstract `Val` a run-time `steps` produces.
# That is what lets the buffers, and the result, stay on the stack.
function _outer_ring(grid, c::T, ::Val{K},
        connectivity::Connectivity) where {T,K}
    cap = static_capacity(maxring(grid, K, connectivity), T)
    cap === nothing && return _outer_ring(grid, c, K, connectivity)
    direct = _static_direct_ring(grid, c, K, connectivity, cap)
    direct === nothing || return direct
    ring1 = _ordered_one_ring(grid, c, connectivity)
    _carried(winding(grid, connectivity)) &&
        return _static_walk(grid, c, ring1, Val(K), connectivity, cap, nothing)
    out = _shellbuf(cap, T)
    _absorb!(out, _measured_walk(grid, c, ring1, K, connectivity, nothing))
    return _freeze(out)
end

# The hook's buffer is its own rather than the walk's, so that where the hook
# answers `false` the compiler drops it.
@inline function _static_direct_ring(grid, c::T, k::Int, connectivity, cap) where {T}
    out = _shellbuf(cap, T)
    return shell!(out, grid, c, k, connectivity) ? _freeze(out) : nothing
end
@inline function _static_direct_disc(grid, c::T, ring1, k::Int, connectivity,
        bound) where {T}
    out = _shellbuf(bound, T)
    return _direct_disc!(out, grid, c, ring1, k, connectivity) ? _freeze(out) : nothing
end

function _outer_disc(grid, c::T, ::Val{K},
        connectivity::Connectivity) where {T,K}
    cap = static_capacity(maxring(grid, K, connectivity), T)
    bound = static_capacity(_disc_bound(grid, Val(K), connectivity), T)
    (cap === nothing || bound === nothing) &&
        return _outer_disc(grid, c, K, connectivity)
    ring1 = _ordered_one_ring(grid, c, connectivity)
    direct = _static_direct_disc(grid, c, ring1, K, connectivity, bound)
    direct === nothing || return direct
    out = _shellbuf(bound, T)
    if _carried(winding(grid, connectivity))
        _static_walk(grid, c, ring1, Val(K), connectivity, cap, out)
    else
        _measured_walk(grid, c, ring1, K, connectivity, out)
    end
    return _freeze(out)
end

# `maxneighbors(sys, k, conn)` sums `maxring` in a loop, and a loop is opaque to
# constant folding in a way `maxring`'s own arithmetic is not, so asking it for
# the disc bound loses the constant that the whole `Val` path exists to keep.
# Recursing on the type parameter unrolls into the same additions with every
# `maxring` call at a literal `k`, each of which does fold.
@inline _disc_bound(grid, ::Val{0}, ::Connectivity) = 0
@inline function _disc_bound(grid, ::Val{K},
        connectivity::Connectivity) where {K}
    rest = _disc_bound(grid, Val(K - 1), connectivity)
    rest === nothing && return nothing
    m = maxring(grid, K, connectivity)
    m === nothing && return nothing
    return rest + m
end

@inline _carried(::Union{CounterClockwise,Clockwise}) = true
@inline _carried(::Winding) = false

"""
    _pin_phase!(shell, grid, centre, frame) -> shell

Rotate `shell` — already in turn order — so it starts where [`_wind!`](@ref)
would have put it: at the smallest phase about `frame`'s zero spoke.

Phase increases along a turn and wraps exactly once, so the starting cell is the
wrap point of a rotated sorted sequence and a binary search finds it in
`O(log n)` centroids rather than one per member. That search is only valid
because the sequence really is a rotation of a sorted one, which is what a
declared [`winding`](@ref) asserts and `test_grid_interface` checks.
"""
@inline function _pin_phase!(shell::AbstractVector, grid, centre, frame)
    n = length(shell)
    n <= 1 && return shell
    e1, e2, zero = frame
    # Against a FIXED reference, so the search costs one centroid per step
    # rather than two: phase rises to the end of the turn and restarts, so
    # `phase < phase[1]` is false along the tail and true from the wrap on, and
    # the first index where it holds is the start. No wrap means index 1.
    first_phase = _shell_phase(shell, 1, grid, centre, e1, e2, zero)
    first_phase <= _shell_phase(shell, n, grid, centre, e1, e2, zero) && return shell
    lo, hi = 1, n
    while lo < hi
        mid = (lo + hi) >> 1
        if _shell_phase(shell, mid, grid, centre, e1, e2, zero) >= first_phase
            lo = mid + 1
        else
            hi = mid
        end
    end
    lo == 1 && return shell
    _rotate_left!(shell, lo - 1)
    return shell
end

@inline _shell_phase(shell, i::Int, grid, centre, e1, e2, zero) =
    _phase(_azimuth(centre, e1, e2, cell_centroid(grid, @inbounds shell[i])) - zero)

# Everything that touches the shell here is inlined and index-based: a closure
# or a `view` over the buffer hands its address to code the compiler cannot see
# through, and a stack buffer whose address escapes is a heap buffer.
@inline function _reverse_range!(shell, lo::Int, hi::Int)
    while lo < hi
        @inbounds shell[lo], shell[hi] = shell[hi], shell[lo]
        lo += 1
        hi -= 1
    end
    return shell
end

# Rotate left by `s` with three reversals, so no scratch copy is needed.
@inline function _rotate_left!(shell, s::Int)
    n = length(shell)
    _reverse_range!(shell, 1, s)
    _reverse_range!(shell, s + 1, n)
    _reverse_range!(shell, 1, n)
    return shell
end

# The empty disc, in the container a one-ring of the grid comes in.
@inline _empty_disc(grid, ::Type{T}) where {T} =
    _freeze(_shellbuf(static_capacity(maxneighbors(grid, Vertex()), T), T))

Base.@constprop :aggressive neighbors(grid::PackageGrid, c::AbstractCellID, k::Integer=1;
    connectivity::Connectivity=Vertex()) = disc_ids(grid, c, k, connectivity)
neighbors(grid::PackageGrid, c::AbstractCellID, k::Val;
    connectivity::Connectivity=Vertex()) = disc_ids(grid, c, k, connectivity)

Base.@constprop :aggressive ring(grid::PackageGrid, c::AbstractCellID, k::Integer;
    connectivity::Connectivity=Vertex()) = ring_ids(grid, c, k, connectivity)
ring(grid::PackageGrid, c::AbstractCellID, k::Val;
    connectivity::Connectivity=Vertex()) = ring_ids(grid, c, k, connectivity)

"""
    disc_ids(grid, c, k, connectivity)
    ring_ids(grid, c, k, connectivity)

The ids [`neighbors`](@ref)`(grid, c, k)` and [`ring`](@ref)`(grid, c, k)` answer,
for any GridInterface grid and an `Integer` or `Val` radius. A grid of another
package is walked through its own `neighbors(grid, i)`.
"""
Base.@constprop :aggressive disc_ids(grid::PackageGrid, c, k, connectivity) =
    _disc(grid, c, k, connectivity)
Base.@constprop :aggressive ring_ids(grid::PackageGrid, c, k, connectivity) =
    _ring(grid, c, k, connectivity)

disc_ids(grid, c, k, connectivity) =
    typeof(c)[cell_id(grid, j) for j in _disc(grid, _index_of(grid, c), k, connectivity)]
ring_ids(grid, c, k, connectivity) =
    typeof(c)[cell_id(grid, j) for j in _ring(grid, _index_of(grid, c), k, connectivity)]

Base.@constprop :aggressive function _disc(grid, c, k::Integer, connectivity)
    steps = checked_steps(k)
    steps == 0 && return _empty_disc(grid, typeof(c))
    steps == 1 && return _ordered_one_ring(grid, c, connectivity)
    return _outer_disc(grid, c, steps, connectivity)
end

function _disc(grid, c, ::Val{K}, connectivity) where {K}
    checked_steps(K)
    K == 0 && return _empty_disc(grid, typeof(c))
    K == 1 && return _ordered_one_ring(grid, c, connectivity)
    return _outer_disc(grid, c, Val(K), connectivity)
end

Base.@constprop :aggressive function _ring(grid, c, k::Integer, connectivity)
    steps = checked_steps(k)
    steps == 0 && return typeof(c)[c]
    steps == 1 && return _ordered_one_ring(grid, c, connectivity)
    return _outer_ring(grid, c, steps, connectivity)
end

function _ring(grid, c, ::Val{K}, connectivity) where {K}
    checked_steps(K)
    K == 0 && return typeof(c)[c]
    K == 1 && return _ordered_one_ring(grid, c, connectivity)
    return _outer_ring(grid, c, Val(K), connectivity)
end

# Rotational shell ordering by measured azimuth.

"""
    _ring_frame(grid, centre, anchor) -> (e1, e2, zero)

Tangent basis at `centre` whose zero azimuth points at the cell `anchor`.
Storing the anchor's own azimuth keeps `mod(-eps, 2π)` from winding it to the
end of the order.

An internal extension point, re-exported as
`DiscreteGlobalGrids._ring_frame`: a system walking its own adjacency shells
pairs it with `_wind!` to get the package's ring ordering rather than a private
one.
"""
function _ring_frame(grid, centre, anchor)
    p = cell_centroid(grid, anchor)
    e1, e2 = _tangent_basis(centre, p)
    return (e1, e2, _azimuth(centre, e1, e2, p))
end

"""
    _wind!(shell, grid, centre, frame) -> shell

Sort `shell` in place counter-clockwise about `centre` from `frame`'s zero
spoke, `frame` being a `_ring_frame` triple. Exact azimuth ties go to the
smaller canonical id, so the order is total.

A cell lying ON the spoke begins the ring rather than ends it: `mod` sends an
azimuth a hair below the spoke to nearly a full turn, and which side of an
exactly-aligned cell falls on is decided by the last bit of an `atan`. Phases
within [`SPOKE_ATOL`](@ref) of a full turn are therefore read as zero. This is
the only tolerance in the order contract, and it is far below the angular
separation of two distinct cells at any level.
"""
function _wind!(shell::AbstractVector, grid, centre, frame)
    length(shell) <= 1 && return shell
    e1, e2, zero = frame
    # One centroid per member, not one per comparison: an outer shell has O(k)
    # members and `sort!(by = ...)` would project each of them O(log k) times.
    keyed = [(_phase(_azimuth(centre, e1, e2, cell_centroid(grid, d)) - zero), d)
             for d in shell]
    sort!(keyed)
    for i in eachindex(shell, keyed)
        @inbounds shell[i] = keyed[i][2]
    end
    return shell
end

"""
    SPOKE_ATOL

How close to a full turn a phase must be to count as sitting on the ring's
starting spoke: `1e-9` radians, orders of magnitude below the angular separation
of two distinct cells and orders of magnitude above the `atan` noise it exists
to absorb.
"""
const SPOKE_ATOL = 1e-9

@inline function _phase(a::Float64)
    turn = 2 * Float64(pi)
    p = mod(a, turn)
    return p >= turn - SPOKE_ATOL ? 0.0 : p
end

# Right-handed tangent basis at `centre`, with `e1` toward the anchor and
# `e2 = centre × e1`; increasing azimuth is counter-clockwise from outside.
function _tangent_basis(centre, toward)
    u = (toward[1] - centre[1], toward[2] - centre[2], toward[3] - centre[3])
    radial = u[1] * centre[1] + u[2] * centre[2] + u[3] * centre[3]
    t = (u[1] - radial * centre[1], u[2] - radial * centre[2], u[3] - radial * centre[3])
    n = sqrt(t[1]^2 + t[2]^2 + t[3]^2)
    # Use an arbitrary valid tangent for coincident or antipodal centroids.
    if n <= eps(Float64)
        t = abs(centre[3]) < 0.9 ? (0.0, 0.0, 1.0) : (1.0, 0.0, 0.0)
        radial = t[1] * centre[1] + t[2] * centre[2] + t[3] * centre[3]
        t = (t[1] - radial * centre[1], t[2] - radial * centre[2], t[3] - radial * centre[3])
        n = sqrt(t[1]^2 + t[2]^2 + t[3]^2)
    end
    e1 = (t[1] / n, t[2] / n, t[3] / n)
    e2 = (centre[2] * e1[3] - centre[3] * e1[2],
        centre[3] * e1[1] - centre[1] * e1[3],
        centre[1] * e1[2] - centre[2] * e1[1])
    return e1, e2
end

# The azimuth of `p` about `centre`, in the `(e1, e2)` frame: `p`'s offset
# projected into the tangent plane, then read as an angle.
function _azimuth(centre, e1, e2, p)
    u = (p[1] - centre[1], p[2] - centre[2], p[3] - centre[3])
    radial = u[1] * centre[1] + u[2] * centre[2] + u[3] * centre[3]
    t = (u[1] - radial * centre[1], u[2] - radial * centre[2], u[3] - radial * centre[3])
    return atan(t[1] * e2[1] + t[2] * e2[2] + t[3] * e2[3],
        t[1] * e1[1] + t[2] * e1[2] + t[3] * e1[3])
end
