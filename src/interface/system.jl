# ---------------------------------------------------------------------------
# Hierarchical-grid fast-path contracts. Arguments use `(sys, c)` with any
# target level last; cell ids encode their own level. Overrides must preserve
# base-interface semantics. `Hierarchy` declares and documents the verbs it owns
# (`levels`, `children`, `descendant_range`, ...).
# ---------------------------------------------------------------------------

# ===========================================================================
# The implementor surface. Each entry states whether it is required or
# defaulted; `AbstractHierarchicalGridSystem` tabulates the split.
# ===========================================================================

"""
    ncells(sys::AbstractHierarchicalGridSystem, l::Integer) -> Int
    cell_id(sys::AbstractHierarchicalGridSystem, l::Integer, i::Int) -> AbstractCellID
    globalindex(sys::AbstractHierarchicalGridSystem, c::AbstractCellID) -> Union{Int,Nothing}
    cell_boundary(sys::AbstractHierarchicalGridSystem, c::AbstractCellID)
    cell_centroid(sys::AbstractHierarchicalGridSystem, c::AbstractCellID)

A complete level of `sys`, cell by cell: the five methods a system writes and
[`HierarchicalLevelGrid`](@ref) forwards GridInterface's verbs to, after these
checks:

  - `cell_id`: `i in 1:ncells(sys, l)`.
  - `globalindex`: `c` is converted to `first(cellidtypes(sys))` and is at the
    grid's level. The method still answers `nothing` for an id that names no cell.
  - `cell_boundary`, `cell_centroid`: `c` is at the grid's level. It is not
    converted, so a system that accepts an alternate scheme here writes that
    method.

A boundary that is curved in the system's chart is densified: its consecutive
points are joined by great-circle arcs. Such a system also overrides
[`cell_area`](@ref), and [`cell_corners`](@ref) to leave the added points out.
"""
ncells(::AbstractHierarchicalGridSystem, ::Integer)

"""
    maxneighbors(sys::AbstractHierarchicalGridSystem, connectivity = Vertex()) -> Union{Int,Nothing}
    maxneighbors(sys::AbstractHierarchicalGridSystem, k::Integer, connectivity = Vertex()) -> Union{Int,Nothing}

A system declares the bound for all its levels. Its grids, subsets and cell
containers answer the system's.
"""
maxneighbors(::AbstractHierarchicalGridSystem, ::Connectivity) = nothing

maxneighbors(sys::AbstractHierarchicalGridSystem) = maxneighbors(sys, Vertex())

"""
    winding(sys::AbstractHierarchicalGridSystem, connectivity = Vertex()) -> Winding

The order of a system's [`one_ring`](@ref), which its grids answer; `Unordered()`
by default. [`neighbors`](@ref) and [`ring`](@ref) at `k >= 2` carry a declared
turn outward from the one-rings. Without one they sort each ring by its
centroids' azimuths, which is slower and gives the same order.
"""
winding(::AbstractHierarchicalGridSystem, ::Connectivity) = Unordered()

winding(sys::AbstractHierarchicalGridSystem) = winding(sys, Vertex())

"""
    maxring(sys::AbstractHierarchicalGridSystem, k, connectivity = Vertex()) -> Union{Int,Nothing}

A system declares its ring law here (`6k` on a hexagonal system, `8k` on a
vertex-connected quadrilateral one), for every `k` including `k == 0`, which is
`1`. [`maxneighbors`](@ref)`(sys, k, connectivity)` sums it.
"""
function maxring(sys::AbstractHierarchicalGridSystem, k::Integer,
        connectivity::Connectivity = Vertex())
    steps = checked_steps(k)
    steps == 0 && return 1
    steps == 1 && return maxneighbors(sys, connectivity)
    return nothing
end

function maxneighbors(sys::AbstractHierarchicalGridSystem, k::Integer,
        connectivity::Connectivity = Vertex())
    steps = checked_steps(k)
    total = 0
    for j in 1:steps
        m = maxring(sys, j, connectivity)
        m === nothing && return nothing
        total += m
    end
    return total
end

"""
    STATIC_RING_CAP
    STATIC_RING_BYTES

Where a declared bound stops buying a stack container: `64` elements, and `768`
bytes of them. Past either, [`static_capacity`](@ref) reports no bound and the
heap path runs instead, exactly as for a system that declared nothing.

Both are **compile-time** limits, not memory ones. `SmallVector{N,T}` is a
distinct type per `N`, so every `N` respecialises the whole neighbourhood stack,
and past the element limit each specialisation also emits more code for the same
work.

The two limits are not the same measurement. `STATIC_RING_CAP` is a cliff: for
an 8-byte id a clip loop emits 315 bytes of native code per element at `N == 64`
and 492 at `N == 65` — a 56% step for one more slot, with no recovery above it
(752 at `N == 96`). `STATIC_RING_BYTES` is not; a 16-byte id shows no such step,
but costs roughly 3.6x as much emitted code per element everywhere, so the byte
limit bounds the total rather than catching a jump — it stops `S2`'s 16-byte
`LevelCell` at 48 elements, its radius-3 disc. For a 4-byte id neither limit is tight: no cliff
appears through `N == 160`, and the element cap is simply conservative.

`benchmark/maxneighbors.jl` part 4 reproduces the ladder.
"""
const STATIC_RING_CAP = 64

@doc (@doc STATIC_RING_CAP)
const STATIC_RING_BYTES = 768

"""
    static_capacity(M, ::Type{T}) -> Union{Val,Nothing}

`Val(M)` when a bound of `M` elements of `T` is worth a stack container, and
`nothing` when it is not — the single decision behind every fixed-capacity
buffer in the neighbourhood family, so the walks and the sweeps cannot disagree
about where the heap path starts.

`nothing` in gives `nothing` out, which is how an undeclared
[`maxneighbors`](@ref) or [`maxring`](@ref) reaches the heap path.
"""
@inline static_capacity(::Nothing, ::Type) = nothing

# Foldable and inlined so that a caller whose `M` is a compile-time constant
# gets a concrete `Val{N}` rather than the abstract `Val` this otherwise infers
# to. That difference decides whether the walk's buffers land on the stack, so
# it is worth spelling out to the compiler.
Base.@assume_effects :foldable @inline function static_capacity(M::Integer,
        ::Type{T}) where {T}
    m = Int(M)
    (0 <= m <= STATIC_RING_CAP && m * sizeof(T) <= STATIC_RING_BYTES) ||
        return nothing
    return Val(m)
end

# ===========================================================================
# Traits with defaults
# ===========================================================================

"""
    cap_inflation(sys::AbstractHierarchicalGridSystem) -> Float64

The factor by which the default [`descendant_extent`](@ref) inflates a cell's own
bounding-cap radius so that the cap covers the cell's entire subtree.

Defaults to `1.2`.

The value bounds how far descendant *geometry* extends beyond a cell's bounding
cap — the ratio of the farthest descendant boundary point's distance from the
cap centre to the cap radius — and must be validated for the system's refinement
geometry. It is not a bound on how far a descendant's own cap extends; caps are
bounds in their own right and may exceed it. Systems overriding `descendant_extent`
ignore it.

Raising it costs query time (looser pruning). Setting it too low is a
correctness bug — see the covering law in [`descendant_extent`](@ref).
"""
cap_inflation(::AbstractHierarchicalGridSystem) = 1.2


# ===========================================================================
# Derived hierarchy operations
#
# Implemented generically in `src/fallbacks/`, and overridden by systems that can
# answer them in closed form.
# ===========================================================================

"""
    descendants(sys::AbstractHierarchicalGridSystem, c::AbstractCellID, l::Integer)

Every descendant of `c` at level `l`, in ascending canonical order, for
`level(c) <= l <= last(levels(sys))`.

`descendants(sys, c, level(c))` is `[c]`. `l < level(c)` throws an
`ArgumentError` (uniformly across systems, so generic code can catch it).

The result is a vector of cell IDs; its storage and mutability depend on the
system. Some systems materialize the IDs, while CopernicusDEM returns a lazy,
read-only vector. Use `collect` when an owned mutable vector is required.
Use [`descendant_range`](@ref DiscreteGlobalGrids.descendant_range) when available, or
`border(descendant_grid(sys, c, l))` when only the border is needed.
"""
function descendants end

"""
    descendant_grid(sys::AbstractHierarchicalGridSystem, c::AbstractCellID, l::Integer; bucket_size = 0) -> PartialGrid

`c`'s subtree at level `l`, as a region: the [`PartialGrid`](@ref) holding every
level-`l` descendant of `c`, rooted at `c`. It is the grid of the cells
[`descendant_range`](@ref DiscreteGlobalGrids.descendant_range) numbers and
[`descendant_extent`](@ref) bounds.

This is the one spelling of a subtree as a grid. It is what gives the subtree
family the same currency every other region has —
`halo(descendant_grid(sys, c, l))`, `border(descendant_grid(sys, c, l))`,
`adjacency(descendant_grid(sys, c, l); halo = 1)` — rather than a parallel set
of verbs taking `(sys, c, l)` argument tuples. (GridInterface's
`subtree(grid, cells)` is a different thing: a spatial tree restricted to some
cells of one grid.)

`l < level(c)` throws an `ArgumentError`. Construction is `O(1)` where
[`has_sorted_subtrees`](@ref) holds, since the ids are then the level grid's own
over a known index range; elsewhere it materialises
[`descendants`](@ref). `bucket_size` is [`PartialGrid`](@ref)'s.
"""
function descendant_grid end

"""
    border_engine(sys, c, target::Int, connectivity)
    interior_engine(sys, c, target::Int, connectivity)
    halo_engine(sys, c, target::Int, connectivity)

Return the iteration engine used by `EdgeCellIterator`, `InnerCellIterator`, or
`SubtreeHaloIterator`. A system may override these methods with an `O(border)` or
`O(halo)` traversal; eager operations collect the same engine.

An engine is any iterator over `first(cellidtypes(sys))`. All three methods own their
level validation, so their `ArgumentError`s are the ones the eager verbs raise.

Engine selection uses private dispatch on the system type and is not part of
the public compatibility surface.

The generic border and interior engines scan [`descendant_range`](@ref DiscreteGlobalGrids.descendant_range), or
materialize descendants when [`has_sorted_subtrees`](@ref) is `false`. The
generic halo engine walks cells outside the subtree because a halo is not a
single descendant interval.

Specializations may enumerate conservative candidates, but must filter them by
the requested adjacency. If their preconditions cannot be verified, they must
return `generic_halo_engine(sys, c, target, connectivity)`.
"""
function border_engine end

@doc (@doc border_engine)
function interior_engine end

@doc (@doc border_engine)
function halo_engine end

"""
    lattice_decode(sys, c) -> (ix, iy, face)
    lattice_cell(sys, level::Int, ix, iy, face) -> cell
    face_orientation(sys, face) -> UInt8

Define the face-lattice operations used by the shared square halo traversal.
Only systems with an aligned square lattice per face implement these methods.

`lattice_decode` and `lattice_cell` convert between cell ids and face-local
coordinates, with `face` 0-based and
`(ix, iy)` in `0:2^level - 1`. `face_orientation` is the curve state a face's
root uses before consuming position bits.

The traversal derives seam rectangles by decoding neighbours of border cells.

`SquareBandEngine` also requires these invariants:

 1. `first(cellidtypes(sys)) === LevelCell`. The engine emits `LevelCell` and
    declares it as its `eltype`, unconditionally.
 2. Ids follow `face * faceside^2 + curvecode`, with 0-based face and curve
    code. The emit step constructs ids with this arithmetic.
 3. Interior face adjacency is the 3×3 lattice, so an in-face band requires no
    additional adjacency check.

A fourth square system holding all three subtypes
[`AbstractQuadFaceGridSystem`](@ref) and writes only the three methods above. One
that does not writes its own [`halo_engine`](@ref border_engine) instead.
"""
function lattice_decode end

@doc (@doc lattice_decode)
function lattice_cell end

@doc (@doc lattice_decode)
function face_orientation end

"""
    hex_child_direction(sys, c) -> Int
    seeded_border_engine(sys, c, target::Int, arclen::Int, start::Int)

Define the operations used by the calibrated aperture-7 halo traversal. H3 and
IGeo7 implement them using their subtree-border automata.

`hex_child_direction` returns the index `0:5` of the parent-to-child step on
the direction ring, or `-1` for a centre child or root cell.

`seeded_border_engine` enters the system's border automaton at an arbitrary arc
`(arclen, start)` rather than at the fully exposed `(6, 0)` a subtree root gets:
`c`'s level-`target` descendants reachable along the arc of exposed directions
`start, start+1, …, start+arclen-1 (mod 6)`, ascending, in `O(depth)` memory. It
must carry `c`'s own pentagon deletion on the root frame, since a calibrated arc
is seeded at a cell that may be a pentagon. It declares `SizeUnknown()`: the
closed-form border census counts the `(6, 0)` walk and does not describe a seeded
one.

Neither method validates `c`; `hex_halo_engine` supplies cells returned by
`neighbors` and `children` and performs level validation.
"""
function hex_child_direction end

@doc (@doc hex_child_direction)
function seeded_border_engine end

# The trait's obligation, diagnosed where it is first broken. Without this the
# consumer sees a `MethodError` whose candidate list is other systems' methods.
function descendant_range(sys::AbstractHierarchicalGridSystem, c, l::Integer)
    has_sorted_subtrees(sys) && throw(ArgumentError(
        "$(nameof(typeof(sys))) declares has_sorted_subtrees = true, which obliges " *
        "descendant_range(::$(typeof(sys)), ::$(typeof(c)), ::Integer); it is not implemented"))
    throw(MethodError(descendant_range, (sys, c, l)))
end
