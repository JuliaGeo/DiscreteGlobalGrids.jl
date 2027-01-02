# The radix-4 quad-face family: one aligned `2^l x 2^l` lattice per base face,
# ids `face * 4^l + curvecode`, indices `id + 1`. Everything that follows from
# that identity alone is written once here and dispatches on
# `AbstractQuadFaceGridSystem`; the per-system files keep their charts,
# adjacency, extents, and the three declarations below.

"""
    nbasefaces(sys) -> Int
    systemname(sys) -> String
    idname(sys) -> String

What an [`AbstractQuadFaceGridSystem`](@ref) declares about itself: how many base
faces it has, the name its errors call the system by, and the noun its errors
call a canonical id by (`"nested id"`, `"scaffold ordinal"`, …).
"""
function nbasefaces end

@doc (@doc nbasefaces)
function systemname end

@doc (@doc nbasefaces)
function idname end

"""
    subtree_curve(sys) -> curve
    subtree_orientation(sys, c) -> UInt8

The space-filling curve a subtree's square block is walked in, and the curve
state that block's own root is read under. They default to [`MortonCurve`](@ref)
and `0x0`; a system whose curve advances with depth overrides both.
"""
subtree_curve(::AbstractQuadFaceGridSystem) = MortonCurve()

@doc (@doc subtree_curve)
subtree_orientation(::AbstractQuadFaceGridSystem, ::LevelCell) = 0x0

"""
    nside(level) -> Int64

The face side `2^level`, in cells.
"""
@inline nside(level::Integer) = Int64(1) << Int(level)

"""
    checked_id(sys, c) -> Int64
    checked_id(grid, c) -> Int64

The raw id of `c` after checking it against the system's id range at `c`'s own
level, and in the grid form against the grid's level too. Chart decoders read
this rather than [`rawid`](@ref): an out-of-range id would otherwise decode to
the geometry of a cell that does not exist.
"""
@inline function checked_id(sys::AbstractQuadFaceGridSystem, c::LevelCell)
    l = level(c)
    n = ncells(sys, l)
    0 <= c.cell_number < n || throw(ArgumentError(
        "$(idname(sys)) $(c.cell_number) is out of range 0:$(n - 1) at level $l"))
    return c.cell_number
end

@doc (@doc checked_id)
@inline function checked_id(g::HierarchicalLevelGrid{<:AbstractQuadFaceGridSystem},
        c::LevelCell)
    level(c) == g.level || throw(ArgumentError(
        "cell $c is at level $(level(c)), not the grid's level $(g.level)"))
    return checked_id(g.system, c)
end

# ===========================================================================
# Identity and hierarchy
# ===========================================================================

cellidtypes(::AbstractQuadFaceGridSystem) = (LevelCell,)
has_sorted_subtrees(::AbstractQuadFaceGridSystem) = true

# Four children on the parent's own lattice block: they tile it, and
# `descendant_range` says the same thing about the ids.
has_congruent_refinement(::AbstractQuadFaceGridSystem) = true

# The family contract obliges every subtype to supply `cellat` on its own
# level grid, so the declaration belongs to the family rather than to each.
GridInterface.has_analytic_location(::HierarchicalLevelGrid{<:AbstractQuadFaceGridSystem}) = true

"""
    rootcells(sys::AbstractQuadFaceGridSystem)

The base faces as level-0 cells `LevelCell(0, 0:nbasefaces(sys)-1)`: at level 0
the curve code is empty, so the id *is* the face number.
"""
rootcells(sys::AbstractQuadFaceGridSystem) =
    [LevelCell(0, i) for i in 0:(nbasefaces(sys) - 1)]

"""
    parent(sys::AbstractQuadFaceGridSystem, c) -> LevelCell

The radix-4 parent `index ÷ 4`, one level up. Throws an `ArgumentError` on a
level-0 cell, which is a root.
"""
function Base.parent(sys::AbstractQuadFaceGridSystem, c::LevelCell)
    l = level(c)
    l > 0 || throw(ArgumentError(
        "level-0 $(systemname(sys)) cell $c is a root and has no parent"))
    return LevelCell(l - 1, c.cell_number >> 2)
end

"""
    children(sys::AbstractQuadFaceGridSystem, c)

The four children `4*index .+ (0:3)`, ascending at the next level. Refinement is
a uniform quadtree, so every cell has exactly four. Throws an `ArgumentError` at
the last level, `last(levels(sys))`.
"""
function children(sys::AbstractQuadFaceGridSystem, c::LevelCell)
    l = level(c)
    l < last(levels(sys)) || throw(ArgumentError(
        "$(systemname(sys)) cell $c is at maxlevel $(last(levels(sys))) and has no children"))
    base = c.cell_number << 2
    # fixed capacity: no allocation per node of a tree descent
    return SmallCollections.SmallVector{4,LevelCell}((LevelCell(l + 1, base), LevelCell(l + 1, base + 1),
        LevelCell(l + 1, base + 2), LevelCell(l + 1, base + 3)))
end

"""
    ancestor(sys::AbstractQuadFaceGridSystem, c, l) -> LevelCell

The ancestor at level `l`, in one shift: `index >> 2Δ`.

Sound because the id is `face * 4^level + curvecode` and the curve code is
positional — dropping its low `2Δ` bits drops `Δ` bits from each lattice
coordinate, which is exactly `Δ` steps up the quadtree, and the face term divides
through untouched.
"""
function ancestor(sys::AbstractQuadFaceGridSystem, c::LevelCell, l::Integer)
    target = Int(l)
    lc = level(c)
    target <= lc || throw(ArgumentError(
        "ancestor level $target is deeper than the cell's own level $lc"))
    target >= 0 || throw(ArgumentError(
        "ancestor level $target is above the root level 0"))
    return LevelCell(target, c.cell_number >> (2 * (lc - target)))
end

"""
    descendant_range(sys::AbstractQuadFaceGridSystem, c, l) -> UnitRange{Int}

The contiguous **indices** in `levelgrid(sys, l)` occupied by `c`'s level-`l`
descendants: ids `index * 4^Δ` through `(index + 1) * 4^Δ - 1`, shifted into
1-based indices.

Exact and hole-free in both directions, which is what
`has_sorted_subtrees(sys) == true` asserts: curve order is depth-first order by
construction, the id space is dense, and sibling ranges tile the parent's
exactly.
"""
function descendant_range(sys::AbstractQuadFaceGridSystem, c::LevelCell, l::Integer)
    target = Int(l)
    lc = level(c)
    target >= lc || throw(ArgumentError(
        "descendant level $target is above the cell's own level $lc"))
    target <= last(levels(sys)) || throw(ArgumentError(
        "descendant level $target is past maxlevel $(last(levels(sys)))"))
    shift = 2 * (target - lc)
    lo = c.cell_number << shift
    hi = ((c.cell_number + 1) << shift) - 1
    return Int(lo + 1):Int(hi + 1)
end

"""
    descendants(sys::AbstractQuadFaceGridSystem, c, l)

Every level-`l` descendant of `c`, ascending: the dense, subtree-contiguous
[`descendant_range`](@ref DGG.descendant_range) read off as consecutive ids, with no `children`
recursion and no sort.
"""
function descendants(sys::AbstractQuadFaceGridSystem, c::LevelCell, l::Integer)
    r = descendant_range(sys, c, l)          # validates `l` both ways
    target = Int(l)
    return [LevelCell(target, i - 1) for i in r]
end

# ===========================================================================
# The level grid: size, and indices <-> ids
# ===========================================================================

ncells(sys::AbstractQuadFaceGridSystem, l::Integer) =
    Int(nbasefaces(sys) * (Int64(1) << (2 * Int(l))))

# The grid bounds-checks `i`, so this is the bijection and nothing else.
cell_id(::AbstractQuadFaceGridSystem, l::Integer, i::Int) = LevelCell(l, i - 1)

"""
    globalindex(sys::AbstractQuadFaceGridSystem, c) -> Union{Int,Nothing}

`index + 1` for an in-range id, `nothing` otherwise. The grid has already
rejected a cell from another level and converted any alternate scheme.
"""
function globalindex(sys::AbstractQuadFaceGridSystem, c::LevelCell)
    0 <= c.cell_number < ncells(sys, level(c)) || return nothing
    return Int(c.cell_number + 1)
end

# ===========================================================================
# Subtree engines
#
# A subtree at depth Δ is the aligned `2^Δ x 2^Δ` lattice block on one face, and
# a descendant's offset within the subtree's contiguous id range IS its position
# along the curve inside that block. Ascending id order over the subtree is
# therefore curve order over the block, and the border is the block's perimeter,
# `4*2^Δ - 4` cells. Both connectivities agree: a perimeter cell has an axis
# neighbour outside the block already, and a block flush against a face edge is
# no special case, because its neighbours across the seam are on another face and
# so outside the subtree regardless.
# ===========================================================================

# `descendant_range` validates the target level and yields the block's first id.
function _quad_block(sys::AbstractQuadFaceGridSystem, c::LevelCell, target::Int)
    r = descendant_range(sys, c, target)
    checked_id(sys, c)
    return Int64(first(r)) - 1, Int64(1) << (target - level(c))
end

function border_engine(sys::AbstractQuadFaceGridSystem, c::LevelCell, target::Int,
        connectivity::Connectivity)
    lo, side = _quad_block(sys, c, target)
    return SquareBorderEngine(subtree_curve(sys), lo, target, side,
        subtree_orientation(sys, c))
end

function interior_engine(sys::AbstractQuadFaceGridSystem, c::LevelCell, target::Int,
        connectivity::Connectivity)
    lo, side = _quad_block(sys, c, target)
    return SquareInteriorEngine(subtree_curve(sys), lo, target, side,
        subtree_orientation(sys, c))
end

# The family's `halo_engine` is `Engine`'s: it is the band walk's wiring, and
# the band walk lives beside the other halo engines.

# ===========================================================================
# Chart-independent geometry
# ===========================================================================

# Sample `k` (0-based, of `4nseg`) of the perimeter walk `(x+,y+) → (x-,y+) →
# (x-,y-) → (x+,y-)`; shared so boundary and cap samples are bit-identical.
@inline function _perimeter_uv(x0::Int64, y0::Int64, n::Integer, nseg::Integer, k::Integer)
    e, i = divrem(k, nseg)
    t = i / nseg
    if e == 0
        return ((x0 + 1 - t) / n, (y0 + 1) / n)     # along y = (iy+1)/n
    elseif e == 1
        return (x0 / n, (y0 + 1 - t) / n)           # along x = ix/n
    elseif e == 2
        return ((x0 + t) / n, y0 / n)               # along y = iy/n
    else
        return ((x0 + 1) / n, (y0 + t) / n)         # along x = (ix+1)/n
    end
end

"""
    chart_perimeter(chart, ix, iy, face, nside, nseg) -> Vector{UnitSphericalPoint}

The cell's boundary walked in `nseg` equal chart steps per edge, starting at the
`(x+, y+)` corner and running `(x+,y+) → (x-,y+) → (x-,y-) → (x+,y-)`. `chart` is
the system's `(u, v, face) -> point` map on the unit face square.

Implicitly closed: each edge contributes its start vertex and its interior
points, never its end vertex, so the next edge's start is not duplicated.
`nseg == 1` reproduces the four corners.
"""
function chart_perimeter(chart, ix::Integer, iy::Integer, face::Integer,
        nside::Integer, nseg::Integer)
    x0 = Int64(ix)
    y0 = Int64(iy)
    pts = Vector{USPoint}(undef, 4 * nseg)
    for k in 0:(4 * nseg - 1)
        u, v = _perimeter_uv(x0, y0, nside, nseg, k)
        pts[k + 1] = chart(u, v, face)
    end
    return pts
end

"""
    sampled_cap(center, chart, ix, iy, face, nside, nseg) -> SphericalCap

A cap about `center` covering the region the [`chart_perimeter`](@ref) samples
trace.

- Radius: the sampled maximum, plus half the largest gap between consecutive
  samples, plus one outward ULP; samples stream through running maxima, so no
  vector is built.
- Bounds the whole subtree of a chart-square cell: children tile the parent's
  square and the centre's distance peaks at a corner, which is always a sample.
- `gap/2` is measured slack, not a Lipschitz bound: `gap` is a geodesic chord,
  not chart-edge arc length.
"""
function sampled_cap(center, chart, ix::Integer, iy::Integer, face::Integer,
        nside::Integer, nseg::Integer)
    x0 = Int64(ix)
    y0 = Int64(iy)
    u, v = _perimeter_uv(x0, y0, nside, nseg, 0)
    first = chart(u, v, face)
    rmax = US.spherical_distance(center, first)
    gap = 0.0
    prev = first
    for k in 1:(4 * nseg - 1)
        u, v = _perimeter_uv(x0, y0, nside, nseg, k)
        p = chart(u, v, face)
        rmax = max(rmax, US.spherical_distance(center, p))
        gap = max(gap, US.spherical_distance(prev, p))
        prev = p
    end
    gap = max(gap, US.spherical_distance(prev, first))
    return SphericalCap(center, nextfloat(min(Float64(π), rmax + gap / 2)))
end

"""
    corner_cap(center, chart, ix, iy, face, nside, margin) -> SphericalCap

A cap about `center` from the four chart corners.

- Radius: the farthest corner's angle times `1 + margin`, plus one outward ULP;
  past `π/2` the full sphere, since a vertex bound then stops containing the
  arcs between vertices.
- Sound when the centre's distance over the cell peaks at a corner; the calling
  system owns that argument and its `margin`.
- Children tile the parent's square, so the cap bounds the whole subtree, as
  [`sampled_cap`](@ref) does.
"""
function corner_cap(center, chart, ix::Integer, iy::Integer, face::Integer,
        nside::Integer, margin::Float64)
    x0 = Int64(ix)
    y0 = Int64(iy)
    rmax = 0.0
    for k in 0:3
        u, v = _perimeter_uv(x0, y0, nside, 1, k)
        rmax = max(rmax, US.spherical_distance(center, chart(u, v, face)))
    end
    radius = rmax * (1 + margin)
    radius > Float64(π) / 2 && return full_sphere_cap()
    return SphericalCap(center, nextfloat(radius))
end

"""
    morton_encode(ix, iy) -> Int64

Interleave a lattice coordinate pair into a Z-order code: `ix` occupies the even
bits and `iy` the odd bits. That positional layout is what makes `code ÷ 4` the
parent and `4code .+ (0:3)` the children.

Defined for `0 <= ix, iy < 2^31`, which covers every representable refinement
level; the low 32 bits of each coordinate are the ones interleaved.
"""
@inline function morton_encode(ix::Integer, iy::Integer)
    return Int64(_spread_bits(UInt64(Int64(ix))) | (_spread_bits(UInt64(Int64(iy))) << 1))
end

# Spread the low 32 bits of `x` into the even bit positions of a 64-bit word by
# repeated halving of the gaps: the classic branchless bit-interleave. Constant
# time, unlike a per-bit loop whose cost grows with the refinement level.
@inline function _spread_bits(x::UInt64)
    x &= 0x00000000ffffffff
    x = (x | (x << 16)) & 0x0000ffff0000ffff
    x = (x | (x << 8))  & 0x00ff00ff00ff00ff
    x = (x | (x << 4))  & 0x0f0f0f0f0f0f0f0f
    x = (x | (x << 2))  & 0x3333333333333333
    x = (x | (x << 1))  & 0x5555555555555555
    return x
end

# Inverse of `_spread_bits`: gather the even bit positions back down into the
# low 32 bits, halving the gaps in the opposite order.
@inline function _gather_bits(x::UInt64)
    x &= 0x5555555555555555
    x = (x | (x >> 1))  & 0x3333333333333333
    x = (x | (x >> 2))  & 0x0f0f0f0f0f0f0f0f
    x = (x | (x >> 4))  & 0x00ff00ff00ff00ff
    x = (x | (x >> 8))  & 0x0000ffff0000ffff
    x = (x | (x >> 16)) & 0x00000000ffffffff
    return x
end

"""
    morton_decode(code) -> (ix, iy)

Inverse of [`morton_encode`](@ref): even bits rebuild `ix`, odd bits rebuild
`iy`.
"""
@inline function morton_decode(code::Integer)
    c = UInt64(Int64(code))
    return (Int64(_gather_bits(c)), Int64(_gather_bits(c >> 1)))
end
