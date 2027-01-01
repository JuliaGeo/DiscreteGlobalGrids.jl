# Nested HEALPix uses dense 0-based Morton ids: level `l` is
# `0:12*4^l-1`, children are `4p:4p+3`, and the parent is `p ÷ 4` — the quad-face
# family's arithmetic, which this file declares itself a member of rather than
# rewriting. Grid indices and alternate RING indices are 1-based. Location,
# topology, and subtree extents have direct chart or lattice implementations.

# ===========================================================================
# Types
# ===========================================================================

"""
    HEALPixSystem(; manifold = Spherical()) <: AbstractQuadFaceGridSystem

`manifold` is the sphere the system's grids lie on, and so their unit of length:
areas are in the square of its radius and cell sizes in its radius. The default
is `GeometryOpsCore.Spherical()`; see `best_manifold`.

HEALPix on the unit sphere in nested Morton order. Its twelve equal-area base
pixels refine by aperture 4, giving `12 * 4^l` cells of area
`4π / (12 * 4^l)` at level `l`. Chart edges are not great circles, so
[`cell_boundary`](@ref DGG.cell_boundary) densifies them.

Canonical [`LevelCell`](@ref) ids are 0-based; grid indices and alternate
[`HEALPixRingCell`](@ref) ids are 1-based. Supported levels are `0:29`, the
largest range whose cell count fits `Int64`. Nested ordering makes subtrees
contiguous. Maximum neighbour counts are 8 for `Vertex()` and 4 for `Edge()`.
[`descendant_extent`](@ref) returns a direct subtree cap without generic inflation.
"""
struct HEALPixSystem <: DGG.AbstractQuadFaceGridSystem
    manifold::DGG.Sphere
    HEALPixSystem(; manifold::DGG.GOCore.Spherical=DGG.GOCore.Spherical()) = new(DGG.sphere(manifold))
end

DGG.GOCore.best_manifold(sys::HEALPixSystem) = sys.manifold
Base.show(io::IO, sys::HEALPixSystem) = DGG.show_system(io, "HEALPixSystem", sys.manifold)

# Grid descriptor for all `12 * 4^level` pixels in nested order.
const HEALPixLevelGrid = DGG.HierarchicalLevelGrid{HEALPixSystem}

"""
    HEALPixRingCell(level, cell_number) <: AbstractCellID

A 1-based HEALPix RING pixel number, ordered north-to-south by iso-latitude ring and
west-to-east within each ring. This alternate scheme is compatible with
ring-ordered data vectors but does not preserve subtree order. Convert with
[`convertid`](@ref).
"""
struct HEALPixRingCell <: DGG.AbstractCellID
    level::Int32
    cell_number::Int64
end

DGG.level(c::HEALPixRingCell) = Int(c.level)
DGG.rawid(c::HEALPixRingCell) = c.cell_number
Base.isless(a::HEALPixRingCell, b::HEALPixRingCell) =
    isless((a.level, a.cell_number), (b.level, b.cell_number))
Base.show(io::IO, c::HEALPixRingCell) =
    print(io, "HEALPixRingCell(", c.level, ", ", c.cell_number, ")")

const MAX_LEVEL = 29

# ===========================================================================
# System interface
# ===========================================================================

# The twelve base pixels, which `rootcells` names `LevelCell(0, 0:11)`.
DGG.nbasefaces(::HEALPixSystem) = 12
DGG.systemname(::HEALPixSystem) = "HEALPix"
DGG.idname(::HEALPixSystem) = "nested id"

DGG.cellidtypes(::HEALPixSystem) = (DGG.LevelCell, HEALPixRingCell)
DGG.levels(::HEALPixSystem) = 0:MAX_LEVEL

DGG.maxneighbors(::HEALPixSystem, ::DGG.Vertex) = 8
DGG.maxneighbors(::HEALPixSystem, ::DGG.Edge) = 4

# ===========================================================================
# Alternate index scheme
# ===========================================================================

function DGG.convertid(::Type{HEALPixRingCell}, ::HEALPixSystem, c::DGG.LevelCell)
    l = DGG.level(c)
    return HEALPixRingCell(l, nested_to_ring(c.cell_number, DGG.nside(l)))
end

function DGG.convertid(::Type{DGG.LevelCell}, ::HEALPixSystem, c::HEALPixRingCell)
    l = DGG.level(c)
    return DGG.LevelCell(l, ring_to_nested(c.cell_number, DGG.nside(l)))
end

# ===========================================================================
# Geometry
# ===========================================================================

# HEALPix chart edges are not great circles. Eight great-circle segments per
# edge give 32 boundary vertices and about 0.18% level-independent relative
# area error. A power-of-two count also makes shared-edge sample arguments, and
# therefore vertices, bit-identical across adjacent cells. The relative error
# falls as `nseg^-2`.
const BOUNDARY_SEGMENTS = 8

"""
    _perimeter_points(ix, iy, face, nside, nseg) -> Vector{UnitSphericalPoint}

Return `nseg` chart samples per edge in north → west → south → east order.
The implicitly closed ring omits duplicated edge endpoints; `nseg == 1`
reproduces [`pixel_corners`](@ref).
"""
_perimeter_points(ix::Integer, iy::Integer, face::Integer,
        nside::Integer, nseg::Integer) =
    DGG.chart_perimeter(xyf_to_point, ix, iy, face, nside, nseg)

"""
    cell_boundary(grid, c) -> Vector{UnitSphericalPoint}

Return the implicitly closed boundary counter-clockwise from the north corner,
in north → west → south → east order. Each chart edge is represented by
`BOUNDARY_SEGMENTS` great-circle segments; the four corners occur at vertices
1, 9, 17, and 25. Use [`cell_area`](@ref DGG.cell_area) for the exact equal-area value.
"""
function DGG.cell_boundary(sys::HEALPixSystem, c::DGG.LevelCell)
    nside = DGG.nside(DGG.level(c))
    ix, iy, face = nested_to_xyf(DGG.checked_id(sys, c), nside)
    return _perimeter_points(ix, iy, face, nside, BOUNDARY_SEGMENTS)
end

"""
    cell_corners(grid, c) -> SmallVector{4,UnitSphericalPoint}

The four chart corners of pixel `c` in the order [`cell_boundary`](@ref DGG.cell_boundary) visits
them: north, west, south, east.
"""
function DGG.cell_corners(sys::HEALPixSystem, c::DGG.LevelCell)
    nside = DGG.nside(DGG.level(c))
    ix, iy, face = nested_to_xyf(DGG.checked_id(sys, c), nside)
    return SmallVector{4,GO.UnitSphericalPoint{Float64}}(pixel_corners(ix, iy, face, nside))
end

"""
    cell_area(grid, c) -> Float64

Return the exact equal area in O(1): the solid angle `4π / (12 * 4^level)`
times `radius²` of the grid's manifold. This is
independent of boundary densification; the 32-vertex polygon underestimates it
by about 0.18%.
"""
DGG.cell_area(g::HEALPixLevelGrid, c::DGG.LevelCell) =
    (DGG.checked_id(g, c); DGG.Fallbacks.area_scale(g) * 4 * Float64(π) / DGG.ncells(g))

"""
    cell_centroid(grid, c) -> UnitSphericalPoint

Return the canonical, strictly interior pixel centre: the chart evaluated at
the lattice-cell midpoint.
"""
function DGG.cell_centroid(sys::HEALPixSystem, c::DGG.LevelCell)
    nside = DGG.nside(DGG.level(c))
    ix, iy, face = nested_to_xyf(DGG.checked_id(sys, c), nside)
    return pixel_center(ix, iy, face, nside)
end

# ===========================================================================
# descendant_extent — the subtree cap
# ===========================================================================

# Relative margin on the farthest-corner spherical_distance angle. The centre's
# distance over the chart square peaks at a corner: a dense lattice shows zero
# excess at levels 0-12 and at most 3.9e-8 to level 29 (nanoradian rounding);
# 2^-16 is 400x that. Pinned by the `corner_cap covers the pixel` testset.
const CORNER_CAP_MARGIN = 2.0^-16

"""
    _subtree_cap(ix, iy, face, nside) -> SphericalCap

Return the cap for the pixel and its whole subtree, in O(1).

- [`DGG.corner_cap`](@ref) about [`pixel_center`](@ref) with `CORNER_CAP_MARGIN`.
- Nested refinement subdivides the parent's chart square exactly, so bounding
  the square bounds every descendant.
"""
_subtree_cap(ix::Integer, iy::Integer, face::Integer, nside::Integer) =
    DGG.corner_cap(pixel_center(ix, iy, face, nside), xyf_to_point,
        ix, iy, face, nside, CORNER_CAP_MARGIN)

"""
    descendant_extent(HEALPixSystem(), c) -> SphericalCap

Return the pixel's subtree cap, `_subtree_cap`.

- Caps do not nest: a child's cap is recentred and may reach outside this one,
  which the covering law permits (it bounds descendant polygons, not caps).
"""
function DGG.descendant_extent(::HEALPixSystem, c::DGG.LevelCell)
    l = DGG.level(c)
    nside = DGG.nside(l)
    ix, iy, face = nested_to_xyf(c.cell_number, nside)
    return _subtree_cap(ix, iy, face, nside)
end

"""
    cell_extent(grid::HEALPixLevelGrid, c) -> SphericalCap

The pixel's own cap, `_subtree_cap`, from four chart evaluations.

- Bounds the chart square and is convex (radius below `π/2`), so it also holds
  every great-circle chord of [`cell_boundary`](@ref DGG.cell_boundary).
"""
function DGG.cell_extent(g::HEALPixLevelGrid, c::DGG.LevelCell)
    nside = DGG.nside(DGG.level(c))
    ix, iy, face = nested_to_xyf(DGG.checked_id(g, c), nside)
    return _subtree_cap(ix, iy, face, nside)
end
# closed form, so the authalic wrapper keeps it closed form (centre warped, radius stretched)
DGG.cell_extent(g::DGG.Fallbacks.AuthalicGrid{<:HEALPixLevelGrid}, c::DGG.LevelCell) =
    DGG.Fallbacks._stretched_cell_cap(g, c)

# ===========================================================================
# Location
# ===========================================================================

"""
    cellat(grid, p::UnitSphericalPoint) -> Int

Return the index of the pixel containing `p` via the chart's closed-form
inverse. A complete
level grid covers the sphere, so this never returns `nothing`. Boundary ties
use `point_to_xyf`'s deterministic higher-side `floor` convention. Other
HEALPix implementations may choose a different valid cell at shared borders.
"""
DGG.cellat(g::HEALPixLevelGrid, p::GO.UnitSphericalPoint) =
    DGG.localindex(g, DGG.LevelCell(g.level, point_to_nested(p, g.level)))

# ===========================================================================
# Topology
# ===========================================================================

"""
    one_ring(grid, c, connectivity) -> SmallVector{8,LevelCell}

Return immediate neighbours counter-clockwise from `SW`, as seen from outside
the sphere. Missing entries are omitted and level-0 duplicates keep their
first occurrence to preserve the cycle.
"""
function DGG.one_ring(g::HEALPixLevelGrid, c::DGG.LevelCell, connectivity::DGG.Connectivity)
    DGG.checked_id(g, c)
    raw = nested_neighbors(c.cell_number, g.level)
    out = SmallVector{8,DGG.LevelCell}()
    for m in _neighbor_cycle(connectivity)
        id = raw[m]
        id < 0 && continue
        nb = DGG.LevelCell(g.level, id)
        nb in out && continue
        out = SmallCollections.push(out, nb)
    end
    return out
end

# ===========================================================================
# The direct shell
# ===========================================================================

# Whether the ring at distance `k` enters the quadrant past a face corner that
# is `ax` and `ay` lattice steps away, and the sides
# `(dx, dy, stepx, stepy, n)` of that ring: a square, or a diamond.
_enters_quadrant(::DGG.Vertex, ax, ay, k) = max(ax, ay) <= k
_enters_quadrant(::DGG.Edge, ax, ay, k) = ax + ay <= k
_ring_legs(::DGG.Vertex, k) = ((-k, -k, 1, 0, 2k), (k, -k, 0, 1, 2k),
    (k, k, -1, 0, 2k), (-k, k, 0, -1, 2k))
_ring_legs(::DGG.Edge, k) = ((-k, 0, 1, -1, k), (0, -k, 1, 1, k), (k, 0, -1, 1, k),
    (0, k, -1, -1, k))

"""
    shell!(out, grid::HEALPixLevelGrid, c, k, connectivity) -> Bool

The perimeter of the `(2k + 1)`-square about `c` on the face lattice, or of the
diamond inside it under `Edge()`, read through the face transitions.

Answers `false` where the lattice about `c` is not a plane one: the perimeter
reaches past a degree-3 vertex, or `2k` exceeds a face's side.
"""
@inline function DGG.shell!(out, g::HEALPixLevelGrid, c::DGG.LevelCell, k::Int,
        connectivity::DGG.Connectivity)
    nside = Int64(1) << g.level
    2k <= nside || return false
    ix, iy, f = nested_to_xyf(DGG.checked_id(g, c), nside)
    x, y = Int64(ix), Int64(iy)
    for sx in (-1, 1), sy in (-1, 1)
        ax = sx < 0 ? x + 1 : nside - x
        ay = sy < 0 ? y + 1 : nside - y
        _enters_quadrant(connectivity, ax, ay, k) &&
            _offset_pixel(x, y, f, sx * ax, sy * ay, nside) < 0 && return false
    end
    done = length(out)
    for (dx, dy, stepx, stepy, n) in _ring_legs(connectivity, k), t in 0:(n - 1)
        push!(out, DGG.LevelCell(g.level,
            _offset_pixel(x, y, f, dx + t * stepx, dy + t * stepy, nside)))
    end
    centre = DGG.cell_centroid(g, c)
    southwest = DGG.LevelCell(g.level, _offset_pixel(x, y, f, -1, 0, nside))
    # The perimeter bends at a face edge, so azimuth need not rise along it.
    DGG.Fallbacks._wind!(view(out, (done + 1):length(out)), g, centre,
        DGG._ring_frame(g, centre, southwest))
    return true
end

# ===========================================================================
# GridInterface shape traits
# ===========================================================================

# Cells are equal-area quadrilaterals whose edges are curves of the projection: one simple ring, not promised convex.
GridInterface.cellshape(::HEALPixLevelGrid) = GridInterface.SimpleCells()
GridInterface.edgekind(::HEALPixLevelGrid) = GridInterface.CurvedEdges()
