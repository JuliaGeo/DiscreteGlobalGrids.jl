# ---------------------------------------------------------------------------
# Geometry and location
#
# Geometry methods preserve libh3's cell definitions while converting results
# to unit-sphere points.
# ---------------------------------------------------------------------------

"""
    cell_boundary(::H3System, c::H3Cell) -> Helpers.SmallList{6,UnitSphericalPoint}

The cell's six true vertices (five at a pentagon) on the unit sphere,
implicitly closed and counter-clockwise seen from outside, joined by great
circles. Two cells sharing a vertex get bit-identical coordinates: a vertex
strictly inside an icosahedron face is libh3's `cellToBoundary` point, which
every cell computes alike, and any other is its `cellToVertexes` id read
through `vertexToLatLng`.

libh3's own `cellToBoundary` adds *distortion vertices* where a class III
(odd-level) cell crosses an icosahedron edge, bending that edge in the
gnomonic projection. This ring leaves them out: every cell is one convex
spherical polygon (GridInterface's `ConvexCells`), at the cost of an edge
that differs from libh3's by the distortion: a straddling cell's area differs
from libh3's `cellAreaRads2` by exactly that sliver, up to about 12 % at every
class III level (the level still sums to `4π`).

The ring is rotated so that corner `k` and corner `k + 1` are the two
vertices shared with Edge neighbour `k` of [`one_ring`](@ref) — the alignment
GridInterface asks of a counter-clockwise grid.
"""
function cell_boundary(::H3System, c::H3Cell)
    b = H3Native._boundary(c.id)
    if b.numVerts == 6
        # A hexagon with no distortion vertex: libh3's ring is the cell's own six
        # vertices, in `cellToVertexes` order.
        res = level(c)
        own = ntuple(k -> _unit_xyz(@inbounds b.verts[k]), Val(6))
        face, gap = _nearest_face(_vertex_sum(own))
        gap > @inbounds(_INTERIOR_GAP[res + 1]) &&
            return _rotated_ring(own, 6, _interior_edge_start(c, face, own))
        # Near an icosahedron edge, a vertex clear of the edge is still the
        # shared one bit for bit; one on or beside it is read through its owner.
        clear = @inbounds _SHARED_VERTEX_GAP[res + 1]
        verts = ntuple(Val(6)) do k
            v = @inbounds own[k]
            _nearest_face(v)[2] > clear ? v :
                H3Native.vertex_to_cartesian(H3Native.cell_to_vertex(c.id, k - 1))
        end
        return _rotated_ring(verts, 6, _edge_start(c, verts, 6))
    end
    # A pentagon, or a cell with distortion vertices.
    ids = H3Native.cell_to_vertexes(c.id)
    n = _nvertex_ids(ids)
    verts = ntuple(k -> k > n ? (1.0, 0.0, 0.0) :
                            H3Native.vertex_to_cartesian(@inbounds ids[k]), Val(6))
    return _rotated_ring(verts, n, _edge_start(c, verts, n))
end

@inline _nvertex_ids(ids::NTuple{6,UInt64}) = ids[6] == 0 ? 5 : 6

# The first `n` of `verts` as a ring starting at slot `start`.
@inline function _rotated_ring(verts::NTuple{6,NTuple{3,Float64}}, n::Int, start::Int)
    out = DGG.Helpers.empty_small_list(Val(6), USPoint(1.0, 0.0, 0.0))
    for k in 1:n
        j = start + k - 1
        x, y, z = @inbounds verts[j > n ? j - n : j]
        out = DGG.Helpers.small_push(out, USPoint(x, y, z))
    end
    return out
end

# The slot `k` whose edge, vertex `k` to vertex `k + 1`, the cell shares with
# the first neighbour of `one_ring`: the edge nearest that neighbour's centre.
# Both walks are counter-clockwise from outside, so the rest then line up edge
# for edge. The two shared vertices are one circumradius from the neighbour's
# centre and every other vertex about two or more.
@inline function _edge_start(c::H3Cell, verts::NTuple{6,NTuple{3,Float64}}, n::Int)
    first_nb = _first_neighbor(c)
    first_nb == 0 && return 1
    p = H3Native.cell_center_cartesian(first_nb)
    start = 1
    nearest = -Inf
    a = @inbounds verts[1]
    da = a[1] * p[1] + a[2] * p[2] + a[3] * p[3]
    for k in 1:n
        b = @inbounds verts[k == n ? 1 : k + 1]
        db = b[1] * p[1] + b[2] * p[2] + b[3] * p[3]
        if da + db > nearest
            nearest = da + db
            start = k
        end
        da = db
    end
    return start
end

# The first cell of `one_ring`, by the same rule it uses.
@inline function _first_neighbor(c::H3Cell)
    ring = one_ring(H3LevelGrid(H3System(), level(c)), c, Edge())
    return isempty(ring) ? H3Native.H3Index(0) : first(ring).id
end

# ---------------------------------------------------------------------------
# libh3's own ring, where it is the shared one
#
# A face's cells are a planar hexagon lattice in integer coordinates, so every
# cell that touches a vertex strictly inside a face computes it from the same
# integers: `cellToBoundary` gives the coordinates `vertexToLatLng` gives through
# the vertex's owner, bit for bit. The two differ, by an ulp or two, only at a
# vertex lying on an icosahedron edge, where the cells either side work in
# different faces.
#
# For a cell whose neighbours' centres are also inside the face, no neighbour is
# a pentagon, so `one_ring` starts at libh3's digit direction `I`, and which
# vertex that is depends only on the base cell's orientation on the face (and,
# under a pentagon base cell, on the cell's leading digit).
# ---------------------------------------------------------------------------

@inline function _unit_xyz(v::H3Native.LatLng)
    cφ = cos(v.lat)
    return (cφ * cos(v.lng), cφ * sin(v.lng), sin(v.lat))
end

@inline _vertex_sum(v::NTuple{6,NTuple{3,Float64}}) =
    (v[1][1] + v[2][1] + v[3][1] + v[4][1] + v[5][1] + v[6][1],
     v[1][2] + v[2][2] + v[3][2] + v[4][2] + v[5][2] + v[6][2],
     v[1][3] + v[2][3] + v[3][3] + v[4][3] + v[5][3] + v[6][3])

# The edge `one_ring` starts at, for a cell well inside `face`: computed once
# for each (base cell, face, leading digit) and then read back. Every thread
# that fills a slot writes the same value.
const _INTERIOR_EDGE_START = zeros(Int8, 122 * 20 * 8)

@inline function _interior_edge_start(c::H3Cell, face::Int, verts::NTuple{6,NTuple{3,Float64}})
    base = Int((c.id >> 45) & 0x7f)
    digit = _is_pentagon_base(base) ? _leading_digit(c) : 0
    slot = (base * 20 + face - 1) * 8 + digit + 1
    start = Int(@inbounds _INTERIOR_EDGE_START[slot])
    if start == 0
        start = _edge_start(c, verts, 6)
        @inbounds _INTERIOR_EDGE_START[slot] = start
    end
    return start
end

# The first non-zero digit of the cell's path, or 0 when every digit is 0.
@inline function _leading_digit(c::H3Cell)
    for k in 1:level(c)
        digit = Int((c.id >> _h3_digit_shift(k)) & 0x07)
        digit == 0 || return digit
    end
    return 0
end

"""
    cell_centroid(::H3System, c::H3Cell) -> UnitSphericalPoint

The cell centre from libh3's `cellToLatLng`, converted to a unit-sphere point.
It is not the mean of the boundary vertices.
"""
function cell_centroid(::H3System, c::H3Cell)
    x, y, z = H3Native.cell_center_cartesian(c.id)
    return USPoint(x, y, z)
end

# ===========================================================================
# Location
# ===========================================================================

# libh3's own O(1) `latLngToCell` inverse, as a cell; `cellat` below repairs it
# to the straight ring `cell_boundary` reports.
function _libh3_cell(grid::H3LevelGrid, p::GO.UnitSphericalPoint)
    lon = atand(p[2], p[1])
    lat = asind(clamp(p[3], -1.0, 1.0))
    return H3Cell(H3Native.lonlat_to_cell(lon, lat, grid.level))
end

# GridInterface's index form: libh3's location, repaired to the straight
# ring `cell_boundary` reports. At class III (odd) levels libh3 locates by its
# bent boundary, which differs from the straight one only in the sliver between
# a cell edge and its distortion vertex on an icosahedron edge. A point farther
# than one cell edge from every icosahedron edge cannot be in a sliver and pays
# 20 dot products. A closer one pays one `cellToBoundary` call, which settles it
# when the point is clear of the cell's edges; only a point on an edge or in a
# sliver pays the containment test on the shared vertices, and the neighbours'.

# The icosahedron's 20 face centres (normalised sums of three adjacent pentagon
# centres) and the chord between adjacent ones: the great circle of their
# shared edge is the bisector plane of the two centres.
const _ICOSA_FACE_CENTERS = let v = [H3Native.cell_center_cartesian(p) for p in H3Native.get_pentagons(0)]
    d(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
    fs = NTuple{3,Float64}[]
    for a in 1:12, b in a+1:12, c in b+1:12
        d(v[a], v[b]) > 0.4 && d(v[a], v[c]) > 0.4 && d(v[b], v[c]) > 0.4 || continue
        s = v[a] .+ v[b] .+ v[c]
        push!(fs, s ./ sqrt(d(s, s)))
    end
    length(fs) == 20 || error("expected 20 icosahedron faces, found $(length(fs))")
    Tuple(fs)
end
const _ADJ_FACE_CHORD = 0.7136441795461800
# An upper bound on an H3 edge's length in radians times sqrt(7)^res
# (0.2206 measured at res 1, 3 and 5).
const _EDGE_LENGTH_BOUND = 0.25

# Whether `p` may lie within one cell edge of an icosahedron edge at `res`: the
# gap between the nearest and second-nearest face centre bounds the distance
# to the nearest face edge from below.
@inline function _near_icosa_edge(p, res::Int)
    d1 = d2 = -2.0
    for f in _ICOSA_FACE_CENTERS
        d = f[1] * p[1] + f[2] * p[2] + f[3] * p[3]
        if d > d1
            d2 = d1; d1 = d
        elseif d > d2
            d2 = d
        end
    end
    return (d1 - d2) / _ADJ_FACE_CHORD < _EDGE_LENGTH_BOUND / sqrt(7.0)^res
end

# The face whose centre is nearest `p`, and the gap to the second-nearest: for
# a unit `p`, `_ADJ_FACE_CHORD` times a lower bound on the sine of its distance
# to the nearest face edge.
@inline function _nearest_face(p)
    d1 = d2 = -2.0
    face = 0
    for (i, f) in enumerate(_ICOSA_FACE_CENTERS)
        d = f[1] * p[1] + f[2] * p[2] + f[3] * p[3]
        if d > d1
            d2 = d1; d1 = d; face = i
        elseif d > d2
            d2 = d
        end
    end
    return face, d1 - d2
end

# `cell_boundary` takes a cell as well inside a face when the sum of its six
# vertices clears this gap: the centre is then more than 1.75 edge bounds from
# every icosahedron edge, past its vertices (one edge away) and its neighbours'
# centres (sqrt(3) edges away). The sum is at most 6 long, so 6 scales the gap
# conservatively.
const _INTERIOR_GAP = ntuple(i -> 6 * _ADJ_FACE_CHORD * 1.75 * _EDGE_LENGTH_BOUND /
                                  sqrt(7.0)^(i - 1), MAX_RESOLUTION + 1)

# A vertex clears this gap when it is more than an eighth of an edge bound from
# every icosahedron edge, and so strictly inside a face.
const _SHARED_VERTEX_GAP = ntuple(i -> _ADJ_FACE_CHORD * _EDGE_LENGTH_BOUND / 8 /
                                       sqrt(7.0)^(i - 1), MAX_RESOLUTION + 1)

# Closed containment in the straight ring of `id` (the half-plane test
# GridInterface applies to `ConvexCells`, with its tolerance).
function _in_straight_ring(id, p)
    ids = H3Native.cell_to_vertexes(id)
    n = _nvertex_ids(ids)
    a1 = H3Native.vertex_to_cartesian(ids[1])
    a = a1
    for k in 1:n
        b = k == n ? a1 : H3Native.vertex_to_cartesian(ids[k + 1])
        nab = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
        nab[1] * p[1] + nab[2] * p[2] + nab[3] * p[3] <
            -1e-12 * sqrt(nab[1]^2 + nab[2]^2 + nab[3]^2) && return false
        a = b
    end
    return true
end

# Whether `p` is inside the straight ring of `c` and farther than
# `_CLEAR_MARGIN` from every edge of it, judged from libh3's own boundary. That
# ring has the cell's vertices to within a few ulps of the shared ones
# `_in_straight_ring` reads (2e-15 at most, measured at every level), which the
# margin absorbs, so `true` here means `true` there. A vertex on an icosahedron
# edge may be a distortion vertex, which sits between two of the cell's own, so
# the chord that skips it is tested as well: a superset of the straight ring's
# edges, and a `false` only sends the point to the exact test.
function _clear_of_straight_ring_edges(c::H3Cell, p)
    b = H3Native._boundary(c.id)
    margin = @inbounds _CLEAR_MARGIN[level(c) + 1]
    n = Int(b.numVerts)
    bent = n > 6        # six vertices are a hexagon's own, with none added
    before = _unit_xyz(@inbounds b.verts[n - 1])
    a = _unit_xyz(@inbounds b.verts[n])
    for k in 1:n
        after = _unit_xyz(@inbounds b.verts[k])
        _clear_left_of(a, after, p, margin) || return false
        bent && _nearest_face(a)[2] < _ON_ICOSA_EDGE_GAP &&
            !_clear_left_of(before, after, p, margin) && return false
        before = a
        a = after
    end
    return true
end

@inline function _clear_left_of(a, b, p, margin)
    nab = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
    return nab[1] * p[1] + nab[2] * p[2] + nab[3] * p[3] >
           margin * sqrt(nab[1]^2 + nab[2]^2 + nab[3]^2)
end

# The sine of the distance that counts as clear of an edge at each level. An
# edge's plane is the cross product of two vertices one edge apart, so its
# rounding error grows as the edge shrinks: 64 ulps over the edge length bounds
# what the two rings' tests can differ by, and takes over from level 10.
const _CLEAR_MARGIN = ntuple(i -> max(1e-10, 64 * eps() * sqrt(7.0)^(i - 1)), MAX_RESOLUTION + 1)

# The face gap under which a vertex counts as on an icosahedron edge (a
# distortion vertex measures 1e-15 at most).
const _ON_ICOSA_EDGE_GAP = 1e-12

"""
    cellat(grid::H3LevelGrid, p::UnitSphericalPoint) -> Int
    cellat(grid::H3LevelGrid, lon::Real, lat::Real) -> Int

The index of the cell containing a point: libh3's O(1) `latLngToCell` inverse,
repaired at class III levels to the straight ring [`cell_boundary`](@ref)
reports (libh3 locates by its bent boundary there).

Never `nothing`: H3 tessellates the whole sphere, so every point is in a cell.

Shared-edge ties follow libh3's deterministic rule. The `(lon, lat)` overload
takes degrees.
"""
function cellat(grid::H3LevelGrid, q::GO.UnitSphericalPoint)
    c = _libh3_cell(grid, q)
    isodd(grid.level) && _near_icosa_edge(q, grid.level) &&
        (c = _straight_ring_cell(grid, c, q))
    return _dense_index(c)
end

# Degrees go to libh3 as they are; only an odd level needs the unit point.
function cellat(grid::H3LevelGrid, lon::Real, lat::Real)
    c = H3Cell(H3Native.lonlat_to_cell(lon, lat, grid.level))
    if isodd(grid.level)
        q = DGG.Fallbacks.unit_point(lon, lat)
        _near_icosa_edge(q, grid.level) && (c = _straight_ring_cell(grid, c, q))
    end
    return _dense_index(c)
end

# The cell whose straight ring holds `q`, given libh3's cell `c` for it.
function _straight_ring_cell(grid::H3LevelGrid, c::H3Cell, q)
    _clear_of_straight_ring_edges(c, q) && return c
    _in_straight_ring(c.id, q) && return c
    for nb in one_ring(grid, c, Edge())
        _in_straight_ring(nb.id, q) && return nb
    end
    return c
end
