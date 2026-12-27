# Tiny hand-written hierarchical systems for the tests of the generic hierarchy
# layer (`DiscreteGlobalGrids.Hierarchy`), independent of any real DGGS. Moved
# here with the hierarchy from GridInterface's own test grids.
import GridInterface as GrI
using GridInterface
using GridInterface.Indices, GridInterface.Geometry, GridInterface.Trees, GridInterface.Location,
    GridInterface.Neighbors, GridInterface.Vertices, GridInterface.Subsets
using GridInterface: AbstractWrappedGrid, split_weight, subtree_indices
using GridInterface: parentindices   # Base exports a parentindices too: name ours explicitly
import DiscreteGlobalGrids.Hierarchy as H
using DiscreteGlobalGrids.Hierarchy
import GeometryOps as GO
import GeometryOpsCore as GOC
using GeometryOps.UnitSpherical: UnitSphericalPoint, SphericalCap
import Extents
import GeoInterface as GI

"A fixed-size ring with no heap storage."
struct SRing{N,P} <: AbstractVector{P}
    pts::NTuple{N,P}
end
Base.size(::SRing{N}) where {N} = (N,)
Base.IndexStyle(::Type{<:SRing}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(r::SRing, i::Int) = r.pts[i]

# The minimal planar grid (no hierarchy): nx × ny unit squares, column-major.
struct TinyPlanar <: GrI.AbstractGrid
    nx::Int
    ny::Int
end
GrI.ncells(g::TinyPlanar) = g.nx * g.ny
GOC.best_manifold(::TinyPlanar) = GOC.Planar()
GrI.cellshape(::TinyPlanar) = GrI.ConvexCells()
function GrI.cell_boundary(g::TinyPlanar, i::Integer)
    1 <= i <= GrI.ncells(g) || throw(BoundsError(g, i))
    x = Float64((i - 1) % g.nx); y = Float64((i - 1) ÷ g.nx)
    return SRing(((x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)))
end

# ---------------------------------------------------------------------------
# A planar hierarchical system: the quadtree of the unit square. Level l has
# 4^l cells in Morton order; index = code + 1. Sorted subtrees, congruent
# refinement, analytic location and neighbours.
# ---------------------------------------------------------------------------
struct QuadCell <: GrI.AbstractCellID
    level::Int32
    code::Int64
end
Base.isless(a::QuadCell, b::QuadCell) = isless((a.level, a.code), (b.level, b.code))
H.level(c::QuadCell) = Int(c.level)

struct QuadSystem <: H.AbstractHierarchicalGridSystem
    maxlevel::Int
end
struct QuadLevelGrid <: GrI.AbstractGrid
    sys::QuadSystem
    level::Int
end

H.levels(s::QuadSystem) = 0:s.maxlevel
H.rootcells(::QuadSystem) = (QuadCell(0, 0),)
Base.parent(::QuadSystem, c::QuadCell) =
    c.level == 0 ? throw(ArgumentError("root has no parent")) : QuadCell(c.level - 1, c.code >> 2)
function H.children(s::QuadSystem, c::QuadCell)
    c.level < s.maxlevel || throw(ArgumentError("no children below maxlevel"))
    b = c.code << 2
    return (QuadCell(c.level + 1, b), QuadCell(c.level + 1, b + 1), QuadCell(c.level + 1, b + 2), QuadCell(c.level + 1, b + 3))
end
function H.levelgrid(s::QuadSystem, l::Integer)
    0 <= l <= s.maxlevel || throw(ArgumentError("level $l outside 0:$(s.maxlevel)"))
    return QuadLevelGrid(s, Int(l))
end
H.has_sorted_subtrees(::QuadSystem) = true
H.has_congruent_refinement(::QuadSystem) = true
function H.descendant_range(::QuadSystem, c::QuadCell, l::Integer)
    d = 2 * (l - c.level)
    d >= 0 || throw(ArgumentError("level $l above the cell"))
    return Int(c.code << d) + 1:Int((c.code + 1) << d)
end
H.descendant_extent(::QuadSystem, c::QuadCell) = _quadbox(c)

# Morton code <-> (ix, iy)
function _demorton(code::Int64)
    ix = 0; iy = 0
    for b in 0:30
        ix |= ((code >> (2b)) & 1) << b
        iy |= ((code >> (2b + 1)) & 1) << b
    end
    return ix, iy
end
function _morton(ix::Int, iy::Int)
    code = Int64(0)
    for b in 0:30
        code |= Int64((ix >> b) & 1) << (2b)
        code |= Int64((iy >> b) & 1) << (2b + 1)
    end
    return code
end
function _quadbox(c::QuadCell)
    ix, iy = _demorton(c.code); h = 1.0 / (1 << c.level)
    return Extents.Extent(X=(ix * h, (ix + 1) * h), Y=(iy * h, (iy + 1) * h))
end

H.system(g::QuadLevelGrid) = g.sys
H.level(g::QuadLevelGrid) = g.level
# The provider's wiring of GridInterface's verbs to the generic hierarchy
# machinery: the hierarchy cursor is its tree, chunks by level its second
# chunking, and a subset of it is covered through the hierarchy.
GrI.treeify(g::QuadLevelGrid, n::Integer) = H.hierarchy_tree(g; bucket=Int(n))
GrI.chunks(g::QuadLevelGrid, l::Integer) = H.hierarchy_chunks(g, l)
GrI.subset_extent(::QuadLevelGrid, s::GrI.Subset) = H.hierarchy_extent(s)
GrI.ncells(g::QuadLevelGrid) = 1 << (2 * g.level)
GOC.best_manifold(::QuadLevelGrid) = GOC.Planar()
GrI.cellshape(::QuadLevelGrid) = GrI.ConvexCells()
function GrI.cell_id(g::QuadLevelGrid, i::Integer)
    1 <= i <= GrI.ncells(g) || throw(BoundsError(g, i))
    return QuadCell(g.level, i - 1)
end
GrI.localindex(g::QuadLevelGrid, c::QuadCell) =
    (c.level == g.level && 0 <= c.code < GrI.ncells(g)) ? Int(c.code) + 1 : nothing
function GrI.cell_boundary(g::QuadLevelGrid, i::Integer)
    e = GrI.cell_extent(g, i)
    return SRing(((e.X[1], e.Y[1]), (e.X[2], e.Y[1]), (e.X[2], e.Y[2]), (e.X[1], e.Y[2])))
end
GrI.cell_extent(g::QuadLevelGrid, i::Integer) = _quadbox(GrI.cell_id(g, i))
GrI.cell_centroid(g::QuadLevelGrid, i::Integer) = (e = GrI.cell_extent(g, i); ((e.X[1] + e.X[2]) / 2, (e.Y[1] + e.Y[2]) / 2))
GrI.cell_area(g::QuadLevelGrid, i::Integer) = 1.0 / GrI.ncells(g)
GrI.location_is_analytic(::QuadLevelGrid) = true
function GrI.cellat(g::QuadLevelGrid, p)
    x, y = Float64(GI.x(p)), Float64(GI.y(p))
    (0 <= x <= 1 && 0 <= y <= 1) || return nothing
    k = 1 << g.level
    ix = min(floor(Int, x * k), k - 1); iy = min(floor(Int, y * k), k - 1)
    return Int(_morton(ix, iy)) + 1
end
GrI.neighbors_are_analytic(::QuadLevelGrid) = true
GrI.maxneighbors(::QuadLevelGrid, ::GrI.Vertex) = 8
GrI.maxneighbors(::QuadLevelGrid, ::GrI.Edge) = 4
GrI.winding(::QuadLevelGrid, ::GrI.Connectivity) = GrI.CounterClockwise()
# counter-clockwise from the neighbour across edge 1 (the bottom edge), aligned with the corners
const _VOFF = ((0, -1), (1, -1), (1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1))
const _EOFF = ((0, -1), (1, 0), (0, 1), (-1, 0))
function GrI.neighbors(g::QuadLevelGrid, i::Integer; connectivity::GrI.Connectivity=GrI.Vertex())
    ix, iy = _demorton(Int64(i - 1)); k = 1 << g.level
    offs = connectivity isa GrI.Edge ? _EOFF : _VOFF
    out = Int[]
    for (dx, dy) in offs
        jx, jy = ix + dx, iy + dy
        (0 <= jx < k && 0 <= jy < k) && push!(out, Int(_morton(jx, jy)) + 1)
    end
    return out
end
GrI.chunks(g::QuadLevelGrid) = g.level >= 1 ? H.hierarchy_chunks(g, 1) : nothing

# The quadtree seen from level 2: 16 roots behind a fanout-4 root index, so the
# generic cursor has group nodes between its synthetic root and the roots.
struct RootedQuad{RI} <: H.AbstractHierarchicalGridSystem
    q::QuadSystem
    ri::RI
end
RootedQuad(q::QuadSystem; fanout=4) = RootedQuad(q, H.RootIndex(RootedQuad(q, nothing); fanout))
H.root_index(s::RootedQuad) = s.ri
H.levels(s::RootedQuad) = 2:s.q.maxlevel
H.rootcells(::RootedQuad) = Tuple(QuadCell(2, k) for k in 0:15)
H.children(s::RootedQuad, c::QuadCell) = H.children(s.q, c)
H.levelgrid(s::RootedQuad, l::Integer) = H.levelgrid(s.q, l)
H.has_sorted_subtrees(::RootedQuad) = true
H.descendant_range(s::RootedQuad, c::QuadCell, l::Integer) = H.descendant_range(s.q, c, l)
H.descendant_extent(::RootedQuad, c::QuadCell) = _quadbox(c)
