# ===========================================================================
# Mocks: a conforming hierarchical system and single-fault system wrappers.
# ===========================================================================
"""
    DiscreteGlobalGridsConformanceTesting.Mocks

A conforming hierarchical `CubeSystem` and single-fault wrappers that each take
a correct system and break exactly one hierarchy law.

| mock | family it fails | the one lie |
|---|---|---|
| `BrokenCovering(sys)` | hierarchy | the first root's children miss one cell |
| `BrokenDescendantRange(sys)` | hierarchy | one index too many at the deepest level |

The level grids of a wrapped system are thin explicit types.
"""
module Mocks

import GridInterface
using GridInterface: ncells, cell_id, localindex
const Structured = GridInterface.Structured
import DiscreteGlobalGrids.Hierarchy as H
import GeometryOpsCore as GOC
using GeometryOps.UnitSpherical: UnitSphericalPoint, SphericalCap, spherical_distance

export CubeSystem, CubeCell, CubeGrid, BrokenCovering, BrokenDescendantRange

# ===========================================================================
# CubeSystem: the gnomonic cube, six root faces refined 4-way. Ids are
# `CubeCell(level, idx)` with `idx` 0-based, face-major and Morton-ordered
# within a face, so the hierarchy is arithmetic (children of `idx` are
# `4idx .+ (0:3)`, the parent `idx ÷ 4`), subtrees are contiguous
# (`has_sorted_subtrees`) and `descendant_range` is closed-form. The level grid
# is a member of the structured family (six faces with seams), which answers
# its neighbours, vertices, point location and tree. DGG's test mock, in
# GridInterface's and Hierarchy's terms.
# ===========================================================================

struct CubeCell <: GridInterface.AbstractCellID
    level::Int32
    idx::Int64
end
H.level(c::CubeCell) = Int(c.level)
Base.isless(a::CubeCell, b::CubeCell) = isless((a.level, a.idx), (b.level, b.idx))

struct CubeSystem <: H.AbstractHierarchicalGridSystem
    maxlevel::Int
end
struct CubeGrid <: Structured.AbstractStructuredGrid
    sys::CubeSystem
    level::Int
end

const _FACES = (((1, 0, 0), (0, 1, 0), (0, 0, 1)), ((-1, 0, 0), (0, 0, 1), (0, 1, 0)),
                ((0, 1, 0), (0, 0, 1), (1, 0, 0)), ((0, -1, 0), (1, 0, 0), (0, 0, 1)),
                ((0, 0, 1), (1, 0, 0), (0, 1, 0)), ((0, 0, -1), (0, 1, 0), (1, 0, 0)))
@inline function _cubept(f, u, v)
    N, U, V = _FACES[f]
    x = N[1] + u * U[1] + v * V[1]; y = N[2] + u * U[2] + v * V[2]; z = N[3] + u * U[3] + v * V[3]
    r = sqrt(x^2 + y^2 + z^2)
    return UnitSphericalPoint(x / r, y / r, z / r)
end
_samept(a, b) = all(abs.(a .- b) .< 1e-9)
# the face and side across each face's side, and whether it runs the other way
const _CUBE_SEAMS = let
    corner(f, c) = _cubept(f, ((-1, 1, 1, -1))[c], ((-1, -1, 1, 1))[c])
    ends(f, s) = (corner(f, s), corner(f, mod1(s + 1, 4)))
    ntuple(f -> ntuple(s -> begin
            p, q = ends(f, s)
            for f2 in 1:6, s2 in 1:4
                (f2 == f && s2 == s) && continue
                p2, q2 = ends(f2, s2)
                _samept(p, q2) && _samept(q, p2) && return (f2, s2, true)
                _samept(p, p2) && _samept(q, q2) && return (f2, s2, false)
            end
            error("cube edge ($f, $s) has no partner")
        end, 4), 6)
end
_sidepos(n, i, j, s) = s == 1 ? i : s == 2 ? j : s == 3 ? n + 1 - i : n + 1 - j
_sidecell(n, s, p) = s == 1 ? (p, 1) : s == 2 ? (n, p) : s == 3 ? (n + 1 - p, n) : (1, n + 1 - p)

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

_n(g::CubeGrid) = 1 << g.level
_facecells(g::CubeGrid) = 1 << (2 * g.level)

# --- the system
H.levels(s::CubeSystem) = 0:s.maxlevel
H.rootcells(::CubeSystem) = ntuple(f -> CubeCell(0, f - 1), 6)
Base.parent(::CubeSystem, c::CubeCell) =
    c.level == 0 ? throw(ArgumentError("$c is a root and has no parent")) : CubeCell(c.level - 1, c.idx >> 2)
function H.children(s::CubeSystem, c::CubeCell)
    c.level < s.maxlevel || throw(ArgumentError("$c is at maxlevel $(s.maxlevel) and has no children"))
    b = c.idx << 2
    return ntuple(k -> CubeCell(c.level + 1, b + k - 1), 4)
end
function H.levelgrid(s::CubeSystem, l::Integer)
    0 <= l <= s.maxlevel || throw(ArgumentError("level $l outside 0:$(s.maxlevel)"))
    return CubeGrid(s, Int(l))
end
H.has_sorted_subtrees(::CubeSystem) = true
H.has_congruent_refinement(::CubeSystem) = true
function H.descendant_range(::CubeSystem, c::CubeCell, l::Integer)
    d = 2 * (Int(l) - Int(c.level))
    d >= 0 || throw(ArgumentError("level $l is above $c"))
    return Int(c.idx << d) + 1:Int((c.idx + 1) << d)
end
# the (u, v) box of a cell on its face
function _box(c::CubeCell)
    n = 1 << Int(c.level)
    f, within = divrem(Int(c.idx), n * n)
    ix, iy = _demorton(Int64(within))
    w = 2.0 / n
    return f + 1, -1.0 + w * ix, -1.0 + w * iy, w
end
# The cap from the cell's gnomonic centre to its farthest corner: convex (radius
# below 90°), so it holds the geodesic quad and every descendant inside it.
function H.descendant_extent(::CubeSystem, c::CubeCell)
    f, u0, v0, w = _box(c)
    centre = _cubept(f, u0 + w / 2, v0 + w / 2)
    r = maximum(spherical_distance(centre, _cubept(f, u, v)) for u in (u0, u0 + w), v in (v0, v0 + w))
    return SphericalCap(centre, r + 1e-12)
end

# --- the level grid: identity and the face hooks
H.system(g::CubeGrid) = g.sys
H.level(g::CubeGrid) = g.level
# The system defines the manifold (the unit sphere: the cube's areas are solid
# angles); its level grids report the system's.
GOC.best_manifold(::CubeSystem) = GOC.Spherical(; radius=1.0)
GOC.best_manifold(g::CubeGrid) = GOC.best_manifold(g.sys)
GridInterface.isglobal(::CubeGrid) = true
function GridInterface.cell_id(g::CubeGrid, i::Integer)
    1 <= i <= ncells(g) || throw(BoundsError(g, i))
    return CubeCell(g.level, i - 1)
end
GridInterface.localindex(g::CubeGrid, c::CubeCell) =
    (Int(c.level) == g.level && 0 <= c.idx < ncells(g)) ? Int(c.idx) + 1 : nothing
Structured.nfaces(::CubeGrid) = 6
Structured.facesize(g::CubeGrid, f) = (_n(g), _n(g))
Structured.facevertex(g::CubeGrid, f, a, b) = _cubept(f, -1 + 2(a - 1) / _n(g), -1 + 2(b - 1) / _n(g))
Structured.faceindex(g::CubeGrid, f, i, j) = (f - 1) * _facecells(g) + Int(_morton(i - 1, j - 1)) + 1
Structured.facecolumnmajor(::CubeGrid, f) = false     # Morton order within a face
function Structured.facecell(g::CubeGrid, k)
    f, within = divrem(k - 1, _facecells(g))
    ix, iy = _demorton(Int64(within))
    return (f + 1, ix + 1, iy + 1)
end
function Structured.facecross(g::CubeGrid, f, i, j, s)
    f2, s2, rev = _CUBE_SEAMS[f][s]
    p = _sidepos(_n(g), i, j, s)
    rev && (p = _n(g) + 1 - p)
    i2, j2 = _sidecell(_n(g), s2, p)
    return (f2, i2, j2, s2)
end


# ===========================================================================
# Single-fault wrappers over a correct system: every system verb forwards, the
# level grids are thin pass-throughs that answer the wrapped system.
# ===========================================================================

abstract type WrappedSystem <: H.AbstractHierarchicalGridSystem end
for f in (:levels, :rootcells, :root_tree, :has_sorted_subtrees, :has_congruent_refinement)
    @eval H.$f(w::WrappedSystem) = H.$f(w.sys)
end
H.children(w::WrappedSystem, c) = H.children(w.sys, c)
Base.parent(w::WrappedSystem, c) = Base.parent(w.sys, c)
H.descendant_extent(w::WrappedSystem, c) = H.descendant_extent(w.sys, c)
H.descendant_range(w::WrappedSystem, c, l::Integer) = H.descendant_range(w.sys, c, l)
GOC.best_manifold(w::WrappedSystem) = GOC.best_manifold(w.sys)
H.levelgrid(w::WrappedSystem, l::Integer) = SysGrid(H.levelgrid(w.sys, l), w)

struct SysGrid{G,S}
    grid::G
    sys::S
end
GridInterface.isgrid(::SysGrid) = true
H.system(g::SysGrid) = g.sys
H.level(g::SysGrid) = H.level(g.grid)
for (f, Ts) in GridInterface.WRAPPED_VERBS
    args = GridInterface._fwd_args(Ts)
    @eval GridInterface.$f(g::SysGrid, $(GridInterface._fwd_sig(Ts)...); kw...) =
        GridInterface.$f(g.grid, $(args...); kw...)
end
GridInterface.convertid(::Type{T}, g::SysGrid, c) where {T} = GridInterface.convertid(T, g.grid, c)
GridInterface.cell_boundary!(buf::AbstractVector, g::SysGrid, i::Integer) =
    GridInterface.cell_boundary!(buf, g.grid, i)

"""
    BrokenCovering(sys)

The first root's children miss their last cell: the children of level 0 no
longer partition level 1 (hierarchy family).
"""
struct BrokenCovering{S} <: WrappedSystem
    sys::S
end
function H.children(w::BrokenCovering, c)
    ch = H.children(w.sys, c)
    c == first(H.rootcells(w.sys)) || return ch
    return collect(ch)[1:end-1]
end

"""
    BrokenDescendantRange(sys)

`descendant_range` of a non-root cell to the deepest level is one index
too wide (hierarchy family: the children-recursion oracle and the sibling
partition disagree with it).
"""
struct BrokenDescendantRange{S} <: WrappedSystem
    sys::S
end
function H.descendant_range(w::BrokenDescendantRange, c, l::Integer)
    r = H.descendant_range(w.sys, c, l)
    H.level(c) >= 1 && l == last(H.levels(w.sys)) || return r
    return first(r):last(r)+1
end


end # module Mocks
