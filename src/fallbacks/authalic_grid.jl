# Authalic wrappers convert geometry between authalic and geodetic latitude.
# Cell ids, indices, hierarchy, and ordering are unchanged. The two latitudes
# differ by up to 0.1283° for WGS84 — ~14.3 km along a meridian at ±45°, wider
# than a level-8 cell — so overlaying the frames without this is a silent
# misregistration.

# ===========================================================================
# The bound the wrapper is built on
# ===========================================================================

"""
    authalic_stretch(t::Helpers.AuthalicTransform) -> Float64

Lipschitz constant of the authalic-to-geodetic warp `Φ` on the sphere:
`d(Φp, Φq) ≤ authalic_stretch(t) · d(p, q)` for every pair of points, with `d`
the great-circle distance. It equals `1 + Σ 2j|C'_j|` (`1 + 4.4886e-3` for
WGS84), obtained by bounding the north and east components of the warp
differential. It is exactly `1` when `e² = 0`.

Multiplicative rather than additive is what keeps it usable: inflating by the
largest displacement instead puts a 0.13° floor under every node extent, which
swamps the cell itself from about level 8 down.
"""
function authalic_stretch(t::Helpers.AuthalicTransform)
    total = 0.0
    for (j, c) in enumerate(t.inv)
        total += 2 * j * abs(Float64(c))
    end
    return 1 + total
end

"""
    geodetic_point(t::Helpers.AuthalicTransform, p) -> USPoint

Redraw authalic point `p` at its geodetic latitude, preserving longitude.
Poles are fixed, and an `e² = 0` transform returns bit-identical coordinates.
"""
@inline geodetic_point(t::Helpers.AuthalicTransform, p) =
    _warp_latitude(p, ξ -> Helpers.authalic_to_geodetic(t, ξ), t)

"""
    authalic_point(t::Helpers.AuthalicTransform, p) -> USPoint

The inverse of [`geodetic_point`](@ref): a point given in geodetic latitude,
re-drawn on the authalic sphere the grid is tessellated on. This is what
[`cellat`](@ref) runs on its argument before handing it to the wrapped grid.
"""
@inline authalic_point(t::Helpers.AuthalicTransform, p) =
    _warp_latitude(p, ξ -> Helpers.geodetic_to_authalic(t, ξ), t)

@inline function _warp_latitude(p, f, t::Helpers.AuthalicTransform)
    x, y, z = Float64(p[1]), Float64(p[2]), Float64(p[3])
    iszero(t.eccentricity_squared) && return USPoint(x, y, z)
    ρ = hypot(x, y)
    # A pole has no longitude to preserve and is a fixed point of both series.
    iszero(ρ) && return USPoint(x, y, z)
    s, c = sincos(Float64(f(atan(z, ρ))))
    scale = c / ρ
    return USPoint(x * scale, y * scale, s)
end

# ===========================================================================
# The grid wrapper
# ===========================================================================

"""
    AuthalicGrid(grid, ellipsoid = Helpers.WGS84_AUTHALIC)

Read `grid` geometry at geodetic rather than authalic latitude. Cell ids,
indices, hierarchy, adjacency, and winding are unchanged. [`cellat`](@ref)
takes its query point in that same geodetic frame.

`ellipsoid` may be a [`Helpers.AuthalicTransform`](@ref) or a
`GeometryOpsCore.Manifold` (`Geodesic(; semimajor_axis, inv_flattening)` for an
ellipsoid, or `Spherical(; radius)` for the identity). `Planar` and
`AutoManifold` throw. The default is WGS84.

# Areas

[`cell_area`](@ref) returns the warped ring's spherical area on the wrapped
grid's manifold, not true ellipsoidal area. The true ellipsoidal area is the
base grid's own `cell_area` when the base system is built on
`authalic_sphere(ellipsoid)`, on which an equal-area system's areas are the
ellipsoid's.

The unit of length is the wrapped grid's: the wrapper changes latitude, not scale.

Wrapping an `AuthalicGrid` throws; use `parent(grid)` before changing ellipsoid.

A [`PartialGrid`](@ref DiscreteGlobalGrids.Fallbacks.PartialGrid) is also
rejected. Wrap its system instead:

    PartialGrid(AuthalicSystem(sys), level, ids)

A grid whose system publishes geodetic geometry already — A5, Copernicus DEM;
see `Fallbacks.has_geodetic_geometry` — is rejected too, because
warping it would convert a second time.

See also [`AuthalicSystem`](@ref).
"""
struct AuthalicGrid{G,T<:AbstractFloat} <: GridInterface.AbstractWrappedGrid
    grid::G
    transform::Helpers.AuthalicTransform{T}

    function AuthalicGrid(grid::G, t::Helpers.AuthalicTransform{T}) where {G,T}
        _check_wrappable(grid)
        return new{G,T}(grid, t)
    end
end

AuthalicGrid(grid) = AuthalicGrid(grid, Helpers.WGS84_AUTHALIC)

AuthalicGrid(grid, m::GOCore.Manifold) =
    AuthalicGrid(grid, Helpers.AuthalicTransform(m))

"""
    Fallbacks.has_geodetic_geometry(sys) -> Bool
    Fallbacks.has_geodetic_geometry(grid) -> Bool

Whether `sys` already returns its geometry in geodetic latitude. The default is
`false`: a DGGS is normally tessellated on the authalic sphere, which is what
makes [`AuthalicGrid`](@ref)'s warp the right reading of its output.

A system whose projection converts geodetic latitude to authalic internally —
A5 does, in `A5Native._from_lonlat`/`_to_lonlat` — publishes geodetic latitude
already, and must declare it here so the wrapper refuses it. Warping such a
system converts twice, displacing its geometry by roughly the authalic shift
again rather than removing it.

The grid method reads the answer off [`system`](@ref), so a level grid inherits
its system's frame.
"""
has_geodetic_geometry(::AbstractHierarchicalGridSystem) = false

function has_geodetic_geometry(grid)
    sys = system(grid)
    sys === nothing && return false
    return has_geodetic_geometry(sys)
end

function _check_wrappable(grid)
    sys = system(grid)
    sys === nothing && return nothing
    return _check_wrappable_system(sys)
end

_check_wrappable(::AuthalicGrid) = throw(ArgumentError(
    "this grid is already an AuthalicGrid: its geometry is in geodetic latitude \
already, and warping it again would read those latitudes as authalic ones. Use \
`parent(grid)` to get the unwarped grid back if you meant to re-wrap it on a \
different ellipsoid."))

# The system-side counterpart, called by `AuthalicSystem`'s inner constructor.
# `AuthalicSystem`'s own refusal is defined with that type, below.
_check_wrappable_system(sys::AbstractHierarchicalGridSystem) =
    has_geodetic_geometry(sys) ? _throw_already_geodetic(sys) : nothing

@noinline _throw_already_geodetic(sys) = throw(ArgumentError(
    "$sys publishes its geometry in geodetic latitude already, so there is \
nothing for the authalic wrapper to convert: warping it would apply the \
authalic-to-geodetic shift a second time and move every cell about 0.13° off \
where the system puts it. Use the system directly."))

"""
    Base.parent(grid::AuthalicGrid) -> grid
    Base.parent(sys::AuthalicSystem) -> AbstractHierarchicalGridSystem

Return the wrapped grid or system in authalic coordinates.
"""
Base.parent(grid::AuthalicGrid) = grid.grid

# --- what the wrapper changes ----------------------------------------------
#
# GridInterface forwards every verb in its `WRAPPED_VERBS` to `parent(grid)`:
# ids, indices, adjacency, traits and vertex identity are the wrapped grid's.
# The methods below are the verbs whose answer is a point, or is read off one.
# A verb that is neither forwarded rightly nor overridden would silently answer
# in authalic latitude, so `test/fallbacks/authalic.jl` sorts all of
# `WRAPPED_VERBS` into the two kinds.

# A wrapped level grid is a level grid of the wrapped system.
function system(grid::AuthalicGrid)
    sys = system(grid.grid)
    sys === nothing && return nothing
    return AuthalicSystem(sys, grid.transform)
end

_warped(grid::AuthalicGrid, points) = map(p -> geodetic_point(grid.transform, p), points)

# `map` rather than a comprehension: a system that returns a static vector of
# vertices keeps returning one, so a warped boundary allocates exactly where the
# unwarped one did. By index and by id alike, since a grid of another package
# need not name its cells with typed ids.
for I in (:Integer, :AbstractCellID)
    @eval begin
        cell_boundary(grid::AuthalicGrid, c::$I) = _warped(grid, cell_boundary(grid.grid, c))
        cell_corners(grid::AuthalicGrid, c::$I) = _warped(grid, cell_corners(grid.grid, c))
        cell_centroid(grid::AuthalicGrid, c::$I) =
            geodetic_point(grid.transform, cell_centroid(grid.grid, c))
        cell_geometry(grid::AuthalicGrid, c::$I) = _cell_polygon(cell_boundary(grid, c))
        cell_area(grid::AuthalicGrid, c::$I) =
            Float64(GO.area(GOCore.best_manifold(grid), cell_geometry(grid, c)))
    end
end

# The tight boundary-derived cap, so that a wrapped grid without a closed-form
# cap pays nothing for a looser generic bound.
cell_extent(grid::AuthalicGrid, c::AbstractCellID) = points_cap(cell_boundary(grid, c))
cell_extent(grid::AuthalicGrid, i::Integer) = level(grid) === nothing ?
    points_cap(cell_boundary(grid, i)) : cell_extent(grid, cell_id(grid, Int(i)))

# A vertex is combinatorial, so its key and number are the wrapped grid's; its
# point is that grid's through the same warp as `cell_corners`.
vertex_point(grid::AuthalicGrid, v::Integer) =
    geodetic_point(grid.transform, vertex_point(grid.grid, v))
vertex_point(grid::AuthalicGrid, key::VertexKey) =
    geodetic_point(grid.transform, vertex_point(grid.grid, key))

# The one input-side warp: the caller's point is in the geodetic frame this grid
# publishes, and the grid underneath speaks authalic. The wrapper keeps the
# wrapped grid's indices, so the answer passes through.
cellat(grid::AuthalicGrid, p::GO.UnitSphericalPoint) =
    cellat(grid.grid, authalic_point(grid.transform, p))

# GridInterface's own methods, run on the warped cells.
for (f, Ts) in ((:cell_contains, (Integer, Any)), (:cellat, (Any,)), (:cellsat, (Any,)),
        (:query_candidates, (Any,)),
        (:subtree, (AbstractVector{<:Integer},)), (:subtree, (GridInterface.Subset,)),
        (:grid_extent, ()), (:chunkat, (Integer,)),
        (:dual, ()), (:vertex_table, ()), (:vertexat, (Any,)))
    args = [Symbol(:a, k) for k in eachindex(Ts)]
    sig = [:($a::$T) for (a, T) in zip(args, Ts)]
    @eval GridInterface.$f(grid::AuthalicGrid, $(sig...); kw...) =
        invoke(GridInterface.$f, Tuple{Any,$(Ts...)}, grid, $(args...); kw...)
end
GridInterface.cell_boundary!(buf::AbstractVector, grid::AuthalicGrid, i::Integer) =
    invoke(GridInterface.cell_boundary!, Tuple{AbstractVector,Any,Integer}, buf, grid, i)

# Every verb above and below that is not the wrapped grid's answer, and the verbs that take the
# handle of a cell here (`SubsetIndexedCell`) beside its index.
GridInterface.overriddenverbs(::AuthalicGrid) = (GridInterface.cell_boundary, GridInterface.cell_geometry,
    GridInterface.cell_corners, GridInterface.cell_centroid, GridInterface.cell_area, GridInterface.cell_extent,
    GridInterface.cell_contains, GridInterface.treeify, GridInterface.subtree, GridInterface.grid_extent,
    GridInterface.cellat, GridInterface.cellsat, GridInterface.query, GridInterface.query_candidates,
    GridInterface.winding, GridInterface.chunks, GridInterface.chunkat, GridInterface.dual,
    GridInterface.vertex_point, GridInterface.vertex_table, GridInterface.vertexat,
    GridInterface.localindex, GridInterface.globalindex, GridInterface.neighbors, GridInterface.ring)
# Of those, the verbs that run GridInterface's method, which a `GridInterface.GridAndCache` computes
# from what it holds.
GridInterface.derivedverbs(::AuthalicGrid) = (GridInterface.cell_contains, GridInterface.cellsat,
    GridInterface.query_candidates, GridInterface.subtree, GridInterface.grid_extent)
GridInterface.has_cell_extent_leaves(::AuthalicGrid) = true

# A partition is the wrapped grid's, into subsets of this one.
chunks(grid::AuthalicGrid, spec) = [GridInterface.Subset(grid, GridInterface.parentindices(c))
                                    for c in chunks(grid.grid, spec)]

# The warped cells sit on no lattice the wrapped grid can answer for.
GridInterface.Structured.islattice(::AuthalicGrid) = false
GridInterface.Structured.is_structured_quadrilateral_grid(::AuthalicGrid) = false

# A closed-form base cap can stay closed-form through the latitude warp. The
# centre is transformed exactly as the cell centroid is, while the angular
# radius is multiplied by the warp's Lipschitz constant. For a base cap
# `(p, r)` and authalic-to-geodetic warp `Φ`,
#
#     d(Φp, Φv) <= authalic_stretch(transform) * d(p, v) <= Lr.
#
# The wrapped grids with a closed-form `cell_extent` (HEALPix and IGeo7 level
# grids) route `cell_extent(::AuthalicGrid{<:TheirLevelGrid}, c)` here, beside
# their own overrides; `PartialGrid` forwards to its complete grid.
function _stretched_cell_cap(grid::AuthalicGrid, c::AbstractCellID)
    cap = cell_extent(grid.grid, c)
    radius = authalic_stretch(grid.transform) * Float64(cap.radius)
    radius > Float64(pi) / 2 && return full_sphere_cap()
    return SphericalCap(
        geodetic_point(grid.transform, cap.point), nextfloat(radius))
end

# A monotone latitude warp preserves adjacency, degree and winding.
disc_ids(grid::AuthalicGrid, c, k, connectivity) = disc_ids(grid.grid, c, k, connectivity)
ring_ids(grid::AuthalicGrid, c, k, connectivity) = ring_ids(grid.grid, c, k, connectivity)
neighborcount(grid::AuthalicGrid, c::AbstractCellID;
    connectivity::Connectivity=Vertex()) =
    neighborcount(grid.grid, c; connectivity)
winding(grid::AuthalicGrid, connectivity::Connectivity) = level(grid) === nothing ?
    winding(grid.grid, connectivity) : winding(system(grid), connectivity)

function Base.show(io::IO, grid::AuthalicGrid)
    print(io, "AuthalicGrid(", grid.grid, ", e² = ",
        grid.transform.eccentricity_squared, ")")
end

Base.show(io::IO, ::MIME"text/plain", grid::AuthalicGrid) = show(io, grid)

# ===========================================================================
# The system wrapper
# ===========================================================================

"""
    AuthalicSystem(sys, ellipsoid = Helpers.WGS84_AUTHALIC) <: AbstractHierarchicalGridSystem

Read every level grid's geometry at geodetic latitude. Hierarchical identities,
levels, ordering, and descendant ranges are forwarded unchanged.

`ellipsoid` is read exactly as [`AuthalicGrid`](@ref)'s is. Wrapping an
`AuthalicSystem` throws for the same reason, as does wrapping a system that is
geodetic already (see `Fallbacks.has_geodetic_geometry`).

[`descendant_extent`](@ref) is recomputed with the analytic
[`authalic_stretch`](@ref) bound because the warp is not an isometry.
"""
struct AuthalicSystem{S<:AbstractHierarchicalGridSystem,T<:AbstractFloat} <:
       AbstractHierarchicalGridSystem
    system::S
    transform::Helpers.AuthalicTransform{T}

    function AuthalicSystem(sys::S, t::Helpers.AuthalicTransform{T}) where {
            S<:AbstractHierarchicalGridSystem,T}
        _check_wrappable_system(sys)
        return new{S,T}(sys, t)
    end
end

AuthalicSystem(sys::AbstractHierarchicalGridSystem) =
    AuthalicSystem(sys, Helpers.WGS84_AUTHALIC)

AuthalicSystem(sys::AbstractHierarchicalGridSystem, m::GOCore.Manifold) =
    AuthalicSystem(sys, Helpers.AuthalicTransform(m))

_check_wrappable_system(::AuthalicSystem) = throw(ArgumentError(
    "this system is already an AuthalicSystem; its grids are in geodetic \
latitude already. Use `parent(sys)` to get the unwarped system back if you meant \
to re-wrap it on a different ellipsoid."))

# Both wrappers are the geodetic frame by construction, so the predicate says so
# even though the refusals above are the ones that fire, with better messages.
has_geodetic_geometry(::AuthalicSystem) = true
has_geodetic_geometry(::AuthalicGrid) = true

Base.parent(sys::AuthalicSystem) = sys.system

# Ids and hierarchy are not geometry, so they are the wrapped system's. So is the
# unit of length: the wrapper changes latitude, not scale. Refinement stays
# congruent because the warp is a bijection applied to shared vertices.
forward_verbs!(@__MODULE__, AuthalicSystem, parent,
    GOCore.best_manifold => ((Wrapper,),),
    cellidtypes => ((Wrapper,),),
    levels => ((Wrapper,),),
    rootcells => ((Wrapper,),),
    children => ((Wrapper, AbstractCellID),),
    parent => ((Wrapper, AbstractCellID),),
    ancestor => ((Wrapper, AbstractCellID, Integer),),
    descendants => ((Wrapper, AbstractCellID, Integer),),
    descendant_range => ((Wrapper, AbstractCellID, Integer),),
    convertid => ((Type{<:AbstractCellID}, Wrapper, AbstractCellID),),
    maxneighbors => ((Wrapper, Connectivity),),
    has_sorted_subtrees => ((Wrapper,),),
    has_congruent_refinement => ((Wrapper,),),
    cap_inflation => ((Wrapper,),))

levelgrid(sys::AuthalicSystem, l::Integer) =
    AuthalicGrid(levelgrid(sys.system, l), sys.transform)

"""
    descendant_extent(sys::AuthalicSystem, c) -> SphericalCap

Return the base node extent re-centred at its warped centre and inflated by
[`authalic_stretch`](@ref). For base cap `(c, r)` and warp `Φ`, the Lipschitz
bound gives

    d(Φc, Φv) ≤ L · d(c, v) ≤ L · r

so `(Φc, Lr)` covers every warped descendant vertex. If `Lr > π/2`, return the
full sphere because vertex containment no longer guarantees containment of the
great-circle boundary arcs.
"""
function descendant_extent(sys::AuthalicSystem, c::AbstractCellID)
    cap = descendant_extent(sys.system, c)
    radius = authalic_stretch(sys.transform) * Float64(cap.radius)
    # A cap wider than a quadrant is not convex, so containing the warped
    # vertices would no longer contain the arcs between them.
    radius > Float64(pi) / 2 && return full_sphere_cap()
    return SphericalCap(geodetic_point(sys.transform, cap.point), nextfloat(radius))
end

function Base.show(io::IO, sys::AuthalicSystem)
    print(io, "AuthalicSystem(", sys.system, ", e² = ",
        sys.transform.eccentricity_squared, ")")
end

Base.show(io::IO, ::MIME"text/plain", sys::AuthalicSystem) = show(io, sys)
