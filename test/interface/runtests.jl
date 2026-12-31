# Interface-layer tests.
#
# The suite checks the exported surface, `LevelCell`, documented trait
# defaults, and the `MethodError` behavior of unimplemented interface methods.

module InterfaceTests

using Test
using DiscreteGlobalGrids
import DiscreteGlobalGrids as DGG
import GridInterface

# Types that implement nothing at all. Every generic must bounce off them.
struct UnimplementedGrid <: AbstractGrid end
struct UnimplementedSystem <: AbstractHierarchicalGridSystem end
struct UnimplementedCell <: AbstractCellID end

# A system that declares its id scheme and its levels, and stops there. Its
# methods are below, beside the testset that reads them.
struct IdentifiedSystem <: AbstractHierarchicalGridSystem end

"""
    DetachedDocProbe

A positive control for the docstring-coverage test. The intervening comment
deliberately detaches this docstring from the type, so `docstring` must report
the type as undocumented.
"""
# This comment must remain between the docstring and the type definition.
struct DetachedDocProbe end

# `names` returns both tiers on Julia >= 1.11, so the split is made explicitly:
# `EXPORTED` is what `using DiscreteGlobalGrids` brings in, `PUBLIC` is that
# plus the names reachable only through the module path.
const PUBLIC = filter(!=(:DiscreteGlobalGrids), names(DiscreteGlobalGrids))
const EXPORTED = filter(n -> Base.isexported(DiscreteGlobalGrids, n), PUBLIC)

# The public surface each shipped system contributes: its singleton, the grid
# type `levelgrid` returns, and its canonical id type. Derived from the
# registry rather than listed, so a newly registered system is covered without
# anyone remembering to add it here.
const SYSTEM_TYPE_NAMES = sort!(unique!(reduce(vcat,
    [[nameof(typeof(s)),
      nameof(typeof(DGG.levelgrid(s, first(DGG.levels(s))))),
      nameof(first(DGG.cellidtypes(s)))] for s in DGG.systems()])))

"""
    docstring(mod, name) -> String

Every docstring attached to `mod.name`, concatenated, or `""` if it has none.

Reads the doc metadata directly rather than calling `Base.Docs.doc`, whose
`Binding` method only exists once the `REPL` stdlib is loaded — true in an
interactive session, false in the process `Pkg.test` spawns. `Binding` resolves
through imports, so a re-exported name (`ncells`, `Intersects`) is found in the
module that defines it.
"""
function docstring(mod::Module, name::Symbol)
    binding = Base.Docs.Binding(mod, name)
    io = IOBuffer()
    for m in Base.Docs.modules
        meta = Base.Docs.meta(m; autoinit=false)
        meta === nothing && continue
        multidoc = get(meta, binding, nothing)
        multidoc === nothing && continue
        for sig in multidoc.order
            for chunk in multidoc.docs[sig].text
                print(io, chunk)
            end
        end
    end
    return String(take!(io))
end

@testset "module surface" begin
    @test AbstractGrid isa Type
    @test AbstractHierarchicalGridSystem isa Type
    @test AbstractCellID isa Type
    @test UnimplementedGrid() isa AbstractGrid
    @test UnimplementedSystem() isa AbstractHierarchicalGridSystem
    @test UnimplementedCell() isa AbstractCellID

    # Required interface names are exported.
    for n in (:ncells, :cell_id, :cell_boundary, :cell_corners, :cell_centroid, :cell_geometry, :localindex,
              :globalindex, :rawid, :convertid, :cellidtypes,
              :cell_area, :cell_extent, :cellat, :neighbors, :ring,
              :treeify, :query, :cell_ids, :system, :level, :cellidtypes, :levels,
              :levelgrid, :rootcells, :children, :descendant_extent,
              :maxneighbors, :has_sorted_subtrees, :has_congruent_refinement,
              :has_analytic_location,
              :ancestor, :descendants,
              :descendant_range, :LevelCell, :Connectivity, :Vertex, :Edge,
              :cellsize, :levelfor, :subtree, :descendant_grid, :halo, :border, :interior,
              :adjacency, :AdjacencyTable, :halocells, :haloindices,
              :CentroidIn)
        @test n in EXPORTED
    end

    # The `public` tier: documented and reachable by module path, deliberately
    # absent from `using`. Machinery a caller names only to talk ABOUT it.
    for n in (:EdgeCellIterator, :InnerCellIterator, :SubtreeHaloIterator,
              :SubsetHaloIterator, :HaloIndexIterator, :RegionSide,
              :sizehint, :SubsetIndexedCell,
              :HierarchicalGridCursor, :StorageOrder, :NeighborCallbackError,
              :cap_inflation, :directioncode, :authalic_sphere,
              :StoreSnapshot, :StoreDescription, :ArrayEntry, :ChunkManifest,
              :GridReference, :CONVENTION_REGISTRY, :DEFAULT_WRITE_CONVENTIONS,
              :ENCODING_REGISTRY, :GRID_REFERENCE, :XDGGS_GRIDS,
              :require_xdggs_readable, :xdggs_ellipsoid_attrs, :Hierarchy,
              :LocalIndex, :GlobalIndex, :CellID)
        @test n in PUBLIC
        @test !Base.isexported(DiscreteGlobalGrids, n)
    end

    # The type every boundary and centroid method returns, and the
    # index-space covering verb the zonal recipe calls, are reachable from
    # the top namespace — `using DiscreteGlobalGrids` and no module path.
    @test :UnitSphericalPoint in EXPORTED
    @test UnitSphericalPoint === DGG.GO.UnitSpherical.UnitSphericalPoint
    @test :covering_indices in EXPORTED

    # Retired interface names are not defined.
    for n in (:AbstractDGGS, :all_systems, :DGGSGrid, :DGGSCursor, :cell_neighbors,
              :cell_children, :cell_parent, :has_exact_subtree_cap,
              :supports_prefix_ranges, :subtree_grid, :HEALPixDGGS,
              :subtree_halo, :subtree_border, :subtree_interior, :halo_table,
              :stencil_table, :HaloTable, :StencilTable, :halo_sizehint,
              :is_contained, :max_level, :max_neighbors,
              # Replaced by GridInterface's functions and types.
              :cellposition, :globalindices, :cellid, :maxlevel, :getcell,
              :cell_polygon, :cell_polygons, :CentroidCovered,
              :has_direct_location, :cellidtype,
              # Folded into `Hierarchy.MultiLevelSet`.
              :MultiOrderCellSet,
              # `cell_ids(set, l)` expands a set to one level.
              :cellindices,
              # `MultiLevelSet(sys, region; level)` builds a coverage.
              :MultiOrderCoverage,
              # Renamed: concrete id types are named `…Cell` (`LevelCell`,
              # `HEALPixRingCell`).
              :LevelIndex, :HEALPixRingIndex, :LevelID, :HEALPixRingID,
              # A spatial tree over root cells is `Hierarchy.RootTree`,
              # reached through `root_tree`.
              :RootIndex, :root_index,
              # A stencil request names GridInterface's selectors directly:
              # `LocalIndex()`, `GlobalIndex()` and `CellID{T}()`.
              :Index, :ID,
              :Local, :Global,
              # GridInterface's predicates are `has_x` now.
              :location_is_analytic)
        @test !isdefined(DiscreteGlobalGrids, n)
    end
    # No native module carries an Earth radius: lengths and areas take their
    # unit from the grid's manifold.
    @test !isdefined(DGG.ISEA, :R_AUTHALIC)
    @test !isdefined(DGG.A5.A5Native, :cell_area)
    @test !isdefined(DGG.IGeo7, :HEX_AREA)

    # The grid verbs are GridInterface's own bindings, not lookalikes: a
    # method added here is a method every GridInterface consumer dispatches to,
    # and the id supertype is GridInterface's, so the typed-id forms apply.
    @test DGG.ncells === GridInterface.ncells
    @test DGG.cell_id === GridInterface.cell_id
    @test DGG.cell_boundary === GridInterface.cell_boundary
    @test DGG.treeify === GridInterface.treeify
    @test DGG.neighbors === GridInterface.neighbors
    @test DGG.subtree === GridInterface.subtree
    @test DGG.AbstractCellID === GridInterface.AbstractCellID
    @test DGG.LevelCell <: GridInterface.AbstractCellID
    @test DGG.Vertex === GridInterface.Vertex
    @test GridInterface.isgrid(levelgrid(HEALPixSystem(), 2))
    @test DGG.Hierarchy.issystem(HEALPixSystem())
    @test DGG.cell_geometry === GridInterface.cell_geometry
    @test DGG.cell_extent === GridInterface.cell_extent
    @test DGG.cellat === GridInterface.cellat
    @test DGG.CentroidIn === GridInterface.CentroidIn
    @test DGG.cellidtypes === GridInterface.cellidtypes
    @test DGG.has_analytic_location === GridInterface.has_analytic_location

    # The hierarchy verbs are the generic hierarchy layer's (`DGG.Hierarchy`,
    # which GridInterface no longer has), and every system here is one of its
    # systems; the package's own supertype is a subtype, so the defaults it
    # writes for its systems reach no other.
    @test !isdefined(GridInterface, :Hierarchy) && !isdefined(GridInterface, :levels)
    @test DGG.AbstractHierarchicalGridSystem <: DGG.Hierarchy.AbstractHierarchicalGridSystem
    @test DGG.AbstractHierarchicalGridSystem !== DGG.Hierarchy.AbstractHierarchicalGridSystem
    @test HEALPixSystem() isa DGG.Hierarchy.AbstractHierarchicalGridSystem
    @test DGG.levels === DGG.Hierarchy.levels
    @test DGG.levelgrid === DGG.Hierarchy.levelgrid
    @test DGG.system === DGG.Hierarchy.system
    @test DGG.level === DGG.Hierarchy.level
    @test DGG.descendant_range === DGG.Hierarchy.descendant_range

    # DE9IM predicates are re-exported, and `parent` unwraps the target.
    @test Intersects <: DE9IMPredicate
    @test parent(Covers(:target)) === :target
    @test Intersects(:t) isa DE9IMPredicate

    # Every name of either tier carries a docstring.
    @test docstring(@__MODULE__, :UnimplementedGrid) == ""  # the probe can fail
    for n in PUBLIC
        @test !isempty(docstring(DiscreteGlobalGrids, n))
    end

    # An interposed comment detaches a docstring, which must read as absent.
    @test docstring(@__MODULE__, :DetachedDocProbe) == ""

    # For the system types the loop above is enough — there is no generic for
    # their text to fall through from, so detachment shows up as empty. Pinning
    # that each one's docstring NAMES it closes the remaining gap: a name whose
    # only documentation is inherited or interface-level text would pass an
    # emptiness test and fail this one.
    #
    # This does not reach a detached docstring on a *method* of a shared
    # generic — `cellat`, `neighbors` — where the interface text keeps showing
    # through and no package-level check can tell the difference. Those are
    # pinned in the systems' own suites, which is where the specific method is
    # in scope; A5's suite does exactly that for all of its public names.
    for n in SYSTEM_TYPE_NAMES
        doc = docstring(DiscreteGlobalGrids, n)
        @test !isempty(doc)
        @test occursin(string(n), doc)
    end

    # Two contracts are load-bearing enough to pin in the docs themselves: the
    # covering law (without it, generic tree pruning is silently unsound) and
    # the index-vs-identity rule (without it, `Int` arguments are a coin
    # flip). Both must be explicit in the public documentation.
    descendant_extent_doc = docstring(DiscreteGlobalGrids, :descendant_extent)
    @test occursin("covering law", lowercase(descendant_extent_doc))
    @test occursin("every descendant", descendant_extent_doc)
    @test occursin("every level", descendant_extent_doc)

    grid_doc = docstring(DiscreteGlobalGrids, :AbstractGrid)
    @test occursin("index", lowercase(grid_doc))
    @test occursin("1:ncells(grid)", grid_doc)
end

@testset "LevelCell" begin
    c = LevelCell(3, 17)

    @test c isa AbstractCellID
    @test isbits(c)
    @test sizeof(LevelCell) == 16

    # `level` is total on ids and returns an `Int` regardless of field width.
    @test level(c) === 3
    @test rawid(c) == 17

    # Integer arguments convert, and the fields are wide enough that a level
    # past an `Int8` (or a count past an `Int32`) is representable.
    @test LevelCell(Int8(3), Int32(17)) === c
    @test level(LevelCell(200, 1)) === 200
    @test rawid(LevelCell(0, 5_000_000_000)) == 5_000_000_000

    # Value equality and hashing agree, as required of a cell id.
    @test c == LevelCell(3, 17)
    @test hash(c) == hash(LevelCell(3, 17))
    @test c != LevelCell(3, 18)
    @test c != LevelCell(4, 17)

    # Total order, lexicographic in (level, index).
    @test c < LevelCell(3, 18)
    @test !(c < c)
    @test LevelCell(3, typemax(Int32)) < LevelCell(4, 0)
    @test sort([LevelCell(4, 0), LevelCell(3, 18), LevelCell(3, 17)]) ==
          [LevelCell(3, 17), LevelCell(3, 18), LevelCell(4, 0)]

    @test repr(c) == "LevelCell(3, 17)"
end

@testset "connectivity singletons" begin
    @test Vertex() isa Connectivity
    @test Edge() isa Connectivity
    @test Vertex() === Vertex()
    @test Edge() === Edge()
    @test isbits(Vertex()) && isbits(Edge())
    @test Vertex() != Edge()
end

@testset "the radix-4 quad-face family" begin
    # S2, HEALPix and ISEA4R get their hierarchy, level-grid arithmetic and
    # subtree engines from `AbstractQuadFaceGridSystem` alone. A system that
    # silently detached from the supertype would keep compiling and start
    # answering with the generic fallbacks instead.
    @test AbstractQuadFaceGridSystem <: AbstractHierarchicalGridSystem
    for s in (S2System(), HEALPixSystem(), ISEA4RSystem())
        @test s isa AbstractQuadFaceGridSystem
    end

    # No other registered system reaches the family's arithmetic: a non-member
    # selects its own `rootcells`, never the supertype's. Asked of the method
    # table rather than of the type names, so a system renamed or added is
    # covered without anyone editing a list.
    for s in DGG.systems()
        s isa AbstractQuadFaceGridSystem && continue
        m = which(DGG.rootcells, Base.typesof(s))
        @test m.sig.parameters[2] !== AbstractQuadFaceGridSystem
    end
end

@testset "trait defaults" begin
    s = UnimplementedSystem()
    g = UnimplementedGrid()

    # Documented defaults, live.
    @test has_sorted_subtrees(s) === false
    @test has_congruent_refinement(s) === false
    @test DGG.cap_inflation(s) === 1.2

    # A standalone grid has no hierarchy, and says so rather than erroring.
    @test system(g) === nothing
    @test level(g) === nothing
end

@testset "unimplemented base generics throw MethodError" begin
    g = UnimplementedGrid()
    c = LevelCell(0, 0)

    @test_throws MethodError ncells(g)
    @test_throws MethodError cell_id(g, 1)
    @test_throws MethodError cell_id(g, 1, LevelCell)
    @test_throws MethodError cell_boundary(g, c)
    @test_throws MethodError cell_centroid(g, c)
    @test_throws MethodError globalindex(g, c)
    @test_throws MethodError cell_geometry(g, c)
    @test_throws MethodError cell_extent(g, c)
    @test_throws MethodError cell_geometry(g, 1)
    # These read the manifold first, and a grid that defines none is told so:
    # there is no default manifold to fall back on.
    @test_throws ArgumentError cell_area(g, c)
    @test_throws ArgumentError cellat(g, 0.0, 0.0)
    @test_throws ArgumentError treeify(g)
    # The generic adjacency looks the cell up first.
    @test_throws MethodError neighbors(g, c)
    @test_throws MethodError neighbors(g, c, 2; connectivity=Edge())
    @test_throws MethodError ring(g, c, 1)
    @test_throws MethodError cell_ids(g, Intersects(nothing))

    # Ids that implement nothing: `level`/`rawid` are required, not defaulted.
    @test_throws MethodError level(UnimplementedCell())
    @test_throws MethodError rawid(UnimplementedCell())
end

# `AbstractHierarchicalGridSystem`'s docstring splits the implementor surface
# into a required half and a defaulted half, and `IdentifiedSystem` is the split
# made executable: it declares identity and levels and nothing else, so every
# required method must refuse to answer and every defaulted one must answer
# anyway. A default handed to a required method, or taken from a defaulted one,
# rewrites the documented contract without touching the documentation.
DGG.cellidtypes(::IdentifiedSystem) = (LevelCell,)
DGG.levels(::IdentifiedSystem) = 0:2

@testset "system required/defaulted split" begin
    s = IdentifiedSystem()
    c = LevelCell(1, 0)

    # Declared, so they answer.
    @test first(cellidtypes(s)) === LevelCell
    @test levels(s) == 0:2

    # Required: identity and hierarchy.
    @test_throws Exception rootcells(s)
    @test_throws Exception parent(s, c)
    @test_throws Exception children(s, c)

    # Required: the five level-grid primitives, in their system-level arity.
    @test_throws Exception ncells(s, 1)
    @test_throws Exception cell_id(s, 1, 1)
    @test_throws Exception globalindex(s, c)
    @test_throws Exception cell_boundary(s, c)
    @test_throws Exception cell_centroid(s, c)

    # Defaulted, and answering for a system that declared none of them.
    @test maxneighbors(s, Vertex()) === nothing
    @test levelgrid(s, 1) === HierarchicalLevelGrid(s, 1)
    @test DGG.cap_inflation(s) === 1.2
    @test last(levels(s)) == 2
    @test has_sorted_subtrees(s) === false
    # `descendant_extent`'s default needs the geometry this system does not have, so
    # only its existence is pinned here; the covering law it must satisfy is in
    # the fallbacks suite.
    @test hasmethod(descendant_extent, Tuple{AbstractHierarchicalGridSystem,AbstractCellID})
end

@testset "unimplemented system generics throw MethodError" begin
    s = UnimplementedSystem()
    c = LevelCell(1, 0)

    # The manifold is required and has no default: a system or a standalone
    # grid without one is told which method to define.
    for x in (s, UnimplementedGrid())
        err = try DGG.GOCore.best_manifold(x); nothing catch e; e end
        @test err isa ArgumentError
        @test occursin("GeometryOpsCore.best_manifold(x::$(nameof(typeof(x))))", err.msg)
        @test occursin("Spherical()", err.msg)
    end

    @test_throws MethodError cellidtypes(s)
    @test_throws MethodError levels(s)
    # The default `levelgrid` validates against the unimplemented `levels(s)`.
    @test_throws MethodError levelgrid(s, 0)
    @test_throws MethodError rootcells(s)
    @test_throws MethodError parent(s, c)
    @test_throws MethodError children(s, c)
    @test_throws MethodError descendant_extent(s, c)
    @test_throws MethodError ancestor(s, c, 0)
    @test_throws MethodError descendants(s, c, 2)
    @test_throws MethodError descendant_range(s, c, 2)
    @test_throws MethodError convertid(LevelCell, s, c)

    # The derived trait defaults are total only once their primitive is wired.
    @test_throws MethodError last(levels(s))          # -> levels(s)

    # `maxneighbors` is total: a system that declares no static degree bound
    # answers `nothing`, and the subset neighbour machinery buffers its
    # one-rings in a `Vector` instead of a `SmallVector`.
    @test maxneighbors(s) === nothing             # -> maxneighbors(s, Vertex())
    @test maxneighbors(s, Vertex()) === nothing
    @test maxneighbors(s, Edge()) === nothing

    # Standalone grids have no system declaration to forward, so the grid
    # form preserves the same explicit "no bound" answer.
    g = UnimplementedGrid()
    @test maxneighbors(g) === nothing
    @test maxneighbors(g, Vertex()) === nothing
    @test maxneighbors(g, Edge()) === nothing
end

end # module InterfaceTests

include("sizing.jl")
