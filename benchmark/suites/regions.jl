# Region queries and coverage: `cell_ids(grid, predicate)` with an extent, a
# polygon and a spherical cap (`selecting-cells.md`, the index page, the HEALPix
# astronomy tutorial), the `Cells` selector on a `DimArray`, and the multi-level
# coverage of the multi-order tutorial (`MultiLevelSet`, `expand`, `compact`).
module Regions

using BenchmarkTools
import DimensionalData as DD
import DiscreteGlobalGrids as DGG
import GeometryOps as GO
using ..Harness: bench
using ..Inputs: CALIFORNIA, EUROPE_BOX, cached, system

const GROUP = BenchmarkGroup()

# A 5-degree cone, the tutorial's cone search.
const CONE = GO.UnitSpherical.SphericalCap(GO.UnitSphereFromGeographic()((-80.0, 40.0)), deg2rad(5))

select((grid, predicate)) = DGG.cell_ids(grid, predicate)

GROUP["cell_ids"] = BenchmarkGroup()
for (label, name, level, predicate) in (
        ("IGeo7 intersects extent", "IGeo7", 6, DGG.Intersects(EUROPE_BOX)),
        ("IGeo7 intersects polygon", "IGeo7", 6, DGG.Intersects(CALIFORNIA)),
        ("IGeo7 within polygon", "IGeo7", 6, DGG.Within(CALIFORNIA)),
        ("HEALPix intersects cap", "HEALPix", 6, DGG.Intersects(CONE)),
        ("HEALPix within cap", "HEALPix", 6, DGG.Within(CONE)),
        ("H3 intersects cap", "H3", 3, DGG.Intersects(CONE)),
        ("H3 within cap", "H3", 3, DGG.Within(CONE)))
    GROUP["cell_ids"][label] = bench(select, () -> (DGG.levelgrid(system(name), level), predicate))
end

# A field on every cell of a level, selected through the `Cells` dimension.
function field(name, level)
    cached(Symbol(:regions_field_, name)) do
        lookup = DGG.CellLookup(DGG.levelgrid(system(name), level))
        DD.DimArray([sin(i / 7) for i in 1:length(lookup)], DGG.Cells(lookup); name = :brightness)
    end
end
cone_select(A) = (length(A[DGG.Cells(DGG.Intersects(CONE))]), length(A[DGG.Cells(DGG.Within(CONE))]))

GROUP["Cells selector"] = BenchmarkGroup()
GROUP["Cells selector"]["HEALPix cap"] = bench(cone_select, () -> field("HEALPix", 6))
GROUP["Cells selector"]["H3 cap"] = bench(cone_select, () -> field("H3", 3))

# Multi-level coverage of a polygon, to a level and to a cell budget.
cover_level((sys, level)) = DGG.MultiLevelSet(sys, CALIFORNIA; level)
cover_budget(sys) = [DGG.MultiLevelSet(sys, CALIFORNIA; maxcells = n) for n in (10, 40, 100)]

california() = cached(() -> DGG.MultiLevelSet(system("HEALPix"), CALIFORNIA; level = 9), :regions_moc)

function unpack(moc)
    flat = DGG.expand(moc, 9)
    return (length(flat), DGG.ncells(DGG.compact(flat)))
end
ranges(moc) = sum(length, DGG.level_ranges(moc, 9))
lookup(moc) = length(DGG.CellLookup(moc))

GROUP["MultiLevelSet"] = BenchmarkGroup()
GROUP["MultiLevelSet"]["HEALPix to level 9"] = bench(cover_level, () -> (system("HEALPix"), 9))
GROUP["MultiLevelSet"]["IGeo7 to level 6"] = bench(cover_level, () -> (system("IGeo7"), 6))
GROUP["MultiLevelSet"]["HEALPix by cell budget"] = bench(cover_budget, () -> system("HEALPix"))
GROUP["MultiLevelSet"]["expand and compact"] = bench(unpack, california)
GROUP["MultiLevelSet"]["level_ranges"] = bench(ranges, california)
GROUP["MultiLevelSet"]["CellLookup"] = bench(lookup, california)

end # module Regions
