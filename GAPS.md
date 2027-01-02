# Gaps

Things the grid stack cannot express or does not yet do. Each entry names the package it sits in.
Add an entry when a design question is settled "for now" and the other answer is still wanted.

## GridInterface

- **Border points of a subset.** `cellat` on a `Subset` (and so on a `PartialGrid`) gives a border
  point to the cell the full grid picks, and returns `nothing` when the subset lacks that cell.
  The other rule is also useful: return the subset's own cell that touches the point. A caller
  cannot choose between them. `cellsat` returns every member cell that touches the point.
  The rule is pinned by `test/systems/crosssystem/runtests.jl` (`cellat(pg, v) === nothing`).
- **Grids with holes in their index space.** A tree must emit every index in `1:ncells(grid)`
  once, so a tiling where most of the index space is not a real tile (Equi7) cannot be one grid.
- **Per-task resources for a cell verb.** A Proj transformation is not safe to call from several
  tasks at once, and a grid whose geometry needs one has no hook for a copy per task.
- **What `query_candidates` guarantees.** It returns every cell that touches the region, not every
  cell whose own extent touches it, because a tree node's extent does not cover each cell's extent.
- **Extents of a transformed `RegularGrid`.** A block's extent visits every vertex on its border,
  so tree queries slow down with the grid's side length. A transform cannot declare a cheaper
  bound.
- **The border of a regional spherical `RegularGrid`.** `cellat` fails some conformance laws there.
- **Concave spherical cells.** The default `cell_centroid` can lie outside the cell.
- **`gridify`.** It does not read an array's CRS, accepts only dimensions named X and Y, and
  refuses an array whose cell centres span the full 360° (361 columns one degree apart).
- **A grid's outline.** No function returns it; callers walk the border vertices.
- **`query_candidates` at a point.** It takes a region, so a point is passed as a zero-radius cap.
- **`neighbors` of a foreign grid by id.** There is no generic method for a typed id.

- **A held tree's type is part of the type of a `GridAndCache`**, which defeats a compile barrier such
  as the untyped tree field in GlobalRegridding's destination cache.
- **`OnRead()` on a very large grid.** It takes a page of cells only where cells are read, but its
  page table has an entry per 1024 cells of the grid, so a level grid with trillions of cells cannot
  be held outside a tile.
- **A held tree replaces a grid's own `query`.** `GridAndCache` runs the generic method when it holds a
  tree, and for a `Subset` whatever it holds. A package with a query engine must add a method for the
  pair, as `src/engine/query.jl` does.
- **`derivedverbs` does not tell an index from an id.** A grid with a method of a verb for its typed
  ids has its own method for the verb, even where it leaves the index form to GridInterface.
- **`derivedverbs` of a provider's own wrapper.** The conformance suite does not check the list, and
  a wrapper that changes nothing must forward it by hand.
- **Ties of a structured grid's `cellat`.** At a point on an edge the bare grid can name another of the
  touching cells than the same grid with a held tree, which names the lowest index.

## DiscreteGlobalGrids

- **Cell verbs of a level grid do not read a held polygon.** `cell_area`, `cell_extent` and
  `cell_centroid` go through the typed id, so a `GridAndCache` that holds `cell_geometry` still
  computes them from the system. Name each verb that is read often.
- **`scripts/copdem_*`** call `DGG.DGGSpace`, which no longer exists.
- **`regrid-notes/`** uses the vocabulary from before the GridInterface port.
