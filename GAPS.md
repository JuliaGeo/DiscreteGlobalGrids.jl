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
- **`query_candidates` through wrappers.** It is not in the wrapper forwarding list, so a wrapped
  grid's own method is skipped. Adding it needs `AuthalicGrid` here to change at the same time.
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

## Caching (prototype, not merged)

- **Sparse fill-on-read.** It allocates a slot for every cell, which a level grid with billions of
  cells cannot afford outside a tile.
- **Bounded holder for tree-node extents.** Held node extents grow with the nodes visited.
- **A held tree's type is part of the wrapper's type**, which defeats a compile barrier such as the
  untyped tree field in GlobalRegridding's destination cache.

## DiscreteGlobalGrids

- **`scripts/copdem_*`** call `DGG.DGGSpace`, which no longer exists.
- **`regrid-notes/`** uses the vocabulary from before the GridInterface port.
