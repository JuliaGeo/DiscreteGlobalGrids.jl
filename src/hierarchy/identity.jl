# ===========================================================================
# The identity a hierarchy adds to a single-level grid: the level of an id and
# of a grid, the system a grid is drawn from, and the parent relation of a grid
# whose cells come from several levels.
# ===========================================================================

"""
    level(c) -> Int
    level(grid) -> Union{Int,Nothing}

The level of a hierarchical id (required on every id of a hierarchical system:
the level is how a mixed-level collection finds the grid that owns a cell's
geometry), or the level a single-level grid is drawn from (`nothing` for
standalone grids and multi-level sets).
"""
function level end
level(grid) = nothing
level(c::AbstractCellID) = throw(MethodError(level, (c,)))   # required on ids, not defaulted

"""
    system(grid)

The hierarchical system a grid's cells are drawn from, or `nothing`.
**Obligation** for the level grids of a hierarchical system (together with
[`level(grid)`](@ref level)): it is how the generic hierarchy cursor, chunks
and multi-level sets find the hierarchy. Subsets and multi-level sets answer it
too.
"""
system(grid) = nothing

"A multi-level set: answers [`system`](@ref), refuses `globalindex`."
struct ParentSystem <: GridRelation end

# A subset and GridInterface's transparent wrappers are drawn from what they
# wrap (GridInterface's own wrapper registry is sealed, so these are written
# out here).
system(s::Subset) = system(s.parent)
level(s::Subset) = level(s.parent)
system(g::AbstractWrappedGrid) = system(parent(g))
level(g::AbstractWrappedGrid) = level(parent(g))
