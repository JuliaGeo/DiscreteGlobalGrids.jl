# One way to write "this wrapper answers these verbs with what it wraps".

"""
    Wrapper

Placeholder for the wrapper's place in a signature given to
[`forward_verbs!`](@ref).
"""
struct Wrapper end

"""
    forward_verbs!(mod::Module, T::Type, inner, entries...)

For each `verb => signatures` in `entries` and each signature in `signatures`,
define in module `mod` the method of `verb` that answers a `T` with
`inner(x::T)`. A signature is a tuple of argument types with [`Wrapper`](@ref)
where the `T` stands, so

    forward_verbs!(@__MODULE__, AbstractCellLookup, parent,
        ring => ((Wrapper, Int, Integer),))

defines

    ring(x::AbstractCellLookup, a2::Int, a3::Integer; kw...) = ring(parent(x), a2, a3; kw...)

List one signature per number of
arguments: defaults, positional and keyword alike, are those of the method that
answers. This is for wrappers that are not grids; a grid wrapper subtypes
`GridInterface.AbstractWrappedGrid`.
"""
function forward_verbs!(mod::Module, T::Type, inner, entries::Pair{<:Function}...)
    for (verb, signatures) in entries, Ts in signatures
        args = [Symbol(:a, k) for k in eachindex(Ts)]
        vars = [Symbol(:A, k) for k in eachindex(Ts)]
        # A type variable per argument, so that a callback is specialized on.
        bounds = [:($V <: $(Ti === Wrapper ? T : Ti)) for (V, Ti) in zip(vars, Ts)]
        sig = [:($a::$V) for (a, V) in zip(args, vars)]
        call = [Ti === Wrapper ? :($inner($a)) : a for (a, Ti) in zip(args, Ts)]
        Core.eval(mod, :(Base.@constprop :aggressive @inline (::$(typeof(verb)))($(sig...); kw...) where {$(bounds...)} =
            $verb($(call...); kw...)))
    end
    return nothing
end
