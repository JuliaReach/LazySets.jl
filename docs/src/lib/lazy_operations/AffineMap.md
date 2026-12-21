```@meta
CurrentModule = LazySets
```

# [Affine map (AffineMap)](@id def_AffineMap)

```@docs
AffineMap
```

Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`translate`](@ref translate(::LazySet, ::AbstractVector))

Inherited from [`AbstractAffineMap`](@ref):
* [`dim`](@ref dim(::LazySet))
* [`σ`](@ref σ(::AbstractVector, ::LazySet))
* [`ρ`](@ref ρ(::AbstractVector, ::LazySet))
* [`an_element`](@ref an_element(::AbstractAffineMap))
* [`isempty`](@ref isempty(::AbstractAffineMap))
* [`isbounded`](@ref isbounded(::AbstractAffineMap))
* [`in`](@ref in(::AbstractVector, ::AbstractAffineMap))
* [`vertices_list`](@ref vertices_list(::AbstractAffineMap))
* [`constraints_list`](@ref constraints_list(::AbstractAffineMap))
* [`linear_map`](@ref linear_map(::AbstractMatrix, ::LazySet))

Inherited from [`LazySet`](@ref):
* [`reflect`](@ref reflect(::LazySet))
* [`permute`](@ref permute(::LazySet, ::AbstractVector{Int}))
