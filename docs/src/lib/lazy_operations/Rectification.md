```@meta
CurrentModule = LazySets
```

# [Rectification](@id def_Rectification)

```@docs
Rectification
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
an_element(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
an_element(::Rectification)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
isbounded(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
isbounded(::Rectification)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
isempty(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
isempty(::Rectification)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
in(::AbstractVector, ::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
in(::AbstractVector, ::Rectification)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
ρ(::AbstractVector, ::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
ρ(::AbstractVector, ::Rectification)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
σ(::AbstractVector, ::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
σ(::AbstractVector, ::Rectification{N, <:AbstractHyperrectangle}) where {N}
σ(::AbstractVector, ::Rectification{N, <:CartesianProduct}) where {N}
σ(::AbstractVector, ::Rectification{N, <:CartesianProductArray}) where {N}
set(::Rectification)
to_union_of_projections(::Rectification, ::Bool=false)
```
Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`dim`](@ref dim(::LazySet))
* [`σ`](@ref σ(::AbstractVector, ::LazySet))

Inherited from [`LazySet`](@ref):
* [`permute`](@ref permute(::LazySet, ::AbstractVector{Int}))

## Rectification cache

```@docs
RectificationCache
```
