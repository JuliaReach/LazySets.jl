```@meta
CurrentModule = LazySets
```

# [Bloating](@id def_Bloating)

```@docs
Bloating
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
an_element(::Bloating)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
center(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
center(::Bloating)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
constraints_list(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
constraints_list(::Bloating)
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
isbounded(::Bloating)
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
isempty(::Bloating)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
ispolyhedral(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
ispolyhedral(::Bloating)
```
Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`dim`](@ref dim(::LazySet))
* [`ρ`](@ref ρ(::AbstractVector, ::LazySet))
* [`σ`](@ref σ(::AbstractVector, ::LazySet))
* [`translate`](@ref translate(::LazySet, ::AbstractVector))

Inherited from [`LazySet`](@ref):
* [`high`](@ref high(::LazySet))
* [`low`](@ref low(::LazySet))
* [`reflect`](@ref reflect(::LazySet))
* [`permute`](@ref permute(::LazySet, ::AbstractVector{Int}))
