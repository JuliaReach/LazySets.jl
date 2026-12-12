```@meta
CurrentModule = LazySets
```

# [Symmetric interval hull (SymmetricIntervalHull)](@id def_SymmetricIntervalHull)

```@docs
SymmetricIntervalHull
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
center(::SymmetricIntervalHull)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
center(::LazySet, ::Int)
```
```@meta
CurrentModule = LazySets
```
```@docs
center(::SymmetricIntervalHull, ::Int)
σ(::AbstractVector, ::SymmetricIntervalHull)
radius_hyperrectangle(::SymmetricIntervalHull)
radius_hyperrectangle(::SymmetricIntervalHull, ::Int)
```
Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`dim`](@ref dim(::LazySet))

Inherited from [`LazySet`](@ref):
* [`diameter`](@ref diameter(::LazySet, ::Real))

Inherited from [`AbstractPolytope`](@ref):
* [`isbounded`](@ref isbounded(::AbstractPolytope))

Inherited from [`AbstractCentrallySymmetricPolytope`](@ref):
* [`isempty`](@ref isempty(::AbstractCentrallySymmetricPolytope))
* [`an_element`](@ref an_element(::AbstractCentrallySymmetricPolytope))

Inherited from [`AbstractZonotope`](@ref):
* [`ngens`](@ref ngens(::AbstractZonotope))
* [`linear_map`](@ref linear_map(::AbstractMatrix, ::AbstractZonotope))
* [`order`](@ref order(::AbstractZonotope))
* [`togrep`](@ref togrep(::AbstractZonotope))
* [`translate`](@ref translate(::AbstractZonotope, ::AbstractVector))

Inherited from [`AbstractHyperrectangle`](@ref):
* [`ρ`](@ref ρ(::AbstractVector, ::AbstractHyperrectangle))
* [`σ`](@ref σ(::AbstractVector, ::AbstractHyperrectangle))
* [`in`](@ref in(::AbstractVector, ::AbstractHyperrectangle))
* [`norm`](@ref norm(::AbstractHyperrectangle, ::Real))
* [`radius`](@ref radius(::AbstractHyperrectangle, ::Real))
* [`constraints_list`](@ref constraints_list(::AbstractHyperrectangle))
* [`vertices_list`](@ref vertices_list(::AbstractHyperrectangle))
* [`high`](@ref high(::AbstractHyperrectangle))
* [`low`](@ref low(::AbstractHyperrectangle))
* [`generators`](@ref generators(::AbstractHyperrectangle))
* [`genmat`](@ref genmat(::AbstractHyperrectangle))
* [`reflect`](@ref reflect(::AbstractHyperrectangle))
