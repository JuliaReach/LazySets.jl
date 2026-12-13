```@meta
CurrentModule = LazySets
```

# [Inverse linear map (InverseLinearMap)](@id def_InverseLinearMap)

```@docs
InverseLinearMap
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
an_element(::InverseLinearMap)
dim(::InverseLinearMap)
σ(::AbstractVector, ::InverseLinearMap)
ρ(::AbstractVector, ::InverseLinearMap)
in(::AbstractVector, ::InverseLinearMap)
vertices_list(::InverseLinearMap)
constraints_list(::InverseLinearMap)
linear_map(::AbstractMatrix, ::InverseLinearMap)
```
Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))

Inherited from [`LazySet`](@ref):
* [`norm`](@ref norm(::LazySet, ::Real))
* [`radius`](@ref radius(::LazySet, ::Real))
* [`diameter`](@ref diameter(::LazySet, ::Real))
* [`reflect`](@ref reflect(::LazySet))

Inherited from [`AbstractAffineMap`](@ref):
* [`isempty`](@ref isempty(::AbstractAffineMap))
* [`isbounded`](@ref isbounded(::AbstractAffineMap))
