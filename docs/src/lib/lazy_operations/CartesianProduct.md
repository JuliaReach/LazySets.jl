```@meta
CurrentModule = LazySets
```

# Cartesian product

## [Binary Cartesian product (CartesianProduct)](@id def_CartesianProduct)

```@docs
CartesianProduct
×(::LazySet, ::LazySet)
*(::LazySet, ::LazySet)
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
center(::CartesianProduct)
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
isbounded(::CartesianProduct)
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
isempty(::CartesianProduct)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
vertices_list(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
vertices_list(::CartesianProduct)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
linear_map(::AbstractMatrix, ::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
linear_map(::AbstractMatrix, ::CartesianProduct)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
project(::LazySet, ::AbstractVector{Int})
```
```@meta
CurrentModule = LazySets
```
```@docs
project(::CartesianProduct{N,<:Interval,<:AbstractHyperrectangle}, ::AbstractVector{Int}) where {N}
project(::CartesianProduct{N,<:Interval,<:AbstractZonotope}, ::AbstractVector{Int}) where {N}
project(::CartesianProduct{N,<:Interval,<:Union{VPolygon,VPolytope}}, ::AbstractVector{Int}) where {N}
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
ρ(::AbstractVector, ::CartesianProduct)
swap(::CartesianProduct)
```
Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`constraints_list`](@ref constraints_list(::LazySet))
* [`dim`](@ref dim(::LazySet))
* [`volume`](@ref volume(::LazySet))
* [`in`](@ref in(::AbstractVector, ::LazySet))
* [`σ`](@ref σ(::AbstractVector, ::LazySet))
* [`translate`](@ref translate(::LazySet, ::AbstractVector))

Inherited from [`LazySet`](@ref):
* [`norm`](@ref norm(::LazySet, ::Real))
* [`radius`](@ref radius(::LazySet, ::Real))
* [`diameter`](@ref diameter(::LazySet, ::Real))
* [`an_element`](@ref an_element(::LazySet))
* [`reflect`](@ref reflect(::LazySet))
* [`permute`](@ref permute(::LazySet, ::AbstractVector{Int}))

## [``n``-ary Cartesian product (CartesianProductArray)](@id def_CartesianProductArray)

```@docs
CartesianProductArray
CartesianProduct!
×(::LazySet, ::LazySet...)
*(::LazySet, ::LazySet...)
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
center(::CartesianProductArray)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
dim(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
dim(::CartesianProductArray)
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
isbounded(::CartesianProductArray)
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
isempty(::CartesianProductArray)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
vertices_list(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
vertices_list(::CartesianProductArray)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
linear_map(::AbstractMatrix, ::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
linear_map(::AbstractMatrix, ::CartesianProductArray)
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
ρ(::AbstractVector, ::CartesianProductArray)
array(::CartesianProductArray)
block_structure(::CartesianProductArray)
block_to_dimension_indices(::CartesianProductArray, vars::Vector{Int})
substitute_blocks(::CartesianProductArray, ::CartesianProductArray, ::Vector{Tuple{Int,Int}})
```
Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`constraints_list`](@ref constraints_list(::LazySet))
* [`volume`](@ref volume(::LazySet))
* [`in`](@ref in(::AbstractVector, ::LazySet))
* [`σ`](@ref σ(::AbstractVector, ::LazySet))
* [`translate`](@ref translate(::LazySet, ::AbstractVector))

Inherited from [`LazySet`](@ref):
* [`norm`](@ref norm(::LazySet, ::Real))
* [`radius`](@ref radius(::LazySet, ::Real))
* [`diameter`](@ref diameter(::LazySet, ::Real))
* [`an_element`](@ref an_element(::LazySet))
* [`reflect`](@ref reflect(::LazySet))
* [`permute`](@ref permute(::LazySet, ::AbstractVector{Int}))
