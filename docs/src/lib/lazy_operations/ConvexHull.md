```@meta
CurrentModule = LazySets
```

# Convex hull

## [Binary convex hull (ConvexHull)](@id def_ConvexHull)

```@docs
ConvexHull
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
isbounded(::ConvexHull)
swap(::ConvexHull)
ρ(::AbstractVector, ::ConvexHull)
σ(::AbstractVector, ::ConvexHull)
isempty(::ConvexHull)
vertices_list(::ConvexHull)
```
Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`constraints_list`](@ref constraints_list(::LazySet))
* [`dim`](@ref dim(::LazySet))

Inherited from [`LazySet`](@ref):
* [`norm`](@ref norm(::LazySet, ::Real))
* [`radius`](@ref radius(::LazySet, ::Real))
* [`diameter`](@ref diameter(::LazySet, ::Real))
* [`an_element`](@ref an_element(::LazySet))
* [`reflect`](@ref reflect(::LazySet))

## [``n``-ary convex hull (ConvexHullArray)](@id def_ConvexHullArray)

```@docs
ConvexHullArray
ConvexHull!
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
dim(::ConvexHullArray)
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
isbounded(::ConvexHullArray)
ρ(::AbstractVector, ::ConvexHullArray)
σ(::AbstractVector, ::ConvexHullArray)
array(::ConvexHullArray)
isempty(::ConvexHullArray)
vertices_list(::ConvexHullArray)
```
Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`constraints_list`](@ref constraints_list(::LazySet))

Inherited from [`LazySet`](@ref):
* [`norm`](@ref norm(::LazySet, ::Real))
* [`radius`](@ref radius(::LazySet, ::Real))
* [`diameter`](@ref diameter(::LazySet, ::Real))
* [`an_element`](@ref an_element(::LazySet))
* [`reflect`](@ref reflect(::LazySet))
