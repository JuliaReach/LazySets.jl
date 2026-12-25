```@meta
CurrentModule = LazySets
```

# Union

## [Binary set union (UnionSet)](@id def_UnionSet)

```@docs
UnionSet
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
an_element(::UnionSet)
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
isbounded(::UnionSet)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
isconvex(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
isconvex(::UnionSet)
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
isempty(::UnionSet)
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
vertices_list(::UnionSet)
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
ρ(::AbstractVector, ::UnionSet)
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
σ(::AbstractVector, ::UnionSet; algorithm="support_vector")
swap(::UnionSet)
```

Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`convex_hull`](@ref convex_hull(::LazySet))
* [`dim`](@ref dim(::LazySet))
* [`in`](@ref in(::AbstractVector, ::LazySet))
* [`translate`](@ref translate(::LazySet, ::AbstractVector))

## [``n``-ary set union (UnionSetArray)](@id def_UnionSetArray)

```@docs
UnionSetArray
UnionSet!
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
an_element(::UnionSetArray)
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
dim(::UnionSetArray)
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
isbounded(::UnionSetArray)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
isconvex(::LazySet)
```
```@meta
CurrentModule = LazySets
```
```@docs
isconvex(::UnionSetArray)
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
isempty(::UnionSetArray)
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
vertices_list(::UnionSetArray)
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
ρ(::AbstractVector, ::UnionSetArray)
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
σ(::AbstractVector, ::UnionSetArray; algorithm="support_vector")
array(::UnionSetArray)
```

Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`in`](@ref in(::AbstractVector, ::LazySet))
* [`translate`](@ref translate(::LazySet, ::AbstractVector))
