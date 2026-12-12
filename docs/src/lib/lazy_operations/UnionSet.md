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
swap(::UnionSet)
σ(::AbstractVector, ::UnionSet; algorithm="support_vector")
ρ(::AbstractVector, ::UnionSet)
in(::AbstractVector, ::UnionSet)
isempty(::UnionSet)
isbounded(::UnionSet)
vertices_list(::UnionSet)
```

Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`convex_hull`](@ref convex_hull(::LazySet))
* [`dim`](@ref dim(::LazySet))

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
array(::UnionSetArray)
σ(::AbstractVector, ::UnionSetArray; algorithm="support_vector")
ρ(::AbstractVector, ::UnionSetArray)
in(::AbstractVector, ::UnionSetArray)
isempty(::UnionSetArray)
isbounded(::UnionSetArray)
vertices_list(::UnionSetArray)
```

Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
