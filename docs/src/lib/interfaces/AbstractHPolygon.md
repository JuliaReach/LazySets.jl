```@contents
Pages = ["AbstractHPolygon.md"]
Depth = 3
```

```@meta
CurrentModule = LazySets
```

# [Polygons in constraint representation (AbstractHPolygon)](@id def_AbstractHPolygon)

An HPolygon is a polygon in H-representation (or constraint representation).

```@docs
AbstractHPolygon
```

This interface defines the following functions:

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
an_element(::AbstractHPolygon)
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
constraints_list(::AbstractHPolygon)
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
isbounded(::AbstractHPolygon)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
rand(::Type{<:LazySet})
```
```@meta
CurrentModule = LazySets
```
```@docs
rand(::Type{HPOLYGON}) where {HPOLYGON<:AbstractHPolygon}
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
vertices_list(::AbstractHPolygon)
normalize(P::AbstractHPolygon{N}, p::Real=N(2)) where {N}
remove_redundant_constraints!(::AbstractHPolygon)
tohrep(::HPOLYGON) where {HPOLYGON<:AbstractHPolygon}
tovrep(::AbstractHPolygon)
addconstraint!(::AbstractHPolygon, ::HalfSpace)
addconstraint!(::Vector{<:HalfSpace}, ::HalfSpace)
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
in(::AbstractVector, ::AbstractHPolygon)
isredundant(::HalfSpace, ::HalfSpace, ::HalfSpace)
```

## Implementations

* [Polygon in constraint representation (HPolygon)](@ref def_HPolygon)
