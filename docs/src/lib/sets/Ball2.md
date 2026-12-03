```@meta
CurrentModule = LazySets.Ball2Module
```

# [Euclidean-norm ball (Ball2)](@id def_Ball2)

```@docs
Ball2
```

## Operations

```@docs
chebyshev_center_radius(::Ball2)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
rand(::Type{LazySet})
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
rand(::Type{Ball2})
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
reflect(::LazySet)
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
reflect(::Ball2)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
volume(::LazySet)
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
volume(::Ball2)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
in(::AbstractVector, ::LazySet)
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
in(::AbstractVector, ::Ball2)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
sample(::LazySet, ::Int)
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
sample(::Ball2, ::Int)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
ρ(::AbstractVector, ::LazySet)
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
ρ(::AbstractVector, ::Ball2)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
σ(::AbstractVector, ::LazySet)
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
σ(::AbstractVector, ::Ball2)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
translate!(::LazySet, ::AbstractVector)
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
translate!(::Ball2, ::AbstractVector)
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
isdisjoint(::LazySet, ::LazySet, ::Union{Val,Bool}=Val(false))
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
isdisjoint(::Ball2, ::Ball2, ::Val{W}=Val(false)) where {W}
```
```@meta
CurrentModule = LazySets.API
```
```@docs; canonical=false
issubset(::LazySet, ::LazySet, ::Union{Val,Bool}=Val(false))
```
```@meta
CurrentModule = LazySets.Ball2Module
```
```@docs
issubset(::Ball2, ::Ball2, ::Val{W}=Val(false)) where {W}
```

```@meta
CurrentModule = LazySets.API
```

Undocumented implementations:
* [`area`](@ref area(::LazySet))
* [`center`](@ref center(::LazySet))
* [`isoperationtype`](@ref isoperationtype(::Type{LazySet}))
* [`project`](@ref project(::LazySet, ::AbstractVector{Int}))
* [`scale`](@ref scale(::Real, ::LazySet))
```@meta
CurrentModule = LazySets
```
* [`norm_ball`](@ref norm_ball(::LazySet))
* [`radius_ball`](@ref radius_ball(::LazySet))

Inherited from [`LazySet`](@ref):
* [`concretize`](@ref concretize(::LazySet))
* [`convex_hull`](@ref convex_hull(::LazySet))
* `copy(::LazySet)`
* [`diameter`](@ref diameter(::LazySet, ::Real))
* [`eltype`](@ref eltype(::Type{<:LazySet}))
* [`high`](@ref high(::LazySet))
* [`isconvex`](@ref isconvex(::LazySet))
* [`isoperation`](@ref isoperation(::LazySet))
* [`ispolyhedral`](@ref ispolyhedral(::LazySet))
* [`ispolyhedraltype`](@ref ispolyhedraltype(::Type{LazySet}))
* [`ispolytopic`](@ref ispolytopic(::LazySet))
* [`ispolytopictype`](@ref ispolytopictype(::Type{LazySet}))
* [`low`](@ref low(::LazySet))
* [`norm`](@ref norm(::LazySet, ::Real))
* [`polyhedron`](@ref polyhedron(::LazySet))
* [`radius`](@ref radius(::LazySet, ::Real))
* [`rationalize`](@ref rationalize(::LazySet))
* [`rectify`](@ref rectify(::LazySet))
* [`tosimplehrep`](@ref tosimplehrep(::LazySet))
* [`translate`](@ref translate(::LazySet, ::AbstractVector))
* [`triangulate`](@ref triangulate(::LazySet))
* [`triangulate_faces`](@ref triangulate_faces(::LazySet))
* [`is_interior_point`](@ref is_interior_point(::AbstractVector, ::LazySet))
* [`cartesian_product`](@ref cartesian_product(::LazySet, ::LazySet))
* [`convex_hull`](@ref convex_hull(::LazySet, ::LazySet))
* [`isapprox`](@ref isapprox(::LazySet, ::LazySet))
* [`==`](@ref ==(::LazySet, ::LazySet))
* [`isequivalent`](@ref isequivalent(::LazySet, ::LazySet))
* [`⊂`](@ref ⊂(::LazySet, ::LazySet))

Inherited from [`ConvexSet`](@ref):
* [`isconvextype`](@ref isconvextype(::Type{ConvexSet}))
* [`linear_combination`](@ref linear_combination(::ConvexSet, ::ConvexSet))

Inherited from [`AbstractCentrallySymmetric`](@ref):
* [`an_element`](@ref an_element(::AbstractCentrallySymmetric))
* [`center`](@ref center(::AbstractCentrallySymmetric, ::Int))
* [`dim`](@ref dim(::AbstractCentrallySymmetric))
* [`extrema`](@ref extrema(::AbstractCentrallySymmetric))
* [`extrema`](@ref extrema(::AbstractCentrallySymmetric, ::Int))
* [`isbounded`](@ref isbounded(::AbstractCentrallySymmetric))
* [`isboundedtype`](@ref isboundedtype(::Type{AbstractCentrallySymmetric}))
* [`isempty`](@ref isempty(::AbstractCentrallySymmetric))
* [`isuniversal`](@ref isuniversal(::AbstractCentrallySymmetric, ::Val{W}=Val(false)) where {W})

Inherited from [`AbstractBallp`](@ref):
* [`high`](@ref high(::AbstractBallp, ::Int))
* [`low`](@ref low(::AbstractBallp, ::Int))
* `minkowski_sum`

```@meta
CurrentModule = LazySets.Ball2Module
```

```@docs
_sample_unit_nball_muller!
```
