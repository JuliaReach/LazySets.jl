```@meta
CurrentModule = LazySets
```

# [Complement](@id def_Complement)

The concrete complement can be computed with the function `complement` (with a
lower-case "c").

```@docs
Complement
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
constraints_list(::Complement)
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
isempty(::Complement)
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
in(::AbstractVector, ::Complement)
```

Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`dim`](@ref dim(::LazySet))
* [`translate`](@ref translate(::LazySet, ::AbstractVector))
