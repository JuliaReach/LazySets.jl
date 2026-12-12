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
in(::AbstractVector, ::Complement)
isempty(::Complement)
```

Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
* [`dim`](@ref dim(::LazySet))
