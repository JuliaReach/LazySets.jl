```@meta
CurrentModule = LazySets
```

# [Complement](@id def_Complement)

The concrete complement can be computed with the function `complement` (with a
lower-case "c").

```@docs
Complement
dim(::Complement)
in(::AbstractVector, ::Complement)
isempty(::Complement)
constraints_list(::Complement)
```

Undocumented implementations:

* [`concretize`](@ref concretize(::LazySet))
