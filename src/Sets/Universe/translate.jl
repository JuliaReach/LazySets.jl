# no special method for `eltype(v) == eltype(U)` (returning `U`) needed:
# `Universe` is an `isbits` type, so creating a new instance does not allocate
# and is `===` to `U`
@validate function translate(U::Universe, v::AbstractVector)
    N = promote_type(eltype(v), eltype(U))
    return Universe{N}(dim(U))
end

@validate function translate!(U::Universe, v::AbstractVector)
    return U
end
