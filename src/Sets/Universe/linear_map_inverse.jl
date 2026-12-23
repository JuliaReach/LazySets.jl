function linear_map_inverse(Minv::AbstractMatrix, U::Universe)
    @assert size(Minv, 1) == dim(U) "a linear map of size $(size(Minv)) " *
                                    "cannot be applied to a universe of dimension $(dim(U))"
    N = promote_type(eltype(Minv), eltype(U))
    n = size(Minv, 2)
    return Universe{N}(n)
end
