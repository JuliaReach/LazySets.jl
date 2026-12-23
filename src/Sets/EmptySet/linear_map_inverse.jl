function linear_map_inverse(Minv::AbstractMatrix, ∅::EmptySet)
    @assert size(Minv, 1) == dim(∅) "a linear map of size $(size(Minv)) " *
                                    "cannot be applied to a set of dimension $(dim(∅))"
    N = promote_type(eltype(Minv), eltype(∅))
    n = size(Minv, 2)
    return EmptySet{N}(n)
end
