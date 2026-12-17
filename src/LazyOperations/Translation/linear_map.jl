"""
# Extended help

    linear_map(M::AbstractMatrix, tr::Translation)

### Algorithm

This implementation computes `affine_map(M, X, M * v)`, where `X` is the wrapped
set and `v` is the translation vector.
"""
@validate function linear_map(M::AbstractMatrix, tr::Translation)
    return affine_map(M, tr.X, M * tr.v)
end
