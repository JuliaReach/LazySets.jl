"""
# Extended help

    in(x::AbstractVector, H::Hyperplane)

### Algorithm

This implementation checks whether ``x`` satisfies ``a⋅x = b``.
"""
@validate function in(x::AbstractVector, H::Hyperplane)
    return _isapprox(dot(H.a, x), H.b)
end
