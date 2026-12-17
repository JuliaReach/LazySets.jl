"""
# Extended help

    in(x::AbstractVector, R::Rectification)

### Algorithm

This implementation first scans for negative entries in the vector.
If there are any, the vector is not contained in the rectification.

Next, this implementation checks membership in the wrapped set.
If the answer is positive, the vector is contained in the rectification.
(This holds because negative entries have been ruled out before.)

Otherwise, this implementation scans for zero entries in the vector.
If there are none, membership reduces to membership in the wrapped set, and so
the answer is negative.

Finally, if there are zero entries in the vector and the vector is not contained
in the wrapped set, this implementation computes an exact representation of the
rectification as a union of projections (cached in `R`) and checks membership in
it.
"""
@validate function in(x::AbstractVector, R::Rectification)
    N = promote_type(eltype(x), eltype(R))
    # scan for negative entries
    if any(xi -> xi < zero(N), x)
        return false
    end

    # membership test in the wrapped set
    if x ∈ R.X
        return true
    end

    # scan for zero entries
    if all(!iszero, x)
        return false
    end

    # compute exact set
    Y = _compute_exact_representation!(R)
    return x ∈ Y
end
