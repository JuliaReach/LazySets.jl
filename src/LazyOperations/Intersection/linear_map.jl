"""
# Extended help

    linear_map(M::AbstractMatrix, cap::Intersection)

### Algorithm

This implementation first computes the concrete intersection of the wrapped
sets.
"""
@validate function linear_map(M::AbstractMatrix, cap::Intersection)
    return linear_map(M, intersection(cap.X, cap.Y))
end
