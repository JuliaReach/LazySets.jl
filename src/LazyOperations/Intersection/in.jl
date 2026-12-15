"""
# Extended help

    in(x::AbstractVector, cap::Intersection)

### Algorithm

This implementation checks membership in each wrapped set.
"""
@validate function in(x::AbstractVector, cap::Intersection)
    return (x ∈ cap.X) && (x ∈ cap.Y)
end
