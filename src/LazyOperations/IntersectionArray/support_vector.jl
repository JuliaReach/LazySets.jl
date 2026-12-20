"""
# Extended help

    σ(d::AbstractVector, ia::IntersectionArray)

### Algorithm

This implementation computes the concrete intersection, which can be expensive.
"""
@validate function σ(d::AbstractVector, ia::IntersectionArray)
    X = concretize(ia)
    return σ(d, X)
end
