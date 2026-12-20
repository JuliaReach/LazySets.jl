"""
# Extended help

    σ(d::AbstractVector, cap::Intersection)

### Algorithm

We compute the concrete intersection, which may be expensive.
"""
@validate function σ(d::AbstractVector, cap::Intersection)
    X = concretize(cap)
    return σ(d, X)
end
