"""
# Extended help

    ρ(d::AbstractVector, ia::IntersectionArray)

### Algorithm

This implementation computes the concrete intersection, which can be expensive.
"""
@validate function ρ(d::AbstractVector, ia::IntersectionArray)
    X = concretize(ia)
    return ρ(d, X)
end
