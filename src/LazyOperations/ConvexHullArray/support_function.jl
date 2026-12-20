"""
# Extended help

    ρ(d::AbstractVector, cha::ConvexHullArray)

### Algorithm

This algorithm calculates the maximum over all ``ρ(d, X_i)``, where the
``X_1, …, X_k`` are the sets in the array of `cha`.
"""
@validate function ρ(d::AbstractVector, cha::ConvexHullArray)
    return maximum(ρ(d, Xi) for Xi in cha)
end
