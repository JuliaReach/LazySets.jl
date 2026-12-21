"""
# Extended help

    ρ(d::AbstractVector, cup::UnionSetArray)

### Algorithm

The support function of the union of a finite number of sets ``X₁, X₂, ...``
can be obtained as the maximum of ``ρ(d, X₁), ρ(d, X₂), ...``.
"""
@validate function ρ(d::AbstractVector, cup::UnionSetArray)
    return maximum(Xi -> ρ(d, Xi), array(cup))
end
