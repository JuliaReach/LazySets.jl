"""
# Extended help

    ρ(d::AbstractVector, cup::UnionSet)

### Algorithm

The support function of the union of two sets ``X`` and ``Y`` evaluates to the
maximum of the support-function evaluations of ``X`` and ``Y``.
"""
@validate function ρ(d::AbstractVector, cup::UnionSet)
    X, Y = cup.X, cup.Y
    return max(ρ(d, X), ρ(d, Y))
end
