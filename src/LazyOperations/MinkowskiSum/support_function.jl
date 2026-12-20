"""
# Extended help

    ρ(d::AbstractVector, ms::MinkowskiSum)

### Algorithm

The support function in direction ``d`` of the Minkowski sum of two sets ``X``
and ``Y`` is the sum of the support functions of ``X`` and ``Y`` in direction
``d``.
"""
@validate function ρ(d::AbstractVector, ms::MinkowskiSum)
    return _add_ρ(ρ(d, ms.X), ρ(d, ms.Y))
end
