"""
# Extended help

    center(ms::MinkowskiSum)

### Algorithm

This implementation sums the centers of the wrapped sets.
"""
function center(ms::MinkowskiSum)
    return center(ms.X) + center(ms.Y)
end
