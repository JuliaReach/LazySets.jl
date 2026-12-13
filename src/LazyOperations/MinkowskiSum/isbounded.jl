"""
# Extended help

    isbounded(ms::MinkowskiSum)

### Algorithm

This implementation checks boundedness of both wrapped sets.
"""
function isbounded(ms::MinkowskiSum)
    return isbounded(ms.X) && isbounded(ms.Y)
end
