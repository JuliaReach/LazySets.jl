"""
# Extended help

    isempty(ms::MinkowskiSum)

### Algorithm

This implementation checks whether any of the wrapped sets is empty.
"""
function isempty(ms::MinkowskiSum)
    return isempty(ms.X) || isempty(ms.Y)
end
