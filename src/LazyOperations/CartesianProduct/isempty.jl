"""
# Extended help

    isempty(cp::CartesianProduct)

### Algorithm

This implementation checks whether any of the wrapped sets is empty.
"""
function isempty(cp::CartesianProduct)
    return isempty(cp.X) || isempty(cp.Y)
end
