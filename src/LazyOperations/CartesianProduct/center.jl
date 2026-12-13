"""
# Extended help

    center(cp::CartesianProduct)

### Algorithm

This implementation concatenates the centers of the wrapped sets.
"""
function center(cp::CartesianProduct)
    return vcat(center(cp.X), center(cp.Y))
end
