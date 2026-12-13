"""
# Extended help

    isbounded(cp::CartesianProduct)

### Algorithm

This implementation checks boundedness of both wrapped sets.
"""
function isbounded(cp::CartesianProduct)
    return isbounded(cp.X) && isbounded(cp.Y)
end
