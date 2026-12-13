"""
# Extended help

    center(cpa::CartesianProductArray)

### Algorithm

This implementation concatenates the centers of the wrapped sets.
"""
function center(cpa::CartesianProductArray)
    return reduce(vcat, center(X) for X in cpa)
end
