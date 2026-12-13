"""
# Extended help

    isempty(cpa::CartesianProductArray)

### Algorithm

This implementation checks whether any of the wrapped sets is empty.
"""
function isempty(cpa::CartesianProductArray)
    return any(isempty, array(cpa))
end
