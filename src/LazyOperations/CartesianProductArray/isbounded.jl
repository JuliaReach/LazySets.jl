"""
# Extended help

    isbounded(cpa::CartesianProductArray)

### Algorithm

This implementation checks boundedness of all wrapped sets.
"""
function isbounded(cpa::CartesianProductArray)
    # TODO this is incorrect if one of the wrapped sets is empty (then the result is empty)
    return all(isbounded, cpa.array)
end
