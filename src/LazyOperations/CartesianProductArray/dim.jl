"""
# Extended help

    dim(cpa::CartesianProductArray)

### Output

If the array is empty, the result is ``-1``.
"""
function dim(cpa::CartesianProductArray)
    return isempty(cpa.array) ? -1 : sum(dim(Xi) for Xi in cpa.array)
end
