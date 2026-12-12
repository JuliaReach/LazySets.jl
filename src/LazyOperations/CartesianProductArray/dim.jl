"""
# Extended help

    dim(cpa::CartesianProductArray)

### Output

If the array is empty, the result is zero (0).
"""
function dim(cpa::CartesianProductArray)
    return length(cpa.array) == 0 ? 0 : sum(dim(Xi) for Xi in cpa.array)
end
