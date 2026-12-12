"""
# Extended help

    dim(msa::MinkowskiSumArray)

### Output

If the array is empty, the result is zero (0).
"""
function dim(msa::MinkowskiSumArray)
    return length(msa.array) == 0 ? 0 : dim(msa.array[1])
end
