"""
# Extended help

    dim(msa::MinkowskiSumArray)

### Output

If the array is empty, the result is ``-1``.
"""
function dim(msa::MinkowskiSumArray)
    return isempty(msa.array) ? -1 : dim(msa.array[1])
end
