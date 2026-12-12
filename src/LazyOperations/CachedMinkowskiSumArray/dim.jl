"""
# Extended help

    dim(cms::CachedMinkowskiSumArray)

### Output

If the array is empty, the result is zero (0).
"""
function dim(cms::CachedMinkowskiSumArray)
    return length(cms.array) == 0 ? 0 : dim(cms.array[1])
end
