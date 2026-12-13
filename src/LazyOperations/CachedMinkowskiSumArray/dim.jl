"""
# Extended help

    dim(cms::CachedMinkowskiSumArray)

### Output

If the array is empty, the result is ``-1``.
"""
function dim(cms::CachedMinkowskiSumArray)
    return isempty(cms.array) ? -1 : dim(cms.array[1])
end
