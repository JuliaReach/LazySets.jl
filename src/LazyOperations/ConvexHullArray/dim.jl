"""
# Extended help

    dim(cha::ConvexHullArray)

### Output

If the array is empty, the result is ``-1``.
"""
function dim(cha::ConvexHullArray)
    return isempty(cha.array) ? -1 : dim(cha.array[1])
end
