"""
# Extended help

    dim(cha::ConvexHullArray)

### Output

If the array is empty, the result is zero (0).
"""
function dim(cha::ConvexHullArray)
    return length(cha.array) == 0 ? 0 : dim(cha.array[1])
end
