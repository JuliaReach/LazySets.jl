"""
# Extended help

    dim(ia::IntersectionArray)

### Output

If the array is empty, the result is ``-1``.
"""
function dim(ia::IntersectionArray)
    return isempty(ia.array) ? -1 : dim(ia.array[1])
end
