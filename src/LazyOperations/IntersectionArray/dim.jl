"""
# Extended help

    dim(ia::IntersectionArray)

### Output

If the array is empty, the result is zero (0).
"""
function dim(ia::IntersectionArray)
    return length(ia.array) == 0 ? 0 : dim(ia.array[1])
end
