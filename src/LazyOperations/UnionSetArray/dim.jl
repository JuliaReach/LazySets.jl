"""
# Extended help

    dim(cup::UnionSetArray)

### Output

If the array is empty, the result is zero (0).
"""
function dim(cup::UnionSetArray)
    return length(cup.array) == 0 ? 0 : dim(cup.array[1])
end
