"""
# Extended help

    dim(cup::UnionSetArray)

### Output

If the array is empty, the result is ``-1``.
"""
function dim(cup::UnionSetArray)
    return isempty(cup.array) ? -1 : dim(cup.array[1])
end
