"""
# Extended help

    isempty(cup::UnionSetArray)

### Algorithm

This implementation checks whether all wrapped sets are empty.
"""
function isempty(cup::UnionSetArray)
    return all(isempty, array(cup))
end
