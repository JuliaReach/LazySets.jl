"""
# Extended help

    isempty(cup::UnionSet)

### Algorithm

This implementation checks whether all wrapped sets are empty.
"""
function isempty(cup::UnionSet)
    return isempty(cup.X) && isempty(cup.Y)
end
