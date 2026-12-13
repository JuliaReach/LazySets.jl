"""
# Extended help

    isempty(cha::ConvexHullArray)

### Algorithm

This implementation checks whether all wrapped sets are empty.
"""
function isempty(cha::ConvexHullArray)
    return all(isempty, array(cha))
end
