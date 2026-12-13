"""
# Extended help

    isempty(ch::ConvexHull)

### Algorithm

This implementation checks whether all wrapped sets are empty.
"""
function isempty(ch::ConvexHull)
    return isempty(ch.X) && isempty(ch.Y)
end
