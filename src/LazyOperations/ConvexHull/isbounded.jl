"""
# Extended help

    isbounded(ch::ConvexHull)

### Algorithm

This implementation checks boundedness of both wrapped sets.
"""
function isbounded(ch::ConvexHull)
    return isbounded(ch.X) && isbounded(ch.Y)
end
