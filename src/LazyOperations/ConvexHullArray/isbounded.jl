"""
# Extended help

    isbounded(cha::ConvexHullArray)

### Algorithm

This implementation checks boundedness of all wrapped sets.
"""
function isbounded(cha::ConvexHullArray)
    isboundedtype(typeof(cha)) && return true

    return all(isbounded, cha.array)
end
