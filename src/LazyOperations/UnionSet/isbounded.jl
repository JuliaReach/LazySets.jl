"""
# Extended help

    isbounded(cup::UnionSet)

### Algorithm

This implementation checks boundedness of both wrapped sets.
"""
function isbounded(cup::UnionSet)
    return isbounded(cup.X) && isbounded(cup.Y)
end
