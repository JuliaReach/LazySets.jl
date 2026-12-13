"""
# Extended help

    isbounded(cup::UnionSetArray)

### Algorithm

This implementation checks boundedness of all wrapped sets.
"""
function isbounded(cup::UnionSetArray)
    return all(isbounded, array(cup))
end
