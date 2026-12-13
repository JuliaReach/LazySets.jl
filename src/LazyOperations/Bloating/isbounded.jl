"""
# Extended help

    isbounded(B::Bloating)

### Algorithm

This implementation checks boundedness of the wrapped set.
"""
function isbounded(B::Bloating)
    return isbounded(B.X)
end
