"""
# Extended help

    isempty(B::Bloating)

### Notes

This implementation disregards negative bloating, which could potentially turn a
non-empty set into an empty set.

### Algorithm

This implementation checks whether the wrapped set is empty.
"""
function isempty(B::Bloating)
    return isempty(B.X)
end
