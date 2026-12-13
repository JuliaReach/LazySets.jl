"""
# Extended help

    center(B::Bloating)

### Algorithm

This implementation returns the center of the wrapped set.

### Notes

This implementation disregards negative bloating, which could potentially remove
the center from the set.
"""
function center(B::Bloating)
    return center(B.X)
end
