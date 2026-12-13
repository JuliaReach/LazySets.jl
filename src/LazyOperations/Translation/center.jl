"""
# Extended help

    center(tr::Translation)

### Algorithm

This implementation translates the center of the wrapped set.
"""
function center(tr::Translation)
    return center(tr.X) + tr.v
end
