"""
# Extended help

    an_element(tr::Translation)

### Algorithm

This implementation translates the result of `an_element` for the wrapped set.
"""
function an_element(tr::Translation)
    return an_element(tr.X) + tr.v
end
