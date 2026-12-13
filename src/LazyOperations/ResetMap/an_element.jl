"""
# Extended help

    an_element(rm::ResetMap)

### Algorithm

This implementation applies the reset map to the result of `an_element` for the
wrapped set.
"""
function an_element(rm::ResetMap)
    return substitute(rm.resets, an_element(rm.X))
end
