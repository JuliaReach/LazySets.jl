"""
# Extended help

    an_element(lm::LinearMap)

### Algorithm

This implementation applies the linear map to the result of `an_element` for
the wrapped set.
"""
function an_element(lm::LinearMap)
    return lm.M * an_element(lm.X)
end
