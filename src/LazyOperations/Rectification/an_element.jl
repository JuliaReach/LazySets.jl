"""
# Extended help

    an_element(R::Rectification)

### Algorithm

This implementation rectifies the result of `an_element` for the wrapped set.
"""
function an_element(R::Rectification)
    return rectify(an_element(R.X))
end
