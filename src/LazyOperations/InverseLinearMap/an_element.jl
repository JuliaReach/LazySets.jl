"""
# Extended help

    an_element(ilm::InverseLinearMap)

### Algorithm

This implementation applies the inverse linear map to the result of `an_element`
for the wrapped set.
"""
function an_element(ilm::InverseLinearMap)
    return ilm.M \ an_element(ilm.X)
end
