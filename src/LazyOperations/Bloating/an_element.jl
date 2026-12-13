"""
# Extended help

    an_element(B::Bloating)

### Algorithm

This implementation returns the result of `an_element` for the wrapped set.

### Notes

Negative bloating is not supported.
"""
function an_element(B::Bloating)
    if B.ε < 0
        throw(ArgumentError("negative bloating is not supported"))
    end
    return an_element(B.X)
end
