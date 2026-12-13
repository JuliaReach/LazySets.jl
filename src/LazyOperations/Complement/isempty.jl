"""
# Extended help

    isempty(C::Complement)

### Algorithm

This implementation checks whether the wrapped set is universal.
"""
function isempty(C::Complement)
    return isuniversal(C.X)
end
