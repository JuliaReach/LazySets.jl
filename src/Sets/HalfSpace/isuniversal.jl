"""
# Extended help

    isuniversal(hs::HalfSpace, [witness]::Val{W}=Val(false)) where {W}

### Algorithm

Witness production works analogously to `an_element`.
"""
function isuniversal(hs::HalfSpace, ::Val{W}=Val(false)) where {W}
    return W ? (false, _non_element_halfspace(hs.a, hs.b)) : false
end

function _non_element_halfspace(a, b)
    return _an_element_halfspace(a, b; direction_inside=false)
end
