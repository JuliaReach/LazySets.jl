function isuniversal(P::Polygon, ::Val{W}=Val(false)) where {W}
    return W ? (false, _non_element(P)) : false
end

function _non_element(P::Polygon)
    return high(P) + ones(eltype(P), 2)
end
