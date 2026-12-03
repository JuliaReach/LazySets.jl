function isempty(U::Universe, ::Val{W}=Val(false)) where {W}
    return W ? (false, an_element(U)) : false
end
