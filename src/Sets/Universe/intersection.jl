@validate function intersection(U1::Universe, U2::Universe)
    N = promote_type(eltype(U1), eltype(U2))
    return Universe{N}(dim(U1))
end

function _intersection_universe(U::Universe, X::LazySet)
    return X
end
