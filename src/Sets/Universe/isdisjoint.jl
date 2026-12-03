@validate function isdisjoint(U1::Universe, U2::Universe, witness::Val=Val(false))
    return _isdisjoint_universe(U1, U2, witness)
end

function _isdisjoint_universe(U::Universe, X::LazySet, witness::Val{W}=Val(false)) where {W}
    if isempty(X)
        return _witness_result_empty(witness, true, U, X)
    else
        return W ? (false, an_element(X)) : false
    end
end
