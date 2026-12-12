@validate function issubset(U1::Universe, U2::Universe, witness::Val=Val(false))
    return _issubset_universe2(U1, U2, witness)
end

function _issubset_universe(U::Universe, X::LazySet, witness::Val=Val(false))
    return isuniversal(X, witness)
end

function _issubset_universe2(X::LazySet, U::Universe, witness::Val=Val(false))
    return _witness_result_empty(witness, true, X, U)
end
