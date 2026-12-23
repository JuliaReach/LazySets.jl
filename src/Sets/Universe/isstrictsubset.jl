@validate function ⊂(U1::Universe, U2::Universe, witness::Val=Val(false))
    return _isstrictsubset_universe2(U1, U2, witness)
end

# `U ⊂ X` never holds; the witness is a point in `U` but not in `X` (if any)
function _isstrictsubset_universe(U::Universe, X::LazySet, witness::Val{W}=Val(false)) where {W}
    if W
        _, w = isuniversal(X, witness)
        return (false, w)
    end
    return false
end

# `X ⊂ U` holds iff `X` is not universal; the witness is a point in `U` but not in `X` (if any)
function _isstrictsubset_universe2(X::LazySet, U::Universe, witness::Val{W}=Val(false)) where {W}
    if W
        universal, w = isuniversal(X, witness)
        return (!universal, w)
    end
    return !isuniversal(X)
end
