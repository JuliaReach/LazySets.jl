@validate function issubset(X::Interval, Y::Interval, witness::Val{W}=Val(false)) where {W}
    if _min(Y) > _min(X)
        return W ? (false, low(X)) : false
    elseif _max(X) > _max(Y)
        return W ? (false, high(X)) : false
    end
    return _witness_result_empty(witness, true, X, Y)
end
