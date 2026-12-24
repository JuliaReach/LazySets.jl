@validate function ⊂(X::Interval, Y::Interval, witness::Val{W}=Val(false)) where {W}
    # `X ⊆ Y`?
    if !_leq(_min(Y), _min(X))
        return W ? (false, low(X)) : false
    elseif !_leq(_max(X), _max(Y))
        return W ? (false, high(X)) : false
    end
    # `Y ⊈ X`?
    if !_leq(_min(X), _min(Y))
        return W ? (true, low(Y)) : true
    elseif !_leq(_max(Y), _max(X))
        return W ? (true, high(Y)) : true
    end
    return _witness_result_empty(witness, false, X, Y)
end
