@validate function isequivalent(I1::Interval, I2::Interval, witness::Val{W}=Val(false)) where {W}
    # same checks as `I1 ≈ I2`
    if !_isapprox(_min(I1), _min(I2))
        # smaller lower bound is only contained in one interval
        return W ? (false, _min(I1) < _min(I2) ? low(I1) : low(I2)) : false
    elseif !_isapprox(_max(I1), _max(I2))
        # larger upper bound is only contained in one interval
        return W ? (false, _max(I1) > _max(I2) ? high(I1) : high(I2)) : false
    end
    return _witness_result_empty(witness, true, I1, I2)
end
