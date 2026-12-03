@validate function isequivalent(I1::Interval, I2::Interval, witness::Val{W}=Val(false)) where {W}
    result = I1 ≈ I2
    if W && !result
        throw(ArgumentError("witness production is not supported yet"))  # TODO implement witness
    end
    return _witness_result_empty(witness, result, I1, I2)
end
