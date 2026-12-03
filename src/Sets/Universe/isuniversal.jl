function isuniversal(U::Universe, witness::Val=Val(false))
    return _witness_result_empty(witness, true, eltype(U))
end
