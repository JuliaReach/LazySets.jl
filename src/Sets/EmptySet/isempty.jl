function isempty(∅::EmptySet, witness::Val=Val(false))
    return _witness_result_empty(witness, true, eltype(∅))
end
