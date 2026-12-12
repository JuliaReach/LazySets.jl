@validate function isequivalent(∅₁::EmptySet, ∅₂::EmptySet, witness::Val=Val(false))
    return _witness_result_empty(witness, true, ∅₁, ∅₂)
end
