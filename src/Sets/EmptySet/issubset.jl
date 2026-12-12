@validate function issubset(∅₁::EmptySet, ∅₂::EmptySet, witness::Val=Val(false))
    return _issubset_emptyset(∅₁, ∅₂, witness)
end

function _issubset_emptyset(∅::EmptySet, X::LazySet, witness::Val=Val(false))
    return _witness_result_empty(witness, true, ∅, X)
end

function _issubset_emptyset2(X::LazySet, ∅::EmptySet, witness::Val{W}=Val(false)) where {W}
    if isempty(X)
        return _witness_result_empty(witness, true, X, ∅)
    else
        return W ? (false, an_element(X)) : false
    end
end
