@validate function ⊂(∅₁::EmptySet, ∅₂::EmptySet, witness::Val=Val(false))
    return _isstrictsubset_emptyset(∅₁, ∅₂, witness)
end

function _isstrictsubset_emptyset(∅::EmptySet, X::LazySet, witness::Val{W}=Val(false)) where {W}
    if isempty(X)
        return _witness_result_empty(witness, false, ∅, X)
    else
        return W ? (true, an_element(X)) : true
    end
end

function _isstrictsubset_emptyset2(X::LazySet, ∅::EmptySet, witness::Val{W}=Val(false)) where {W}
    if W
        empty, w = isempty(X, witness)
        if empty
            N = promote_type(eltype(X), eltype(∅))
            return (false, N[])
        else
            return _witness_result(witness, false, w)
        end
    end
    return false
end
