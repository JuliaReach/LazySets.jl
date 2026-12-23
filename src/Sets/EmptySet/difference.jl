@validate function difference(∅₁::EmptySet, ∅₂::EmptySet)
    return _difference_emptyset(∅₁, ∅₂)
end

function _difference_emptyset(∅::EmptySet, X::LazySet)
    N = promote_type(eltype(∅), eltype(X))
    return EmptySet{N}(dim(∅))
end

function _difference_emptyset2(X::LazySet, ::EmptySet)
    return X
end
