@validate function intersection(∅₁::EmptySet, ∅₂::EmptySet)
    return _intersection_emptyset(∅₁, ∅₂)
end

function _intersection_emptyset(∅::EmptySet, X::LazySet)
    N = promote_type(eltype(∅), eltype(X))
    return EmptySet{N}(dim(∅))
end
