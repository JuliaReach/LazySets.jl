@validate function convex_hull(∅₁::EmptySet, ∅₂::EmptySet)
    N = promote_type(eltype(∅₁), eltype(∅₂))
    return EmptySet{N}(dim(∅₁))
end

function _convex_hull_emptyset(∅::EmptySet, X::LazySet)
    return convex_hull(X)
end
