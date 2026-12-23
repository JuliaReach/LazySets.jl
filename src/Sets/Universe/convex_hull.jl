@validate function convex_hull(U1::Universe, U2::Universe)
    return _convex_hull_universe(U1, U2)
end

# the universe is absorbing for the convex hull
function _convex_hull_universe(U::Universe, X::LazySet)
    N = promote_type(eltype(U), eltype(X))
    return Universe{N}(dim(U))
end
