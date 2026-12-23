@validate function minkowski_difference(U1::Universe, U2::Universe)
    return _minkowski_difference_universe(U1, U2)
end

function _minkowski_difference_universe(U::Universe, X::LazySet)
    N = promote_type(eltype(U), eltype(X))
    return Universe{N}(dim(U))
end

# COV_EXCL_START
# see ext/LazySets/UniverseExt.jl
_minkowski_difference_universe2(X, U) = error()
# COV_EXCL_STOP
