@validate function minkowski_difference(∅₁::EmptySet, ∅₂::EmptySet)
    return _minkowski_difference_emptyset2(∅₁, ∅₂)
end

# COV_EXCL_START
# see ext/LazySets/EmptySetExt.jl
_minkowski_difference_emptyset(∅, X) = error()
_minkowski_difference_emptyset2(X, ∅) = error()
# COV_EXCL_STOP
