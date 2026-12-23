import LazySets

using LazySets: LazySet, dim
using LazySets.EmptySetModule: EmptySet
using LazySets.UniverseModule: Universe
import LazySets.API: complement
import LazySets.EmptySetModule: _minkowski_difference_emptyset,
                                _minkowski_difference_emptyset2

"""
# Extended help

    complement(∅::EmptySet)

### Output

The [`Universe`](@ref) of the same dimension.
"""
function complement(∅::EmptySet)
    N = eltype(∅)
    return Universe{N}(dim(∅))
end

# `∅ ⊖ X = {z | {z} ⊕ X ⊆ ∅}` is empty if `X` is nonempty, and universal otherwise
function _minkowski_difference_emptyset(∅::EmptySet, X::LazySet)
    N = promote_type(eltype(∅), eltype(X))
    if isempty(X)
        return Universe{N}(dim(∅))
    end
    return EmptySet{N}(dim(∅))
end

# `X ⊖ ∅ = {z | {z} ⊕ ∅ ⊆ X}` is universal
function _minkowski_difference_emptyset2(X::LazySet, ∅::EmptySet)
    N = promote_type(eltype(X), eltype(∅))
    return Universe{N}(dim(∅))
end
