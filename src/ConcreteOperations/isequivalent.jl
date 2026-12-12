"""
# Extended help

    isequivalent(X::LazySet, Y::LazySet, [witness]::Val{W}=Val(false)) where {W}

### Algorithm

The default implementation first checks `X ≈ Y`, which returns `true` if and
only if `X` and `Y` have the same base type and approximately the same values.
If that fails, the implementation checks emptiness of `X` and `Y` and then the
double inclusion `X ⊆ Y && Y ⊆ X`.
The witness is obtained from the respective emptiness or inclusion check.

### Examples

```jldoctest
julia> X = BallInf([0.1, 0.2], 0.3);

julia> Y = convert(HPolytope, X);

julia> X == Y
false

julia> isequivalent(X, Y)
true
```
"""
@validate function isequivalent(X::LazySet, Y::LazySet, witness::Val{W}=Val(false)) where {W}
    if X ≈ Y
        return _witness_result_empty(witness, true, X, Y)
    end
    if isempty(X)
        # any point in `Y` is in `Y ∖ X`
        return isempty(Y, witness)
    elseif isempty(Y)
        # any point in `X` is in `X ∖ Y`
        return W ? (false, an_element(X)) : false
    end
    return _isequivalent_inclusion(X, Y, witness)
end

function _isequivalent_inclusion(X::LazySet, Y::LazySet, witness::Val{W}=Val(false)) where {W}
    if W
        # a witness of `X ⊈ Y` is in `X ∖ Y`
        res, w = ⊆(X, Y, witness)
        if !res
            return (false, w)
        end
        # a witness of `Y ⊈ X` is in `Y ∖ X`
        return ⊆(Y, X, witness)
    end
    return X ⊆ Y && Y ⊆ X
end

@validate_commutative function isequivalent(S::AbstractSingleton, Z::AbstractZonotope,
                                            witness::Val{W}=Val(false)) where {W}
    c = center(Z)
    if !_isapprox(c, center(S))
        # the center of `Z` is in `Z ∖ S`
        return W ? (false, c) : false
    end
    G = genmat(Z)
    for j in axes(G, 2)
        g = view(G, :, j)
        if !all(isapproxzero, g)
            # the center shifted by a nonzero generator is in `Z ∖ S`
            return W ? (false, c + g) : false
        end
    end
    return _witness_result_empty(witness, true, S, Z)
end

@validate_commutative function isequivalent(S::AbstractSingleton, H::AbstractHyperrectangle,
                                            witness::Val{W}=Val(false)) where {W}
    @assert dim(S) == dim(H) "incompatible dimensions"

    @inbounds for i in 1:dim(S)
        if !_isapprox(center(H, i), center(S, i))
            # the center of `H` is in `H ∖ S`
            return W ? (false, center(H)) : false
        elseif !isapproxzero(radius_hyperrectangle(H, i))
            # the vertex `high(H)` differs from `S` in dimension `i` and is in `H ∖ S`
            return W ? (false, high(H)) : false
        end
    end
    return _witness_result_empty(witness, true, S, H)
end

@validate function isequivalent(S1::AbstractSingleton, S2::AbstractSingleton,
                                witness::Val{W}=Val(false)) where {W}
    c1 = center(S1)
    result = _isapprox(c1, center(S2))
    return _witness_result_empty(witness, result, S1, S2, c1)
end

@validate_commutative function isequivalent(∅::EmptySet, X::LazySet, witness::Val=Val(false))
    return _issubset_emptyset2(X, ∅, witness)
end

@validate_commutative function isequivalent(U::Universe, X::LazySet, witness::Val=Val(false))
    return isuniversal(X, witness)
end

# disambiguation
@validate_commutative function isequivalent(U::Universe, ∅::EmptySet,
                                            witness::Val{W}=Val(false)) where {W}
    if W
        return (false, an_element(U))
    end
    return false
end
