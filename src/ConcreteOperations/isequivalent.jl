"""
# Extended help

    isequivalent(X::LazySet, Y::LazySet, [witness]::Val{W}=Val(false)) where {W}

### Notes

Witness production is not supported yet.

### Algorithm

The default implementation first checks `X ≈ Y`, which returns `true` if and
only if `X` and `Y` have the same base type and approximately the same values.
If that fails, the implementation checks the double inclusion `X ⊆ Y && Y ⊆ X`.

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
        result = isempty(Y)
    elseif isempty(Y)
        result = false
    else
        result = _isequivalent_inclusion(X, Y)
    end
    if W && !result
        throw(ArgumentError("witness production is not supported yet"))  # TODO implement witness
    end
    return _witness_result_empty(witness, result, X, Y)
end

function _isequivalent_inclusion(X::LazySet, Y::LazySet)
    return X ⊆ Y && Y ⊆ X
end

@validate_commutative function isequivalent(S::AbstractSingleton, Z::AbstractZonotope,
                                            witness::Val{W}=Val(false)) where {W}
    result = _isapprox(center(Z), center(S)) && all(isapproxzero, genmat(Z))
    if W && !result
        throw(ArgumentError("witness production is not supported yet"))  # TODO implement witness
    end
    return _witness_result_empty(witness, result, S, Z)
end

@validate_commutative function isequivalent(S::AbstractSingleton, H::AbstractHyperrectangle,
                                            witness::Val{W}=Val(false)) where {W}
    @assert dim(S) == dim(H) "incompatible dimensions"

    result = true
    @inbounds for i in 1:dim(S)
        if !(_isapprox(center(H, i), center(S, i)) && isapproxzero(radius_hyperrectangle(H, i)))
            result = false
            break
        end
    end
    if W && !result
        throw(ArgumentError("witness production is not supported yet"))  # TODO implement witness
    end
    return _witness_result_empty(witness, result, S, H)
end

@validate function isequivalent(S1::AbstractSingleton, S2::AbstractSingleton,
                                witness::Val{W}=Val(false)) where {W}
    result = _isapprox(center(S1), center(S2))
    if W && !result
        throw(ArgumentError("witness production is not supported yet"))  # TODO implement witness
    end
    return _witness_result_empty(witness, result, S1, S2)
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
