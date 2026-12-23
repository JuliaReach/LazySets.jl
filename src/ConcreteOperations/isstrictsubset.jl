"""
# Extended help

    ⊂(X::LazySet, Y::LazySet, [witness]::Val{W}=Val(false)) where {W}

### Algorithm

The default implementation first checks inclusion of `X` in `Y` and then checks
noninclusion of `Y` in `X`.
"""
@validate function ⊂(X::LazySet, Y::LazySet, witness::Val{W}=Val(false)) where {W}
    if W
        N = promote_type(eltype(X), eltype(Y))
        res, w = ⊆(X, Y, witness)
        if res
            res, w = ⊆(Y, X, witness)
            if res
                return (false, N[])
            else
                return (true, w)
            end
        else
            return (false, w)
        end
    end
    return (X ⊆ Y) && !(Y ⊆ X)
end

@validate function ⊂(∅::EmptySet, X::LazySet, witness::Val=Val(false))
    return _isstrictsubset_emptyset(∅, X, witness)
end

@validate function ⊂(X::LazySet, ∅::EmptySet, witness::Val=Val(false))
    return _isstrictsubset_emptyset2(X, ∅, witness)
end

@validate function ⊂(U::Universe, X::LazySet, witness::Val=Val(false))
    return _isstrictsubset_universe(U, X, witness)
end

@validate function ⊂(X::LazySet, U::Universe, witness::Val=Val(false))
    return _isstrictsubset_universe2(X, U, witness)
end

# ============== #
# disambiguation #
# ============== #

@validate function ⊂(∅::EmptySet, U::Universe, witness::Val=Val(false))
    return _isstrictsubset_emptyset(∅, U, witness)
end

@validate function ⊂(U::Universe, ∅::EmptySet, witness::Val=Val(false))
    return _isstrictsubset_emptyset2(U, ∅, witness)
end
