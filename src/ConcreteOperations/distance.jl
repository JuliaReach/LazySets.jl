@validate function distance(H1::AbstractHyperrectangle, H2::AbstractHyperrectangle;
                            p::Real=2)
    n = dim(H1)
    N = promote_type(eltype(H1), eltype(H2))
    if n == 1
        return _distance_1d(H1, H2, N)
    end
    d = Vector{N}(undef, n)
    @inbounds for i in 1:n
        # find relative position in dimension i
        # (if c1 == c2, the results are equivalent independent of the branch)
        if center(H1, i) >= center(H2, i)
            lhs = low(H1, i)
            rhs = high(H2, i)
        else
            lhs = low(H2, i)
            rhs = high(H1, i)
        end
        if _leq(lhs, rhs)
            d[i] = zero(N)
        else
            d[i] = rhs - lhs
        end
    end
    return norm(d, p)
end

# in 1D, all p-norms coincide
function _distance_1d(H1::AbstractHyperrectangle, H2::AbstractHyperrectangle, ::Type{N}) where {N}
    l1, h1 = extrema(H1, 1)
    l2, h2 = extrema(H2, 1)
    l = max(l1, l2)
    h = min(h1, h2)
    # the general case computes a `norm`, which always returns a floating-point
    # number; use `float` for the same result type (type stability)
    if _leq(l, h)
        return float(zero(N))
    end
    return float(N(l - h))
end

@validate_commutative function distance(S::AbstractSingleton, X::LazySet; p::Real=2)
    return distance(center(S), X; p=p)
end

@validate_commutative function distance(∅::EmptySet, X::LazySet; p::Real=2)
    return _distance_emptyset(∅, X; p=p)
end

@validate_commutative function distance(U::Universe, X::LazySet; p::Real=2)
    return _distance_universe(U, X; p=p)
end

# ============== #
# disambiguation #
# ============== #

@validate function distance(S1::AbstractSingleton, S2::AbstractSingleton; p::Real=2)
    return distance(center(S1), center(S2); p=p)
end

@validate_commutative function distance(S::AbstractSingleton, H::AbstractHyperrectangle;
                                        p::Real=2)
    return distance(center(S), H; p=p)
end

@validate_commutative function distance(U::Universe, S::AbstractSingleton; p::Real=2)
    return _distance_universe(U, S; p=p)
end

for T in [:AbstractHyperrectangle, :AbstractSingleton, :Universe]
    @eval @validate_commutative function distance(∅::EmptySet, X::($T); p::Real=2)
        return _distance_emptyset(∅, X; p=p)
    end
end
