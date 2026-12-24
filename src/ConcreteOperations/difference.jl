"""
# Extended help

    difference(X::AbstractHyperrectangle, Y::AbstractHyperrectangle)

### Output

A `UnionSetArray` consisting of a union of hyperrectangles describing the
difference, or an `EmptySet` if the difference is empty. Note that the union is
in general not convex.

### Algorithm

In one dimension, the (at most two) parts of `X` to the left and to the right of
`Y` are computed directly.

In higher dimensions, this implementation uses `IntervalArithmetic.setdiff` and
requires the package `IntervalBoxes`.
"""
@validate function difference(X::AbstractHyperrectangle, Y::AbstractHyperrectangle)
    if dim(X) == 1
        return _difference_1d(X, Y)
    end
    return _difference(X, Y)
end

function _difference_1d(X::AbstractHyperrectangle, Y::AbstractHyperrectangle)
    N = promote_type(eltype(X), eltype(Y))
    lx, hx = extrema(X, 1)
    ly, hy = extrema(Y, 1)
    pieces = Vector{Hyperrectangle{N,Vector{N},Vector{N}}}()
    if lx < ly
        # part to the left of `Y`
        push!(pieces, Hyperrectangle(; low=N[lx], high=N[min(hx, ly)]))
    end
    if hy < hx
        # part to the right of `Y`
        push!(pieces, Hyperrectangle(; low=N[max(lx, hy)], high=N[hx]))
    end
    if isempty(pieces)
        return EmptySet{N}(1)
    end
    return UnionSetArray(pieces)
end

# see ext/LazySetsIntervalBoxesExt.jl
function _difference(X, Y)
    mod = Base.get_extension(@__MODULE__, :LazySetsIntervalBoxesExt)
    require(mod, :IntervalBoxes; fun_name="difference")
    return error()
end

@validate function difference(X::Interval, H::HalfSpace)
    N = promote_type(eltype(X), eltype(H))
    if H.a[1] < zero(N)
        # half-space is a lower bound
        l = low(H, 1)
        if l > _max(X)
            # no effect
            return X
        elseif l <= _min(X)
            # empty difference
            return EmptySet{N}(1)
        else
            return Interval(_min(X), l)
        end
    else
        # half-space is an upper bound
        h = high(H, 1)
        if h < _min(X)
            # no effect
            return X
        elseif h >= _max(X)
            # empty difference
            return EmptySet{N}(1)
        else
            return Interval(h, _max(X))
        end
    end
end

@validate function difference(U::Universe, X::LazySet)
    return _difference_universe(U, X)
end

@validate function difference(X::LazySet, U::Universe)
    return _difference_universe2(X, U)
end

@validate function difference(∅::EmptySet, X::LazySet)
    return _difference_emptyset(∅, X)
end

@validate function difference(X::LazySet, ∅::EmptySet)
    return _difference_emptyset2(X, ∅)
end

"""
# Extended help

    difference(P::LazySet, Q::LazySet)

### Output

A `UnionSetArray` of polyhedral sets.

### Notes

This implementation requires that `P` and `Q` are polyhedral.

### Algorithm

This implementation successively carves out the constraints of `Q` from `P`.
Let ``R = P``. For each constraint ``H`` of `Q` (unless ``R ⊆ H``), we add
``R ∩ \\overline{H}`` to the result, where ``\\overline{H}`` is the (closed)
complement of ``H``, and then set ``R = R ∩ H``.
"""
@validate function difference(P::LazySet, Q::LazySet)
    if !ispolyhedral(P) || !ispolyhedral(Q)
        throw(ArgumentError("this implementation requires polyhedral sets"))
    end

    N = promote_type(eltype(P), eltype(Q))
    sets = Vector{LazySet{N}}()
    R = P
    for H in constraints_list(Q)
        if R ⊆ H
            # constraint is irrelevant
            continue
        end
        push!(sets, intersection(R, complement(H)))
        R = intersection(R, H)
    end
    return UnionSetArray(sets)
end

# ============== #
# disambiguation #
# ============== #

@validate function difference(∅::EmptySet, U::Universe)
    return _difference_emptyset(∅, U)
end

@validate function difference(U::Universe, ∅::EmptySet)
    N = promote_type(eltype(U), eltype(∅))
    return Universe{N}(dim(U))
end
