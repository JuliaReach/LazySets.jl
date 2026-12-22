# this operation is invalid, but it is a common error, so we give a detailed
# error message
function issubset(::AbstractVector, ::LazySet)
    return throw(ArgumentError("cannot make an inclusion check if the left-hand side " *
                               "is a vector; either wrap it as a set with one element, as in " *
                               "`Singleton(v) ⊆ X`, or check for set membership, as in `v ∈ X` " *
                               "(they behave equivalently although the implementations may differ)"))
end

"""
# Extended help

    issubset(X::LazySet, Y::LazySet, [witness]::Val=Val(false))

### Algorithm

The default implementation assumes that `Y` is polyhedral, i.e., that
`constraints_list(Y)` is available, and checks inclusion of `X` in every
constraint of `Y`.
"""
@validate function issubset(X::LazySet, Y::LazySet, witness::Val=Val(false))
    if ispolyhedral(Y)
        return _issubset_constraints_list(X, Y, witness)
    else
        throw(ArgumentError("an inclusion check for the given combination of " *
                            "set types is not available"))
    end
end

"""
# Extended help

    issubset(S::LazySet, H::AbstractHyperrectangle, [witness]::Val=Val(false))

### Algorithm

``S ⊆ H`` iff ``\\operatorname{ihull}(S) ⊆ H``, where  ``\\operatorname{ihull}``
is the interval-hull operator.
"""
@validate function issubset(S::LazySet, H::AbstractHyperrectangle, witness::Val=Val(false))
    return _issubset_in_hyperrectangle(S, H, witness)
end

function _issubset_in_hyperrectangle(S, H, witness::Val{W}) where {W}
    n = dim(S)
    N = promote_type(eltype(S), eltype(H))
    for i in 1:n
        lS, hS = extrema(S, i)
        lH, hH = extrema(H, i)
        if lS < lH || hS > hH
            if !W
                return false
            end
            # outside in negative (-1) or positive (1) direction
            w = σ(SingleEntryVector(i, n, lS < lH ? -one(N) : one(N)), S)
            return (false, w)
        end
    end
    return _witness_result_empty(witness, true, N)
end

"""
# Extended help

    issubset(H1::AbstractHyperrectangle, H2::AbstractHyperrectangle,
      [witness]::Val{W}=Val(false)) where {W}

### Algorithm

``H1 ⊆ H2`` iff ``c_1 + r_1 ≤ c_2 + r_2 ∧ c_1 - r_1 ≥ c_2 - r_2`` iff
``r_1 - r_2 ≤ c_1 - c_2 ≤ -(r_1 - r_2)``, where ``≤`` is taken component-wise.
"""
@validate function issubset(H1::AbstractHyperrectangle, H2::AbstractHyperrectangle,
                            witness::Val{W}=Val(false)) where {W}
    N = promote_type(eltype(H1), eltype(H2))
    @inbounds for i in 1:dim(H1)
        c_dist = center(H1, i) - center(H2, i)
        r_dist = radius_hyperrectangle(H1, i) - radius_hyperrectangle(H2, i)
        # check if c_dist is not in the interval [r_dist, -r_dist]
        if !_leq(r_dist, c_dist) || !_leq(c_dist, -r_dist)
            if W
                # compute a witness v
                v = copy(center(H1))
                if c_dist >= zero(N)
                    v[i] += radius_hyperrectangle(H1, i)
                else
                    v[i] -= radius_hyperrectangle(H1, i)
                end
                return (false, v)
            else
                return false
            end
        end
    end
    return _witness_result_empty(witness, true, N)
end

"""
# Extended help

    issubset(P::AbstractPolytope, S::LazySet, [witness]::Val=Val(false);
      [algorithm]=nothing)

### Input

- `algorithm` -- (optional, default: `nothing`) algorithm for the inclusion
                 check; available options are:

    * `"constraints"`, using the list of constraints of `S` (requires that `S`
      is polyhedral) and support-function evaluations of `P`

    * `"vertices"`, using the list of vertices of `P` and membership evaluations
      of `S`

    * `nothing`, which chooses `"constraints"` if `S` is polyhedral and
      `"vertices"` otherwise

### Notes

This implementation requires that `S` is convex.

### Algorithm

- `"vertices"`:
Since ``S`` is convex, ``P ⊆ S`` iff ``v ∈ S`` for all vertices ``v`` of ``P``.
"""
@validate function issubset(P::AbstractPolytope, S::LazySet, witness::Val=Val(false);
                            algorithm=nothing)
    if !isconvex(S)
        throw(ArgumentError("this implementation requires a convex set"))
    end

    if isnothing(algorithm)
        # TODO smarter evaluation which representation is better
        if ispolyhedral(S)
            algorithm = "constraints"
        else
            algorithm = "vertices"
        end
    end

    if algorithm == "constraints"
        return _issubset_constraints_list(P, S, witness)
    elseif algorithm == "vertices"
        return _issubset_vertices_list(P, S, witness)
    else
        throw(ArgumentError("algorithm $algorithm unknown"))
    end
end

# check whether P ⊆ S by testing whether each vertex of P belongs to S
function _issubset_vertices_list(P, S, witness)
    for v in vertices(P)
        if v ∉ S
            return _witness_result(witness, false, v)
        end
    end
    return _witness_result_empty(witness, true, P, S)
end

"""
# Extended help

    issubset(X::LazySet, P::AbstractPolyhedron, [witness]::Val=Val(false))

### Notes

Witness production is not supported if `X` is not convex (determined by
`isconvextype`).

### Algorithm

``X ⊆ P`` iff ``ρ(a, X) ≤ b`` for each constraint ``a⋅x ≤ b`` of ``P``.
If `X` is convex, this implementation evaluates the support function of ``X``
in each of these directions.
For witness production, it uses a support vector in the first direction where
the above check fails.
If `X` is not convex, this implementation checks whether the upper corner of the
box approximation of ``C X`` is below ``d``, where ``P = \\{x : C x ≤ d\\}``.

See [WetzlingerKBA23; Proposition 7](@citet).
"""
@validate function issubset(X::LazySet, P::AbstractPolyhedron, witness::Val=Val(false))
    if !isconvextype(typeof(X))
        return _issubset_in_polyhedron_high(X, P, witness)
    end
    return _issubset_constraints_list(X, P, witness)
end

# S ⊆ P where P = ⟨Cx ≤ d⟩  iff  y ≤ d where y is the upper corner of box(C*S).
# See [WetzlingerKBA23; Proposition 7](@citet).
function _issubset_in_polyhedron_high(S::LazySet, P::LazySet, witness::Val{W}=Val(false)) where {W}
    C, d = tosimplehrep(P)
    x = high(C * S)
    result = all(x .≤ d)

    if result
        return _witness_result_empty(witness, true, S, P)
    elseif !W
        return false
    end
    return throw(ArgumentError("witness production is not supported yet"))
end

@validate function issubset(Z::AbstractZonotope, P::AbstractPolyhedron, witness::Val=Val(false))
    return _issubset_zonotope_in_polyhedron(Z, P, witness)
end

# See [WetzlingerKBA23; Proposition 7](@citet).
function _issubset_zonotope_in_polyhedron(Z::AbstractZonotope, P::LazySet,
                                          witness::Val{W}=Val(false)) where {W}
    # corner case: no generator
    if ngens(Z) == 0
        c = center(Z)
        result = c ∈ P
        return _witness_result_empty(witness, result, Z, P, c)
    end

    C, d = tosimplehrep(P)
    c = center(Z)
    G = genmat(Z)
    A = sum(abs.(C * gj) for gj in eachcol(G))
    b = d - C * c
    result = all(_leq.(A, b))

    if result
        return _witness_result_empty(witness, true, Z, P)
    elseif !W
        return false
    end
    # fall back to default algorithm for witness production
    # TODO more efficient implementation
    return _issubset_constraints_list(Z, P, witness)
end

# for documentation see
# ⊆(X::LazySet, P::AbstractPolyhedron, witness::Val{W}=Val(false)) where {W}
function _issubset_constraints_list(S::LazySet, P::LazySet, witness::Val{W}=Val(false)) where {W}
    @assert ispolyhedral(P) "this inclusion check requires a polyhedral set " *
                            "on the right-hand side"

    @inbounds for H in constraints_list(P)
        if !_leq(ρ(H.a, S), H.b)
            return W ? (false, σ(H.a, S)) : false
        end
    end
    return _witness_result_empty(witness, true, S, P)
end

@validate function issubset(S1::AbstractSingleton, S2::AbstractSingleton, witness::Val=Val(false))
    s1 = center(S1)
    result = _isapprox(s1, center(S2))
    return _witness_result_empty(witness, result, S1, S2, s1)
end

@validate function issubset(S::AbstractSingleton, X::LazySet, witness::Val=Val(false))
    return _issubset_singleton(S, X, witness)
end

function _issubset_singleton(S, X, witness)
    s = center(S)
    result = s ∈ X
    return _witness_result_empty(witness, result, S, X, s)
end

@validate function issubset(B::Union{Ball2,Ballp}, S::AbstractSingleton,
                            witness::Val{W}=Val(false)) where {W}
    result = isapproxzero(B.radius) && _isapprox(B.center, center(S))
    if result
        return _witness_result_empty(witness, true, B, S)
    elseif !W
        return false
    end

    # compute a witness v
    if !_isapprox(B.center, center(S))
        v = B.center
    else
        v = copy(B.center)
        v[1] += B.radius
    end
    return (false, v)
end

"""
# Extended help

    issubset(L::LineSegment, S::LazySet, [witness]::Val=Val(false))

### Algorithm

Since ``S`` is convex, ``L ⊆ S`` iff ``p ∈ S`` and ``q ∈ S``, where ``p, q`` are
the end points of ``L``.
"""
@validate function issubset(L::LineSegment, S::LazySet, witness::Val=Val(false))
    if !isconvex(S)
        throw(ArgumentError("this implementation requires a convex set"))
    end

    return _issubset_line_segment(L, S, witness)
end

# requires convexity of S
function _issubset_line_segment(L, S, witness::Val{W}) where {W}
    p_in_S = L.p ∈ S
    result = p_in_S && L.q ∈ S
    if result
        return _witness_result_empty(witness, true, L, S)
    end
    return W ? (false, p_in_S ? L.q : L.p) : false
end

"""
# Extended help

    issubset(X::Interval, U::UnionSet, [witness]::Val=Val(false))

### Notes

This implementation requires that the sets in `U` are convex.
Since one-dimensional convex sets are intervals, it converts them to `Interval`s.

### Algorithm

Let ``U = Y ∪ Z `` where ``Y`` and ``Z`` are intervals and assume that the lower
bound of ``Y`` is to the left of ``Z``.
If the lower bound of ``X`` is to the left of ``Y``, we have a counterexample.
Otherwise we compute the set difference ``D = X \\ Y`` and check whether
``D ⊆ Z`` holds.
"""
@validate function issubset(X::Interval, U::UnionSet, witness::Val=Val(false))
    if !isconvex(first(U)) || !isconvex(second(U))
        throw(ArgumentError("this implementation requires a union of convex sets"))
    end

    return _issubset_interval(X, convert(Interval, first(U)),
                              convert(Interval, second(U)), witness)
end

@validate function issubset(X::Interval, U::UnionSet{N,<:Interval,<:Interval},
                            witness::Val=Val(false)) where {N}
    return _issubset_interval(X, first(U), second(U), witness)
end

function _issubset_interval(X::Interval{N}, Y::Interval, Z::Interval,
                            witness::Val{W}) where {N,W}
    if _min(Y) > _min(Z)
        Y, Z = Z, Y
    end
    # a is on the left of b
    if _min(X) < _min(Y)
        return W ? (false, low(X)) : false
    end
    D = difference(X, Y)
    if D ⊆ Z
        return _witness_result_empty(witness, true, N)
    elseif !W
        return false
    end

    # compute witness
    @assert D isa Interval "at this point the difference must be of type Interval"
    # `_min(D)` is contained in `Y`; take a point to the right of it but outside `Z`
    w = _min(Z) > _min(D) ? [(_min(D) + min(_min(Z), _max(D))) / 2] : high(D)
    return (false, w)
end

@validate function issubset(X::Interval, U::UnionSetArray, witness::Val=Val(false))
    V = _get_interval_array_copy(U)
    if V isa Universe
        return _witness_result_empty(witness, true, X, U)
    end
    return _issubset_interval!(X, V, witness)
end

function _get_interval_array_copy(U::UnionSetArray{N}) where {N}
    out = Vector{LazySet{N}}(undef, length(array(U)))
    for (i, Xi) in enumerate(array(U))
        Yi = _to_unbounded_interval(Xi)
        if Yi isa Universe
            return Yi
        end
        out[i] = Yi
    end
    return out
end

_to_unbounded_interval(X::Interval) = X
_to_unbounded_interval(H::HalfSpace) = H
_to_unbounded_interval(U::Universe) = U

function _to_unbounded_interval(X::LazySet{N}) where {N}
    if !isconvex(X)
        throw(ArgumentError("this implementation requires a convex set"))
    end

    l, h = extrema(X, 1)
    if isinf(l)
        if isinf(h)
            return Universe{N}(1)
        else
            return HalfSpace([one(N)], h)
        end
    elseif isinf(h)
        return HalfSpace([-one(N)], -l)
    else
        return Interval(l, h)
    end
end

function _get_interval_array_copy(U::UnionSetArray{N,<:AbstractHyperrectangle}) where {N}
    return [convert(Interval, X) for X in U]
end

function _get_interval_array_copy(U::UnionSetArray{N,<:Interval}) where {N}
    return copy(array(U))
end

function _issubset_interval!(X::Interval{N}, intervals, witness::Val{W}) where {N,W}
    # sort intervals by lower bound
    sort!(intervals; lt=(x, y) -> low(x, 1) <= low(y, 1))

    # subtract intervals from x
    for Y in intervals
        if low(Y, 1) > low(X, 1)
            # lowest point of X is not contained in the remaining sets but may be
            # contained in a previous set; witness is a point in the middle
            return W ? (false, [(low(X, 1) + min(low(Y, 1), high(X, 1))) / 2]) : false
        end
        X = difference(X, Y)
        if isempty(X)
            return _witness_result_empty(witness, true, N)
        end
    end

    return W ? (false, center(X)) : false
end

"""
# Extended help

    issubset(X::LazySet, U::UnionSetArray, [witness]::Val=Val(false);
      [filter_redundant_sets]::Bool=true)

### Input

- `filter_redundant_sets` -- (optional, default: `true`) ignore sets in `U` that
               do not intersect with `X`

### Algorithm

This implementation is general and successively removes parts from `X` that are
covered by the sets in the union ``U`` using the `difference` function. For the
resulting subsets, this implementation relies on the methods `isdisjoint`, `⊆`,
`intersection`, and `difference`.

As a preprocessing, this implementation checks if `X` is contained in any of the
sets in `U`.

The `filter_redundant_sets` option controls whether sets in `U` that do not
intersect with `X` should be ignored.
"""
@validate function issubset(X::LazySet, U::UnionSetArray, witness::Val=Val(false);
                            filter_redundant_sets::Bool=true)
    return _issubset_unionsetarray(X, U, witness;
                                   filter_redundant_sets=filter_redundant_sets)
end

function _issubset_unionsetarray(X, U, witness::Val{W}=Val(false);
                                 filter_redundant_sets::Bool=true) where {W}
    # heuristics (necessary check): is X contained in any set in U?
    for rhs in U
        if X ⊆ rhs
            return _witness_result_empty(witness, true, X, U)
        end
    end

    if filter_redundant_sets
        # filter out those sets in U that do not intersect with X
        sets = Vector{eltype(array(U))}()
        for rhs in U
            if !isdisjoint(X, rhs)
                push!(sets, rhs)
            end
        end
    else
        sets = array(U)
    end

    # queue contains pairs `(S, I)` where `S` is a set and `I` is a list of
    # indices from `sets` that have been checked; `I` is needed for termination
    # because when computing the difference `P \ Q`, the result still intersects
    # with `Q` because sets in this library are closed
    queue = _inclusion_in_union_container(X, U)
    push!(queue, (X, Int[]))
    while !isempty(queue)
        Y, indices = pop!(queue)
        # first check if Y is fully contained to avoid splitting/recursion
        # keep track of the first set that intersects with Y
        idx = 0
        contained = false
        for (i, rhs) in enumerate(sets)
            if i ∈ indices
                continue
            elseif Y ⊆ rhs
                contained = true
                break
            elseif idx == 0 && !isdisjoint(Y, rhs)
                # termination issues if the intersection is flat
                # (due to remembering the indices, it does terminate, though)
                cap = intersection(Y, rhs)
                if !isempty(cap) && !_isflat_sufficient(cap)
                    idx = i
                end
            end
        end
        if contained
            continue
        end
        if idx == 0
            # Y does not intersect with `sets`, except at shared facets
            if W
                # w = an_element(Y)  # does not work because w may be on shared facet
                # TODO witness type cannot be inferred because the queue has abstract set types
                w = _an_element_interior(Y)
                return (false, w)
            else
                return false
            end
        end
        # split wrt. the i-th set
        rhs = sets[idx]
        indices_new = copy(indices)
        push!(indices_new, idx)
        for Z in array(difference(Y, rhs))
            push!(queue, (Z, indices_new))
        end
    end
    return _witness_result_empty(witness, true, X, U)
end

# general container
function _inclusion_in_union_container(X::LazySet{N}, U::UnionSetArray) where {N}
    return Tuple{<:LazySet{N},Vector{Int}}[]
end

# hyperrectangle container
function _inclusion_in_union_container(H::AbstractHyperrectangle,
                                       U::UnionSetArray{N,<:AbstractHyperrectangle}) where {N}
    return Tuple{<:AbstractHyperrectangle{N},Vector{Int}}[]
end

# generally hard to determine
function _isflat_sufficient(X::LazySet)
    return false
end

function _isflat_sufficient(H::AbstractHyperrectangle)
    return isflat(H)
end

@validate function issubset(∅::EmptySet, X::LazySet, witness::Val=Val(false))
    return _issubset_emptyset(∅, X, witness)
end

"""
# Extended help

    issubset(X::LazySet, ∅::EmptySet, [witness]::Val=Val(false))

### Algorithm

We rely on `isempty(X)` for the emptiness check and on `an_element(X)` for
witness production.
"""
@validate function issubset(X::LazySet, ∅::EmptySet, witness::Val=Val(false))
    return _issubset_emptyset2(X, ∅, witness)
end

@validate function issubset(U::UnionSet, X::LazySet, witness::Val=Val(false))
    return _issubset_union_in_set(U, X, witness)
end

@validate function issubset(U::UnionSetArray, X::LazySet, witness::Val=Val(false))
    return _issubset_union_in_set(U, X, witness)
end

# check for each set in `sets` that they are included in X
function _issubset_union_in_set(cup::Union{UnionSet,UnionSetArray}, X::LazySet{N},
                                witness::Val{W}=Val(false)) where {N,W}
    result = true
    v = N[]
    for Y in cup
        if W
            result, v = ⊆(Y, X, witness)
        else
            result = ⊆(Y, X, witness)
        end
        if !result
            break
        end
    end
    return _witness_result(witness, result, v)
end

"""
# Extended help

    issubset(U::Universe, X::LazySet, [witness]::Val=Val(false))

### Algorithm

We fall back to `isuniversal(X)`.
"""
@validate function issubset(U::Universe, X::LazySet, witness::Val=Val(false))
    return _issubset_universe(U, X, witness)
end

@validate function issubset(X::LazySet, U::Universe, witness::Val=Val(false))
    return _issubset_universe2(X, U, witness)
end

"""
# Extended help

    issubset(X::LazySet, C::Complement, [witness]::Val=Val(false))

### Algorithm

We fall back to `isdisjoint(X, C.X)`, which can be justified as follows.

```math
    X ⊆ Y^C ⟺ X ∩ Y = ∅
```
"""
@validate function issubset(X::LazySet, C::Complement, witness::Val=Val(false))
    return isdisjoint(X, C.X, witness)
end

"""
# Extended help

    issubset(X::CartesianProduct, Y::CartesianProduct, [witness]::Val{W}=Val(false);
      check_block_equality::Bool=true) where {W}

### Input

- `check_block_equality` -- (optional, default: `true`) flag for checking that
                            the block structure of the two sets is identical

### Notes

This algorithm requires that the two Cartesian products share the same block
structure.
If `check_block_equality` is activated, we check this property and, if it does
not hold, we use a fallback implementation based on conversion to constraint
representation (assuming that the sets are polyhedral).

### Algorithm

We check inclusion for each block of the Cartesian products.

For witness production, we obtain a witness in one of the blocks.
We then construct a high-dimensional witness by obtaining any point in the other
blocks (using `an_element`) and concatenating these (lower-dimensional) points.
"""
@validate function issubset(X::CartesianProduct, Y::CartesianProduct, witness::Val{W}=Val(false);
                            check_block_equality::Bool=true) where {W}
    n1 = dim(first(X))
    n2 = dim(second(X))
    if check_block_equality && (n1 != dim(first(Y)) || n2 != dim(second(Y)))
        return _issubset_constraints_list(X, Y, witness)
    end

    # check first block
    result = ⊆(first(X), first(Y), witness)
    if !W && !result
        return false
    elseif W && !result[1]
        # construct a witness
        w = vcat(result[2], an_element(second(X)))
        return (false, w)
    end

    # check second block
    result = ⊆(second(X), second(Y), witness)
    if !W && !result
        return false
    elseif W && !result[1]
        # construct a witness
        w = vcat(an_element(first(X)), result[2])
        return (false, w)
    end
    return _witness_result_empty(witness, true, X, Y)
end

"""
# Extended help

    issubset(X::CartesianProductArray, Y::CartesianProductArray, [witness]::Val{W}=Val(false);
      check_block_equality::Bool=true) where {W}

### Input

- `check_block_equality` -- (optional, default: `true`) flag for checking that
                             the block structure of the two sets is identical

### Notes

This algorithm requires that the two Cartesian products share the same block
structure.
If `check_block_equality` is activated, we check this property and, if it does
not hold, we use a fallback implementation based on conversion to constraint
representation (assuming that the sets are polyhedral).

### Algorithm

We check inclusion for each block of the Cartesian products.

For witness production, we obtain a witness in one of the blocks.
We then construct a high-dimensional witness by obtaining any point in the other
blocks (using `an_element`) and concatenating these (lower-dimensional) points.
"""
@validate function issubset(X::CartesianProductArray, Y::CartesianProductArray,
                            witness::Val{W}=Val(false); check_block_equality::Bool=true) where {W}
    aX = array(X)
    aY = array(Y)
    if check_block_equality && !same_block_structure(aX, aY)
        # TODO not type-stable: witness type may not be `Vector{N}` as below (e.g., `SparseVector`)
        return _issubset_constraints_list(X, Y, witness)
    end

    N = promote_type(eltype(X), eltype(Y))
    for i in eachindex(aX)
        result = ⊆(aX[i], aY[i], witness)
        if !W && !result
            return false
        elseif W && !result[1]
            # construct a witness
            w = Vector{N}(undef, dim(X))
            k = 1
            for j in eachindex(aX)
                Xj = aX[j]
                l = k + dim(Xj)
                w[k:(l - 1)] = j == i ? result[2] : an_element(Xj)
                k = l
            end
            return (false, w)
        end
    end
    return _witness_result_empty(witness, true, N)
end

"""
# Extended help

    issubset(Z::AbstractZonotope, H::AbstractHyperrectangle,
             [witness]::Val{W}=Val(false)) where {W}

### Algorithm

The algorithm is based on [MitchellBB19; Lemma 3.1](@citet).
"""
@validate function issubset(Z::AbstractZonotope, H::AbstractHyperrectangle,
                            witness::Val{W}=Val(false)) where {W}
    # TODO is this implementation really more efficient than `_issubset_in_hyperrectangle`?
    #      if yes, part of the code could still be shared
    c = center(Z)
    G = genmat(Z)
    n, m = size(G)
    N = promote_type(eltype(Z), eltype(H))
    @inbounds for i in 1:n
        aux = zero(N)
        for j in 1:m
            aux += abs(G[i, j])
        end
        ubound = c[i] + aux
        lbound = c[i] - aux
        if !_leq(ubound, high(H, i))
            if W
                # outside in positive direction
                w = σ(SingleEntryVector(i, n, one(N)), Z)
                return (false, w)
            end
            return false
        elseif !_geq(lbound, low(H, i))
            if W
                # outside in negative direction
                w = σ(SingleEntryVector(i, n, -one(N)), Z)
                return (false, w)
            end
            return false
        end
    end
    return _witness_result_empty(witness, true, Z, H)
end

for T in (AbstractZonotope, LineSegment)
    @eval @validate function issubset(Z::$(T), C::CartesianProduct{N,<:LazySet,<:Universe},
                                      witness::Val=Val(false)) where {N}
        X = first(C)
        return _issubset_cp_universe(Z, X, 1:dim(X), witness)
    end

    @eval @validate function issubset(Z::$(T), C::CartesianProduct{N,<:Universe,<:LazySet},
                                      witness::Val=Val(false)) where {N}
        Y = second(C)
        return _issubset_cp_universe(Z, Y, (dim(first(C)) + 1):dim(C), witness)
    end

    # disambiguation
    @eval @validate function issubset(X::$(T), Y::CartesianProduct{N,<:Universe,<:Universe},
                                      witness::Val=Val(false)) where {N}
        return _witness_result_empty(witness, true, X, Y)
    end
end

# `Y` is the non-universal block of a Cartesian product, which covers the dimensions `block`
function _issubset_cp_universe(X::LazySet, Y::LazySet, block,
                               witness::Val{W}=Val(false)) where {W}
    Xp = project(X, block)
    if !W
        return ⊆(Xp, Y)
    end
    res, w = ⊆(Xp, Y, witness)
    if res
        return (res, w)
    end
    # lift the witness `w ∈ Xp ∖ Y` to a point in `X`
    return (false, _lift_projection(X, block, w))
end

# ============== #
# disambiguation #
# ============== #

@validate function issubset(P::AbstractPolytope, H::AbstractHyperrectangle, witness::Val=Val(false))
    return _issubset_in_hyperrectangle(P, H, witness)
end

for T in (:AbstractPolytope, :AbstractHyperrectangle, :LineSegment)
    @eval @validate function issubset(X::($T), P::AbstractPolyhedron, witness::Val=Val(false))
        return _issubset_constraints_list(X, P, witness)
    end
end

for T in (AbstractHyperrectangle, AbstractPolyhedron, UnionSetArray, Complement,
          CartesianProduct{N,<:LazySet,<:Universe} where {N},
          CartesianProduct{N,<:Universe,<:LazySet} where {N},
          CartesianProduct{N,<:Universe,<:Universe} where {N})
    @eval @validate function issubset(X::AbstractSingleton, Y::$(T), witness::Val=Val(false))
        return _issubset_singleton(X, Y, witness)
    end
end

@validate function issubset(L::LineSegment, H::AbstractHyperrectangle, witness::Val=Val(false))
    return _issubset_line_segment(L, H, witness)
end

@validate function issubset(X::Interval, U::UnionSetArray{N,<:AbstractHyperrectangle},
                            witness::Val=Val(false)) where {N}
    V = _get_interval_array_copy(U)
    return _issubset_interval!(X, V, witness)
end

@validate function issubset(X::LineSegment, U::UnionSetArray, witness::Val=Val(false);
                            filter_redundant_sets::Bool=true)
    return _issubset_unionsetarray(X, U, witness; filter_redundant_sets=filter_redundant_sets)
end

# `algorithm` is accepted for disambiguation of keyword calls but ignored
@validate function issubset(X::AbstractPolytope, U::UnionSetArray, witness::Val=Val(false);
                            algorithm=nothing, filter_redundant_sets::Bool=true)
    return _issubset_unionsetarray(X, U, witness; filter_redundant_sets=filter_redundant_sets)
end

for T in (:AbstractPolyhedron, :AbstractHyperrectangle, :Complement, :UnionSet, :UnionSetArray)
    @eval @validate function issubset(∅::EmptySet, X::($T), witness::Val=Val(false))
        return _issubset_emptyset(∅, X, witness)
    end
end

for T in (:AbstractPolytope, :UnionSet, :UnionSetArray, :AbstractSingleton, :LineSegment)
    @eval @validate function issubset(X::($T), ∅::EmptySet, witness::Val=Val(false))
        return _issubset_emptyset2(X, ∅, witness)
    end
end

for TU in (:UnionSet, :UnionSetArray)
    for T in (:AbstractHyperrectangle, :AbstractPolyhedron, :UnionSet, :UnionSetArray)
        @eval @validate function issubset(U::($TU), X::($T), witness::Val=Val(false))
            return _issubset_union_in_set(U, X, witness)
        end
    end
end

for T in (:AbstractPolyhedron, :AbstractPolytope, :AbstractHyperrectangle,
          :AbstractSingleton, :EmptySet, :UnionSetArray, :Complement)
    @eval @validate function issubset(U::Universe, X::($T), witness::Val=Val(false))
        return _issubset_universe(U, X, witness)
    end
end

for T in (:AbstractPolytope, :AbstractZonotope, :AbstractHyperrectangle,
          :AbstractSingleton, :LineSegment, :EmptySet, :UnionSet, :UnionSetArray)
    @eval @validate function issubset(X::($T), U::Universe, witness::Val=Val(false))
        return _issubset_universe2(X, U, witness)
    end
end

for T in (:AbstractPolytope, :LineSegment, :UnionSet, :UnionSetArray)
    @eval @validate function issubset(X::($T), C::Complement, witness::Val=Val(false))
        return isdisjoint(X, C.X, witness)
    end
end
