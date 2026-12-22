"""
# Extended help

    isdisjoint(X::LazySet, Y::LazySet, [witness]::Val=Val(false))

### Algorithm

This is a fallback implementation. It first tries to find a separating hyperplane
along the direction between an element of `X` and an element of `Y`, which is a
sufficient check for disjointness. If that fails, it computes the concrete
`intersection` of the given sets and checks it for emptiness.

A witness is constructed using the `an_element` implementation of the result.
"""
@validate function isdisjoint(X::LazySet, Y::LazySet, witness::Val=Val(false))
    if _isdisjoint_convex_sufficient(X, Y)
        return _witness_result_empty(witness, true, X, Y)
    end
    return _isdisjoint_general(X, Y, witness)
end

function _isdisjoint_general(X::LazySet, Y::LazySet, witness::Val{W}=Val(false)) where {W}
    cap = intersection(X, Y)
    empty_intersection = isempty(cap)
    if empty_intersection
        return _witness_result_empty(witness, true, X, Y)
    end
    return W ? (false, an_element(cap)) : false
end

# quick sufficient check that tries to find a separating hyperplane
# the result `true` is also sufficient for non-convex sets
function _isdisjoint_convex_sufficient(X::LazySet, Y::LazySet)
    x = an_element(X)
    y = an_element(Y)
    d = x - y
    return ρ(d, Y) < -ρ(-d, X)
end

"""
# Extended help

    isdisjoint(H1::AbstractHyperrectangle, H2::AbstractHyperrectangle,
               [witness]::Val{W}=Val(false)) where {W}

### Algorithm

``H1 ∩ H2 ≠ ∅`` iff ``|c_2 - c_1| ≤ r_1 + r_2``, where ``≤`` is taken
component-wise.

A witness is computed by starting in one center and moving toward the other
center for as long as the minimum of the radius and the center distance.
In other words, the witness is the point in `H1` that is closest to the center
of `H2`.
"""
@validate function isdisjoint(H1::AbstractHyperrectangle, H2::AbstractHyperrectangle,
                              witness::Val{W}=Val(false)) where {W}
    empty_intersection = false
    center_diff = center(H2) - center(H1)
    @inbounds for i in eachindex(center_diff)
        if abs(center_diff[i]) >
           radius_hyperrectangle(H1, i) + radius_hyperrectangle(H2, i)
            empty_intersection = true
            break
        end
    end

    if empty_intersection
        return _witness_result_empty(witness, true, H1, H2)
    elseif !W
        return false
    end

    # compute a witness 'v' in the intersection
    v = copy(center(H1))
    c2 = center(H2)
    @inbounds for i in eachindex(center_diff)
        if v[i] <= c2[i]
            # second center is right of first center
            v[i] += min(radius_hyperrectangle(H1, i), center_diff[i])
        else
            # second center is left of first center
            v[i] -= min(radius_hyperrectangle(H1, i), -center_diff[i])
        end
    end
    return (false, v)
end

@validate function isdisjoint(S1::AbstractSingleton, S2::AbstractSingleton,
                              witness::Val=Val(false))
    s1 = center(S1)
    empty_intersection = !_isapprox(s1, center(S2))
    return _witness_result_empty(witness, empty_intersection, S1, S2, s1)
end

# common code for singletons
function _isdisjoint_singleton(S::AbstractSingleton, X::LazySet,
                               witness::Val=Val(false))
    s = center(S)
    empty_intersection = s ∉ X
    return _witness_result_empty(witness, empty_intersection, S, X, s)
end

"""
# Extended help

    isdisjoint(X::LazySet, S::AbstractSingleton, [witness]::Val=Val(false))

### Algorithm

Let ``S = \\{s\\}``. Then ``S ∩ X = ∅`` iff ``s ∉ X``.
"""
@validate_commutative function isdisjoint(X::LazySet, S::AbstractSingleton,
                                          witness::Val=Val(false))
    return _isdisjoint_singleton(S, X, witness)
end

"""
# Extended help

    isdisjoint(Z::AbstractZonotope, H::Hyperplane, [witness]::Val=Val(false))

### Algorithm

``Z ∩ H = ∅`` iff ``(b - a⋅c) ∉ \\left[ ± ∑_{i=1}^p |a⋅g_i| \\right]``,
where ``a``, ``b`` are the hyperplane coefficients, ``c`` is the zonotope's
center, and ``g_i`` are the zonotope's generators.

For witness production we fall back to a less efficient implementation for
general sets as the first argument.
"""
@validate_commutative function isdisjoint(Z::AbstractZonotope, H::Hyperplane,
                                          witness::Val=Val(false))
    return _isdisjoint_zonotope_hyperplane(Z, H, witness)
end

@validate_commutative function isdisjoint(Z::AbstractZonotope, H::Line2D,
                                          witness::Val=Val(false))
    return _isdisjoint_zonotope_hyperplane(Z, H, witness)
end

function _isdisjoint_zonotope_hyperplane(Z::AbstractZonotope,
                                         H::Union{Hyperplane,Line2D},
                                         witness::Val{W}=Val(false)) where {W}
    if W
        return _isdisjoint_hyperplane(H, Z, witness)
    end

    c, G = center(Z), genmat(Z)
    v = H.b - dot(H.a, c)

    p = size(G, 2)
    p == 0 && return !isapproxzero(v)
    asum = abs_sum(H.a, G)
    return !_geq(v, -asum) || !_leq(v, asum)
end

"""
# Extended help

    isdisjoint(Z1::AbstractZonotope, Z2::AbstractZonotope,
               [witness]::Val{W}=Val(false); [solver]=nothing) where {W}

### Input

- `solver`  -- (optional, default: `nothing`) the backend used to solve the
               linear program

### Algorithm

The algorithm is taken from [GuibasNZ03](@citet).

``Z1 ∩ Z2 = ∅`` iff ``c_1 - c_2 ∉ Z(0, [g_1, g_2])``, where ``c_i`` and ``g_i``
are the center and generators of zonotope `Zi` and ``Z(c, g)`` represents the
zonotope with center ``c`` and generators ``g``.
"""
@validate function isdisjoint(Z1::AbstractZonotope, Z2::AbstractZonotope,
                              witness::Val{W}=Val(false); solver=nothing) where {W}
    if _isdisjoint_convex_sufficient(Z1, Z2)
        return _witness_result_empty(witness, true, Z1, Z2)
    end

    N = promote_type(eltype(Z1), eltype(Z2))
    G = hcat(genmat(Z1), genmat(Z2))
    Z = Zonotope(zeros(N, dim(Z1)), G)
    c1 = center(Z1)
    c2 = center(Z2)
    res_in, lp = _in_AbstractZonotope_LP(c1 - c2, Z; solver=solver)
    result = !res_in
    if result
        return _witness_result_empty(witness, true, N)
    elseif W
        p1 = ngens(Z1)
        p2 = ngens(Z2)
        # optimization: iterate over the smaller number of generators
        if p1 < p2
            # reconstruct path from c2 to c1 backward using only the generators from Z1
            w = copy(c1)
            @inbounds for j in 1:p1
                w .-= lp.sol[j] * view(G, :, j)
            end
        elseif p1 == 0
            # no generators, i.e., zonotopes are identical points; `lp === nothing`
            @assert isnothing(lp) "expected skipped LP"
            w = c1
        else
            # reconstruct path from c2 to c1 using only the generators from Z2
            w = copy(c2)
            @inbounds for j in (p1 + 1):length(lp.sol)
                w .+= lp.sol[j] * view(G, :, j)
            end
        end
        return (false, w)
    else
        return false
    end
end

function _isdisjoint_hyperplane(hp::Union{Hyperplane,Line2D}, X::LazySet,
                                witness::Val{W}=Val(false)) where {W}
    if !isconvex(X)
        throw(ArgumentError("this implementation requires a convex set"))
    end

    normal_hp = hp.a
    sv_left = σ(-normal_hp, X)
    if -dot(sv_left, -normal_hp) <= hp.b
        sv_right = σ(normal_hp, X)
        empty_intersection = (hp.b > dot(sv_right, normal_hp))
    else
        empty_intersection = true
    end
    if !W || empty_intersection
        return _witness_result_empty(witness, empty_intersection, hp, X)
    end
    # compute witness
    point_hp = an_element(hp)
    point_line = sv_left
    @assert @isdefined sv_right
    dir_line = sv_right - sv_left
    d = dot((point_hp - point_line), normal_hp) /
        dot(dir_line, normal_hp)
    v = d * dir_line + point_line
    return (false, v)
end

"""
# Extended help

    isdisjoint(X::LazySet, hp::Hyperplane, [witness]::Val=Val(false))

### Notes

This implementation assumes that the set `X` is convex.

### Algorithm

A convex set intersects with a hyperplane iff the support function in the
negative resp. positive direction of the hyperplane's normal vector ``a`` is to
the left resp. right of the hyperplane's constraint ``b``:

```math
-ρ(-a, X) ≤ b ≤ ρ(a, X)
```

For witness generation, we compute a line connecting the support vectors to the
left and right, and then take the intersection of the line with the hyperplane.
We follow
[this algorithm](https://en.wikipedia.org/wiki/Line%E2%80%93plane_intersection#Algebraic_form)
for the line-hyperplane intersection.
"""
@validate_commutative function isdisjoint(X::LazySet, hp::Hyperplane, witness::Val=Val(false))
    return _isdisjoint_hyperplane(hp, X, witness)
end

@validate_commutative function isdisjoint(X::LazySet, L::Line2D, witness::Val=Val(false))
    return _isdisjoint_hyperplane(L, X, witness)
end

function _isdisjoint_halfspace(hs::HalfSpace, X::LazySet, witness::Val{W}=Val(false)) where {W}
    if !W
        return !_leq(-ρ(-hs.a, X), hs.b)
    end

    # for witness production, we compute the support vector instead
    svec = σ(-hs.a, X)
    empty_intersection = svec ∉ hs
    return _witness_result_empty(witness, empty_intersection, hs, X, svec)
end

"""
# Extended help

    isdisjoint(X::LazySet, hs::HalfSpace, [witness]::Val=Val(false))

### Algorithm

A set intersects with a half-space iff the support function in the negative
direction of the half-space's normal vector ``a`` is less than the constraint
``b`` of the half-space: ``-ρ(-a, X) ≤ b``.

For compact set `X`, we equivalently have that the support vector in the
negative direction ``-a`` is contained in the half-space: ``σ(-a) ∈ hs``.
The support vector is thus also a witness if the sets are not disjoint.
"""
@validate_commutative function isdisjoint(X::LazySet, hs::HalfSpace, witness::Val=Val(false))
    return _isdisjoint_halfspace(hs, X, witness)
end

"""
# Extended help

    isdisjoint(P::AbstractPolyhedron, X::LazySet, [witness]::Val=Val(false);
               [solver]=nothing, [algorithm]="exact")

### Input

- `solver`    -- (optional, default: `nothing`) the backend used to solve the
                 linear program
- `algorithm` -- (optional, default: `"exact"`) algorithm keyword, one of:
                 * `"exact"` (exact, uses a feasibility LP)
                 * `"sufficient"` (sufficient, uses half-space checks)

### Notes

For `algorithm == "exact"`, we assume that `constraints_list(X)` is defined.
For `algorithm == "sufficient"`, witness production is not supported.

For `solver == nothing`, we fall back to `default_lp_solver(N)`.

For some combinations of set types, a more specific method takes precedence, which
may not support these keyword arguments.

### Algorithm

For `algorithm == "exact"`, see [`isempty`](@ref isempty(::LazySet, ::Val=Val(false))).

For `algorithm == "sufficient"`, we rely on the intersection check between the
set `X` and each constraint in `P`.
This requires one support-function evaluation of `X` for each constraint of `P`.
With this algorithm, the method may return `false` even in the case where the
intersection is empty. On the other hand, if the algorithm returns `true`, then
it is guaranteed that the intersection is empty.
"""
@validate_commutative function isdisjoint(P::AbstractPolyhedron, X::LazySet,
                                          witness::Val=Val(false); solver=nothing,
                                          algorithm="exact")
    return _isdisjoint_polyhedron(P, X, witness; solver=solver,
                                  algorithm=algorithm)
end

function _isdisjoint_polyhedron(P::AbstractPolyhedron, X::LazySet,
                                witness::Val{W}=Val(false); solver=nothing,
                                algorithm="exact") where {W}
    N = promote_type(eltype(P), eltype(X))
    if algorithm == "sufficient"
        # sufficient check for empty intersection using half-space checks
        for Hi in constraints_list(P)
            if isdisjoint(X, Hi)
                return _witness_result_empty(witness, true, N)
            end
        end
        if W
            throw(ArgumentError("witness production is not supported yet"))
        end
        return false
    elseif algorithm == "exact"
        # exact check for empty intersection using a feasibility LP
        if !ispolyhedral(X)
            throw(ArgumentError("this algorithm requires a polyhedral input"))
        end
        clist_P = _normal_Vector(P) # TODO
        clist_X = _normal_Vector(X) # TODO
        if isnothing(solver)
            solver = default_lp_solver(N)
        end
        return _isinfeasible([clist_P; clist_X], witness; solver=solver)
    else
        throw(ArgumentError("algorithm $algorithm unknown"))
    end
end

@validate function isdisjoint(U1::UnionSet, U2::UnionSet, witness::Val=Val(false))
    return _isdisjoint_union(U1, U2, witness)
end

@validate_commutative function isdisjoint(U::UnionSet, X::LazySet, witness::Val=Val(false))
    return _isdisjoint_union(U, X, witness)
end

@validate function isdisjoint(U1::UnionSetArray, U2::UnionSetArray, witness::Val=Val(false))
    return _isdisjoint_union(U1, U2, witness)
end

@validate_commutative function isdisjoint(U::UnionSetArray, X::LazySet, witness::Val=Val(false))
    return _isdisjoint_union(U, X, witness)
end

function _isdisjoint_union(cup::Union{UnionSet,UnionSetArray}, X::LazySet,
                           witness::Val{W}=Val(false)) where {W}
    for Y in cup
        if W
            result, w = isdisjoint(Y, X, witness)
        else
            result = isdisjoint(Y, X, witness)
        end
        if !result
            if W
                @assert @isdefined w
                return (false, w)
            else
                return false
            end
        end
    end
    N = promote_type(eltype(cup), eltype(X))
    return _witness_result_empty(witness, true, N)
end

@validate_commutative function isdisjoint(U::Universe, X::LazySet, witness::Val=Val(false))
    return _isdisjoint_universe(U, X, witness)
end

@validate function isdisjoint(C1::Complement, C2::Complement, witness::Val=Val(false))
    return _isdisjoint_general(C1, C2, witness)
end

"""
# Extended help

    isdisjoint(C::Complement, X::LazySet, [witness]::Val=Val(false))

### Algorithm

We fall back to `X ⊆ C.X`, which can be justified as follows:

```math
    X ∩ Y^C = ∅ ⟺ X ⊆ Y
```
"""
@validate_commutative function isdisjoint(C::Complement, X::LazySet, witness::Val=Val(false))
    return _isdisjoint_complement(C, X, witness)
end

function _isdisjoint_complement(C, X, witness::Val)
    return ⊆(X, C.X, witness)
end

"""
# Extended help

    isdisjoint(cpa::CartesianProductArray, P::AbstractPolyhedron,
               [witness]::Val=Val(false))

### Notes

This implementation assumes that the sets in the Cartesian product `cpa` are polyhedral.

### Algorithm

We first identify the blocks of `cpa` in which `P` is constrained.
Then we project `cpa` to those blocks and convert the result to an `HPolytope`
(or `HPolyhedron` if the set type is not known to be bounded) `Q`.
Finally we determine whether `Q` and the projected `P` intersect.
"""
@validate_commutative function isdisjoint(cpa::CartesianProductArray,
                                          P::AbstractPolyhedron, witness::Val=Val(false))
    return _isdisjoint_cpa_polyhedron(cpa, P, witness)
end

function _isdisjoint_cpa_polyhedron(cpa::CartesianProductArray, P, witness)
    cpa_low_dim, vars, _block_structure = get_constrained_lowdimset(cpa, P)
    if !ispolyhedral(cpa_low_dim)
        throw(ArgumentError("this implementation requires a polyhedral set"))
    end
    T = isboundedtype(typeof(cpa_low_dim)) ? HPolytope : HPolyhedron
    hpoly_low_dim = T(constraints_list(cpa_low_dim))
    return isdisjoint(hpoly_low_dim, project(P, vars), witness)
end

"""
# Extended help

    isdisjoint(X::CartesianProductArray, Y::CartesianProductArray,
               [witness]::Val{W}=Val(false)) where {W}

### Notes

The implementation requires (and checks) that the Cartesian products have the
same block structure.

Witness production is currently not supported.
"""
@validate function isdisjoint(X::CartesianProductArray, Y::CartesianProductArray,
                              witness::Val{W}=Val(false)) where {W}
    if !same_block_structure(array(X), array(Y))
        throw(ArgumentError("the block structures must be identical"))
    end

    for i in eachindex(X.array)
        if isdisjoint(X.array[i], Y.array[i])
            return _witness_result_empty(witness, true, X, Y)
        end
    end
    if W
        throw(ArgumentError("witness production is not supported yet"))
    else
        return false
    end
end

"""
# Extended help

    isdisjoint(cpa::CartesianProductArray, H::AbstractHyperrectangle,
               [witness]::Val{W}=Val(false)) where {W}

### Algorithm

The sets `cpa` and `H` are disjoint if and only if at least one block of `cpa`
and the corresponding projection of `H` are disjoint.
We perform these checks sequentially.
"""
@validate_commutative function isdisjoint(cpa::CartesianProductArray,
                                          H::AbstractHyperrectangle,
                                          witness::Val{W}=Val(false)) where {W}
    N = promote_type(eltype(cpa), eltype(H))
    if W
        w = zeros(N, dim(H))
    end
    n = dim(H)
    block_start = 1
    for bi in cpa
        ni = dim(bi)
        block = block_start:(block_start + ni - 1)
        Hi = project(H, block, Hyperrectangle, n)
        res = isdisjoint(bi, Hi, witness)
        if W
            @assert @isdefined w
            if res[1]
                return (true, N[])
            else
                w[block] = res[2]
            end
        elseif res
            return true
        end
        block_start += ni
    end
    if W
        @assert @isdefined w
        return (false, w)
    else
        return false
    end
end

@validate_commutative function isdisjoint(∅::EmptySet, X::LazySet, witness::Val=Val(false))
    return _isdisjoint_emptyset(∅, X, witness)
end

@validate_commutative function isdisjoint(C::CartesianProduct{N,<:LazySet,<:Universe},
                                          Z::AbstractZonotope, witness::Val=Val(false)) where {N}
    X = first(C)
    return _isdisjoint_cp_universe(X, Z, 1:dim(X), witness)
end

@validate_commutative function isdisjoint(C::CartesianProduct{N,<:Universe,<:LazySet},
                                          Z::AbstractZonotope, witness::Val=Val(false)) where {N}
    Y = second(C)
    return _isdisjoint_cp_universe(Y, Z, (dim(first(C)) + 1):dim(C), witness)
end

# disambiguation
@validate_commutative function isdisjoint(C::CartesianProduct{N,<:Universe,<:Universe},
                                          Z::AbstractZonotope, witness::Val=Val(false)) where {N}
    return _witness_result_empty(witness, false, C, Z, an_element(Z))
end

# `X` is the non-universal block of a Cartesian product, which covers the dimensions `block`
function _isdisjoint_cp_universe(X::LazySet, Y::LazySet, block,
                                 witness::Val{W}=Val(false)) where {W}
    Yp = project(Y, block)
    if !W
        return isdisjoint(X, Yp)
    end
    res, w = isdisjoint(X, Yp, witness)
    if res
        return (res, w)
    end
    # lift the witness `w ∈ X ∩ Yp` to a point in `Y`
    return (false, _lift_projection(Y, block, w))
end

# given a point `w` in the projection of `X` to the dimensions `block`, find a point
# `x ∈ X` whose projection is `w`
function _lift_projection(Z::AbstractZonotope, block, w::AbstractVector)
    c = center(Z)
    G = genmat(Z)
    Zp = Zonotope(c[block], G[block, :])
    res, lp = _in_AbstractZonotope_LP(w, Zp)
    @assert res "the point is not contained in the projected zonotope"
    z = copy(c)
    if !isnothing(lp)  # `nothing` if there are no generators
        z .+= G * lp.sol  # in-place to keep the element type
    end
    return z
end

# See [WetzlingerKBA23; Proposition 8](@citet).
@validate_commutative function isdisjoint(Z::AbstractZonotope, P::AbstractPolyhedron,
                                          witness::Val{W}=Val(false); solver=nothing) where {W}
    n = dim(Z)
    if n <= 2
        # this implementation is slower for low-dimensional sets
        return _isdisjoint_polyhedron(Z, P, witness; solver=solver)
    end

    N = promote_type(eltype(Z), eltype(P))
    c = center(Z)
    G = genmat(Z)
    C, d = tosimplehrep(P)
    p = size(G, 2)
    m = length(d)

    A = [C zeros(N, m, p);
         I(n) -G]
    b = vcat(d, c)
    obj = zeros(N, size(A, 2))

    lbounds = vcat(fill(-Inf, n), fill(-one(N), p))
    ubounds = vcat(fill(Inf, n), fill(one(N), p))
    sense = vcat(fill('<', m), fill('=', n))
    if isnothing(solver)
        solver = default_lp_solver(N)
    end

    lp = linprog(obj, A, sense, b, lbounds, ubounds, solver)

    if is_lp_optimal(lp.status)
        disjoint = false
    elseif is_lp_infeasible(lp.status)
        disjoint = true
    else
        throw(ArgumentError("unexpected LP solver status: $(lp.status)"))
    end

    if disjoint
        return _witness_result_empty(witness, true, Z, P)
    elseif W
        w = lp.sol[1:n]
        return (false, w)
    else
        return false
    end
end

# ============== #
# disambiguation #
# ============== #

for T in (:AbstractPolyhedron, :AbstractZonotope, :AbstractHyperrectangle,
          :Hyperplane, :Line2D, :HalfSpace, :CartesianProductArray, :UnionSet,
          :UnionSetArray, :(CartesianProduct{N,<:LazySet,<:Universe} where {N}),
          :(CartesianProduct{N,<:Universe,<:LazySet} where {N}),
          :(CartesianProduct{N,<:Universe,<:Universe} where {N}))
    @eval @validate_commutative function isdisjoint(X::($T), S::AbstractSingleton,
                                                    witness::Val=Val(false))
        return _isdisjoint_singleton(S, X, witness)
    end
end

for T in (:Hyperplane, :Line2D)
    @eval @validate_commutative function isdisjoint(X::AbstractPolyhedron, Y::$(T),
                                                    witness::Val=Val(false))
        return _isdisjoint_hyperplane(Y, X, witness)
    end
end

@validate_commutative function isdisjoint(hp::Hyperplane, L::Line2D, witness::Val=Val(false))
    return _isdisjoint_hyperplane_hyperplane(hp, L, witness)
end

for T in (:AbstractPolyhedron, :AbstractZonotope, :Hyperplane, :Line2D, :CartesianProductArray)
    @eval @validate_commutative function isdisjoint(X::($T), H::HalfSpace, witness::Val=Val(false))
        return _isdisjoint_halfspace(H, X, witness)
    end
end

@validate function isdisjoint(X::AbstractPolyhedron, P::AbstractPolyhedron,
                              witness::Val=Val(false); solver=nothing,
                              algorithm="exact")
    return _isdisjoint_polyhedron(P, X, witness; solver=solver, algorithm=algorithm)
end

for TU in (:UnionSet, :UnionSetArray)
    for T in (:AbstractPolyhedron, :Hyperplane, :Line2D, :HalfSpace)
        @eval @validate_commutative function isdisjoint(U::($TU), X::($T), witness::Val=Val(false))
            return _isdisjoint_union(U, X, witness)
        end
    end
end

@validate_commutative function isdisjoint(U1::UnionSet, U2::UnionSetArray, witness::Val=Val(false))
    return _isdisjoint_union(U1, U2, witness)
end

for T in (:AbstractPolyhedron, :AbstractZonotope, :AbstractSingleton,
          :HalfSpace, :Hyperplane, :Line2D, :CartesianProductArray, :UnionSet,
          :UnionSetArray, :Complement)
    @eval @validate_commutative function isdisjoint(U::Universe, X::($T), witness::Val=Val(false))
        return _isdisjoint_universe(U, X, witness)
    end
end

for T in (:AbstractPolyhedron, :AbstractSingleton, :UnionSet, :UnionSetArray,
          :Hyperplane, :Line2D, :HalfSpace)
    @eval @validate_commutative function isdisjoint(C::Complement, X::($T), witness::Val=Val(false))
        return _isdisjoint_complement(C, X, witness)
    end
end

for T in (:Hyperplane, :Line2D)
    @eval @validate_commutative function isdisjoint(cpa::CartesianProductArray, X::($T),
                                                    witness::Val=Val(false))
        return _isdisjoint_cpa_polyhedron(cpa, X, witness)
    end
end

for T in (:AbstractPolyhedron, :AbstractSingleton, :HalfSpace, :Hyperplane,
          :Line2D, :Universe, :Complement, :UnionSet, :UnionSetArray)
    @eval @validate_commutative function isdisjoint(∅::EmptySet, X::($T), witness::Val=Val(false))
        return _isdisjoint_emptyset(∅, X, witness)
    end
end
