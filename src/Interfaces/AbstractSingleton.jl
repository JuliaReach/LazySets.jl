export AbstractSingleton

"""
    AbstractSingleton{N} <: AbstractHyperrectangle{N}

Abstract type for sets with a single value.

### Notes

See [`Singleton`](@ref) for a standard implementation of this interface.

```jldoctest; setup = :(using LazySets: subtypes)
julia> subtypes(AbstractSingleton)
2-element Vector{Any}:
 Singleton
 ZeroSet
```
"""
abstract type AbstractSingleton{N} <: AbstractHyperrectangle{N} end

@validate function radius_hyperrectangle(S::AbstractSingleton, i::Int)
    N = eltype(S)
    return zero(N)
end

function radius_hyperrectangle(S::AbstractSingleton)
    N = eltype(S)
    return zeros(N, dim(S))
end

function high(S::AbstractSingleton)
    return center(S)
end

@validate function high(S::AbstractSingleton, i::Int)
    return center(S)[i]
end

function low(S::AbstractSingleton)
    return center(S)
end

@validate function low(S::AbstractSingleton, i::Int)
    return center(S)[i]
end

function genmat(S::AbstractSingleton)
    N = eltype(S)
    return Matrix{N}(undef, dim(S), 0)
end

function generators(S::AbstractSingleton)
    N = eltype(S)
    return EmptyIterator{Vector{N}}()
end

function ngens(::AbstractSingleton)
    return 0
end

@validate function vertices(S::AbstractSingleton)
    return SingletonIterator(center(S))
end

@validate function vertices_list(S::AbstractSingleton)
    return [center(S)]
end

"""
# Extended help

    σ(d::AbstractVector, S::AbstractSingleton)

### Algorithm

The support vector is the set's single element, irrespective of the given
direction.
"""
@validate function σ(d::AbstractVector, S::AbstractSingleton)
    return center(S)
end

@validate function ρ(d::AbstractVector, S::AbstractSingleton)
    return dot(d, center(S))
end

"""
# Extended help

    in(x::AbstractVector, S::AbstractSingleton)

### Notes

This implementation performs an approximate comparison to account for
imprecision in floating-point computations.
"""
@validate function in(x::AbstractVector, S::AbstractSingleton)
    return _isapprox(x, center(S))
end

# this operation is forbidden, but it is a common error
function in(S::AbstractSingleton, X::LazySet)
    return throw(ArgumentError("cannot make a point-in-set check if the left-hand " *
                               "side is a set; either check for set inclusion, as in `S ⊆ X`, or " *
                               "check for membership, as in `center(S) ∈ X` (the results are " *
                               "equivalent, but the implementations may differ)"))
end

function chebyshev_center_radius(S::AbstractSingleton{N}) where {N}
    return center(S), zero(N)
end

"""
# Extended help

    reflect(S::AbstractSingleton)

### Output

A `Singleton`.
"""
function reflect(S::AbstractSingleton)
    return Singleton(-center(S))
end

"""
# Extended help

    constraints_list(S::AbstractSingleton; [min_constraints]::Bool=false)

### Input

- `min_constraints` -- (optional; default: `false`) if `true`, return the
                       minimal number of constraints (``n+1`` in dimension
                       ``n``) with dense normal vectors; otherwise, return
                       ``2n`` constraints with `SingleEntryVector`s
"""
function constraints_list(S::AbstractSingleton; min_constraints::Bool=false)
    if min_constraints
        # fewest constraints (n+1) but more expensive to represent (`Vector`)
        return _constraints_list_singleton_Vector(center(S))
    else
        # more constraints (2n) but cheaper to represent (`SingleEntryVector`)
        return _constraints_list_hyperrectangle(S)
    end
end

# fewest constraints (n+1)
# n times ⋀_i x_i ≤ e_i
# 1 times ∑_i x_i ≥ ∑_i e_i
# Note: constraints are sorted CCW in 2D
# Note: code is similar to `_infeasible_constraints_list`
function _constraints_list_singleton_Vector(e::AbstractVector{N}) where {N<:Number}
    n = length(e)
    clist = Vector{HalfSpace{N,Vector{N}}}(undef, n + 1)
    @inbounds for i in 1:n
        ai = zeros(N, n)
        ai[i] = one(N)
        clist[i] = HalfSpace(ai, e[i])  # x_i ≤ e_i
    end
    @inbounds clist[end] = HalfSpace(fill(-one(N), n), -sum(e))  # ∑_i x_i ≥ ∑_i e_i
    return clist
end

@validate function area(S::AbstractSingleton)
    N = eltype(S)
    return zero(N)
end

function volume(S::AbstractSingleton)
    N = eltype(S)
    return zero(N)
end

@validate function radius(S::AbstractSingleton, p::Real=Inf)
    N = eltype(S)
    return zero(N)
end

function extrema(S::AbstractSingleton)
    e = center(S)
    return (e, e)
end

@validate function extrema(S::AbstractSingleton, i::Int)
    ei = center(S)[i]
    return (ei, ei)
end

function isflat(::AbstractSingleton)
    return true
end

@validate function isflat(S::AbstractSingleton, i::Int)
    return true
end

@validate function norm(S::AbstractSingleton, p::Real=Inf)
    return norm(center(S), p)
end

@validate_commutative function distance(x::AbstractVector, S::AbstractSingleton; p::Real=2)
    return distance(x, center(S); p)
end
