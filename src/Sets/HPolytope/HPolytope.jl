"""
    HPolytope{N, VN<:AbstractVector{N}} <: AbstractPolytope{N}

Type that represents a convex polytope in constraint representation, i.e., a
bounded set characterized by a finite intersection of half-spaces,

```math
P = ⋂_{i = 1}^m H_i,
```

where each ``H_i = \\{x ∈ ℝ^n : a_i^T x ≤ b_i \\}`` is a
half-space, ``a_i ∈ ℝ^n`` is the normal vector of the ``i``-th
half-space and ``b_i`` is the displacement.
It is assumed that ``P`` is bounded (see also
[`LazySets.HPolyhedronModule.HPolyhedron`](@ref), which does not make such an
assumption).

### Fields

- `constraints`       -- vector of linear constraints
- `check_boundedness` -- (optional, default: `false`) flag for checking if the
                         constraints make the polytope bounded; (boundedness is
                         a running assumption for this type)

### Notes

A polytope is a bounded polyhedron.

Boundedness is a running assumption for this type. For performance reasons,
boundedness is not checked in the constructor by default. We also exploit this
assumption, so a boundedness check may not return the answer you would expect.

```jldoctest isbounded
julia> P = HPolytope([HalfSpace([1.0], 1.0)]);  # x <= 1

julia> isbounded(P)  # uses the type assumption and does not actually check
true

julia> isbounded(P; use_type_assumption=false)  # performs a real boundedness check
false
```
"""
struct HPolytope{N,VN<:AbstractVector{N}} <: AbstractPolytope{N}
    constraints::Vector{HalfSpace{N,VN}}

    function HPolytope(constraints::Vector{HalfSpace{N,VN}};
                       check_boundedness::Bool=false) where {N,VN<:AbstractVector{N}}
        P = new{N,VN}(constraints)
        if check_boundedness
            @assert isbounded(P; use_type_assumption=false) "the polytope is not bounded"
        end
        return P
    end
end

# constructor with no constraints
function HPolytope{N,VN}() where {N,VN<:AbstractVector{N}}
    return HPolytope(Vector{HalfSpace{N,VN}}())
end

# constructor with no constraints, given only the numeric type
function HPolytope{N}() where {N}
    return HPolytope{N,Vector{N}}()
end

# constructor without explicit numeric type, defaults to Float64
function HPolytope()
    return HPolytope{Float64}()
end

# constructor with constraints of mixed type
function HPolytope(constraints::Vector{<:HalfSpace})
    return HPolytope(_normal_Vector(constraints))
end

# constructor from a simple constraint representation
function HPolytope(A::AbstractMatrix, b::AbstractVector;
                   check_boundedness::Bool=false)
    return HPolytope(constraints_list(A, b); check_boundedness=check_boundedness)
end
