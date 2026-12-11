import LazySets

using LazySets: @validate
using LazySets.HalfSpaceModule: HalfSpace
using LazySets.LineModule: Line
using LazySets.SingletonModule: Singleton
using LazySets.UniverseModule: Universe
import LazySets.API: constraints_list, project, linear_map

"""
# Extended help

    constraints_list(L::Line)

### Output

A list containing `2n-2` half-spaces, where `n` is the ambient dimension of `L`.
The type of the output constraints' vectors resembles the input (e.g., a sparse
`Line` representation yields sparse output constraints).

### Algorithm

Let `d` be the direction of `L` and choose a pivot index `k` with maximal
`|d_k|` (hence `d_k ≠ 0`). For each `i ≠ k`, the vector
`a_i = d_k e_i - d_i e_k` is orthogonal to `d`, and these `n-1` vectors are
linearly independent. Hence `L` is the intersection of the hyperplanes
`a_i ⋅ x = a_i ⋅ p`, each of which is represented by two half-spaces. This
construction is exact (e.g., for rational numbers) and requires no matrix
factorization.
"""
function constraints_list(L::Line)
    p, d = L.p, L.d
    n = length(d)
    N, VN = _parameters(L)
    _, k = findmax(abs, d)
    dk = d[k]
    out = Vector{HalfSpace{N,VN}}(undef, 2n - 2)
    idx = 1
    @inbounds for i in 1:n
        i == k && continue
        a = similar(d)
        fill!(a, zero(N))
        a[i] = dk
        a[k] = -d[i]
        b = dk * p[i] - d[i] * p[k]
        out[idx] = HalfSpace(a, b)
        out[idx + 1] = HalfSpace(-a, -b)
        idx += 2
    end
    return out
end

# reason: Documenter cannot annotate `constraints_list` with type parameters
function _parameters(::Line{N,VN}) where {N,VN}
    return (N, VN)
end

"""
# Extended help

    linear_map(M::AbstractMatrix, L::Line)

### Output

The line obtained by applying the linear map, if that still results in a line,
or a `Singleton` otherwise.

### Algorithm

We apply the linear map to the point and direction of `L`.
If the resulting direction is zero, the result is a singleton.
"""
@validate function linear_map(M::AbstractMatrix, L::Line)
    Mp = M * L.p
    Md = M * L.d
    if iszero(Md)
        return Singleton(Mp)
    end
    return Line(Mp, Md)
end

@validate function project(L::Line{N}, block::AbstractVector{Int}; kwargs...) where {N}
    d = L.d[block]
    if iszero(d)
        return Singleton(L.p[block])  # projected out all nontrivial dimensions
    elseif length(d) == 1
        return Universe{N}(1)  # special case: 1D line is a universe
    else
        return Line(L.p[block], d)
    end
end
