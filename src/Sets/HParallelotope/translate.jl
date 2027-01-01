"""
# Extended help

    translate(P::HParallelotope, v::AbstractVector)

### Notes

The directions matrix is shared with the original set.

### Algorithm

Let ``D`` be the directions matrix and ``c`` be the offset vector of `P`.
Substituting ``x - v`` for ``x`` in the constraints ``D_i ⋅ x ≤ c_i`` and
``-D_i ⋅ x ≤ c_{n+i}`` yields the new offsets ``c_i + D_i ⋅ v`` and
``c_{n+i} - D_i ⋅ v`` for ``i = 1, …, n``. The directions do not change.
"""
@validate function translate(P::HParallelotope, v::AbstractVector)
    D = P.directions
    w = D * v
    c = vcat(w, -w) .+ P.offset
    return HParallelotope(D, c; check_consistency=false)
end

"""
# Extended help

    translate!(P::HParallelotope, v::AbstractVector)

### Algorithm

We update the offset vector in place. See
[`translate(::HParallelotope, ::AbstractVector)`](@ref) for the formula.
"""
@validate function translate!(P::HParallelotope, v::AbstractVector)
    c = P.offset
    w = P.directions * v
    n = length(w)
    @inbounds for i in 1:n
        c[i] += w[i]
        c[i + n] -= w[i]
    end
    return P
end
