"""
# Extended help

    ρ(d::AbstractVector{M}, P::HPoly{N};
      solver=default_lp_solver(M, N)) where {M, N}

### Input

- `solver` -- (optional, default: `default_lp_solver(M, N)`) the backend used to
              solve the linear program

### Output

If `P` is unbounded in the given direction, there are two cases:
- If `P` is an `HPolytope`, we throw an error.
- If `P` is an `HPolyhedron`, the result is `Inf`.

If `P` is empty, the result is `-Inf`.
"""
@validate function ρ(d::AbstractVector{M}, P::HPoly{N}; solver=default_lp_solver(M, N)) where {M,N}
    @assert N isa Type{<:Number} "cannot work with non-numeric sets"
    lp = σ_helper(d, P, solver)
    if isnothing(lp) || is_lp_unbounded(lp.status)
        if P isa HPolytope
            throw(ArgumentError("the support function in direction $(d) is undefined " *
                                "because the polytope is unbounded"))
        end
        return N(Inf)
    elseif is_lp_infeasible(lp.status; strict=true)
        return N(-Inf)
    elseif is_lp_optimal(lp.status)
        return dot(d, lp.sol)
    else
        throw(ArgumentError("got unexpected LP status $(lp.status)"))
    end
end
