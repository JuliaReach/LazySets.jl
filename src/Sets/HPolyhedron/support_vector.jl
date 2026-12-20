"""
# Extended help

    σ(d::AbstractVector{M}, P::HPoly{N};
      solver=default_lp_solver(M, N)) where {M, N}

### Input

- `solver` -- (optional, default: `default_lp_solver(M, N)`) the backend used to
              solve the linear program

### Output

If `P` is unbounded in the given direction, there are two cases:
- If `P` is an `HPolytope`, we throw an error.
- If `P` is an `HPolyhedron`, the result contains `±Inf` entries.
"""
@validate function σ(d::AbstractVector{M}, P::HPoly{N}; solver=default_lp_solver(M, N)) where {M,N}
    lp = σ_helper(d, P, solver)
    if isnothing(lp) || is_lp_unbounded(lp.status)
        if P isa HPolytope
            throw(ArgumentError("the support vector in direction $(d) is undefined because " *
                                "the polytope is unbounded"))
        end
        return _σ_unbounded_lp(d, P, lp)
    elseif is_lp_infeasible(lp.status; strict=true)
        throw(ArgumentError("the support vector is undefined because the polyhedron is empty"))
    elseif is_lp_optimal(lp.status)
        return lp.sol
    else
        throw(ArgumentError("got unexpected LP status $(lp.status)"))
    end
end

# construct the solution from the solver's ray result
function _σ_unbounded_lp(d, P::HPoly{N}, lp) where {N}
    if isnothing(lp)
        ray = d
    elseif has_lp_infeasibility_ray(lp.model)
        ray = lp.sol  # infeasibility ray is stored as the solution
    else
        throw(ArgumentError("LP solver did not return an infeasibility ray"))
    end

    res = Vector{N}(undef, length(ray))
    e = isempty(P.constraints) ? zeros(N, length(ray)) : an_element(P)
    @inbounds for i in eachindex(ray)
        if isapproxzero(ray[i])
            res[i] = e[i]
        elseif ray[i] > zero(N)
            res[i] = N(Inf)
        else
            res[i] = N(-Inf)
        end
    end
    return res
end

function σ_helper(d::AbstractVector, P::HPoly, solver)
    # represent c = -d as a Vector since GLPK does not accept sparse vectors
    # (see #1011)
    c = to_negative_vector(d)

    (A, b) = tosimplehrep(P)
    if length(b) == 0
        # no constraints: the polyhedron is the universe
        return nothing
    end
    sense = '<'
    l = -Inf
    u = Inf
    return linprog(c, A, sense, b, l, u, solver)
end
