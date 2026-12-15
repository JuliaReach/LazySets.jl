"""
# Extended help

    vertices_list(em::ExponentialMap; [backend]=get_exponential_backend())

### Input

- `backend` -- (optional; default: `get_exponential_backend()`) exponentiation
               backend

### Algorithm

This implementation assumes that the wrapped set is polytopic. Then the result
is the exponential map applied to the vertices of the wrapped set.
"""
@validate function vertices_list(em::ExponentialMap; backend=get_exponential_backend())
    # collect vertices lists of wrapped set
    vlist_X = vertices_list(em.X)

    # create resulting vertices list
    N = eltype(em)
    vlist = Vector{Vector{N}}(undef, length(vlist_X))
    @inbounds for (i, v) in enumerate(vlist_X)
        vlist[i] = _expmv(backend, one(N), em.expmat.M, v)
    end

    return vlist
end
