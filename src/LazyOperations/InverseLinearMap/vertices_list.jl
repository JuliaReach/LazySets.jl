"""
# Extended help

    vertices_list(ilm::InverseLinearMap; [prune]::Bool=true)

### Input

- `prune` -- (optional, default: `true`) if `true`, remove redundant vertices

### Algorithm

This implementation assumes that the wrapped set is polytopic. Then the result
is the inverse linear map applied to the vertices of the wrapped set.
"""
@validate function vertices_list(ilm::InverseLinearMap; prune::Bool=true)
    # collect vertices list of wrapped set
    vlist_X = vertices_list(ilm.X)

    # create resulting vertices list
    vlist = Vector{eltype(vlist_X)}(undef, length(vlist_X))
    @inbounds for (i, vi) in enumerate(vlist_X)
        vlist[i] = ilm.M \ vi
    end

    return prune ? convex_hull(vlist) : vlist
end
