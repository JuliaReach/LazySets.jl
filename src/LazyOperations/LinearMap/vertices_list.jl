"""
# Extended help

    vertices_list(lm::LinearMap; [prune]::Bool=true)

### Input

- `prune` -- (optional, default: `true`) if `true`, remove redundant vertices

### Algorithm

This implementation assumes that the wrapped set is polytopic. Then the result
is the linear map applied to the vertices of the wrapped set.
"""
@validate function vertices_list(lm::LinearMap; prune::Bool=true)
    # apply the linear map to each vertex
    vlist = broadcast(x -> lm.M * x, vertices(lm.X))

    return prune ? convex_hull(vlist) : vlist
end
