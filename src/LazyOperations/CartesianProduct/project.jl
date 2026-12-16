@validate function project(cp::CartesianProduct, block::AbstractVector{Int}; kwargs...)
    return _project_cartesian_product((cp.X, cp.Y), block; kwargs...)
end

# projection of the Cartesian product of `sets` (a tuple or vector) to `block`
#
# The indices of `block` are grouped by the sets they belong to (in the order of
# first appearance), and each set is projected to its group. The result is the
# Cartesian product of these projections. If the indices of two sets are
# interleaved in `block`, the result is permuted with a concrete linear map.
function _project_cartesian_product(sets, block::AbstractVector{Int}; kwargs...)
    offsets = cumsum(dim(X) for X in sets)  # last index of each set
    components = [searchsortedfirst(offsets, bi) for bi in block]
    projections = LazySet[]
    order = Int[]  # positions in `block` in the order of the result
    for k in unique(components)
        positions = findall(==(k), components)
        append!(order, positions)
        offset = k == 1 ? 0 : offsets[k - 1]
        push!(projections, project(sets[k], block[positions] .- offset; kwargs...))
    end

    if length(projections) == 1
        X = projections[1]
    elseif length(projections) == 2
        X = CartesianProduct(projections[1], projections[2])
    else
        X = CartesianProductArray([P for P in projections])  # tighter element type
    end

    if !issorted(order)
        # indices of different sets are interleaved: permute the dimensions
        X = permute(X, invperm(order))
    end
    return X
end

"""
# Extended help

    project(cp::CartesianProduct{N,<:Interval,<:AbstractHyperrectangle},
            block::AbstractVector{Int};
            [kwargs...]) where {N}

### Output

A `Hyperrectangle`.
"""
@validate function project(cp::CartesianProduct{N,<:Interval,<:AbstractHyperrectangle},
                           block::AbstractVector{Int}; kwargs...) where {N}
    I = cp.X
    H = cp.Y
    block_vec = collect(block)
    if 1 ∉ block_vec
        block_vec .-= 1
        cH = center(H)
        rH = radius_hyperrectangle(H)
    else
        cH = vcat(center(I), center(H))
        rH = vcat(radius_hyperrectangle(I), radius_hyperrectangle(H))
    end
    return Hyperrectangle(cH[block_vec], rH[block_vec]; check_bounds=false)
end

"""
# Extended help

    project(cp::CartesianProduct{N,<:Interval,<:AbstractZonotope},
            block::AbstractVector{Int};
            [kwargs...]) where {N}

### Output

A `Zonotope`.
"""
@validate function project(cp::CartesianProduct{N,<:Interval,<:AbstractZonotope},
                           block::AbstractVector{Int}; kwargs...) where {N}
    block_vec = collect(block)
    Z = cp.Y
    if 1 ∉ block_vec
        block_vec .-= 1
    else
        Z = convert(Zonotope, cp)
    end
    M = projection_matrix(block_vec, dim(Z), N)
    return linear_map(M, Z)
end

"""
# Extended help

    project(cp::CartesianProduct{N,<:Interval,<:Union{VPolygon,VPolytope}},
            block::AbstractVector{Int};
            [kwargs...]) where {N}

### Output

The type of the result depends on the output dimension: in 1D it is an
`Interval`, in 2D it is a `VPolygon`, and in all other cases it is a
`VPolytope`.
"""
@validate function project(cp::CartesianProduct{N,<:Interval,<:Union{VPolygon,VPolytope}},
                           block::AbstractVector{Int}; kwargs...) where {N}
    I = cp.X
    P = cp.Y
    block_vec = collect(block)
    if 1 ∉ block_vec
        Pout = project(P, block_vec .- 1; kwargs...)
    else
        out = cartesian_product(I, P)
        Pout = project(out, block_vec; kwargs...)
    end
    return Pout
end
