@validate function ρ(d::AbstractVector, P::VPolytope)
    return _ρ_vertices(d, P.vertices)
end

function _ρ_vertices(d, vlist)
    # `@validate` excludes an empty `VPolytope` (dimension -1) but not an empty `Polygon`
    if isempty(vlist)
        N = promote_type(eltype(d), eltype(eltype(vlist)))
        return N(-Inf)
    end

    # evaluate support function in every vertex
    return maximum(v -> dot(d, v), vlist)
end
