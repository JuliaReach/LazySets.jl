@validate function ρ(d::AbstractVector, P::VPolygon)
    if isempty(P.vertices)
        N = promote_type(eltype(d), eltype(P))
        return N(-Inf)
    end
    return dot(d, P.vertices[_σ_helper(d, P)])
end
