@validate function ρ(d::AbstractVector, ∅::EmptySet)
    N = promote_type(eltype(d), eltype(∅))
    return N(-Inf)
end
