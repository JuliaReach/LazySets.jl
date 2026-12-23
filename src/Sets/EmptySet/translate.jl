@validate function translate(∅::EmptySet, v::AbstractVector)
    N = promote_type(eltype(v), eltype(∅))
    return EmptySet{N}(dim(∅))
end

@validate function translate!(∅::EmptySet, v::AbstractVector)
    return ∅
end
