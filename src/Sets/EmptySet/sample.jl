@validate function sample(∅::EmptySet{N}, nsamples::Int;
                          rng::AbstractRNG=GLOBAL_RNG,
                          seed::Union{Int,Nothing}=nothing) where {N}
    if nsamples == 0
        return Vector{N}[]
    end
    return throw(ArgumentError("an empty set does not contain any element"))
end
