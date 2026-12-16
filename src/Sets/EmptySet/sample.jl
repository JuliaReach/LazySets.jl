@validate function sample(∅::EmptySet, nsamples::Int;
                          rng::AbstractRNG=GLOBAL_RNG,
                          seed::Union{Int,Nothing}=nothing)
    return throw(ArgumentError("an empty set does not contain any element"))
end
