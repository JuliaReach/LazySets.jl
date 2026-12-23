@doc """
    sample(X::LazySet, m::Int;
           [rng]::AbstractRNG=GLOBAL_RNG,
           [seed]::Union{Int,Nothing}=nothing)
    sample(X::LazySet;
           [rng]::AbstractRNG=GLOBAL_RNG,
           [seed]::Union{Int,Nothing}=nothing)

Compute random samples from a set.

### Input

- `X`    -- set
- `m`    -- number of random samples
- `rng`  -- (optional, default: `GLOBAL_RNG`) random number generator
- `seed` -- (optional, default: `nothing`) seed for reseeding

### Output

If `X` is empty and at least one sample is requested, an error is thrown.
Otherwise, when `m` is passed, this function returns a vector of `m` random
elements of `X`. If no `m` is passed, the alternative (convenience) version of
this function returns a single random element of `X` (not in a vector).
"""
sample(::LazySet, ::Int=1)
function sample end
