# no special method for `typeof(α) == eltype(∅)` (returning `∅`) needed:
# `EmptySet` is an `isbits` type, so creating a new instance does not allocate
# and is `===` to `∅`
function scale(α::Real, ∅::EmptySet)
    N = promote_type(typeof(α), eltype(∅))
    return EmptySet{N}(dim(∅))
end

function scale!(::Real, ∅::EmptySet)
    return ∅
end
