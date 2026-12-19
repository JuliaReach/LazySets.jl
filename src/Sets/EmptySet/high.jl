function high(∅::EmptySet{N}) where {N}
    return fill(N(-Inf), dim(∅))
end

@validate function high(∅::EmptySet{N}, i::Int) where {N}
    return N(-Inf)
end
