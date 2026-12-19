function low(∅::EmptySet{N}) where {N}
    return fill(N(Inf), dim(∅))
end

@validate function low(∅::EmptySet{N}, i::Int) where {N}
    return N(Inf)
end
