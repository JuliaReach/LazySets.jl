function high(U::Universe{N}) where {N}
    return fill(N(Inf), dim(U))
end

@validate function high(U::Universe{N}, i::Int) where {N}
    return N(Inf)
end
