function generators(X::Interval)
    N = eltype(X)
    if isflat(X)
        return SingleEntryVector{N}[]
    end
    return [SingleEntryVector(1, 1, radius(X))]
end
