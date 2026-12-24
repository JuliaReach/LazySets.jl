function genmat(X::Interval)
    N = eltype(X)
    if isflat(X)
        return Matrix{N}(undef, 1, 0)
    end
    return fill(radius(X), 1, 1)
end
