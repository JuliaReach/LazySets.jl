@validate function in(v::AbstractVector, X::Interval)
    e = @inbounds v[1]
    return _leq(_min(X), e) && _leq(e, _max(X))
end
