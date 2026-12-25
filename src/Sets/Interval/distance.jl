@validate_commutative function distance(x::AbstractVector, X::Interval; p::Real=2)
    v = @inbounds x[1]
    d = max(_min(X) - v, v - _max(X))
    # `max` also turns `-0.0` into `0.0`
    return max(d, zero(d))
end

@validate function distance(X::Interval, Y::Interval; p::Real=2)
    d = max(_min(X) - _max(Y), _min(Y) - _max(X))
    # `max` also turns `-0.0` into `0.0`
    return max(d, zero(d))
end
