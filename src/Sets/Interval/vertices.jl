# TODO use `IndexIterator` from ReachabilityBase once available (gives a proper `eltype`)
@validate function vertices(X::Interval)
    n = _isapprox(_min(X), _max(X)) ? 1 : 2  # consistent with `vertices_list`
    return (_vertex(X, i) for i in 1:n)
end

@inline function _vertex(X::Interval, i::Int)
    return i == 1 ? [_min(X)] : [_max(X)]
end
