"""
# Extended help

    ρ(d::AbstractVector, P::HPolygon;
      [linear_search]::Bool=(length(P.constraints) < $BINARY_SEARCH_THRESHOLD))

### Input

- `linear_search` -- (optional, default: see below) flag for controlling whether
                     to perform a linear search or a binary search

### Algorithm

This implementation evaluates the support vector; see
`σ(::AbstractVector, ::HPolygon)`.
"""
@validate function ρ(d::AbstractVector, P::HPolygon;
                     linear_search::Bool=(length(P.constraints) < BINARY_SEARCH_THRESHOLD))
    if _isempty_hpolygon(P)
        N = promote_type(eltype(d), eltype(P))
        return N(-Inf)
    end
    return dot(d, _σ_nonempty(d, P, linear_search))
end
