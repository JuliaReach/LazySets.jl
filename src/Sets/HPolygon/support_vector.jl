"""
# Extended help

    σ(d::AbstractVector, P::HPolygon;
      [linear_search]::Bool=(length(P.constraints) < $BINARY_SEARCH_THRESHOLD))

### Input

- `linear_search` -- (optional, default: see below) flag for controlling whether
                     to perform a linear search or a binary search

### Output

The result is always one of the vertices; in particular, if the direction has
norm zero, any vertex is returned.

### Algorithm

Comparison of directions is performed using polar angles; see the definition of
`⪯` for two-dimensional vectors.

For polygons with $BINARY_SEARCH_THRESHOLD or more constraints we use a binary
search by default.

!!! note

    `linear_search` is currently fixed to `true` due to incorrectness of the
    binary search.
"""
@validate function σ(d::AbstractVector, P::HPolygon;
                     linear_search::Bool=(length(P.constraints) < BINARY_SEARCH_THRESHOLD))
    if _isempty_hpolygon(P)
        throw(ArgumentError("the support vector is undefined because the polygon is empty"))
    end
    return _σ_nonempty(d, P, linear_search)
end

function _isempty_hpolygon(P::HPolygon)
    m = length(P.constraints)
    @assert m > 0 "the polygon has no constraints"
    return m >= 2 && isempty(P)
end

# support vector of a non-empty polygon
function _σ_nonempty(d::AbstractVector, P::HPolygon, linear_search::Bool)
    linear_search = true  # TODO fix binary search and then remove this line
    n = length(P.constraints)
    if linear_search
        # linear search
        k = 1
        while k <= n && P.constraints[k].a ⪯ d
            k += 1
        end
    else
        # binary search
        k = binary_search_constraints(d, P.constraints)
    end

    if k == 1 || k == n + 1
        # corner cases: wrap-around in constraints list
        c1, c2 = P.constraints[1], P.constraints[n]
    else
        c1, c2 = P.constraints[k], P.constraints[k - 1]
    end
    return _intersection_line2d_point(c1, c2)
end
