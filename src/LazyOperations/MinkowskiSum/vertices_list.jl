"""
# Extended help

    vertices_list(ms::MinkowskiSum)

### Algorithm

This implementation computes the concrete Minkowski sum (via `minkowski_sum`)
and obtains the vertices of the result.
"""
@validate function vertices_list(ms::MinkowskiSum)
    return vertices_list(minkowski_sum(ms.X, ms.Y))
end
