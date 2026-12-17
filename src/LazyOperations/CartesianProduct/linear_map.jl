"""
# Extended help

    linear_map(M::AbstractMatrix, cp::CartesianProduct)

### Output

A polytope if `cp` is bounded and a polyhedron otherwise.

### Notes

This implementation requires that the wrapped sets are polyhedral.

### Algorithm

This implementation converts the Cartesian product to constraint representation
and then calls `linear_map` on the corresponding polyhedron.
"""
@validate function linear_map(M::AbstractMatrix, cp::CartesianProduct)
    return _linear_map_cartesian_product(M, cp)
end

function _linear_map_cartesian_product(M, cp)
    if !ispolyhedral(cp)
        throw(ArgumentError("this implementation requires polyhedral sets"))
    end
    # use constraint representation
    T = isbounded(cp) ? HPolytope : HPolyhedron
    P = T(constraints_list(cp))
    return linear_map(M, P)
end
