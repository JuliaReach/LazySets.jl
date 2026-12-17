"""
# Extended help

    linear_map(M::AbstractMatrix, cpa::CartesianProductArray)

### Output

A polytope if `cpa` is bounded and a polyhedron otherwise.

### Notes

This implementation requires that the wrapped sets are polyhedral.

### Algorithm

This implementation converts the Cartesian product to constraint representation
and then calls `linear_map` on the corresponding polyhedron.
"""
@validate function linear_map(M::AbstractMatrix, cpa::CartesianProductArray)
    return _linear_map_cartesian_product(M, cpa)
end
