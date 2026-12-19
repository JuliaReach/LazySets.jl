"""
    ρ(d::AbstractVector, ia::IntersectionArray)

Evaluate the support function of an intersection of a finite number of sets in a
given direction.

### Input

- `d`  -- direction
- `ia` -- intersection of a finite number of sets

### Output

The evaluation of the support function in the given direction.

### Algorithm

This implementation computes the concrete intersection, which can be expensive.
"""
@validate function ρ(d::AbstractVector, ia::IntersectionArray)
    X = concretize(ia)
    return ρ(d, X)
end
