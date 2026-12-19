"""
    tohrep(P::VPolygon)

Build a constraint representation of the given polygon.

### Input

- `P` -- polygon in vertex representation

### Output

An `HPolygon` (polygon in constraint representation).
"""
function tohrep(P::VPolygon)
    clist = constraints_list(P; sort_constraints=true)  # implementation sorts the constraints
    return HPolygon(clist; sort_constraints=false)
end
