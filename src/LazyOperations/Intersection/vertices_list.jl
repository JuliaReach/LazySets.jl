"""
# Extended help

    vertices_list(cap::Intersection)

### Notes

This implementation assumes that the wrapped sets are polyhedral and that the
intersection is bounded.

### Algorithm

This implementation computes the concrete intersection (via `intersection`) and
computes the vertices of the result.
"""
@validate function vertices_list(cap::Intersection)
    return vertices_list(intersection(cap.X, cap.Y))
end
