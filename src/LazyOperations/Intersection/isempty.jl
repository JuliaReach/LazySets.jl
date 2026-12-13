"""
# Extended help

    isempty(cap::Intersection)

### Notes

The result will be cached, so a second query will be fast.

### Algorithm

This implementation checks whether the wrapped sets are disjoint.
"""
function isempty(cap::Intersection)
    if isempty_known(cap)
        # use cached result
        return isempty(cap.cache)
    end
    # compute result
    empty_intersection = isdisjoint(cap.X, cap.Y)
    # update cache
    set_isempty!(cap, empty_intersection)

    return empty_intersection
end
