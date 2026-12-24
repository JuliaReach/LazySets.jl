"""
# Extended help

    isconvex(cup::UnionSetArray)

### Algorithm

In one dimension, the union is convex if (after ignoring empty sets) all sets
are convex and, sorted by their lower bounds, there is no gap between them.
This check uses the default tolerance.

Note that the convexity of the sets is sufficient but not necessary for the
union to be convex (e.g., a nonconvex set may be covered by another set). In
this case, the answer is conservatively `false`.

In higher dimensions, the answer is always `false`.
"""
function isconvex(cup::UnionSetArray)
    if dim(cup) != 1
        return false
    end
    return _isconvex_union_1d(array(cup))
end
