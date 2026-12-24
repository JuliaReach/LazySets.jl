"""
# Extended help

    isconvex(cup::UnionSet)

### Algorithm

In one dimension, the union is convex if (after ignoring empty sets) all sets
are convex and, sorted by their lower bounds, there is no gap between them.
This check uses the default tolerance.

Note that the convexity of the sets is sufficient but not necessary for the
union to be convex (e.g., a nonconvex set may be covered by another set). In
this case, the answer is conservatively `false`.

In higher dimensions, the answer is always `false`.
"""
function isconvex(cup::UnionSet)
    if dim(cup) != 1
        return false
    end
    return _isconvex_union_1d((cup.X, cup.Y))
end

# check whether a union of one-dimensional sets is convex: all nonempty sets are
# convex and, sorted by their lower bounds, there is no gap between them
# (conservative: a union of nonconvex sets may also be convex)
function _isconvex_union_1d(Xs)
    Ys = [X for X in Xs if !isempty(X)]
    if isempty(Ys)
        return true
    elseif !all(isconvex, Ys)
        return false
    end
    bounds = sort!([extrema(X, 1) for X in Ys]; by=first)
    h = bounds[1][2]
    @inbounds for i in 2:length(bounds)
        l, hi = bounds[i]
        if !_leq(l, h)
            # gap between the sets
            return false
        end
        h = max(h, hi)
    end
    return true
end
