"""
# Extended help

    σ(d::AbstractVector, cms::CachedMinkowskiSumArray)

### Notes

The result is cached, i.e., any further query with the same direction runs in
constant time.
When sets are added to the cached Minkowski sum, the query is only performed
for the new sets.
"""
@validate function σ(d::AbstractVector, cms::CachedMinkowskiSumArray)
    arr = array(cms)
    l = length(arr)
    cache = cms.cache
    if haskey(cache, d)
        pair = cache[d]
        k = pair.idx
        svec1 = pair.vec
        if k == l
            # has already stored the full support vector
            return svec1
        else
            # has only stored the support vector of the first k sets
            @assert k < l "invalid cache index"
            arr_new = view(arr, (k + 1):l)::AbstractVector{<:LazySet}  # help JET with inference
            svec = svec1 + _σ_msum_array(d, arr_new)
        end
    else
        # first-time computation of support vector
        svec = _σ_msum_array(d, arr)
    end
    # NOTE: make a copy of the direction vector (can be modified outside)
    cache[copy(d)] = CachedPair(l, svec)
    return svec
end
