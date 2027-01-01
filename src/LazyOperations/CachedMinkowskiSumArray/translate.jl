@validate function translate(cms::CachedMinkowskiSumArray, x::AbstractVector)
    # only translate one of the sets; we choose the first one
    # TODO choose the most suitable one automatically
    arr = [i == 1 ? translate(X, x) : X for (i, X) in enumerate(array(cms))]
    res = CachedMinkowskiSumArray(arr)
    # keep the cache because it may contain the only information about forgotten sets
    for (d, pair) in cms.cache
        # the translation only applies if the first set has already been considered
        svec = pair.idx >= 1 ? pair.vec + x : pair.vec
        res.cache[d] = CachedPair(pair.idx, svec)
    end
    return res
end
