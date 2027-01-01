@validate function translate(msa::MinkowskiSumArray, x::AbstractVector)
    # only translate one of the sets; we choose the first one
    # TODO choose the most suitable one automatically
    return MinkowskiSumArray([i == 1 ? translate(X, x) : X for (i, X) in enumerate(array(msa))])
end
