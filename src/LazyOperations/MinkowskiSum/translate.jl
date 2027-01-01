@validate function translate(ms::MinkowskiSum, x::AbstractVector)
    # only translate one of the sets; we choose the first one
    # TODO choose the most suitable one automatically
    return MinkowskiSum(translate(first(ms), x), second(ms))
end
