@validate function translate(ES::ExactSum, x::AbstractVector)
    # only translate one of the sets; we choose the first one
    # TODO choose the most suitable one automatically
    return ExactSum(translate(first(ES), x), second(ES))
end
