@validate function σ(d::AbstractVector, rm::ResetMap)
    N = promote_type(eltype(d), eltype(rm))
    d_reset = collect(d)
    for var in keys(rm.resets)
        d_reset[var] = zero(N)
    end
    return substitute(rm.resets, σ(d_reset, rm.X))
end
