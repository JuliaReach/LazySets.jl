"""
# Extended help

    ρ(d::AbstractVector, rm::ResetMap)

### Notes

We use the usual dot-product definition, but for unbounded sets we redefine the
product between ``0`` and ``±∞`` as ``0``; Julia returns `NaN` here.

```jldoctest
julia> Inf * 0.0
NaN
```

See the discussion [here](https://math.stackexchange.com/q/28940).
"""
@validate function ρ(d::AbstractVector, rm::ResetMap)
    return dot_zero(d, σ(d, rm))
end
