"""
# Extended help

    ρ(d::AbstractVector, msa::MinkowskiSumArray)

### Algorithm

The support function of the Minkowski sum of multiple sets is computed as the
sum of the support-function evaluations of each set.
"""
@validate function ρ(d::AbstractVector, msa::MinkowskiSumArray)
    N = promote_type(eltype(d), eltype(msa))
    sfun = zero(N)
    for Xi in msa.array
        sfun = _add_ρ(sfun, ρ(d, Xi))
        if sfun == -Inf
            break  # empty set
        end
    end
    return sfun
end
