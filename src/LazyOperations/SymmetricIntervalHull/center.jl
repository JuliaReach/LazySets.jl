"""
# Extended help

    center(sih::SymmetricIntervalHull, i::Int)

### Output

Zero (0).
"""
@validate function center(sih::SymmetricIntervalHull, i::Int)
    N = eltype(sih)
    return zero(N)
end

"""
# Extended help

    center(sih::SymmetricIntervalHull)

### Output

The origin.
"""
function center(sih::SymmetricIntervalHull)
    N = eltype(sih)
    return zeros(N, dim(sih))
end
