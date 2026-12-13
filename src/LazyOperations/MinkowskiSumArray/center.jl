"""
# Extended help

    center(msa::MinkowskiSumArray)

### Algorithm

This implementation sums the centers of the wrapped sets.
"""
function center(msa::MinkowskiSumArray)
    return sum(center(X) for X in msa)
end
