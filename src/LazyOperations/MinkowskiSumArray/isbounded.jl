"""
# Extended help

    isbounded(msa::MinkowskiSumArray)

### Algorithm

This implementation checks boundedness of all wrapped sets.
"""
function isbounded(msa::MinkowskiSumArray)
    # TODO this is incorrect if one of the wrapped sets is empty (then the result is empty)
    return all(isbounded, msa.array)
end
