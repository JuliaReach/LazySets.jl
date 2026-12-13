"""
# Extended help

    isempty(msa::MinkowskiSumArray)

### Algorithm

This implementation checks whether any of the wrapped sets is empty.
"""
function isempty(msa::MinkowskiSumArray)
    return any(isempty, array(msa))
end
