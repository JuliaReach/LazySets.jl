"""
# Extended help

    isbounded(cms::CachedMinkowskiSumArray)

### Algorithm

This implementation checks boundedness of all wrapped sets.
"""
function isbounded(cms::CachedMinkowskiSumArray)
    # TODO this is incorrect if one of the wrapped sets is empty (then the result is empty)
    return all(isbounded, cms.array)
end
