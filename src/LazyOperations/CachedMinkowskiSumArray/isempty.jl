"""
# Extended help

    isempty(cms::CachedMinkowskiSumArray)

### Notes

Forgotten sets cannot be checked anymore.
Normally they should not have been empty because otherwise the support-vector
query would have crashed before.
In that case, the cached Minkowski sum should not be used further.

### Algorithm

This implementation checks whether any of the wrapped sets is empty.
"""
function isempty(cms::CachedMinkowskiSumArray)
    return any(isempty, array(cms))
end
