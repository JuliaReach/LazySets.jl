"""
# Extended help

    isempty(R::Rectification)

### Algorithm

This implementation checks whether the wrapped set is empty.
"""
function isempty(R::Rectification)
    return isempty(R.X)
end
