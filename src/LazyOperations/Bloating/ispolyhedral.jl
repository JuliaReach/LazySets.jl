"""
# Extended help

    ispolyhedral(B::Bloating)

### Algorithm

This implementation checks the sufficient condition that the wrapped set is
polyhedral and that the norm for bloating is either the 1-norm or the infinity
norm.
"""
function ispolyhedral(B::Bloating)
    return (B.p == 1 || B.p == Inf) && ispolyhedral(B.X)
end
