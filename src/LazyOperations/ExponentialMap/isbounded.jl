"""
# Extended help

    isbounded(em::ExponentialMap)

### Algorithm

This implementation checks boundedness of the wrapped set.
"""
function isbounded(em::ExponentialMap)
    return isbounded(em.X)
end
