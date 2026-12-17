"""
# Extended help

    in(x::AbstractVector, ia::IntersectionArray)

### Algorithm

This implementation checks membership in each wrapped set.
"""
@validate function in(x::AbstractVector, ia::IntersectionArray)
    for S in ia.array
        if x ∉ S
            return false
        end
    end
    return true
end
