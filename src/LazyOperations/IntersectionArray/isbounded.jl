"""
# Extended help

    isbounded(ia::IntersectionArray)

### Algorithm

We first check if any of the wrapped sets is bounded.
Otherwise we check boundedness via
[`LazySets._isbounded_unit_dimensions`](@ref).
"""
function isbounded(ia::IntersectionArray)
    if any(isbounded, ia.array)
        return true
    end
    return _isbounded_unit_dimensions(ia)
end
