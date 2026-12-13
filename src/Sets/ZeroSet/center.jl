"""
# Extended help

    center(Z::ZeroSet)

### Output

The origin.
"""
function center(Z::ZeroSet)
    N = eltype(Z)
    @assert N isa Type{<:Number} "cannot work with non-numeric sets"
    return zeros(N, Z.dim)
end

"""
# Extended help

    center(Z::ZeroSet, i::Int)

### Output

Zero (0).
"""
@validate function center(Z::ZeroSet, i::Int)
    N = eltype(Z)
    return zero(N)
end
