"""
# Extended help

    in(x::AbstractVector, tr::Translation)

### Algorithm

This implementation relies on the set-membership function for the wrapped set
`tr.X`, since ``x ∈ X ⊕ v`` iff ``x - v ∈ X``.
"""
@validate function in(x::AbstractVector, tr::Translation)
    return x - tr.v ∈ tr.X
end
