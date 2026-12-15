"""
# Extended help

    in(x::AbstractVector, C::Complement)

### Algorithm

This implementation uses that ``x ∈ X^C ⟺ x ∉ X``.
"""
@validate function in(x::AbstractVector, C::Complement)
    return x ∉ C.X
end
