"""
# Extended help

    linear_map(M::AbstractMatrix, ilm::InverseLinearMap)

### Notes

This implementation is inefficient because it computes the concrete inverse of
``M``, which is what `InverseLinearMap` is supposed to avoid.
"""
@validate function linear_map(M::AbstractMatrix, ilm::InverseLinearMap)
    return linear_map(M * inv(ilm.M), ilm.X)
end
