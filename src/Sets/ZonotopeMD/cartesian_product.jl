"""
# Extended help

    cartesian_product(Z1::ZonotopeMD, Z2::ZonotopeMD)

### Output

A `ZonotopeMD`.
"""
function cartesian_product(Z1::ZonotopeMD, Z2::ZonotopeMD)
    c = vcat(Z1.center, Z2.center)
    M = blockdiag(sparse(Z1.M), sparse(Z2.M))
    d = vcat(Z1.d, Z2.d)
    return ZonotopeMD(c, M, d)
end
