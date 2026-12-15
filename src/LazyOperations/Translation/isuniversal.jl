"""
# Extended help

    isuniversal(tr::Translation, [witness]::Val{W}=Val(false)) where {W}

### Algorithm

This implementation checks whether the wrapped set is universal. A witness is
obtained by translating a witness for the wrapped set.
"""
function isuniversal(tr::Translation, witness::Val{W}=Val(false)) where {W}
    if W
        res, w = isuniversal(tr.X, witness)
        return res ? (res, w) : (res, w + tr.v)
    end
    return isuniversal(tr.X)
end
