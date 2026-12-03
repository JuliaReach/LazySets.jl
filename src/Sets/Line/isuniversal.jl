"""
# Extended help

    isuniversal(L::Line, [witness]::Val{W}=Val(false)) where {W}

### Algorithm

A line is universal iff the ambient dimension is one.

A witness for a line `L` in dimension `n ≥ 2` is obtained by moving from a
point on `L` along a unit vector ``e_j`` that is not parallel to the direction
of `L`; any index `j` other than the first nonzero entry of the direction works.
"""
function isuniversal(L::Line, witness::Val{W}=Val(false)) where {W}
    if dim(L) == 1
        return _witness_result_empty(witness, true, eltype(L))
    end
    return W ? (false, _non_element(L)) : false
end

function _non_element(L::Line)
    k = findfirst(!iszero, L.d)
    j = k == 1 ? 2 : 1
    v = collect(L.p)
    v[j] += one(eltype(L))
    return v
end
