"""
# Extended help

    issubset(B1::Ball2, B2::Ball2, [witness]::Val{W}=Val(false)) where {W}

### Algorithm

``B1 ⊆ B2`` iff ``‖ c_1 - c_2 ‖_2 + r_1 ≤ r_2``
"""
@validate function issubset(B1::Ball2, B2::Ball2, witness::Val{W}=Val(false)) where {W}
    Δc = B1.center .- B2.center
    nΔc = norm(Δc, 2)
    result = nΔc + B1.radius <= B2.radius
    if result
        return _witness_result_empty(witness, true, B1, B2)
    elseif !W
        return false
    end

    # compute a witness v
    if isapproxzero(nΔc)
        # same center: move along the first axis
        v = copy(B1.center)
        v[1] += B1.radius
    else
        v = B1.center .+ (B1.radius / nΔc) .* Δc
    end
    return (false, v)
end
