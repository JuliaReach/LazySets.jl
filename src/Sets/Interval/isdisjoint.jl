"""
# Extended help

    isdisjoint(I1::Interval, I2::Interval, [witness]::Val{W}=Val(false)) where {W}

### Algorithm

``I1 ∩ I2 = ∅`` iff there is a gap between the left-most point of the second
interval and the right-most point of the first interval, or vice-versa.

A witness is computed by taking the maximum over the left-most points of each
interval, which is guaranteed to belong to the intersection.
"""
@validate function isdisjoint(I1::Interval, I2::Interval, witness::Val=Val(false))
    return _isdisjoint(I1, I2, witness)
end

function _isdisjoint(I1::Interval, I2::Interval, ::Val{false})
    return !_leq(_min(I2), _max(I1)) || !_leq(_min(I1), _max(I2))
end

function _isdisjoint(I1::Interval, I2::Interval, ::Val{true})
    if _isdisjoint(I1, I2, Val(false))
        N = promote_type(eltype(I1), eltype(I2))
        return (true, N[])
    else
        # mid-point, most robust witness
        l = max(_min(I1), _min(I2))
        h = min(_max(I1), _max(I2))
        w = [l + (h - l) / 2]
        return (false, w)
    end
end
