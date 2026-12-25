function isuniversal(X::Interval, ::Val{W}=Val(false)) where {W}
    if W
        N = eltype(X)
        return (false, [_max(X) + one(N)])
    else
        return false
    end
end
