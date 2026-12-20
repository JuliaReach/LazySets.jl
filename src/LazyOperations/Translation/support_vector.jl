@validate function σ(d::AbstractVector, tr::Translation)
    return tr.v + σ(d, tr.X)
end
