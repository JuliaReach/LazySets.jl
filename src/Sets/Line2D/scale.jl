# see ext/LazySets/Line2DExt.jl

function scale!(α::Real, L::Line2D)
    if iszero(α)
        throw(ArgumentError("cannot 0-scale a line in-place"))
    end
    L.a ./= α
    return L
end
