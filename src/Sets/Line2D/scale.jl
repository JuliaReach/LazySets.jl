# see ext/LazySets/Line2DExt.jl

function scale!(α::Real, L::Line2D)
    L.a ./= α
    return L
end
