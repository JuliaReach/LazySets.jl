@validate function norm(U::Universe, p::Real=Inf)
    N = eltype(U)
    return N(Inf)
end
