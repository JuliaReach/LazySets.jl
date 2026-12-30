@validate function translate(P::DensePolynomialZonotope, v::AbstractVector)
    return DensePolynomialZonotope(P.c .+ v, P.E, P.F, P.G)
end

@validate function translate!(P::DensePolynomialZonotope, v::AbstractVector)
    P.c .+= v
    return P
end
