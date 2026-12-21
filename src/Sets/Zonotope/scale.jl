function scale(α::Real, Z::Zonotope)
    if iszero(α)
        # generator matrix would consist of only zero columns -> create new matrix with no columns
        N = promote_type(typeof(α), eltype(Z))
        @assert N isa Type{<:Number} "cannot work with non-numeric sets"
        return Zonotope(zeros(N, dim(Z)), zeros(N, dim(Z), 0))
    else
        return Zonotope(α * Z.center, α * Z.generators)
    end
end

function scale!(α::Real, Z::Zonotope)
    # for `α = 0`, the generators become zero columns; unlike `scale`, they are
    # not removed because the generator matrix is modified in-place
    Z.center .*= α
    Z.generators .*= α
    return Z
end
