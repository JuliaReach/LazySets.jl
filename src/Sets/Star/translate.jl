@validate function translate(X::Star, v::AbstractVector)
    return Star(X.c .+ v, X.V, X.P)
end

@validate function translate!(X::Star, v::AbstractVector)
    X.c .+= v
    return X
end
