@validate function in(x::AbstractVector, cup::UnionSetArray)
    return any(X -> x ∈ X, array(cup))
end
