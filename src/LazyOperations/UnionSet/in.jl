@validate function in(x::AbstractVector, cup::UnionSet)
    return x ∈ cup.X || x ∈ cup.Y
end
