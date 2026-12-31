@validate function translate(T::Tetrahedron, v::AbstractVector)
    return Tetrahedron([x .+ v for x in T.vertices])
end

@validate function translate!(T::Tetrahedron, v::AbstractVector)
    for x in T.vertices
        x .+= v
    end
    return T
end
