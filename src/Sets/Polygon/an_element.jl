function an_element(P::Polygon)
    if isempty(P.vertices)
        throw(ArgumentError("an empty set does not contain any element"))
    end
    return P.vertices[1]
end
