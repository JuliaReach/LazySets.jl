function chebyshev_center_radius(∅::EmptySet; kwargs...)
    return throw(ArgumentError("the Chebyshev center and radius of an empty set are undefined"))
end
