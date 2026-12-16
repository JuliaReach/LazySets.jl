@validate function project(cpa::CartesianProductArray, block::AbstractVector{Int}; kwargs...)
    return _project_cartesian_product(array(cpa), block; kwargs...)
end
