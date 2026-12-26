module HPolygonModule

using Reexport: @reexport

using ..LazySets: AbstractHPolygon, BINARY_SEARCH_THRESHOLD,
                  binary_search_constraints, constraints_list, isbounded,
                  remove_redundant_constraints!, ⪯, _intersection_line2d_point,
                  _sort_constraints, @validate
using ..LazySets: are_assertions_enabled, @assert  # for using `@assert` switch
using ..HalfSpaceModule: HalfSpace, _normal_Vector
using LinearAlgebra: dot

@reexport import ..API: isoperationtype, ρ, σ, translate, translate!
@reexport using ..API

export HPolygon

include("HPolygon.jl")

include("isoperationtype.jl")
include("support_function.jl")
include("support_vector.jl")
include("translate.jl")

end  # module
