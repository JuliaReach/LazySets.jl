module DensePolynomialZonotopeModule

using Reexport: @reexport

using ..LazySets: AbstractPolynomialZonotope, @validate
using ..LazySets: are_assertions_enabled, @assert  # for using `@assert` switch

@reexport import ..API: center, isoperationtype, linear_map, scale, scale!,
                        translate, translate!
@reexport import ..LazySets: ngens_dep, ngens_indep, polynomial_order
@reexport using ..API

export DensePolynomialZonotope

include("DensePolynomialZonotope.jl")

include("center.jl")
include("isoperationtype.jl")
include("linear_map.jl")
include("scale.jl")
include("translate.jl")

include("ngens_dep.jl")
include("ngens_indep.jl")
include("polynomial_order.jl")

end  # module
