module UniverseModule

using Reexport: @reexport

using ..LazySets: LazySet, AbstractPolyhedron, _linear_map_polyhedron,
                  _witness_result_empty, @validate, @validate_commutative
using ..LazySets: are_assertions_enabled, @assert  # for using `@assert` switch
using Random: AbstractRNG, GLOBAL_RNG
using ReachabilityBase.Arrays: isinvertible
using ReachabilityBase.Distribution: reseed!

@reexport import ..API: an_element, area, dim, high, isbounded, isboundedtype,
                        isempty, isoperationtype, isuniversal, low, norm,
                        radius, rand, reflect, volume, exponential_map, in,
                        linear_map, permute, project, scale!, ρ, σ, translate,
                        translate!, cartesian_product, convex_hull, difference,
                        distance, intersection, isdisjoint, isequivalent, ⊂,
                        issubset, linear_combination, minkowski_difference,
                        minkowski_sum
@reexport import ..LazySets: chebyshev_center_radius, constrained_dimensions,
                             linear_map_inverse, rationalize, tosimplehrep,
                             triangulate
import Base: copy
@reexport using ..API

export Universe

include("Universe.jl")

include("an_element.jl")
include("area.jl")
# include("complement.jl")
# include("constraints.jl")
# include("constraints_list.jl")
include("copy.jl")
include("dim.jl")
include("high.jl")
include("isbounded.jl")
include("isboundedtype.jl")
include("isdisjoint.jl")
include("isempty.jl")
include("isoperationtype.jl")
include("isuniversal.jl")
include("low.jl")
include("norm.jl")
# include("polyhedron.jl")
include("radius.jl")
include("rand.jl")
include("rationalize.jl")
# include("rectify.jl")
include("reflect.jl")
include("volume.jl")
include("exponential_map.jl")
include("in.jl")
include("linear_map.jl")
include("permute.jl")
include("project.jl")
include("scale.jl")
include("support_function.jl")
include("support_vector.jl")
include("translate.jl")
include("cartesian_product.jl")
include("convex_hull.jl")
include("difference.jl")
include("distance.jl")
include("intersection.jl")
include("isequivalent.jl")
include("isstrictsubset.jl")
include("issubset.jl")
include("linear_combination.jl")
include("minkowski_difference.jl")
include("minkowski_sum.jl")

include("chebyshev_center_radius.jl")
include("constrained_dimensions.jl")
include("linear_map_inverse.jl")
include("tosimplehrep.jl")
include("triangulate.jl")

end  # module
