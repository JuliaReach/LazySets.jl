module IntervalModule

using Reexport: @reexport

using ..LazySets: LazySet, AbstractHyperrectangle, _witness_result_empty,
                  @validate, @validate_commutative
using ..LazySets: are_assertions_enabled, @assert  # for using `@assert` switch
import IntervalArithmetic as IA
using Random: AbstractRNG, GLOBAL_RNG
using ReachabilityBase.Arrays: SingleEntryVector
using ReachabilityBase.Comparison: isapproxzero, _isapprox, _leq
using ReachabilityBase.Distribution: reseed!

@reexport import ..API: affine_map, an_element, center, constraints_list,
                        convex_hull, diameter, dim, exponential_map, extrema,
                        high, in, isoperationtype, isuniversal, linear_map,
                        low, norm, permute, project, radius, rand, rectify,
                        reflect, scale, ρ, σ, translate, vertices,
                        vertices_list, volume, distance, isapprox, isdisjoint,
                        isequivalent, ⊂, issubset, minkowski_sum
@reexport import ..LazySets: chebyshev_center_radius, generators, genmat,
                             isflat, ngens, radius_hyperrectangle, rationalize,
                             split
import Base: ==, convert, copy
@reexport using ..API

export Interval

include("Interval.jl")

include("an_element.jl")
include("center.jl")
# include("complement.jl")
include("constraints_list.jl")
include("convex_hull.jl")
include("copy.jl")
include("diameter.jl")
include("dim.jl")
include("extrema.jl")
include("high.jl")
include("isflat.jl")
include("isoperationtype.jl")
include("isuniversal.jl")
include("low.jl")
include("norm.jl")
include("radius.jl")
include("rand.jl")
include("rationalize.jl")
include("rectify.jl")
include("reflect.jl")
include("vertices.jl")
include("vertices_list.jl")
include("volume.jl")
include("affine_map.jl")
include("exponential_map.jl")
include("in.jl")
include("linear_map.jl")
include("permute.jl")
include("project.jl")
include("scale.jl")
include("support_vector.jl")
include("support_function.jl")
include("translate.jl")
# include("difference.jl")
include("distance.jl")
# include("intersection.jl")
include("isapprox.jl")
include("isdisjoint.jl")
include("isequivalent.jl")
include("isstrictsubset.jl")
include("issubset.jl")
# include("minkowski_difference.jl")
include("minkowski_sum.jl")

include("chebyshev_center_radius.jl")
include("generators.jl")
include("genmat.jl")
include("ngens.jl")
include("radius_hyperrectangle.jl")
include("split.jl")

include("convert.jl")
include("isequal.jl")

function _min(X::Interval)
    return IA.inf(X.dat)
end

function _max(X::Interval)
    return IA.sup(X.dat)
end

end  # module
