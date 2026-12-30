module ZonotopeMDModule

using Reexport: @reexport

using ..LazySets: AbstractZonotope, generators_fallback, @validate
using ..LazySets: are_assertions_enabled, @assert  # for using `@assert` switch
using LinearAlgebra: isdiag, diag
using SparseArrays: blockdiag, sparse, spdiagm
using Random: AbstractRNG, GLOBAL_RNG
using ReachabilityBase.Arrays: find_unique_nonzero_entry
using ReachabilityBase.Distribution: reseed!

@reexport import ..API: center, isoperationtype, rand, translate, translate!,
                        cartesian_product
@reexport import ..LazySets: generators, genmat, ngens
import Base: convert
@reexport using ..API

export ZonotopeMD

include("ZonotopeMD.jl")

include("center.jl")
include("isoperationtype.jl")
include("rand.jl")
include("translate.jl")
include("cartesian_product.jl")

include("generators.jl")
include("genmat.jl")
include("ngens.jl")

include("convert.jl")

end  # module
