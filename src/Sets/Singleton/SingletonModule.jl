module SingletonModule

using Reexport: @reexport

using ..LazySets: AbstractSingleton, @validate
using ..LazySets: are_assertions_enabled, @assert  # for using `@assert` switch
using Random: AbstractRNG, GLOBAL_RNG
using ReachabilityBase.Distribution: reseed!

@reexport import ..API: center, isoperationtype, rand, rectify, linear_map,
                        permute, project, scale, scale!, translate!
import Base: copy
@reexport using ..API

export Singleton

include("Singleton.jl")

include("center.jl")
include("isoperationtype.jl")
include("rand.jl")
include("rectify.jl")
include("linear_map.jl")
include("permute.jl")
include("project.jl")
include("scale.jl")
include("translate.jl")

include("copy.jl")

end  # module
