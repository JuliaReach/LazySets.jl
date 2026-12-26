module BallInfModule

using Reexport: @reexport

using ..LazySets: AbstractHyperrectangle, _high_AbstractBallp,
                  _low_AbstractBallp, _ρ_sev_hyperrectangle,
                  _σ_sev_hyperrectangle, @validate
using ..LazySets: are_assertions_enabled, @assert  # for using `@assert` switch
using LinearAlgebra: dot
using Random: AbstractRNG, GLOBAL_RNG
using ReachabilityBase.Arrays: SingleEntryVector
using ReachabilityBase.Comparison: isapproxzero
using ReachabilityBase.Distribution: reseed!

@reexport import ..API: area, center, isoperationtype, high, low, radius, rand,
                        reflect, volume, project, scale, ρ, σ, translate!
@reexport import ..LazySets: □, isflat, ngens, norm_ball, radius_ball,
                             radius_hyperrectangle
@reexport using ..API

export BallInf

include("BallInf.jl")

include("area.jl")
include("center.jl")
include("high.jl")
include("isoperationtype.jl")
include("low.jl")
include("radius.jl")
include("rand.jl")
include("reflect.jl")
include("volume.jl")
include("project.jl")
include("scale.jl")
include("support_function.jl")
include("support_vector.jl")
include("translate.jl")

# include("genmat.jl")
include("isflat.jl")
include("ngens.jl")
include("norm_ball.jl")
include("radius_ball.jl")
include("radius_hyperrectangle.jl")

function □(c::VN, r::N) where {N,VN<:AbstractVector{N}}
    return BallInf(c, r)
end

end  # module
