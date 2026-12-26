module HyperrectangleModule

using Reexport: @reexport

using ..LazySets: AbstractHyperrectangle, _ρ_sev_hyperrectangle,
                  _σ_sev_hyperrectangle, @validate
using ..LazySets: are_assertions_enabled, @assert  # for using `@assert` switch
import IntervalArithmetic as IA
using LinearAlgebra: dot
using Random: AbstractRNG, GLOBAL_RNG
using ReachabilityBase.Arrays: SingleEntryVector
using ReachabilityBase.Distribution: reseed!
using SparseArrays: SparseVector, findnz, sparse

@reexport import ..API: center, isoperationtype, rand, permute, scale, scale!,
                        ρ, σ, translate, translate!
@reexport import ..LazySets: genmat, radius_hyperrectangle, □
import Base: convert, copy
@reexport using ..API

export Hyperrectangle

include("Hyperrectangle.jl")

include("center.jl")
include("isoperationtype.jl")
include("rand.jl")
include("permute.jl")
include("scale.jl")
include("support_function.jl")
include("support_vector.jl")
include("translate.jl")

include("genmat.jl")
include("radius_hyperrectangle.jl")

include("convert.jl")
include("copy.jl")

function □(c::VNC, r::VNR) where {N,VNC<:AbstractVector{N},VNR<:AbstractVector{N}}
    return Hyperrectangle(c, r)
end

end  # module
