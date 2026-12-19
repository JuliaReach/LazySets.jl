import LazySets

using LazySets.HPolygonModule: HPolygon
using LazySets.VPolygonModule: VPolygon
using Random: AbstractRNG, GLOBAL_RNG
using ReachabilityBase.Distribution: reseed!
import Base: rand

"""
# Extended help

    rand(::Type{HPolygon}; [N]::Type{<:Real}=Float64, [dim]::Int=2,
         [rng]::AbstractRNG=GLOBAL_RNG, [seed]::Union{Int, Nothing}=nothing,
         [num_constraints]::Int=-1)

### Input

- `num_constraints` -- (optional, default: `-1`) number of constraints of the
                       polygon (must be 3 or bigger; see comment below)

### Algorithm

We create a random polygon in vertex representation and convert it to constraint
representation.
See [`rand(::Type{VPolygon})`](@ref).
For non-flat polygons the number of vertices and the number of constraints are
identical.
"""
function rand(::Type{HPolygon};
              N::Type{<:Real}=Float64,
              dim::Int=2,
              rng::AbstractRNG=GLOBAL_RNG,
              seed::Union{Int,Nothing}=nothing,
              num_constraints::Int=-1)
    @assert dim == 2 "cannot create a random HPolygon of dimension $dim"
    @assert num_constraints < 0 || num_constraints >= 3 "cannot construct a " *
                                                        "random HPolygon with only $num_constraints constraints"
    rng = reseed!(rng, seed)
    vpolygon = rand(VPolygon; N=N, dim=dim, rng=rng, seed=seed,
                    num_vertices=num_constraints)
    return convert(HPolygon, vpolygon)
end
