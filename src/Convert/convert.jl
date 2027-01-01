# convert methods for identity (no-ops)
for T in subtypes(LazySet, true)
    @eval begin
        convert(::Type{$T}, X::$T) = X
    end
end

# =======================================
# `convert` methods sorted by target type
# =======================================

include("AffineMap.jl")
include("CartesianProduct.jl")
include("CartesianProductArray.jl")
include("DensePolynomialZonotope.jl")
include("HPolygon.jl")
include("HPolyhedron.jl")
include("HPolytope.jl")
include("Hyperplane.jl")
include("Hyperrectangle.jl")
include("IntersectionArray.jl")
include("Interval.jl")
include("MinkowskiSumArray.jl")
include("SimpleSparsePolynomialZonotope.jl")
include("Singleton.jl")
include("SparsePolynomialZonotope.jl")
include("VPolygon.jl")
include("VPolytope.jl")
include("Zonotope.jl")

# ===============================================
# `convert` methods with multiple by target types
# ===============================================

for T in [HPolygon, HPolytope, HPolyhedron]
    @eval begin
        function convert(::Type{$T}, P::Intersection)
            clist = vcat(constraints_list(first(P)), constraints_list(second(P)))
            return ($T)(clist)
        end

        function convert(::Type{$T}, P::IntersectionArray)
            clist = reduce(vcat, constraints_list.(array(P)))
            return ($T)(clist)
        end
    end
end
