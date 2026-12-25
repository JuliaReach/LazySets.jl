@validate function affine_map(M::AbstractMatrix, X::Interval, v::AbstractVector)
    @inbounds if length(v) == 1
        return Interval(M[1, 1] * X.dat + v[1])
    end
    return _affine_map_zonotope(M, X, v)
end

# COV_EXCL_START
# see ext/LazySets/IntervalExt.jl
_affine_map_zonotope(M, X, v) = error()
# COV_EXCL_STOP
