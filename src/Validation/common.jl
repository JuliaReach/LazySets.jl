# NOTE: Error messages that interpolate values are constructed in separate `@noinline` functions.
# This keeps the validation functions small enough to be inlined, which makes successful validations
# cheap.

function validate_same_dim(X::LazySet, Y::LazySet; fun::Function)
    m = dim(X)
    n = dim(Y)
    if m != n
        _throw_same_dim_error_sets(m, n, fun)
    end
    return true
end

@noinline function _throw_same_dim_error_sets(m, n, fun)
    return throw(DimensionMismatch("`$(string(fun))` requires sets of the same dimension but " *
                                   "received sets of dimensions $m and $n"))
end

function validate_same_dim(x::AbstractVector, X::LazySet; fun::Function)
    m = length(x)
    n = dim(X)
    if m != n
        _throw_same_dim_error_vector(m, n, fun)
    end
    return true
end

@noinline function _throw_same_dim_error_vector(m, n, fun)
    return throw(DimensionMismatch("`$(string(fun))` requires a vector and a set of the same " *
                                   "dimension but received a vector of length $m and a " *
                                   "set of dimension $n"))
end

function validate_map_dim(M::AbstractMatrix, X::LazySet; fun::Function)
    n = dim(X)
    if size(M, 2) != n
        _throw_map_dim_error(size(M), n, fun)
    end
    return true
end

@noinline function _throw_map_dim_error(size_M, n, fun)
    return throw(DimensionMismatch("`$(string(fun))` requires a matrix and a set of compatible " *
                                   "dimension but received a matrix of size $size_M and a " *
                                   "set of dimension $n"))
end

function validate_index(i::Int, X::LazySet; fun::Function)
    n = dim(X)
    if i < 1 || i > n
        _throw_index_error(i, n, fun)
    end
    return true
end

@noinline function _throw_index_error(i, n, fun)
    return throw(DimensionMismatch("`$(string(fun))` requires an index in 1:$n but received $i"))
end

function validate_index_vector(v::AbstractVector{Int}, X::LazySet; fun::Function)
    n = dim(X)
    b = falses(n)
    for e in v
        if e < 1 || e > n
            _throw_index_vector_error(v, n, fun)
        end
        if b[e]
            throw(ArgumentError("an index vector must not contain duplicate entries"))
        else
            b[e] = true
        end
    end
    return true
end

@noinline function _throw_index_vector_error(v, n, fun)
    return throw(DimensionMismatch("`$(string(fun))` requires an index vector " *
                                   "for dimension $n but received the vector $v"))
end

function validate_pnorm(p::Real; fun::Function)
    if p < one(p)
        _throw_pnorm_error(p, fun)
    end
    return true
end

@noinline function _throw_pnorm_error(p, fun)
    return throw(ArgumentError("`$(string(fun))` requires a p-norm for p ≥ 1 but received $p"))
end
