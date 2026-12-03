export isfeasible

function default_lp_solver(::Type{T}) where {T}
    key = task_local_lp_solver_key(T)
    solver = get!(() -> Model(default_lp_solver_factory(T)), task_local_storage(), key)
    return solver
end

# default LP solver for floating-point numbers
@inline function default_lp_solver_factory(::Type{<:AbstractFloat})
    return JuMP.optimizer_with_attributes(() -> GLPK.Optimizer(; method=GLPK.SIMPLEX))
end

# default LP solver for rational numbers
@inline function default_lp_solver_factory(::Union{Type{<:Rational},Type{Int}})
    return JuMP.optimizer_with_attributes(() -> GLPK.Optimizer(; method=GLPK.EXACT))
end

@inline task_local_lp_solver_key(::Type{<:AbstractFloat}) = "LAZYSETS_FLOAT_LP_SOLVER"
@inline task_local_lp_solver_key(::Union{Type{<:Rational},Type{Int}}) = "LAZYSETS_EXACT_LP_SOLVER"

# default LP solver given two possibly different numeric types
@inline function default_lp_solver(M::Type{<:Number}, N::Type{<:Number})
    return default_lp_solver(promote_type(M, N))
end

# see etc/LazySetsCDDLibExt.jl
function default_cddlib_backend(N)
    mod = Base.get_extension(@__MODULE__, :LazySetsCDDLibExt)
    require(mod, :CDDLib; fun_name="default_cddlib_backend")
    return error()
end

# check for Polyhedra backend (fallback method)
# see ext/LazySetsPolyhedraExt.jl
function _is_polyhedra_backend(backend)
    return false
end

# default LP solver for Polyhedra (fallback method)
# NOTE: exists in parallel to `default_lp_solver` because we use different
# interfaces (see #1493)
function default_lp_solver_polyhedra(N; kwargs...)
    mod = Base.get_extension(@__MODULE__, :LazySetsPolyhedraExt)
    require(mod, :Polyhedra; fun_name="default_lp_solver_polyhedra")
    return throw(ArgumentError("no default solver for numeric type $N"))
end

"""
    isfeasible(A::AbstractMatrix, b::AbstractVector,
               [witness]::Union{Val,Bool}=Val(false); [solver]=nothing)

Check for feasibility of linear constraints given in matrix-vector form.

### Input

- `A`       -- constraints matrix
- `b`       -- constraints vector
- `witness` -- (optional; default: `Val(false)`) flag for witness production
               (`Val(true)` or `true`)
- `solver`  -- (optional; default: `nothing`) LP solver

### Output

If the `witness` option is deactivated, the result is a `Bool`.

If the `witness` option is activated, the result is a pair `(res, w)` where
`res` is a `Bool` and `w` is a witness point/vector.

### Notes

The output type depends on the `witness` option. Hence, for type stability, pass
`witness` as a `Val`. A `Bool` is only type-stable if it is a constant that the
compiler can propagate (e.g., a literal `true`).

### Algorithm

This implementation solves the corresponding feasibility linear program.
"""
function isfeasible(A::AbstractMatrix, b::AbstractVector, witness::Val{W}=Val(false);
                    solver=nothing) where {W}
    N = promote_type(eltype(A), eltype(b))
    # feasibility LP
    lbounds, ubounds = -Inf, Inf
    sense = '<'
    obj = zeros(N, size(A, 2))
    if isnothing(solver)
        solver = default_lp_solver(N)
    end
    lp = linprog(obj, A, sense, b, lbounds, ubounds, solver)
    if is_lp_optimal(lp.status)
        # TODO: witness should have element type N (type stability; e.g., for N = Float32)
        return W ? (true, lp.sol) : true
    elseif is_lp_infeasible(lp.status)
        return _witness_result_empty(witness, false, N)
    end
    return throw(ArgumentError("unexpected LP solver status: $(lp.status)"))
end

# convenience method with `Bool` witness flag (converted to `Val` for type-stability)
@inline function isfeasible(A::AbstractMatrix, b::AbstractVector, witness::Bool; kwargs...)
    return isfeasible(A, b, Val(witness); kwargs...)
end
