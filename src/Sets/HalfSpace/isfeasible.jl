"""
    isfeasible(constraints::AbstractVector{<:HalfSpace},
               [witness]::Union{Val,Bool}=Val(false); [solver]=nothing)

Check for feasibility of a list of linear constraints.

### Input

- `constraints` -- list of linear constraints
- `witness`     -- (optional; default: `Val(false)`) flag for witness production
                   (`Val(true)` or `true`)
- `solver`      -- (optional; default: `nothing`) LP solver

### Output

If the `witness` option is deactivated, the result is a `Bool`.

If the `witness` option is activated, the result is a pair `(res, w)` where
`res` is a `Bool` and `w` is a witness point/vector.

### Notes

The output type depends on the `witness` option. Hence, for type stability, pass
`witness` as a `Val`. A `Bool` is only type-stable if it is a constant that the
compiler can propagate (e.g., a literal `true`).

### Algorithm

This implementation converts the constraints to matrix-vector form via
`tosimplehrep` and then calls `isfeasible` on the result.
"""
function isfeasible(constraints::AbstractVector{<:HalfSpace},
                    witness::Val=Val(false); solver=nothing)
    # the caller should verify that there is at least one constraint
    A, b = tosimplehrep(constraints)
    return isfeasible(A, b, witness; solver=solver)
end

# convenience method with `Bool` witness flag (converted to `Val` for type-stability)
@inline function isfeasible(constraints::AbstractVector{<:HalfSpace}, witness::Bool;
                            kwargs...)
    return isfeasible(constraints, Val(witness); kwargs...)
end
