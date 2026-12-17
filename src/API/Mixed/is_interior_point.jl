@doc """
    is_interior_point(v::AbstractVector, X::LazySet; [p]::Real=Inf, [ε]::Real=_rtol(eltype(X)))

Check whether a point is contained in the interior of a set.

### Input

- `v`  -- point/vector
- `X`  -- set
- `p`  -- (optional; default: `Inf`) norm of the ball used to apply the error
          tolerance
- `ε`  -- (optional; default: `_rtol(eltype(X))`) error tolerance of the check

### Output

`true` iff the ball of norm `p` with center `v` and radius `ε` is contained in `X`.
"""
is_interior_point(::AbstractVector, ::LazySet)
function is_interior_point end
