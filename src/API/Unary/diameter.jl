@doc """
    diameter(X::LazySet, [p]::Real=Inf)

Return the diameter of a set.

### Input

- `X` -- set
- `p` -- (optional, default: `Inf`) norm

### Output

A real number representing the diameter.

### Notes

The diameter of a set is the diameter of the enclosing ball (of the given
``p``-norm) of minimal volume.

If `X` is empty, the result is `0`.
"""
diameter(::LazySet, ::Real=Inf)
function diameter end
