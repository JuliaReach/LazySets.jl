@doc """
    isequivalent(X::LazySet, Y::LazySet, [witness]::Union{Val,Bool}=Val(false))

Check whether two sets are equivalent, i.e., represent the same set of points,
and optionally compute a witness.

### Input

- `X`       -- set
- `Y`       -- set
- `witness` -- (optional, default: `Val(false)`) compute a witness if activated
               (`Val(true)` or `true`)

### Output

* If the `witness` option is deactivated: `true` iff `X` is equivalent to `Y`
  (up to numerical precision)
* If the `witness` option is activated:
  * `(true, [])` iff `X` is equivalent to `Y`
  * `(false, v)` iff `X` is not equivalent to `Y`, for some
    ``v ∈ (X ∖ Y) ∪ (Y ∖ X)``

### Notes

The output type depends on the `witness` option. Hence, for type stability, pass
`witness` as a `Val`. A `Bool` is only type-stable if it is a constant that the
compiler can propagate (e.g., a literal `true`).
"""
isequivalent(::LazySet, ::LazySet, ::Union{Val,Bool}=Val(false))
function isequivalent end
