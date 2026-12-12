@doc """
    isuniversal(X::LazySet, [witness]::Union{Val,Bool}=Val(false))

Check whether a set is universal.

### Input

- `X`       -- set
- `witness` -- (optional, default: `Val(false)`) compute a witness if activated
               (`Val(true)` or `true`)

### Output

* If the `witness` option is deactivated: `true` iff ``X = ℝ^n``
* If the `witness` option is activated:
  * `(true, [])` iff ``X = ℝ^n``
  * `(false, v)` iff ``X ≠ ℝ^n`` for some ``v ∉ X``

### Notes

The output type depends on the `witness` option. Hence, for type stability, pass
`witness` as a `Val`. A `Bool` is only type-stable if it is a constant that the
compiler can propagate (e.g., a literal `true`).
"""
isuniversal(::LazySet, ::Union{Val,Bool}=Val(false))
function isuniversal end
