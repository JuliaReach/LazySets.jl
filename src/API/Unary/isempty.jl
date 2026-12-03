@doc """
    isempty(X::LazySet, [witness]::Union{Val,Bool}=Val(false))

Check whether a set is empty.

### Input

- `X`       -- set
- `witness` -- (optional, default: `Val(false)`) compute a witness if activated
               (`Val(true)` or `true`)

### Output

* If the `witness` option is deactivated: `true` iff ``X = ∅``
* If the `witness` option is activated:
  * `(true, [])` iff ``X = ∅``
  * `(false, v)` iff ``X ≠ ∅`` for some ``v ∈ X``

### Notes

The output type depends on the `witness` option. Hence, for type stability, pass
`witness` as a `Val`. A `Bool` is only type-stable if it is a constant that the
compiler can propagate (e.g., a literal `true`).
"""
isempty(::LazySet, ::Union{Val,Bool}=Val(false))
