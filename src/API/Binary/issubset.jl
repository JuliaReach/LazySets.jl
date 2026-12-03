@doc """
    issubset(X::LazySet, Y::LazySet, [witness]::Union{Val,Bool}=Val(false))

Check whether a set is a subset of another set, and optionally compute a witness.

### Input

- `X`       -- set
- `Y`       -- set
- `witness` -- (optional, default: `Val(false)`) compute a witness if activated
               (`Val(true)` or `true`)

### Output

* If the `witness` option is deactivated: `true` iff ``X ⊆ Y``
* If the `witness` option is activated:
  * `(true, [])` iff ``X ⊆ Y``
  * `(false, v)` iff ``X ⊈ Y`` for some ``v ∈ X ∖ Y``

### Notes

The output type depends on the `witness` option. Hence, for type stability, pass
`witness` as a `Val`. A `Bool` is only type-stable if it is a constant that the
compiler can propagate (e.g., a literal `true`).

The convenience alias `issubset` is also available.
"""
issubset(::LazySet, ::LazySet, ::Union{Val,Bool}=Val(false))
