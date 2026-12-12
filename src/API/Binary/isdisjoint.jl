@doc """
    isdisjoint(X::LazySet, Y::LazySet, [witness]::Union{Val,Bool}=Val(false))

Check whether two sets are disjoint (i.e., do not intersect), and optionally
compute a witness.

### Input

- `X`       -- set
- `Y`       -- set
- `witness` -- (optional, default: `Val(false)`) compute a witness if activated
               (`Val(true)` or `true`)

### Output

* If the `witness` option is deactivated: `true` iff ``X ∩ Y = ∅``
* If the `witness` option is activated:
  * `(true, [])` iff ``X ∩ Y = ∅``
  * `(false, v)` iff ``X ∩ Y ≠ ∅`` for some ``v ∈ X ∩ Y``

### Notes

The output type depends on the `witness` option. Hence, for type stability, pass
`witness` as a `Val`. A `Bool` is only type-stable if it is a constant that the
compiler can propagate (e.g., a literal `true`).

The convenience alias `is_intersection_empty` is also available.
"""
isdisjoint(::LazySet, ::LazySet, ::Union{Val,Bool}=Val(false))

const is_intersection_empty = isdisjoint
