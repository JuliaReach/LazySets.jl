@doc """
    ⊂(X::LazySet, Y::LazySet, [witness]::Union{Val,Bool}=Val(false))

Check whether a set is a strict subset of another set, and optionally compute a
witness.

### Input

- `X`       -- set
- `Y`       -- set
- `witness` -- (optional, default: `Val(false)`) compute a witness if activated
               (`Val(true)` or `true`)

### Output

* If the `witness` option is deactivated: `true` iff ``X ⊂ Y``
* If the `witness` option is activated:
  * `(true, v)` iff ``X ⊂ Y`` holds, witnessed by some ``v ∈ Y ∖ X``
  * `(false, v)` iff ``X ⊂ Y`` does not hold; if ``X = Y``, the witness is
    ``v = []``, and otherwise (``X ≠ Y``), the witness is some ``v ∈ X ∖ Y``

### Notes

The output type depends on the `witness` option. Hence, for type stability, pass
`witness` as a `Val`. A `Bool` is only type-stable if it is a constant that the
compiler can propagate (e.g., a literal `true`).

Strict inclusion is sometimes written as `⊊`. The following identity holds:

```math
    X ⊂ Y ⇔ X ⊆ Y ∧ Y ⊈ X
```

### Algorithm

The default implementation first checks inclusion of `X` in `Y` and then checks
noninclusion of `Y` in `X`:
"""
⊂(::LazySet, ::LazySet, ::Union{Val,Bool}=Val(false))
function ⊂ end
