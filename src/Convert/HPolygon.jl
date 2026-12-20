"""
    convert(::Type{HPolygon}, X::LazySet; [check_boundedness]::Bool=true,
            prune::Bool=true)

Convert a two-dimensional polytopic set to a polygon in constraint
representation.

### Input

- `HPolygon`          -- target type
- `X`                 -- two-dimensional polytopic set
- `check_boundedness` -- (optional, default `!isboundedtype(typeof(X))`) if
                         `true` check whether the set `X` is bounded before
                         creating the polygon
- `prune`             -- (optional, default: `true`) flag for removing redundant
                         constraints in the end

### Output

A polygon in constraint representation.

### Algorithm

We compute the list of constraints of `X`, then instantiate the polygon.
"""
function convert(::Type{HPolygon}, X::LazySet;
                 check_boundedness::Bool=!isboundedtype(typeof(X)),
                 prune::Bool=true)
    @assert dim(X) == 2 "set must be two-dimensional for conversion, but it " *
                        "has dimension $(dim(X))"
    if check_boundedness && !isbounded(X)
        throw(ArgumentError("expected a bounded set for conversion to `HPolygon`"))
    end
    return HPolygon(constraints_list(X); prune=prune)
end

"""
    convert(::Type{HPolygon}, P::VPolygon)

Convert a polygon in vertex representation to a polygon in constraint
representation.

### Input

- `HPolygon` -- target type
- `P`        -- polygon in vertex representation

### Output

A polygon in constraint representation.
"""
function convert(::Type{HPolygon}, P::VPolygon)
    return VPolygonModule.tohrep(P)
end

"""
    convert(::Type{HPolygon}, L::LineSegment{N}) where {N}

Convert a line segment to a polygon in constraint representation.

### Input

- `HPolygon` -- target type
- `L`        -- line segment
- `prune`    -- (optional, default: `false`) flag for removing redundant
                constraints in the end
### Output

A flat polygon in constraint representation with the minimal number of
constraints (four).
"""
function convert(::Type{HPolygon}, L::LineSegment{N}) where {N}
    H = HPolygon{N}()
    c = halfspace_left(L.p, L.q)
    addconstraint!(H, c; prune=false)
    addconstraint!(H, HalfSpace(-c.a, -c.b); prune=false)
    line_dir = L.q - L.p
    c = HalfSpace(line_dir, dot(L.q, line_dir))
    addconstraint!(H, c; prune=false)
    line_dir = -line_dir
    addconstraint!(H, HalfSpace(line_dir, dot(L.p, line_dir)); prune=false)
    return H
end
