"""
    implementing_sets(op::Function;
                      signature::Tuple{Vector{Type}, Int}=(Type[], 1),
                      type_args=Float64, binary::Bool=false)

Compute a dictionary containing information about availability of (unary or
binary) concrete set operations.

### Input

- `op`        -- set operation (respectively its `Function` object)
- `signature` -- (optional, default: `Type[]`) the type signature of the
                 function without the `LazySet` type(s) (see also the `index`
                 option and the `Examples` section below)
- `index`     -- (optional, default: `1`) index of the set type in the signature
                 in the unary case (see the `binary` option)
- `type_args` -- (optional, default: `Float64`) type arguments added to the
                 `LazySet`(s) when searching for available methods; valid
                 inputs are a type or `nothing`, and in the unary case (see the
                 `binary` option) it can also be a list of types
- `binary`    -- (optional, default: `false`) flag indicating whether `op` is a
                 binary function (`true`) or a unary function (`false`)

### Output

A dictionary with three keys each mapping to a list:
- `"available"` -- This list contains all set types such that there exists an
                   implementation of `op`.
- `"missing"`   -- This list contains all set types such that there does not
                   exist an implementation of `op`. Note that this is the
                   complement of the `"available"` list.
- `"specific"`  -- This list contains all set types such that there exists a
                   type-specific implementation. Note that those set types also
                   occur in the `"available"` list.

In the unary case, the lists contain set types.
In the binary case, the lists contain pairs of set types.

### Examples

`shape_matrix` is only available for ellipsoids.

```jldoctest implementing_sets
julia> using LazySets: implementing_sets

julia> dict = implementing_sets(shape_matrix);

julia> dict["available"]
1-element Vector{Type}:
 Ellipsoid
```

Every convex set type implements the function `σ`.

```jldoctest implementing_sets
julia> dict = implementing_sets(σ; signature=Type[AbstractVector], index=2);

julia> dict["missing"]
6-element Vector{Type}:
 Complement
 DensePolynomialZonotope
 ExactSum
 QuadraticMap
 SimpleSparsePolynomialZonotope
 SparsePolynomialZonotope
```

Some operations are not available for sets with rational numbers.

```jldoctest implementing_sets
julia> N = Rational{Int};

julia> dict = implementing_sets(σ; signature=Type[AbstractVector{N}], index=2, type_args=N);

julia> Ball2 ∈ dict["missing"]
true
```

For binary functions, the dictionary contains pairs of set types.
This check takes several seconds because it considers all possible set-type
combinations.

```jldoctest implementing_sets
julia> dict = LazySets.implementing_sets(convex_hull; binary=true);

julia> (HPolytope, HPolytope) ∈ dict["available"]
true
```
"""
function implementing_sets(op::Function;
                           signature::Vector{Type}=Type[],
                           index::Int=1,
                           type_args=Float64,
                           binary::Bool=false)
    function get_unary_dict()
        return Dict{String,Vector{Type}}("available" => Vector{Type}(),
                                         "missing" => Vector{Type}(),
                                         "specific" => Vector{Type}())
    end

    if !binary
        # unary case
        dict = get_unary_dict()
        _implementing_sets_unary!(dict, op, signature, index, type_args)
        return dict
    end

    # binary case by considering all set types as second argument
    binary_dict = Dict{String,Vector{Tuple{Type,Type}}}("available" => Vector{Tuple{Type,Type}}(),
                                                        "missing" => Vector{Tuple{Type,Type}}(),
                                                        "specific" => Vector{Tuple{Type,Type}}())
    signature_copy = copy(signature)
    insert!(signature_copy, 1, LazySet)  # insert a dummy type
    for set_type in subtypes(LazySet, true)
        augmented_set_type = set_type
        try
            if type_args isa Type
                augmented_set_type = set_type{type_args}
            else
                @assert isnothing(type_args) "for binary functions, " *
                                             "`type_args` must not be a list"
            end
        catch e
            # type combination not available
            push!(binary_dict["missing"], (set_type, LazySet))
            continue
        end
        signature_copy[1] = augmented_set_type  # replace dummy type
        unary_dict = get_unary_dict()
        _implementing_sets_unary!(unary_dict, op, signature_copy, 1, type_args)

        # create pairs
        for key in ["available", "missing", "specific"]
            i = 1
            for other_set_type in unary_dict[key]
                push!(binary_dict[key], (set_type, other_set_type))
                i += 1
            end
        end
    end
    return binary_dict
end

function _implementing_sets_unary!(dict, op, signature, index, type_args)
    function create_type_tuple(given_type)
        if isempty(signature)
            return Tuple{given_type}
        end
        # create dynamic tuple
        new_signature = copy(signature)
        insert!(new_signature, index, given_type)
        return Tuple{new_signature...}
    end

    for set_type in subtypes(LazySet, true)
        augmented_set_type = set_type
        try
            if type_args isa Type
                augmented_set_type = set_type{type_args}
            elseif !isnothing(type_args)
                augmented_set_type = set_type{type_args...}
            end
        catch e
            # type combination not available
            push!(dict["missing"], set_type)
            continue
        end
        tuple_set_type = create_type_tuple(augmented_set_type)
        if !hasmethod(op, tuple_set_type)
            # implementation not available
            push!(dict["missing"], set_type)
            continue
        end
        # implementation available
        push!(dict["available"], set_type)

        # check if there is a type-specific method
        super_type = supertype(augmented_set_type)
        tuple_super_type = create_type_tuple(super_type)
        if !hasmethod(op, tuple_super_type)
            continue
        end
        method_set_type = which(op, tuple_set_type)
        method_super_type = which(op, tuple_super_type)
        if method_set_type != method_super_type
            push!(dict["specific"], set_type)
        end
    end
end

# if `condition` return `(result, N[])`, otherwise return `result`
# where `N` is the common numeric type of `X` and `Y`
@inline function _witness_result_empty(::Val{true}, result, X, Y)
    N = promote_type(eltype(X), eltype(Y))
    return (result, N[])
end
@inline _witness_result_empty(::Val{false}, result, X, Y) = result
# TODO `Bool` version; remove when not needed anymore
@inline function _witness_result_empty(condition::Bool, result, X, Y)
    if condition
        N = promote_type(eltype(X), eltype(Y))
        return (result, N[])
    end
    return result
end

# if `condition` return `(result, N[])`, otherwise return `result`
@inline _witness_result_empty(::Val{true}, result, N::Type) = (result, N[])
@inline _witness_result_empty(::Val{false}, result, ::Type) = result
# TODO `Bool` version; remove when not needed anymore
@inline function _witness_result_empty(condition::Bool, result, N::Type)
    return condition ? (result, N[]) : result
end

# if `condition`:
#    if `result`, return `(result, N[])`,
#    if `!result`, return `(result, witnessFalse)`,
# otherwise return `result`
# where `N` is the common numeric type of `X` and `Y`
@inline function _witness_result_empty(condition::Val, result::Bool, X, Y, witnessFalse)
    if result
        return _witness_result_empty(condition, result, X, Y)
    else
        return _witness_result(condition, result, witnessFalse)
    end
end
# TODO `Bool` version; remove when not needed anymore
@inline function _witness_result_empty(condition::Bool, result::Bool, X, Y,
                                       witnessFalse)
    if result
        return _witness_result_empty(condition, result, X, Y)
    else
        return _witness_result(condition, result, witnessFalse)
    end
end

# if `condition` return `(result, witness)`, otherwise return `result`
@inline _witness_result(::Val{true}, result, witness) = (result, witness)
@inline _witness_result(::Val{false}, result, witness) = result
# TODO `Bool` version; remove when not needed anymore
@inline function _witness_result(condition::Bool, result, witness)
    return condition ? (result, witness) : result
end

# internal function; defined here due to dependency in submodules
function _intersection_line2d end

# version of `_intersection_line2d` that is expected to result in a point
function _intersection_line2d_point(c1, c2)
    cap = _intersection_line2d(c1, c2)
    @assert cap isa Singleton "the polygon constraints do not intersect"
    return center(cap)
end

# internal functions; defined here due to dependency in submodules
function _minkowski_sum_hrep_preprocess end
function _minkowski_sum_vrep_2d end
function _minkowski_sum_vrep_nd end

_to_colVector(M::AbstractMatrix) = convert(Vector, [M[:, j] for j in axes(M, 2)])
_to_colVector(M::Matrix) = [M[:, j] for j in axes(M, 2)]

# sum of two support-function values
# A value `-Inf` means that the corresponding set is empty, and then the sum is
# `-Inf` (even if the other value is `Inf`, for which `+` would give `NaN`).
function _add_ρ(a, b)
    T = promote_type(typeof(a), typeof(b))
    return (a == -Inf || b == -Inf) ? T(-Inf) : T(a + b)
end
