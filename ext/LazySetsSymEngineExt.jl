module LazySetsSymEngineExt

using LazySets: LazySet
using LazySets: are_assertions_enabled, @assert  # for using `@assert` switch
import SymEngine
using SymEngine: Basic, subs
import SymEngine: free_symbols

include("SymEngine/HalfSpaceExt.jl")
include("SymEngine/HyperplaneExt.jl")

"""
   _is_linear_combination(L::Basic)

Determine whether the expression `L` is a linear combination of its symbols.

### Input

- `L` -- expression

### Output

`true` if `L` is a linear combination or false otherwise.

### Examples

```jldoctest
julia> using LazySets

julia> import SymEngine

julia> LazySetsSymEngineExt = Base.get_extension(LazySets, :LazySetsSymEngineExt);

julia> using .LazySetsSymEngineExt: _is_linear_combination

julia> _is_linear_combination(:(2*x1 - 4))
true

julia> _is_linear_combination(:(6.1 - 5.3*f - 0.1*g))
true

julia> _is_linear_combination(:(2*x1^2))
false

julia> _is_linear_combination(:(x1^2 - 4*x2 + x3 + 2))
false
```
"""
function _is_linear_combination(L::Basic)
    return all(isempty.(free_symbols.(diff.(L, SymEngine.free_symbols(L)))))
end

_is_linear_combination(L::Expr) = _is_linear_combination(convert(Basic, L))

@doc """
    free_symbols(expr::Expr, set_type::Type{<:LazySet})

Return the free symbols in an expression that represents a given set type.

### Input

- `expr` -- symbolic expression

### Output

A list of symbols, in the form of SymEngine `Basic` objects.

### Examples

```jldoctest
julia> using LazySets

julia> import SymEngine

julia> LazySetsSymEngineExt = Base.get_extension(LazySets, :LazySetsSymEngineExt);

julia> using .LazySetsSymEngineExt: free_symbols

julia> free_symbols(:(x1 <= -0.03), HalfSpace)
1-element Vector{SymEngine.Basic}:
 x1

julia> free_symbols(:(x1 + x2 <= 2*x4 + 6), HalfSpace)
3-element Vector{SymEngine.Basic}:
 x2
 x1
 x4
```
"""
free_symbols(::Expr, ::Type{<:LazySet})

# parse `a` and `b` from `a1 x1 + ... + an xn + K [cmp] 0` for [cmp] in {<, <=, =, >, >=}
function _parse_linear_expression(linexpr::Basic, vars::Vector{Basic}, N)
    if isempty(vars)
        vars = SymEngine.free_symbols(linexpr)
    end
    b = subs(linexpr, [vi => zero(N) for vi in vars]...)
    a = convert(Basic, linexpr - b)

    # convert to correct numeric type
    a = convert(Vector{N}, diff.(a, vars))
    b = convert(N, b)

    return a, b
end

# Note: this convenience function is not used anywhere
function _free_symbols(expr::Expr)
    if _ishyperplanar(expr)
        return free_symbols(expr, Hyperplane)
    elseif _ishalfspace(expr)
        return free_symbols(expr, HalfSpace)
    else
        throw(ArgumentError("the `free_symbols` method for the expression $expr is not implemented"))
    end
end

end  # module
