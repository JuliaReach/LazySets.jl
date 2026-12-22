"""
    constrained_dimensions(∅::EmptySet)

Return the indices in which an empty set is constrained.

### Input

- `∅` -- empty set

### Output

The range `1:n`, where `n` is the dimension of `∅`, as the empty set is constrained in every
dimension.
"""
function constrained_dimensions(∅::EmptySet)
    return 1:dim(∅)
end
