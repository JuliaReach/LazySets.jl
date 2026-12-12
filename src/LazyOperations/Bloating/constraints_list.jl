"""
# Extended help

    constraints_list(B::Bloating)

### Notes

The constraints list is only available for non-negative bloating in the `p`-norm
for ``p = 1`` or ``p = ∞`` and if `constraints_list` is available for the
unbloated set.

### Algorithm

We call `constraints_list` on the lazy Minkowski sum with the bloating ball.
"""
function constraints_list(B::Bloating)
    if !ispolyhedral(B)
        throw(ArgumentError("the constraints list is only available for polyhedral bloating " *
                            "(which requires a polyhedral base set and the 1-norm or the " *
                            "infinity norm)"))
    end
    if B.ε < 0
        throw(ArgumentError("computing the constraints list of a negatively " *
                            "bloated set is not supported"))
    end

    MS = MinkowskiSum(B.X, _bloating_ball(B))
    @assert MS isa MinkowskiSum || MS isa ZeroSet "MinkowskiSum should not be empty"
    return constraints_list(MS)
end
