"""
# Extended help

    constraints_list(C::Complement)

### Output

A list of linear constraints whose union represents the set. Note that this
deviates from the standard API of `constraints_list`, which returns constraints
whose *intersection* represents the set.

### Algorithm

The method requires that the list of constraints of the complemented set can be
obtained. Then, each constraint is complemented and returned in the output
vector.
"""
function constraints_list(C::Complement)
    # TODO the function name should probably change to be consistent with the API
    if !ispolyhedral(C.X)
        throw(ArgumentError("the constraints list of a complement is only available for the " *
                            "complement of a convex polyhedron"))
    end

    clist = constraints_list(C.X)
    out = similar(clist)
    @inbounds for (i, ci) in enumerate(clist)
        out[i] = complement(ci)
    end
    return out
end
