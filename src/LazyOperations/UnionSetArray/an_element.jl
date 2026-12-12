"""
# Extended help

    an_element(cup::UnionSetArray)

### Algorithm

We use `an_element` on the first nonempty wrapped set.
"""
function an_element(cup::UnionSetArray)
    for Xi in cup
        if !isempty(Xi)
            return an_element(Xi)
        end
    end
    return throw(ArgumentError("an empty set does not contain any element"))
end
