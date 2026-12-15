function volume(cpa::CartesianProductArray)
    return prod(volume, array(cpa))
end
