function volume(cp::CartesianProduct)
    return volume(cp.X) * volume(cp.Y)
end
