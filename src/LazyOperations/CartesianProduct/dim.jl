function dim(cp::CartesianProduct)
    return dim(cp.X) + dim(cp.Y)
end
