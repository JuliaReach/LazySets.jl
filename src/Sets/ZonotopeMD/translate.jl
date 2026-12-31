@validate function translate(Z::ZonotopeMD, v::AbstractVector)
    return ZonotopeMD(Z.center .+ v, Z.M, Z.d)
end

@validate function translate!(Z::ZonotopeMD, v::AbstractVector)
    Z.center .+= v
    return Z
end
