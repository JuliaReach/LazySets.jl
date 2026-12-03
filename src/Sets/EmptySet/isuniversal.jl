function isuniversal(∅::EmptySet{N}, ::Val{W}=Val(false)) where {N,W}
    return W ? (false, zeros(N, dim(∅))) : false
end
