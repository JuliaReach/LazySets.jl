"""
# Extended help

    ρ(d::AbstractVector, em::ExponentialMap;
      [backend]=get_exponential_backend())

### Input

- `backend` -- (optional; default: `get_exponential_backend()`) exponentiation
               backend

### Notes

If ``E = \\exp(M)⋅X``, where ``M`` is a matrix and ``X`` is a set, it
follows that ``ρ(d, E) = ρ(\\exp(M)^T d, X)`` for any direction ``d``.
"""
@validate function ρ(d::AbstractVector, em::ExponentialMap;
                     backend=get_exponential_backend())
    N = promote_type(eltype(d), eltype(em))
    v = _expmv(backend, one(N), transpose(em.expmat.M), d)  # exp(M^T) * d
    return ρ(v, em.X)
end
