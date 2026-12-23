using LazySets: default_polyhedra_backend, dim
using LazySets.UniverseModule: Universe
using Polyhedra: hrep
import LazySets: polyhedron

function polyhedron(U::Universe; backend=default_polyhedra_backend(U))
    N = eltype(U)
    P = hrep(Matrix{N}(undef, 0, dim(U)), N[])
    return Polyhedra.polyhedron(P, backend)
end
