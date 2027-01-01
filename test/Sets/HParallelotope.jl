using LazySets, Test
using ReachabilityBase.Arrays: ispermutation
if !isdefined(@__MODULE__, Symbol("@tN"))
    macro tN(v)
        return v
    end
end

for N in @tN([Float64, Float32, Rational{Int}])
    # See [DreossiDP17; Example 6](@citet).
    D = N[-1 0 0; -1 -1 0; 0 0 -1]
    c = N[-0.80, -0.95, 0, 0.85, 1, 0]
    P = HParallelotope(D, c)

    # illegal input: empty set
    D2 = N[1 1; 0 1]
    c2 = N[5 // 2, 2, -4, -1]
    @test_throws ArgumentError HParallelotope(D2, c2)
    P2 = HParallelotope(D2, c2; check_consistency=false)
    @test isempty(convert(HPolyhedron, P2))

    # illegal input: unbounded set
    D2 = N[1 1; 1 1]
    c2 = N[1, 1, -1, -1]
    @test_throws ArgumentError HParallelotope(D2, c2)
    P2 = HParallelotope(D2, c2; check_consistency=false)
    @test !isbounded(convert(HPolyhedron, P2))

    # test getter functions
    @test directions(P) == D
    @test offset(P) == c
    @test dim(P) == 3

    # ispolyhedral
    @test ispolyhedral(P)

    # check constructor's size check
    @test_throws AssertionError HParallelotope(D, vcat(c, c))

    # test computation of the list of constraints
    @test constraints_list(P) == [HalfSpace(D[1, :], c[1]),
                                  HalfSpace(D[2, :], c[2]),
                                  HalfSpace(D[3, :], c[3]),
                                  HalfSpace(-D[1, :], c[4]),
                                  HalfSpace(-D[2, :], c[5]),
                                  HalfSpace(-D[3, :], c[6])]
    P3 = HParallelotope(zeros(N, 0, 0), zeros(N, 0); check_consistency=false)
    @test isempty(constraints_list(P3))

    P = HParallelotope(N[1 0; 0 1], N[1, 1, 1, 1])

    # test center
    c = center(P)
    @test c isa Vector{N} && c == N[0, 0]

    # test vertices functions
    @test base_vertex(P) == N[-1, -1]
    @test extremal_vertices(P) == [N[1, -1], N[-1, 1]]

    # test generators getters
    G = genmat(P)
    @test G isa Matrix{N} && G == N[1 0; 0 1]

    # emptiness
    @test !isempty(P)

    # volume
    @test volume(P) == N(4)

    # vertices list
    @test ispermutation(vertices_list(P),
                        [N[1, 1], N[1, -1], N[-1, 1], N[-1, -1]])

    # translate / translate!
    v = N[1, 2]
    D = N[1 1; 0 2]
    X = HParallelotope(D, N[1, 2, 3, 4])
    X2 = HParallelotope(D, N[4, 6, 0, 0])
    Y = translate(X, v)
    @test Y isa HParallelotope{N} && Y == X2
    @test center(Y) == center(X) + v
    @test X == HParallelotope(D, N[1, 2, 3, 4])
    Y = translate!(X, v)
    @test Y === X && X == X2
    @test_throws DimensionMismatch translate(X, N[1])
    @test_throws DimensionMismatch translate!(X, N[1])
end

for N in @tN([Float64, Float32])
    # rand
    @test rand(HParallelotope; N=N) isa HParallelotope{N}

    # conversion from zonotope
    Z = Zonotope(N[0, 0], N[1 0; 0 1])
    @test isequivalent(convert(HParallelotope, Z), HParallelotope(N[0 -1; 1 0], N[1, 1, 1, 1]))
    Z = Zonotope(N[0, 0], N[1 0 1; 0 1 1])
    @test_throws AssertionError convert(HParallelotope, Z)
end

for N in [Float64]
    P = HParallelotope(N[1 0; 0 1], N[1, 1, 1, 1])
    @test collect(generators(P)) == [N[1, 0], N[0, 1]]
end

@test !isoperationtype(HParallelotope)
