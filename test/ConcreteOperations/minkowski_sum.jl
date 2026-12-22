using LazySets, Test
@static if isdefined(Main, :CDDLib)
    import CDDLib
end
@static if isdefined(Main, :IntervalMatrices)
    import IntervalMatrices
end
@static if isdefined(Main, :Polyhedra)
    import Polyhedra
end
if !isdefined(@__MODULE__, Symbol("@tN"))
    macro tN(v)
        return v
    end
end

for N in @tN([Float64, Float32, Rational{Int}])
    X = Interval(N(1), N(2))
    Y = X + X
    @static if isdefined(@__MODULE__, :Polyhedra) && isdefined(@__MODULE__, :CDDLib)
        minkowski_sum(X, Y)
        minkowski_sum(X, Y; algorithm=Polyhedra.FourierMotzkin())

        # polytopes in 3D
        B = BallInf(zeros(N, 3), N(1))
        R = minkowski_sum(convert(VPolytope, B), convert(HPolytope, B))
        @test R isa HPolytope && isequivalent(R, BallInf(zeros(N, 3), N(2)))

        if N == Float64
            # polyhedra with explicit backend
            P = HPolyhedron([HalfSpace(N[1, 0], N(1))])
            Q = convert(HPolytope, BallInf(N[0, 0], N(1)))
            R = minkowski_sum(P, Q; backend=CDDLib.Library())
            H = HalfSpace(N[1, 0], N(2))
            @test R isa HPolyhedron{N} && R ⊆ H && H ⊆ R
        end
    end

    for B in (Ball1, BallInf)
        B1 = B(N[1, 2], N(3))
        B2 = B(N[4, 5], N(6))
        @test minkowski_sum(B1, B2) == B(N[5, 7], N(9))
    end

    H1 = Hyperrectangle(N[1, 2], N[3, 4])
    H2 = Hyperrectangle(N[5, 6], N[7, 8])
    @test minkowski_sum(H1, H2) == Hyperrectangle(N[6, 8], N[10, 12])
    SPZ = convert(SparsePolynomialZonotope, H1)
    # SPZ + Z
    P = SPZ
    P2 = minkowski_sum(P, H2)
    @test indexvector(P2) == indexvector(SPZ)
    # equality is not required but approximates the equivalence check
    @test P2 ==
          SparsePolynomialZonotope(N[6, 8], zeros(N, 2, 0), N[3 0 7 0; 0 4 0 8], zeros(Int, 0, 0),
                                   Int[])
    P2 = minkowski_sum(H1, convert(SparsePolynomialZonotope, H2))
    @test P2 ==
          SparsePolynomialZonotope(N[6, 8], zeros(N, 2, 0), N[7 0 3 0; 0 8 0 4], zeros(Int, 0, 0),
                                   Int[])
    # SSPZ + Z
    P = convert(SimpleSparsePolynomialZonotope, SPZ)
    P2 = minkowski_sum(P, H2)
    # equality is not required but approximates the equivalence check
    @test P2 == SparsePolynomialZonotope(N[6, 8], N[3 0; 0 4], N[7 0; 0 8], [1 0; 0 1], 1:2)
    P2 = minkowski_sum(H1, convert(SparsePolynomialZonotope, H2))
    @test P2 ==
          SparsePolynomialZonotope(N[6, 8], zeros(N, 2, 0), N[7 0 3 0; 0 8 0 4], zeros(Int, 0, 0),
                                   Int[])
end

for N in @tN([Float64, Float32])
    B1 = Ball2(N[1, 2], N(3))
    B2 = Ball2(N[4, 5], N(6))
    @test minkowski_sum(B1, B2) == Ball2(N[5, 7], N(9))

    B1 = Ballp(N(3), N[1, 2], N(3))
    B2 = Ballp(N(3), N[4, 5], N(6))
    @test minkowski_sum(B1, B2) == Ballp(N(3), N[5, 7], N(9))

    @static if isdefined(@__MODULE__, :IntervalMatrices)
        using IntervalMatrices: IntervalMatrix

        MZ = MatrixZonotope(N[-1 -4; 4 -1], [N[0.1 0.1; 0.1 0.1]])
        IM = overapproximate(MZ, IntervalMatrix)
        @test minkowski_sum(MZ, IM) == minkowski_sum(MZ, convert(MatrixZonotope, IM))
    end
end
