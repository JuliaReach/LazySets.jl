using LazySets, Test
@static if isdefined(Main, :IntervalBoxes)
    import IntervalBoxes
end
if !isdefined(@__MODULE__, Symbol("@tN"))
    macro tN(v)
        return v
    end
end

for N in @tN([Float64, Float32, Rational{Int}])
    # interval in union of intervals
    X = Interval(N(0), N(1))

    # included
    YU = Interval(N(1 // 2), N(2)) ∪ Interval(N(0), N(2 // 3))
    YU_hr = convert(Hyperrectangle, YU.X) ∪ convert(Hyperrectangle, YU.Y)
    Yarr = UnionSetArray([YU.X, YU.Y])
    for Y in [YU, YU_hr, Yarr]
        res, w = ⊆(X, Y, true)
        @test X ⊆ Y && res && w == N[]
    end

    # not included
    YU = Interval(N(1 // 2), N(5 // 6)) ∪ Interval(N(0), N(1 // 3))
    YU_hr = convert(Hyperrectangle, YU.X) ∪ convert(Hyperrectangle, YU.Y)
    Yarr = UnionSetArray([YU.X, YU.Y])
    for Y in [YU, YU_hr, Yarr]
        res, w = ⊆(X, Y, true)
        @test !(X ⊆ Y) && !res && w ∈ X && w ∉ Y
    end
    # witness between the first set and a distant second set
    for Y in [Interval(N(-1), N(1 // 2)) ∪ Interval(N(5), N(6)),
              UnionSetArray([Interval(N(-1), N(1 // 2)), Interval(N(5), N(6))])]
        res, w = ⊆(X, Y, true)
        @test !(X ⊆ Y) && !res && w ∈ X && w ∉ Y
    end
    # union with a nonconvex set
    Y = Interval(N(0), N(1)) ∪ UnionSetArray([Interval(N(0), N(1)), Interval(N(2), N(3))])
    @test_throws ArgumentError X ⊆ Y

    # interval with union of unbounded sets
    X = Interval(N(1), N(3))
    for H in (HalfSpace(N[1], N(2)), HalfSpace(N[-1], N(-2)))
        U = UnionSetArray([H])
        res, w = ⊆(X, U, true)
        @test !(X ⊆ U) && !res && w ∈ X && w ∉ U
    end
    X = Interval(N(1), N(2))
    for H in (HalfSpace(N[1], N(2)), HalfSpace(N[-1], N(-1)))
        U = UnionSetArray([H])
        res, w = ⊆(X, U, true)
        @test X ⊆ U && res && w == N[]
    end
    for Y in (Universe{N}(1), Line(N[0], N[1]))
        U = UnionSetArray([Interval(N(5), N(6)), Y])
        res, w = ⊆(X, U, true)
        @test X ⊆ U && res && w == N[]
    end

    # AbstractZonotope in AbstractHyperrectangle
    Z = Zonotope(N[0, 0], N[1 1; -1 1])
    H = Hyperrectangle(; low=N[-2, -2], high=N[2, 2])
    @test Z ⊆ H
    res, w = ⊆(Z, H, true)
    @test res && w isa Vector{N} && isempty(w)
    H = Hyperrectangle(; low=N[-2, -2], high=N[2, 0])
    @test !(Z ⊆ H)
    res, w = ⊆(Z, H, true)
    @test !res && w isa Vector{N} && w ∈ Z && w ∉ H

    if isdefined(@__MODULE__, :IntervalBoxes)
        B = Hyperrectangle(N[0, 0], N[1, 1])
        U = UnionSetArray([Hyperrectangle(N[0, 1], N[3, 1]), Hyperrectangle(N[0, -1], N[3, 1])])
        res, w = ⊆(B, U, true)
        @test B ⊆ U && res && w == N[]
        U = UnionSetArray([Hyperrectangle(N[0, 1], N[3, 1]), Hyperrectangle(N[3, -1], N[3, 1])])
        res, w = ⊆(B, U, true)
        @test !(B ⊆ U) && !res && w ∈ B && w ∉ U
    end

    # polytope in union of polytopes
    P = VPolytope([N[3 // 2, 0], [0, 3 // 2], [-3 // 2, 0], [0, -3 // 2]])
    U = UnionSetArray([convert(VPolytope, Hyperrectangle(N[0, 0], N[1, 1]))])
    @test !(P ⊆ U)
    res, w = ⊆(P, U, true)
    @test !res && w ∈ P
    @test_broken w ∉ U  # TODO implement `_an_element_interior`
    if N == Float64
        @test w isa Vector{N}
    else
        @test w isa Vector{Float64}
    end
    # keyword arguments
    U = UnionSetArray([BallInf(N[0, 0], N(1)), BallInf(N[3, 0], N(1))])
    P = VPolytope([N[0, 0], N[1, 0], N[0, 1]])
    L = LineSegment(N[0, 0], N[1, 1])
    for X in (P, L)
        @test ⊆(X, U; filter_redundant_sets=false)
    end
    @test ⊆(P, U; algorithm="vertices")

    # polytope or line segment in nonconvex set
    Pnc = Polygon([N[0, 0], N[2, 0], N[2, 2], N[1, 1 // 2], N[0, 2]])
    @test_throws ArgumentError P ⊆ Pnc
    @test_throws ArgumentError L ⊆ Pnc

    # nonconvex set in polyhedron
    Pnc = Polygon([N[0, 0], N[0, 2], N[2, 2], N[2, 0], N[1, 1]])
    P = HPolyhedron([HalfSpace(N[1, 0], N(3)), HalfSpace(N[-1, 0], N(0)),
                     HalfSpace(N[0, 1], N(3)), HalfSpace(N[0, -1], N(0))])
    res, w = ⊆(Pnc, P, true)
    @test Pnc ⊆ P && res && w == N[]
    P = HPolyhedron([HalfSpace(N[1, 0], N(1)), HalfSpace(N[-1, 0], N(0)),
                     HalfSpace(N[0, 1], N(1)), HalfSpace(N[0, -1], N(0))])
    @test !(Pnc ⊆ P)
    @test_throws ArgumentError issubset(Pnc, P, true)  # not implemented; parser requires `issubset`

    # zonotope in polyhedron
    Z = Zonotope(N[1, 1], N[1 0; 0 1])
    P = HPolyhedron([HalfSpace(N[1, 0], N(3)), HalfSpace(N[-1, 0], N(0)),
                     HalfSpace(N[0, 1], N(3)), HalfSpace(N[0, -1], N(0))])
    res, w = ⊆(Z, P, true)
    @test Z ⊆ P && res && w == N[]
    P = HPolyhedron([HalfSpace(N[1, 0], N(1)), HalfSpace(N[-1, 0], N(0)),
                     HalfSpace(N[0, 1], N(3)), HalfSpace(N[0, -1], N(0))])
    res, w = ⊆(Z, P, true)
    @test !(Z ⊆ P) && !res && w isa Vector{N} && w ∈ Z && w ∉ P
    # corner case: no generator
    Z = Zonotope(N[2], zeros(N, 1, 0))
    P = convert(HPolytope, Interval(N(1), N(3)))
    @test Z ⊆ P

    # AbstractSingleton in LazySet
    S = Singleton(N[2, -1])
    P = VPolygon([N[2, -1]])
    @test S ⊆ P
    res, w = ⊆(S, P, true)
    @test res && w isa Vector{N} && w == N[]
    P = VPolygon([N[3, 1]])
    @test S ⊈ P
    res, w = ⊆(S, P, true)
    @test !res && w isa Vector{N} && w ∈ S && w ∉ P
end

for N in [Float64]
    # rounding error
    Z = Zonotope([-8.0, 8.0],
                 [-1.0000000000000002 0.7000000000000002;
                  1.0000000000000002 -0.7000000000000002])
    L = LineSegment([-9.7, 9.7], [-6.3, 6.3])
    @test Z ⊆ L

    # ball in singleton with approximately equal centers
    B = Ballp(N(3), N[0, 1e-15], N(1))
    res, w = ⊆(B, Singleton(N[0, 0]), true)
    @test !(B ⊆ Singleton(N[0, 0])) && !res && w ∈ B && !isapprox(w, N[0, 0])
end
