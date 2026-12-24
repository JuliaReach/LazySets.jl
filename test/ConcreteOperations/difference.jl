using LazySets, Test
using ReachabilityBase.Comparison: isidentical
if !isdefined(@__MODULE__, Symbol("@tN"))
    macro tN(v)
        return v
    end
end

for N in @tN([Float64, Float32, Rational{Int}])
    # interval \ half-space
    x = Interval(N(1), N(3))  # lower bound not at the origin
    @test_throws DimensionMismatch difference(x, HalfSpace(N[1, 0], N(0)))
    # upper bound `x ≤ h`: cut, empty, no effect (also at the boundary)
    @test isidentical(difference(x, HalfSpace(N[1], N(2))), Interval(N(2), N(3)))
    @test isidentical(difference(x, HalfSpace(N[2], N(4))), Interval(N(2), N(3)))  # non-normalized
    for h in (N(3), N(4))
        @test isidentical(difference(x, HalfSpace(N[1], h)), EmptySet{N}(1))
    end
    for h in (N(0), N(1))
        @test isidentical(difference(x, HalfSpace(N[1], h)), x)
    end
    # lower bound `x ≥ l`: cut, empty, no effect (also at the boundary)
    @test isidentical(difference(x, HalfSpace(N[-1], N(-2))), Interval(N(1), N(2)))
    for l in (N(1), N(0))
        @test isidentical(difference(x, HalfSpace(N[-1], -l)), EmptySet{N}(1))
    end
    for l in (N(3), N(4))
        @test isidentical(difference(x, HalfSpace(N[-1], -l)), x)
    end
    # promotion
    for H in (HalfSpace(BigFloat[1], BigFloat(3)), HalfSpace(BigFloat[-1], BigFloat(-1)))
        @test isidentical(difference(x, H), EmptySet{BigFloat}(1))
    end
    @test isidentical(difference(x, HalfSpace(BigFloat[1], BigFloat(2))),
                      Interval(BigFloat(2), BigFloat(3)))

    # polyhedron \ polyhedron
    P = VPolygon([N[-1, 0], N[1, 0], N[0, 2]])
    Q = VPolygon([N[0, 1], N[2, 2], N[1, 4]])
    R = difference(P, Q)
    # hard to test -> only sufficient test for result of implementation
    @test eltype(R) == N
    @test R == UnionSetArray([HPolytope(HalfSpace[HalfSpace(N[2, 1], N(2)),
                                                  HalfSpace(N[-2, 1], N(2)),
                                                  HalfSpace(N[0, -2], N(0)),
                                                  HalfSpace(N[3, -1], N(-1))]),
                              HPolytope(HalfSpace[HalfSpace(N[2, 1], N(2)),
                                                  HalfSpace(N[-1, 2], N(2)),
                                                  HalfSpace(N[-3, 1], N(1)),
                                                  HalfSpace(N[0, -2], N(0))])])
end
