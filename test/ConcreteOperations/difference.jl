using LazySets, Test
using ReachabilityBase.Comparison: isidentical
@static if isdefined(Main, :IntervalBoxes)
    import IntervalBoxes
end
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

    # hyperrectangle \ hyperrectangle in 1D (computed directly)
    H(l, h) = Hyperrectangle(; low=N[l], high=N[h])
    U(Hs...) = UnionSetArray([Hs...])
    X = H(0, 4)
    @test_throws DimensionMismatch difference(X, Hyperrectangle(N[0, 0], N[1, 1]))
    for (Y, Z) in ((H(5, 6), U(X)),  # disjoint on the right
                   (H(-3, -1), U(X)),  # disjoint on the left
                   (H(4, 6), U(X)),  # touching
                   (H(3, 6), U(H(0, 3))),  # overlapping on the right
                   (H(-1, 1), U(H(1, 4))),  # overlapping on the left
                   (H(1, 2), U(H(0, 1), H(2, 4))),  # inside
                   (H(1, 1), U(H(0, 1), H(1, 4))),  # single point inside
                   (BallInf(N[2], N(1)), U(H(0, 1), H(3, 4))),  # other set type
                   (Interval(N(1), N(2)), U(H(0, 1), H(2, 4))),  # interval
                   (X, EmptySet{N}(1)),  # equal
                   (H(-1, 5), EmptySet{N}(1)))  # covering
        @test isidentical(difference(X, Y), Z)
    end
    @test isidentical(difference(Interval(N(0), N(4)), BallInf(N[2], N(1))),
                      U(H(0, 1), H(3, 4)))
    # promotion
    Hb(l, h) = Hyperrectangle(; low=BigFloat[l], high=BigFloat[h])
    @test isidentical(difference(X, Hb(1, 2)),
                      UnionSetArray([Hb(0, 1), Hb(2, 4)]))
    @test isidentical(difference(Hb(0, 4), H(1, 2)),
                      UnionSetArray([Hb(0, 1), Hb(2, 4)]))
    @test isidentical(difference(X, Hb(-1, 5)), EmptySet{BigFloat}(1))

    # hyperrectangle \ hyperrectangle in higher dimension (requires IntervalBoxes)
    @static if isdefined(@__MODULE__, :IntervalBoxes)
        X = Hyperrectangle(N[0, 0], N[1, 1])
        @test isidentical(difference(X, X), EmptySet{N}(2))
        # promotion
        Xb = Hyperrectangle(BigFloat[0, 0], BigFloat[2, 2])
        @test isidentical(difference(X, Xb), EmptySet{BigFloat}(2))
        Y = difference(Xb, X)
        @test Y isa UnionSetArray{BigFloat} && all(Z -> Z ⊆ Xb && !(Z ⊆ X), array(Y))
        Y = difference(X, Hyperrectangle(BigFloat[2, 0], BigFloat[2, 2]))
        @test Y isa UnionSetArray{BigFloat} && length(array(Y)) == 1 &&
              low(array(Y)[1]) == [-1, -1] && high(array(Y)[1]) == [0, 1]
    end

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
