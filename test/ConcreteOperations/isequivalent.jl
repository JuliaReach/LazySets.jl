using LazySets, Test
if !isdefined(@__MODULE__, Symbol("@tN"))
    macro tN(v)
        return v
    end
end

for N in @tN([Float64, Float32, Rational{Int}])
    # -- singletons --
    S = Singleton(N[1, 2])
    @test isequivalent(S, S)
    @test !isequivalent(S, Singleton(N[1, 1]))

    # -- singleton and zonotope --

    S = Singleton(N[1, 2])
    # same center and no generators
    Z = Zonotope(N[1, 2], Matrix{N}(undef, 2, 0))
    @test isequivalent(S, Z) && isequivalent(Z, S)
    # zero generators
    Z = Zonotope(N[1, 2], hcat(N[0, 0]))
    @test isequivalent(S, Z) && isequivalent(Z, S)
    # wrong center
    Z = Zonotope(N[2, 1], Matrix{N}(undef, 2, 0))
    @test !isequivalent(S, Z) && !isequivalent(Z, S)
    # nonzero generators
    Z = Zonotope(N[1, 2], hcat(N[1, 0]))
    @test !isequivalent(S, Z) && !isequivalent(Z, S)

    # -- witnesses --

    # equivalent sets
    for (X, Y) in ((S, S), (S, Zonotope(N[1, 2], hcat(N[0, 0]))),
                   (S, Hyperrectangle(N[1, 2], N[0, 0])),
                   (BallInf(N[1, 2], N(1)),
                    convert(HPolytope, BallInf(N[1, 2], N(1)))))
        for (Y1, Y2) in ((X, Y), (Y, X))
            res, w = isequivalent(Y1, Y2, Val(true))
            @test res && w isa Vector{N} && isempty(w)
        end
    end
    # non-equivalent sets
    B = BallInf(N[1, 2], N(1))
    for (X, Y) in ((S, Singleton(N[1, 1])), (S, Zonotope(N[2, 1], Matrix{N}(undef, 2, 0))),
                   (S, Zonotope(N[1, 2], hcat(N[1, 0]))), (S, Hyperrectangle(N[2, 1], N[0, 0])),
                   (S, Hyperrectangle(N[1, 2], N[0, 1])))
        for (Y1, Y2) in ((X, Y), (Y, X))
            res, w = isequivalent(Y1, Y2, Val(true))
            @test !res && w isa Vector{N} && (w ∈ Y1) != (w ∈ Y2)
        end
    end
    # tests with `HPolytope` (use LP solver)
    P = convert(HPolytope, B)
    P2 = convert(HPolytope, BallInf(N[1, 2], N(2)))  # inclusion in one direction only
    B2 = BallInf(N[5, 5], N(1))  # disjoint sets
    Pe = HPolytope([HalfSpace(N[1, 0], N(0)), HalfSpace(N[-1, 0], N(-1))])  # empty set
    # third entry: witness type is correct also without `Float64` (no LP witness)
    for (Y1, Y2, typed) in ((B, P2, false), (P2, B, false), (P, B2, false), (B2, P, true),
                            (Pe, P, false), (P, Pe, false))
        res, w = isequivalent(Y1, Y2, Val(true))
        @test !res && (w ∈ Y1) != (w ∈ Y2)
        if N == Float64 || typed
            @test w isa Vector{N}
        else
            @test_broken w isa Vector{N}  # TODO the LP witness is a `Vector{Float64}`
        end
    end
end
