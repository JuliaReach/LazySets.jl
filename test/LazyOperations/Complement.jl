using LazySets, Test
if !isdefined(@__MODULE__, Symbol("@tN"))
    macro tN(v)
        return v
    end
end

for N in @tN([Float64, Float32, Rational{Int}])
    B1 = BallInf(N[0, 0], N(1))
    B2 = BallInf(N[4, -4], N(1))
    B3 = BallInf(N[1, -1], N(1))
    C = Complement(B1)

    # double-complement is the identity
    @test Complement(C) == B1

    # dimension
    @test dim(C) == 2

    # isoperationtype
    @test isoperationtype(typeof(C))

    # membership
    @test N[1, 1] ∉ C && N[2, 2] ∈ C

    # emptiness
    @test !isempty(C) && isempty(Complement(Universe(2)))

    # inclusion
    subset, point = ⊆(B2, C, true)
    @test B2 ⊆ C && subset && point == N[]
    for X in [B1, B3]
        subset, point = ⊆(X, C, true)
        @test X ⊈ C && !subset && point ∈ X && point ∉ C
    end

    # isdisjoint
    for X in [B2, B3]
        res, w = isdisjoint(X, C, true)
        @test !isdisjoint(X, C) && !res && w ∈ X && w ∈ C
        res, w = isdisjoint(C, X, true)
        @test !isdisjoint(C, X) && !res && w ∈ X && w ∈ C
    end
    res, w = isdisjoint(B1, C, true)
    @test isdisjoint(B1, C) && res && w == N[]
    res, w = isdisjoint(C, B1, true)
    @test isdisjoint(C, B1) && res && w == N[]

    # test convexity from the type
    for X in (Universe{N}(2), EmptySet{N}(2), HalfSpace(N[1], N(0)))
        @test isconvex(X)
        @test isconvextype(typeof(Complement(X)))
    end
    for X in [Complement(Interval(N(0), N(1)))]
        @test !isconvex(X)
        @test !isconvextype(typeof(X))
    end

    # ispolyhedral
    @test ispolyhedral(Complement(EmptySet{N}(2)))
    @test ispolyhedral(Complement(HalfSpace(N[1], N(0))))
    @test !ispolyhedral(Complement(Universe{N}(2)))

    # concrete complement
    H = HalfSpace(N[1, 0], N(1)) # x <= 1
    @test complement(H) == HalfSpace(N[-1, 0], N(-1))
    @test constraints_list(Complement(H)) == [HalfSpace(N[-1, 0], N(-1))]
    if N <: AbstractFloat
        @test_throws ArgumentError constraints_list(Complement(Ball2(N[0, 0], N(1))))
    end

    # concretize
    @test concretize(Complement(H)) == HalfSpace(N[-1, 0], N(-1))

    # boundedness
    @test isboundedtype(typeof(Complement(Universe{N}(2))))
    @test !isboundedtype(typeof(Complement(EmptySet{N}(2))))

    # translate
    v = N[1, 2]
    C2 = translate(C, v)
    @test C2 == Complement(translate(B1, v))
end
