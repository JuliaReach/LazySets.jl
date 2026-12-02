using LazySets, Test
using LazySets: DefaultUniform
@static if isdefined(Main, :Distributions)
    import Distributions
end

for N in [Float64]
    P1 = BallInf([0.6, 0.1, -1.3, -0.4, 0.2], 0.6)
    A = [1.0 0.0;
         0.0 1.0;
         -1.0 0.0;
         0.0 -1.0]
    b = [1.0, 2.0, 3.0, 4.0]
    P2 = HPolyhedron(A, b)
    P3 = VPolygon([N[0, -1], N[2, 1]])

    # Test rand samples are contained in the set
    p1 = sample(P1)
    @test p1 ∈ P1
    p1_samples = sample(P1, 100)
    @test sum(p1_samples .∈ Ref(P1)) == length(p1_samples)

    # default distribution
    @test LazySets.RejectionSampler(P2).distribution ==
          [DefaultUniform(-3.0, 1.0), DefaultUniform(-4.0, 2.0)]

    # random-walk sampler
    for P in [P1, P2, P3]
        for sampler in [LazySets.RandomWalkSampler(true), LazySets.RandomWalkSampler(false)]
            p_samples = sample(P, 100; sampler=sampler)
            @test all(v ∈ P for v in p_samples)
        end
    end

    # random-walk sampler
    for P in [P1, P2, P3]
        p_samples = sample(P, 100; sampler=LazySets.CombinedSampler())
        @test all(v ∈ P for v in p_samples)
    end

    @static if isdefined(@__MODULE__, :Distributions)
        using Distributions: Uniform, Normal

        # specifying a distribution from Distributions.jl
        @test LazySets.RejectionSampler(P2, Uniform).distribution ==
              [Uniform(-3.0, 1.0), Uniform(-4.0, 2.0)]
        @test LazySets.RejectionSampler(P2, Normal).distribution ==
              [Normal(-3.0, 1.0), Normal(-4.0, 2.0)]
    end

    # test univariate distributions
    X = Interval(1, 2.0)
    v = sample(X, 5)
    @test all(vi ∈ X for vi in v)

    @static if isdefined(@__MODULE__, :Distributions)
        using Distributions: Normal

        d = Normal(1.5, 0.5)
        v = sample(X, 5; sampler=LazySets.RejectionSampler(d))
        @test all(vi ∈ X for vi in v)

        v = sample(X, 5; sampler=LazySets.RejectionSampler([d]))
        @test all(vi ∈ X for vi in v)
    end

    v = sample(X, 5; sampler=LazySets.RejectionSampler([DefaultUniform(1, 2)]))
    @test all(vi ∈ X for vi in v)

    v = sample(X, 5; sampler=LazySets.RejectionSampler(DefaultUniform(1, 2)))
    @test all(vi ∈ X for vi in v)

    @static if isdefined(@__MODULE__, :Distributions)
        using Distributions: MultivariateNormal

        # test multivariate distribution
        H = rand(Hyperrectangle; dim=2)
        sampler = LazySets.RejectionSampler(MultivariateNormal(N[1 0; 0 1.0]); tight=true)
        v = sample(H, 5; sampler=sampler)
    end

    # including vertices
    for k in 0:4
        p1 = sample(P1, 10; include_vertices=k)
        @test length(p1) == 10 + k
    end
    @test length(sample(P1, 10; include_vertices=false)) == 10
    @test length(sample(P1, 10; include_vertices=true)) == 42

    # face sampler
    H = Hyperrectangle(N[1, 2], N[3, 4])
    v0 = sample(H, 10; sampler=LazySets.FaceSampler(0))
    v1 = sample(H, 10; sampler=LazySets.FaceSampler(1))
    v2 = sample(H, 10; sampler=LazySets.FaceSampler(2))
    @test all(all(vi ∈ H for vi in v) for v in [v0, v1, v2])
    vs = vertices_list(H)
    @test all(vi ∈ vs for vi in v0)  # 0-faces are the vertices
    @test all(any(vi[i:i] ∈ project(H, [i]) for i in 1:2) for vi in v1)  # 1-faces are at the border

    # AbstractSparsePolynomialZonotope sampler
    c = N[1.0, 1.0]
    G = 0.1 * N[2.0 0.0 1.0;
                1.0 2.0 1.0]
    GI = 0.1 * reshape(N[1.0, 0.5], 2, 1)
    E = [1 0 1;
         0 1 3]
    idx = [1, 2]
    P = SparsePolynomialZonotope(c, G, GI, E, idx)
    for P4 in (P, convert(SimpleSparsePolynomialZonotope, P))
        sampler = LazySets.PolynomialZonotopeSampler()
        pts = sample(P4, 10; sampler=sampler)
        @test length(pts) == 10
        @test_broken all(p ∈ P4 for p in pts)  # no membership for SPZ available
        P4z = overapproximate(P4, Zonotope)  # temporary necessary test
        @test all(p ∈ P4z for p in pts)
    end

    # UnionSetArray sampler
    S1 = complement(Hyperrectangle(; low=N[-4.0, -4.0], high=N[4.0, 4.0])) # inner set
    S2 = Hyperrectangle(; low=N[-4.5, -4.5], high=N[4.5, 4.5]) # outer set
    S3 = Hyperrectangle(; low=N[-9.0, -4.5], high=N[4.5, 4.5]) # same outer set but has bigger left side after intersection with S1
    S1S2 = intersection(S1, S2)
    S1S3 = intersection(S1, S3)
    # test for both values of the parameter
    for sampler in
        [LazySets.UnionSampler(; size_weighted=true), LazySets.UnionSampler(; size_weighted=false)]
        pts1 = sample(S1S2, 10; sampler=sampler)
        Pts2 = sample(S1S3, 10; sampler=sampler)
        @test length(pts1) == 10
        @test length(Pts2) == 10
        @test all(p ∈ S1S2 for p in pts1)
        @test all(p ∈ S1S3 for p in Pts2)
    end
    @test_throws AssertionError sample(S1S2; sampler=LazySets.RandomWalkSampler())

    # test that weighted sampling results in more points in the bigger set
    weighted_pts = sample(S1S3, 100; sampler=LazySets.UnionSampler(; size_weighted=true))
    unweighted_pts = sample(S1S3, 100; sampler=LazySets.UnionSampler(; size_weighted=false))
    in_big_set(v) = v[1] < -4.0
    @test count(in_big_set, weighted_pts) > count(in_big_set, unweighted_pts)
end

# uniform sampling on the unit sphere (Muller's method)
@static if isdefined(@__MODULE__, :Distributions)
    for N in [Float64, Float32]
        for n in 1:3
            D = Vector{Vector{N}}(undef, 10)
            res = LazySets._sample_unit_nsphere_muller!(D, n, 10)
            @test res === D
            @test all(d -> d isa Vector{N} && length(d) == n, D)
            # points lie on the unit sphere (‖d‖ = 1)
            # (`sum(abs2, d)` = ‖d‖^2; avoids `sqrt` because `sqrt(1) = 1`)
            @test all(d -> isapprox(sum(abs2, d), one(N); atol=sqrt(eps(N))), D)
        end

        # fixing seed gives same results
        D1 = Vector{Vector{N}}(undef, 5)
        D2 = Vector{Vector{N}}(undef, 5)
        LazySets._sample_unit_nsphere_muller!(D1, 2, 5; seed=1234)
        LazySets._sample_unit_nsphere_muller!(D2, 2, 5; seed=1234)
        @test D1 == D2
    end
else
    D = Vector{Vector{Float64}}(undef, 1)
    @test_throws AssertionError LazySets._sample_unit_nsphere_muller!(D, 2, 1)
end
