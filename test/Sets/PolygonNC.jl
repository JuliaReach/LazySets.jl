using LazySets, Test
@static if isdefined(Main, :RecipesBase)
    import RecipesBase
end
if !isdefined(@__MODULE__, Symbol("@tN"))
    macro tN(v)
        return v
    end
end

for N in @tN([Float64, Float32, Rational{Int}])
    # constructor from empty vertex list
    P_empty = Polygon{N}()
    @test P_empty isa Polygon{N,Vector{N}} && isempty(P_empty.vertices)

    # constructor from nonempty vertex list
    P = Polygon([N[0, 0], N[0, 2], N[2, 2], N[2, 0], N[1, 1]])

    # an_element
    @test_throws ArgumentError an_element(P_empty)

    # support function and support vector of an empty polygon
    @test ρ(N[1, 0], P_empty) == N(-Inf)
    @test_throws ArgumentError σ(N[1, 0], P_empty)
    x = an_element(P)
    @test x isa Vector{N} && x ∈ P

    # dim
    @test dim(P) == 2

    # boundedness
    @test isbounded(P)

    # isuniversal
    res, w = isuniversal(P, true)
    @test !isuniversal(P) && w ∉ P

    # support vector/function
    d = N[1, 1]
    @test σ(d, P) == N[2, 2]
    @test ρ(d, P) == N(4)

    # isempty
    @test !isempty(P)
    @test isempty(P_empty)

    # convex hull
    @test convex_hull(P) == VPolygon([N[0, 0], N[2, 0], N[2, 2], N[0, 2]])

    @static if isdefined(Main, :RecipesBase)
        # plot_recipe (only check for correct output type)
        x, y = LazySets.plot_recipe(P)
        @test x isa Vector{N} && y isa Vector{N}
    end

    # membership
    P1 = Polygon([N[0, 0], N[2, 1], N[18 // 10, 12 // 10], N[1, 1], N[1 // 2, 3 // 2],
                  N[-1 // 2, 2]])
    P2 = Polygon([N[0, 1], N[2, 1]])
    P3 = Polygon([N[3 // 2, 0], N[3 // 2, 11 // 10]])
    x = N[3 // 2, 1]
    y = N[3 // 2, 3 // 2]
    for P in (P1, P2, P3)
        @test x ∈ P
        @test y ∉ P
    end
    @test x ∈ Polygon([x])
    @test x ∉ Polygon([y])
    @test x ∉ Polygon{N}()

    # scale/scale!
    P2 = deepcopy(P3)
    scale!(N(2), P2)
    @test scale(N(2), P3) == P2 == Polygon([N[3, 0], N[3, 11 // 5]])

    # vertices_list
    @test vertices_list(P) == P.vertices

    # tovrep
    @test tovrep(P) === P

    # translate/translate!
    v = N[1, 1]
    P4 = translate(P, v)
    @test P4.vertices == [x + v for x in P.vertices]
    @test P.vertices == [N[0, 0], N[0, 2], N[2, 2], N[2, 0], N[1, 1]]  # not modified
    P5 = deepcopy(P)
    translate!(P5, v)
    @test P5.vertices == P4.vertices
end

# default Float64 constructor
@test Polygon() isa Polygon{Float64,Vector{Float64}}

@test !isoperationtype(Polygon)
@test !isconvextype(Polygon)
@test isboundedtype(Polygon)
