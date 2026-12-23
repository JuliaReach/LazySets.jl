using LazySets, Test
using ReachabilityBase.Comparison: isidentical
@static if isdefined(Main, :Polyhedra)
    import Polyhedra
end
if !isdefined(@__MODULE__, Symbol("@tN"))
    macro tN(v)
        return v
    end
end

let
    # default Float64 constructor
    for E in (EmptySet(2), ∅(2))
        @test E isa EmptySet{Float64}
        @test E.dim == 2
    end
end

for N in @tN([Float64, Float32, Rational{Int}])
    # auxiliary sets
    B = BallInf(ones(N, 2), N(1))
    U = Universe{N}(2)
    Z = ZeroSet{N}(2)
    B1 = Ball1(ones(N, 2), N(1))
    Pe = HPolygon([HalfSpace(N[1, 0], N(0)), HalfSpace(N[-1, 0], N(-1)),  # empty
                   HalfSpace(N[0, 1], N(0)), HalfSpace(N[0, -1], N(0))])
    Pnc = Polygon([N[0, 0], N[3, 0], N[1, 1], N[0, 3]])  # nonconvex
    Pc = VPolygon([N[0, 0], N[3, 0], N[0, 3]])  # convex hull of `Pnc`
    Bb = BallInf(BigFloat[0, 0], BigFloat(1))  # nonempty BigFloat

    # constructor
    E = @inferred EmptySet{N}(2)
    @test E isa EmptySet{N}
    @test E.dim == 2
    E3 = EmptySet{N}(3)
    @test E3 isa EmptySet{N}
    @test E3.dim == 3
    Eb = EmptySet{BigFloat}(2)  # empty BigFloat

    # convert
    E2 = @inferred convert(EmptySet, Pe)
    @test isidentical(E2, E)
    @test_throws AssertionError convert(EmptySet, B)

    # an_element
    @test_throws ArgumentError an_element(E)

    # area
    @test_throws DimensionMismatch area(EmptySet{N}(1))
    for X in (E, E3)
        res = @inferred area(X)
        @test res === N(0)
    end

    # chebyshev_center_radius
    @test_throws ArgumentError chebyshev_center_radius(E)

    # complement
    U2 = @inferred complement(E)
    @test U2 isa Universe{N} && dim(U2) == 2

    # concretize
    E2 = @inferred concretize(E)
    @test isidentical(E2, E)

    # constrained_dimensions
    @test (@inferred constrained_dimensions(E)) == 1:2

    # constraints_list
    @test_throws MethodError constraints_list(E)  # TODO this should maybe change

    # constraints
    @test_throws MethodError constraints(E)  # TODO this should maybe change

    # convex_hull (unary)
    E2 = @inferred convex_hull(E)
    @test isidentical(E2, E)
    E2 = @inferred convex_hull(E; algorithm="monotone_chain")  # keywords are ignored
    @test isidentical(E2, E)

    # copy
    E2 = @inferred copy(E)
    @test isidentical(E2, E) && E === E2  # `EmptySet` copies cannot be distinguished

    # diameter
    @test_throws ArgumentError diameter(E, N(1 // 2))
    for res in ((@inferred diameter(E)), (@inferred diameter(E, Inf)), @inferred diameter(E, 2))
        @test res === N(0)
    end

    # dim
    @test (@inferred dim(E)) == 2
    @test (@inferred dim(E3)) == 3

    # eltype
    @test (@inferred eltype(E)) == N
    @test (@inferred eltype(typeof(E))) == N

    # extrema
    @test (@inferred extrema(E)) == (N[Inf, Inf], N[-Inf, -Inf])
    @test_throws DimensionMismatch extrema(E, 0)
    @test_throws DimensionMismatch extrema(E, 3)
    @test (@inferred extrema(E, 1)) === (N(Inf), N(-Inf))

    # high
    @test (@inferred high(E)) == N[-Inf, -Inf]
    @test_throws DimensionMismatch high(E, 0)
    @test_throws DimensionMismatch high(E, 3)
    @test (@inferred high(E, 1)) == N(-Inf)

    # isbounded
    @test @inferred isbounded(E)

    # isboundedtype
    @test @inferred isboundedtype(typeof(E))

    # isconvex
    @test @inferred isconvex(E)

    # isconvextype
    @test @inferred isconvextype(typeof(E))

    # isempty
    @test @inferred isempty(E)
    @inferred (Y -> isempty(Y, true))(E)  # `Bool` witness flag works and is type-stable
    res, w = @inferred isempty(E, Val(true))
    @test res && w isa Vector{N} && isempty(w)

    # isoperation
    @test !(@inferred isoperation(E))

    # isoperationtype
    @test !(@inferred isoperationtype(typeof(E)))

    # ispolyhedral
    @test !(@inferred ispolyhedral(E))  # TODO this should maybe change

    # ispolyhedraltype
    @test !(@inferred ispolyhedraltype(typeof(E)))  # TODO this should maybe change

    # ispolytopic
    @test !(@inferred ispolytopic(E))  # TODO this should maybe change

    # ispolytopictype
    @test !(@inferred ispolytopictype(typeof(E)))  # TODO this should maybe change

    # isuniversal
    @test !(@inferred isuniversal(E))
    @inferred (Y -> isuniversal(Y, true))(E)  # `Bool` witness flag works and is type-stable
    res, w = @inferred isuniversal(E, Val(true))
    @test !res && w isa Vector{N} && w ∉ E

    # low
    @test (@inferred low(E)) == N[Inf, Inf]
    @test_throws DimensionMismatch low(E, 0)
    @test_throws DimensionMismatch low(E, 3)
    @test (@inferred low(E, 1)) == N(Inf)

    # norm
    @test_throws ArgumentError norm(E, N(1 // 2))
    for res in ((@inferred norm(E)), (@inferred norm(E, Inf)), @inferred norm(E, 2))
        @test res === N(0)
    end

    # polyhedron
    @static if isdefined(@__MODULE__, :Polyhedra)
        P = polyhedron(E)
        @test P isa Polyhedra.DefaultPolyhedron
        if N != Float32
            @test P isa Polyhedra.DefaultPolyhedron{N}
        end
        @test isempty(P)
    end

    # radius
    @test_throws ArgumentError radius(E, N(1 // 2))
    for res in ((@inferred radius(E)), (@inferred radius(E, Inf)), @inferred radius(E, 2))
        @test res === N(0)
    end

    # rand
    E2 = rand(EmptySet; N=N)
    @test isidentical(E2, E)
    E2 = rand(EmptySet; N=N, dim=3)
    @test isidentical(E2, E3)

    # rectify
    E2 = @inferred rectify(E)
    @test isidentical(E2, E)

    # reflect
    E2 = @inferred reflect(E)
    @test isidentical(E2, E)

    # tosimplehrep
    @test_throws MethodError tosimplehrep(E)  # TODO this should maybe change

    # triangulate
    @test_throws ArgumentError triangulate(E)

    # triangulate_faces
    @test_throws DimensionMismatch triangulate_faces(E)
    @test_throws ArgumentError triangulate_faces(E3)  # TODO this should maybe change

    # vertices_list
    res = @inferred vertices_list(E)
    @test res isa Vector{Vector{N}} && isempty(res)

    # vertices
    res = collect(@inferred vertices(E))
    @test res isa Vector{Vector{N}} && isempty(res)

    # volume
    @test (@inferred volume(E)) === N(0)

    # affine_map
    @test_throws DimensionMismatch affine_map(ones(N, 2, 3), E, N[1, 1])
    @test_throws DimensionMismatch affine_map(ones(N, 2, 2), E, N[1])
    E2 = @inferred affine_map(ones(N, 2, 2), E, N[1, 1])
    @test isidentical(E2, E)
    E2 = @inferred affine_map(ones(N, 3, 2), E, N[1, 1, 3])
    @test isidentical(E2, E3)
    # numeric type is promoted
    for E2 in ((@inferred affine_map(ones(BigFloat, 2, 2), E, N[1, 1])),
               @inferred affine_map(ones(N, 2, 2), E, BigFloat[1, 1]))
        @test isidentical(E2, Eb)
    end

    # distance (between point and set)
    @test_throws DimensionMismatch distance(E, N[0])
    @test_throws ArgumentError distance(E, N[0, 0]; p=N(1 // 2))
    x = N[0, 0]
    for res in ((@inferred distance(E, x)), @inferred distance(x, E))
        @test res === N(Inf)
    end
    x = BigFloat[0, 0]  # numeric type is promoted
    for res in ((@inferred distance(E, x)), @inferred distance(x, E))
        @test res isa BigFloat && res == Inf
    end

    # exponential_map
    @test_throws DimensionMismatch exponential_map(ones(N, 1, 1), E)
    @test_throws DimensionMismatch exponential_map(ones(N, 3, 2), E)
    E2 = @inferred exponential_map(ones(N, 2, 2), E)
    @test isidentical(E2, E)
    E2 = @inferred exponential_map(ones(BigFloat, 2, 2), E)  # numeric type is promoted
    @test isidentical(E2, EmptySet{BigFloat}(2))

    # in
    @test_throws DimensionMismatch N[0] ∈ E
    @test @inferred N[0, 0] ∉ E

    # is_interior_point
    @test_throws DimensionMismatch is_interior_point(N[0], E)
    v = N[0, 0]
    @test_throws ArgumentError is_interior_point(v, E; ε=N(0))
    @test_throws ArgumentError is_interior_point(v, E; p=N(1 // 2))
    if N <: AbstractFloat
        @test !(@inferred is_interior_point(v, E))
    else
        @test_throws ArgumentError is_interior_point(v, E)
        @test !(@inferred is_interior_point(v, E; ε=1 // 100))
        # incompatible numeric type
        @test_throws ArgumentError is_interior_point([0.0, 0.0], E)
    end

    # linear_map
    @test_throws DimensionMismatch linear_map(ones(N, 2, 1), E)
    E2 = @inferred linear_map(ones(N, 2, 2), E)
    @test isidentical(E2, E)
    E2 = @inferred linear_map(zeros(N, 2, 2), E)  # zero map
    @test isidentical(E2, E)
    E2 = @inferred linear_map(ones(N, 3, 2), E)  # higher dimension
    @test isidentical(E2, E3)
    E2 = @inferred linear_map(ones(BigFloat, 2, 2), E)  # numeric type is promoted
    @test isidentical(E2, EmptySet{BigFloat}(2))

    # linear_map_inverse
    @test_throws AssertionError LazySets.linear_map_inverse(ones(N, 3, 2), E)
    E2 = @inferred LazySets.linear_map_inverse(ones(N, 2, 3), E)
    @test isidentical(E2, E3)
    E2 = @inferred LazySets.linear_map_inverse(ones(BigFloat, 2, 2), E)  # numeric type is promoted
    @test isidentical(E2, Eb)

    # permute
    @test_throws DimensionMismatch permute(E, [1])
    @test_throws DimensionMismatch permute(E, [1, -1])
    @test_throws DimensionMismatch permute(E, [1, 3])
    @test_throws ArgumentError permute(E, [1, 1])
    for v in ([1, 2], [2, 1])
        E2 = @inferred permute(E, v)
        @test isidentical(E2, E)
    end

    # project
    @test_throws DimensionMismatch project(E, [1, 2, 3])
    @test_throws DimensionMismatch project(E, [1, -1])
    @test_throws DimensionMismatch project(E, [1, 3])
    @test_throws ArgumentError project(E, [1, 1])
    E2 = @inferred project(E, [2])
    @test E2 isa EmptySet{N} && dim(E2) == 1

    # sample
    @test_throws ArgumentError sample(E, -1)
    res = @inferred sample(E, 0)
    @test res isa Vector{Vector{N}} && isempty(res)
    @test_throws ArgumentError sample(E)
    @test_throws ArgumentError sample(E, 2)

    # scale
    E2 = @inferred scale(N(2), E)
    @test isidentical(E2, E)
    E2 = @inferred scale(N(0), E)
    @test isidentical(E2, E)
    E2 = @inferred scale(big(1.0), E)  # numeric type is promoted
    @test isidentical(E2, EmptySet{BigFloat}(2))
    # scale!
    E2 = copy(E)
    @inferred scale!(N(2), E2)
    @test isidentical(E2, E)
    @inferred scale!(N(0), E2)
    @test isidentical(E2, E)

    # support_function
    @test_throws DimensionMismatch ρ(N[1], E)
    for x in (N[-1, 2], N[2, 0], N[0, 0])
        @test (@inferred ρ(x, E)) === N(-Inf)
    end
    res = @inferred ρ(BigFloat[1, 0], E)  # numeric type is promoted
    @test res isa BigFloat && res == -Inf

    # support_vector
    @test_throws DimensionMismatch σ(N[1], E)
    for x in (N[-1, 2], N[2, 0], N[0, 0])
        @test_throws ArgumentError σ(x, E)
    end

    # translate
    @test_throws DimensionMismatch translate(E, N[1])
    E2 = @inferred translate(E, N[1, 2])
    @test isidentical(E2, E)
    E2 = @inferred translate(E, BigFloat[1, 2])  # numeric type is promoted
    @test isidentical(E2, EmptySet{BigFloat}(2))
    # translate!
    @test_throws DimensionMismatch translate!(E, N[1])
    E2 = copy(E)
    @inferred translate!(E2, N[1, 2])
    @test isidentical(E2, E)

    # cartesian_product
    for E2 in ((@inferred cartesian_product(E, E3)), @inferred cartesian_product(E3, E))
        @test E2 isa EmptySet{N} && dim(E2) == 5
    end
    for E2 in ((@inferred cartesian_product(E, B)), @inferred cartesian_product(B, E))
        @test E2 isa EmptySet{N} && dim(E2) == 4
    end
    Eb1 = EmptySet{BigFloat}(1)  # numeric type is promoted
    for E2 in ((@inferred cartesian_product(E, Eb1)), @inferred cartesian_product(Eb1, E))
        @test isidentical(E2, EmptySet{BigFloat}(3))
    end

    # convex_hull (binary)
    @test_throws DimensionMismatch convex_hull(E, E3)
    E2 = @inferred convex_hull(E, E)
    @test isidentical(E2, E)
    # numeric type is promoted
    for E2 in ((@inferred convex_hull(E, Eb)), @inferred convex_hull(Eb, E))
        @test isidentical(E2, Eb)
    end
    for X in ((@inferred convex_hull(E, Pnc)), @inferred convex_hull(Pnc, E))
        @test X isa LazySet{N} && isequivalent(X, Pc)
    end

    # difference
    @test_throws DimensionMismatch difference(E, E3)
    E2 = @inferred difference(E, E)
    @test isidentical(E2, E)
    for X in (B, U)
        E2 = @inferred difference(E, X)
        @test isidentical(E2, E)
    end
    # numeric type is promoted
    for E2 in ((@inferred difference(E, Eb)), (@inferred difference(Eb, E)),
               @inferred difference(E, Universe{BigFloat}(2)))
        @test isidentical(E2, Eb)
    end
    X = @inferred difference(B, E)
    @test X isa BallInf{N} && X == B
    U2 = @inferred difference(U, E)
    @test U2 isa Universe{N} && U2 == U

    # distance (between two sets)
    @test_throws DimensionMismatch distance(E, E3)
    @test_throws ArgumentError distance(E, E; p=N(1 // 2))
    v = @inferred distance(E, E)
    @test v === N(Inf)
    # numeric type is promoted
    for v in ((@inferred distance(E, Eb)), @inferred distance(Eb, E))
        @test v isa BigFloat && v == Inf
    end
    for X in (B1, U, B, Z)
        for v in ((@inferred distance(X, E)), @inferred distance(E, X))
            @test v === N(Inf)
        end
    end

    # exact_sum
    @test_throws DimensionMismatch exact_sum(E, E3)
    for E2 in ((@inferred exact_sum(E, E)), (@inferred exact_sum(E, B)), @inferred exact_sum(B, E))
        @test isidentical(E2, E)
    end
    for E2 in ((@inferred exact_sum(E, Bb)), @inferred exact_sum(Bb, E))  # numeric type is promoted
        @test isidentical(E2, Eb)
    end

    # intersection
    @test_throws DimensionMismatch intersection(E, E3)
    E2 = @inferred intersection(E, E)
    @test isidentical(E2, E)
    for X in (B, U, Z)
        for E2 in ((@inferred intersection(X, E)), @inferred intersection(E, X))
            @test isidentical(E2, E)
        end
    end
    for X in (Eb, Universe{BigFloat}(2))  # numeric type is promoted
        for E2 in ((@inferred intersection(X, E)), @inferred intersection(E, X))
            @test isidentical(E2, Eb)
        end
    end

    # isapprox
    @test @inferred E ≈ EmptySet{N}(2)
    @test (@inferred E ≈ Eb) && (@inferred Eb ≈ E)  # different numeric types
    @test !(@inferred E ≈ E3) && !(@inferred E3 ≈ E) && !(@inferred E ≈ Pe) &&
          !(@inferred Pe ≈ E)

    # isdisjoint
    @test_throws DimensionMismatch isdisjoint(E, E3)
    @test @inferred isdisjoint(E, E)
    for X in (B, Pnc)
        @test (@inferred isdisjoint(E, X)) && @inferred isdisjoint(X, E)
    end
    @inferred ((Y, Z) -> isdisjoint(Y, Z, true))(E, E)  # `Bool` witness flag works and is type-stable
    @inferred isdisjoint(E, E, Val(true))
    for (res, w) in (isdisjoint(E, E, true), isdisjoint(E, B, true), isdisjoint(B, E, true),
                     isdisjoint(E, Pnc, true), isdisjoint(Pnc, E, true))
        @test res && w isa Vector{N} && isempty(w)
    end
    for (res, w) in (isdisjoint(E, Eb, true), isdisjoint(Eb, E, true))  # numeric type is promoted
        @test res && w isa Vector{BigFloat} && isempty(w)
    end

    # isequal
    @test @inferred E == EmptySet{N}(2)
    @test (@inferred E == Eb) && (@inferred Eb == E)  # different numeric types
    @test (@inferred E != E3) && (@inferred E3 != E) && (@inferred E != B) && @inferred B != E

    # isequivalent
    @test_throws DimensionMismatch isequivalent(E, E3)
    @test @inferred isequivalent(E, E)
    @inferred ((Y, Z) -> isequivalent(Y, Z, true))(E, E)  # `Bool` witness flag works and is type-stable
    res, w = @inferred isequivalent(E, E, Val(true))
    @test res && w isa Vector{N} && isempty(w)
    for (res, w) in ((@inferred isequivalent(E, Eb, Val(true))),  # numeric type is promoted
                     @inferred isequivalent(Eb, E, Val(true)))
        @test res && w isa Vector{BigFloat} && isempty(w)
    end
    for X in (B, U)
        @test !(@inferred isequivalent(E, X)) && !(@inferred isequivalent(X, E))
        @inferred ((Y, Z) -> isequivalent(Y, Z, true))(E, X)  # `Bool` witness flag works and is type-stable
        for (res, w) in ((@inferred isequivalent(E, X, Val(true))),
                         @inferred isequivalent(X, E, Val(true)))
            @test !res && w isa Vector{N} && w ∈ X && w ∉ E
        end
    end

    # isstrictsubset
    @test_throws DimensionMismatch E ⊂ E3
    @test !(@inferred E ⊂ E)
    @inferred ((Y, Z) -> ⊂(Y, Z, true))(E, E)  # `Bool` witness flag works and is type-stable
    res, w = @inferred ⊂(E, E, Val(true))
    @test !res && w isa Vector{N} && isempty(w)
    @test !(B ⊂ E)
    res, w = ⊂(B, E, true)
    @test !res && w isa Vector{N} && w ∈ B && w ∉ E
    @test !(Pe ⊂ E)
    res, w = ⊂(Pe, E, true)
    @test !res && w isa Vector{N} && isempty(w)
    @test E ⊂ B
    res, w = ⊂(E, B, true)
    @test res && w isa Vector{N} && w ∉ E && w ∈ B
    @test !(E ⊂ Pe)
    res, w = ⊂(E, Pe, true)
    @test !res && w isa Vector{N} && isempty(w)
    # numeric type is promoted
    for (res, w) in ((@inferred ⊂(E, Eb, Val(true))), @inferred ⊂(Eb, E, Val(true)))
        @test !res && w isa Vector{BigFloat} && isempty(w)
    end
    res, w = @inferred ⊂(E, Bb, Val(true))
    @test res && w isa Vector{BigFloat} && w ∈ Bb && w ∉ E
    res, w = @inferred ⊂(Bb, E, Val(true))
    @test !res && w isa Vector{BigFloat} && w ∈ Bb && w ∉ E

    # issubset
    @test_throws DimensionMismatch E ⊆ E3
    @inferred ((Y, Z) -> ⊆(Y, Z, true))(E, E)  # `Bool` witness flag works and is type-stable
    @inferred ⊆(E, E, Val(true))
    for X in (E, B, Pnc)
        @test @inferred E ⊆ X
        res, w = @inferred ⊆(E, X, Val(true))
        @test res && w isa Vector{N} && isempty(w)
    end
    for X in (B, Pnc)
        @test @inferred X ⊈ E
        res, w = @inferred ⊆(X, E, Val(true))
        @test !res && w isa Vector{N} && w ∈ X && w ∉ E
    end
    @test @inferred Pe ⊆ E
    res, w = @inferred ⊆(Pe, E, Val(true))
    @test res && w isa Vector{N} && isempty(w)
    for X in (Eb, Bb)  # numeric type is promoted
        res, w = @inferred ⊆(E, X, Val(true))
        @test res && w isa Vector{BigFloat} && isempty(w)
    end
    res, w = @inferred ⊆(Eb, E, Val(true))
    @test res && w isa Vector{BigFloat} && isempty(w)
    res, w = @inferred ⊆(Bb, E, Val(true))
    @test !res && w isa Vector{BigFloat} && w ∈ Bb && w ∉ E

    # linear_combination
    @test_throws DimensionMismatch linear_combination(E, E3)
    E2 = @inferred linear_combination(E, E)
    @test isidentical(E2, E)
    for X in (Pnc, B, U)
        for E2 in ((@inferred linear_combination(X, E)), @inferred linear_combination(E, X))
            @test isidentical(E2, E)
        end
    end
    for X in (Eb, Bb)  # numeric type is promoted
        for E2 in ((@inferred linear_combination(X, E)), @inferred linear_combination(E, X))
            @test isidentical(E2, Eb)
        end
    end

    # minkowski_difference
    @test_throws DimensionMismatch minkowski_difference(E, E3)
    # empty difference (nonempty second set)
    for X in (B, U, Z)
        E2 = @inferred minkowski_difference(E, X)
        @test isidentical(E2, E)
    end
    # universal difference (empty second set)
    for X in (E, B, U)
        U2 = @inferred minkowski_difference(X, E)
        @test U2 isa Universe{N} && dim(U2) == 2
    end
    U2 = minkowski_difference(E, Pe)
    @test U2 isa Universe{N} && dim(U2) == 2
    # numeric type is promoted
    for X in (Bb, Universe{BigFloat}(2), ZeroSet{BigFloat}(2))
        E2 = @inferred minkowski_difference(E, X)
        @test isidentical(E2, Eb)
    end
    for X in (Eb, Bb)
        U2 = @inferred minkowski_difference(X, E)
        @test isidentical(U2, Universe{BigFloat}(2))
    end
    U2 = @inferred minkowski_difference(E, Eb)
    @test isidentical(U2, Universe{BigFloat}(2))

    # minkowski_sum
    @test_throws DimensionMismatch minkowski_sum(E, E3)
    E2 = @inferred minkowski_sum(E, E)
    @test isidentical(E2, E)
    for X in (B, U, Z)
        for E2 in ((@inferred minkowski_sum(E, X)), @inferred minkowski_sum(X, E))
            @test isidentical(E2, E)
        end
    end
    for X in (Eb, Bb, Universe{BigFloat}(2), ZeroSet{BigFloat}(2))  # numeric type is promoted
        for E2 in ((@inferred minkowski_sum(E, X)), @inferred minkowski_sum(X, E))
            @test isidentical(E2, Eb)
        end
    end
end

for N in @tN([Float64, Float32])
    E = EmptySet{N}(2)

    # rationalize
    E2 = @inferred rationalize(E)
    @test E2 isa EmptySet{Rational{Int}} && dim(E2) == 2
    @test_throws MethodError rationalize(E2)
end
