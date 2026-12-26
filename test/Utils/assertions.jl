using LazySets, Test
import ReachabilityBase

# all submodules must use the switchable `@assert` and share the switch of `LazySets`
function submodules!(res, m::Module)
    for name in names(m; all=true)
        isdefined(m, name) || continue
        x = getfield(m, name)
        if x isa Module && x !== m && parentmodule(x) === m && x ∉ res
            push!(res, x)
            submodules!(res, x)
        end
    end
    return res
end
switchable_assert = getfield(ReachabilityBase.Assertions, Symbol("@assert"))
modules = submodules!(Module[], LazySets)
@test LazySets.Ball2Module ∈ modules && LazySets.Approximations ∈ modules
for m in modules
    m === LazySets.API && continue  # contains no implementations
    ok = getfield(m, Symbol("@assert")) === switchable_assert &&
         isdefined(m, :are_assertions_enabled) &&
         getfield(m, :are_assertions_enabled) === LazySets.are_assertions_enabled
    ok || @error "$m must import `@assert` and `are_assertions_enabled` from `LazySets`"
    @test ok
end

# same for package extensions (which may not be loaded, so check the source code)
ext = joinpath(pkgdir(LazySets), "ext")
for file in filter(endswith("Ext.jl"), readdir(ext))
    main = read(joinpath(ext, file), String)
    included = [read(joinpath(ext, m[1]), String) for m in eachmatch(r"include\(\"(.+?)\"\)", main)]
    if any(contains(r"^\s*(@assert|@validate)"m), [main; included])
        ok = contains(main, "using LazySets: are_assertions_enabled, @assert")
        ok || @error "$file must import `@assert` and `are_assertions_enabled` from `LazySets`"
        @test ok
    end
end

# (de)activation
# NOTE: these must be top-level statements because (de)activation redefines a method
B = Ball2(zeros(2), 1.0)
H2 = Hyperrectangle(zeros(2), ones(2))
H3 = Hyperrectangle(zeros(3), ones(3))

@test LazySets.are_assertions_enabled()
@test_throws DimensionMismatch center(B, 3)  # `@validate` in submodule or interface
@test_throws DimensionMismatch isdisjoint(H2, H3)  # `@validate` in `LazySets`
@test_throws DimensionMismatch isdisjoint(B, Ball2(zeros(3), 1.0))  # `@validate` in submodule
@test_throws AssertionError Ball2(zeros(2), -1.0)  # `@assert` in submodule

LazySets.deactivate_assertions()
@test !LazySets.are_assertions_enabled()
@test_throws BoundsError center(B, 3)  # error from accessing the vector
@test Ball2(zeros(2), -1.0) isa Ball2

LazySets.activate_assertions()
@test LazySets.are_assertions_enabled()
@test_throws DimensionMismatch center(B, 3)
@test_throws AssertionError Ball2(zeros(2), -1.0)
