# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

LazySets.jl is a Julia library for symbolic-numeric set computations (convex and nonconvex sets, lazy and concrete set operations, approximations). Supports Julia ≥ 1.10.

## Commands

- Full test suite: `julia --project -e 'using Pkg; Pkg.test()'` (uses `test/Project.toml`; loads many optional dependencies and takes a long time).
- Single test file: activate a temporary test environment with TestEnv (installed in the global environment), then `include` the file, e.g.
  `julia --project=. -e 'using TestEnv; TestEnv.activate(); include("test/Sets/Ball2.jl")'`
  Do not use `Pkg.develop` in the `test` environment: it modifies `test/Project.toml`.
  Test files are self-contained (`using LazySets, Test`, plus a fallback `@tN` macro). Tests guarded by `isdefined(Main, :Polyhedra)` etc. only run if that optional package was imported first. The header of each test file lists the optional packages relevant for that file (`@static if isdefined(Main, :Pkg) import Pkg end`); import exactly those before `include`, not all packages from `runtests.jl`.
  Load optional dependencies with `import` (e.g., `import Distributions`), not `using`, as `runtests.jl` does: `using` causes name clashes with LazySets exports.
- Quick checks during development: many test files take minutes each (they loop over several numeric types and many operations). To check a change, prefer a small script in a scratch location (not in the repo) that builds only the relevant sets with `N = Float64` and tests only the changed functions, run with the TestEnv command above. Run the affected test files and `test/quality_assurance.jl` once, at the end.
- Format: `julia -e 'using JuliaFormatter; format(".")'` (config in `.JuliaFormatter.toml`: yas style, margin 100, explicit `return`, keyword arguments separated by `;`). CI formats weekly via an automatic PR.
- End-of-line comments: two spaces before `#` (`x = 1  # comment`).
- Docs: `julia --project=docs docs/make.jl` (Documenter; page list in `docs/make.jl`, sources in `docs/src/lib/...`).
- Quality assurance (Aqua, ExplicitImports, JET) runs as part of the tests via `test/quality_assurance.jl`.
- Spell check: `typos` (config in `.typos.toml`).

## Architecture

- **`src/API/`**: module `API` that only declares and documents generic set functions (unary in `Unary/`, mixed set/vector/matrix in `Mixed/`, binary in `Binary/`); no implementations. Implementations elsewhere `import ..API: f` and add methods. Implementation docstrings usually start with `# Extended help` and add only notes/algorithm on top of the API docstring.
- **`src/Interfaces/`**: abstract type hierarchy (`LazySet` → `ConvexSet` → `AbstractPolyhedron` → `AbstractPolytope` → `AbstractCentrallySymmetricPolytope` → `AbstractZonotope` → `AbstractHyperrectangle` → `AbstractSingleton`, plus `AbstractPolygon`, `AbstractBallp`, polynomial zonotopes, …) with default fallback implementations. `*_functions.jl` files hold code that needs concrete types defined earlier.
- **`src/Sets/<Type>/`**: each concrete set type is its own submodule (`<Type>Module.jl`) with one file per function (`center.jl`, `support_function.jl`, …). The module imports the API functions it extends, and `src/LazySets.jl` `@reexport`s the type. Include order in `src/LazySets.jl` matters (see its "must come before/after" comments).
- **`src/LazyOperations/<Op>/`**: lazy set operations (`LinearMap`, `MinkowskiSum`, `ConvexHull`, `Intersection`, `CartesianProduct`, their `*Array` variants, …) that wrap sets and evaluate on demand, mainly via support functions `ρ`/`σ`.
- **`src/MatrixSets/`**: sets of matrices (`MatrixZonotope` and related types, submodule in `MatrixZonotopeModule.jl`), used e.g. by `Approximations/overapproximate_matrixzonotope.jl`.
- **`src/ConcreteOperations/`**: concrete binary operations (`intersection`, `minkowski_sum`, `issubset`, …) with methods for many type pairs.
- **`src/Approximations/`**: submodule `Approximations` (`overapproximate`, `box_approximation`, template directions, …), reexported. The LazySets core must not depend on it.
- **`src/Convert/`**: `convert` methods between set types.
- **`src/Validation/`**: `@validate` / `@validate_commutative` macros insert argument checks (e.g., dimension mismatch) into a method definition, using the validator registered for that function name in `VALIDATE_DICT` (`src/Validation/functions.jl`). Use them on new methods of API functions that have a validator.
- **Optional dependencies**: real package extensions are `ext/LazySets*Ext.jl` (declared under `[extensions]` in `Project.toml`). `ext/LazySetsExt.jl` + `ext/LazySets/` is structured like an extension but is `include`d directly from `src/LazySets.jl` (the registrator rejects a recursive extension). Its files `ext/LazySets/<Type>Ext.jl` hold methods of one set type that need other set types (e.g., `complement(::Interval)` returns a `UnionSet` of `HalfSpace`s), which avoids cyclic dependencies between the `Sets/<Type>` submodules. Real extensions likewise put per-type code in `ext/<Pkg>/<Type>Ext.jl` (e.g., `ext/Polyhedra/HPolytopeExt.jl`), included from `ext/LazySets<Pkg>Ext.jl`. Core code needing an optional package calls `require(@__MODULE__, :Pkg; fun_name=...)` from ReachabilityBase.
- **ReachabilityBase** supplies shared utilities (`Arrays`, `Comparison` with tolerance-aware `_isapprox`/`_leq`/`isapproxzero`, `@commutative`, `@assert`, `require`). Prefer these over ad-hoc code.
- LP solving uses JuMP + GLPK by default (`src/Utils/lp_solvers.jl`).

## Tests

- `test/runtests.jl` wraps each file in `@safetestset`; the test layout mirrors `src/` (`test/Sets/Ball2.jl`, `test/LazyOperations/...`). Register new test files there.
- Tests loop over numeric types, e.g. `for N in @tN([Float64, Float32, Rational{Int}])`. The macros `@ts` (skipped in PkgEval short mode), `@tv`, and `@tN` are defined in `runtests.jl`.
- `test/Interfaces/interfaces.jl` checks that every subtype of an interface implements its required methods (e.g., `σ` for `ConvexSet`, `constraints_list` for `AbstractPolyhedron`).
- `test/quality_assurance.jl` keeps an ExplicitImports ignore list; new non-public symbols used across modules/extensions may need to be added there.
- The random seed differs per run (printed at the start).
