# Known issues

What is known to be wrong in VlasovMethods and is not fixed. An entry leaves this file when its
fix merges, and the CHANGELOG entry of that fix names its ID. IDs are never reused: a new entry
takes the number after the highest `K<n>` that this file, `CHANGELOG.md` or their history has
ever named, which `git log -p -- KNOWN_ISSUES.md CHANGELOG.md` shows, so the ID of an entry that
has left the file, or that lived only on a merged branch, stays taken.

### K8 · Positivity of `f_s` is not preserved, and the conservative Lenard-Bernstein operators refuse `f_s ≤ 0`.

- **location:** —
- **evidence:** The metriplectic paths run where the L² projection of a particle distribution
  changes sign, as the manuscripts do. `CollisionEntropy` and `compute_J!`
  (`src/entropies/collision_entropy.jl` and `src/models/landau.jl`) take `log|f_s|`, and throw a
  `DomainError` only where `f_s` is zero or not finite at a quadrature node. `compute_L!` of
  `Landau` takes the
  mobility `|f_s|` and checks no node: a zero contributes zero mobility, and a non-finite value
  enters the matrix. `compute_coefficients` of `ConservativeLenardBernstein` and
  `compute_coefficients_rclb` of `RescaledConservativeLenardBernstein` throw a `DomainError` where
  `f_s ≤ 0` at a particle, because both operators assume `f_s > 0`: the pointwise ratio
  `f_s'/f_s` is undefined at `f_s = 0`, and the PD-LB manuscript states the Lenard-Bernstein
  H-theorem for a strictly positive `f`. So a run of either operator whose projection undershoots
  stops. On `f_s < 0` the entropy `∫ f log|f|` is not convex, so both manuscripts note that the
  uniqueness of the discrete equilibrium is not guaranteed; the entropy derivative and the
  H-theorem do not need `f_s > 0`. The real fix — a positivity-preserving projection — is the
  manuscripts' own open problem. Knots at the quantiles of the initial sample, and knots with
  equal cells on a core of the sample and wider cells in the tails, each with the same number of
  basis functions and the same ends, do not keep `f_s > 0` at the particles at every seed:
  `scripts/velocity_knots.jl` measures where the runs of K94 stop on them. On those knots the
  quadrature of `∫ vᵏ f_s dv` of the projected initial sample for `k = 0, 1, 2` agrees with
  `Σ w vᵏ` to `3.6e-15` relative to `Σ w |v|ᵏ` (uniform knots: `7.3e-15`), and for `k = 4`, which
  the cubic basis does not reproduce, it misses by `1.6e-7` to `1.3` (uniform knots: `3.7e-7` to
  `1.1e-5`).
- **kind:** defect
- **found:** 2026-09-07. Carried over from the audit that accompanied the `SimpleSplines`
  migration. None of these are regressions; each is either a numerical-methods decision or work
  the migration deliberately did not take on.

### K18 · Revise prints EMFILE errors in the test log

- **location:** `test/quality/jet.jl`
- **evidence:** JET 0.12 loads Revise, and its file watcher runs out of file handles.
  `grep -c 'UNHANDLED TASK ERROR.*EMFILE'` on a `run-tests.jl full` log of the suite with
  `test/quality/jet.jl` counts 5 blocks, each an
  `IOError: FolderMonitor: too many open files (EMFILE)` stack trace, on Julia 1.13.1 with
  JET 0.12.2. The same count on a `run-tests.jl full` log of the suite without
  `test/quality/jet.jl` gives 0. The test totals do not change.
- **kind:** upstream
- **found:** 2026-10-02

### K19 · A particle or spline `VlasovPoisson` cannot be built with a grid `Potential` basis.

- **location:** `src/models/vlasov_poisson.jl`
- **evidence:** `PoissonSolvers.FFTWBasis` and `FiniteDifferenceBasis` are not
  `SimpleSplines.AbstractBSplineBasis`, so neither `local_width` nor `_local_buffers` has a method
  for them, and the charge deposit needs one.
  `VlasovPoisson(ParticleDistribution(1, 1, 10), Potential(FFTWBasis((0.0, 1.0), 16)))` throws
  `MethodError: no method matching _local_buffers(::FFTWBasis{Float64, …}, ::Type{Float64})`.
  The constructor allocates the deposit buffer, so the error is raised at construction.
  `Potential(PeriodicBasisSpline(…))` and `Potential(DirichletBasisSpline(…))` are the supported
  bases.
- **kind:** defect
- **found:** #60

### K27 · The collision stencils wrap the bounded `v`-grid periodically.

- **location:** `src/gridbased/collisions.jl` `j₋ = mod1(j₁-1, quadraticcollisions.nv)`
- **evidence:** The four `v`-stencils — `QuadraticCollisions`' call operator
  (`src/gridbased/collisions.jl` `j₋ = mod1(j₁-1, quadraticcollisions.nv)`),
  `ReducedCollisionTensor`'s `getindex` (`src/gridbased/collisions.jl` `m2₋ = mod1(m2-1, nv)`)
  and the two `_get_MC̃_*` assemblers (`src/gridbased/collisions.jl` `function _get_MC̃_cubic(`
  and `src/gridbased/collisions.jl` `function _get_MC̃_quadratic(`) — wrap with `mod1`, but the
  `v`-grid is bounded. At the wrap the second
  difference of `v` does not vanish, so the two ends couple. Every conservation claim of the two
  docstrings is conditional on `f` vanishing at the ends of the `v`-grid to `eps(T)`. On a grid
  that does not vanish there, the moments drift: on `nx = 4` with
  `v = range(-3, 3; length = 5)`, for the shifted Maxwellian of the invariants testset in
  `test/gridbased/collisions.jl`, the end value is `0.21` of the maximum. Over ten RK4 steps the
  relative drift of the cubic form is `3.7e-3` in the momentum and `2.9e-3` in the energy, and
  that of the quadratic form is `1.1e-3` in the energy, against `eps(T)` on the
  `range(-10, 10; length = 25)` grid of that testset. No code in the file treats the boundary of
  the `v`-grid.
- **kind:** defect
- **found:** #62. Carried from ReducedBasisMethods, and recorded when the operator was repaired.

### K28 · `CollisionTensor` repeats `PoissonTensor` of GeometricBrackets and does not tie `DT` to its values.

- **location:** `src/gridbased/collisions.jl` `struct CollisionTensor{`
- **evidence:** The review of #62 found equal entries and equal timings for `CollisionTensor` and
  `GeometricBrackets.PoissonTensor{DT}`, so `ReducedCollisionTensor` could take the latter and the
  type could go. Independent of that: the constructor `CollisionTensor(DT, nx, nv, f)`
  (`src/gridbased/collisions.jl` `function CollisionTensor(DT, nx, nv, f)`) takes `DT` as a free
  argument and checks nothing about the values `f` returns, so the element type of the array and
  the type of its entries can differ. Whether to replace the type is open.
- **kind:** defect
- **found:** #62

### K29 · The two `_get_MC̃_*` assemblers carry arguments they do not use.

- **location:** `src/gridbased/collisions.jl` `function _get_MC̃_cubic(`
- **evidence:** `h₁` is never read in either assembler (`src/gridbased/collisions.jl`
  `function _get_MC̃_cubic(` and `src/gridbased/collisions.jl` `function _get_MC̃_quadratic(`).
  `ci` is read only for `size(ci)` and for the length check of `v`. The quadratic assembler
  does not read `∫vdv` either. `grep -rn '_get_MC̃_' src test scripts` finds the calls in
  `src/gridbased/collisions.jl` and `test/gridbased/collisions.jl` only. The nine-argument
  signature follows the advisor decision recorded in #62. Whether to shorten it is open.
- **kind:** dead code
- **found:** #62

### K32 · The `getindex` of `ReducedCollisionTensor` rebuilds three indices in the innermost loop.

- **location:** `src/gridbased/collisions.jl` `function Base.getindex(rt::ReducedCollisionTensor{DT},`
- **evidence:** The loop (`src/gridbased/collisions.jl` `for o2 in (m2₋, m2, m2₊)`) builds `M`,
  `N`, `O` and their linear indices for every `(m1, m2, o2, n2)`, although `M`, `O`, `m` and `o`
  do not depend on `n2`, and the `v`-stencil of `m2` is the one that `QuadraticCollisions`
  computes (`src/gridbased/collisions.jl` `j₋ = mod1(j₁-1, quadraticcollisions.nv)`). The loop
  can be shorter. No benchmark compares the loop with a shorter form.
- **kind:** not verified
- **found:** #62

### K34 · Two testsets check words of a docstring.

- **location:** `test/gridbased/collisions.jl` `@testset "the docstrings name the invariants"`
- **evidence:** `test/gridbased/collisions.jl` `@testset "the docstrings name the invariants"` and
  `test/gridbased/collisions.jl` `@testset "the docstrings state the v-end requirement"` test
  `occursin` on the text of `@doc`, so a rewording that keeps the facts fails them and a docstring
  that names the words but is wrong passes them. The plan of the part names both checks. Whether to
  keep them is open.
- **kind:** missing test
- **found:** #62

### K36 · A metriplectic midpoint step whose particles leave the velocity domain stops with the model's `DomainError`.

- **location:** `src/methods/collision_integrator.jl` `xsol, status = _run_solve!(integrator.solver, integrator.x0, solve_params, solve_options)`
- **evidence:** With `ν = 1e6` at `step_count = 3`, all 64 particles leave the `-2.0 .. 2.0` velocity
  support and `_projection!` throws `DomainError: … 64 of 64 particles left the velocity domain …`
  from inside the solve (`src/methods/collision_integrator.jl` `xsol, status = _run_solve!(integrator.solver, integrator.x0, solve_params, solve_options)`).
  The residual returns `NaN` there and keeps the error, both members of the default `Fallback` stop
  `NONFINITE`, and the step throws that `DomainError`
  (`src/methods/collision_integrator.jl` `if catch_de && integrator.domain_error[] !== nothing`),
  so the caller sees it and not the residual-and-count `ErrorException` the author decided for a
  solve that does not converge or meets a `NaN`. The error is loud, so the solve never returns in
  silence.
- **kind:** found late
- **found:** 2026-10-04

### K48 · The collision test and its reference generator define the same fixture twice.

- **location:** `test/integration/collision_operators.jl` `function setup_1d1v(::Type{T})`
- **evidence:** `setup_1d1v` (`test/integration/collision_operators.jl` `function setup_1d1v(::Type{T})`)
  and `setup_1d2v` (`test/integration/collision_operators.jl` `function setup_1d2v(::Type{T})`) of
  the test repeat `setup_1d1v` (`test/helpers/generate_collision_reference.jl` `function setup_1d1v(::Type{T})`)
  and `setup_1d2v` (`test/helpers/generate_collision_reference.jl` `function setup_1d2v(::Type{T})`)
  of `test/helpers/generate_collision_reference.jl`, and both files define `SEED`, `N` and `N1`. A
  change to one copy that is not made in the other makes the test compare against references
  from a different input. A shared file is not a simple fix: the generator runs on the tree
  whose arithmetic is the reference, which can be a tree without the shared file.
- **kind:** missing test
- **found:** #69

### K50 · `VlasovPoisson` does not warn on an empty particle list.

- **location:** `src/models/vlasov_poisson.jl`
  `function VlasovPoisson(dist::DistributionFunction{<:Any, XD, VD}, potential)`
- **evidence:** An empty particle list is a vacuum run: the deposit gives `ρ ≡ 0` and the solve
  `ϕ ≡ 0`, and no error occurs. The author decided that `VlasovPoisson` warns in that case, and
  that inner constructor has no `@warn`. Three questions are open: the text of the message;
  whether `sodeensemble` also warns for an empty member; and whether `VlasovWithExternalFields`
  warns too. It does not: `src/models/vlasov_with_external_fields.jl`
  `An empty particle list is a vacuum run` and the "vacuum run" bullet of `CHANGELOG.md` say that
  its constructor does not warn.
- **kind:** defect
- **found:** #71

### K51 · The grid `VlasovPoisson` checks the grid size and the grid nodes with two guards and two exception types.

- **location:** `src/gridbased/vlasov_poisson_1d1v.jl:82`
- **evidence:** `_green_matrix` throws `DimensionMismatch` when `length(b) != nx` (`:82`), and
  `ArgumentError` when `b.xgrid[1:nx] != dist.x` (`:86`). The second comparison also fails on a
  wrong length, so one guard with one exception type would do. The `VlasovPoisson` docstring, the
  CHANGELOG and the guard test name `DimensionMismatch`, so the merge changes a documented
  exception. Whether to merge the two guards is open.
- **kind:** defect
- **found:** #72

### K52 · The grid `VlasovPoisson` reads two internal fields of PoissonSolvers.

- **location:** `src/gridbased/vlasov_poisson_1d1v.jl:75`
- **evidence:** `_green_matrix` reads `potential.solver` (`:75`) and `b.xgrid` (`:86`). Neither
  field has a public accessor in PoissonSolvers, so a change of the field names in PoissonSolvers
  breaks the constructor. The fix is a public accessor upstream.
- **kind:** upstream
- **found:** #72

### K54 · Projecting a spline distribution back onto particles is not implemented.

- **location:** `src/projections/distribution.jl:200`
- **evidence:** The method raises
  `error("projecting a spline distribution back onto particles is not implemented")`. Two meanings
  are available for the direction and neither is chosen: (a) draw a new particle sample from
  `f_s`, the reverse of the projection onto the spline, which is the direction a reduced model
  would lift a reduced state back onto particles with; (b) keep the particle positions and set the
  weights `w_α ∝ f_s(v_α)`, which is a quadrature of `f_s` at the positions that happen to be
  there rather than a sample of it. Each needs a rule for where `f_s < 0`, which K8 records as
  open. The docs page on the projections names the direction as absent and writes the two
  meanings out.
- **kind:** defect
- **found:** #73

### K56 · `Parameter` of `ReducedComplexityModeling` rejects distinct bounds for a one-sample range.

- **location:** `ReducedComplexityModeling` v0.5.0, `src/parameters/parameter.jl:55`
- **evidence:** `Parameter(name, minimum::DT, maximum::DT, n::Int)` builds
  `LinRange(minimum, maximum, n)`, which throws for `n == 1` when the endpoints differ:
  `julia --startup-file=no --project -e 'using ReducedComplexityModeling; Parameter(:β, 5.95, 6.05, 1)'`
  prints `ArgumentError: range(5.95, stop=6.05, length=1): endpoints differ` on the RCM 0.5.0 this
  package resolves, while `Parameter(:β, 5.95, 6.05, 2)` gives
  `Parameter{Float64, Vector{Float64}}(:β, 5.95, 6.05, [5.95, 6.05])`. A one-sample sweep is
  supported through `Parameter(:β, [6.0])` or equal bounds, `Parameter(:β, 6.0, 6.0, 1)`:
  each gives a `ParameterSpace` of length 1 and `size(Snapshots(Float64, 2, 100, 16, 11, ps).X)`
  is `(2, 100, 11, 1)`.
- **kind:** upstream
- **found:** #75

### K61 · A non-finite reduced coordinate or particle position raises `InexactError` instead of returning a value.

- **location:** `src/particles/electric_field.jl`
- **evidence:** A `NaN` or an `Inf` in the reduced coordinates `X` reaches `evaluate_all!`,
  where the cell index is not an integer. Calling a `ReducedElectricField` with
  `X[1] = T(NaN)` or `X[1] = T(Inf)` raises `InexactError`: the recorded output is
  `Float32 Inf X => InexactError: Int64(NaN32)`, `Float32 NaN X => InexactError: Int64(NaN32)`,
  `Float64 Inf X => InexactError: Int64(NaN)` and `Float64 NaN X => InexactError: Int64(NaN)`.
  A `NaN` or an `Inf` position reaches the same error through a `PoissonField`. Neither field
  guards non-finite input, so a march that produces it stops at the step that deposits it.
- **kind:** found late
- **found:** #78, which adds no guard and no test for non-finite coordinates.

### K65 · `best_and_worst` names one parameter as both the best and the worst when a reduced growth rate is `NaN`.

- **location:** `src/particles/diagnostics.jl:220`
- **evidence:** `best_and_worst([1.0, 2, 3], [1.0, NaN, 3.5])` returns `(2, 2)`. A `NaN` in
  `abs.(γr .- γh)` leaves `argmin` and `argmax` at the same index. `NaN` and `Inf` propagate by
  design, with no guard, so the pair of indices is the caller's to read.
- **kind:** found late
- **found:** 2026-10-17

### K66 · `saved_indices` returns a wrapped three-quarter index for a very large `nₛ`.

- **location:** `src/particles/diagnostics.jl:116`
- **evidence:** `saved_indices(4611686018427387903)` returns
  `(4611686018427387903, -1152921504606846976, 2305843009213693952)`: `3 * (nₛ - 1)` overflows
  `Int` above about `2^62`. The docstring states this closed form, so no wider arithmetic is added.
- **kind:** found late
- **found:** 2026-10-17

### K69 · The legend of `plot_series` overflows its axis for many labelled series.

- **location:** `ext/VlasovMethodsMakieExt.jl` `function VlasovMethods.plot_series(`
- **evidence:** at the default figure size of `600 × 450`, the legend of 20 labelled series is
  481 px high in an axis of 375 px, on `05431f10`; 10 series give 251 px.
  `scripts/bump_on_tail_testing.jl` draws its 30-series figures of items 26 and 27 without
  labels and adds a legend of one entry per model. Its figures of items 24 and 25 label one series
  per sample, so at the default of 10 samples no figure of the scripts shows the overflow.
- **kind:** found late
- **found:** 2026-10-23

### K76 · A numeric flag of `scripts/options.jl` is taken as given, so a bad value fails inside the run.

- **location:** `scripts/options.jl` `parse_value(::T, value) where {T <: Number}`
- **evidence:** a numeric default is read with `parse(T, value)` and never range-checked, so
  `julia --project=scripts scripts/vlasov_poisson.jl --tstep 0` exits 1 on `ArgumentError: range
  step cannot be zero`, raised by `Base`'s `(::Colon)` from `src/methods/splitting.jl`, and the
  message names neither the flag nor the value. The drivers that parse a `--tstep` are
  `lenard_bernstein.jl`, `profile.jl` and `vlasov_poisson.jl`.
- **kind:** defect
- **found:** 2026-10-26

### K77 · The Downgrade job cannot add CairoMakie to the manifest that its floor resolve leaves.

- **location:** `.github/workflows/CI.yml`, the `Downgrade - ubuntu-latest` job
- **evidence:** the `forcedeps` step passes every direct floor and freezes a manifest in which
  `ReducedComplexityModeling` 0.5 brings `KernelAbstractions` 0.9.45, LLVM 10.4.2 and `CEnum`
  1.0.0. The test step then adds the test-only `CairoMakie` with `ALLOW_RERESOLVE: false` and stops
  on `Unsatisfiable requirements detected for package FreeType`: `CEnum` 1.0.0 admits only FreeType
  2.1, and `CairoMakie` 0.15 needs FreeType 3.0–4.1.1 (PR #96, run 41146492438, job
  124372699434). The resolve of the test environment with CairoMakie in it has a solution: every
  other CI job resolves and passes. The test-only dependencies are not in the floor resolve, so the
  job cannot see this before the test step.
- **kind:** upstream
- **found:** #96

### K79 · `GeometricIntegrator(model, tspan, tstep, method)` for a 1D1V grid model does not infer a concrete type.

- **location:** `GeometricEquations` v0.21.6, `src/problems/equation_problem.jl:82`
- **evidence:** the constructor builds its `ODEProblem` with GeometricEquations
  (`src/gridbased/vlasov_poisson_1d1v.jl:129-131` on `8937e91`). `EquationProblem` sets its first
  type parameter with `superType = eval(typeof(equ).name.name)`, which inference does not see
  through. `Base.return_types` of `GeometricIntegrator(model, tspan, 0.05, RK4())` on a 64 × 128
  linear Landau model gives a `Union` of two `UnionAll` types over
  `EquationProblem{_A, …} where _A<:GeometricEquation`. An `ODEProblem` with no parameters infers
  `EquationProblem{_A, …}` too. The `@NamedTuple{arakawa::DataType, …}` in the `ODE` type
  parameter is also the run-time type, so it is not the cause. The object built at run time has
  concrete field types, so a caller that steps it behind a function barrier runs at full speed. A
  step loop in the same function as the call dispatches at run time: on 64 × 128 one `RK4()` step
  takes 2.72–2.76e-4 s, and of the 10.7 kB that a step allocates, about 2 kB is boxing and
  dynamic dispatch. A function barrier around the step loop changes the time per step by a factor
  of 0.99–1.06, within the noise of the machine. Measured in the experiment
  VlasovReductionBenchmark, which records it as its K4.
- **kind:** upstream
- **found:** 2026-10-31

### K81 · The Lenard-Bernstein right-hand sides of a `Float32` state differ from those of a `Float64` state by 1.6e-5 to 3.6e-5 on 2000 particles, and no cause is located.

- **location:** `src/projections/distribution.jl:28`
- **evidence:** the deposit `_deposit!` adds into the load vector with a plain sum in the state's
  element type: `rhs[j] += w * buf[t]` (`:28`) in one velocity dimension and
  `rhs[idx...] += val` (`:55`) in several, once per particle. The particle sums of
  `compute_coefficients` and `compute_coefficients_rclb` use compensated summation, and the
  right-hand sides did not change with it. Probe on `32dbd62`, and again on `6dc3a9f` with the
  same figures, Julia 1.13, 17 cubic `Free`
  basis functions on `(-2, 2)`, velocities uniform on `(-2, 2)` from `StableRNG(20261102)`, equal
  weights `1/N`, a `Float64` model: `max|v̇32 − v̇64| / max|v̇64|` of the `Float32` state against
  the `Float64` state is 2.7e-6 (`LenardBernstein`), 3.2e-6 (`ConservativeLenardBernstein`) and
  3.1e-6 (`RescaledConservativeLenardBernstein`) at N = 256, and 1.6e-5, 2.3e-5 and 3.6e-5 at
  N = 2000. The `Float64` state against a `BigFloat` state is 2.2e-15 to 5.6e-14 at those sizes.
  `LenardBernstein` has no coefficient sums and shows the same gap. Replacing the plain sum at
  `:28` with Kahan summation changes the `Float32` gaps by less than 1e-9 and leaves their
  digits as above, so the deposit of the one-dimensional case is not the cause. The gap stays
  when the `Float64` evaluation takes the velocities rounded to `Float32` (1.3e-6 to 1.4e-6 at
  N = 256, 1.4e-5 to 3.2e-5 at N = 2000), so the rounding of the input is not the cause either.
  The multi-dimensional deposit at `:55` is not probed. Which `Float32` step sets the gap is
  not measured.
- **kind:** not verified
- **found:** #101

### K83 · The odd latent coordinates of the tied grid and low-rank frontends agree with the spline frontend at a lower order than the even ones.

- **location:** `ext/MultiModalAutoEncoderExt.jl`
- **evidence:** `BilinearStiefelLayer` and `LowRankStiefelLayer` share one velocity basis between
  the even and the odd coordinates, and the spline factor applies `R⁺` to the even half and `R⁻`
  to the odd half, with `R⁺ ≠ R⁻` near `v = 0`. `tie_continuum_frontends!` therefore ties the
  velocity bases through the even modes. Probe at `p = 3`, `V = 8`, with the modes of
  `tie_errors` in `test/rom/multimodal_vlasov_frontends.jl` and `f = (1 + 0.1 cos x) v M(v)`:
  `‖p_spline − p_grid‖` is 2.8e-2, 7.8e-3, 2.0e-3 and 5.1e-4 at `N = 17, 33, 65, 129`, an order
  of 2, where the even coordinates of `(1 + 0.1 cos x) M(v)` reach a fitted order of 4.3. A tie
  of both parities needs a velocity basis per parity in the layers.
- **kind:** found late
- **found:** 2026-11-03

### K87 · The entropy paths refuse `f_s = 0`, although `f log|f|` has a limit there.

- **location:** `src/entropies/collision_entropy.jl`
- **evidence:** `CollisionEntropy` calls `_check_log_defined` at every quadrature node, which
  throws a `DomainError` where `f_s` is zero. The integrand `f log|f|` tends to `0` as `f → 0`,
  so it could take the value `0` at such a node by continuity and accept it. `compute_J!`
  (`src/entropies/collision_entropy.jl` and `src/models/landau.jl`) projects `1 + log|f_s|`
  itself, which has no finite value at `f_s = 0`, so its refusal stays. The testsets "a zero
  projection throws" of `test/distributions/spline_distribution.jl` and
  `test/models/lenard_bernstein_buffers.jl` assert the current behaviour of the entropy paths.
- **kind:** defect
- **found:** #111

### K88 · The right-hand side of `MetriplecticLenardBernstein` throws under the Dougherty bracket where the centred temperature `θ` is not positive, as for all particles at one velocity, where its exact value is a finite zero.

- **location:** `src/models/lenard_bernstein_metriplectic.jl`
- **evidence:** `metriplectic_rhs!` calls `_check_velocity_spread` before `bracket_rhs!` for
  either bracket, and the check throws a `DomainError` where the centred temperature `θ` is at
  most zero or at most `eps(T) ε`. Under `DoughertyBracket`, the terms of `bracket_rhs!` carry
  the factors `θ` and `v - u`, which for particles at one velocity `v = u` are all zero in exact
  arithmetic, so the exact right-hand side is a finite zero and the throw is stricter than the
  form needs. Under `JeyakumarBracket` the factor `1 / θ` is undefined there, so the throw is
  needed. The testset "a degenerate velocity set throws" of
  `test/models/lenard_bernstein_metriplectic.jl` asserts the throw for both brackets.
- **kind:** defect
- **found:** #112

### K91 · The anisotropy rate of the 1600-particle bi-Maxwellian does not converge monotonically under mesh refinement.

- **location:** `test/examples/reference_cases.jl`, testset "the rate at 16 × 16 cells, and the
  8 × 8 control"
- **evidence:** the rate of `fitted_rate` (30 steps, `abstol = 1e-7`, the default `max_iters` and
  default `GeometricSolvers` Anderson fallback) on the sample `rate_sample(1600)` with
  `reference_model(v, w; ncell, L = 3.0)` at `Δt = 1e-5`, Julia 1.13.4:

  | cells | fitted rate |
  |--:|:--|
  | 8 × 8 | 10.246 |
  | 12 × 12 | 8.0305 |
  | 16 × 16 | 8.1073 |
  | 20 × 20 | 7.4254 |
  | 24 × 24 | 8.2625 |
  | 32 × 32 | 7.7140 |

  The closed rate is `8`. Every mesh converges under the default Anderson fallback (plain Picard
  fails at 12 × 12, 24 × 24 and 32 × 32 cells). The 12 × 12, 16 × 16, 24 × 24 and 32 × 32 meshes
  lie within 5 % of 8, while 20 × 20 lies outside it (`7.4254`), so the agreement at 16 × 16 is
  not shown to be a monotonically converged one on a single 1600-particle sample. The control of
  the testset is the 8 × 8 row, and it shows only that the rate depends on the mesh. On
  `[-4, 4]²` at 8 × 8 cells the rate is 1.859 at `Δt = 1e-4` and 1.9574 at `Δt = 1e-5`.
- **kind:** defect
- **found:** #119

### K94 · The figure drivers of the Lenard–Bernstein manuscript stop where the projection is not positive at a particle: figures 1, 2, 7 and 8 at the manuscript's parameters, figures 3 to 6 at some seeds, and figure 11 with the seed 1234, where the right-hand side of `LenardBernstein` divides by `f_s` without checking its sign.

- **location:** `src/models/lenard_bernstein_conservative.jl` `fα > 0 || throw(DomainError(fα,`
- **evidence:** `compute_coefficients` of `ConservativeLenardBernstein` throws a `DomainError`
  where `f_s ≤ 0` at a particle (`src/models/lenard_bernstein_conservative.jl` `fα > 0 || throw(DomainError(fα,`),
  and the manuscripts' parameters reach it:
  one run of `julia --project=scripts scripts/pd_lb_fig1_2.jl --knots uniform` at its default
  `--seed 1`, with Julia 1.13.4 on 2026-11-20, prints `nbasis =     25: the operator stops: the
  projected distribution is non-positive at v = 3.9517739700081314`, and the same for
  `npart =   3162` at
  `v = -3.280449770438173` and `npart =  17783` at `v = -3.815087083306259`. The sweeps leave
  these points out of figures 1 and 2, record `stopped_at = 25` and `stopped_at = 3162`, and
  exit 0. Which points stop depends on the sample: over the seeds 1 to 20, `M = 25` stops at
  every seed, and 1 to 8 of the 13 values of `N` stop.
  `julia --project=scripts scripts/pd_lb_fig3_6.jl --seed 1 --knots uniform` stops in the second
  step of its run of 1000 particles (`t = 0.0016`), where the projection is `−2.66e-4` at
  `v = 4.93`. Over the seeds 1 to 20, the run of 1000 particles to `t = 1` stops at 7 (1, 4, 7,
  8, 9, 12, 14), the run of 200 particles at 4 (4, 9, 11, 19); the seed 2 completes both
  on the uniform knots.
  `julia --project=scripts scripts/pd_lb_fig7_8.jl --knots uniform` stops in the step 1768 to
  `t = 1.4144`, where the projection is `−1.58e-7` at `v = −6.42`; it writes
  `pd_lb_fig7_8.hdf5` with `stopped_at = 1.4144`, writes no figure and exits non-zero. The stop
  of figures 7 and 8 occurs at the end state of a Newton solve that returns at the residual
  `1.14e-10` (K8); the stop of figures 3 to 5 at the seed 1 occurs at an iterate of a Newton
  solve that does not converge (the `stop_state` case below).
  `collisional_vectorfield!` of `LenardBernstein` evaluates `f_s'/f_s + v` at each particle
  (`src/models/lenard_bernstein.jl` `v̇[α] = -ν * (evaluate!(values, fs, vα, 1) / evaluate!(values, fs, vα) + vα)`)
  and does not refuse `f_s ≤ 0`. Where an iterate of the Newton solve of the implicit midpoint
  rule meets a small or negative `f_s` in the tail, the ratio sends a particle out of `[−10, 10]`,
  and the projection throws its `DomainError` naming the domain rather than the sign of `f_s`.
  `julia --project=scripts scripts/pd_lb_fig11.jl --seed 1234 --knots uniform` stops at step 7
  (`t = 0.035`) with `DomainError with -10.0 .. 10.0: 1 of 1000 particles left the velocity
  domain`, while the seeds
  1, 2 and 3 complete the 200 steps, and the same run with the package's own `RK438` integrator
  and the seed 1234 completes them. Solving the implicit midpoint step of `pd_lb_fig11.jl --seed
  1234` directly with `GeometricSolvers.Anderson(Picard(; damping = 0.5), 8; c_s = 0.01,
  M_alpha = 1e4)` completes all 200 steps; `pd_lb_fig11.jl` still routes through
  `GeometricIntegrators` until its `GeometricSolvers` extension lands.
  `julia --startup-file=no --project=scripts scripts/velocity_knots.jl` runs these cases on the
  manuscript's uniform knots and on knots at the quantiles of the initial sample (the same `M`, the
  ends `±10`, the breakpoints between them at the levels `k / (M − 3)`, fixed for the run). One
  run, with Julia 1.13.4, VlasovMethods 0.5.1, SimpleSplines 0.5.0, GeometricIntegrators 0.19.1
  and GeometricSolvers 0.1.1 on 2026-12-02, at a load average of 39 to 40, gives on the uniform
  knots the stops above: figure 1 at `M = 25` at 20 of the seeds 1 to 20, figure 2 at 1 to 8 of
  13 `N` (66 stops), the runs of `pd_lb_fig3_6.jl` at the seeds 1, 4, 7, 8, 9, 12, 14 (1000
  particles) and 4, 9, 11, 19 (200 particles), and `pd_lb_fig7_8.jl` at step 1768 (`t = 1.4144`),
  `f_s = −1.585e-7` at `v = −6.4191`, after 351 s. On the quantile knots, figure 1 at `M = 25`
  stops at 20 of 20 seeds (seed 1: `f_s = −1.53e-3` at `v = 3.88`); figure 2 stops at 4 to 7 of 13
  `N` (109 stops; at 19 or 20 seeds for each `N ≥ 17783`); the runs of `pd_lb_fig3_6.jl` stop in
  their first step at 20 seeds (1000 particles) and 19 seeds (200 particles; seed 8 reaches
  `t = 1`), at `v` from 1.41 to 2.62 or from 5.54 to 6.13 (seed 1, 1000 particles:
  `f_s = −2.37e-2` at `v = 2.48`); and `pd_lb_fig7_8.jl` stops at step 43 (`t = 0.0344`),
  `f_s = −1.461e-4` at `v = 5.302`. The value and the position of a stop come from the evaluation
  of the right-hand side that throws during the step. The mass matrix has the condition number
  26.7 (`M = 25`) and 26.8 (`M = 41`) on the uniform knots, and 196 to 732 on the quantile knots.
  On both knot vectors the largest absolute change of the particle mass, momentum and energy over
  the steps reached is below `2e-15`.
  The same script runs the cases on two knot vectors that are coarser in the tails: equal cells on
  the core between the 0.5 % and 99.5 % quantiles of the initial sample, and 2 (`tails2`) or 8
  (`tails8`) cells on each side whose widths grow geometrically to `±10`. One run on the same day,
  at a load average of 129 to 156: figure 1 at `M = 25` stops at 5 of 20 seeds (4, 5, 11, 14, 17)
  on `tails2` and at none on `tails8`; figure 2 stops at 0 to 5 of 13 `N` on both (32 and 38 stops
  in all); the runs of `pd_lb_fig3_6.jl` with 1000 particles stop at 10 seeds on `tails2` (2, 3, 4,
  9, 12, 14, 16, 17, 19, 20; steps 1 to 370, eight of them at `v` from 5.77 to 6.47) and at 3 on
  `tails8` (2, 9, 12; each in step 1, at `v` from −0.66 to −0.42), those with 200 particles at 6
  (2, 3, 5, 7, 12, 14) and at 5 seeds (9, 10, 12, 17, 19), one of each where particles leave the
  domain (1 and 149 of 200) and the rest at `f_s ≤ 0`. At the seed 1 the four runs of
  `pd_lb_fig3_6.jl` reach `t = 1`, and `pd_lb_fig7_8.jl` stops at step 347 (`t = 0.2776`) on
  `tails2`, where 2 particles leave the domain, and reaches `t = 5` on `tails8`. The condition
  numbers are 103 to 344 (`tails2`) and 24.9 to 147 (`tails8`); in the runs at the seed 1 the
  largest change of mass, momentum and energy is below `5e-15`. During the sweeps SimpleSolvers
  warns 13 times (`tails2`) and 4 times (`tails8`) that the solver stagnates at a residual of
  `5.1e-14` to `1.7e-13`, above its `f_abstol = 4.4e-14`; the runs go on, and the sweeps on the
  uniform and quantile knots print no such warning.
  The case `stop_state` of the script reruns the stops of the uniform knots through a logging
  copy of the package's right-hand side of `ConservativeLenardBernstein`, and solves the
  stopping step again with a copy that does not check `f_s > 0` (on the stored state before the
  step, where `f_s > 0`, the two agree to `0` of the largest velocity, and both runs reach that
  state with a difference of `0`). In
  `pd_lb_fig7_8.jl` the Newton solve of step 1768 takes the residual from `1.20e-1` to `1.41e-10`
  by its fifth Jacobian; over the next 13 Jacobians it stays between `1.14e-10` and `1.41e-10`,
  and the solve returns at `1.14e-10` after 18 Jacobians. The throw is the evaluation of the
  vector field at the end state `q_1768` after the update, which the run does not store: there
  `f_s = −1.5847e-7` at one particle, `v = −6.4191`, and at the midpoint of the step `f_s > 0`
  (minimum `1.9447e-7`); the solve without the check gives the same end state. In
  `pd_lb_fig3_6.jl --seed 1` with 1000 particles, the throw at step 2 is the first residual
  evaluation after the third Jacobian, at an iterate with the residual `2.13e2` (first midpoint:
  `2.11e1`); the update does not run. Without the check the solve does not converge: the residual
  stays between `1.83e1` and `6.91e2` over seven Jacobians, until a trial iterate takes one
  particle out of `[−10, 10]` and the projection throws its `DomainError`; at its last midpoint
  inside the domain `f_s > 0` (minimum `2.42e-4`).
  Figures 1 and 2 have no step solve. Not measured: the exit status of the solve of step 1768,
  which the record does not keep; whether another nonlinear solver converges in step 2 of
  `pd_lb_fig3_6.jl --seed 1`; and the state of the other stops of `pd_lb_fig3_6.jl` on the
  uniform knots (the seeds 4, 7, 8, 9, 12, 14 with 1000 particles and 4, 9, 11, 19 with 200).
  `pd_lb_fig3_6.jl`, `pd_lb_fig7_8.jl`, `pd_lb_fig9_10.jl` and `pd_lb_fig11.jl` build their basis
  on the `tails8` knots by default (`DRIVER_KNOTS` of `scripts/pd_lb_common.jl`), from the initial
  sample of each run; `pd_lb_fig1_2.jl` builds it on the uniform knots by default (K184).
  `--knots uniform` gives the uniform knots of the commands above, whose datasets and stops it
  reproduces exactly. One run of each of the four drivers with its defaults, and of
  `pd_lb_fig1_2.jl` with `--knots tails8`, with Julia 1.13.4, VlasovMethods 0.5.1, SimpleSplines
  0.5.0, GeometricIntegrators 0.19.1 and GeometricSolvers 0.1.1 on 2026-12-02, at a load average
  of 4.4 to 11.6: `pd_lb_fig1_2.jl --knots tails8` stops figure 1 at `M = 24` (`f_s ≤ 0` at
  `v = −3.70`) and figure 2 at `N = 316` (`v = 2.10`) and `N = 56234` (`v = −4.52`), and exits 0
  (exponents `0.071` and `1.11`, K184); `pd_lb_fig3_6.jl` at its default seed 1 reaches `t = 1`
  in both of its runs, and at the seed 2 stops its run of 1000 particles in step 1
  (`t = 0.0008`), where `f_s = −9.71e-4` at `v = −0.661`, and exits non-zero; `pd_lb_fig7_8.jl`
  reaches `t = 5` in 1117 s; `pd_lb_fig9_10.jl` reaches `t = 1`, where SimpleSolvers warns 3 times
  that the solver stagnates at a residual of `5.7e-14` to `6.6e-14`; and `pd_lb_fig11.jl` reaches
  `t = 1` with the relative errors `7.0e-4`, `1.6e-3` and `2.4e-3`. The quick runs of
  `scripts/gate.jl` on their default knots exit 0; the quick run of `pd_lb_fig1_2.jl` with
  `--knots tails8` stops figure 2 at `N = 316`.
- **kind:** defect
- **found:** 2026-11-07

### K100 · Inference does not give a concrete type for `GeometricIntegrator(model, tspan, tstep[, method])` of `LenardBernstein`, `ConservativeLenardBernstein` and `RescaledConservativeLenardBernstein`, because the `ODEProblem` constructor of GeometricEquations and the Newton solver of GeometricSolvers infer free type parameters.

- **location:** `src/models/lenard_bernstein_conservative.jl` `function GeometricIntegrator(`
- **evidence:** For each of the three models, `Base.return_types` of the constructor is not
  concrete, a `UnionAll` over `ET <: EquationProblem` or a `Union`, with or without the method
  argument; the object that the call returns has a concrete type. The constructors
  (`src/models/lenard_bernstein.jl` `function GeometricIntegrator(`,
  `src/models/lenard_bernstein_conservative.jl` `function GeometricIntegrator(`,
  `src/models/rescaled_lenard_bernstein_conservative.jl` `function GeometricIntegrator(`) only
  call `ODEProblem` and `Integrators.GeometricIntegrator`, and both calls infer free parameters on
  a toy problem, with GeometricEquations 0.21.9, GeometricIntegrators 0.21.0,
  GeometricIntegratorsBase 0.8.1 and GeometricSolvers 0.1.8:
  ```julia
  using GeometricEquations: ODEProblem
  using GeometricIntegrators: ImplicitMidpoint, Integrators
  f!(v, t, q, p) = (v .= -q; v)
  build(q) = ODEProblem(f!, (0.0, 1.0), 0.1, q; parameters = (ν = 1.0,))
  equ = build(rand(5))
  pt = only(Base.return_types(build, (Vector{Float64},)))
  it = only(Base.return_types(Integrators.GeometricIntegrator, (typeof(equ), ImplicitMidpoint)))
  println(isconcretetype(typeof(equ)), " ", pt.var, " ", it.var)
  ```
  prints `true _A<:GeometricEquations.GeometricEquation ST<:(GeometricSolvers.NonlinearSolver{…,
  S, …} where {S<:(GeometricSolvers.NewtonState{JP, VP, …} where
  {JP<:(GeometricSolvers.ChunkedForwardDiff{_A, …} where {_A, …}), …})})`: the problem's
  equation parameter is free with or without the keyword `parameters`, and the solver's is free
  through the chunk size `N` of `GeometricSolvers.ChunkedForwardDiff`, which
  `ForwardDiff.pickchunksize(n)` takes from the length `n` of the iterate at run time
  (GeometricSolvers 0.1.8, `src/ad/chunked.jl:48`).
- **kind:** upstream
- **found:** #129

### K101 · On Julia 1.14.0-alpha2, Pkg refuses the multi-range `[compat]` entries of `test/Project.toml` under `force_latest_compatible_version`, so the jobs "Julia pre" and "Julia nightly" fail on every Dependabot pull request.

- **location:** `test/Project.toml:54`, `JET = "0.10.1, 0.11, 0.12, 0.13"`, and `:59`,
  `StableRNGs = "0.1, 1"`
- **evidence:** julia-runtest sets `force_latest_compatible_version = true` on a Dependabot pull
  request, and on Julia 1.14.0-alpha2 `Pkg.test(; force_latest_compatible_version = true)` stops
  with `inconsistency between compat values and string representation` before any test runs (PR
  #131, run 42444532599, job 128620570142,
  https://github.com/JuliaPlasma/VlasovMethods.jl/actions/runs/42444532599/job/128620570142).
  Neither job is a required check; `main` and other pull requests pass both, because the option is
  off there. One `[compat]` entry with more than one range is enough. The CI steps of a Dependabot
  pull request, instantiate and then
  `Pkg.test(; force_latest_compatible_version = true, allow_reresolve = true)`, under Julia
  1.14.0-alpha2 fail with that error on `main` at `97b1eeb` and on the head `0e11494` of #131;
  on `main` they pass with both entries at one range and fail with only `StableRNGs = "0.1, 1"`.
  The cause is in Pkg: `apply_force_latest_compatible_version!` narrows the value of a compat entry
  in place and leaves its string (`Operations.jl:4910` of the Pkg in 1.14.0-alpha2), and when a
  later step writes the project, `destructure` (`project.jl:294-295`) refuses an entry whose value
  differs from `semver_spec` of its string. It is reported as JuliaLang/Pkg.jl#4902, which is
  open. One more condition of the trigger is not known: a minimal package with
  `StableRNGs = "0.1, 1"` in its test project passes. The two entries span several ranges on
  purpose, so narrowing them is not a fix. The fix is a Pkg in a Julia 1.14 release whose
  `apply_force_latest_compatible_version!` keeps the string of an entry consistent with its value;
  the entry leaves this file when the pre job passes on a Dependabot pull request.
- **kind:** upstream
- **found:** #131

### K102 · `Landau` checks the kernel exponent `γ > -6` on the `γ` it is given, but `kernel` evaluates `T(γ)` in the element type `T` of the state, so a `Float32` model accepts a `γ` that rounds to the refused `-6`.

- **location:** `src/models/landau.jl` `function _check_landau_exponent(`
- **evidence:** with the `Float32` fixture of `test/models/landau.jl`,
  `Landau(pdist, CollisionEntropy(sdist); γ = -5.999999999)` builds a model with
  `landau.γ = -5.999999999`, and `Float32(-5.999999999) == -6.0f0`, the exponent for which the
  double integral of `𝕃` diverges in two dimensions; `γ = -6.0` throws the `ArgumentError`. The
  check also has no upper bound: a finite `γ` above `-6` passes for any size. No test and no caller
  uses a `γ` near `-6`. The fix checks `T(γ)` with the `T` of the particle state.
- **kind:** defect
- **found:** #114

### K103 · The field `caches` of `CacheDict` has the abstract value type `Cache`.

- **location:** `src/cache.jl` `caches::Dict{DataType, Cache}`
- **evidence:** `caches::Dict{DataType, Cache}` holds the caches of one model, keyed by element
  type, on `1e60db3`. The constructor (`src/cache.jl` `function CacheDict(p)`) stores the model's
  own cache under its `eltype`, and the models build it as
  `CacheDict(LenardBernsteinCache(dist, ent.distribution))`
  (`src/models/lenard_bernstein.jl` `cache = CacheDict(LenardBernsteinCache(dist, ent.distribution))`,
  and the same in the other collision models and
  `src/gridbased/vlasov_poisson_1d1v.jl` `cache = CacheDict(buffers)`). `getindex`
  (`src/cache.jl` `Base.getindex(c::CacheDict, T::DataType)`) builds a missing cache with
  `Cache(T, parent(c))` and asserts the result `::CacheType(T, parent(c))`, so a read such as
  `model.cache[ST]` (`src/models/lenard_bernstein.jl` `(; sdist, rhs, values) = model.cache[ST]`)
  infers the concrete cache type from that assertion and not from the field. Each read still takes
  a `Dict` lookup of an abstract value and a type check. `fieldtype(VlasovMethods.CacheDict, :caches)`
  returns `Dict{DataType, VlasovMethods.Cache}`, and `isabstracttype(VlasovMethods.Cache)` returns
  `true`. A check of concrete field types, such as `concrete-fields.jl`, flags such a cache by
  design: it reports `VlasovMethods.CacheDict.caches::Dict{DataType, VlasovMethods.Cache}`. The
  `CacheDict` of GeometricIntegratorsBase has the same pattern. The fix is a design decision: for
  example, a structure with one concrete field per element type that the model uses, in place of
  the `Dict`, decided together with GeometricIntegratorsBase.
- **kind:** defect
- **found:** 2026-11-09

### K106 · `scripts/gate.jl` requires the quick run of `pd_lb_fig3_6.jl` to reach its final time, which it does at the default seed but not at every seed, so a change that only changes the sample can fail the gate.

- **location:** `scripts/gate.jl` `jobs = [start(script, ["--quick"])`
- **evidence:** the gate runs `pd_lb_fig3_6.jl --quick` and checks that it exits 0. The
  quick run takes 200 particles to `t = 0.05`, and where the projection is not positive at a
  particle (K94), the run stops and exits non-zero. Over the seeds 1 to 20, a run of 200
  particles of `pd_lb_fig3_6.jl` on the uniform knots stops before `t = 0.05` at 4 seeds (4, 9,
  11, 19), not at the seeds 1 and 2. The quick run of the gate is on the driver's default
  `tails8` knots and default seed 1, where it reaches `t = 0.05`; on the `tails8` knots, with
  Julia 1.13.4 on 2026-12-02, it stops before `t = 0.05` at 5 of the seeds 1 to 20 (9, 10, 12,
  17, 19). A gate that reads a stop with a consistent record as a pass, as it reads the sweeps of
  `pd_lb_fig1_2.jl`, would not depend on the sample.
- **kind:** defect
- **found:** 2026-11-20

### K107 · The quick rate check of the metriplectic shifted normal meets its tolerance of 5 % at the quick default seed but not at every seed.

- **location:** `scripts/gate.jl` `const MPLB_RATE_TOLERANCE`
- **evidence:** the gate checks that the fitted rate of each quick shifted normal run, 200
  particles to `t = 0.05`, lies within `MPLB_RATE_TOLERANCE = 0.05` of its closed form (`scripts/gate.jl` `check(difference ≤ MPLB_RATE_TOLERANCE`),
  and the driver exits non-zero at its default `--tolerance 0.05`. At the quick default seed 2 of
  `scripts/lenard_bernstein.jl` the fits differ by `3.900e-2` (Dougherty) and `1.259e-2`
  (Jeyakumar), Julia 1.13.5. At the seed 1, the Dougherty fit differs by `4.466e-3`, and the run
  then stops in its march (K252). With the solve of 2026-11-20, the fits at the seed 1 differed by
  `2.5e-2` and `3.6e-2`, and over the seeds 1 to 20 by `4.7e-3` to `1.1e-1` and `3.0e-3` to
  `1.5e-1`; 6 seeds missed 5 % with one bracket or both (2, 6, 9, 14, 16, 19), and the controls
  stayed `0.78` and `0.49` away or more. At the manuscript's 1000 particles to `t = 1`, every seed
  from 1 to 20 met 5 %, with differences below `1e-2`.
- **kind:** defect
- **found:** 2026-11-20

### K108 · `GridDistribution(values, xdomain, vdomain)` accepts a reversed x or v domain, whose negative step gives negative moment weights and makes `LowRankDistribution(dist, r)` throw a `DomainError`.

- **location:** `src/distributions/grid_distribution.jl`
  `function GridDistribution(values::AbstractMatrix{DT}, xdomain, vdomain) where {DT}`
- **evidence:** the constructor builds `range(first(domain), last(domain))` without a check of the
  order, so `step(dist.v) < 0` for `vdomain = (10, -10)` and `step(dist.x) < 0` for
  `xdomain = (4π, 0)`. On the `24 × 40` grid of the smooth fixture of
  `test/lowrank/distribution.jl`, `velocity_moments(dist).density[1]` is `-1.69` with
  `vdomain = (10.0, -10.0)`, against `1.69` with `(-10.0, 10.0)`. `LowRankDistribution(dist, 4)`
  then throws a `DomainError` (`sqrt was called with a negative real argument`), from
  `src/lowrank/grid_space.jl` `s = sqrt(h)` for the reversed v domain, and from
  `src/lowrank/distribution.jl` `w = sqrt(hx * hv)` for the reversed x domain. Whether a
  reversed domain is refused or reordered is not decided; the check belongs in the constructor of
  `GridDistribution`, so that every consumer of its grid gets it.
- **kind:** defect
- **found:** 2026-11-21

### K110 · The edge, rank-guard and run-driver testsets of the BUG tests run on 16, 24 or 32 nodes of `v ∈ [−10, 10]`, where f at `±10` does not stay below `1e-14` of its largest value.

- **location:** `test/lowrank/bug.jl` `@testset "the edges of the step, $T"`
- **evidence:** the fixture of `test/lowrank/bug.jl` `@testset "a rank outside the bounds, $T"`,
  the seven fixtures of `test/lowrank/bug.jl` `@testset "the edges of the step, $T"` and the fixture
  of `test/lowrank/bug.jl` `@testset "the run driver, $T"`. After
  5 steps of `τ = 0.05` from the rank-3 factorisation `LowRankDistribution(dist, 3)` of
  `(1 + 0.3 cos(x/2)) M(v)` on `16 × 24` nodes of `[0, 4π) × [−10, 10]` with the model's Green's
  matrix (the first fixture of the edge testset and the fixture of the run driver), f at `±10` is
  `8.1e-14` (`BUG()`), `7.9e-14`
  (`AugmentedBUG()`) and `4.2e-12` (`MidpointBUG()`) of its largest value in Float64, and
  `8.3e-9`, `4.4e-6` and `1.2e-6` in Float32; at `t = 0` it is `2.1e-22`. The plan's velocity-domain rule asks for round-off, and
  its spec names `1e-14`; the fixtures of the numerical bounds run on 64 velocity nodes for this
  reason. Whether the boundary values change an assertion of these testsets is not checked.
- **kind:** not verified
- **found:** 2026-11-23

### K112 · The element-type assertions on the factors of a `LowRankDistribution` after a step cannot fail, so a promotion inside `lowrank_step!` is not seen there.

- **location:** `test/lowrank/projector_splitting.jl` `function check_factors(Y, P, r)`
- **evidence:** `@test eltype(Y.X) === eltype(Y.S) === eltype(Y.V) === T` in
  `test/lowrank/projector_splitting.jl` `function check_factors(Y, P, r)` and in
  `test/lowrank/projector_splitting.jl` `@testset "Full rank reproduces the full-order model`,
  and the same assertion on `Ya` against `Float32`,
  `test/lowrank/projector_splitting.jl` `@test eltype(Ya.X) === eltype(Ya.S) === eltype(Ya.V) === Float32`.
  The exactness testset, `test/lowrank/projector_splitting.jl` `@testset "Exactness of Lie on a rank-$r path`,
  asserts no element type, and an assertion on `Y` there
  could not fail either. `LowRankDistribution` is a mutable struct whose factor fields have the
  concrete types of its parameters, so the assignment `Y.X, Y.S, Y.V, Y.nfixed = …` in the step
  converts a `Float64` matrix to the field's type. A `Float32` state fails on a promoted `τ` only
  because the fields of `LowRankFields1D1V` take `Matrix{T}` alone and raise a `MethodError`;
  with a generic field, such as the test's `PathField`, a promotion inside the step would pass
  these assertions. An assertion on a value the step computes, such as the `K` that a logging
  field receives, would see it.
- **kind:** missing test
- **found:** 2026-11-23

### K113 · Seven testsets of the bounded velocity closure assert no element type of their results.

- **location:** `test/gridbased/vlasov_poisson_1d1v.jl` `"the end columns are not read`
- **evidence:** The testsets `test/gridbased/vlasov_poisson_1d1v.jl`
  `"the end columns are not read`, `"energy, reflection and mass flux`,
  `"the edges of the bounded right-hand side` and `"the initial state of a bounded run`,
  `test/lowrank/fields.jl` `"the bounded DLR field: full rank and energy` and
  `"the bounded workspace`, and `test/verification/bounded_closure.jl` `"run A over 10⁴ steps`
  hold no `eltype` assertion. Each function they call has its element type asserted in both
  precisions in another testset of the same file: `eltype(ḟ) === T` for the bounded right-hand
  side in `test/gridbased/vlasov_poisson_1d1v.jl` `"the closure keyword` and
  `"the bounded field is the T̄ field`, the fields and `_potential!` in
  `test/lowrank/fields.jl` `"the bounded fields equal the dense bounded field`, and
  `eltype(Fs[end]) === T` of run A in `test/verification/bounded_closure.jl`
  `@test eltype(Fs[end]) === T`. The fix adds `@test eltype(...) === T` to each of the seven.
- **kind:** missing test
- **found:** 2026-11-23

### K114 · The aliasing error of the bounded grid right-hand side names the arguments of GeometricBrackets' stencil, not those of the right-hand side.

- **location:** `src/gridbased/vlasov_poisson_1d1v.jl:251`
- **evidence:** `_grid_1d1v_bounded_buffered!` throws
  `ArgumentError("Pc shares memory with û or c, which the stencil reads while it writes Pc")` when
  `ḟ` shares memory with `f`, the message that `poisson_apply!` gives the periodic right-hand side.
  `_grid_1d1v_bounded_rhs!` has the arguments `ḟ` and `f`, and no `Pc`, `û` or `c`. The bounded
  path reads its copy `g` of the unknowns and not `f`, so an aliased `ḟ` would not corrupt the
  stencil; the check exists so that both right-hand sides throw one error with one message. A
  message that names `ḟ` and `f` for both right-hand sides changes the periodic message too.
- **kind:** docs
- **found:** 2026-11-23

### K124 · The CI job "Julia 1 - ubuntu-latest - default - verification" takes about 70 minutes on a normal runner, so a runner about 1.6 times slower or more takes it past its timeout of 120 minutes.

- **location:** `test/runtests.jl` `"verification" => [`
- **evidence:** `split = true` gives the `verification` group a job of its own, but the group
  alone holds about 104 minutes of test time on two workers. In CI run 45340940249 (westus, a
  head without "Projector Splitting Rates") the job took 56 minutes: 14 minutes of setup and
  precompilation with an empty cache ("No cache found", the first run of the new job; a restored
  cache shortens it), then 42 minutes of tests, with "Low-Rank BUG Landau Rates" at 1725 s,
  "Low-Rank BUG Two-Stream Rates" at 1173 s, "Low-Rank BUG Two-Stream Rates, Float32" at 1179 s,
  "Bounded Velocity Closure Runs" at 318 s, "Reduced March at T = 1000" at 285 s and "Reduced
  Equations at T = 100" at 176 s. "Projector Splitting Rates" took 1366 s in CI run 45263801182
  (westus3), which puts the job at about 66 to 79 minutes. In CI run 45283090271 (eastus2) the
  test files ran about 2.4 times slower ("Projector Splitting Rates" 3466 s, "Landau Solver" 1259 s
  against 547 s); at that speed the tests of the group alone take about 124 minutes.
- **kind:** defect
- **found:** PR #147, from its CI

### K126 · Explicit RK4 on the bounded velocity closure is unstable at τ = 0.05 on the grids of the Landau runs, because the cut of h at the end nodes raises the spectral radius of the right-hand side by a factor that grows with nᵥ (5.2, 10.7 and 21.6 at nᵥ = 64, 128 and 256); the stable τ depends on nₓ, hᵥ and vmax.

- **location:** `src/gridbased/vlasov_poisson_1d1v.jl`
- **evidence:** linear Landau damping (k = 0.5, α = 0.01) with `closure = BoundedVelocityClosure()`
  and GeometricIntegrators' `RK4()` at τ = 0.05 on 64 × 128 nodes of [0, 4π) × [−6, 6]: E₁ is not
  finite from t = 0.55. The spectral radius ρ of the linearised right-hand side over all x-modes
  is 303.4 (periodic closure: 28.3) on 64 × 128 of [−6, 6], 1048.6 (periodic: 48.5) on 64 × 256
  of [−10, 10], and 44.0 (periodic: 8.45) on 16 × 64 of [−7.5, 7.5], so RK4 needs
  τ ≤ 2.83/ρ = 0.0093, 0.0027 and 0.064 there. The periodic ρ grows with vmax too: on 64 × 255 of
  [−12, 12], RK4 at τ = 0.05 gives a non-finite E₁ from t = 24.7 and runs at τ = 0.025. The tests
  of the bounded closure step with the implicit midpoint, which is unconditionally stable, except
  one that takes three RK4 steps of τ = 0.1 on 16 × 64 nodes of [−7.5, 7.5]
  (`test/gridbased/vlasov_poisson_1d1v.jl` `@testset "the initial state of a bounded run, $T"`).
  That τ is past the limit 0.064: a longer run from the test's own state (α = 0.5,
  `test/gridbased/vlasov_poisson_1d1v.jl` `function seeded_problem(`) gives a non-finite state
  from t = 2.0, step 20, in Float64. The test does not see this: its assertions after the run
  (`@test all(==(0), model.distribution.values[:, [1, nv]])` and
  `@test model.distribution.values[:, 2:(nv - 1)] != before[:, 2:(nv - 1)]`) check that the end
  columns are zero and that the interior has changed, not that the state is finite, and a
  non-finite interior also differs from the initial one. A low-rank
  step with RK4 substeps on bounded fields is expected to meet the same limit; no run measures
  it. `scripts/landau_turn_level.jl` prints ρ and the limit for each grid
  (group `linear`) and runs both unstable cases in Float64, the second from the test's state
  (group `closure`).
- **kind:** found late
- **found:** 2026-11-24

### K129 · The `f⁺` solve of `ParitySplitting` stalls above its residual bound on a state scaled by 10² or more, and in Float32 on 64 × 128 nodes at τ = 0.2; the cause is not located.

- **location:** `src/gridbased/parity.jl` `function _parity_fplus_step(`
- **evidence:** 40 steps of `τ = 0.05` from `s (1 + 0.2 cos(x/2)) e^{-v²/2}/√(2π)` on 16 × 32 nodes of
  [0, 4π) × [−7.5, 7.5] with the default `tol` and `max_iterations` keep the energy to `3.4e-7`
  (Float32) and `1.0e-15` (Float64) at `s = 10`, and throw `MAXITERS` at `s = 10²`, with
  `‖F‖ = 1.49e-4` (Float32) and `5.82e-13` (Float64) after 10 iterations; at `s = 10⁴` in Float64,
  `max_iterations = 100` still ends at `‖F‖ = 6.07e-4`. From `(1 + 0.2 cos(x/2)) e^{-v²/2}/√(2π)`
  on 64 × 128 nodes of the same domain, a Float32 run at `τ = 0.2` throws at step 10 with
  `‖F‖ = 1.73e-4`, and `max_iterations = 20` or `50` (`‖F‖ = 1.75e-4` and `1.53e-4`) or
  `tol = 16 eps(Float32)` (`1.72e-4`) do not change that. The tolerance, the forcing and the
  `GMRES` defaults are the ones that the spec of the method decides; whether the round-off of the
  residual or the convergence of `GMRES` sets this floor is not measured. The tests run 16 × 32
  and 16 × 33 at the scales 1 and 10⁻⁴.
- **kind:** not verified
- **found:** 2026-11-25; the clause "The parity Strang step", whose step 2 decides the solve

### K132 · `evaluate` on a Float32 `TensorSplineDistribution` with Float64 arguments returns a Float64.

- **location:** `src/distributions/tensor_spline_distribution.jl:92`
- **evidence:** on 16 × 100 Float32 splines with random coefficients,
  `typeof(evaluate(dist, 1.3, -7.1))` is `Float64`, and `Float32` for `1.3f0, -7.1f0`; a
  `BigFloat` coordinate, `evaluate(dist, big(1.0), 1)`, gives a `BigFloat` in both precisions.
  The spec of the distribution decides no result type for arguments of another precision, and no
  test passes arguments of a wider precision than the distribution's.
- **kind:** found late
- **found:** 2026-11-26

### K133 · The element-type assertions of the run, step and stopping testsets of the spline Galerkin model cannot fail, and the step testset asserts none.

- **location:** `test/splinebased/vlasov_poisson_1d1v.jl`
  `eltype(z) === T && eltype(times) === T`
- **evidence:** `run!(::GalerkinMidpoint, h5file)` creates the datasets `z` and `t` with the
  element type `T` of the distribution through `_run_h5_trajectory!` (`src/gridbased/parity.jl`
  `h5z = create_dataset(` and `h5t = create_dataset(`), and
  writes the last state into the typed coefficient field of the distribution, so
  `eltype(z) === T`, `eltype(times) === T` and `eltype(dist.coefficients) === T` hold whatever
  type a step computes. A step that promoted would raise no error there: it would be rounded on
  the write. The step testset asserts no element type; the field, residual and Jacobian-vector
  testsets of the same file assert the element type of the computed matrices, and the testset
  "midpoint steps with the stored potential" asserts `eltype(A) === T` on the matrix that
  `_midpoint_step` returns, which no write rounds, so a step that promotes fails there.
- **kind:** missing test
- **found:** 2026-11-26

### K134 · The macOS CI jobs of the test group `galerkin` take about 120 minutes, the timeout of the job, so the job "Julia 1 - macOS-latest - default - galerkin" is red on the weekly run, a tag and a run by hand.

- **location:** `test/runtests.jl` `"galerkin" => [`
- **evidence:** in the full-matrix CI run 45789228548 (`workflow_dispatch`), "Julia 1 -
  macOS-latest - default - galerkin" was cancelled at its timeout of 120 minutes, and "Julia min -
  macOS-latest - default - galerkin" passed in 119 min 51 s; the Windows jobs of the group took
  82–87 minutes and the Ubuntu jobs 60–68 minutes. The group holds the four files
  `test/verification/spline_galerkin_*.jl`: 10⁴ implicit midpoint steps in Float64 and in Float32,
  and the Landau and two-stream rate runs on 64 × 128 splines in both precisions. `galerkin` is in
  `once` of `test/ci-groups.toml`, so a pull request and a push run it on Ubuntu × Julia 1 only,
  and the red shows only where every group runs on every entry. The user accepts this red: the
  group is not split, the runs are not shortened, and the timeout does not change.
- **kind:** defect
- **found:** 2026-11-26, the full-matrix run of the spline Galerkin model's branch

### K136 · No test of `ParitySplitting` passes a background with negative values, so a mutant of the evenness bound that drops the absolute value survives the tests of `ParitySplitting`.

- **location:** `src/gridbased/parity.jl` `f0bound = 10 * eps(T) * maximum(abs, f0)`
- **evidence:** `_parity_checks` tests the evenness of `f0` against `10 eps(T) maximum(abs, f0)`,
  for `ParitySplitting` and `LowRankParityDistribution`. The mutant `maximum(abs, f0)` →
  `maximum(f0)` passes every test of `test/gridbased/parity.jl`; `test/lowrank/parity.jl`
  catches it with 2 errors, through its construction with `background = -M`. On 16 × 32 nodes
  of [0, 4π) × [−7.5, 7.5], from `(1 + 0.2 cos(x/2)) e^{-v²/2}/√(2π)`, the background
  `-e^{-v²/2}/√(2π)` constructs and is stored as given, in Float32 and Float64; the mutant's
  bound on it is `-2.9e-19` (Float32) and `-5.4e-28` (Float64), so the mutant refuses this even
  background. A test that constructs with `background = -M` catches the mutant.
- **kind:** missing test
- **found:** PR #160

### K138 · `evaluate` on a `TensorSplineDistribution` raises an `InexactError` from SimpleSplines at a non-finite coordinate, and returns 0 at a velocity outside the domain of its velocity basis.

- **location:** `src/distributions/tensor_spline_distribution.jl:92`
- **evidence:** on 16 periodic cubic x-splines of [0, 4π) and 100 clamped cubic v-splines of
  [−25, 25], with the projection of `1 + v/3 + v²/5`, `evaluate(dist, NaN, 0)` and
  `evaluate(dist, Inf, 0)` throw `InexactError`, in Float64 and Float32, and
  `evaluate(dist, 1, 30)` returns `0.0` where the projected function is 191. The method passes the
  point to SimpleSplines' `evaluate` without a check, and the docstring says only that it returns
  `f(x, v)`; the spec of the distribution decides no behaviour outside the velocity domain and at
  a non-finite point, and no test reaches either case.
- **kind:** found late
- **found:** PR #161

### K139 · No test runs `GalerkinMidpoint` on a nonuniform x-mesh; the nonuniform testset checks the energy rate of the field by a central difference only.

- **location:** `test/splinebased/vlasov_poisson_1d1v.jl` `@testset "nonuniform x-mesh ($T)"`
- **evidence:** the testset "nonuniform x-mesh" checks the potential, the energy and the rate
  `H(A + εȦ) − H(A − εȦ)` on 16 cells of [0, 4π) of widths between 0.52 and 1.48 times the mean,
  and calls no `run!`. A probe of 40 implicit midpoint steps of `τ = 0.05` from the Landau state
  on that mesh, with the default `tol`, keeps the energy to `6.5e-16` (Float64) and `1.4e-7`
  (Float32), so the step holds there; a step that breaks only on a nonuniform mesh passes the
  suite.
- **kind:** missing test
- **found:** PR #161

### K142 · A state of large amplitude makes the low-rank parity splitting unstable at τ = 0.05, and within a few steps its cores turn non-finite or its midpoint refuses.

- **location:** `src/lowrank/parity.jl` `function lowrank_step!(Y::LowRankParityDistribution`
- **evidence:** the state `10⁴ (1 + 0.2 cos(x/2)) e^{-v²/2}/√(2π) (1 + 0.3 v)` on 16 × 32 nodes
  of [0, 4π) × [−7.5, 7.5], at rank (6, 6), with `LowRankParitySplitting((6, 6))` and τ = 0.05:
  the iterated midpoint of the `f⁺` substeps refuses the state at step 2 in Float64, with the
  `ErrorException` "the L-substep midpoint of LowRankParitySplitting did not converge in 10
  iterations", and the status `all(isfinite, Y.plus.S) && all(isfinite, Y.minus.S)` is false
  after step 2 in Float32. The dense transcription of the algorithm in
  `test/helpers/dense_parity.jl` grows the norm of `f⁻` to 1.6e12, 1.8e22, 9.0e54 and 1.8e206
  over the first four steps in Float64, and its SVD fails at step 5. The plasma frequency grows
  with the square root of the amplitude, to about 100 here, so `ω_p τ ≈ 5`; the step has no
  step-size control.
- **kind:** found late
- **found:** 2026-11-27; the clause "The decided edges of the step", whose non-finite core the
  status reports

### K144 · A step of a rank-adaptive `LowRankParitySplitting` that ends with a false status can return a part at another rank than it had before the step.

- **location:** `src/lowrank/parity.jl` `function _parity_fminus_substep!(`
- **evidence:** the state `(1 + 0.2 cos(x/2)) e^{-v²/2}/√(2π) (1 + 0.3 v)` on 16 × 32 nodes of
  [0, 4π) × [−7.5, 7.5] at rank (6, 6), with `Y.minus.S[1, 1] = 1.34e154` (Float64) or `1.0f19`
  (Float32), and one step of τ = 0.05 with
  `LowRankParitySplitting((6, 6); tol = (1e-8, 1e-8), minrank = (2, 1))`: the status
  `all(isfinite, Y.plus.S) && all(isfinite, Y.minus.S)` is false, and the ranks go from (6, 6) to
  (3, 1) in Float64 and to (6, 2) in Float32. The first f⁻ substep truncates a finite core to a
  lower rank, and a later substep, whose core is not finite, writes its `NaN` core at the rank
  that its part has when that substep starts. The step docstring states this rule per substep;
  the clause on a non-finite state decides the ranks only for the default method, with a `NaN`
  or `Inf` entry.
- **kind:** found late
- **found:** 2026-11-27; the critic of the fix of the overflow of the truncation's tolerance in
  the low-rank parity part

### K145 · The closed space `[X̂ 1 G X̂]` of the S-step of `LowRankParitySplitting` is sufficient for the energy but not necessary; without `G X̂` the solution changes, but its error against full rank does not change systematically.

- **location:** `src/lowrank/parity.jl` `function _closed_space(space::GridFactorSpace{T}, X̂, G)`
- **evidence:** with `G X̂` left out of `_closed_space` (MU2), or the constant left out (MU3),
  the step keeps the total energy `H` to round-off on every state of a sweep of 33 states; on a
  rich state 79 % of `h` lies outside the space of MU3, and `H` drifts by 2e-15. `H` depends on
  `f⁺` only through `ρ` and `κ = hv Σ k f`, its moments on the fixed modes `{1, v²}`. The S-step
  starts from `f⁺` exactly, because `X̂` holds `X₀` and `V̂` holds `V₀`, and its midpoint step loses
  `⟨Gρ, (I − Πₓ) ρ̇⟩ + ⟨1, (I − Πₓ) κ̇⟩` at its midpoint. Both terms vanish, because `ρ̇` and `κ̇`
  lie in `X̂ = orth[K₁ X₀]` through the fixed-mode columns of `K₁`: `ρ̇` does not depend on the
  state, and `κ̇` lies there only at the midpoint, whose density, and so potential, is that of the
  midpoint of the K-step. The truncation keeps both moments. Without `v²` in the fixed modes the
  field energy behaves as at full rank and the total drifts by 6.7e-3, all of it kinetic, so the
  energy needs both fixed modes. Against the full-rank `ParitySplitting`, the L² error of `f`
  under MU2 is that of the unchanged step within −10 % to +15 % at the ranks (4, 4) to
  (12, 12), on rich, Landau and two-stream states, in Float32 and Float64; `ϕ`, `E`, the momentum
  and the adaptive ranks show no systematic change, and only the error of the field energy moves,
  by 0.65 to 1.9 times in either direction, on multi-mode states. Whether to drop `G X̂` from the
  closed space is left for later.
- **kind:** found late
- **found:** 2026-11-28; the measurement of the structural mutants of the energy test, at 819f3f2

### K146 · The messages of `_parity_background` name "the parity splitting" also when `LowRankParityDistribution` calls it.

- **location:** `src/gridbased/parity.jl` `"the background of the parity splitting takes nv = $(size(values, 2)) values; got "`
- **evidence:** `_parity_checks` puts the subject phrase of each constructor into its own three
  messages, but `_parity_background`, which it calls, takes no subject. Its `DimensionMismatch`
  for a background of another length
  (`src/gridbased/parity.jl` `"the background of the parity splitting takes nv = $(size(values, 2)) values; got "`)
  and its `ArgumentError` for a matrix background
  (`src/gridbased/parity.jl` `"the background f0 of the parity splitting is a function of v alone`)
  and for a background of another type
  (`src/gridbased/parity.jl` `"the background of the parity splitting is nothing or a vector of nv values`)
  name "the parity splitting" for both constructors. On 16 × 32 nodes,
  `LowRankParityDistribution(dist, (4, 3); background = M[1:(nv - 1)])` throws
  `DimensionMismatch: the background of the parity splitting takes nv = 32 values; got 31`;
  `test/lowrank/parity.jl` `@test_throws r"^DimensionMismatch: the background of the parity splitting takes nv`
  pins this message, and
  `test/lowrank/parity.jl` `@test_throws r"^ArgumentError: the background f0 of the parity splitting is a function of v alone`
  pins the message of the matrix background. `main` has the same wording. A fix passes the subject to
  `_parity_background` and changes the two patterns.
- **kind:** defect
- **found:** PR #164

### K147 · No test or script reproduces the measurements of K145, and no test catches MU2 or MU3 through the energy.

- **location:** `test/lowrank/parity.jl` `@testset "an odd number of velocity nodes and the least ranks: energy over 400 steps`
- **evidence:** K145 rests on a sweep of 33 states with `G X̂` (MU2) or the constant (MU3) left
  out of `_closed_space`, and on the L² error of `f` against the full-rank `ParitySplitting` at
  the ranks (4, 4) to (12, 12). No file under `test/` or `scripts/` holds this sweep or names MU2
  or MU3. The testset "an odd number of velocity nodes and the least ranks: energy over 400 steps"
  passes both mutants: their largest drift is 5.0e-6 and 7.9e-6 (MU2) and 4.0e-6 and 6.8e-6 (MU3)
  in Float32, 1.3e-14 and 3.1e-14 (MU2) and 9.6e-15 and 3.1e-14 (MU3) in Float64, at the level of
  the unchanged step, against the bounds 4.8e-5 and 8.9e-14. The testset "the closed space holds X̂,
  1 and G X̂" (`test/lowrank/parity.jl` `@testset "the closed space holds X̂, 1 and G X̂`) catches
  them through the span of `Xa`.
- **kind:** missing test
- **found:** PR #164, from the measurement of K145

### K148 · No test or docstring states the check order of `LowRankParityDistribution`: the checks of the background run before the checks of the ranks.

- **location:** `src/lowrank/parity.jl` `f0 = _parity_checks(values, space.v`
- **evidence:** `_parity_checks` runs before `_check_parity_ranks`. On 16 × 32 nodes, in Float32
  and Float64, `LowRankParityDistribution(dist, (1, 3); background = ones(T, 31))` throws
  `DimensionMismatch: the background of the parity splitting takes nv = 32 values; got 31`, not
  the `ArgumentError: the rank 1 of f⁺ is not in 2:16 for nx = 16 and nv = 32` that the same
  rank gives with the default background. The testset "construction: refused inputs and the
  default background" (`test/lowrank/parity.jl` `@testset "construction: refused inputs and the default background`) passes a bad background with a valid rank,
  or a bad rank with a valid background, never both, and the docstring
  (`src/lowrank/parity.jl` `for a v-grid that is not symmetric`) lists the errors without an order. With the two checks swapped, `test/gridbased/parity.jl`
  passes 286/286 and `test/lowrank/parity.jl` 936/936.
- **kind:** missing test
- **found:** PR #164, which moves `_parity_checks` before `_check_parity_ranks`

### K152 · The bases `_basis_x` and `_basis_v` of a finite matrix with entries near `floatmax(T)` can be NaN, on the grid and on the spline space, in Float64 and Float32, because the Householder QR that they take overflows.

- **location:** `src/lowrank/bug.jl` `_basis(A, h) = Matrix(qr(sqrt(h) .* A).Q) ./ sqrt(h)`
- **evidence:** `julia --startup-file=no --project=. scripts/lowrank_overflow.jl`, case 1, on
  Julia 1.13.4, on the grid of 24 × 40 nodes of [0, 4π) × [−10, 10] and on the space of 16
  periodic cubic x-splines of [0, 4π) and 97 clamped cubic v-cells of [−25, 25]. For a
  two-column `B` of entries `±floatmax(T) / 2` (8.98847e307 in Float64, 1.70141e38 in Float32),
  every entry of the basis is NaN on both axes of both spaces: 48 of 48 and 80 of 80 on the grid,
  32 of 32 and 200 of 200 on the spline space. The matrix that the QR takes, `sqrt(h) .* B` in
  `_basis` and `U * B` in `_cholesky_qr` (`src/lowrank/spline_space.jl` `F = qr(convert(Matrix, U * A))`), is finite in each
  case, and its column norms are not; the NaN comes from the Householder QR of that matrix. A
  draw `A` of the same largest entry gives a finite basis where those column norms are finite
  and a NaN basis where they are not (the v-axis of the spline space). The bases check no
  entries. The factorisation shows the same QR:
  `LowRankDistribution(space, fill(floatmax(T) / 32, nx, nv), 1)` on the spline space returns a
  finite `S` and an `X` that holds non-finite entries, in Float64 and Float32, while the matrix
  `Ux F Mv V` whose QR `orthonormalize_x` takes in `_cholesky_qr` is finite (case 2). Its one
  column norm is finite too: at `r = 1` it is `S`, the `R` of that QR, 1.40817e308 (Float64) and
  2.6655e38 (Float32), so a finite column norm does not keep the QR finite.
- **kind:** defect
- **found:** PR #167, its critic round

### K153 · `LowRankDistribution(space::SplineFactorSpace, F, r)` returns a non-finite `S` with no error for a finite `F` whose largest singular value in the L² norm is above `floatmax(T)`.

- **location:** `src/lowrank/spline_space.jl` `return LowRankDistribution(space, X, S, V; nfixed = m)`
- **evidence:** `julia --startup-file=no --project=. scripts/lowrank_overflow.jl`, case 2, on the
  space of 16 periodic cubic x-splines of [0, 4π) and 97 clamped cubic v-cells of [−25, 25], at
  `r = 1`. For `F` constant at `floatmax(T)`, whose largest L² singular value is 25.07 times
  `floatmax(T)`, `S` is `[-Inf;;]` and `X` is non-finite (`V` is finite), in Float64 and Float32.
  The factorisation passes `f` directly to `orthonormalize_x(space, f * (Mv * V))` without scaling
  or checking that the returned factors are finite.
- **kind:** defect
- **found:** PR #166, its verifier

### K154 · `LowRankDistribution(::GridDistribution, r)` keeps no singular vector of a finite `F` whose norm overflows, because its rank threshold is `Inf`, so the factorisation misses `F` by many orders of magnitude.

- **location:** `src/lowrank/distribution.jl` `q = min(r - m, count(`
- **evidence:** `julia --startup-file=no --project=. scripts/lowrank_overflow.jl`, case 3, on
  Julia 1.13.4, on the grid of 24 × 40 nodes of [0, 4π) × [−10, 10], at the full rank 24, for
  the seeded `F = T.((randn(Xoshiro(3), 24, 40) ./ 3) .* (floatmax(T) / 2))`, whose entries are
  finite and whose `norm(F)` is `Inf`: `max|X S Vᵀ − F|` is 3.81e15 (Float64) and 7.1e6
  (Float32) times `eps(T) max|F|`, against 4.55 and 3.21 for the factorisation of `F / k`, with
  `k = 2^exponent(floatmax(T))`, scaled back by `k`. The threshold
  `max(nx, nv) * eps(DT) * w * norm(f)` is `Inf`, so `q = 0` and `V` is the deterministic
  completion alone.
- **kind:** defect
- **found:** PR #166, its verifier

### K158 · The collision steps read and assign fields of GeometricSolvers types that GeometricSolvers does not document.

- **location:** `src/methods/method.jl` `function _run_solve!(`
- **evidence:** `_run_solve!` (`src/methods/method.jl` `function _run_solve!(`) reads `solver.state`, `solver.prob` and `solver.method` of a
  `GeometricSolvers.NonlinearSolver` and assigns `solver.state`. The discrete-gradient
  step reads `src/methods/discrete_gradient.jl` `solver = if cached_solver !== nothing && cached_solver.x isa Vector{T} &&`. `_needs_jacobian` reads
  `Anderson.member`, `Broyden.member` and `Fallback.members` (`src/methods/method.jl` `_needs_jacobian(m::GeometricSolvers.Anderson)`), and
  `_member_count` reads `Fallback.members` (`src/methods/method.jl` `_member_count(m::GeometricSolvers.Fallback)`). `relax_frozen` of
  `scripts/lenard_bernstein.jl` calls `_run_solve!`. In GeometricSolvers 0.1.0,
  `fieldnames(NonlinearSolver) == (:prob, :method, :options, :n, :state, :x, :p)`, and its
  docstring (GeometricSolvers 0.1.0, `src/nonlinear/solver.jl:412-414`) documents only `x` and
  `p`. The bound `GeometricSolvers = "0.1"` admits every 0.1.x release. The fields are read
  because `solve!` takes no options for one call, and each step sets its own tolerance and budget.
  JuliaGNI/GeometricSolvers.jl#161 ("Per-call options for solve! and a public needs_jacobian",
  open) is the upstream change that would let these steps drop the field reads.
- **kind:** upstream
- **found:** #171

### K160 · The empty-particle guard of `discrete_gradient_step!` calls the discrete gradient and depends on the model to throw.

- **location:** `src/methods/discrete_gradient.jl` `if isempty(vn)`
- **evidence:** `discrete_gradient_step!` (`src/methods/discrete_gradient.jl` `if isempty(vn)`)
  evaluates `discrete_gradient!` on an empty particle list only so that the model throws its
  `DomainError` before a solver of length 0 is built. `_dg_solver` returns `nothing` for zero
  particles, so a model whose projection did not throw would let the step go on to
  `nothing.state`. The "the errors of the model pass through the step" testset of
  `test/methods/discrete_gradient.jl` asserts the `DomainError` of the model.
- **kind:** defect
- **found:** #171

### K162 · `relax_frozen` of the Lenard–Bernstein driver reaches names that VlasovMethods does not export, and gives each member of the fallback the whole `RATE_SOLVER_ITERATIONS`.

- **location:** `scripts/lenard_bernstein.jl` `VlasovMethods._MLB_DEFAULT_METHOD`
- **evidence:** the function reads `scripts/lenard_bernstein.jl` `VlasovMethods._MLB_DEFAULT_METHOD`,
  `scripts/lenard_bernstein.jl` `VlasovMethods._midpoint_no_jacobian!` and `scripts/lenard_bernstein.jl` `VlasovMethods._run_solve!`. It builds
  its own solve on the frozen right-hand side, with `max_iterations = RATE_SOLVER_ITERATIONS` for
  each member, where `CollisionIntegrator` shares `max_iters` between the members through
  `_member_iterations`.
  With the shared budget, `fld(999, 2) = 499` iterations for each member,
  `scripts/lenard_bernstein_metriplectic_rate_stalls.jl` finds that `relax_frozen` stalls on 1 of
  1250 steps under the Jeyakumar form (residual `2.09e-5`) and on none under the Dougherty form.
  With 1000 for each member it stalls on none (Julia 1.13.4, GeometricSolvers 0.1.0). Over the
  paper runs of the shifted normal at the seeds 1 to 20, with 1000 for each member, one step of
  the rate check does not return `SUCCESS` in three of the 40 runs: seed 14 under the Dougherty
  form (residual `6.29e-6`), and seeds 4 and 16 under the Jeyakumar form (`3.32e-8` and
  `7.37e-6`). Each run still marches to its final time and exits 0.
- **kind:** defect
- **found:** #171

### K169 · A substep solve of `ImplicitMidpointSubsteps` with a `tol` below its round-off floor throws `STALLED`, and the floor grows with the scale of the state.

- **location:** `src/lowrank/projector_splitting_midpoint.jl:334`
- **evidence:** the grid state of `test/lowrank/projector_splitting_midpoint.jl` at `r = 4` on
  8 × 16 nodes of [0, 4π) × [−6, 6], in Float64, `S` scaled by `c`, one Lie step of `τ = 0.05`.
  With the stops of `_midpoint_solve` set to `f_abstol = f_reltol = 0, rate_test = false`, the
  K-solve ends `STALLED` at `‖R‖₂/‖y₀‖₂` of `3.7e-17`, `2.0e-16`, `7.7e-16`, `1.8e-15` and
  `3.2e-14` for `c = 1`, `1e2`, `3e2`, `1e3` and `1e4`, after 5, 6, 9, 11 and 32 Newton
  iterations (Julia 1.13.4, aarch64 macOS). Each solve stops only at `‖R‖₂ ≤ tol ‖y₀‖₂`, so a
  `tol` below the floor throws: at `c = 3e2` with `tol = 5e-16`, the step throws the K-substep's
  `STALLED` at `7.65e-16` and keeps `Y`. At `c = 1e4` the floor lies above `tol = 1e-14`: the
  step returned on macOS and threw the K-substep's `STALLED` at `3.2e-14` on the CI job
  `Julia min - ubuntu-latest - default - core`. The remedy is a larger `tol`. A change of the
  stop, such as a relative stop or an acceptance of `STALLED`, lets a solve return above
  `tol ‖y₀‖₂`, the silent case of K156 that `f_reltol = 0, rate_test = false` removes.
- **kind:** found late
- **found:** 2026-11-30, CI run 46420134527 of the branch that fixes K156; a limit of its stop at
  `f_abstol` alone

### K170 · The default rank cutoff `√max(M, 2N) eps σ₁` of the stacked solve of `Landau` decides whether singular values of `K` from particles of small weight count, and where they count, `v̇` on those particles grows as their weights shrink.

- **location:** `src/models/landau.jl` `function _stacked_solver(`
- **evidence:** `julia --startup-file=no --project=scripts scripts/landau_rank_cutoff.jl` (Julia
  1.13.4, aarch64 macOS), on the weighted lattice of `scripts/landau.jl --compare` with 16 quadratic
  cells per axis, `M = 324`. The SVD solve counts the singular values above `√max(M, 2N) eps σ₁`:
  `6.28e-15 σ₁` at `N = 400`, where four singular values sit at `5.6e-14 σ₁`, and `1.88e-14 σ₁` at
  `N = 3600`, where the four sit at `9.1e-14 σ₁`. Both take the rank 323 = `M − 1`, and the
  vector field does not throw. The largest `|v̇_α|` is `2.17e5` at `w_α = 2.2e-15` and `2.72e4` at
  `w_α = 2.8e-15`, the median `36.7` and `2.74`, and the weighted mean `Σ w_α |v̇_α|` is `3.87`
  and `0.946`. The pivoted-QR solve of `\`, with its cutoff `min(M, 2N) eps = 7.19e-14`, puts the
  four below the cutoff at `N = 400`, takes the rank 319, and gives the largest `|v̇_α|` as
  `1.72e5`. The rank of the minimum-norm solve thus turns on a tolerance that the weights do not
  set: at `N = 400` a cutoff above `5.6e-14 σ₁`, such as the `7.19e-14` of the pivoted QR, gives
  the rank 319 and makes the rank check throw. A tolerance tied to the weights changes the method
  and is left to its own change.
- **kind:** defect
- **found:** #176

### K173 · `scripts/lenard_bernstein_metriplectic_exit_update.jl` rebuilds the metriplectic step without the exit update from names that VlasovMethods does not export, so its "without" column can drift from the package's step.

- **location:** `scripts/lenard_bernstein_metriplectic_exit_update.jl` `function step_without_update!(`
- **evidence:** `step_without_update!` repeats the guess and the solve of
  `step!(::CollisionIntegrator)` with `MidpointScheme()` and keeps the accepted iterate. It reads
  the integrator's fields `state_work`, `rhs_work`, `rhs_history`, `state_prev`, `guess`, `x0`,
  `last_x`, `domain_error`, `options` and `solver`, calls `VM.extrapolate!`,
  `VM._collision_startup_guess!` and `VM._run_solve!`, and builds the `solve_params` `NamedTuple`
  of the package's step field for field. A change of the package's guess, options, solver or
  solve parameters does not reach this copy, and nothing checks that the two agree. A step that
  cannot drift needs a switch of the package's step that skips the exit update.
- **kind:** defect
- **found:** #177

### K174 · The exit update of the metriplectic Lenard–Bernstein midpoint step can leave a residual above `abstol` in a stiff step.

- **location:** `src/methods/collision_integrator.jl` `integrator.state_work .= solve_vn .+ h_g .* integrator.rhs_work`
- **evidence:** the step accepts the iterate `v_k` at `‖r(v_k)‖ ≤ abstol` and writes
  `v = vn + h v̇((vn + v_k)/2)`, one undamped Picard step past `v_k`, whose residual is to first
  order `(h/2) J r(v_k)`. With `abstol = 1e-10`, `Δt = 1e-3` and 64 particles, every solve
  returns `SUCCESS` and `‖r(v)‖ / abstol` is 1.83 (`DoughertyBracket`, `ν = 10`), 1.77
  (`JeyakumarBracket`, `ν = 10`), 7.78 (`JeyakumarBracket`, `ν = 30`) and 5.32
  (`JeyakumarBracket`, `ν = 100`). A guard, such as a second residual test after the update or no
  update in a stiff step, is left to its own change.
- **kind:** defect
- **found:** #177

### K176 · The particle-appendix `Landau` stops where its particles leave the stacked `K` below the rank `M − 1`, which empty supports and too few particles for the basis both cause.

- **location:** `scripts/landau.jl` `stops_at_rank(e) =`
- **evidence:** `collisional_vectorfield!` of `Landau` throws a `DomainError` where the numerical
  rank of the stacked `K = [K₁ K₂]` is below `M − 1`, which the appendix needs for
  `K K⁺ L J = L J`. `julia --project=scripts scripts/landau.jl --compare` (Julia 1.13.5) reports
  the `particle-spline` rows of `N = 144` at `M = 289` and `M = 324` as `stops, rank 239` and
  `stops, rank 252`, with a particle in every support: at `M = 289` the `12 × 12` lattice has the
  rank 239 with uniform weights as well. Random samples leave supports empty along the edges of a
  square domain. With the seed `20261107`, 1000 particles on 8 quadratic cells per axis, on a
  domain of 1.5 times the largest velocity component (`M = 100`), left 55 (`bimaxwellian`), 53
  (`double-maxwellian`) and 44 (`bkw`) supports empty, at the rank 44, 45 and 55, and 200
  particles on 4 cells (`M = 36`) left 10, 9 and 9 empty, at the rank 24, 25 and 25; a domain of
  1.0 times the largest component left 29, 26 and 12, and 2, 3 and 2. Without the check, the same
  1000-particle runs went on at these ranks, with `‖K K⁺ LJ − LJ‖ / ‖LJ‖` of `0.023` to `0.027`
  at the first evaluation, and drifted the energy by up to `6.1e-8` and the momentum by up to
  `3.4e-9` over 100 steps, where `PairwiseLandau` kept both below `2e-15`. The method needs a
  sample or a velocity domain that fills every support; the rank condition `dN ≥ M − 1` with
  `d = 2` is necessary and, as the row `M = 289` shows, not sufficient.
- **kind:** defect
- **found:** 2026-12-01, a limit of the decided form: `collisional_vectorfield!` throws where the
  numerical rank of `K` is below `M − 1`, and the scripts report the throw rather than hide it

### K180 · The four `measure_*` functions of `scripts/spline_parity_benchmark.jl` hold four copies of one sample loop, which differ only in the stepper and in how the coefficient matrix is formed.

- **location:** `scripts/spline_parity_benchmark.jl` `function measure_galerkin(`
- **evidence:** `measure_galerkin`, `measure_parity`, `measure_lowrank_parity` and
  `measure_projector_splitting` each repeat the first changes of the invariants and of the L² norm
  after the warm-up, the `times = zeros(samples)` / `bytes = zeros(samples)` loop with `@timed` and
  the running maxima, and the record `Dict` of the same keys. The entries of the two energies and
  the mass come from one function, `conservation_entries`. A change of the L² drift or of another
  key has to be made four times, and a copy that is missed records a different quantity under the
  same key with no error.
- **kind:** defect
- **found:** #179

### K181 · `package_versions` and `write_record` exist in three copies in `scripts/`, and the record that they write does not identify the commit of VlasovMethods that made it.

- **location:** `scripts/spline_parity_benchmark.jl` `function package_versions()`
- **evidence:** `scripts/spline_parity_benchmark.jl`, `scripts/spline_parity_probes.jl` and
  `scripts/geometric_integrators_scaling.jl` each define `function package_versions()` with the same
  body and `function write_record(dir, record)` with the same body. `scripts/options.jl`, which
  all three include, holds neither. The metadata of each record is the Julia version, the threads,
  the load average and `pkgversion` of each package; `grep -n "commit\|git"` over the three scripts
  finds nothing, so a record of an unreleased branch carries the same `VlasovMethods` version as
  one of `main`.
- **kind:** defect
- **found:** #179

### K182 · A Newton step of `MetriplecticLenardBernstein` with `Backtracking` crawls after a trial outside the velocity domain and ends `MAXITERS`.

- **location:** `GeometricSolvers` v0.1.1, `src/globalization/backtracking.jl:126`
- **evidence:** The residual of the step is `NaN` at a trial point where the model throws a
  `DomainError`, for every `method`. After a trial with a non-finite merit,
  `Backtracking` of GeometricSolvers 0.1.1 takes the next trial at
  `min(0.1 α, sqrt(α) sqrt(αmin))` (`src/globalization/backtracking.jl:126`), the geometric mean
  of `α` and the step floor, about `1e-8` after `α = 1`. Where the full Newton step leaves the
  domain by a little, every iteration then moves about `1e-8` of its Newton step. On the
  fixture of `test/integration/metriplectic_solve.jl` (64 particles on `[-2, 2]`, 16 quadratic
  cells, `Δt = 1e-3`) at the domain `[-2.1, 2.1]`, `ν = 5` and the guess from
  `vn_minus_one = 0.98 vn`, `Newton(; globalization = Backtracking())` catches 999
  `DomainError`s in 999 iterations and ends `MAXITERS`, also with `p = 0.9`, while
  `LevenbergMarquardt()` and `StrongWolfe()` converge inside the domain. The same holds at six
  other points of the probe (`ν` from 2 to 300, domains up to `[-4, 4]`).
- **kind:** upstream
- **found:** 2026-12-01

### K184 · On the `tails8` knots, figure 1 of `scripts/pd_lb_fig1_2.jl` does not converge in the number of basis functions `M`, because the 8 tail cells of each side widen as `M` grows; the driver's default is therefore the uniform knots.

- **location:** `scripts/pd_lb_common.jl` (`DRIVER_KNOTS`, `core_breakpoints`)
- **evidence:** `julia --startup-file=no --project=scripts scripts/pd_lb_fig1_2.jl --knots tails8`,
  with `--seed 1`, with Julia 1.13.4, VlasovMethods 0.5.1 and SimpleSplines 0.5.0 on 2026-12-02:
  the norm `‖v̇‖₂` of figure 1 is `12.1` at `M = 25`, `1.21` at `M = 33`, and between `1.09` and
  `2.32` for every `M` from 33 to 78 (`2.24` at `M = 78`); the exponent that `scripts/gate.jl`
  fits against `20 / (M − 3)` is `0.071`, outside its bounds `[3, 5]`. On the uniform knots, the
  default of `pd_lb_fig1_2.jl` for this reason, the same run fits `3.36`; the other
  Lenard–Bernstein drivers keep `tails8` as their default. The `tails8` knots keep 8 cells on
  each side of the core at every `M`, so the cells taken from a larger `M` all go to the core: on
  the sample of figure 1 the core cell narrows from `0.858` at `M = 25` to `0.087` at `M = 78`,
  and the widest tail cell widens from `1.00` to `3.00` (uniform knots: `0.909` to `0.267`). The
  Maxwellian projected onto these cells, and so `f_s'/f_s` at the particles in the tails, does not
  improve with `M`. The quick run (`M ∈ {24, 41, 78}`) on the `tails8` knots fits `3.58` from three
  points whose norms are
  `22.7`, `0.101` and `0.206`; `scripts/gate.jl` checks the exponent of the quick run on the
  default uniform knots. Figure 2 at `M = 41` on the `tails8` knots fits `1.11`, inside its bounds.
- **kind:** defect
- **found:** 2026-12-02; a limit of the `tails8` knots, which fix the number of tail cells at 8
  for every `M`

### K186 · The spline operator products `K * st.A2`, `M * st.E2` and `D * st.A2` in `coadjoint_maxwell_invariants` overflow for fields or domains near `floatmax(T)` or `floatmin(T)`.

- **location:** `src/coadjoint/maxwell_distribution.jl` `dot(st.E2, basis.M * st.E2)`
- **evidence:** the spline method of `coadjoint_maxwell_invariants` evaluates
  `src/coadjoint/maxwell_distribution.jl` `dot(st.E2, basis.M * st.E2)`, `src/coadjoint/maxwell_distribution.jl` `KA2 = basis.K * st.A2` and
  `src/coadjoint/maxwell_distribution.jl` `dot(st.E2, basis.D * st.A2)` in plain `T` arithmetic. In `Float32`, on
  `CoadjointSplineBasis((0.0f0, 1.0f-20), 4, 1; hbar = 1.0f-20)` with
  `A2 = Float32[1.0f20, 0, 0, 0]`, it returns `energy_B3 = NaN32` and
  `momentum_y_physical = -Inf32`; on `CoadjointSplineBasis((0.0f0, 1.0f20), 4, 1; hbar = 1.0f20)`
  with `E2 = Float32[1.0f20, 0, 0, 0]`, `energy_E2 = NaN32`; on
  `CoadjointSplineBasis((0.0f0, 4.0f0), 4, 1; hbar = 1.0f0)` with
  `A2 = E2 = Float32[1.0f25, 1.0f25, 0, 0]`, `momentum_x = Inf32`.
- **kind:** defect
- **found:** 2026-12-05; a limit of the decided form: plain arithmetic for every element type,
  without rescaling, decided by the user on PR #193, because values near `floatmax` or
  `floatmin` are not expected from a physically relevant simulation in `Float32` or `Float64`
  and are reached easily only in `Float16`

### K187 · The orbital squares `abs2(U)`, `abs2(Uk)` and `abs2(Ψ_q)` overflow before the multiplication by a small `Λ` in `coadjoint_maxwell_fields` and `coadjoint_maxwell_invariants`.

- **location:** `src/coadjoint/invariants.jl` `s += Λ[a] * abs2(U[j, a])`
- **evidence:** the density helpers `_coadjoint_density_potential!` (`src/coadjoint/invariants.jl` `s += Λ[a] * abs2(U[j, a])`, `src/coadjoint/invariants.jl` `s += Λ[a] * abs2(Ψ_q[q, a])`),
  which `_coadjoint_maxwell_fourier_core` and `_coadjoint_maxwell_spline_core` call, and the loops
  of `coadjoint_maxwell_fields` (`src/coadjoint/maxwell_distribution.jl` `s += (Λ[c] * abs2(U[j, c])) * (p2_col[c] - qA2j)`, `src/coadjoint/maxwell_distribution.jl` `s += (Λ[c] * abs2(Ψ_q[q_idx, c])) * (p2_col[c] - qA2q)`) and
  `coadjoint_maxwell_invariants` (`src/coadjoint/maxwell_distribution.jl` `w_mc = lc * abs2(Uk[m, c])`, `src/coadjoint/maxwell_distribution.jl` `w_jc = Λ[c] * abs2(U[j, c])`, `src/coadjoint/maxwell_distribution.jl` `w_qc = wq_q * Λ[c] * abs2(Ψ_q[q_idx, c])`) evaluate `abs2` of an orbital entry
  before they multiply by `Λ[c]`. On `CoadjointFourierBasis((0.0f0, Float32(4π)), 4; hbar = 1.0f0)`
  with `U = fill(ComplexF32(2.0f19), 4, 1)`, `Λ = Float32[1.0f-38]` and `p2_nodes = Float32[1.0f0]`,
  `Λ[1] * abs2(U[j, 1]) = 4.0f0` is finite, yet `fields.n[1] = Inf32`, `invs.mass = Inf32`,
  `invs.energy_kinetic_x = NaN32` and `invs.energy_kinetic_y = Inf32`. The same orbital and
  weight on `CoadjointSplineBasis((0.0f0, 4.0f0), 4, 1; hbar = 1.0f0)` give
  `fields.n[1] = NaN32`, `invs.mass = Inf32` and `invs.energy_kinetic_y = Inf32`.
- **kind:** defect
- **found:** 2026-12-05; a limit of the decided form: plain arithmetic for every element type,
  without rescaling, decided by the user on PR #193 (see K186)

### K188 · The intermediates of `coadjoint_maxwell_step!` overflow for fields, orbitals, phases or domains near `floatmax(T)` or `floatmin(T)`.

- **location:** `src/coadjoint/maxwell_integrator.jl` `function _maxwell_spline_step_V!(`
- **evidence:** `_maxwell_spline_density_potential!`, `_maxwell_spline_step_V!` and
  `_maxwell_spline_step_T1!` evaluate `abs2(Ψ_q)`, `v2^2` and `λ_m`, the Fourier phases of
  `_maxwell_fourier_step_V!` and `_maxwell_fourier_step_T1!` evaluate `τ * V` before the division
  by `hbar`, the implicit plasma substep `_maxwell_implicit_plasma_step!` of
  `diamagnetic = true` evaluates `τ * λ_m`, `(ωp τ / 2)²` and the potential energies `V`, and
  `_maxwell_plasma_freq` and the Picard floor `phi_floor` evaluate their products in plain `T`
  arithmetic without rescaling. Any substep throw (such as `DomainError` from `cis(±Inf)`,
  `ArgumentError` from `CyclicBandedLU` on non-finite Padé entries, or `ErrorException` from outer
  Picard, Krylov, or plasma-frequency checks) rolls back all five mutable state fields in 1D2V
  `coadjoint_maxwell_step!`. For example, in `Float32`, on
  `CoadjointFourierBasis((0.0f0, Float32(4π)), 8; hbar = 100.0f0)` with `U[1, 1] = 1`,
  `Λ = Float32[0.0f0]`, `p2_nodes = Float32[1.0f19]`, `q = -1.0f0`, and `τ = 20.0f0`, the
  intermediate `τ * V` overflows in `Float32` before division by `hbar` although `τ * V / hbar`
  is finite; on `CoadjointSplineBasis((0.0f0, 4.0f0), 8, 3; hbar = 1.0f0)` with
  `U = fill(ComplexF32(2.0f19), 8, 1)` and `Λ = Float32[1.0f-38]`, `abs2(Ψ_q)` overflows in
  `Float32` before multiplication by `Λ`.
- **kind:** defect
- **found:** 2026-12-06; a limit of the decided form: plain arithmetic for every element type,
  without rescaling, decided by the user on PR #193 and extended to `coadjoint_maxwell_step!`
  (see K186)

### K189 · `_validate_splitting` accepts `Bool` values for `tol` and `max_iterations` in `CoadjointSplitting`.

- **location:** `src/coadjoint/integrator.jl:5`
- **evidence:** Because `Bool <: Integer <: Real`, `_validate_splitting` (`src/coadjoint/integrator.jl:5-10`)
  accepts `CoadjointSplitting(2; tol = true)` (constructing `CoadjointSplitting{Bool}(2, true, 20)`)
  and `CoadjointSplitting(2; max_iterations = true)` (constructing `CoadjointSplitting{Nothing}(2, nothing, 1)`)
  instead of throwing `ArgumentError`.
- **kind:** defect
- **found:** 2026-12-06

### K191 · The phases and the Picard floor of `coadjoint_step!`, and the product in `coadjoint_hbar`, overflow for steps, states or domains near `floatmax(T)` or `floatmin(T)`.

- **location:** `src/coadjoint/integrator.jl` `θ = -(τ_kick * ϕj) / hbar`
- **evidence:** the potential kick of the Fourier and the sine basis
  (`src/coadjoint/integrator.jl` `θ = -(τ_kick * ϕj) / hbar`), the Fourier kinetic substep
  (`src/coadjoint/integrator.jl` `θ = -(τ_sub * tm) / hbar`) and the sine kinetic substep
  (`src/coadjoint/sine_basis.jl` `θ = -(τ_sub * T_kin[m]) / hbar`) evaluate `τ * ϕ` and
  `τ * T_kin` before the division by `hbar`,
  the spline Picard floor (`src/coadjoint/integrator.jl`
  `phi_floor = (abs(mass) * basis.L) * c_floor`) evaluates `abs(mass) * L * c_floor`, and
  `coadjoint_hbar` (`src/coadjoint/distribution.jl` `function coadjoint_hbar(`) evaluates
  `L * V_eff` and `T(rank)`, all in plain `T` arithmetic. On
  `CoadjointFourierBasis((0.0f0, Float32(4π)), 8; hbar = 1.0f10)` with a single orbital
  `U[1, 1] = 1`, `Λ = Float32[0]` and `τ = 1.0f19`, `τ_sub * tm` overflows to `Inf32` before
  division by `hbar` (although the phase `τ * maximum(T_kin) / hbar = 2.0e29` is finite), and
  `cis(-Inf32)` throws `DomainError` without rolling back `d.U`. On
  `CoadjointSplineBasis((0.0f0, 1.0f6), 8, 3; hbar = 1.0f34)` with a constant normalised orbital,
  `Λ = Float32[1.0f34]` and `τ = 0.1f0`, `coadjoint_step!` throws `coadjoint_step!: spline Picard
  floor overflowed in Float32` and restores `d.U`. `coadjoint_hbar(1.0f20, 1.0f20, 10_000)` throws
  `coadjoint_hbar: resulting hbar = Inf is not finite and positive in Float32`, although
  `hbar = 3.2e35` is finite.
- **kind:** defect
- **found:** 2026-12-06; a limit of the decided form: plain arithmetic for every element type,
  without rescaling, decided by the user on PR #193 and extended to `coadjoint_step!` and
  `coadjoint_hbar` (see K186 and K188)

### K192 · Unscaled 2D operator intermediates (`abs2(U)`, plain-`T` FFTs, and SVD) in `CoadjointOrbitDistribution2D`, `coadjoint_invariants`, and `coadjoint_step!` overflow or underflow for orbitals or domains near `floatmax(T)` or `floatmin(T)`.

- **location:** `src/coadjoint/distribution_2d.jl` `function coadjoint_invariants(`
- **evidence:** the density sums (`src/coadjoint/distribution_2d.jl` `function coadjoint_invariants(`, `src/coadjoint/distribution_2d.jl` `function _fourier_2d_density_potential!(`), 2D FFTs, and
  positive-factorisation SVDs evaluate in plain `T` arithmetic. In `Float32`, on
  `CoadjointFourierBasis2D((0.0f0, Float32(4π)), (0.0f0, Float32(4π)), 4, 4; hbar = 1.0f0)` with
  `U = fill(ComplexF32(2.0f19), 4, 4, 1)` and `Λ = Float32[1.0f-38]`, the exact product
  `Λ[1] |U[1, 1, 1]|² = 4` is finite, but `abs2(U[1, 1, 1])` overflows first, so
  `coadjoint_invariants(d)` returns `mass = Inf32` and `energy_kinetic = NaN32`, and
  `coadjoint_step!(d, CoadjointSplitting(2), ws, 0.1f0)` produces non-finite `ϕ` in
  `_fourier_2d_density_potential!` and propagates the overflow in plain `Float32` arithmetic
  without rolling back `d.U`.
- **kind:** defect
- **found:** 2026-12-06; a limit of the decided form: plain-`T` FFT, SVD, and orbital-square
  arithmetic without rescaling, decided plan-wide for the 2D2V coadjoint-orbit parts (see K187)

### K194 · Unscaled 2D Vlasov–Maxwell operator intermediates (`abs2(U)`, plain-`T` FFTs, SVDs, and field squares) in `CoadjointMaxwellState2D`, `coadjoint_maxwell_fields`, `coadjoint_maxwell_invariants`, and `coadjoint_maxwell_step!` overflow or underflow for orbitals, fields, or domains near `floatmax(T)` or `floatmin(T)`.

- **location:** `src/coadjoint/maxwell_2d.jl` `function _maxwell_2d_density_poisson(`
- **evidence:** the density sums (`src/coadjoint/maxwell_2d.jl` `function _maxwell_2d_density_poisson(`, `src/coadjoint/maxwell_2d.jl` `function _maxwell_2d_step_phi!(`), 1D/2D FFTs, field squares, and
  positive-factorisation SVDs evaluate in plain `T` arithmetic. In `Float32`, on
  `CoadjointFourierBasis2D((0.0f0, Float32(4π)), (0.0f0, Float32(4π)), 4, 4; hbar = 1.0f0)` with
  `U = fill(ComplexF32(2.0f19), 4, 4, 1)`, `Λ = Float32[1.0f-38]`, and zero electromagnetic
  fields, `coadjoint_maxwell_invariants(st)` returns `mass = Inf32` and `energy_kinetic_x = NaN32`,
  and `coadjoint_maxwell_step!(st, CoadjointMaxwellSplitting(2), ws, 0.1f0)` produces non-finite
  `ϕ` in `_maxwell_2d_step_phi!` and propagates the overflow in plain `Float32` arithmetic without
  rolling back the state fields.
- **kind:** defect
- **found:** 2026-12-07; a limit of the decided form: plain-`T` FFT, SVD, orbital-square, and
  field-square arithmetic without rescaling, decided plan-wide for the 2D2V coadjoint-orbit parts

### K195 · `CoadjointFourierBasis` accepts a grid whose rounded nodes are materially nonuniform, and the node-based phases `cis(k[m] * (x[j] - a))` of its factorisation then mix the Fourier modes.

- **location:** `src/coadjoint/distribution.jl` `all(j -> a + T(j) * hx > a + T(j - 1) * hx`
- **evidence:** `_check_coadjoint_grid` (`src/coadjoint/distribution.jl`
  `all(j -> a + T(j) * hx > a + T(j - 1) * hx`) checks only that the nodes `a + j * hx`
  increase, and `_build_positive_factor` (`src/coadjoint/distribution.jl`
  `cis(km * (x[j] - a))`) builds the phases from the rounded nodes. In `Float32`,
  `CoadjointFourierBasis((16777216f0, 16777226f0), 4; hbar = 1f0)` has the node offsets
  `x .- a = [0, 2, 4, 8]` for `hx = 2.5`. For an `f0` that is 1 at the Nyquist velocity `v[3]`
  and 0 elsewhere, `CoadjointOrbitDistribution(basis, f0; rmax = 1)` puts the fractions
  `[0.0625, 0.0712, 0.592, 0.274]` of `abs2.(fft(U[:, 1]))` into the four
  modes, so 59 % is in the Nyquist mode, where a uniform grid puts all of it. On the same x
  domain, `CoadjointFourierBasis2D` throws `ArgumentError: CoadjointFourierBasis2D: x grid is
  materially nonuniform in Float32`.
- **kind:** defect
- **found:** PR #199

### K196 · The phases of the 2D2V `coadjoint_step!` and the Casimirs of the 2D2V `coadjoint_invariants` overflow or underflow for steps, states or bases near `floatmax(T)` or `floatmin(T)`.

- **location:** `src/coadjoint/distribution_2d.jl` `θ = -(τ_kin * t) / hbar`
- **evidence:** the Fourier kinetic substep (`src/coadjoint/distribution_2d.jl` `θ = -(τ_kin * t) / hbar`) evaluates
  `τ_kin * (Tx[i] + Ty[j])` and the potential kick (`src/coadjoint/distribution_2d.jl` `θ = -(τ_kick * (q * ϕij)) / hbar`) evaluates `τ_kick * (q * ϕ[i, j])`
  before the division by `hbar`, the Yoshida composition multiplies `τ` by its weights before
  the substeps, and `purity_casimir` and `cubic_casimir` (`src/coadjoint/distribution_2d.jl` `purity = t2 / ((T(8) * T(π)^2) * h2)`, `src/coadjoint/distribution_2d.jl` `cubic = t3 / ((T(48) * (T(π)^2 * T(π)^2)) * (h2 * h2))`) evaluate `Λ^2`, `Λ^3`,
  `hbar^2` and `hbar^4`, all in plain `T` arithmetic without per-step rollback. In `Float32`, on
  `CoadjointFourierBasis2D((0.0f0, Float32(4π)), (0.0f0, Float32(4π)), 8, 8; hbar = 1.0f10)` with
  a single orbital `U[1, 1, 1] = 1`, `Λ = Float32[0]` and `τ = 1.0f19`, `τ_kin * t` overflows to
  `Inf32` before division by `hbar` (although `(τ / 2) * maximum(Tx + Ty) / hbar = 2.0e29` is
  finite), and `cis(-Inf32)` throws `DomainError`. On
  `CoadjointFourierBasis2D((0.0f0, Float32(2π)), (0.0f0, Float32(2π)), 2, 2; hbar = 1.0f-10)`,
  `CoadjointSplitting(4)` with `τ = 2.8f38` overflows `w1 * τ` to `Inf32`.
  On
  `CoadjointFourierBasis2D((0.0f0, 4.0f0), (0.0f0, 4.0f0), 4, 4; hbar = 1.0f10)` with
  `U[1, 1, 1] = 1` and `Λ = Float32[1.0f20]`, `coadjoint_invariants(d)` returns
  `purity_casimir = Inf32` and `cubic_casimir = NaN32`, where the exact values are `1.27e18` and
  `2.14e16`. With `hbar = 1.0f-12` and `Λ = Float32[1.0f-20]`, it returns `cubic_casimir = NaN32`,
  where the exact value is `2.14e-16`.
- **kind:** defect
- **found:** PR #199; a limit of the decided form: plain arithmetic for every element type,
  without rescaling, decided by the user on PR #193 and applied to the 2D2V step and invariants
  on PR #199 (see K191 and K192)

### K198 · The phases, the plasma frequency, the Poisson product and the current products of the 2D2V `coadjoint_maxwell_step!`, and the Casimirs of `coadjoint_maxwell_invariants`, overflow or underflow for steps, states or bases near `floatmax(T)` or `floatmin(T)`.

- **location:** `src/coadjoint/maxwell_2d.jl` `θ = -(τ_sub * ((v1 * T(0.5)) * v1)) / hbar`
- **evidence:** the kinetic substeps (`src/coadjoint/maxwell_2d.jl` `θ = -(τ_sub * ((v1 * T(0.5)) * v1)) / hbar`, one kernel for x and y) evaluate
  `τ_sub * (v^2 / 2)` and the potential kick (`src/coadjoint/maxwell_2d.jl` `θ = -(τ_sub * (q * ϕij)) / hbar`) evaluates `τ_sub * (q * ϕ)` before the
  division by `hbar`; the Peierls gauge phase (`src/coadjoint/maxwell_2d.jl` `return (q * Λ_val) / hbar`) evaluates `q * Λ` before the division by
  `hbar`; the Yoshida composition multiplies `τ` by its weights before the substeps (`src/coadjoint/maxwell_2d.jl` `w1, w0 = _yoshida_weights(T)`);
  `ωp²` (`src/coadjoint/maxwell_2d.jl` `ωp2 = ((st.q * st.q) * mass_Λ)`) forms `q * q`; the Poisson products (`src/coadjoint/maxwell_2d.jl` `ph = (q * basis.G_hat[i, j]) * n_c[i, j]`, `src/coadjoint/maxwell_2d.jl` `hat2[i, j] = (q * G_hat[i, j]) * hat1[i, j]`) form `q * G_hat`; the
  currents form `q / (Lx * hy)` and `q / (hx * Ly)` (`src/coadjoint/maxwell_2d.jl` `fac_J0 = q / _axis_strip(basis, axis)`, with the strips at `src/coadjoint/maxwell_2d.jl` `_axis_strip(basis::CoadjointFourierBasis2D, ::Val{1})`, `src/coadjoint/maxwell_2d.jl` `_axis_strip(basis::CoadjointFourierBasis2D, ::Val{2})`)
  and `q / k` (`src/coadjoint/maxwell_2d.jl` `qk = q / k`); and
  `coadjoint_maxwell_invariants` (`src/coadjoint/maxwell_2d.jl` `_casimirs_2d(G_ov, Λ, basis.hbar)`) evaluates the Casimirs with `_casimirs_2d`, which forms
  `Λ^2`, `Λ^3`, `hbar^2` and `hbar^4`; all in plain `T` arithmetic without per-step rollback. In
  `Float32`, on
  `CoadjointFourierBasis2D((0.0f0, Float32(4π)), (0.0f0, Float32(4π)), 8, 8; hbar = 1.0f10)` with
  `U[1, 1, 1] = 1`, `Λ = Float32[0]`, zero fields and `τ = 1.0f19`, `τ_sub * ((v1 * T(0.5)) * v1)`
  overflows to `Inf32` before division by `hbar` (although `(τ / 2) * maximum(vx)^2 / 2 / hbar =
  1.0e29` is finite), and `cis(-Inf32)` throws `DomainError`. On
  `CoadjointFourierBasis2D((0.0f0, 1.0f18), (0.0f0, 1.0f18), 4, 4; hbar = 1.0f18)` with
  `U = fill(ComplexF32(0.25), 4, 4, 1)`, `Λ = Float32[4.0f-4]` and `q = -1.0f20`, the step with
  `CoadjointMaxwellSplitting(2; diamagnetic = true)` and `τ = 0.25f0` throws
  `coadjoint_maxwell_step!: 2D plasma frequency squared overflowed in Float32`, although
  `ωp² = 4.0`. On the same basis with `U[1, 1, 1] = sqrt(0.75f0)`, `U[2, 2, 1] = sqrt(0.25f0)`,
  `Λ = Float32[1.0f-2]` and `q = -1.0f18`, `q * G_hat[2, 1] = -Inf32`, so all 16 entries of
  `coadjoint_maxwell_fields(st).ϕ` are non-finite and `energy_E_long = NaN32`, where the Float64
  run gives `maximum(abs, ϕ) = 1.39e15` and `energy_E_long = 5.70e30`. On
  `CoadjointFourierBasis2D((0.0f0, 4.0f0), (0.0f0, 4.0f0), 4, 4; hbar = 1.0f10)` with
  `U[1, 1, 1] = 1` and `Λ = Float32[1.0f20]`, `coadjoint_maxwell_invariants(st)` returns
  `purity_casimir = Inf32` and `cubic_casimir = NaN32`, where the exact values are `1.27e18` and
  `2.14e16`.
- **kind:** defect
- **found:** PR #201; a limit of the decided form: plain arithmetic for every element type,
  without rescaling, decided by the user on PR #193 and applied to the 2D2V Vlasov–Maxwell step
  and invariants on PR #201 (see K191, K194 and K196)

### K207 · Zygote cannot differentiate the Klimontovich bridge loss, and no AD rule covers the mass solve of the deposition.

- **location:** `ext/MultiModalAutoEncoderExt.jl:213`
- **evidence:** the deposition accumulates its moments in place, `c[...] += ex[s] * wv`
  (`:213`), so `Zygote.gradient(p -> loss(z, x, v, p), ps)` of a
  `klimontovich_bridge_loss` throws `Mutating arrays is not supported -- called
  setindex!(Matrix{Float64}, ...)`, with `ps` a `NamedTuple` of `StiefelManifold`s or of plain
  matrices. The gradient in `ps` does not need the deposition, which is constant in `ps`, but
  Zygote still runs its pullback. The mass solve `mass_solve!(c, l.mass, c)` (`:218`) with the
  `KroneckerMass` of SimpleSplines has no `ChainRulesCore` rule, and it takes no `ForwardDiff.Dual`
  argument: its `CirculantMass` factor applies a real FFTW plan, and `mul!` has no method for a
  `Dual` vector. Neither limit is reached today: the layer types `x`, `v` and the weights with the
  element type of its bases, so no `Dual` enters it, and `ForwardDiff.gradient` of the loss in
  the parameters of the spline frontend works and equals the gradient with the dense deposition
  ("Structured solves against the dense solves" in `test/rom/multimodal_vlasov_frontends.jl`).
  A fix wraps the deposition in an `rrule` with a zero cotangent for `x`, `v` and the weights. A
  gradient in the particles needs two steps of the pullback: the mass solve, which is
  self-adjoint, maps the cotangent `c̄` of the solved moments to `M⁻¹ c̄`, the cotangent of the
  moments before the solve; the adjoint of the particle scatter, with the derivatives of the
  spline evaluations, maps that to the cotangents of `x`, `v` and the weights.
- **kind:** defect
- **found:** 2026-12-08

### K203 · The phases, the plasma frequency, the Poisson product, the current products, and the Casimirs of the 3D3V Vlasov–Maxwell operators overflow or underflow for steps, states, or bases near `floatmax(T)` or `floatmin(T)`.

- **location:** `src/coadjoint/maxwell_3d.jl` `function _maxwell_3d_step_axis!(`
- **evidence:** the axis-generic kinetic substep (`src/coadjoint/maxwell_3d.jl`
  `function _maxwell_3d_step_axis!(`, for x, y and z) evaluates `τ_sub * ((v1 * T(0.5)) * v1)`
  and the potential kick (`src/coadjoint/maxwell_3d.jl` `θ = -(τ_sub * (q * ϕijl)) / hbar`)
  evaluates `τ_sub * (q * ϕijl)` before dividing by `hbar`; the Yoshida composition multiplies
  `τ_T` by its weights before the substeps (`src/coadjoint/maxwell_3d.jl`
  `w1, w0 = _yoshida_weights(T)`); `ωp2` (`src/coadjoint/maxwell_3d.jl`
  `function _maxwell_3d_plasma_freq2(`) forms `q * q`; the Poisson products
  (`src/coadjoint/maxwell_3d.jl` `function _maxwell_3d_density_poisson!(` and
  `src/coadjoint/maxwell_3d.jl` `hat2[i, j, l] = (q * G_hat[i, j, l]) * hat1[i, j, l]`) form
  `q * G_hat`; the currents form `q / ((Lx * hy) * hz)`, `q / ((hx * Ly) * hz)`,
  `q / ((hx * hy) * Lz)` via `_axis_strip` (`src/coadjoint/maxwell_3d.jl`
  `fac_J0 = q / _axis_strip(basis, axis)`) and `q / k` via `_current_mode_2d`
  (`src/coadjoint/maxwell_3d.jl` `hat2[i, j, l] = _current_mode_2d(q, k, hat1[i, j, l])`);
  `coadjoint_maxwell_invariants` (`src/coadjoint/maxwell_3d.jl`
  `_casimirs_3d(G_ov, Λ, basis.hbar)`) evaluates the Casimirs via `_casimirs_3d`, forming `Λ^2`,
  `Λ^3`, `hbar^3`, and `hbar^6`; and the 1D/3D FFTs, SVDs, density sums, and field squares
  evaluate without rescaling — all in plain `T` arithmetic without per-step rollback. In `Float32`,
  on
  `CoadjointFourierBasis3D((0.0f0, Float32(4π)), (0.0f0, Float32(4π)), (0.0f0, Float32(4π)), 8, 8, 8; hbar = 1.0f10)`
  with `U[1, 1, 1, 1] = 1`, `Λ = Float32[0]`, zero fields, and `τ = 1.0f19`,
  `τ_sub * ((v1 * T(0.5)) * v1)` overflows to `Inf32` before division by `hbar` (although the
  largest phase `(τ / 2) * (maximum(abs, vx)^2 / 2) / hbar = 1.0e29` is finite), and `cis(-Inf32)`
  throws `DomainError`. On
  `CoadjointFourierBasis3D((0.0f0, 1.0f12), (0.0f0, 1.0f12), (0.0f0, 1.0f12), 4, 4, 4; hbar = 1.0f12)`
  with `U = fill(ComplexF32(0.125), 4, 4, 4, 1)`, `Λ = Float32[4.0f-4]`, zero fields, and
  `q = -1.0f20`, the step with `CoadjointMaxwellSplitting(2; diamagnetic = true)` and `τ = 0.25f0`
  throws `coadjoint_maxwell_step!: 3D plasma frequency squared overflowed in Float32`, although
  `ωp² = 4.0`. On the same basis with `U[1, 1, 1, 1] = sqrt(0.75f0)`,
  `U[2, 2, 2, 1] = sqrt(0.25f0)`, `Λ = Float32[1.0f-2]`, and `q = -1.0f18`,
  `q * G_hat[2, 1, 1] = -Inf32`, so all 64 entries of `coadjoint_maxwell_fields(st).ϕ` are
  non-finite and `energy_E_long = NaN32`, where the `Float64` run gives
  `maximum(abs, ϕ) = 3.95e3` and `energy_E_long = 1.64e19`. On
  `CoadjointFourierBasis3D((0.0f0, 4.0f0), (0.0f0, 4.0f0), (0.0f0, 4.0f0), 4, 4, 4; hbar = 1.0f7)`
  with `U[1, 1, 1, 1] = 1`, `Λ = Float32[1.0f20]`, and zero fields,
  `coadjoint_maxwell_invariants(st)` returns `purity_casimir = Inf32` and `cubic_casimir = NaN32`,
  where the exact values are `2.02e16` and `5.42e12`.
- **kind:** defect
- **found:** 2026-12-08; a limit of the decided form: plain arithmetic for every element type,
  without rescaling, decided by the user on PR #193 and applied to the 3D3V Vlasov–Maxwell
  operators (see K191, K194, K198, and K204)

### K204 · The phases of the 3D3V `coadjoint_step!` and the Casimirs, FFTs, and density sums of the 3D3V `coadjoint_invariants` overflow or underflow for steps, states, or bases near `floatmax(T)` or `floatmin(T)`.

- **location:** `src/coadjoint/distribution_3d.jl` `ph[i] = cis(-(τ_kin * ti) / hbar)`
- **evidence:** the 3D Fourier kinetic substep (`src/coadjoint/distribution_3d.jl` `ph[i] = cis(-(τ_kin * ti) / hbar)`, called at `src/coadjoint/distribution_3d.jl` `_fill_kinetic_phases_3d!(phx, basis.Tx`) evaluates
  `τ_kin * T_axis[i]` and the potential kick (`src/coadjoint/distribution_3d.jl` `θ = -(τ_kick * (q * ϕijl)) / hbar`) evaluates
  `τ_kick * (q * ϕ[i, j, l])` before dividing by `hbar`; the Yoshida composition multiplies `τ` by
  its weights before the substeps (`src/coadjoint/distribution_3d.jl` `function _coadjoint_step_3d_impl!(`); `purity_casimir` and `cubic_casimir` (`src/coadjoint/distribution_3d.jl` `purity = t2 / ((T(16) * pi3) * h3)`, `src/coadjoint/distribution_3d.jl` `cubic = t3 / ((T(192) * (pi3 * pi3)) * (h3 * h3))`)
  evaluate `Λ^2`, `Λ^3`, `hbar^3`, and `hbar^6`; and the density sums, 3D FFTs, and 1D SVDs
  evaluate without rescaling — all in plain `T` arithmetic without per-step rollback. In `Float32`,
  on
  `CoadjointFourierBasis3D((0.0f0, Float32(4π)), (0.0f0, Float32(4π)), (0.0f0, Float32(4π)), 8, 8, 8; hbar = 1.0f10)`
  with a single orbital `U[1, 1, 1, 1] = 1`, `Λ = Float32[0]`, and `τ = 1.0f19`, `τ_kin * ti`
  overflows to `Inf32` before division by `hbar` (although `(τ / 2) * maximum(Tx) / hbar = 1.0e29`
  is finite), and `cis(-Inf32)` throws `DomainError`. On
  `CoadjointFourierBasis3D((0.0f0, Float32(2π)), (0.0f0, Float32(2π)), (0.0f0, Float32(2π)), 2, 2, 2; hbar = 1.0f-10)`,
  `CoadjointSplitting(4)` with `τ = 2.8f38` overflows `w1 * τ` to `Inf32`. On
  `CoadjointFourierBasis3D((0.0f0, 4.0f0), (0.0f0, 4.0f0), (0.0f0, 4.0f0), 4, 4, 4; hbar = 1.0f7)`
  with `U[1, 1, 1, 1] = 1` and `Λ = Float32[1.0f20]`, `coadjoint_invariants(d)` returns
  `purity_casimir = Inf32` and `cubic_casimir = NaN32`, where the exact values are `2.02e16` and
  `5.42e12`. With `hbar = 1.0f-8` and `Λ = Float32[1.0f-16]`, it returns `cubic_casimir = NaN32`,
  where the exact value is `5.42e-6`.
- **kind:** defect
- **found:** 2026-12-07; a limit of the decided form: plain arithmetic for every element type,
  without rescaling, decided by the user on PR #193 and applied to the 3D3V Vlasov–Poisson step
  and invariants (see K191, K192, and K196)

### K209 · The default solver of the Lenard–Bernstein `GeometricIntegrator` infers as the abstract `Newton`.

- **location:** `src/models/lenard_bernstein.jl` (`_lb_solver`), `src/methods/geometric_integrator.jl` (`_matrix_free_solver`)
- **evidence:** `_lb_solver` passes `maxiter = max(30, M + 3)`, a value known only at run time,
  to `GeometricSolvers.GMRES(; maxiter, forcing)`. The keyword constructor of GeometricSolvers
  0.1.6 then infers without its last type parameter: `Base.return_types(n -> GMRES(; maxiter =
  n), (Int,))` gives `GMRES{EisenstatWalkerChoice2{Float64}, Nothing, Nothing, Nothing}`, and
  `_matrix_free_solver(ImplicitMidpoint(), Float64, maxiter)` infers as `Newton`. With the
  constant default `maxiter = 30`, as the grid 1D1V model calls it, the type is concrete. The
  cost is one dynamic dispatch when the integrator is built; the steps are not affected, and
  `GeometricIntegrators.GeometricIntegrator(equ, ImplicitMidpoint())` does not infer
  concretely either. The fix is in the keyword constructor of `GMRES` in GeometricSolvers.
- **kind:** upstream
- **found:** 2026-12-09

### K210 · The magnetic kinetic substep of the 2D2V and 3D3V `coadjoint_step!` is the symmetric 3-shear map, not the exponential of the discrete magnetic Hamiltonian that `coadjoint_landau_distribution` diagonalises, so a discrete Landau eigenstate moves by O(τ³) per step.

- **location:** `src/coadjoint/distribution_2d.jl` `function _fourier_2d_kinetic_step!(`
- **evidence:** the shears of `_fourier_2d_magnetic_x_shear!` and `_fourier_2d_magnetic_y_shear!`
  wrap the velocities into the Brillouin zone, so on the finite grid they do not commute to a
  constant and the mp(2) factorisation of the continuum cyclotron rotation is not exact. On
  `CoadjointFourierBasis2D(1.0, 1.0, 2, 2; hbar = 1 / (2π))` with `q = B0 = 1` and the ground state
  of `coadjoint_landau_distribution(...; rmax = 1)`, one kinetic substep moves the projector
  `u u'` by `2.17e-4`, `2.82e-5` and `3.56e-6` in the Frobenius norm at `τ = 0.2`, `0.1` and
  `0.05`, while `exp(-iτH/ħ)` of `_build_landau_hamiltonian_2d` keeps it to `8e-16`; on `4 × 4`
  nodes the shear map gives `1.05e-7`, `1.91e-8` and `2.64e-9`. The 3D substep
  (`src/coadjoint/distribution_3d.jl` `function _fourier_3d_kinetic_step!(`) uses the same shears
  in `(x, y)`. The map is symmetric, so the Strang and Yoshida compositions keep their orders; the
  testset "magnetic kinetic substep against the discrete Landau exponential (K210)" asserts the
  third-order local error. An exact substep needs the dense `Nx Ny × Nx Ny` propagator or its
  eigenbasis, which is a decision on cost.
- **kind:** defect
- **found:** PR #211

### K211 · No test runs the `B0 ≠ 0` branch of the 2D2V `coadjoint_maxwell_invariants` or checks the Vlasov–Maxwell energy with `B0 ≠ 0`.

- **location:** `test/coadjoint/magnetic.jl`
- **evidence:** the testset "2D2V and 3D3V VM with B0: invariants, convergence, fields, overflow guards"
  calls `coadjoint_maxwell_invariants` only on the 3D state `st3`, and asserts no energy. The
  review of PR #211 reports that the order-4 energy error of the 2D2V Vlasov–Maxwell step with
  `B0 ≠ 0` is not monotone in `dt`, and asks whether the Yoshida stages lose order when their
  cyclotron subcycle counts differ; this file does not reproduce that measurement.
- **kind:** missing test
- **found:** PR #211

### K213 · The Dirac flux check accepts a non-integer flux up to a quarter flux quantum once `sqrt(eps(T)) * abs(flux)` reaches `1/4`, from `abs(flux) ≈ 724` in `Float32`.

- **location:** `src/coadjoint/magnetic.jl` `function _validate_magnetic_field_2d(`
- **evidence:** the tolerance is `min(sqrt(eps(T)) * max(1, abs(flux)), 1/4)`. With unit lengths,
  `q = 1` and `hbar = Float32(1 / (2π))`, `B0 = 1000.25f0` and `B0 = 1000.2f0` are accepted, and
  `B0 = 100.25f0` is refused. At `B0 = 1000.25f0` the flux evaluates to `1000.25` in `Float32`
  (`1000.2500404` in `Float64` from the same stored inputs), so the Landau gauge factor over one
  period, `cispi(-2 flux)`, is `-0.00025 - 1.0im`: a quarter turn from `1`. A tolerance from the
  rounding of the flux alone, about `16 eps(T) abs(flux)`, refuses both, but also refuses a user's
  `hbar` that is quantised to fewer digits than `T` holds, which is a legitimate input. Normalising
  an accepted field to the nearest verified integer flux changes the user's `B0` without notice.
  Both are decisions on the tolerance.
- **kind:** defect
- **found:** PR #211

### K214 · The magnetic Vlasov–Maxwell substeps repeat whole loops only to multiply by the Landau gauge factor `G_xy`.

- **location:** `src/coadjoint/maxwell_2d.jl` `function _maxwell_2d_step_axis!(`
- **evidence:** the pre-step density loop and the gauge-restore loop of `_maxwell_2d_step_axis!`
  exist twice, once with `conj(G_phase[i, j]) * G_xy[i, j]` and once with `conj(G_phase[i, j])`;
  `_maxwell_3d_step_axis!` in `src/coadjoint/maxwell_3d.jl` repeats the same pairs. One loop with a
  loop-invariant factor gives the same values, apart from the sign of a zero, and removes about
  50 lines; its effect on the zero-allocation warm steps is not measured.
- **kind:** defect
- **found:** PR #211

### K216 · `coadjoint_magnetic_hbar` refuses inputs whose target `hbar` is finite when the numerator `√Lx * √Ly * V_eff` overflows.

- **location:** `src/coadjoint/magnetic.jl` `hbar_target = (sqrt(Lx_T) * sqrt(Ly_T) * V_T) / (T(π) * sqrt_rank)`
- **evidence:** the target is the plain-`T` product `√Lx * √Ly * V_eff` divided by `π √rank`.
  `coadjoint_magnetic_hbar(1f19, 1f19, 0.5f0, 4f19, 256; q = 1f0)` throws
  `ArgumentError: coadjoint_magnetic_hbar: target hbar = Inf is not finite and ≥ floatmin(Float32)`,
  because `1f19 * 4f19` overflows `Float32`. A 256-bit evaluation from the same inputs gives the
  target `7.96e36`, the flux `1.0` and the quantised `hbar` `7.96e36`, all finite in `Float32`. With
  `B0 = 0.375f0` and `V_eff = 3f19` the numerator stays finite, and the call returns `5.97f36`.
  An exponent-scaled product and quotient would keep the numerator finite. The case needs lengths
  and velocities near `1e19`, and the code is not changed, by decision on PR #211.
- **kind:** defect
- **found:** PR #211

### K217 · The Dirac flux check of `B0` and `coadjoint_magnetic_hbar` evaluate the flux from the product `q * B0` rounded in `T`, which is coarse where that product is subnormal.

- **location:** `src/coadjoint/magnetic.jl` `flux = ((q * B0_T) * (Lx * Ly)) / ((T(2) * T(π)) * hbar)`
- **evidence:** `coadjoint_magnetic_hbar` forms the same product
  (`src/coadjoint/magnetic.jl` `flux_num = abs(q_T * B0_T) * (Lx_T * Ly_T)`). In `Float32`, with
  `Lx = Ly = 1f18`, `q = 1f-23`, `B0 = 1f-22` and `hbar = 2.2302356f-10`, `q * B0` rounds to
  `nextfloat(0f0) = 1.0f-45`, the flux evaluates to `1.0`, and
  `_validate_magnetic_field_2d(Float32, 1f18, 1f18, hbar, 1f-23, 1f-22, ...)` accepts `B0`. A 256-bit
  evaluation from the same stored inputs gives the flux `0.7136`, more than the quarter quantum
  that the tolerance allows. With `q = 1f0` and `B0 = nextfloat(0f0)` the product is exact, the
  256-bit flux is `1.0`, and the check accepts it correctly. An exponent-scaled or wider flux
  would avoid the rounded product. The case needs `|q B0|` below `floatmin(T)`, and the code is
  not changed, by decision on PR #211.
- **kind:** defect
- **found:** PR #211

### K218 · With `B0 ≠ 0`, the cyclotron subcycle count of the 2D2V and 3D3V Vlasov–Maxwell Strang substeps grows linearly with `|q B0| τ`, without a bound.

- **location:** `src/coadjoint/maxwell_2d.jl` `function _maxwell_2d_strang_substep!(`
- **evidence:** the 2D substep of length `τ` runs its x and y sweeps as
  `max(1, ⌈2 |q B0| τ⌉)` subcycles; the 3D substep
  (`src/coadjoint/maxwell_3d.jl` `function _maxwell_3d_strang_substep!(`) runs
  `max(1, ⌈|q B0| τ⌉)` subcycles on each side of the z sweep. The only guard is the conversion of
  the count to `Int`. With `Lx = Ly = 1e-4` (and `Lz = 1e-4`), `hbar = 1 / (2π)`, `q = 1` and
  `B0 = 1e8`, which is one flux quantum, an order-2 step of `τ = 1` schedules `2e8` subcycles in
  2D and `2 × 1e8` in 3D, `6e8` x and y sweeps each, with no error and no progress report. The count
  is the accuracy requirement on the cyclotron angle per subcycle, so the code keeps it: a work
  budget or a rejection above a limit would change the accepted inputs, and that decision is not
  taken, as for the tolerance of K213. The docstrings of both `coadjoint_maxwell_step!` methods
  state the linear cost.
- **kind:** defect
- **found:** PR #211

### K219 · With restart `min(N, 64)`, the preconditioned GMRES of the implicit plasma substep can stall where a dense solve of its Cayley system succeeds.

- **location:** `src/coadjoint/maxwell_integrator.jl` `function _maxwell_krylov_solve!(`
- **evidence:** the implicit plasma substep of `diamagnetic = true` solves each column of its
  Cayley system by the GMRES of GeometricSolvers 0.1.4 with restart `min(N, 64)`,
  right-preconditioned by `diag(eph)`, with a budget of 600 Arnoldi products per solve. Above
  `N = 64` the GMRES restarts, and its iterations per solve can grow until the budget runs out;
  the step then throws `ErrorException` naming the basis and rolls back all five state fields. On
  the state of `_make_perturbed_state` in `test/coadjoint/maxwell_integrator.jl` (`L = 4π`,
  `rmax = 4`, `Np2 = 4`, `q = -1.3`, `hbar = coadjoint_hbar(L, 4, 4)`),
  `CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)` at `dt = 10 (4π / 32)`
  (`ωp·dt = 5.16`) throws
  `coadjoint_maxwell_step!: <basis> Krylov solve failed to converge in 600 Arnoldi products`
  with the state bit-exact unchanged: at step 14 of 15 on cubic splines with `N = 128` and on the
  Fourier basis with `N = 128`, in Float64 and Float32, and on cubic splines with `N = 256` at
  step 14 in Float64 and step 13 in Float32 (Julia 1.13.5). The largest solves before that step
  take 152 to 163 Arnoldi products in Float64 and 65 to 118 in Float32, against at most 13 at
  `ωp·dt ≤ 3.5` on the state of `scripts/maxwell_matrix_free_benchmark.jl`. The dense LU solve
  of commit `3d5c05f` completes the 15 steps. The open follow-ups are a stronger preconditioner
  and a dense fallback.
- **kind:** defect (a limit of the Krylov solve)
- **found:** 2026-12-11; a limit of the form decided for the part: the restart `min(N, 64)`,
  the budget of 600 Arnoldi products, and an `ErrorException` with rollback when it runs out

### K221 · A finite velocity whose phase `v * s * hx / hbar` or `v * d / hbar` overflows makes `wigner_distribution` and `husimi_distribution` throw a `DomainError` from `cis`, not an `ArgumentError`.

- **location:** `src/coadjoint/readout.jl` `function _wigner_vel_matrix(`
- **evidence:** the Wigner velocity matrix (`E_v[idx, jv] = inv_scale * cis(-vj * (T(s) * hx) * inv_hbar)`)
  and the Husimi wavepackets (`F_i[j, l] = gl * cis(-v_e[j] * dl)`) form the velocity phase in
  plain `T`, and the evaluation guards check only that each `v` is finite. On
  `CoadjointFourierBasis((0, 2π), 16; hbar = 0.25)` with one constant orbital, the electrostatic
  `wigner_distribution(d, T[0.5], T[floatmax(T) / 2])` and `husimi_distribution` of a
  `CoadjointOrbitDistribution`, and both readouts of a `CoadjointMaxwellState` in the mechanical
  velocity `v1`, throw `DomainError with -Inf: sincos(x) is only defined for finite x.`, in
  `Float64` and `Float32`. No decided edge names a finite velocity whose phase overflows.
- **kind:** defect
- **found:** 2026-12-11; both velocity phases are unchanged since 431d4f9, and the
  `CoadjointMaxwellState` readouts share them with the electrostatic readouts

### K222 · With `diamagnetic = true`, the Picard iteration of the implicit plasma substep of `coadjoint_maxwell_step!` does not converge beyond a step that depends on the state.

- **location:** `src/coadjoint/maxwell_integrator.jl` `function _maxwell_implicit_plasma_step!(`
- **evidence:** the implicit plasma substep has no stability step limit, but its Picard iteration
  for the trapezoid potential converges only up to a step that depends on the state; beyond it
  the step throws `ErrorException` and rolls back all five state fields. On the state of
  `_make_perturbed_state` in `test/coadjoint/maxwell_integrator.jl` (`L = 4π`, `rmax = 4`,
  `Np2 = 4`, `q = -1.3`, `hbar = coadjoint_hbar(L, 4.0, 4)`) on
  `CoadjointSplineBasis((0.0, L), 32, 3; hbar)`, `CoadjointMaxwellSplitting(4; max_iterations =
  40)` throws `coadjoint_maxwell_step!: spline Picard iteration failed to converge in 40
  iterations` on the first step at `ωp·dt = 5.16` (`dt = 10 hx`), and leaves the state bit-exact
  unchanged (Julia 1.13.5). Order 2 converges at `ωp·dt = 3.09`, `4.12` and `5.16`, and order 4
  at `3.09` and `4.12`; the Yoshida substeps of order 4 reach `ωp·τ_sub ≈ 8.8`. The limit also
  depends on the plasma density and on the size of the perturbation: on the issue #196 fixture of
  `_k196_state` with the orbital seed `ε = 1e-3` and `Λ` scaled by `1e4`, at `ωp·dt = 1.2` on
  `CoadjointSplineBasis` with order 4, the first step throws `spline Picard iteration failed to
  converge in 20 iterations` with the default `max_iterations = 20` and converges with
  `max_iterations = 30`. Over a run, the step throws at step 5 with `max_iterations = 30`, at step
  16 with `60` and at step 36 with `200` (Float64, Julia 1.13.5). With the seed `1e-10` or `1e-5`
  on the spline basis, and with each of the three seeds on `CoadjointFourierBasis`, 500 steps
  converge with the default.
- **kind:** defect
- **found:** 2026-12-11; a limit of the form decided for the part: a non-converged Picard
  iteration throws `ErrorException` and rolls back

### K223 · With `diamagnetic = true` and `ωp ≠ 0`, the implicit plasma substep of `coadjoint_maxwell_step!` gives an occupied Fourier mode an O(1) phase error when its kinetic phase per substep exceeds `π/2`.

- **location:** `src/coadjoint/maxwell_integrator.jl` `function _maxwell_cayley_argument(`
- **evidence:** the Cayley argument of a kinetic phase `θ = τ_sub (λ_m - λ_min)` is `tan(θ/2)`
  only for `|θ| ≤ π/2` and grows linearly beyond, so the substep reproduces the exact kinetic
  phase only up to `π/2`; `diamagnetic = false` and the explicit split at `ωp = 0` stream exactly
  in every mode. Within one Cayley transform no choice is both exact past a phase of `π` and free
  of resonance bands. (i) The free-streaming case of test 7 of `test/coadjoint/maxwell_integrator.jl`
  (`CoadjointFourierBasis((0, 4π), 32; hbar = 0.7)`, `q = -1.2`, `A1_bar = 0.3`, orbital
  `0.8 cis(k1 x) + 0.6 cis(2 k1 x)` normalised, `CoadjointMaxwellSplitting(2)`, `τ = 3`) errs by
  `0.157` against the exact phases with `Λ = [1e-300]` or `Λ = [1e-12]`, and by `4.6e-16` with
  `Λ = [0]`, so the result jumps as `ωp → 0`. (ii) On `CoadjointFourierBasis((0, 4π), 32; hbar =
  coadjoint_hbar(4π, 4, 4))` (largest `λ_m` 128), with three slices of 2, 3 and 4 orbitals that
  start in single Fourier modes, `q = -1.3` and `ωp ≈ 0.35`, over `T = 1`, order 2 with
  `diamagnetic = true` errs by `3.88`, `3.16`, `2.18`, `1.17`, `8.9e-3` and `2.3e-3` at 8, 16,
  32, 64, 128 and 256 steps, and with `diamagnetic = false` by `5.8e-2`, `1.8e-2`, `1.9e-3`,
  `4.5e-4`, `1.1e-4` and `2.8e-5` (Julia 1.13.5). The docstring of `CoadjointMaxwellSplitting`
  and `docs/src/manual/lowrank.md` state the condition `|Δt| w (λ_max - λ_min) ≤ π/2` at each
  plasma substep, with `λ_m` at that substep's frozen `A1_bar`. Open
  follow-up: a resonance-free hybrid of the exact and the Cayley phase.
- **kind:** defect
- **found:** 2026-12-11; a limit of the form decided for the part: the implicit substep is one
  Cayley transform, and `diamagnetic = true` stays the default (user, 2026-12-11)

### K224 · With `diamagnetic = true`, order 4 of `coadjoint_maxwell_step!` grows on the issue #196 fixture at `ωp·dt = 20`.

- **location:** `src/coadjoint/maxwell_integrator.jl` `function _coadjoint_maxwell_step_impl!(`
- **evidence:** on the fixture of `_k196_state` in `test/coadjoint/maxwell_integrator.jl` (seed
  `1e-10` in the orbital, Float64) with `max_iterations = 60`, the largest non-uniform content
  over 500 steps at `ωp·dt = 20` is `0.53` on `CoadjointFourierBasis` and `1.24` on
  `CoadjointSplineBasis` with order 4, and `8.1e-10` with order 2 on both bases (Julia 1.13.5).
  The tests and the documentation claim boundedness up to `ωp·dt = 3.5`.
- **kind:** found late
- **found:** 2026-12-11

### K225 · The Anderson acceleration of the implicit plasma substep is a local implementation, beside `GeometricSolvers.Anderson`.

- **location:** `src/coadjoint/maxwell_integrator.jl` `function _maxwell_anderson_update!(`
- **evidence:** `_maxwell_anderson_update!` is about 90 lines of Anderson mixing with modified
  Gram–Schmidt on preallocated buffers. The package depends on GeometricSolvers, whose `Anderson`
  serves the particle collision solvers. Whether `GeometricSolvers.Anderson` runs from a
  preallocated cache with 0 B per warm step, as the step requires, is not measured.
- **kind:** not verified
- **found:** 2026-12-11

### K230 · `CoadjointSineBasis` accepts `Bool` values for `hbar` and for the domain endpoints.

- **location:** `src/coadjoint/sine_basis.jl` `hbar_T = convert(T, hbar)`
- **evidence:** the constructor refuses a `Bool` for `K` only. `CoadjointSineBasis((0.0, 1.0), 4;
  hbar = true)` returns a `CoadjointSineBasis{Float64}` with `hbar = 1.0`, and
  `CoadjointSineBasis((false, true), 4; hbar = 0.1)` returns one on the domain `(0.0, 1.0)`. This
  is the class of K189.
- **kind:** found late
- **found:** 2026-12-11; the decided edges of the part name `Bool` for `K` only

### K231 · The phase-space readouts `d(x, v)`, `husimi_distribution` and `wigner_distribution` throw `MethodError` on a `CoadjointSineBasis` distribution.

- **location:** `src/coadjoint/readout.jl` `function husimi_distribution(d::CoadjointOrbitDistribution`
- **evidence:** on `CoadjointOrbitDistribution(CoadjointSineBasis((0.0, 1.0), 4; hbar = 0.1),
  ComplexF64[1 0 0 0]', [1.0])`, `d(0.5, 0.1)` and `wigner_distribution(d, [0.5], [0.1])` throw
  `MethodError: no method matching _wigner_impl(::CoadjointSineBasis{Float64}, …)`, and
  `husimi_distribution(d, [0.5], [0.1])` throws `MethodError: no method matching
  _husimi_impl(::CoadjointSineBasis{Float64}, …)`. The readouts have methods for the Fourier and
  spline bases only.
- **kind:** found late
- **found:** 2026-12-11; the readouts are outside the part

### K232 · The nonzero half of the sine-basis wall negative control evaluates a cosine closure of the test file, so no change to the package can make it fail.

- **location:** `test/coadjoint/sine_basis.jl` `cosine_mode(x) = sqrt(T(2) / L) * cospi((x - a) / L)`
- **evidence:** the testset "CoadjointSineBasis wall negative control" asserts
  `abs(cosine_mode(a)) > 1` and `abs(cosine_mode(b)) > 1` on a function that it defines itself.
  Only its two assertions that the sine expansion of the same grid function vanishes at the walls
  call the package.
- **kind:** missing test
- **found:** 2026-12-11; a limit of the form that the part's decision on the wall density
  prescribes for its negative control

### K234 · `CoadjointMaxwellState` accepts a `CoadjointSineBasis`, and the 1D Vlasov–Maxwell path then throws `MethodError` instead of `ArgumentError`.

- **location:** `src/coadjoint/maxwell_distribution.jl` `function CoadjointMaxwellState(basis::BT, U::AbstractMatrix`
- **evidence:** with `b = CoadjointSineBasis((0.0, 1.0), 4; hbar = 0.1)`, the direct constructor
  `CoadjointMaxwellState(b, ComplexF64[1 0 0 0]', [1.0], [0.0], [1.0], [1:1], zeros(4), zeros(4))`
  returns a `CoadjointMaxwellState{Float64, CoadjointSineBasis{Float64}}`, and
  `CoadjointMaxwellWorkspace(st)` then throws `MethodError: no method matching
  _build_maxwell_workspace_data(::CoadjointSineBasis{Float64}, ::Int64, ::Int64)`. The phase-space
  constructor throws `MethodError: no method matching
  _init_maxwell_field_callable(::CoadjointSineBasis{Float64}, …)`. Both constructors take any
  `AbstractCoadjointBasis`, and the Maxwell workspace, step and invariants have methods for the
  Fourier and spline bases only; `src/coadjoint/maxwell_integrator.jl`
  `function _check_maxwell_workspace(` still compares the basis kinds by `isa
  CoadjointFourierBasis`.
- **kind:** found late
- **found:** #218; the Maxwell files are outside the part

### K241 · The recorded figures of the collision and reduced-basis scripts and pages describe samples of the global random number generator, from which the 1D example distributions do not draw.

- **location:** `scripts/gate.jl` `6.1e-14`
- **evidence:** the 1D examples `NormalDistribution`, `UniformDistribution`, `ShiftedNormalV`,
  `ShiftedUniformDistribution`, `DoubleMaxwellian`, `SumMaxwellian`, `Bump` and `BumpOnTail`
  draw from `Random.MersenneTwister(seed)`, with the constructor keyword `seed`, and the scripts
  pass their `--seed` there. Every figure below was recorded from the sample that
  `Random.seed!(seed)` gave the global generator, so the figures describe the samples of the
  global generator, not the samples that the scripts draw, and each needs a re-run:
  - `scripts/gate.jl` `6.1e-14`: the relative errors `1.5e-3` to `3.1e-3` of the fourth cumulant
    of the quick `pd_lb_fig11.jl` and the residual `6.1e-14` of its first midpoint step;
    `scripts/gate.jl` `over these seeds the default run fits`: over the seeds 1 to 20 the
    exponents `3.34` to `3.50` and `0.21` to `1.19`, the stop at `M = 25` and the 5 to 12 of the
    13 `N`, and at the seed 1 `3.36`, `0.76`, 11 of the 13 and, on `tails8`, `0.071`;
    `scripts/gate.jl` `below the relative errors of the quick run, which`: the quick errors above
    `1.5e-3`; `scripts/gate.jl` `with 60 particles, the step`: the claim that
    `pd_lb_fig7_8.jl --npart 60 --tstep 0.03 --seed 4` stops on a non-positive projection before
    its final time, on which the halt check of the gate
    (`scripts/gate.jl` `halt = start("pd_lb_fig7_8.jl",`,
    `scripts/gate.jl` `println("pd_lb_fig7_8.jl with a run that the projection stops")`) depends,
    and which may not hold on the sample of `MersenneTwister(4)`;
    `scripts/gate.jl` `which one quick run measures at`: the difference
    `2.5e-2` of the quick fit and the difference `0.95` of its control;
    `scripts/gate.jl` `The checks of the quick shifted normal hold at the default seeds`: the seed
    sets of K106 and K107.
  - `scripts/pd_lb_fig3_6.jl` `a run stops (K94), and which runs stop`: the stops over the seeds
    1 to 20 on the `tails8` and the uniform knots, the stop of the seed 1 in the second step on
    the uniform knots, and the seed 2 as the first at which both runs reach the final time.
  - `scripts/pd_lb_fig7_8.jl` `Where the projection throws, the run stops`: the stop at
    `t = 1.4144` on the uniform knots and the run to `t = 5` on the `tails8` knots.
  - `scripts/pd_lb_fig9_10.jl` `2026-12-02, reaches`: the run to `t = 1`.
  - `scripts/pd_lb_fig11.jl` `0.0048 s per step against 0.134 s`: the times per step `0.0048 s`
    and `0.134 s`; `scripts/pd_lb_fig11.jl` `with the relative errors`: the relative errors
    `7.0e-4`, `1.6e-3` and `2.4e-3`.
  - `scripts/pd_lb_solver.jl` `takes 200 particles, the step 1e-2 and the final time 0.1`: the
    stop of the quick `ConservativeLenardBernstein` run on `f_s ≤ 0`, and the times, storage,
    iteration counts and residuals of the run with the defaults.
  - `scripts/pd_lb_fig1_2.jl` `Which points stop depends on the sample, so on`: the stops at
    `M = 25`, `N = 3162` and `N = 17783` and the exponents `3.36` and `0.76`; on `tails8` the
    stops at `M = 24`, `N = 316` and `N = 56234`, the exponents `0.071` and `1.11` and the norms
    `1.1` to `2.3`; the quick exponents `3.35` and `0.38`, and on `tails8` the quick stop at
    `N = 316` and the exponents `3.58` and `1.02`.
  - `CHANGELOG.md` `40 times from`: the decay of the right-hand side of
    `lenard_bernstein.jl --model lb` from `t = 0` to `t = 0.5`; `CHANGELOG.md`
    `hold both drifts at round-off`: the drifts of `clb` and `rclb` at round-off and the drifts
    `0.63` of the momentum and `0.060` of the energy of `lb`, at the default seed 2.
  - `scripts/profile.jl` `first seed from 1 at which the conservative runs stay positive`: the
    seed 2 as the first seed at which the conservative runs stay positive.
  - `docs/src/scripts/collisions.md`
    `Convergence in the basis size and in the particle number`: the stops, the exponents and the
    seed statistics of `pd_lb_fig1_2.jl`; `docs/src/scripts/collisions.md`
    `stays between`: its run on the `tails8` knots;
    `docs/src/scripts/collisions.md` `Relaxation of a shifted normal distribution`: the stops and
    the seed statistics of `pd_lb_fig3_6.jl`; `docs/src/scripts/collisions.md`
    `Relaxation of a bi-Maxwellian`: the stop of `pd_lb_fig7_8.jl` on the uniform knots and its
    run on `tails8`; `docs/src/scripts/collisions.md` `Decay of the fourth cumulant`: the stop of
    `pd_lb_fig11.jl` at the seed 1234 and its relative errors; `docs/src/scripts/collisions.md`
    `0.93 MiB against 31.5 MiB`: the times, the storage and the quick stop of
    `pd_lb_solver.jl`; `docs/src/scripts/collisions.md` `The six commands`,
    `docs/src/scripts/collisions.md` `| Dougherty | 1.986001`, `docs/src/scripts/collisions.md`
    `Each step of the check solves the implicit midpoint rule with the` and
    `docs/src/scripts/collisions.md` `| case | parameters | Dougherty | Jeyakumar |`: the runs of
    the seed 1 and of the seeds 1 to 20 of `lenard_bernstein_metriplectic.jl` (MP-LB), its fitted
    rates, its counts of steps without `SUCCESS`, its quick fits and its seed statistics, and the
    fits of the double Maxwellian and the uniform case.
  - `docs/src/scripts/reduced_basis.md` `34 s, with the bases of`: the bases of `k = 205` particle
    vectors and `kₑ = 570` field vectors of the particles that `BumpOnTail` draws.

  The evidence of these entries rests on the same samples of the global generator: K8 (the
  quadrature of the projected initial sample and the stops that `scripts/velocity_knots.jl`
  measures), K94 (every stop, seed and seed statistic of the figure drivers), K106 (the stops at
  the seeds 4, 9, 11 and 19 on the uniform knots and 9, 10, 12, 17 and 19 on `tails8`, and the
  run of the seed 1), K107 (the differences at the seed 1 and the seeds 2, 6, 9, 14, 16 and 19
  that miss 5 %), K162 (the stall of the seed 1 and the steps of the seeds 4, 14 and 16 that do
  not return `SUCCESS`) and K184 (the norms, exponents and cell widths of the seed 1).
- **kind:** defect
- **found:** 2026-12-12; branch fix/audit-correctness

### K242 · With a zero solver tolerance, a Newton–GMRES substep of the low-rank parity methods can throw `MAXITERS` where the norm of its increment `τ R(y₀)` is orders of magnitude above the norm of its state, because its round-off floor does not grow with that increment.

- **location:** `src/lowrank/parity_midpoint.jl` `function _coupled_schur_solve(`
- **evidence:** with `tol = 0` a substep stops only at its round-off floor: `4 eps(T)` times the
  norm of the background term `f0` of the substep in `LowRankParityMidpoint`
  (`src/lowrank/parity_midpoint.jl` `abs_floor = 4 * eps(T) * bg_K)`,
  `src/lowrank/parity_midpoint.jl` `abs_floor = 4 * eps(T) * bg_L)`,
  `src/lowrank/parity_midpoint.jl` `abs_floor = 4 * eps(T) * bg_S)`), and times the norm of the
  substep state `y₀` in `LowRankParitySplitting` with `stage2_solver = :gmres`
  (`src/lowrank/parity.jl` `f_abstol = tol_T * scale + _parity_roundoff_floor(T, y₀)`). The
  residual that the solve reaches grows with `‖τ R(y₀)‖`. The fixture of
  `test/lowrank/parity_midpoint.jl` (12 × 24 nodes, rank (4, 4), one step of τ = 0.1), with its
  spatial factor `1 + 0.15cos(x/2)` replaced by `exp(8cos(x/2))`, has state norms of 1360 to 1930
  and `‖τ R(y₀)‖` of 1.8e6 to 9.3e6. With `solver_tol = kl_solver_tol = 0`, Float64 (Julia 1.13.5,
  Linux aarch64, at `42e345e`):

  ```
  method     substep  floor     ‖F‖ reached  status
  Midpoint   K        6.05e-13  1.16e-10     MAXITERS after 20
  Midpoint   L        8.58e-13  7.23e-10     MAXITERS after 20
  Midpoint   S        6.20e-13  9.99e-10     MAXITERS after 20
  Splitting  K        1.21e-12  8.98e-15     SUCCESS after 3
  Splitting  L        1.71e-12  6.63e-8      MAXITERS after 10
  Splitting  S        1.24e-12  1.47e-23     SUCCESS after 3
  ```

  The step itself throws at the first such substep: `LowRankParityMidpoint` with `solver_tol = 0`
  at the S-substep with `‖F‖ = 2.49e-9`, with `kl_solver_tol = 0` at the K-substep with
  `1.16e-10`, and `LowRankParitySplitting` with `:gmres` and `solver_tol = 0` at the L-substep
  with `6.63e-8`; in Float32 at `1.10`, `0.169` and, at the K-substep, `7.81e-3`. The default
  tolerances pass, and so does `LowRankParityMidpoint` with `solver_tol = kl_solver_tol = 4eps(T)`
  in both types, whose stop `tol * max(scale, ‖r₀‖)` grows with the increment. A floor relative to
  the state alone, `4 eps(T) * 1390 ≈ 3e-13` for the S-substep, lies below the reached residual
  too. With `1 + 0.15cos(x/2)` and `exp(3cos(x/2))`, where `‖τ R(y₀)‖` is at most the state norm,
  `tol = 0` reaches the floor on both methods in both types. `LowRankParitySplitting` with
  `:fixedpoint` and `solver_tol = 0` stops on `exp(8cos(x/2))` too, at its iteration limit of 10
  (`‖r‖/‖y − y₀‖ = 3.9e-14` in Float64, `4.1e-5` in Float32).
- **kind:** defect
- **found:** PR #219, review finding 1

### K243 · Each `@showprogress 5 for` loop of `src/` calls the deprecated `Progress(n, dt, desc)` of ProgressMeter, which logs a deprecation warning under `--depwarn=yes`.

- **location:** `src/methods/geometric_integrator.jl` `@showprogress 5 for n in 1:(length(times) - 1)`
- **evidence:** ProgressMeter 1.13.0 expands `@showprogress 5 for …` to the positional
  `Progress(n, 5, …)`, which its `src/deprecated.jl:1` deprecates in favour of
  `Progress(n; dt = dt, …)`. Under `julia --depwarn=yes`, as `Pkg.test()` runs, `run!` logs
  "`Progress(n::Integer, dt::Real, desc::AbstractString = "Progress: ", …)` is deprecated", and a
  `@test_logs` around any `run!` records it: each new test logger records the warning again, also
  after an earlier call of the same loop. The same
  loop is in `src/gridbased/parity.jl` `function _run_h5_trajectory!(` (shared by the four parity
  `run!` methods). Whether ProgressMeter
  1.5, the floor of `Project.toml`, accepts the keyword form `@showprogress dt = 5 for …` is not
  checked.
- **kind:** defect
- **found:** 2026-12-12

### K245 · `compute_coefficients` and `compute_coefficients_rclb` form the uncentered determinant `Δ = n * neps - nu^2`, so constant non-zero velocities can leave `O(eps(T))` cancellation noise and return finite coefficients instead of throwing `ArgumentError`.

- **location:** `src/models/lenard_bernstein_conservative.jl` `Δ = n * neps - nu^2`
- **evidence:** With 7 particles of weight `1/7` at constant velocity `v = fill(T(0.3), 7)` on a
  cubic `Free()` basis over `[-2, 2]` with `project_function(x -> one(T) + T(0.1) * x, sdist)`,
  the exact velocity spread is zero, yet `Δ = n * neps - nu^2`
  (`src/models/lenard_bernstein_conservative.jl` `Δ = n * neps - nu^2`) and the rescaled system
  (`src/models/rescaled_lenard_bernstein_conservative.jl` `A1 = (n * neps - nu^2) / den`) leave
  round-off noise and pass the `!isfinite` singularity guard: `compute_coefficients` returns
  `(-0.0625, -0.125)` in `Float64` and `(-0.083333336f0, -0.083333336f0)` in `Float32`, and
  `compute_coefficients_rclb` returns `(-8.0, 0.5)` in `Float64` and `(-12.0f0, 1.0f0)` in
  `Float32`.
- **kind:** defect
- **found:** 2026-12-13

### K246 · `compute_moments` squares unscaled velocities `vα` and centred velocities `cα`, so normal extreme velocities whose squares underflow or overflow throw `DomainError` in `_check_velocity_spread` even under the scale-invariant `JeyakumarBracket`.

- **location:** `src/models/lenard_bernstein_metriplectic.jl` `function compute_moments(v::AbstractMatrix{ST}`
- **evidence:** Both the 1D (`src/models/lenard_bernstein_metriplectic.jl`
  `function compute_moments(v::AbstractVector{ST}`) and multi-dimensional
  (`src/models/lenard_bernstein_metriplectic.jl` `function compute_moments(v::AbstractMatrix{ST}`)
  moment routines accumulate `vα * vα` and `cα * cα` without power-of-two scaling. On a 2D
  32-particle `Float32` fixture scaled by `1f-25`, `vα^2` underflows to `0.0f0` and
  `metriplectic_rhs!` throws `DomainError` in `_check_velocity_spread`; scaled by `1f-22`,
  `cα^2 ~ 1f-44` is subnormal in `Float32` (though for `DoughertyBracket` the exact `BigFloat`
  output rounded to `Float32` is itself `O(1f-43)` subnormal with relative momentum drift
  `0.0192`). At the upper end (`1e200` in `Float64`), `test/models/lenard_bernstein_metriplectic.jl`
  explicitly pins the 1D base `DomainError` on finite overflow.
- **kind:** found late
- **found:** 2026-12-13; matches the 1D base finite-overflow contract

### K247 · `bracket_rhs!` divides `dS / wα` without guarding non-positive particle weights, so a zero weight produces `±Inf` or `NaN` silently.

- **location:** `src/models/lenard_bernstein_metriplectic.jl` `v̇[α] = -θ * (dS[α] / wα)`
- **evidence:** Calling `metriplectic_rhs!` on an 8-particle `Float64` 1D fixture with
  `pdist.particles.w[1, 1] = 0.0`, `v = collect(range(-1.0, 1.0; length = 8))`, and
  `dS = ones(8)` returns `v̇[1] = -Inf` without throwing. The same unguarded division `dS / wα`
  appears in the 1D and multi-dimensional `DoughertyBracket` and `JeyakumarBracket` methods of
  `bracket_rhs!`, whose documented domain assumes positive finite weights.
- **kind:** found late
- **found:** 2026-12-13; pre-existing in 1D and carried to multi-dimensional `bracket_rhs!`

### K248 · `setup_1d1v` and `setup_1d2v` in `test/integration/collision_operators.jl` draw typed seeded random numbers `rand(rng, T, …)` instead of untyped `Float64` draws rounded to `T`.

- **location:** `test/integration/collision_operators.jl` `pdist.particles.v[1, :] .= (T(4) .* rand(rng, T, N)) .- T(2)`
- **evidence:** Both `setup_1d1v` (`test/integration/collision_operators.jl`
  `pdist.particles.v[1, :] .= (T(4) .* rand(rng, T, N)) .- T(2)`) and `setup_1d2v`
  (`test/integration/collision_operators.jl`
  `pdist.particles.v .= (T(4) .* rand(rng, T, 2, npart)) .- T(2)`) pass `T` directly to `rand`,
  which consumes a different stream for `Float32` than for `Float64`. Both fixtures currently run
  only in `Float64` against the pinned reference files in `test/data/`, and changing the draw
  requires regenerating those references.
- **kind:** defect
- **found:** 2026-12-13

### K251 · The spread guard of `MetriplecticLenardBernstein` keeps the threshold `θ ≤ eps(T) ε` of the uncentred form, so it throws its `DomainError` on a centred temperature `θ` that the two-pass moments compute accurately at a large drift velocity.

- **location:** `src/models/lenard_bernstein_metriplectic.jl` `function _check_velocity_spread(θ, ε)`
- **evidence:** 12 particles of equal weight at `u ± δ`, whose centred temperature is exactly
  `δ²`, under `JeyakumarBracket`; `compute_moments` and `metriplectic_rhs!` in `Float64`:

  ```text
  u = 100.0, δ = 1.0e-6: θ = 9.999999949504854e-13, rel. error = 5.049514557755546e-9, eps*ε = 2.2204460492503135e-12, throws: true
  u = 100.0, δ = 2.0e-6: θ = 3.999999979801942e-12, rel. error = 5.049514557755546e-9, eps*ε = 2.220446049250314e-12, throws: false
  u = 1.0, δ = 1.0e-8: θ = 9.999999989472884e-17, rel. error = 1.0527117052283492e-9, eps*ε = 2.2204460492503126e-16, throws: true
  ```

  The threshold `eps(T) ε` with `ε ≈ u²` bounds the cancellation error of the uncentred
  `ε − u²`. The centred `θ` has no such cancellation, so at `u = 100, δ = 1e-6` the guard rejects
  a `θ` that is correct to `5e-9`, and its message ("the velocities have no spread that the
  precision resolves") is false there. A correct threshold must come from the error of the
  centred `θ`, not from `eps(T) ε`.
- **kind:** defect
- **found:** #236 (review 6322795643, finding 3); the threshold stays in #236 by decision

### K252 · `scripts/lenard_bernstein.jl --quick --case shifted-normal --method dougherty --seed 1` stops at step 15 with the `ErrorException` of a midpoint solve that ends `MAXITERS`, a round-off-sensitive solve.

- **location:** `src/methods/method.jl` `const _MLB_DEFAULT_METHOD = GeometricSolvers.Fallback(`
- **evidence:** With `CollisionIntegrator`, Julia 1.13.5, the run prints the rate check `λ =
  1.991068` (relative difference `4.466e-3`), then stops with "the collision midpoint iteration
  did not converge in 1474 evaluations (MAXITERS): the last residual is 0.000724635912239103,
  above abstol = 5.719755437044565e-14", "the operator stops at t = 0.012, after 14 steps", and
  exits 1. The quick default seed of the case is 2, where the run completes (K107). The stop
  appeared on #236 with the Picard step that the package had before `CollisionIntegrator`: there
  the run stopped with "the Picard solve of the metriplectic Lenard–Bernstein step did
  not converge (MAXITERS): residual = 1.2591811688541521e-5, iterations = 998"; the same command
  on `main` (`127567fa`) completed, and its rate check gave the same fitted rate on both trees
  (`λ = 1.991068`). The Dougherty field of the two trees agreed at the initial state and at the
  last stored state, step 14, to `3.6e-15` and `1.6e-14` of its largest entry. From the stored
  state of step 14, that Picard step gave:

  ```text
                      main      #236
  default fallback    SUCCESS   MAXITERS, residual 1.26e-5 (8 eps and 64 eps ‖v⁰‖)
  Anderson(4), 999    SUCCESS   SUCCESS
  Anderson(4), 499    —         MAXITERS, residual 1.25e-5
  ```

  The first member of the fallback, `Anderson(4)`, got 499 of the 998 iterations; on #236 it
  needed more from this state, and the damped second member ended at `1.26e-5`. A field that
  differs by round-off moves the step across the iteration budget of the first member, so the
  stop is a round-off-sensitive solve, not a changed field. `--method jeyakumar` completed on both
  trees. Julia 1.13.5, GeometricSolvers 0.1.9.
- **kind:** defect
- **found:** #236, in the check that the migrated scripts run

### K254 · `discrete_gradient_step!` validates `isfinite(abstol) && abstol > 0` before converting `abstol` to the velocity element type `T`, so a value that overflows in `Float32` passes the guard and accepts the first iterate.

- **location:** `src/methods/discrete_gradient.jl` `isfinite(abstol) && abstol > 0 ||`
- **evidence:** `discrete_gradient_step!` converts `Δt` to `T` before its finiteness and
  positivity check, but checks `abstol` in its input type (`src/methods/discrete_gradient.jl`
  `isfinite(abstol) && abstol > 0 ||`) before `_collision_options(T, abstol, ...)` converts it to
  `T(abstol)`. On a `Float32` `PairwiseLandau` model, `abstol = 1e300` overflows to
  `f_abstol = Inf32` and returns `(iterations = 1, …)` whatever the residual, at `γ = -3` and
  at `γ = 0`. `abstol = 1e-50` also passes the guard and underflows to `f_abstol = 0.0f0`: the
  step then returns only on a residual of exactly zero (5 iterations at `γ = -3`,
  `Δt = 0.001`, `AVFGradient(3)`), and otherwise throws "did not converge in 110 evaluations
  (MAXITERS)" (`γ = 0`) instead of the guard's `ArgumentError`.
- **kind:** found late
- **found:** 2026-12-14

### K255 · `compute_L!` constructs quadrature points `SVector(X[1][a1], X[2][a2])` without converting node coordinates to the element type of `sdist`, so cross-precision `collisional_vectorfield!` calls fail in `evaluate!`.

- **location:** `src/models/landau.jl` `p = SVector(X[1][a1], X[2][a2])`
- **evidence:** Unlike `compute_J!`, which converts each quadrature node via
  `PT = typeof(eps(zero(T)))`, `compute_L!` (`src/models/landau.jl`
  `p = SVector(X[1][a1], X[2][a2])`) passes the `Float64` quadrature nodes directly to
  `evaluate!(cache.values, fs.basis, fs.coefficients, p)`. Calling
  `collisional_vectorfield!(y32, v32, l64)` with `Float32` arrays on a `Float64` `Landau` model
  throws `ArgumentError: evaluate! needs buffers that hold the point type Float64, got buffers of
  Float32`.
- **kind:** found late
- **found:** 2026-12-14

### K256 · `kernel` forms unscaled `n2 = u1 * u1 + u2 * u2` and `nd^e`, and `apply_G!` divides `w[1, β] / wγ` without overflow guarding, producing `NaN`, `Inf`, or `0` at extreme finite scales and weight ratios.

- **location:** `src/models/landau.jl` `n2 = u1 * u1 + u2 * u2`
- **evidence:** In the Coulomb branch of `kernel` (`src/models/landau.jl`
  `n2 = u1 * u1 + u2 * u2`), squaring `u` overflows or underflows at extreme finite scales
  (`|u| = 1f-15`, `1f20`, `1f30` in `Float32`, or `1e160` in `Float64`), returning `0`, `Inf`, or
  `NaN`; the general branch (`src/models/landau.jl` `p = nd^e`) can similarly overflow or
  underflow `nd^e` at extreme finite radii. In `apply_G!` (`src/models/landau_pairwise.jl`
  `acc += U * (w[1, β] / wγ * xγ - SVector(x[1, β], x[2, β]))`), dividing `w[1, β] / wγ`
  without overflow guarding overflows and yields `NaN` on extreme positive finite weight ratios
  such as `floatmin(T)` against `floatmax(T) / 2`.
- **kind:** found late
- **found:** 2026-12-14

### K257 · The `Landau` constructor does not constrain its particle distribution to two velocity dimensions, so a 1V `ParticleDistribution` constructs and fails only later inside `collisional_vectorfield!`.

- **location:** `src/models/landau.jl` `function Landau(dist::ParticleDistribution{<:Any, XD, VD}, ent::Entropy;`
- **evidence:** `Landau` (`src/models/landau.jl`
  `function Landau(dist::ParticleDistribution{<:Any, XD, VD}, ent::Entropy;`) accepts any
  velocity dimension `VD` on `dist` instead of requiring `ParticleDistribution{<:Any, <:Any, 2}`
  as `PairwiseLandauCache` does, so `Landau(pd1, ent2)` with a 1V `ParticleDistribution` and a 2V
  `CollisionEntropy` succeeds at construction and throws `DimensionMismatch` only later when
  `collisional_vectorfield!` runs.
- **kind:** found late
- **found:** 2026-12-14

### K262 · `_spline_mlb_moments!` squares unscaled quadrature coordinates `pa` and `ca`, so extreme velocity domain scales overflow `ε_μ` and `θ_μ` to `Inf` and throw `DomainError`.

- **location:** `src/splinebased/metriplectic_lenard_bernstein.jl` `v2 += pa[c] * pa[c]`
- **evidence:** `_spline_mlb_moments!` (`src/splinebased/metriplectic_lenard_bernstein.jl`
  `function _spline_mlb_moments!(`) rescales the mobility weights `s` via `ldexp` before summing
  `n_μ`, but accumulates `v2 += pa[c] * pa[c]` and `c2 += ca[c] * ca[c]` without rescaling the
  velocity coordinates. On a 1D clamped quadratic mesh of 4 cells over `Float32(-1e20) .. Float32(1e20)`
  or `-1e160 .. 1e160` (`Float64`) with constant unit coefficients, `apply_bracket!` throws
  `DomainError with Inf: spline MetriplecticLenardBernstein: mobility-weighted spread θ_μ is not
  resolved above eps * ε_μ`.
- **kind:** found late
- **found:** 2026-12-14

### K263 · Pure B-spline 2D `Landau` discrete-gradient Newton stepping with `AVFGradient(5)` fails with `MAXITERS` at `Δt = 0.1` (`γ = 0`) when the trial step crosses `f_h ≤ 0` in the tail.

- **location:** `src/splinebased/metriplectic_landau.jl` `function _apply_dg_rhs!(`
- **evidence:** On a 2D clamped quadratic mesh over `[-5, 5]^2` with Greville-interpolated
  `f(vx, vy) = exp(-0.5 * (vx^2 + vy^2)) + 0.3 * exp(-((vx - 1.2)^2 + vy^2)) + 0.02`,
  `Landau(sd, CollisionEntropy(sd); ν = 1.0, γ = 0, formulation = :sparsified)`, and
  `CollisionIntegrator(lan, 0.1)` (default `DiscreteGradientScheme(AVFGradient(5))`), the initial
  explicit Euler estimate `f_0 + 0.1 * ḟ_0` drops from `min(f_0) = 0.02` to `-2.01`
  (`max(|ḟ_0|) = 28.96`), crossing the `log|f_h|` singularity at `f_h = 0` in the tail. Both
  `16 × 16` (`M = 324`, preconditioned `GMRES`) and `8 × 8` (`M = 100`, dense `LUFactorization`)
  fail to converge at `Δt = 0.1` (`MAXITERS` after `191` evaluations with residual `0.862` at
  `M = 324`, and after `195` evaluations with residual `2.22e5` at `M = 100`, above
  `abstol = 2.27e-13`). Reducing the step to `Δt = 0.01` converges cleanly on both meshes
  (`10` evaluations to residual `4.35e-14` at `M = 324`, and `7` evaluations to residual
  `1.54e-13` at `M = 100`).
- **kind:** found late
- **found:** 2026-12-15

### K264 · `density` for `SkewedBimodal` and `DoubleMaxwellian2D` loses accuracy or underflows to zero on `nextfloat(zero(T))` variances when the true tail density is normal-scale.

- **location:** `src/examples/skewed_bimodal.jl` `function density(params::SkewedBimodal{K, P}, v::Real)`
- **evidence:** Both `density` methods (`src/examples/skewed_bimodal.jl`
  `function density(params::SkewedBimodal{K, P}, v::Real)` and `src/examples/double_maxwellian_2d.jl`
  `function density(params::DoubleMaxwellian2D, v)`) evaluate `exp(-(z * z) / T(2))` or
  `exp(-(u1 * u1 + u2 * u2) / T(2))` in plain float arithmetic before dividing by `σk` or
  `σ1 * σ2`. On `SkewedBimodal((1.0f0,), (0.0f0,), (nextfloat(0.0f0),))` at
  `14.3f0 * sqrt(nextfloat(0.0f0))`, `VlasovMethods.density` returns `4.4801923f-23` against the
  `BigFloat` value `4.1996055f-23` (6.7% error), and in `Float64` on
  `SkewedBimodal((1.0,), (0.0,), (nextfloat(0.0),))` at `38.6 * sqrt(nextfloat(0.0))` it returns
  `8.867524443018137e-163` against `5.1679060416272646e-163` (71.6% error) because `exp` becomes a
  nonzero subnormal before rescaling. On `DoubleMaxwellian2D` with both component variances equal to
  `(nextfloat(zero(T)), nextfloat(zero(T)))` and zero means, `VlasovMethods.density` returns `0.0f0`
  at `(14.3f0 * sqrt(nextfloat(0.0f0)), 0.0f0)` against `0.447562f0` in `BigFloat`, and `0.0` at
  `(38.6 * sqrt(nextfloat(0.0)), 0.0)` against `0.09275393569476369` because `exp` underflows to
  zero before dividing by `σ1` and `σ2`.
- **kind:** found late
- **found:** 2026-12-15

### K265 · `ShiftedNormalV` leaves its `shift` parameter unconstrained, so non-`Real` shifts construct instead of throwing at entry.

- **location:** `src/examples/shiftednormalv.jl` `function ShiftedNormalV(domain::DT = (-5.0, 5.0), shift::ST = 2.0;`
- **evidence:** The inner constructor (`src/examples/shiftednormalv.jl`
  `function ShiftedNormalV(domain::DT = (-5.0, 5.0), shift::ST = 2.0;`) places no `ST <: Real`
  or finiteness constraint on `shift`. `ShiftedNormalV((-5.0, 5.0), (1.0f0,))` constructs
  `ShiftedNormalV{Tuple{Float64, Float64}, Tuple{Float32}}` without error, so scalar consumers
  such as `VlasovMethods.density` must reject non-`Real` `shift` values at call time
  (`ArgumentError: density for ShiftedNormalV requires a Real shift, got Tuple{Float32}`).
- **kind:** defect
- **found:** 2026-12-14

### K266 · Upstream `Makie.Axis` and `Makie.Colorbar` throw on finite limits whose span overflows `Float64` or whose color range reaches `≳ 1e307`.

- **location:** `Makie` v0.24.17, `src/makielayout/blocks/axis.jl:737` and `src/tick_format.jl:69`; `PlotUtils` v1.5.1, `src/ticks.jl:194`
- **evidence:** Reproduced identically on raw `CairoMakie` v0.15.17 (`Makie` v0.24.17, `PlotUtils`
  v1.5.1) without `VlasovMethods` wrappers:
  (a) `Makie.Axis` forms `HyperRectangle` `widths = hi - lo`, so any finite interval with
  `hi - lo > floatmax(Float64)` (such as `Axis(fig[1, 1]; limits = (-1e308, 1e308, 0.0, 1.0))`
  with `lines!(ax, [-1e308, 1e308], [0.0, 1.0])`) overflows the upper bound to `Inf` and throws
  `ErrorException: Invalid x-limits (-1.0e308, Inf) for scale identity which is defined on the
  interval -Inf .. Inf (open)` in `validate_limits_for_scales` (`Makie` v0.24.17,
  `src/makielayout/blocks/axis.jl:737`).
  (b) `Makie.Colorbar` logs `Warning: No strict ticks found` (`PlotUtils` v1.5.1,
  `src/ticks.jl:194`) and throws `ArgumentError: No value arguments present` in `_split_scientific`
  (`Makie` v0.24.17, `src/tick_format.jl:69`) when `colorrange` reaches `≳ 1e307` (reproduced with
  `heatmap!(ax, [-1.0, 1.0], [-1.0, 1.0], ...; colorrange = (0.0, floatmax(Float64)))` and
  `colorrange = (-1e308, 1e308)` followed by `Colorbar(fig[1, 2], hm)` and `save`).
  `ext/collision_plotting.jl` (`function _safe_padded_limits(` and
  `function _add_2d_legend_and_colorbar!(`) preserves finite spans when `hi - lo` is finite and
  leaves valid caller inputs unclipped in code.
- **kind:** upstream
- **found:** 2026-12-15

### K258 · The seeded test fixtures `poisson_field` and `orthogonal` draw typed random numbers, so each `Float32` fixture is another sample than the `Float64` fixture, not its rounding.

- **location:** `test/helpers/poisson_field.jl` `q = T(0.2) .+ T(0.6) .* rand(T, n)`
- **evidence:** `poisson_field(T)` calls `Random.seed!(1234)` and then `rand(T, n)`, and
  `orthogonal(T, n, k; seed)` calls `Random.seed!(seed)` and then `randn(T, n, k)`, in two copies:
  `test/particles/electric_field.jl` `return Matrix(qr(randn(T, n, k)).Q)` and
  `test/particles/time_marching.jl` `return Matrix(qr(randn(T, n, k)).Q)`. A typed draw takes
  another stream than the untyped draw, so the `Float32` and the `Float64` testsets of
  `test/electric_field.jl`, `test/particles/electric_field.jl`, `test/particles/time_marching.jl`
  and `test/quality/jet.jl` run on different samples, and a difference between the two precisions
  mixes sampling noise with rounding. The fix draws untyped and rounds on assignment, as the
  testset "stored midpoint potential" does: `T.(randn(Xoshiro(6), 16, 100))`. A script that calls
  both fixtures as shipped and compares each `Float32` result with the rounded `Float64` result
  prints:

  ```
  (fixture = "poisson_field", n = 20, max_abs_diff = 0.5713403869962024, rounded_equal = false)
  (fixture = "poisson_field", n = 40, max_abs_diff = 0.5713403869962024, rounded_equal = false)
  (fixture = "poisson_field", n = 1000, max_abs_diff = 0.5882805793908317, rounded_equal = false)
  (fixture = "orthogonal", n = 20, k = 4, max_abs_diff = 0.6145802285122164, rounded_equal = false)
  (fixture = "orthogonal", n = 1000, k = 8, max_abs_diff = 0.1765164147375881, rounded_equal = false)
  ```

  The same typed draws are in `test/quality/jet.jl` `Ψₓ = Matrix(qr(randn(T, 200, 20)).Q)` and
  `Ψ = Matrix(qr(randn(T, 200, 20)).Q)`, and in the older testsets of
  `test/splinebased/vlasov_poisson_1d1v.jl`: the line
  `a, b, c = (randn(rng, T, 16, 100) for _ in 1:3)` of two testsets, `Ψ = randn(Xoshiro(s), T, 16, nv)`, `randn(Xoshiro(9), T, 16, nv)`,
  `randn(Xoshiro(4), T, 16, 100)`, `randn(Xoshiro(5), T, 16, 100)`,
  `randn(Xoshiro(14), T, size(A)...)` and `randn(Xoshiro(15), T, size(A)...)`.
- **kind:** defect
- **found:** #239

### K260 · The convenience constructor `SplineDistribution(xdim, vdim, nknots, s_order, domain, …)` throws an `InexactError` for a `Rational` `domain` with `length_big_cell = 0`.

- **location:** `src/distributions/spline_distribution.jl` `q = SplineQuadrature(axis)`
- **evidence:** `SplineDistribution(1, 1, 9, 4, (-5 // 1, 5 // 1))`, and the same call with
  `vdim = 2`, throw "InexactError: Rational(0.0469100770306680…)". The `UniformMesh` of a
  `Rational` `domain` is `Rational{Int64}`, and `SplineQuadrature` of SimpleSplines 0.6.6
  (`src/quadrature.jl:215`) asks `gauss_legendre_nodes` of QuadratureRules 0.2.3 for its nodes in
  `Rational{Int64}`. With `length_big_cell = 1 // 1` both calls return `Float64` coefficients.
  The constructor with `zeros(Float64, …)` coefficients throws the same error, so the
  floating-point type of the coefficients does not cause it. Julia 1.13.5.
- **kind:** defect
- **found:** PR #242, review

### K261 · `test/lowrank/spline_parity.jl` is in the group `core` and runs for more than 60 s cold.

- **location:** `test/runtests.jl` `"Low-Rank Parity Splitting on Splines" => "lowrank/spline_parity.jl"`
- **evidence:** `julia --startup-file=no run-tests.jl <tree> test/lowrank/spline_parity.jl`, each
  tree alone and cold on one runner, Julia 1.13.5, `check_bounds` 0:

  | tree | tests | testset time | in all | load average before |
  |:--|:--|:--|:--|:--|
  | `2930dab2` | 715 of 715 pass | 1m44.0s | 124 s | 9.36 7.48 7.04 |
  | `d26881d1` (the field workspaces) | 727 of 727 pass | 2m42.1s | 168 s | 6.07 6.67 6.77 |

  The rule for a `core` file is 60 s on this machine, cold, compilation included. The field
  workspaces add 44 s. Their reference path overrides every field function whose body they
  change, and `with_reference_path` adds and deletes those methods around each compared step,
  so the steps probably compile again. A move to `slow` drops the file from
  `run-tests.jl affected`; the other routes are a group of its own in `test/ci-groups.toml`, or a
  reference helper that compiles less. Where the file belongs is the user's decision.
- **kind:** defect
- **found:** 2026-12-14, a limit of the form that the plan decided: the reference path covers
  every field function whose body the field workspaces change, and `test/lowrank/spline_parity.jl`
  stays in `core`

### K267 · One field object keeps the step buffers of every rank and shape it has seen until it is dropped.

- **location:** `src/lowrank/integrator.jl` `_buffer!(w, :rk4_k1, m, n)`
- **evidence:** the low-rank steps take their RK4 stages and intermediates from the store of the
  field object, one set of arrays per key and shape, and the store releases none. On one
  `LowRankFields1D1V` of a 48 × 64 grid, after one `BUG()` step each at rank 4, 8 and 16,
  `Base.summarysize(field.buffers)` is 33 816, 104 424 and 242 936 bytes (Julia 1.13.5). A run
  over many ranks on one field, such as a rank-convergence study or a long adaptive run, holds the
  buffers of all of them; a new field per rank releases them.
- **kind:** defect
- **found:** PR #248, a limit of the form that the plan decided: the edge "A rank change: the
  store gives buffers of the new size" of the step buffers, and the edge of the field workspaces
  that the workspace serves every rank it has seen without allocating

### K268 · No test fails when the S-rates of `LowRankParitySplitting` leave the padding of `Xs` unwritten.

- **location:** `src/lowrank/parity.jl` `Xs[:, (r⁻ + na + 1):end] .= zero(T)`
- **evidence:** `_parity_sstep_rates` pads the stacked x factor `Xs` with zero columns from
  `r⁻ + na + 1` to `r⁻ + max(na, nb)`, with `na` the columns of `Xa` and `nb` those of `V̂`. The
  padding is empty unless `nb > na`, and no test reaches a call with `nb > na`. The mutant that
  drops this one zero fill, with every other fill kept, passes `test/lowrank/parity.jl` (1449 of
  1449) and `test/lowrank/spline_parity.jl` (857 of 857), Julia 1.13.5, `--check-bounds=auto`. A
  probe on a grid state of 24 × 32 at the ranks (4, 3) gives `na = 17` and `nb = 8`.
  `check_parity_blocks` starts `:sstep_X` as NaN, so a parity state whose S-step has `nb > na`
  would make the mutant fail there; neither test file has such a fixture.
- **kind:** missing test
- **found:** PR #248, review

### K269 · The bounded L-field and the potential-only K-field of `LowRankFields1D1V` give non-finite entries where the range-restricted loops of `d1b0f8ee` are finite, for finite factors whose products overflow.

- **location:** `src/lowrank/fields.jl` `function _bounded_lfield!(`
- **evidence:** the bounded L-field multiplies the zero end rows of its copy `L̄` with the Gram
  matrix `Nϕ`, and a zero times an overflowed entry is `NaN`; the loops of `d1b0f8ee` read no end
  row. The potential-only K-field forms `ϕ̃[i] * M0[a, b]` before it multiplies by `K`, where the
  code of `d1b0f8ee` multiplies `K` by `ϕ̃` first. Compared with `reference_lfield!` and
  `reference_kfield_potential!` of `test/helpers/reference_lowrank_path.jl`, in `Float64` and
  `Float32`, Julia 1.13.5:
  - nx = 5, nv = 3, r = 3, `X`, `L` of `factors(T, 5, 3, 3, 1)` in `test/lowrank/fields.jl`,
    `X[1, 1] = floatmax(T)`, ϕ from `Xoshiro(101)`: the bounded L-field is `NaN` at (2, 3), where
    the reference is `0.0`;
  - 16 × 24, r = 3, `K`, `V` of `factors(T, 16, 24, 3, 1)` in `test/lowrank/fields.jl`, ϕ from
    `Xoshiro(101)`, the factors `K / s`, `s V` and `s ϕ`, with s = 3e140 (`Float64`) and 3e13
    (`Float32`): the potential-only K-field has 48 of 48 entries non-finite, the reference none,
    with the largest entry of the reference 1.7e282 and 1.7e28.

  Both inputs lie outside the decided domain of the fields: inputs whose products stay finite,
  and factors scaled by up to 3e±8.
- **kind:** found late
- **found:** 2026-12-15, a limit of the form that the plan decided: the bounded fields run on the
  periodic helpers over copies with zero end rows, and each potential-only twin shares the body of
  its field

### K270 · The alias preflight of `compute_dS!` and of the `collisional_vectorfield!` of `MetriplecticLenardBernstein` misses buffers that the call writes, so an aliased argument passes the checks and is overwritten.

- **location:** `src/models/lenard_bernstein_metriplectic.jl` `function _check_dS_workspace(x, name, dS, v, J)`
- **evidence:** three cases pass the checks:
  - `compute_dS!`, 1D and 2D: `_check_dS_workspace` checks each workspace (`buf`, `vals[k]`,
    `ders[k]`) against `dS`, `v` and `J`, but no workspace and not `dS` against the particle
    weights `pdist.particles.w`. A workspace that views the weights overwrites the weight of a
    later particle during the loop, so the call returns a wrong gradient and leaves the particle
    distribution changed.
  - `collisional_vectorfield!`, 1D and 2D: a velocity input `v` that views `cache.rhs` passes.
    The projection into `cache.rhs` clears it before it reads `v`
    (`src/projections/distribution.jl` `function _projection!(rhs::AbstractVector, buf::AbstractVector,`
    and `src/projections/distribution.jl` `function _projection!(rhs::AbstractArray, bufs::Tuple, work, velocities::AbstractMatrix,`),
    so the velocities are overwritten, and on a spline domain that excludes zero they give a
    particle-escape `DomainError`.
  - `collisional_vectorfield!`, 1D and 2D: the output check compares `v̇` with `cache.dS` only
    (`src/models/lenard_bernstein_metriplectic.jl` `@noinline function _throw_vf_cache_alias()`).
    An output `v̇` that views `cache.rhs` is cleared by the projection before a `DomainError` of
    out-of-domain velocities, where a separate output stays unchanged.
- **kind:** defect
- **found:** #236, CodeRabbit review threads 4949750573 and 4949750594

### K271 · Near equilibrium, a run with the `GonzalezGradient`, the default gradient of `DiscreteGradientScheme`, stops with `MAXITERS`, because the residual floor of a step grows above `abstol` as the displacement falls.

- **location:** `src/methods/discrete_gradient.jl` `c_scaled = ((entropy_value(v1, model) - entropy_value(v0, model) - Δv∇S) / n2_scaled) /`
- **evidence:** the correction `(S(v¹) − S(v⁰) − Δv·∇S)/|Δv|²` of the Gonzalez gradient divides
  the rounding of two entropies, of order `eps(T)·|S|`, by `|Δv|`, so the floor that the residual
  reaches grows as `|Δv|` shrinks towards equilibrium. The `# Tolerance` section of the docstring
  of `discrete_gradient_step!` states the floor and its growth. This gradient is the
  default of `DiscreteGradientScheme()`, of the `PairwiseLandau` integrator, and of
  `discrete_gradient_step!` on the particle models; the pure B-spline models default to
  `AVFGradient(5)`. The 1D fixture
  `mlb_dg_fixture_1d` of `test/methods/discrete_gradient.jl` with `DoughertyBracket`,
  `Δt = 2e-3`, `abstol = 1e-12` and
  `CollisionIntegrator(...; scheme = DiscreteGradientScheme(GonzalezGradient()))`: step 795
  throws "did not converge in 186 evaluations (MAXITERS): the last residual is 4.48e-11". At the
  last accepted step, `max|Δv| = 9.4e-8` and `eps·|S|/max|Δv| = 3.0e-9`. With `AVFGradient(5)`,
  which evaluates no entropy, the same run completes 1500 steps.
- **kind:** defect
- **found:** #244, post-merge review 6377736478, finding 2

### K272 · The default `abstol = 1024 * eps(T)` of `CollisionIntegrator` is absolute and does not scale with the state, so in `Float32` at small velocities the unsolved first guess meets it.

- **location:** `src/methods/collision_integrator.jl` `raw_abstol = abstol === nothing ? 1024 * eps(T) : abstol`
- **evidence:** the default does not depend on the scale of the state, nor on the norm of the
  solve (L2 over all particles for `MetriplecticLenardBernstein` with `MidpointScheme`, the max
  norm otherwise). `MetriplecticLenardBernstein` 1D, `Float32`, 1000 particles,
  `|v| ≈ 0.01`, `extrapolate = false`: `iterations = 1`, residual `1.04e-4`,
  `abstol = 1.22e-4`, `h·max|f| = 1.3e-5`, so the step accepts the explicit guess. At
  `|v| ≈ 1`, the same setup takes 54 evaluations. In `Float64`, the default converged up to
  4·10⁶ particles. A default that scales with the state, such as
  `8 * eps(T) * norm(vn)` (L2) or `8 * eps(T) * maximum(abs, vn)` (max norm), has the form of
  the manual's example `abstol = 8 * eps() * norm(v₀)`.
- **kind:** defect
- **found:** #244, post-merge review 6377736478, finding 7

### K273 · `assemble_bracket_matrix!` of a `:sparsified` spline `Landau` builds a dense `M × M` matrix that it never writes.

- **location:** `src/splinebased/metriplectic_landau.jl` `SplineLandauDenseBuffers{T, PT}(cache.D, M, length(cache.w)) : cache.dense`
- **evidence:** a `:sparsified` model holds no dense buffers, so each call builds a
  `SplineLandauDenseBuffers`, whose field `L` is an `M × M` matrix. The assembly writes only the
  caller's `L`. On the 5 × 5 quadratic mesh (`M = 49`) a warm call allocates 1 519 360 B, of which
  the unused matrix is 19 208 B; the rest is the kernel and product scratch that the assembly
  needs. The fix splits the assembly scratch from the matrix of the `:dense` application, a change
  of the buffer type.
- **kind:** defect
- **found:** #246, CodeRabbit review 6378005595 (nitpick)

### K274 · The quick runs of `pd_lb_fig11.jl`, of `pd_lb_fig7_8.jl` and of the `normal` case of `lenard_bernstein.jl` stop at the seeds 1, 1 and 2, so `scripts/gate.jl` passes them only at the quick seeds 2, 2 and 3.

- **location:** `scripts/gate.jl` `(npart = 200, final_time = 0.2, seed = 2, knots = "tails8")]),`
- **evidence:** Julia 1.13.5, at `fa6a662e`:
  `pd_lb_fig11.jl --quick --seed 1` throws "DomainError with -10.0 .. 10.0", 1 of 200 particles
  left the velocity domain, "the operator stops at t = 0.01, after 0 steps", exit 1;
  `pd_lb_fig7_8.jl --quick --seed 1` throws the `DomainError` of a projection that is not positive
  at a particle (`-0.0002368538854221304`), "the operator stops at t = 0.0144, after 17 steps",
  exit 1; `lenard_bernstein.jl --quick --case normal --seed 2` throws the same `DomainError`
  (`-0.0011712279031631696`), "the operator stops at t = 0.03, after 2 steps", exit 1. At the
  quick seeds the three runs exit 0. The stops come from the check of a particle that leaves the
  velocity domain and from the positivity check of the projection (K8, K94), not from the
  drivers; the quick `shifted-normal` run with `--method dougherty` stops at the seed 1 too
  (K252). A gate that reads a stop with a consistent record as a pass, as it reads the sweeps of
  `pd_lb_fig1_2.jl`, would not depend on the sample (K106).
- **kind:** defect
- **found:** #251, review 6377697626 (finding 2)

### K275 · On the lattices of `scripts/landau.jl`, `pairwise` stops on `bimaxwellian` and `pairwise` and `particle-spline` stop on `ring` at a physical time that does not move with the step, so the driver's default final times stop short of these times.

- **location:** `scripts/landau.jl` `function case_defaults(`
- **evidence:** Julia 1.13.5, at `ab21b183`, with the lattice `20 × 20` and `ncell = 8`:
  `pairwise` on `bimaxwellian` at `γ = 0` stops near `t = 0.0352` at the steps `1e-4`, `2.5e-4`
  and `5e-4`, with the `DomainError` of a particle that leaves `[−2.25, 2.25]²`; at `γ = −3` it
  stops near `t = 0.866` at the steps `2.5e-4`, `5e-4` and `1e-3`. On `ring` at `γ = −3`,
  `pairwise` stops near `t = 0.00324` at the steps `1e-5` and `2e-5`, where the discrete gradient
  iteration ends `MAXITERS`, and `particle-spline` stops at `t = 0.068` (step `2e-5`) and
  `t = 0.0712` (step `5e-5`), where the stacked `K` of 100 rows has the numerical rank 95 (K176).
  A smaller step does not move these times, and a change of `--extent`, `--domain` or `--ncell`
  moves them erratically: `pairwise` on `ring` with `--ncell 4` reaches `t = 0.05`, and
  `particle-spline` with `--ncell 6` reaches `t = 0.2`. The defaults end below each stop:
  `t = 0.02` and `t = 0.5` for `pairwise` on `bimaxwellian` at `γ = 0` and `γ = −3`, and
  `t = 0.002` for `pairwise` and `t = 0.04` for `particle-spline` on `ring` at `γ = −3`. The
  relaxation of these runs to their equilibrium is not reached.
- **kind:** defect
- **found:** #251, review 6377697626 (findings 1 and 15)

### K276 · On `double-maxwellian` at `γ = −3`, `pairwise` and `particle-spline` of `scripts/landau.jl` stop where a particle leaves `[−3, 3]²`, at a physical time that does not move with the step, so the driver's default final times stop short of this time.

- **location:** `scripts/landau.jl` `function case_defaults(`
- **evidence:** Julia 1.13.5, at `41f48af9`, with the lattice `20 × 20`, `ncell = 8`, `extent = 2.7`
  and `domain = 3.0`:
  `landau.jl --method pairwise --case double-maxwellian --gamma -3 --no-anim --final-time 10`
  prints `STOPPED at step 1362 (t = 1.362): DomainError with (-3.0 .. 3.0) × (-3.0 .. 3.0)` and
  exits 1; with `--tstep 5e-4 --final-time 1.5` it stops at step 2723 (`t = 1.3615`).
  `--method particle-spline` stops at `t = 1.386` at the default step `1e-3` and at `t = 1.385` at
  `5e-4`. `--method spline` reaches `t = 10`. With `--final-time 5`, `pairwise` stops at the same
  `t = 1.362`. At `6f67c05`, the defaults end below the stop: `t = 1` for `pairwise` and
  `particle-spline`, where both runs reach `t = 1` and exit 0. The relaxation of these runs to
  their equilibrium is not reached.
- **kind:** defect
- **found:** #256, review comment 7812038006 (finding 1)

### K277 · A caller's `variables` keyword replaces the variables of `ParticleDistribution(xdim, vdim, npart)` without a check.

- **location:** `src/distributions/particle_distribution.jl`
  `list = ParticleList(z; variables = vars, particle_parameters = pparams, kwargs...)`
- **evidence:** The later keyword wins, so `kwargs` overrides the constructor's `vars`.
  `ParticleDistribution(1, 1, 3; variables = (x = 1:1,))` builds a list whose
  `keys(d.particles.indices)` are `(:x,)` over the `(2, 3)` matrix: `v` and `z` are gone, and no
  error is thrown. The fix refuses `variables` in `kwargs` with an `ArgumentError`, as the
  constructor does for a caller's `w` in `particle_parameters`.
- **kind:** found late
- **found:** 2026-12-18

### K278 · No test passes a keyword other than `particle_parameters` through `ParticleDistribution(xdim, vdim, npart; kwargs...)` to the `ParticleList` constructor.

- **location:** `test/distributions/particle_distribution.jl`
  `@testset "the weight is a per-particle parameter" begin`
- **evidence:** The docstring says the first form passes `kwargs` to the `ParticleList`
  constructor. The call works: `ParticleDistribution(1, 1, 3; parameters = (m = 2.0,)).particles.m`
  is `2.0`. No test of the suite makes such a call, so a constructor that drops `kwargs` passes
  every test. The test to add is
  `@test ParticleDistribution(1, 1, 3; parameters = (m = 2.0,)).particles.m == 2.0`.
- **kind:** missing test
- **found:** 2026-12-18

### K279 · The `ParticleTrajectory` that `run!(::SplittingMethod, h5file)` and the particle `run!(::GeometricIntegrator, h5file)` create has no concrete type, because the ParticleMethods 0.3 constructor reads its `NamedTuple` parameter back from the file and does not infer it.

- **location:** `src/methods/splitting.jl`
  `traj = ParticleMethods.ParticleTrajectory(h5, buffer, t₀, length(times))`
- **evidence:** Julia 1.13.5, ParticleMethods 0.3:
  `Base.return_types(ParticleMethods.ParticleTrajectory, (HDF5.File, typeof(buffer), Float64, Int))`
  gives `ParticleTrajectory{Float64, Float64, NamedTuple{names, T}} where {names, T<:Tuple}`.
  The step loop of `run!(::SplittingMethod, h5file)` therefore calls `push!(traj, buffer, t)`
  dynamically, once per step, beside two HDF5 writes and a flush; `push!` itself infers. In
  `run!(::GeometricIntegrator, h5file)` the trajectory is read only inside `_write_output!`, whose
  call is dynamic already because `solstep.q` does not infer, so the count of dynamic calls per
  step does not change. Both `run!` methods return a concrete type.
  The fix is an inferable constructor in ParticleMethods.
- **kind:** upstream
- **found:** 2026-12-18, the pre-PR verification of the trajectory output of `run!`

### K280 · A Gonzalez step of a pure B-spline model evaluates `S_h(vⁿ)` twice: once in the validation of the initial state and once in its residuals.

- **location:** `src/splinebased/metriplectic_lenard_bernstein.jl`
  `function _validate_spline_mlb_state!(`
- **evidence:** `_prepare_scaled_step` of `src/methods/discrete_gradient.jl` calls
  `_validate_initial_state!(vn, model)`, which for a pure B-spline `MetriplecticLenardBernstein`
  (`_validate_spline_mlb_state!`) and for a pure B-spline `Landau`
  (`_validate_spline_landau_state!`) evaluates `_spline_entropy_value(vⁿ, …)` and drops the value.
  The first residual of the step at an iterate other than `vⁿ` then evaluates `S_h(vⁿ)` through
  `entropy_value`, and keeps it for the rest of the step. With `e == 0` both are the entropy of
  the same state. The fix is to keep the value of the validation as the step's `S_h(vⁿ)` where
  `e == 0`; with `e ≠ 0` the residual reads the scaled state, whose entropy differs.
- **kind:** found late
- **found:** 2026-12-19, the critic of the pull request that evaluates `S_h(vⁿ)` once per step

### K281 · No test throws the `DomainError` of a Gonzalez step from the evaluation of `S_h(vⁿ)` in a residual.

- **location:** `test/methods/discrete_gradient.jl`
  `@testset "a Newton step of a pure B-spline model with the Gonzalez gradient, $T"`
- **evidence:** The zero-coefficient case of the testset throws its `DomainError` in the
  validation of the initial state (`_validate_spline_mlb_state!`), before any residual. So no
  test reaches a `DomainError` that `_entropy_at_start` of `src/methods/discrete_gradient.jl`
  raises at its first evaluation of `S_h(vⁿ)`, where the decided behaviour is the same error,
  with the same message, and an untouched state. A residual evaluates `S_h(v1)` before
  `S_h(vⁿ)`, so the test needs a model whose `S_h` is finite at the iterates and not at `vⁿ`,
  and whose initial validation does not evaluate `S_h`.
- **kind:** missing test
- **found:** 2026-12-19, the critic of the pull request that evaluates `S_h(vⁿ)` once per step

### K282 · `test/quality/jet.jl` analyses none of the discrete-gradient paths whose allocation the tests assert.

- **location:** `test/quality/jet.jl`
- **evidence:** The comment of `test/quality/jet.jl` says that it analyses every function of
  `src/` that a test file asserts with `@allocated`. It analyses no method of
  `discrete_gradient!`, `discrete_gradient_step!`, `entropy_value` or `(::CollisionEntropy)()`,
  which `test/methods/discrete_gradient.jl` and `test/splinebased/metriplectic_collisions.jl`
  assert with `@allocated` (`grep -n "discrete_gradient\|entropy_value\|CollisionEntropy"
  test/quality/jet.jl` prints only the constructions of two models).
- **kind:** missing test
- **found:** 2026-12-19, the critic of the pull request that evaluates `S_h(vⁿ)` once per step

### K283 · A mixed-precision step size `τ` on a `Float32` grid `ParityMidpoint` promotes `fm` to `Float64` in `_grid_parity_midpoint_step`.

- **location:** `src/gridbased/parity_midpoint.jl` `fm_new = fm .+ τ .* reshape(q, nx, nv)`
- **evidence:** With a `Float64` `τ = 0.05` on a `Float32` model (`make_grid_model(Float32)`),
  `_grid_parity_midpoint_step` (`src/gridbased/parity_midpoint.jl`
  `function _grid_parity_midpoint_step(`) converts `τ = T(τ)` for the solver parameters `p`
  (`src/gridbased/parity_midpoint.jl`
  `p = (kinetic = kinetic, F0 = F0v, fp = fpv, fm = fmv, τ = T(τ))`) but leaves `τ` unconverted
  in `fm_new = fm .+ τ .* reshape(q, nx, nv)`, returning `(Matrix{Float32}, Matrix{Float64})`
  (already on `624a8a6f`). `run!` passes `method.tstep::T`, so `run!` does not reach this.
- **kind:** defect
- **found:** 2026-12-20, the critic of the pull request that reuses one GeometricSolvers solver
  per run in the grid parity steps

### K284 · Order-4 Yoshida junctions recompute the initial potential of the 1D spline step, the explicit 1D2V Maxwell spline step and the implicit 1D2V Maxwell step, although the preceding substep leaves it in the workspace.

- **location:** `src/coadjoint/integrator.jl` `function _spline_pade22_potential!(`
- **evidence:** At the end of a Padé-[2/2] potential substep in
  `src/coadjoint/integrator.jl` `function _spline_pade22_potential!(`
  (`_spline_density_potential!(ϕ_next, data, basis, C_next, Λ)`), `data.ϕ_next` holds the Poisson
  potential of the accepted end orbitals `C = C_next`. At a Yoshida junction the next substep
  starts from the same `C` and immediately recomputes `data.ϕ_n` through
  `_spline_density_potential!(ϕ_n, data, basis, C, Λ)`, which is bitwise equal to `data.ϕ_next`.
  The same holds in `src/coadjoint/maxwell_integrator.jl` `function _maxwell_spline_step_V!(`
  (`_maxwell_spline_density_potential!(ϕ_next, data, basis, C_next, Λ, q)` followed at the next
  Yoshida substep by `_maxwell_spline_density_potential!(ϕ_n, data, basis, C, Λ, q)`, because the
  intervening electromagnetic substeps leave `C` and `data.ϕ_next` unchanged), and in
  `src/coadjoint/maxwell_integrator.jl` `function _maxwell_implicit_plasma_step!(`
  (`_maxwell_implicit_potential!(ϕ1, st, data, U1)` followed at the next Yoshida substep by
  `_maxwell_implicit_potential!(ϕ0, st, data, U)`, because the intervening electromagnetic
  substeps leave `U` and `data.imp.ϕ1` unchanged). Unlike the pointwise phase kicks of the
  Fourier and sine bases, these three substeps are iterative Padé or Picard solves, so bitwise
  carry-over of `ϕ_next` or `ϕ1` into the next Yoshida substep's initial potential is deferred
  out of the phase-kick hoist.
- **kind:** defect
- **found:** 2026-12-20, the coadjoint hoist plan (phase-kick junctions only)

### K287 · Scaling `Λ` to large magnitudes amplifies Yoshida-junction reused-potential phase round-off beyond `256 eps(T)`.

- **location:** `src/coadjoint/integrator.jl` `function _strang_substep!(`
- **evidence:** At Yoshida junctions, `src/coadjoint/integrator.jl` `function _strang_substep!(`
  and `src/coadjoint/maxwell_integrator.jl` `function _maxwell_fourier_step_V!(` reuse `data.ϕ`
  from the preceding phase kick instead of recomputing the density and Poisson potential. The
  `O(eps(T))` round-off difference in `ϕ` enters the phase kick multiplied by `τ / ħ` (and
  `τ |q| / ħ` in Maxwell), so for large `Λ` outside the `256 eps(T)` fixture domain the relative
  orbital difference grows with the scale of `Λ`. On the 1D Fourier fixture (`N = 32`, `r = 4`,
  `τ = 0.05`) comparing order-4 `coadjoint_step!` against three independent `_strang_substep!`
  calls with `reuse_potential = false`, `norm(d_o4.U .- d_ref.U) / norm(d_ref.U) / eps(T)` is
  `0.77` (`Float64`) and `0.25` (`Float32`) at scale `1`, `2.48e4` (`Float64`) and `3.04e4`
  (`Float32`) at scale `1e4`, and `6.65e15` (`Float64`) and `1.26e7` (`Float32`) at scale `1e8`.
- **kind:** found late
- **found:** 2026-12-20, round-1 critic of the coadjoint hoist pull request (1D Strang substep and Maxwell Yoshida-junction potential reuse clauses)

### K288 · `CollisionTensor` accepts negative `nx` and `nv`, and `Base.size(ct)` multiplies without an overflow guard.

- **location:** `src/gridbased/collisions.jl` `function Base.size(ct::CollisionTensor)`
- **evidence:** `CollisionTensor(DT, nx, nv, f)` (`src/gridbased/collisions.jl`
  `function CollisionTensor(DT, nx, nv, f)`) stores `nx` and `nv` with no sign check, and
  `Base.size(ct::CollisionTensor)` (`src/gridbased/collisions.jl`
  `function Base.size(ct::CollisionTensor)`) computes `n = ct.nx * ct.nv` in plain `Int`
  arithmetic without checking for overflow.
- **kind:** found late
- **found:** 2026-12-21, the critic of the pull request that removes dead code and makes
  `Base.size(::CollisionTensor)` type-stable (kept as on the base by the spec's `size` clause)

### K289 · The moment projections of `src/projections/density.jl` throw `InexactError` on `NaN`, return `NaN` for momentum and second moment on `±Inf`, and narrow a `Float64` `SplineDistribution` on `Float32` velocities.

- **location:** `src/projections/density.jl` `function projection(moment::Function, distribution::SplineDistribution,`
- **evidence:** `projection_density` (`src/projections/density.jl` `function projection_density(`),
  `projection_momentum` (`src/projections/density.jl` `function projection_momentum(`),
  `projection_second_moment` (`src/projections/density.jl` `function projection_second_moment(`)
  and `projection(moment::Function, distribution::SplineDistribution, vp; isDerivative)`
  (`src/projections/density.jl` `return sum(moment.(vp) .* fs.(vp))`) evaluate the spline
  pointwise with no non-finite guard or precision promotion: `NaN` velocities reach spline
  evaluation and throw `InexactError`, `±Inf` velocities yield `Inf * 0 = NaN` in momentum and
  second moment, and passing `Float32` velocities to a `Float64` `SplineDistribution` narrows the
  result to `Float32`.
- **kind:** found late
- **found:** 2026-12-21, the critic of the pull request that removes dead helpers and adds moment
  projection tests (the four projection functions are kept unchanged by the spec)

### K290 · The warm-step allocation test of `test/coadjoint/integrator.jl` does not guard `min_allocated(coadjoint_step!, ...)` with `Base.JLOptions().check_bounds != 1`.

- **location:** `test/coadjoint/integrator.jl` `coadjoint_step!, d, CoadjointSplitting(order), ws, T(0.01)) ==`
- **evidence:** The testset `"Fourier and spline warm-step allocation, $T"` measures
  `coadjoint_step!` through `min_allocated` (`test/coadjoint/integrator.jl`
  `coadjoint_step!, d, CoadjointSplitting(order), ws, T(0.01)) ==`) and asserts `== 0`
  unconditionally without checking `Base.JLOptions().check_bounds != 1`.
- **kind:** missing test
- **found:** 2026-12-21, the critic of the pull request that removes dead helpers and unused
  coadjoint workspace fields

### K294 · The low-rank parity methods have no `run!` that writes the states and the discarded norms of a run.

- **location:** `src/lowrank/integrator.jl` `struct LowRankIntegrator{YT <: LowRankDistribution`
- **evidence:** `LowRankIntegrator` takes a `LowRankDistribution`, so a `LowRankParityDistribution`
  is a `MethodError`, and `run!` has no other method for a low-rank state. A caller of
  `LowRankParitySplitting` or `LowRankParityMidpoint` writes the loop over `lowrank_step!`, and
  stores `invariants(field, Y)` and the factors itself.
- **kind:** defect
- **found:** 2026-12-21, audit of the structure-preserving methods

### K296 · The coadjoint splitting is unstable at large steps, and the test of its CFL-free stepping is too short and too loose to see it.

- **location:** `src/coadjoint/integrator.jl` `CFL-free exact-Lie–Poisson split-step`,
  `test/coadjoint/integrator.jl` `@testset "CFL-free stability and Husimi positivity`
- **evidence:** The step has no CFL limit from the velocity, but the splitting has a limit of the
  order of the inverse plasma frequency. After 300 steps on `N = 64`, `ħ = 0.375`, rank 24, a
  Maxwellian with a perturbation of 1e-3 has its energy raised from 5.36 to 7.58 at `τ = 1.5` and to
  67.9 at `τ = 1.9` with order 2, and to 13.2 at `τ = 1.5` with order 4. The test takes 10 steps of
  `τ = 1.5` and accepts an energy change of 20 %.
- **kind:** defect
- **found:** 2026-12-21, audit of the structure-preserving methods

### K300 · The Wigner readout, and the Husimi readout on `CoadjointFourierBasis`, repeat the state with the period `2πħ/hx` in `v`, and nothing reports a state that reaches the edge of the momentum lattice.

- **location:** `src/coadjoint/readout.jl` `function _wigner_vel_matrix(`
- **evidence:** For a Maxwellian on a `CoadjointFourierBasis` lattice with `v_max = 6`, both
  readouts give their value at `v = 0` again at `v = 12`, where `f` is 5e-32 (on
  `CoadjointSplineBasis`, `_husimi_impl` evaluates at Gauss quadrature nodes rather than uniform
  `hx` multiples, so only Wigner has that period). A strong Landau run on a lattice with
  `v_max = 3` loses a momentum of 0.14 per unit mass by `t = 20`, against 3e-6 with `v_max = 6`,
  while the relative energy change is 2e-4 in both.
- **kind:** defect
- **found:** 2026-12-21, audit of the structure-preserving methods

### K301 · No test measures the error in `ħ` of a coadjoint run against the classical limit.

- **location:** `test/coadjoint/integrator.jl`
- **evidence:** The coadjoint methods solve a quantum problem whose error in `ħ` is part of every
  result, and no test measures how it falls with `ħ`. `test/coadjoint/maxwell_integrator.jl`
  `@testset "GEMPIC Weibel instability growth rate (Float64)"` compares one Vlasov–Maxwell run, at
  one `ħ`, with a reference growth rate; no Vlasov–Poisson test has such a reference. Landau
  damping at `k = 0.5` with a fixed `v_max = 6` gives the rates -0.170, -0.159, -0.157 and -0.155 at
  `ħ = 1.5`, 0.75, 0.375 and 0.19, against the classical -0.153, so a test of that trend is possible.
- **kind:** missing test
- **found:** 2026-12-21, audit of the structure-preserving methods

### K302 · With `projected = true`, the default, `ImplicitMidpointSubsteps` does not converge to the Vlasov solution as the step vanishes.

- **location:** `src/lowrank/projector_splitting_midpoint.jl` `struct ImplicitMidpointSubsteps`,
  `test/lowrank/projector_splitting_midpoint.jl` `@test_broken projected_error`
- **evidence:** The K-, S- and L-substeps use the gradients `P_V h`, `P_X P_V h` and `P_X h`, whose
  fields do not add up to the projected Vlasov field. Relative error of `f` against a full-rank RK4
  reference at `t = 0.5`, grid state, Strang composition, for `τ = 0.05` and 0.0125: at rank 8,
  7.2e-3 and 1.1e-2 with `projected = true`, against 1.7e-4 and 3.2e-5 with `projected = false`; at
  rank 12, 2.2e-3 and 5.7e-3 against 1.7e-4 and 1.1e-5. The testset "the orders" compares with a
  full-order RK4 reference on 16 × 32 nodes: at rank 8 and `τ = 0.0125` the error is 1.3e-3 with
  `projected = true`, 32 times that of the best approximation, against 4.6e-5 with
  `projected = false`. Its `@test_broken` (issue #299) passes once the defect is gone. The manual
  and the docstring state the limit.
- **kind:** defect
- **found:** 2026-12-21, audit of the structure-preserving methods

### K303 · A step of `LowRankParityMidpoint` changes the momentum, and the cause is not located.

- **location:** `src/lowrank/parity_midpoint.jl`, `test/lowrank/parity_midpoint.jl`
  `@test_broken abs(ΔP)`
- **evidence:** From a state with `P = 6.5` on a 32 × 64 grid with `v_max = 8` and rank (4, 4), 20
  steps of 0.1 change `P` by 9.5e-4 (`:weighted`) and 1.5e-3 (`:unweighted`); the full-order
  `ParityMidpoint` changes it by 4.8e-11. A domain of `v_max = 16` does not remove the change. In the
  same runs the `L²` norm squared grows by 0.5 % and 1.6 %, because the truncated part is not
  orthogonal to the part that is kept. Two candidates for the momentum are a basis `X̂⁻` that does not
  hold the constant, and low-rank tails that cross the periodic velocity edge. The testset
  "momentum" starts from `P = 6.28` on 16 × 32 nodes: the change is 6.7e-4 (`:weighted`) and 1.3e-2
  (`:unweighted`), against 2.4e-7 of the full-order method. Its `@test_broken` (issue #298) passes
  once the defect is gone.
- **kind:** defect
- **found:** 2026-12-21, audit of the structure-preserving methods

### K304 · On the grid, the velocity basis of the `f⁻` substep of `LowRankParitySplitting` grows by 12 columns per rank and is dense in `v` from moderate ranks on, so the low rank does not lower the cost of a step there.

- **location:** `src/lowrank/parity.jl` `function _velocity_range!(`
- **evidence:** On the grid the range has `12 (r⁺ + 1)` columns, so it covers all of the `nv/2` odd
  modes from `12 (r⁺ + 1) ≥ nv/2` on. On 128 × 256 at rank 12 a step takes 11 ms, against 1.4 ms of
  the full-order `ParitySplitting`; on 256 × 512 at rank 12, where the range covers 156 of the 256 odd
  modes, it takes 28 ms against 5 to 7 ms (minimum of 5 on a loaded machine, so the ratios count and
  not the times). The docstring names dense temporaries at the largest ranks only.
- **kind:** defect
- **found:** 2026-12-21, audit of the structure-preserving methods

### K305 · The training data of the HNN scale the positions by the square roots of the spectrum and leave the accelerations unscaled, so the fitted field is not a gradient in the reduced positions.

- **location:** `scripts/bump_on_tail_common.jl` `hnn_data(X::AbstractMatrix`, `src/hnn.jl`
  `the matching accelerations, of the same size`
- **evidence:** By reading, without a run: with `y = x ./ sqrt.(Λ)` and the loss `‖∇_y H(y) - a‖²`,
  the fit is `a_i = sqrt(Λ_i) ∂H/∂x_i`, a gradient in `x` only where all `Λ_i` are equal. The target
  `sqrt.(Λ) .* a` would make it one.
- **kind:** not verified
- **found:** 2026-12-21, audit of the structure-preserving methods

### K306 · The failure-path `run!` tests of grid `ParitySplitting`, grid `ParityMidpoint` and spline `ParityMidpoint` do not assert the open HDF5 handle count with `GC.enable(false)` and `open_hdf5_files()`.

- **location:** `test/gridbased/parity.jl` `@testset "failure: a solve that does not converge, $T"`
- **evidence:** The failure-path `run!` tests in `test/gridbased/parity.jl`
  `@testset "failure: a solve that does not converge, $T"`, `test/gridbased/parity_midpoint.jl`
  `@test_throws r"^the Schur midpoint solve of grid ParityMidpoint returned"`, and
  `test/splinebased/parity_midpoint.jl`
  `@test_throws r"^the Schur midpoint solve of spline ParityMidpoint returned"` reopen the HDF5 file
  without disabling GC (`GC.gc(); GC.enable(false)`) and comparing `open_hdf5_files()` counts,
  unlike the failure tests in `test/splinebased/parity.jl` and
  `test/splinebased/vlasov_poisson_1d1v.jl`.
- **kind:** missing test
- **found:** 2026-12-22, the critic of the parity and Galerkin validation and HDF5 `run!` refactor
  pull request

### K307 · None of the five parity and Galerkin test files asserts the HDF5 chunk sizes `(n, 1)` for `"z"` and `(1,)` for `"t"`.

- **location:** `src/gridbased/parity.jl` `h5z = create_dataset(`
- **evidence:** `_run_h5_trajectory!` creates `"z"` with `chunk = (n, 1)` (`src/gridbased/parity.jl`
  `h5z = create_dataset(`) and `"t"` with `chunk = (1,)` (`src/gridbased/parity.jl`
  `h5t = create_dataset(`), but none of
  `test/gridbased/parity.jl`, `test/gridbased/parity_midpoint.jl`, `test/splinebased/parity.jl`,
  `test/splinebased/parity_midpoint.jl`, or `test/splinebased/vlasov_poisson_1d1v.jl` calls
  `HDF5.get_chunk` on the output datasets.
- **kind:** missing test
- **found:** 2026-12-22, the critic of the parity and Galerkin validation and HDF5 `run!` refactor
  pull request

### K308 · No test verifies that `run!(::GalerkinMidpoint, h5file)` passes `show_progress = false` and suppresses `@showprogress`.

- **location:** `src/splinebased/vlasov_poisson_1d1v.jl` `h5file, T, method.tspan, method.tstep, z0; show_progress = false) do s`
- **evidence:** Flipping `show_progress = false` to `show_progress = true` in
  `src/splinebased/vlasov_poisson_1d1v.jl`
  `h5file, T, method.tspan, method.tstep, z0; show_progress = false) do s` survives every test of
  `test/splinebased/vlasov_poisson_1d1v.jl`.
- **kind:** missing test
- **found:** 2026-12-22, the critic of the parity and Galerkin validation and HDF5 `run!` refactor
  pull request

### K309 · `_validate_time_solver_args` accepts a positive `Float64` tolerance such as `1e-46` that underflows to `0.0f0` in `Float32`.

- **location:** `src/gridbased/parity.jl` `tol_T = T(tol)`
- **evidence:** Converting `tol = 1e-46` to `T = Float32` in `src/gridbased/parity.jl`
  `tol_T = T(tol)` underflows to `0.0f0`, which satisfies `isfinite(tol_T) && tol_T ≥ zero(T)` and
  is accepted silently as a zero tolerance.
- **kind:** found late
- **found:** 2026-12-22, the critic of the parity and Galerkin validation and HDF5 `run!` refactor
  pull request; the spec clause prescribes `isfinite(tol_T) && tol_T ≥ zero(T)` and acceptance of
  `tol == 0`

### K310 · `min_allocated(n, f, args...; kw...)` returns `typemax(Int)` for `n ≤ 0`.

- **location:** `test/helpers/allocations.jl` `function min_allocated(n::Int,`
- **evidence:** `min_allocated(0, identity, 1)` returns `typemax(Int)` (`9223372036854775807`)
  because `bytes` starts at `typemax(Int)` and `for _ in 1:n` runs zero times. No caller in `test/`
  passes `n ≤ 0`.
- **kind:** found late
- **found:** 2026-12-22, round-1 critics of the test allocation-check unification pull request; the
  helper contract prescribes the exact body without a guard on `n ≤ 0`

### K311 · The warm-step allocation test of `test/coadjoint/sine_basis.jl` does not guard `min_allocated(coadjoint_step!, ...)` with `Base.JLOptions().check_bounds != 1`.

- **location:** `test/coadjoint/sine_basis.jl` `@testset "CoadjointSineBasis warm-step allocation"`
- **evidence:** The testset `"CoadjointSineBasis warm-step allocation"` asserts
  `min_allocated(coadjoint_step!, d, CoadjointSplitting(order), ws, T(0.01)) == 0` unconditionally
  for `order in (2, 4)` and `T in (Float32, Float64)`, without checking
  `Base.JLOptions().check_bounds != 1`.
- **kind:** missing test
- **found:** 2026-12-22, round-1a critic of the test allocation-check unification pull request
  (pre-existing; existing `check_bounds` guards stay unchanged)

### K312 · Comments in `test/quality/jet.jl` refer to `@allocated` assertions in test files that measure through `min_allocated`.

- **location:** `test/quality/jet.jl` `Static optimisation analysis of the hot paths:`
- **evidence:** `grep -c '@allocated' test/quality/jet.jl` returns `11` comment lines naming
  `@allocated` calls in other test files that measure allocations through `min_allocated`.
- **kind:** docs
- **found:** 2026-12-22, round-1 critics of the test allocation-check unification pull request
  (pre-existing)

### K314 · The name `invariants` is ambiguous after `using GeometricBrackets, VlasovMethods`, because GeometricBrackets exports a function of its own with that name.

- **location:** `src/VlasovMethods.jl` `export invariants`
- **evidence:** VlasovMethods adds methods to `GeometricBase.invariants` and exports it.
  `GeometricBrackets.invariants === GeometricBase.invariants` is `false`, so in a module that loads
  both packages with `using` the bare name throws an `UndefVarError`, whose hint says that two or
  more modules export different bindings with this name. The qualified name
  `VlasovMethods.invariants` works. The fix is in GeometricBrackets: its methods extend the
  function of GeometricBase.
- **kind:** upstream
- **found:** 2026-12-22, a critic of the pull request that adds `invariants`

### K315 · The default `GalerkinMidpoint` stops with `MAXITERS` on 128 × 256 cubic splines, because the GMRES dimension of 100 is too small for that mesh.

- **location:** `src/splinebased/vlasov_poisson_1d1v.jl`
  `maxiter = 100, forcing = GeometricSolvers.FixedForcing(T(1e-3))`
- **evidence:** For `(1 + 0.5 cos(x/2)) M(v)`, `V = 6`, the shifted gauge and `τ = 0.05` in
  `Float64`, `run!` with default arguments throws "the implicit midpoint solve of GalerkinMidpoint
  at step 1 returned MAXITERS: ‖F‖ = 2.2252286899870084e-12 against the target
  1.7457778234414294e-12 after 10 iterations", which is 342 against 269 `eps ‖A‖`. The noise of the
  residual is 67 `eps ‖A‖`. With the dimension 100 each Newton iteration reduces the residual by a
  factor of about 5, so the GMRES forcing of `1e-3` is not met. With the dimension 200 the residual
  is 326 `eps ‖A‖` after 4 iterations and 129 after 5, so the stop is not below the round-off
  floor. Julia 1.13.5, GeometricSolvers 0.1.10.
- **kind:** found late
- **found:** 2026-12-22, the measurement of the round-off floor of the spline midpoint methods

### K316 · The default `GalerkinMidpoint` can stop with `MAXITERS` on splines of degree 5, because the measured noise of the residual varies between states that differ by round-off.

- **location:** `src/splinebased/vlasov_poisson_1d1v.jl` `function _midpoint_noise!(`
- **evidence:** For `(1 + 0.5 cos(x/2)) M(v)` on 16 × 32 splines of degree 5, `V = 6`, the shifted
  gauge and `Float64`, `run!` of 20 steps of 0.05 with default arguments throws "the implicit
  midpoint solve of GalerkinMidpoint at step 10 returned MAXITERS: ‖F‖ = 1.5683326140562159e-13
  against the target 1.2720684024245092e-13 after 10 iterations". The noise is one sample of
  round-off: over 300 relative perturbations of size `eps` of the initial coefficients it is 42 to
  144 `eps ‖A‖`, and 2.7 to 7.7 on cubic splines. The failure is rare: 20 runs from such perturbed
  states end, and so do 20 in each of the unshifted gauge, `Float32` and degree 4.
- **kind:** found late
- **found:** 2026-12-22, a critic of the pull request that adds the round-off floor

### K317 · The default `GalerkinMidpoint` and spline `ParityMidpoint` can stop with `MAXITERS` from a state with a very large part that is odd in `v`, because the least residual is above the floor of four times the noise.

- **location:** `src/splinebased/vlasov_poisson_1d1v.jl` `function _midpoint_target(`
- **evidence:** For `(1 + 0.5 cos(x/2)) M(v) + 50 sin(x) v exp(-v²/2)` on 16 × 32 cubic splines,
  `V = 6`, the unshifted gauge and one step of 0.2, 30 relative perturbations of size `eps` of the
  coefficients give a least residual of 2.7 to 7.0 times the noise for `GalerkinMidpoint` and of
  4.2 to 13.7 times for `ParityMidpoint`. With default arguments 22 (`Float64`) and 25 (`Float32`)
  of the 30 steps of `GalerkinMidpoint` throw, and 15 and 11 of `ParityMidpoint`. In the shifted
  gauge all of them end.
- **kind:** found late
- **found:** 2026-12-22, a critic of the pull request that adds the round-off floor

### K318 · The spline `ParitySplitting` does not name its instability for steps just above `2/ρ` on 64 × 128 splines in the shifted gauge, because 20 power steps give 0.85 `ρ`.

- **location:** `src/splinebased/parity.jl` `for _ in 1:20`
- **evidence:** For `(1 + 0.5 cos(x/2)) M(v)` on 64 × 128 cubic splines with `V = 6`, the power
  iteration gives 723 after 20 steps, 848 after 40 and 851.2478 after 200, so `2/ρ` is 0.00235 and a
  step up to 1.18 times that is not reported as unstable. At 1.1 times `2/ρ` the `L²` norm of a
  stored state reaches 8.5 times that of the initial state, and `run!` throws "the f⁺ midpoint
  solve of spline ParitySplitting did not converge in 10 iterations". At 1.25 times it names the
  instability. In the unshifted gauge the 20 steps give 0.998 `ρ`.
- **kind:** found late
- **found:** 2026-12-22, a critic of the pull request that adds the check of the growth; its
  specification prescribes the 20 steps

### K319 · `LowRankDistribution(space::SplineFactorSpace, F, r)` keeps no singular vector of a finite `F` whose L² norm overflows, because its rank threshold is `Inf`, so `q = 0` and `V` falls back to deterministic completion.

- **location:** `src/lowrank/spline_space.jl` `q = min(r - m, count(>(max(nx, nv) * eps(T) * norm((Ux * f) * Uv')), G.S))`
- **evidence:** Spline analogue of K154 on Julia 1.13.5, on the space of 16 periodic cubic
  x-splines of [0, 4π) and 97 clamped cubic v-cells of [−25, 25]:
  (a) For `F = T.((randn(Xoshiro(3), 16, 100) ./ 3) .* (floatmax(T) / 2))` at full rank `r = 16`,
  `norm((Ux * F) * Uv')` is `Inf`, so `q = 0` and `LowRankDistribution(space, F, 16)` returns
  all-finite factors with `norm(d.V - V₀) == 0.0` (the deterministic completion
  `V₀ = UpperTriangular(space.Uv) \ Matrix{T}(I, 100, 16)`) and
  `max|X S Vᵀ − F| / (eps(T) * max|F|)` equal to `4.5e15` (`Float64`) and `8.39e6` (`Float32`).
  (b) In `scripts/lowrank_overflow.jl`, case 2 at `c = floatmax(T) / 16` (`r = 1`, true largest L²
  singular value `1.567 * floatmax(T)`), `q = 0` discards the dominant singular vector and returns
  wrong finite factors with `d.S = [-1.8914230312030114e307;;]` (`Float64`) and
  `Float32[-3.5802494f37;;]` (`Float32`).
- **kind:** defect
- **found:** PR #296, review of the removal of `ldexp` overflow rescaling in `LowRankDistribution(::SplineFactorSpace, F, r)` (spline counterpart of K154)

### K320 · Upstream `Makie.expandlimits` throws when saving logarithmic axes in `plot_error`, `plot_convergence`, and `plot_cost` whose every positive value is the same extreme constant (`c ≲ 1e-162` or `c ≳ 1e154`).

- **location:** `ext/VlasovMethodsMakieExt.jl` `function _log_axis(ys)`
- **evidence:** Reproduced on Julia 1.13.5 with `CairoMakie` v0.15.17 (`Makie` v0.24.17): when
  every drawn value on a `log10` axis equals one constant `c`, Makie widens the zero-width range
  using `c²`, which underflows to `0.0` for `c ≲ 1e-162` and overflows to `Inf` for `c ≳ 1e154`.
  Calling `save` on `plot_cost([1.0, 2.0], fill(1e-170, 2))`,
  `plot_convergence([0.5, 2.0], [1e-170, 1e-170])`, and
  `plot_error([0.0, 1.0], fill(1e-170, 2), fill(1e-170, 2))` throws
  `ErrorException: Invalid y-limits (0.0, 1.0) for scale log10 which is defined on the interval 0.0 .. Inf (open)`;
  `plot_cost([1.0, 2.0], fill(1e160, 2))` throws
  `ErrorException: Invalid y-limits (1.0, Inf) for scale log10 which is defined on the interval 0.0 .. Inf (open)`.
  All-zero series are drawn at `max(T(1e-17), floatmin(T))` and save cleanly without explicit flat-axis limits.
- **kind:** upstream
- **found:** PR #296, review of the removal of `_flat_log_limits!` (related to K266)

### K321 · At a large step, the implicit plasma substep of `coadjoint_maxwell_step!` can lose orthonormality far above rounding, because each Krylov solve bounds its residual relative to the right-hand side and not to the solution.

- **location:** `src/coadjoint/maxwell_integrator.jl` `function _maxwell_krylov_solve!(`
- **evidence:** each column `û` of the Cayley system `S û = b` ends at a residual of at most
  `16 eps(T) ‖b‖`, so its forward error is up to `16 eps(T) ‖b‖ / ‖û‖`. On the state of
  `_make_perturbed_state` in `test/coadjoint/maxwell_integrator.jl` (`L = 4π`, `rmax = 4`,
  `Np2 = 4`, `q = -1.3`, `hbar = coadjoint_hbar(L, 4, 4)`) on
  `CoadjointSplineBasis((0, L), 32, 3; hbar)`,
  `CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)` at `dt = 10 hx`
  (`ωp·dt = 5.16`) raises the largest `‖b‖ / ‖û‖` of a step from 7.8 at step 1 to 254 at step 10
  and to 1.0e4 at step 15. Over 200 runs from one-ulp changes of the initial orbitals, the largest
  `max_orthonormality_error` in `Float32` is 82 `eps(T)` at step 10 and 1747 `eps(T)` (2.1e-4) at
  step 15, and 6 runs exceed `1e-4` at step 15; in `Float64` it is 90 and 144 `eps(T)`. With both
  Krylov tolerances 1024 times larger, the error at step 10 is 5.1e-3 in `Float32` and 1.2e-11 in
  `Float64`, so it follows the residual bound. On `CoadjointFourierBasis((0, L), 64; hbar)` with
  the same `dt`, the error after 15 steps is 1334 `eps(T)` in `Float64` (Julia 1.13.5, Apple M4
  Max). At half that step (`ωp·dt = 2.58`) the largest error of 30 steps on these two bases is 33
  `eps(T)` in `Float64` (28 on Fourier, 33 on spline) and 41 `eps(T)` in `Float32` (41 on Fourier,
  38 on spline). The docstring of
  `CoadjointMaxwellSplitting` and `docs/src/manual/lowrank.md` state this limit. The step
  `ωp·dt = 5.16` is also above the stability limit of K322, whose growth of the fields raises
  `‖b‖ / ‖û‖`.
- **kind:** defect
- **found:** 2026-12-23, a CI run on Linux, where the CFL-free testset of
  `test/coadjoint/maxwell_integrator.jl` gave 1.7e-4 in `Float32` after step 15

### K322 · With `diamagnetic = true`, the 1D2V Maxwell step has a stability step limit: a transverse wave whose rotation phase exceeds π can resonate with the implicit plasma substep and grow without bound.

- **location:** `src/coadjoint/maxwell_integrator.jl` `function _maxwell_strang_substep!(`
- **evidence:** the step is `R(θ/2) P R(θ/2)`, where Φ_EM turns the transverse mode by
  `θ_k = dt √(k² + ωp²)` on `CoadjointFourierBasis` (on `CoadjointSplineBasis`, Φ_EM uses the
  discrete spline dispersion frequency `ω_em[m] = √(K_eig[m] / M_eig[m])` in place of `|k|`, which
  exceeds `|k|` near the grid limit — e.g. `√12 / hx` vs `π / hx` for degree-1 splines) and the
  plasma substep `P` turns the density response of an occupied orbital mode by a Cayley phase
  `φ_k < π`. The slices with `p₂ ≠ 0` couple them through the current `q Σ p₂ δn`, and near
  `θ_k + φ_k = 2π` an eigenvalue of the step leaves the unit circle.
  `scripts/coadjoint_maxwell_resonance.jl` (Julia 1.13.5) shows this on a uniform plasma at rest
  with `ωp = 1.32` on `CoadjointFourierBasis`: the closed-form linear map of a mode and a
  finite-difference Jacobian of `coadjoint_maxwell_step!` agree on the spectral radius to six
  digits wherever it exceeds 1. Scanning `k = 1:31` on the 64-mode Fourier basis on the phase grid
  `θ_k / π = 0.01:0.0005:2.0` with threshold `radius > 1.001`, the first sampled crossing `ωp·dt`
  and the largest radius of that band are 3.61 and 2.18 for `k = 1` (in units of `2π/L`), 2.72 and
  1.24 for `k = 2`, 2.19 and 1.09 for `k = 3`, 1.80 and 1.04 for `k = 4`, 1.01 and 1.007 for
  `k = 8`, 0.90 and 1.006 for `k = 9`, and 0.69 and 1.003 for `k = 12` (modes `1:17` exceed 1.001,
  all starting at `θ_k > π`; modes `18:31` stay `≤ 1.001`). Across all `k = 1:31` on that Fourier
  basis, `max(radius - 1) = 3.9e-9` where `θ_k ≤ π`, so `dt √(k_max² + ωp²) ≤ π` avoids the
  resonances of order 2 there. This bound is measured on `CoadjointFourierBasis` and not proved,
  and it is as strict as a light-speed CFL limit; no corresponding band scan was run for
  `CoadjointSplineBasis` (whose seed runs show the same low-mode growth, while high-mode phases
  follow `ω_em`). At order 4 a seed grows by 1.04 per step at `ωp·dt = 2.25` and by 1.12 at 2.5 on
  both bases; the bands of order 4 are not computed. The 2D2V and 3D3V steps and
  `diamagnetic = false` are not analysed for this resonance.

  Controls with the same `P`: at `ωp·dt = 5.16` a seed of 1e-8 grows by 1.94 per step. It does not
  grow (1.002) where Φ_EM turns by `2 atan(θ/2) < π`, nor (1.001) with `p₂ = 0` on every slice. At
  `ωp·dt = 2.58` it does not grow (1.002), and it grows by 1.71 where Φ_EM turns by `2θ`.

  On the state of `_make_perturbed_state` in `test/coadjoint/maxwell_integrator.jl`
  (`L = 4π`, `rmax = 4`, `Np2 = 4`, `q = -1.3`, `hbar = coadjoint_hbar(L, 4, 4)`),
  `CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)` at `dt = 10 (4π / 32)`
  (`ωp·dt = 5.16`) raises the energy of `coadjoint_maxwell_invariants` in 15 steps from 15.28 to
  1.087e6 on 32 cubic spline elements, to 1.144e6 on 32 Fourier modes and to 1.174e6 on 64
  Fourier modes, in `Float64`. At half that step (`ωp·dt = 2.58`, which sits in a stable gap
  between the `k = 3` and `k = 2` bands) it is 15.63 after 15 steps and
  16.58 after 30 steps, on the 32 spline elements and on the 64 Fourier modes. On 32 Fourier modes
  with the angle `2 atan(θ/2)` in Φ_EM, the factor after 15 steps at `ωp·dt = 5.16` is 5.8 and not
  7.5e4. The energy of that control still grows later, by 2.6e7 at step 30: the large uniform
  oscillation of this state is not at rest, and its further resonances are not analysed. The growth
  is not an error of the iteration or of the diamagnetic term: the energy after 7 steps is the same
  to 13 digits with `tol = 2e-15`, each step is reversible to 5e-14, and the energy error falls at
  order 2 and 4 as `dt → 0`.
- **kind:** defect
- **found:** 2026-12-23, the analysis of a CI failure of the CFL-free testset of
  `test/coadjoint/maxwell_integrator.jl`

### K323 · The texts of the 2D2V constructor from `f0` call the kinetic velocity `p - q A` the canonical velocity.

- **location:** `src/coadjoint/maxwell_2d.jl` `canonical velocity shift`,
  `src/coadjoint/maxwell_2d.jl` `canonical velocity p - q * A overflowed in $T`,
  `docs/src/manual/lowrank.md` `canonical velocity shift`
- **evidence:** the docstring of `CoadjointMaxwellState2D`, its error message for an overflow and
  the manual name `(p_x - q A_x, p_y - q A_y)` canonical. The canonical momentum is `p`. The
  constructor passes the kinetic velocity to `f0`, so its result is right. The texts of the other
  Maxwell constructors say kinetic. A test, `test/coadjoint/maxwell_2d.jl`
  `CoadjointMaxwellState2D: canonical velocity`, matches the message.
- **kind:** docs
- **found:** 2026-12-23, the check of the branch that passes the kinetic velocity to the profiles
  of the Maxwell constructors

### K324 · `coadjoint_guiding_center_distribution` drops each column whose weights all underflow, up to every column of the state, and neither `losses` nor a warning shows it.

- **location:** `src/coadjoint/adiabatic.jl` `(planck2 * n_loc / (2.0 * Float64(π) * T_loc)) * exp(-E_xy[α] / T_loc)`
- **evidence:** a column far colder than its lowest Landau level has the weight
  `exp(-E / T) = 0` for each of its modes, so the constructor skips it, also with
  `normalize_density = true`, which gives every other column its target mass.

  ```julia
  b = CoadjointFourierBasis2D(4π, 2π, 12, 8; hbar = 1.0π)
  d = coadjoint_guiding_center_distribution(b, x -> 1.0, x -> x < 1 ? 1e-3 : 3.0)
  sum(d.Λ)      # 59.2, where the density 1 on the domain has the mass 79.0
  d.losses      # rank = 1.9e-3, clipped = 0.0, outside = 5.2e-10, and no warning
  ```

  `rank` compares the raw weights, in which such a column has no share. Where every column is that
  cold, the state is zero, although the density is 1:

  ```julia
  d = coadjoint_guiding_center_distribution(b, x -> 1.0, x -> 1e-3)
  sum(d.Λ)      # 0.0
  d.losses      # rank = 0.0, clipped = 0.0, outside = 0.0, and no warning
  ```

  `Float32` gives the same in both cases, and so does the 3D method where every column is that cold.
- **kind:** found late
- **found:** 2026-12-23, the review of the branch that adds the field `losses`; its spec takes
  `rank` from the raw column weights

### K325 · In `Float32`, `coadjoint_guiding_center_distribution` reports `outside = 0` and gives no warning where the Maxwellian prefactor of its columns, `n_rx / T_rx` in 2D, underflows in `Float32`.

- **location:** `src/coadjoint/adiabatic.jl` `T, (α, v) -> n_vals[α] / T_vals[α] * exp(`,
  `src/coadjoint/adiabatic.jl` `T, (α, v) -> n_vals[α] / (Tp_vals[α] * sqrt(Tz_vals[α])) *`,
  `src/coadjoint/distribution.jl` `fv = convert(T, f(I, v))`
- **evidence:** the profile of a column is formed in `Float64` and converted to the element type of
  the basis before it is summed. Where every value becomes zero, `outside` is `0/0`, which is 0 by
  definition. The mass of the state is right.

  ```julia
  b = CoadjointFourierBasis2D(4.0f0π, 2.0f0π, 12, 8; hbar = 1.0f0π)
  coadjoint_guiding_center_distribution(b, x -> n, x -> T_loc).losses.outside
  ```

  | `n` | `T_loc` | `Float32` | `Float64` |
  |--:|--:|:--|:--|
  | 1 | 1e44 | 0.889, warning | 0.889, warning |
  | 1 | 1e46 | 0, no warning | 0.889, warning |
  | 1e-30 | 1e30 | 0, no warning | 0.889, warning |
  | 1e-40 | 1e6 | 0, no warning | 0.889, warning |

  The ratio decides, so a low density fails at a temperature that `Float32` represents. The 3D
  method, whose prefactor is `n_rx / (T_rx * sqrt(T_par_rx))`, fails for all four rows, the first one
  included: `Float32` gives 0 and no warning, where `Float64` gives 0.963 and a warning.
- **kind:** found late
- **found:** 2026-12-24, the review of the branch that adds the field `losses`; its spec decides
  that the sums of the losses run in the element type of the basis

### K326 · With fewer than `2K + 1` labels for `K` modes, a window of a `FlowMapIntegrator` can stall above the bound of its stop, or diverge, at a step where more labels converge.

- **location:** `src/flowmap/integrator.jl` `bound = eps(T) * (1 +`
- **evidence:** the bound is `eps(T) * (1 + k₁ * max(|X₀| + h |V₀|))` and has no term in `K`. For 20
  random labels and 128 modes the window of `h = 0.25` converges in both precisions. At `h = 1`,
  where the bound is 7.4 eps, the residual is 5.7e-3 after 300 iterations with 1 substep, and
  stalls at 11 eps in `Float64` and 16 eps in `Float32` with 3 substeps. `run!` then throws "the
  field equation does not converge", or marks the window under `on_failure = :warn`:

  ```julia
  include("test/helpers/flow_map_reference.jl")
  x, v, w = random_labels(20, 4pi)
  run_labels(x, v, w, 4pi, 128, 0.25, 1).converged     # [true]
  run_labels(x, v, w, 4pi, 128, 1.0, 1)                # ERROR: … does not converge in window 1
  ```

  The docstring of `FlowMapIntegrator` and the manual ask for `2K + 1` labels or a smaller `tstep`.
- **kind:** found late
- **found:** 2026-12-25, the review of the branch that adds `FlowMapIntegrator`; its spec decides
  the bound of the stop without a term in `K`

### K327 · In `Float32`, the round-off of the loads of a `FlowMapIntegrator` grows with the number of labels.

- **location:** `src/flowmap/integrator.jl` `r[j] += w[p] * a[j] * cs`
- **evidence:** a kick adds the loads in the order of the labels, in their element type. For strong
  Landau damping, `f₀ = (1 + cos(x / 2) / 2) exp(-v² / 2) / √(2π)`, with 8 modes and 32 nodes in `x`
  over 8 windows of 0.25, the largest difference between the coefficients in `Float32` and in
  `Float64`, over the largest coefficient, is:

  | labels | difference |
  |--:|--:|
  | 8192 | 9.8e-7 |
  | 131072 | 8.1e-6 |
  | 524288 | 4.5e-5 |

  The section "The number of labels" of the manual states the effect.
- **kind:** found late
- **found:** 2026-12-25, the review of the branch that adds `FlowMapIntegrator`; its spec decides
  that the loads are summed in the order of the labels

### K328 · The smallest singular value of a window of a `FlowMapIntegrator` allocates its matrices of labels by coefficients again in each window, and its time is of the order of that of the solve of the window.

- **location:** `src/flowmap/integrator.jl` `dX, dV, wdX = zeros(T, N, 2n)`
- **evidence:** `_smallest_singular_value` makes three matrices of `N × 4K` numbers and one of
  `N × 2K` for `N` labels and `K` modes at each call, and `run!` calls it once for each window. For
  strong Landau damping with 8 modes on 32 × 4096 labels in `Float64`, a window of `h = 0.25`, one
  BLAS thread and Julia 1.13.5 on aarch64, five warm calls in one process allocate 126 MB each and
  take 0.21 to 0.52 s, garbage collection included. The solve of the same window takes 0.21 s. In
  a second run the five calls take 0.17 to 0.28 s, and the solve 0.22 s.
- **kind:** found late
- **found:** 2026-12-25, the review of the branch that adds `FlowMapIntegrator`; its spec accepts
  "several arrays of N × 4K numbers" for the singular value, once for each window after the solve
