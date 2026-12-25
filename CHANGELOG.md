# Release Notes

All notable changes to VlasovMethods.jl.

This package is pre-1.0, so *every* minor release is potentially breaking in the sense of
[SemVer](https://semver.org) for `0.x` versions. The sections below name what actually
changed, so that a compat-only bump can be told apart from a rename or a change in results.

This file was started on 2026-08-31 and holds the releases from `0.3.0` on. 5 versions were
released before it, the most recent `v0.2.1` (2023-12-04), and none of them are written up here:
the record of that history is `git log` and the tags. It is named as a gap rather than
reconstructed, because a changelog assembled after the fact loses exactly the reasoning that
makes it worth keeping. The 69 commits from `v0.2.1` to this file's first commit (`f26be8b`,
"Add shared git hooks and seed CHANGELOG", 2026-08-31) ship in `0.3.0` without a write-up of
their own, except for what they removed and narrowed, which is listed in full below against
`v0.2.1`: four exports leave `names(VlasovMethods)` and eight `[compat]` entries lost versions.

## [Unreleased]

### New Features

- **`FlowMapIntegrator`**`(f₀, labels, modes, tspan, tstep; substeps = 1, on_failure = :error)` is a
  method for the Vlasov–Poisson equation in one position and one velocity dimension that keeps the
  flow map itself: `f` at a window end is `f₀` at the inverse of a map that the potentials of the
  windows define. The scheme is a discretisation of Low's action, of order 4 in `tstep`. For the
  potential of a window the map of a characteristic is symplectic, and the whole update of the labels
  is symplectic where the field equation is solved to round-off. The energy is not conserved exactly.
  `run!(method)` takes no file. It throws an `ErrorException` for a window whose field equation is
  singular or does not converge; `on_failure = :warn` lets the second one pass, with a warning and a
  mark in the result. The labels have the charge 1 and the mass 1, in `Float32` or `Float64`; the
  method keeps a copy, with the positions, the velocities and the weights in the same type.
- **`FourierModes`**`(L, K)` is the space of the `K` lowest pairs of Fourier modes of the period `L`,
  in which `FlowMapIntegrator` looks for the potential.
- **`flow_map_labels`**`(f₀, modes, (v₁, v₂), nx, nv)` returns the labels of a `FlowMapIntegrator` on
  tensor nodes, as a `ParticleDistribution` with the weights `f₀ Δx Δv`. It needs at least `2K + 1`
  nodes in `x`.
- **`FlowMapSolution`** is the result of `run!` of a `FlowMapIntegrator`. `sol(t, x, v)` is `f` at a
  window end `t`. Its fields hold the potential, the first and the last labels, the energy and the
  momentum at each window end, and the residual, the iterations, the smallest singular value and the
  convergence of each window.
- **`SpaceTimePotential`** is the potential of a `FlowMapSolution`, of degree 1 in time in each window,
  with its coefficients in the basis of the `FourierModes`.
- **`WallProjectedBracket`** is an opt-in bracket of the spline 1D1V model, `bracket =
  WallProjectedBracket()` of `VlasovPoisson(::TensorSplineDistribution, ::Potential)`, which
  `GalerkinMidpoint` steps. It evaluates the cyclically averaged form on projected arguments,
  `T′(f, g, h) = T̄(P f, P g, P h)` with `P g = g - ℓ₁(g)` and `ℓ₁(g)` the x-mean of the average of
  the two wall traces of `g`. The mass, the energy `H` with the kinetic energy `v²/2` and the `L²`
  norm are conserved to the tolerance of the solve, also where `f` does not vanish at the ends of
  the velocity domain. The field does not depend on `energy_gauge`, and the velocity domain need not
  be symmetric. The bracket is not local in `x`, the term of order `‖ϕ‖ / (h_x h_v)` at the ends of
  the velocity domain remains, the momentum is not conserved in general, and the Jacobi identity is
  not claimed. `VlasovPoisson` with `bracket = WallProjectedBracket()` requires the clamped
  `Free()` velocity basis (`BSplineBasis`) and throws an `ArgumentError` for another velocity basis
  (such as `MSplineBasis` or `RecombinedBSplineBasis`). The spline `ParitySplitting` and
  `ParityMidpoint` throw an `ArgumentError` for a model with this bracket.
- **`CyclicBracket`** names the default bracket of the spline model, the cyclically averaged form
  `T̄`. Results of a model built without the keyword `bracket` do not change. `VlasovPoisson` has a
  new field `bracket` and a new last type parameter for it.
- **`invariants`**`(model, state)` returns `(; mass, momentum, energy, evolved_energy, l2, minimum)`
  of a state of the grid and of the spline 1D1V `VlasovPoisson` model, in the element type of the
  distribution (K294, for the full-order states). `energy` is the physical energy, and
  `evolved_energy` is that of the model's gauge, `H - (V²/2) M` with `ShiftedKineticEnergy()`: a run
  in that gauge keeps the second while the first changes with the mass. The state is the matrix of
  the distribution or a column of the dataset `z` of `run!`. The function is
  `GeometricBase.invariants` with new methods. GeometricBrackets exports another function of that
  name, so code that loads both packages with `using` writes `VlasovMethods.invariants` (K314).
  `coadjoint_invariants` of a 1D1V `CoadjointOrbitDistribution` takes the same names: it has the new
  fields `evolved_energy`, equal to `energy`, `l2`, the `L²` norm of the Wigner function, and
  `minimum`, its least value on the lattice of the basis, which takes `O(N³)` time per call. A state
  on `CoadjointSineBasis` has no field `minimum`. Its field order changes (see Breaking Changes).
- **`invariants`**`(field, Y)` returns the same six values and `discarded` of a low-rank state on a
  grid or a spline space, a `LowRankDistribution` or a `LowRankParityDistribution`, with `field` the
  workspace that `lowrank_step!` takes (K294, whose entry keeps the missing `run!` of the parity
  methods). The values come from the factors, without an `nx × nv` array. `energy` is the physical
  energy, and `evolved_energy` that of the gauge and of the velocity closure of `field`: with
  `BoundedVelocityClosure()` it leaves out the two end nodes of the velocity grid.
- **`discarded`** is a new field of `LowRankDistribution`: the `L²` norm of the part that the
  truncation of the last step dropped. A step whose `rmax` binds, such as that of
  `AugmentedBUG(1e-10; rmax = 4)`, now reports how much it dropped. It is zero after a step of `BUG`
  or `ProjectorSplitting`, and `NaN` after a step that skips its truncation because the core is not
  finite. For the `f⁻` of `LowRankParitySplitting`, truncated twice in a step, it is the sum of the
  two norms, an upper bound. A step that throws leaves it as it was. `run!` of a
  `LowRankIntegrator` writes it to the dataset `discarded`, zero at the initial time. No constructor
  takes it.
- **Two tests of the low-rank methods compare with the full-order model** and mark two open defects
  with `@test_broken`: the momentum that a step of `LowRankParityMidpoint` changes, from a state
  whose momentum is not zero (K303), and the wrong limit of `ImplicitMidpointSubsteps` with
  `projected = true` at a rank that does not resolve the solution (K302).

### Breaking Changes

- **Explicit coadjoint steppers drop pre-step rollback backups and inner-loop overflow guards,
  overflow exception types change on iterative steppers, subnormal/compensated arithmetic helpers
  are removed, and array `Bool` validation narrows to `eltype` checks (closes K215, K286; see
  Internal).**
  - **No rollback or `ErrorException` on phase overflow in explicit coadjoint steppers:**
    `coadjoint_step!` on `CoadjointFourierBasis`, `CoadjointSineBasis`,
    `CoadjointOrbitDistribution2D`, and `CoadjointOrbitDistribution3D`, and
    `coadjoint_maxwell_step!` on `CoadjointMaxwellState2D` and `CoadjointMaxwellState3D`, no
    longer keep pre-step backup arrays or guard inner-loop phases and orbitals with
    `ErrorException`. On extreme scales that overflow in plain `T` arithmetic, non-finite phase
    arguments throw `DomainError` from `cis`/`sincos` and arithmetic `Inf`/`NaN` values propagate
    directly into the state without restoring pre-step fields; only `O(1)` checks (`ωp²`, Yoshida
    substep weights, and cyclotron subcycle counts) still throw `ErrorException` before mutating
    state.
  - **Overflow exception type on 1D spline and 1D2V Vlasov–Maxwell steppers:** `coadjoint_step!`
    on `CoadjointSplineBasis` and 1D2V `coadjoint_maxwell_step!` keep their pre-step rollback
    backups and still restore the state on failure, but non-finite phase arguments now throw
    `DomainError` instead of `ErrorException`.
  - **Plain `T` arithmetic for Krylov right-hand sides and Landau weights:** 1D2V implicit
    `coadjoint_maxwell_step!` no longer rescales subnormal Krylov right-hand sides via `ldexp`,
    and `coadjoint_landau_distribution` (2D and 3D) forms orbital weights as plain `T` products
    (preserving `0` for clipped zero perpendicular modes in 2D), so subnormal or extreme scales
    can underflow or overflow in `T`.
  - **Large-flux `Float64` Landau gauge precision:** the 2D/3D Landau gauge factor `G_xy`
    evaluates phases in plain `Float64` with `rem2pi` rather than compensated double-double
    arithmetic, so `Float64` phase accuracy in `coadjoint_landau_distribution`,
    `coadjoint_landau_maxwell_state`, `coadjoint_invariants`, `coadjoint_maxwell_invariants`, and
    magnetic steps now loses precision at large flux quantum numbers `N_Φ` instead of remaining
    flux-independent.
  - **Narrowed `Bool` validation on public constructors and readouts:**
    `CoadjointOrbitDistribution2D`, `CoadjointOrbitDistribution3D`, `CoadjointMaxwellState2D`,
    `CoadjointMaxwellState3D`, `coadjoint_landau_distribution`, and `wigner_distribution` /
    `husimi_distribution` on `CoadjointMaxwellState` check only scalar `Bool` arguments and
    concrete `Bool` / `Complex{Bool}` array `eltype`s (`O(1)`) instead of scanning array elements
    or callable outputs; heterogeneous arrays containing `Bool` entries (such as `Real[true]`)
    and callables returning `Bool` now convert to `T` (or `Complex{T}`) instead of throwing
    `ArgumentError`.

- **`CoadjointLindbladCollision` takes the physical collision rate `ν`, and the keyword `γ` is gone
  (closes K295).** `CoadjointLindbladCollision(basis; ν, T_eq, rmax, rtol)` relaxes the mean momentum
  at `ν` and the kinetic energy above equilibrium at `2ν`, the rates of the Fokker–Planck operator
  `ν ∂_v(v f + T_eq ∂_v f)`, for every `ħ`. The field `γ` is `ν` too. There is no deprecated form:
  the keyword `γ` throws. `γ` was the rate of a single jump, so that a smaller `ħ` switched the
  collisions off. `ν = γ hv² / T_eq` with `hv = basis.hv` gives the old rate to leading order only.
  **The results of every run with collisions change**, for three reasons:

  - The jumps `n → n + 1` and back have the rates `B(x)` and `B(-x)` with `B(x) = x / (eˣ - 1)` and
    `x = (E[n + 1] - E[n]) / T_eq`, in place of `min(1, e⁻ˣ)` and `min(1, eˣ)`. The drag is then
    linear in the velocity.
  - The Kraus factors of each substep are `K₀ = (1 - h_s g)^(1/2)` and `K_j = √h_s L_j`
    (`j = 1, 2`), with substep length `h_s = h / m`, in place of factors normalised by
    `(1 + h g)^(-1/2)`. The discrete Gibbs state is a fixed point of the step to round-off for
    every `dt`; before, a step changed it by `O(γ dt)`.
  - A step takes `m = max(1, ⌈2 h max g⌉)` substeps of length `h_s = h / m` with
    `h = ν dt T_eq / hv²`, so a large step no longer saturates at one jump. A step that needs more
    than 100 000 substeps throws an `ArgumentError`; before, every step with a finite `γ dt` ran.
    `rtol` acts once, after the last substep. A `T_eq` so small that a jump rate overflows throws. A
    substep costs about as much as a step did: at rank 8 on 512 modes,
    `scripts/coadjoint_collision_cost.jl` measures 0.348 ms for a step with one substep and
    6.57 ms for one with 20 (Julia 1.13.5, Apple M4 Max, load average 27.9). At a fixed `ν dt` the
    number of substeps grows as `ħ⁻²`.

  Momentum rate relative to `ν`, for `ν = 0.1`, `T_eq = 1`, steps of 0.05 up to `t = 2`, from a
  Maxwellian with the drift 1 and a density mode of 10 %, `L = 4π`, `|v| ≤ 6`. The last column is
  from `scripts/coadjoint_collision_rates.jl`; the base column is the same run on `73e04ac9` with
  `γ = ν T_eq / hv²`, a keyword that the script does not pass:

  | `N` | `ħ` | base (`73e04ac9`) | this change |
  |--:|--:|--:|--:|
  | 32 | 0.75 | 0.766 | 0.979 |
  | 64 | 0.375 | 0.724 | 0.997 |
  | 128 | 0.1875 | 0.463 | 0.999 |

  The operator keeps the mass and the positivity, and the density up to `O(ħ²)`: the density mode
  `k` decays at the rate `ν ħ² k² / (16 T_eq)` on a lattice that the state does not fill to its
  edge, and faster at the edge. It keeps neither the momentum nor the energy. The collision step and
  the collisional Strang split have order one in time.

  A rank cap `rmax` must hold the Maxwellian at `T_eq`, because each substep cuts the state to
  `rmax` orbitals and the step restores the mass only. In the run of the table with `N = 64`,
  the cap 40 gives the momentum rate 0.991 `ν` and changes the density mode by 1.0e-4; the cap 16
  gives 0.565 `ν` and changes the density mode by 19 %.

- **`CoadjointLindbladCollision` removes its fields `L` and `F` and replaces them with `up` and
  `down`.** In place of dense `N × N` jump-operator matrices `L` and `F`, the operator now stores
  the `O(N)` jump-amplitude vectors `up` and `down` (without the factor `ν T_eq / hv²` of the rates)
  from each momentum to the next higher and next lower lattice momentum in the order of `basis.v`
  (see Performance). Code that accesses `coll.L` or `coll.F` must be updated to use `coll.up` and
  `coll.down`.

- **The Maxwell constructors read the initial profiles at the kinetic velocity `v = p - q A`
  (closes K299).** Four constructors read them at the canonical momentum `p` along the axes named
  here, and nothing throws for an old call with a potential that is not zero: **its state changes**.

  - `CoadjointMaxwellState(basis, f0, …)` passes `p₁ - q A1_bar` for `v₁`, on the Fourier and on the
    spline basis. It passed `p₁`. The argument `v₂ = p₂ - q A₂(x)` does not change.
  - `coadjoint_landau_maxwell_state` in 2D applies `F_perp` to the eigenvalues of the discrete
    kinetic Hamiltonian with the initial `A`.
  - `coadjoint_landau_maxwell_state` in 3D does the same at each `z` node, and applies `F_vz` to the
    discrete velocity along `z` with `A_z`.
  - `CoadjointMaxwellState3D(basis, fx, fy, fz, …)` passes `p - q A` to each factor.

  Each takes the `A` that the state stores, in 2D and 3D after the Coulomb-gauge projection. A
  Maxwellian of temperature 1 at rest with `q = -1` and `A1_bar = 1` has the mean velocity 0 and
  the kinetic energy 0.5 per mass along `x`; on the base (`a88cabbd`) it is a beam with the mean
  velocity 1 and the energy 1. A state with `A = 0` does not change. For the old state, pass
  `v -> f0(v + q A)` for a uniform `A`, or build the factors without `A` and pass their `U` and `Λ`
  to the direct constructor: with `CoadjointOrbitDistribution3D` for `fx`, `fy` and `fz`, and with
  `coadjoint_landau_distribution` for a Landau state.

  In 3D a potential that is not uniform, and for `coadjoint_landau_maxwell_state` every potential
  that is not zero, takes the singular value decomposition of a dense `N × N` complex matrix with
  `N = Nx Ny Nz`: 268 MB on 16³ and 17 GB on 32³ modes in `Float64`, in a time that grows as `N³`.

### Bug Fixes

- **A `LowRankParitySplitting` step that throws in its second `f⁻` substep leaves the state as it
  was.** The step put back only `f⁻`, and only after a throw in the `f⁺` step, so such a throw left
  the new factors of both parts. A step that throws in any substep now leaves both parts as they
  were.
- **A coadjoint state reports what its constructor dropped of `f₀` (closes K297).** Every coadjoint
  state has a new field `losses = (; rank, clipped, outside)`: the share of the trace that the rank
  cut drops, the share of the negative part of `f₀` on the lattice that is clipped to zero, and the
  share of `f₀` beyond the velocity lattice. Constructors that take separate factors
  (`CoadjointOrbitDistribution2D` separable, `CoadjointOrbitDistribution3D`,
  `CoadjointMaxwellState3D`, `coadjoint_landau_distribution`, `coadjoint_landau_maxwell_state`) clip
  each factor independently—joining per-factor shares `l` as `1 - ∏(1 - l)` on separable paths and
  treating any point with a negative factor as clipped on non-separable Maxwell paths—so two
  negative factors whose product is non-negative still clip to zero and report `clipped = 1`. Each
  constructor from a profile, `coadjoint_landau_distribution`, `coadjoint_landau_maxwell_state` and
  `coadjoint_guiding_center_distribution` included, logs one warning unless `rank ≤ 5e-3`,
  `clipped ≤ 5e-3` and `outside ≤ 1e-3`. Before, `rescale_mass = true` gave a truncated state the
  right mass, so nothing showed the loss. The factors `U` and `Λ` do not change. A state from
  given factors has three zeros, and the keyword `losses` of the constructors from factors passes
  on those of another state (accepting keys `(:rank, :clipped, :outside)` in any order with real
  values in `[0, 1]` in `T` or `NaN`, and throwing `ArgumentError` for other keys, `Bool`, or
  out-of-range values).

  **A constructor now calls `f₀` at velocities up to three times the edge of the lattice**, to find
  `outside`. An error that `f₀` throws there reaches the caller, and a `NaN` or `+Inf` there gives
  `outside = NaN` with the warning. The 2D and the 3D examples of the manual held 38 % and 12 % of
  the mass before the rescaling. They now take `rmax = 144` in 2D, and 8 × 6 × 6 modes with `ħ = 2`
  and `rmax = 96` in 3D, and hold more than 99 %.
- **The 3D Maxwell constructors test a potential against the velocity lattice alone.**
  `CoadjointMaxwellState3D` takes its separable path where the span of each component of `q A`, and
  `coadjoint_landau_maxwell_state` that of `coadjoint_landau_distribution` where each component
  itself, is at most `16 eps(T)` times the largest lattice velocity of its axis. They also compared
  `A` with a bound on the rounding error of its Coulomb-gauge projection. Without a projection that
  bound was `16 eps(T)` times the largest value of the component in the first constructor, and zero
  in the second. A potential between the two bounds now takes the path without the `N × N` factor;
  the ignored variation or velocity perturbation of `q A` is at the round-off of the velocity
  lattice, though an arbitrary profile with finer features can still change by `O(1)`.
- **The spline `GalerkinMidpoint` and `ParityMidpoint` stop at the round-off floor of their residual
  (closes K292).** The round-off of the residual grows with the mesh and the step, so with the
  default `tol` a run could stop with `MAXITERS` although its iterate was as good as the arithmetic
  allows: `GalerkinMidpoint` did so at the first step of `τ = 0.05` on 32 × 64 and 64 × 128 cubic
  splines. Each step now measures the noise `N` of the residual and stops at
  `‖F‖ ≤ max(tol ‖A‖, min(4N, √eps(T) ‖A‖))`, with `A` the coefficients of the state. The defaults
  of `tol` do not change, but `tol` is a lower limit of the stop and no longer the stop itself:
  where the floor is above it, a run that converged before can end a step at an earlier iterate, and
  `tol = 0` stops at the floor. The bound `√eps(T) ‖A‖` keeps a solve that fails an error. K315,
  K316 and K317 are the known cases in which a run with default arguments still stops with
  `MAXITERS`.
- **The GMRES of the spline `ParityMidpoint` builds one cycle of up to 100 vectors and does not
  restart after 30.** With the restart it stalled on 64 × 128 cubic splines in the unshifted gauge at
  `τ = 0.05`: with the default arguments a `Float64` run stopped with `MAXITERS` within 20 steps, and
  the evolved energy of a `Float32` run changed by more than 1000 `eps`. Without it both runs end, and
  the energy changes by at most 5 and 250 `eps`.
- **The spline `ParitySplitting` names its instability (closes K293 and K259).** The step is stable
  only while `τ ≤ 2/ρ`, with `ρ` the largest frequency of the field. Where a half step of `f⁻`
  leaves the `L²` norm of the state above 1.01 times that of the initial state and `τ` is above an
  estimate of the limit, `run!` throws an `ErrorException` with the growth, `tstep` and `2/ρ`. Before,
  such a run ended with a Stage 2 solve that "did not converge", or returned the grown state without
  an error; the second is now an error too. The estimate can be above the limit, so a step just above
  the limit can go unreported (K318). The `Float32` failure of K259 is this instability: its step of
  0.025 is above the limit of 0.0038.
- **Aligned constructor validation and shared the HDF5 `run!` loop across the five parity and
  Galerkin integrators (closes K130, K131).** Grid and spline `ParitySplitting` and
  `ParityMidpoint` and `GalerkinMidpoint` validate `tspan`, `tstep`, `tol` and `max_iterations`
  through one internal helper `_validate_time_solver_args` in `src/gridbased/parity.jl`, and
  `GalerkinMidpoint` accepts `tspan::Tuple` matching its docstring. All five constructors refuse
  `Bool` for every time-grid and solver argument, non-`Real` or wrong-length `tspan`, `tspan` that
  is non-finite or backward after conversion to the distribution's element type `T`, non-finite or
  negative `tol` in `T`, and `max_iterations` outside `0:typemax(Int32)` with `ArgumentError`, and
  check `GeometricIntegrators.TimeSeries(t₀, t₁, τ)` at construction (`InexactError` on step-count
  overflow). All five `run!` methods delegate HDF5 file opening, `"z"` and `"t"` dataset creation,
  time stepping and `finally close(h5)` cleanup to one internal helper `_run_h5_trajectory!`,
  updating `model.distribution` only after it returns; no public name changes, and `run!` outputs
  for valid inputs stay bitwise equal to `a2446e00` in `Float32` and `Float64`.

- **The default collision frequency `ν` is one in the element type of the distribution.** The
  constructors `Landau` and `MetriplecticLenardBernstein` of particles and of pure B-splines,
  `PairwiseLandau`, `LenardBernstein`, `ConservativeLenardBernstein` and
  `RescaledConservativeLenardBernstein` default `ν` to `one(eltype(distribution))` in place of the
  literal `1.0`. A model of a `Float32` distribution built without `ν` holds `ν::Float32`, not
  `ν::Float64`, so its type parameter of `ν` changes. The default is exactly one, so the results
  do not change: `test/models/collision_frequency.jl` asserts that the vector field of each
  particle model and a discrete gradient step of `PairwiseLandau` are bitwise equal with the
  default and with `ν = 1.0`, in `Float32` and `Float64`. An explicit `ν` keeps its own type.

- **`CoadjointLindbladCollision` keeps the spatial density.** Its jump operators were split at
  `v = 0`, which destroyed the coherences between positive and negative velocities, and with them
  the density. The operator now has two jump operators instead of four: one with every jump
  `v_{n+1} → v_n` and one with every jump `v_n → v_{n+1}`. This fix alone does not change the
  amplitudes, and so not the evolution of the momentum distribution; the entry on the rate `ν` under
  Breaking Changes does, and its keyword replaces the `γ` below. For a drifting Maxwellian with a
  density perturbation of 10 %, `L = 4π`, a lattice of `|v| ≤ 6`, `γ = 0.1 / hv²` and 100 collision
  steps of 0.02, the relative loss of the density mode is

  | `N` | `ħ` | base (`e87188ab`) | this change |
  |--:|--:|--:|--:|
  | 32 | 0.75 | 0.170 | 2.3e-3 |
  | 64 | 0.375 | 0.203 | 6.4e-4 |
  | 128 | 0.1875 | 0.192 | 1.2e-4 |

  Results of runs with collisions and a density that depends on `x` change. Collisions alone no
  longer carry such a state to the uniform Gibbs state in the relaxation time of its momentum
  distribution. At a fixed relaxation rate the density decays at a rate of `O(ħ²)`, as long as the
  state does not reach the edge of the momentum lattice. At the edge the density is lost faster.

- **The orbitals of a collision step stay orthonormal to round-off (closes K313).**
  `coadjoint_collision_step!` takes the eigenpairs of the new state from LAPACK's divide-and-conquer
  driver `?heevd` in place of `?heevr`, whose eigenvectors for a cluster of eigenvalues near zero
  lose orthogonality in rare steps. Over 64 runs of 4000 steps on 16 modes, from a plane wave at
  `T_eq = 0.05` with starts that differ by round-off, the largest `opnorm(Uᴴ U - I)` falls from
  14333 to 26 `eps(Float32)`.

- **The `SplittingMethod` of `VlasovWithExternalFields` has order two for a field that depends on
  time.** Both half Boris pushes of a step read the field at the start of the step, which made the
  method first order for such a field. They now read it at the middle of the step. For
  `E = cos(t) x̂` and `B = 0`, the error of the velocity at `t = 2` with steps of 0.1, 0.05 and
  0.025 falls from 7.0e-2, 3.5e-2 and 1.8e-2 to 3.8e-4, 9.5e-5 and 2.4e-5. Runs in a field that is
  constant in time do not change.

### Breaking Changes

- **1D1V `coadjoint_invariants` reorders its returned `NamedTuple` fields (see New Features).**
  The order of the fields is now `mass`, `momentum`, `energy`, `evolved_energy`, `l2`, `minimum`,
  `energy_kinetic`, `energy_potential`, `purity_casimir` (without `minimum` on
  `CoadjointSineBasis`), so code that destructures the result by position breaks; access by name does
  not.

- **`CoadjointLindbladCollision` removes its fields `L` and `F` and replaces them with `up` and
  `down`.** In place of dense `N × N` jump-operator matrices `L` and `F`, the operator now stores
  the `O(N)` jump-amplitude vectors `up` and `down` (without the rate `γ`) from each momentum to
  the next higher and next lower lattice momentum in the order of `basis.v` (see Performance).
  Code that accesses `coll.L` or `coll.F` must be updated to use `coll.up` and `coll.down`.

- **`rank` of `coadjoint_magnetic_hbar` is the rank of the 2D2V state (K298).** It is the number of
  orbitals of a 2D2V state, or of the perpendicular part of a 3D3V state, and the target is
  `ħ = √(Lx Ly) V_eff / (π √rank)`. The target was `min(Lx, Ly) V_eff / (π rank)`, the formula of
  one dimension, in which `rank` is the number of modes per axis. A call that passed the modes per
  axis `n` passes `n^2`. For `Lx ≠ Ly` the target uses `√(Lx Ly)` in place of `min(Lx, Ly)`, so `ħ`
  changes there also with `n^2`. Nothing throws for an old call: it returns an `ħ` that is larger by
  about `√rank` for `Lx = Ly`. A Maxwellian of temperature 1 on `Lx = Ly = 4π` with `V_eff = 4`,
  `rank = 64` and 64 orbitals on 8 × 8 modes holds 99.97 % of its mass, against 14.6 % on the base
  (`60b85a9d`).

### Performance

- **A collision step of the coadjoint-orbit method costs `O(N log N)` at a fixed rank cap `rmax`
  and bounded input rank `r`, not `O(N³)` (the part of K295 on the cost).**
  `coadjoint_collision_step!` applies the jumps as shifts of the momentum
  lattice to the orbitals and takes the eigenpairs of the new state from a QR decomposition of an
  `N × 3r` factor (padded to `3 rmax` in the preallocated workspace when `r ≤ rmax`) and an
  eigenproblem of size `min(N, 3r)` (or `min(N, 3 rmax)` when `r ≤ rmax`), in place of dense
  `N × N` products and an `N × N` eigenproblem. Thus the `O(N log N)` cost of a step with one
  substep holds when the input rank `r` is also bounded (such as `r ≤ rmax`, including every step
  after recompression to `rmax`), whereas an input with `r > rmax` allocates temporary buffers of
  size `O(N r)` and costs `O(N r log N + N r²)`. This rewrite alone, without the rate `ν` and the
  substeps under Breaking Changes and the driver `?heevd` under Bug Fixes, keeps the Kraus channel,
  the rank cap, the cutoff `rtol` and the rescaling to the mass: over the runs of its testset "The
  step is the dense channel", the new state of base and head differs from that of a dense channel by
  at most `300 eps(T)` in the operator norm, relative to the norm of the state. The eigenvectors can
  differ by a phase, or by a rotation in a degenerate eigenspace. `CoadjointLindbladCollision`
  stores those `O(N)` shift amplitudes in `up` and `down` rather than dense jump matrices (see
  Breaking Changes).
  With `scripts/coadjoint_collision_cost.jl` (`Float64`, `ħ = 0.375`, minimum of 20 warm steps, one
  BLAS thread, Julia 1.13.5, Apple M4 Max, load average 44.4 on the base `60b85a9d` and 27.9 on the
  head):

  | `N` | rank | base time | head time | base held | head held | collisionless step (head) |
  |--:|--:|--:|--:|--:|--:|--:|
  | 64 | 8 | 0.441 ms | 0.0703 ms | 0.743 MB | 0.103 MB | 0.00338 ms |
  | 128 | 8 | 2.10 ms | 0.106 ms | 2.79 MB | 0.161 MB | 0.00733 ms |
  | 256 | 8 | 12.4 ms | 0.183 ms | 10.8 MB | 0.277 MB | 0.0171 ms |
  | 512 | 8 | 92.6 ms | 0.348 ms | 42.6 MB | 0.508 MB | 0.0354 ms |
  | 4096 | 8 | not run | 2.66 ms | not run | 3.75 MB | 0.387 ms |
  | 64 | 64 | 0.716 ms | 0.830 ms | 0.916 MB | 0.838 MB | 0.0198 ms |
  | 128 | 128 | 4.83 ms | 5.61 ms | 3.53 MB | 3.18 MB | 0.175 ms |

  At full rank, the default `rmax`, a step stays `O(N³)` and is slower than on the base, by 16 %
  here. A warm step at rank `rmax` allocates 0 bytes in every row. The times depend on the
  load of the machine.

- **`coadjoint_collision_step!` takes the weights relative to the largest one (closes K220).** A
  state whose weights sum to more than `floatmax(T)` no longer throws, as long as each new weight
  is finite. The step still throws an `ErrorException` and leaves the state unchanged where a new
  weight exceeds `floatmax(T)`, with a new message. A positive mass whose largest weight is below
  `floatmin(T)` throws, also where the sum of the weights is above `floatmin(T)`.

- **The grid `ParityMidpoint` and `ParitySplitting` steps reuse one GeometricSolvers solver per
  run.** `_grid_parity_midpoint_buffers` and `_parity_buffers` build one
  `GeometricSolvers.NonlinearSolver` with `GeometricSolvers.init`, and `_grid_parity_midpoint_step`
  and `_parity_fplus_step` solve with `GeometricSolvers.solve!` on that solver, passing each
  step's data in `p` and its `Options` per call. `_parity_fplus_step` returns a copy so that a
  later solve does not overwrite `f⁺`, and `_grid_parity_midpoint_step` still resets `x_c` to `NaN`
  at each step. A step called without buffers builds its own buffers and solver as before, and no
  public name or signature changes. On `scripts/grid_parity_allocations.jl` (64 × 128 grid,
  `Float64`, `tstep = 0.05`, minimum bytes over 3 calls after warm-up and lower median of 20 calls
  after `GC.gc()`, Julia 1.13.5, GeometricSolvers 0.1.10, `check_bounds = 0`, load average
  `[9.9, 12.2, 9.3]` on base `624a8a6f` and `[8.3, 7.3, 7.7]` on the head), every step state is
  bitwise equal to `624a8a6f`:

  | step (`run!` buffers) | base (`624a8a6f`) bytes | head bytes | base median | head median |
  |:--|--:|--:|--:|--:|
  | `ParityMidpoint` | 1.66 MB | 0.30 MB (295 536 B) | 1.66 ms | 1.62 ms |
  | `ParitySplitting` | 2.91 MB | 0.20 MB (196 800 B) | 0.36 ms | 0.32 ms |

  The bytes are firm; the times depend on the load of the machine.

### Internal

- **The package allows GeometricIntegrators 0.22**: `GeometricIntegrators = "0.21"` becomes
  `"0.21, 0.22"`. The breaking changes of 0.22 are in its VPRK and projection methods, which this
  package does not use, so no code changes.
- **Removed non-coadjoint dead-edge guards across parity, low-rank spline, Landau, and plotting
  paths (closes K155).** No public export or method signature changes.
  - **Parity round-off floor and midpoint check:** `_parity_roundoff_floor` returns the unscaled
    `4 * eps(T) * norm(A)` and `4 * eps(T) * norm(A .+ B)` without `ldexp`/`exponent` overflow
    rescaling, `_parity_max_component` is removed, and `_parity_midpoint_check` and
    `_parity_midpoint` (`max_iterations == 0`) reject any non-finite residual, increment, or
    `abs_floor` directly without rescaling.
  - **Low-rank spline factorisation:** `LowRankDistribution(::SplineFactorSpace, F, r)` factorises
    `f` directly without the extra `(Ux * f) * Uv'` norm check, `ldexp` rescaling, or `rmul!(S, s)`
    (K319). This removes the underflow of small fixed-mode columns that caused K155.
  - **Landau empty-particle solver:** `_stacked_solver` allocates `zeros(T, (M, 2N))` directly
    rather than a dummy 1-column matrix, so constructing `Landau` on zero particles throws
    `ArgumentError` from `GeometricSolvers.LinearProblem`.
  - **Makie log-axis fallback and `Bool` checks:** `_log_axis` in `VlasovMethodsMakieExt` places
    an all-zero series at `max(T(1e-17), floatmin(T))` when no positive value exists on the axis
    (keeping `T(1e-17)` for `Float32`/`Float64` while keeping `Float16` positive),
    `_flat_log_limits!` is removed (K320), and `_vec_f64` and `_mat_f64` call `_check_not_bool`,
    checking `eltype(v) === Bool || (Bool <: eltype(v) && any(x -> x isa Bool, v))` so concrete
    numeric arrays incur no runtime scan while `Bool` elements in abstract-element-type arrays
    remain rejected.
- **Removed dead-edge hot-loop guards, explicit-only rollback backups, subnormal/compensated
  helpers, and per-element `Bool` scans from `src/coadjoint/` (closes K215, K286; see Breaking
  Changes).**
  - Removed `_throw_orbital_overflow_3d` and its three per-substep `all(isfinite, U)` scans in
    `src/coadjoint/distribution_3d.jl`, `_throw_phase_overflow`, `_throw_maxwell_phase_overflow`,
    inner-loop `isfinite` guards across `src/coadjoint/`, and the end-of-step `all(isfinite,
    st.U)` scans in `maxwell_2d.jl` and `maxwell_3d.jl`, keeping outer Picard/Krylov checks, the
    algebraic `hypot` dispersion fallback in 2D and 3D Maxwell, and `O(1)` cyclotron subcycle
    checks.
  - Removed pre-step backup arrays and rollback copies from the purely explicit workspaces
    (`_FourierWorkspaceData`, `_SineWorkspaceData`, `_Fourier2DWorkspaceData`,
    `_Fourier3DWorkspaceData`, `_MaxwellFourier2DWorkspaceData`, `_Fourier3DMaxwellWorkspaceData`),
    while keeping rollback backups in the iterative 1D spline stepper (`C_backup` in
    `integrator.jl`), 1D2V Vlasov–Maxwell (`maxwell_integrator.jl`), and 1D Strang collisions
    (`collisions.jl`).
  - Removed `_maxwell_ldexp!` in `maxwell_integrator.jl`, `_scaled_prod` and compensated
    double-double helpers (`_two_diff`, `_two_prod`) in `magnetic.jl`, and `_has_bool_numeric_entry`
    / `_has_bool_real_entry` and per-element `isa Bool` scans across `src/coadjoint/`.
  - Physical `B0 == 0` runs remain bit-for-bit equal to `a88cabbd` in `Float32` and `Float64`, and
    warm steps keep 0 B allocations.

- **Unified test-suite allocation assertions onto a shared multi-sample `min_allocated` barrier
  (closes K291).** Added `test/helpers/allocations.jl` defining `min_allocated` (minimum of 5 warm
  `@allocated` readings after one warm-up call) and updated `test/helpers/allocation_barriers.jl`,
  `test/helpers/external_fields.jl`, `test/helpers/reference_lowrank_path.jl` and all allocation
  test files so every allocation assertion reads through `min_allocated`, eliminating bare
  `@allocated` calls inside `@test` and single-reading flakiness while preserving existing
  `check_bounds` and `code_coverage` guards and positive controls.

- **The reference tests of the low-rank steps compare states, not singular vectors.** The twelve
  comparisons of stepped factors in `parity.jl`, `bug.jl`, `spline_bug.jl`, `spline_parity.jl` and
  `projector_splitting.jl` of `test/lowrank/` allowed `8 eps(T)` for each factor, but round-off
  turns the factors of small weights by far more, and those of `parity.jl` failed in some CI runs.
  They now compare the ranks exactly and the state `X S Vᵀ` to a stated multiple of `eps(T)`, and
  check that the factors are orthonormal. `scripts/lowrank_reference_roundoff.jl` prints the
  measured differences behind the bounds.
  - A new test perturbs the start of three weighted parity steps by `eps(T)`: the factors move by
    more than `1000 eps(T)` and the state stays within `16 eps(T)`.
  - The cases of `bug.jl` on 16 × 64 nodes at `r = 4` start from a profile of rank 4. Their former
    start had the exact rank 1, so round-off fixed the bases that the step augments.
  - The test of the weighted truncation on two velocity sides in `spline_parity.jl` compares the
    product of the factors in the same way, to `64 eps(T)`.
  - The field comparisons of `check_parity_blocks` allow `256 eps(T)`, and the states of the
    `:gmres` steps in `parity.jl` `32 eps(T)`, in place of `8 eps(T)`.
  - No code of the package changes.

- **Merged adjacent exact coadjoint-orbit flows at Yoshida order-4 junctions and inside magnetic
  cyclotron subcycles.**
  - In 1D Vlasov–Poisson (`CoadjointFourierBasis` and `CoadjointSineBasis`), order-4 Yoshida
    merges the two adjacent junction potential kicks into single `_potential_kick!` calls of
    `(w1 + w0) * τ_T / 2` (4 solves and 4 kicks per step, down from 6 kicks), while keeping
    `_strang_substep!` callable with its 5/6-argument signature and leaving order-2 steps and
    both 1D spline (`CoadjointSplineBasis`) orders bitwise equal to `169bf731`.
  - In 2D and 3D Vlasov–Poisson (`B0 == 0`), order-4 Yoshida merges the two adjacent junction
    kinetic FFT steps into single calls of `(w1 + w0) * τ_T / 2` (4 kinetic steps per order-4
    step, down from 6), leaving order-2 `B0 == 0` bitwise equal to `169bf731`. With `B0 ≠ 0`,
    the outer O(τ³) magnetic kinetic substeps stay unmerged across Yoshida junctions (K210),
    while the interior `1:nsub` loop merges adjacent `x_shear(τ_x) ∘ x_shear(τ_x)` into
    `x_shear(2 * τ_x)` (`nsub + 1` x-shears instead of `2 * nsub`; zero interior calls when
    `nsub == 1`).
  - In 1D2V Vlasov–Maxwell across all four branches (Fourier/spline × explicit/implicit),
    order-4 Yoshida merges the two adjacent junction electromagnetic rotations into single
    `_maxwell_step_EM!` calls of `(w1 + w0) * τ_T / 2` (4 EM calls per step, down from 6),
    preserving `reuse_potential = true` across the merged EM step on the explicit Fourier branch
    and keeping order-2 steps bitwise equal to `169bf731`.
  - In 2D and 3D Vlasov–Maxwell (`B0 == 0` and `B0 ≠ 0`), order-4 Yoshida commutes the disjoint
    `phi` and `EM` flows at each junction into one merged `phi` and one merged `EM` call of
    `(w1 + w0) * τ_T / 2` (4 solves, 4 kicks, and 4 EM calls per step, down from 6 kicks and 6
    EM calls), leaving order-2 `B0 == 0` bitwise equal to `169bf731`. With `B0 ≠ 0` (orders 2
    and 4), each `1:n_cyc` cyclotron loop merges interior `x(δ/2) ∘ x(δ/2)` into `x(δ)`
    (`n_cyc + 1` x-sweeps in 2D and `2 * (n_cyc + 1)` across the two loops around `z` in 3D;
    zero interior calls when `n_cyc == 1`).
  - No public name or signature changes. Across all 58 fixtures of
    `scripts/coadjoint_merge_cost.jl` against an export of `169bf731` (cold processes, Julia
    1.13.5, 1 BLAS thread, `--check-bounds=auto`, load average `[6.2, 11.4, 19.1]` on base and
    `[6.4, 12.3, 19.8]` on head), all 22 `bitwise/` controls match `169bf731` bit for bit, all 36
    `bound/` merged paths agree within `100.09 eps(T)` relative Frobenius norm per state array
    (bound `256 eps(T)`), and every warm step allocates `0` bytes. Representative warm-step
    bytes (minimum of 5 warm steps) and medians of 20 warm steps after `GC.gc()`:

    | fixture | base (`169bf731`) bytes | head bytes | base median | head median |
    |:--|--:|--:|--:|--:|
    | `bound/2d_vp_o4_F32` / `_F64` | 0 / 0 | 0 / 0 | 0.0042 / 0.0049 ms | 0.0033 / 0.0038 ms |
    | `bound/2d_vp_o4_B0_F32` / `_F64` | 0 / 0 | 0 / 0 | 0.0314 / 0.0431 ms | 0.0262 / 0.0350 ms |
    | `bound/3d_vp_o4_F32` / `_F64` | 0 / 0 | 0 / 0 | 0.0111 / 0.0110 ms | 0.0086 / 0.0087 ms |
    | `bound/3d_vp_o4_B0_F32` / `_F64` | 0 / 0 | 0 / 0 | 0.1061 / 0.1285 ms | 0.0864 / 0.1072 ms |
    | `bound/1d_vm_fourier_o4_explicit_F32` / `_F64` | 0 / 0 | 0 / 0 | 0.0101 / 0.0119 ms | 0.0096 / 0.0115 ms |
    | `bound/2d_vm_o4_F32` / `_F64` | 0 / 0 | 0 / 0 | 0.0148 / 0.0179 ms | 0.0134 / 0.0165 ms |
    | `bound/2d_vm_o4_B0_F32` / `_F64` | 0 / 0 | 0 / 0 | 0.0434 / 0.0513 ms | 0.0336 / 0.0402 ms |
    | `bound/3d_vm_o4_F32` / `_F64` | 0 / 0 | 0 / 0 | 0.0511 / 0.0599 ms | 0.0452 / 0.0536 ms |
    | `bound/3d_vm_o4_B0_F32` / `_F64` | 0 / 0 | 0 / 0 | 0.2857 / 0.3421 ms | 0.2359 / 0.2704 ms |

    The bytes are firm; the times depend on the load of the machine.

- **`test/quality/explicit_imports.jl` uses `test_explicit_imports` for the package and all four
  extensions.** Replaced the standalone `check_*` calls on `VlasovMethods`,
  `MultiModalAutoEncoderExt` and `VlasovMethodsMakieExt` with `test_explicit_imports` calls, and
  added `VlasovMethodsElectromagneticFieldsExt` and `VlasovMethodsHNNExt` so all four extensions
  run all seven ExplicitImports checks.

- **Vectorised `GalerkinMidpoint` quadrature and midpoint updates to reduce coverage-counter
  overhead.** `_spline_potential!`, `_fill_hamiltonian_kinetic!`, `_contract_averaged_bracket!`,
  `_midpoint_residual!`, and `_midpoint_jvp!` in `src/splinebased/vlasov_poisson_1d1v.jl` replace
  explicit scalar `for` loops with in-place `@.` broadcasts on the `Qx × Qv` quadrature and `nx`
  potential arrays (eliminating per-element coverage counters in `src/`) and `map!` on the
  `nx × nv` coefficient vectors (whose inline closures remain coverage-instrumented per element at
  ~1% timing share under coverage and keep `0 B` allocations). `_GalerkinMidpointWorkspace.hfv` and
  the third tuple element of `_midpoint_cache` store the velocity quadrature nodes as
  `LinearAlgebra.Transpose{T, Vector{T}}` (`transpose(collect(T, v_nodes))`) instead of a
  `1 × Qv` `Matrix{T}`, avoiding runtime singleton-axis handling in `Base.Broadcast.extrude` and
  restoring SIMD vectorisation on `ws.G00` and `_midpoint_residual!`'s `ws.G10`. Against
  `09dc69c2`, outputs are bitwise identical (`sha256` match) in `Float32` and `Float64` for
  `_midpoint_residual!`, `_midpoint_jvp!` (hit and miss), and 5-step `run!`, and warm evaluations
  allocate `0 B` (`--code-coverage=none`, `--check-bounds=auto`) across all four `galerkin`
  fixtures. Cold A/B timings against `09dc69c2` (Julia `1.13.5`, `BLAS.set_num_threads(1)`,
  `--check-bounds=auto`, resolved `GeometricBase 0.15.7`, `GeometricSolvers 0.1.10`,
  `PoissonSolvers 0.12.1`, `SimpleSplines 0.9.0`, median of 15 calls for
  `_midpoint_residual!`/`_midpoint_jvp!` and 5 calls for `_midpoint_step!`, host load average
  `9–39` with concurrent Julia jobs; 1 cold run each under `--code-coverage=@src` and 2 under
  `--code-coverage=none`):

  | fixture | `--code-coverage=@src` `_midpoint_jvp!` | `--code-coverage=@src` `_midpoint_step!` | `--code-coverage=none` `_midpoint_residual!` | `--code-coverage=none` `_midpoint_jvp!` |
  |:--|:--|:--|:--|:--|
  | `16×100 Float64` | `0.980 → 0.347 ms` (2.8×) | `46.347 → 15.832 ms` (2.9×) | `0.264/0.265 → 0.282/0.280 ms` (+6%) | `0.293/0.296 → 0.345/0.344 ms` (+16–18%) |
  | `16×100 Float32` | `0.894 → 0.298 ms` (3.0×) | `12.231 → 3.966 ms` (3.1×) | `0.199/0.199 → 0.215/0.213 ms` (+7–8%) | `0.212/0.216 → 0.285/0.283 ms` (+31–34%) |
  | `64×128 Float64` | `5.027 → 1.773 ms` (2.8×) | `1328.865 → 445.042 ms` (3.0×) | `1.367/1.392 → 1.419/1.436 ms` (+3–4%) | `1.488/1.507 → 1.760/1.786 ms` (+18–19%) |
  | `64×128 Float32` | `4.569 → 1.441 ms` (3.2×) | `412.448 → 132.170 ms` (3.1×) | `0.971/0.986 → 1.013/1.029 ms` (+4%) | `1.023/1.025 → 1.425/1.415 ms` (+38–39%) |

  Under `--code-coverage=none`, `_midpoint_step!` slows by `+14–17%` (`Float64`) and `+29–34%`
  (`Float32`).

- **Dead internal helpers and unused workspace fields removed, `size(::CollisionTensor)` made
  type-stable (K28, partial), and moment projections tested.** Removed the uncalled internal
  helpers `compute_f_densities` and `compute_df_densities`, the uncalled two-argument method
  `ReducedCollisionTensor(t, Pi)`, and the four write-only workspace fields
  `_FourierWorkspaceData.ρ`, `_SplineWorkspaceData.rhs_pois`, `_MaxwellFourierWorkspaceData.n`
  and `_MaxwellSplineWorkspaceData.rhs_pois` together with their allocations and stores.
  `Base.size(ct::CollisionTensor)` now returns `(n, n, n)` with `n = ct.nx * ct.nv`, so it infers
  `NTuple{3, Int}` instead of `Tuple{Vararg{Int}}` (closing the `size` part of K28; the rest of
  K28 stays open), and the redundant two-argument `Base.size(ct::CollisionTensor, i)` method is
  removed so `size(ct, i)` uses Base's `AbstractArray` fallback (`BoundsError` for integer `i ≤ 0`
  instead of `1`, and `InexactError` for fractional `i` instead of `n` on `[1, 3]` or `1` outside).
  The four coadjoint density/potential paths produce bitwise identical potentials
  against `cfc0d60b` in `Float32` and `Float64`. Added `test/projections/moment_projections.jl`
  covering `projection_density`, `projection_momentum`, `projection_second_moment` and
  `projection(::Function, ::SplineDistribution, ::AbstractArray; isDerivative)` in `Float32` and
  `Float64`. No exported or `public` name or signature changes.

- **Sparse post-loop contractions for `Landau` collision matrix assembly and test-suite runtime
  trims.**
  - `compute_L!` in `src/models/landau.jl` and `_assemble_spline_landau_L_scaled!` in
    `src/splinebased/metriplectic_landau.jl` accumulate the four `Q × M` intermediates
    (`XUt::NTuple{4, Matrix{T}}`) across row blocks using the sparse `Xc` loop, perform the four
    `transpose!(XU, XUt[idx])` and sparse `Xd` contractions once after the block loop instead of
    per block, and keep the sparse diagonal outer-product loop; `_assemble_spline_landau_L_scaled!`
    also sums `A11`/`A12`/`A22` inside the row-block kernel loop to eliminate its duplicate `Q²`
    sweep (`compute_L!` already used a single sweep on `cfc0d60b`). Both allocate 0 B (`Float32`
    and `Float64`, plus `ForwardDiff.Dual{Nothing, Float64, 2}` for
    `_assemble_spline_landau_L_scaled!`), and cold `--check-bounds=auto` `BLAS=1` timings improve
    over `origin/main` (`cfc0d60b`): `2.847 → 2.079 ms` (`8×8`, `p = 2`) and
    `75.959 → 41.761 ms` (`16×16`, `p = 2`) for `compute_L!`, and `2.783 → 2.160 ms` (`8×8`,
    `p = 2`) and `77.306 → 42.068 ms` (`16×16`, `p = 2`) for `_assemble_spline_landau_L_scaled!`.
  - `test/integration/landau_solver.jl` uses a `4×4` quadratic mesh for API, logging, rollback,
    refusal, Hermite-order, and allocation checks while keeping the `8×8` cubic fixture for
    conservation and entropy-dissipation runs.
  - Trimmed redundant control work in `test/hnn.jl` (`epochs = 1` for the step-size control),
    `test/verification/time_marching.jl` (`10⁵`-step horizon for the `k = 1` truncation control),
    and `test/splinebased/metriplectic_collisions.jl` (Kronecker 1D `BigFloat` mass solves).
  - Moved `test/verification/lowrank_parity.jl` from `slow` to `verification` and split `Float32`
    out of `test/verification/projector_splitting_rates.jl` into
    `test/verification/projector_splitting_rates_float32.jl` in `test/runtests.jl`.

- **Preallocated `GalerkinMidpoint` workspace and split `Float32` spline Galerkin rate tests.**
  - `src/splinebased/vlasov_poisson_1d1v.jl` introduces `_GalerkinMidpointWorkspace`, allocated once
    in `run!` alongside a single initialized `GeometricSolvers.Newton` + `GMRES` solver and
    `KroneckerMassWorkspace`, replacing per-evaluation quadrature, bracket, Poisson, and mass-solve
    allocations across all steps.
  - `_midpoint_jvp!` caches midpoint field evaluations `(f̄, f̄x, f̄v)` alongside `h̄`, specializes the
    `kinetic == false` potential-only Hamiltonian `hW` as 1D x-vectors, and fuses both averaged
    brackets into one `(G00, G01, G10)` contraction pass.
  - Split `Float32` out of `test/verification/spline_galerkin_landau_rates.jl` and
    `test/verification/spline_galerkin_two_stream_rates.jl` into
    `spline_galerkin_landau_rates_float32.jl` and `spline_galerkin_two_stream_rates_float32.jl` for
    balanced parallel test execution.
  - Five-argument `mul!` accumulation and bracket fusion move numerical outputs by round-off
    against `624a8a6f` (cold-process Julia 1.13.5, `BLAS.set_num_threads(1)`,
    `--check-bounds=auto`): on the seeded pedestal fixture of
    `test/splinebased/vlasov_poisson_1d1v.jl`, `_midpoint_residual!` differs by `9.63 eps(Float64)`
    / `6.76 eps(Float32)` and `_midpoint_jvp!` by `5.51 eps(Float64)` / `5.58 eps(Float32)`, and
    on the 3-step Landau solve accepted coefficients differ by `1.66 eps(Float64)` /
    `1.67 eps(Float32)` (relative L2 norm); cached vs uncached evaluations and reused-solver vs
    per-step solves are bitwise identical.

- **BLAS-backed grid low-rank fields, hoisted Gram products, and direct block slices.** The
  periodic and bounded K-, L-, and S-fields of `LowRankFields1D1V` now form shifted Gram matrices
  and apply them through `mul!` on workspace scratch arrays (and the midpoint projector-splitting
  field helpers do the same on local buffers) instead of scalar triple loops, hoist `M0(ev)` and
  `N0(ex)` outside the 9-pair Arakawa loop, and compute block field slices directly without
  forming the full field. Results agree with the dense and reference evaluations within
  `8 eps(T)` of the term scale, warm `LowRankFields1D1V` evaluations remain zero-allocation, and
  coverage-instrumented runs avoid per-iteration scalar counter overhead.

- **`compute_L!` of `Landau` sweeps the grid pairs once, a Gonzalez step evaluates
  `S_h(vⁿ)` once, and the particle entropy allocates nothing.** The row-block sweep of
  the coupled term of `compute_L!` also sums `A^{cd}_a = Σ_b s_b U^{cd}_{ab}`, in the order over
  `b` of before, so the `Q²` kernel evaluations are paid once instead of twice; the sums are
  bitwise the same, and `𝕃` moves by round-off, because the first term is now added after the
  second: against `775e1c40`, by at most `83 eps(T) max|𝕃|` on the cubic fixture of
  `test/models/landau.jl` (`Q = 1600`) and `5 eps(T) max|𝕃|` on its linear fixture (`Q = 36`),
  for `γ = -3` and `0` in `Float32` and `Float64`. The residual of `discrete_gradient_step!`
  and of the `CollisionIntegrator` step with the `GonzalezGradient` takes `S_h(vⁿ)` at its
  first evaluation and reuses it in every later residual, in every member of a `Fallback` and
  in the dual branch, where `entropy_value` returns the element type of the state, as every
  model of the package does; the accepted state is bitwise that of before, and the public
  `discrete_gradient!` keeps its signature and result.
  `CollisionEntropy` evaluates the spline into one buffer per axis instead of one per node. The
  buffers take the type of the point evaluation `sdist.spline(v)`, the promotion that
  SimpleSplines gives to the basis, the coefficients and the node, and the node is not rounded,
  so the value is bitwise that of before, also for a basis and coefficients of different element
  types. The `entropy_value` of `PairwiseLandau` and of the particle
  `MetriplecticLenardBernstein` passes the buffer of its cache where the buffer, the
  coefficients and the nodes have one element type, and takes buffers of its own otherwise, as
  for a `Float32` state on a `Float64` model. `scripts/landau_assembly_cost.jl` measures
  `compute_L!`, `entropy_value` and a Gonzalez step on the pairwise fixture (144 particles,
  quadratic splines on 8 × 8 cells, `Q = 576`, `Float64`), with the bytes of one warm call and
  the median of 20 calls after `GC.gc()`. The base column
  is the same script run in the test environment of an export of `775e1c40`, the head column in
  the environment of `scripts/` on `162d94cb`, both with Julia 1.13.5, one BLAS thread, a cold
  process each, under a load average of about 11 for the base and 18 for the head:

  | call | base bytes | head bytes | base median | head median |
  |:--|--:|--:|--:|--:|
  | `compute_L!` (`Landau`) | 0 | 0 | 3.10 ms | 2.82 ms |
  | `entropy_value` (`PairwiseLandau`) | 92 160 | 0 | 0.034 ms | 0.028 ms |
  | `discrete_gradient_step!` (Gonzalez, 8 residuals) | 1 290 288 | 80 | 1.29 ms | 1.06 ms |

  The bytes are firm; the times depend on the load of the machine. The environment of
  `scripts/` adds StableRNGs, from which the fixture draws its particles.

- **Coadjoint-orbit substep hoists and 3-argument inference checks.**
  Order-4 Yoshida junctions reuse the potential left by the preceding pointwise phase kick
  without recomputing the density or solving Poisson: 4 solves instead of 6 in the 1D Fourier
  (`CoadjointFourierBasis`) and Dirichlet sine (`CoadjointSineBasis`) Vlasov–Poisson steps, the
  explicit 1D2V Fourier Vlasov–Maxwell step (where the transverse current `J2` is still
  recomputed against the updated `A2`), and the 2D and 3D Fourier Vlasov–Maxwell steps. No
  potential is carried across separate calls of a step, and the order-2 1D steps stay bitwise
  equal to `147fa33d`.
  In 2D and 3D Vlasov–Maxwell substeps, the Peierls gauge decomposition of `A` along each axis
  runs once per substep after the first electromagnetic half-step into per-axis phase buffers
  (`Gx_phase`, `Gy_phase`, and in 3D `Gz_phase`), serving every axis sweep and cyclotron subcycle
  at fixed `A`. The axis continuity currents accumulate into real workspace buffers (`ΔQx`,
  `ΔQy`, and in 3D `ΔQz`) and undergo one Leray projection per substep before the second
  electromagnetic half-step, with one finiteness check throwing the same `ErrorException` and
  rolling back on overflow (removing the orphaned `buf4` and `hat4` fields in 3D).
  `CoadjointMaxwellWorkspace` keeps its runtime `implicit::Bool` keyword without a type
  parameter: `test/quality/jet.jl` adds `report_opt` checks on the four-argument 1D2V
  Maxwell steps with `implicit = false` workspaces in `Float32` and `Float64` (zero reports), and
  the coadjoint test files assert `@inferred` on the three-argument `coadjoint_step!` and
  `coadjoint_maxwell_step!` across 1D, 2D and 3D, all of which infer the concrete state type.
  Across the 22 fixtures of `scripts/coadjoint_hoist_cost.jl` (committed in `0c225e21`) against
  an export of `147fa33d` (measured on `54bac498`, whose executable `src/` code is unchanged at
  `c1d8ca7c`, Julia 1.13.5, 1 BLAS thread, `--check-bounds=auto`, cold processes, load average
  `[12.2, 12.0, 10.6]` for base and `[13.5, 12.2, 10.7]` for head), the 6 order-2 1D fixtures
  are bitwise equal, all 16 remaining fixtures agree within `73.76 eps(T)` relative Frobenius
  norm (bound `256 eps(T)`), and every warm step allocates `0` bytes. On the 3D order-4 fixture
  (`6 × 4 × 4`, rank 4, `diamagnetic = true`), with the bytes of one warm step and the median of
  20 warm steps after `GC.gc()`:

  | fixture | base bytes | head bytes | base median | head median |
  |:--|--:|--:|--:|--:|
  | `bound/3d_vm_o4_F32` | 0 | 0 | 0.0636 ms | 0.0542 ms |
  | `bound/3d_vm_o4_F64` | 0 | 0 | 0.0731 ms | 0.0599 ms |

  The bytes are firm; the times depend on the load of the machine. Bitwise potential carry-over
  at Yoshida junctions of the 1D spline, explicit 1D2V spline and implicit 1D2V steps is recorded
  as K284.

- **The public-access checks of ExplicitImports run on the package module (K82).**
  `test/quality/explicit_imports.jl` asserts `check_all_qualified_accesses_are_public` and
  `check_all_explicit_imports_are_public` for `VlasovMethods`. The 12 qualified accesses of
  internals of Base, LinearAlgebra, FFTW and HDF5 that have no public spelling (among them
  `Base.Experimental.register_error_hint`, the documented route for an error hint) are on the
  `ignore` list of the access check. `Base.checked_add` and `Base.mul_with_overflow` are now
  spelled `Base.Checked.checked_add` and `Base.Checked.mul_with_overflow`, their public names.
  The import check has no `ignore` list: `multiindex` and `linearindex` are public from
  MultiIndexArrays 0.1.4, and `TanhActivation` is exported from AbstractNeuralNetworks 0.11.1.
  This closes K82.
- **`[compat]`: GeometricIntegratorsBase 0.8.2.** It is the first release that declares
  `solutionstep` public, which the qualified-access check requires.
- **`[compat]`: MultiIndexArrays 0.1.4 and AbstractNeuralNetworks 0.11.1**, the releases that
  make the three imported names public. AbstractNeuralNetworks moves from the 0.10 line to 0.11,
  whose one breaking change, `input_dimension` and `output_dimension` of a `Chain`, does not
  reach the HNN extension: it calls both on single layers. The other packages on
  AbstractNeuralNetworks move with it to their first releases that admit 0.11:
  ReducedComplexityModeling 0.6.2, GeometricMachineLearning 0.10.2 and GeometricOptimizers
  0.10.3. ReducedComplexityModeling depends on AbstractNeuralNetworks, so the new floor reaches
  every caller, not only the HNN extension: an environment that holds AbstractNeuralNetworks
  0.10, for example through SymbolicNeuralNetworks 0.10, does not resolve this release. No public
  name or signature of this package changes.

### Scripts

- **`scripts/spline_residual_floor.jl`**: prints the least residual that Newton's method reaches and
  the noise `N` of the residual, for one step of the spline `GalerkinMidpoint` and `ParityMidpoint`
  on 16 × 32 to 64 × 128 cubic splines, in both gauges, both brackets of `GalerkinMidpoint`, and
  `Float32` and `Float64`. The least residual is 0.3 to 1.9 times `N`, below the factor 4 of the stop.
- **`scripts/wall_projected_bracket.jl`**: runs the 1D1V cases `nonlinear_landau`, `two_stream`
  and `bump_on_tail` with `GalerkinMidpoint` on 64 × 128 cubic splines for the `CyclicBracket` in
  the shifted gauge and for the `WallProjectedBracket`, and prints the drifts of the mass, of the
  physical energy, with the kinetic energy `v²/2` (`dH`), of the evolved energy, that of the model's
  gauge (`dHe`), of the `L²` norm and of the momentum, and the time per step.
- **`scripts/spline_parity_benchmark.jl` and `scripts/spline_parity_probes.jl` record the physical
  and the evolved energy** (K294, for the scripts). `energy_drift` in both records, and
  `initial_energy` and `energy_drift_abs` in that of the benchmark, now hold the physical energy `H`
  in place of the energy of the entry's gauge, so an older record of a run in the shifted gauge does
  not compare with a new one under these names. The energy of the gauge, `H - (V²/2) M` in the
  shifted one, is under the new names `initial_evolved_energy`, `evolved_energy_drift` and
  `evolved_energy_drift_abs`, of which the probes hold `evolved_energy_drift` alone. The new
  `mass_drift` is the relative change of the mass `M`, which explains the difference of the two
  energies. The line that the benchmark prints for an entry gives all three drifts.
- **`scripts/coadjoint_collision_cost.jl`**: measures the time, the allocations and the held bytes
  of a warm collision step with one and with 20 substeps against the number of modes `N`, at rank 8
  and at full rank, beside a collisionless step, using public names only.
- **`scripts/coadjoint_collision_rates.jl`**: measures the relaxation rates of the momentum and the
  energy and the decay of the density mode of a drifting Maxwellian under the coadjoint-orbit
  collision operator, at two or three values of `ħ` for each `ν`, drift and `T_eq`, and with a rank
  cap that holds the Maxwellian and one that does not. It stops with an error where the rates miss
  `ν` or `2ν`.
- **`scripts/coadjoint_merge_cost.jl`**: measures warm-step allocations (minimum of 5 warm
  steps) and 20-step median timings (after `GC.gc()`, 1 BLAS thread) across 29 coadjoint-orbit
  fixtures (11 bitwise controls and 18 merged paths) in `Float32` and `Float64` using public
  constructors only, and optionally writes post-step states, byte counts and medians to a `.jls`
  file for base-vs-head comparison.

- **`scripts/coadjoint_hoist_cost.jl`**: measures warm-step allocations and 20-step median
  timings (after `GC.gc()`, 1 BLAS thread) across the 11 coadjoint-orbit fixtures in `Float32`
  and `Float64` using public constructors only, and optionally writes post-step states, byte
  counts and medians to a `.jls` file for base-vs-head comparison.

### Documentation

- **The manual and the docstrings state the limits of the structure-preserving 1D1V methods.**
  - `ShiftedKineticEnergy` removes the wall contribution of order `V² / (hx hv)` and leaves one of
    order `‖φ‖ / (hx hv)`; the physical energy `H` changes by `(V²/2) ΔM`.
  - The spline `ParitySplitting` has a step limit.
  - `ImplicitMidpointSubsteps` with `projected = true` does not converge to the Vlasov solution as
    the step vanishes.
  - `LowRankParityMidpoint` does not keep the momentum, and its truncation can increase the `L²`
    norm. The docstring claimed the momentum.
  - The tolerance of `AugmentedBUG` bounds the discarded part only while `rmax` does not bind.
  - The coadjoint splitting has no velocity CFL limit, but is unstable for a step of the order of the
    inverse plasma frequency.

- **The coadjoint docstrings of the 2D and 3D states have a library page of their own**,
  `library/coadjoint_2d_3d.md`: the 2D2V and 3D3V bases, the Vlasov–Poisson and Vlasov–Maxwell
  states, the Landau and guiding-centre equilibria and the adiabatic electrons. On one page with
  the 1D and 1D2V docstrings, the HTML would be 200.1 KiB, above the 200 KiB that Documenter
  allows. A link from outside to such a docstring on `library/coadjoint` needs the new page.

- **Cleaned up docstrings and moment comments across `src/`.** Removed KNOWN_ISSUES IDs and
  stale `Float16` remarks from exported coadjoint-orbit docstrings, rewrote the historical notes in
  `MaxwellianDistribution` and `compute_coefficients` in the present tense, replaced empirical
  error ratios, fixture residuals and single-machine timings in six docstrings (and the
  cross-reference in `apply_G!`) with qualitative statements, and corrected the five copied inline
  formula comments in `src/gridbased/moments.jl` to match their stencils. No executable code or
  public API changes.

## [0.6.0] — 2026-12-19

### New Features

- **Unified collision drivers (`scripts/landau.jl` and `scripts/lenard_bernstein.jl`), gate
  (`scripts/gate.jl`), and collision documentation (`docs/src/manual/collision_diagnostics.md`):**
  - `scripts/landau.jl` consolidates the three previous 2D Landau scripts (`landau_experiments.jl`,
    `landau_cases.jl`, `landau_compare.jl`) into one driver supporting `--method
    pairwise|particle-spline|spline|all`, `--case bimaxwellian|double-maxwellian|bkw|ring|all`,
    `--gamma`, `--rate-check` (including off-diagonal shear `T12` decay on shifted rotated
    bi-Maxwellians), `--compare` (accuracy-vs-wall-clock sweep across all three methods),
    `--plot-only`, `--no-anim`, and `--quick`, validating all CLI flags before creating output
    directories and recording HDF5 provenance (`commit`, `command`, `script`, option attributes,
    `stopped_at`, `stop_reason`) via `write_record`.
  - `scripts/lenard_bernstein.jl` migrates to `CollisionIntegrator`, `src/` diagnostics, and
    unified plotting, adding `--discretisation particle|spline` and `--case skewed-bimodal` with
    analytical Mehler-kernel `L²` density error and `κ₃`, `κ₄` cumulant decay verification;
    `scripts/pd_lb_common.jl`, `scripts/pd_lb_fig3_6.jl`, `scripts/pd_lb_fig7_8.jl`,
    `scripts/pd_lb_fig11.jl`, `scripts/lenard_bernstein_metriplectic_exit_update.jl`,
    `scripts/landau_rank_cutoff.jl`, and `scripts/profile.jl` migrate off removed script-local,
    driver, and plotting APIs (`scripts/collision_diagnostics.jl` is replaced by
    `src/collisions/diagnostics.jl` and `VlasovMethodsMakieExt`).
  - `scripts/gate.jl` exercises all `pd_lb_*.jl`, `lenard_bernstein.jl` (particle and pure
    B-spline, including `skewed-bimodal`), and `landau.jl` (`pairwise`, `particle-spline`,
    `spline`, `ring`, `--rate-check`, `--compare`, `--plot-only`, early-stop, and invalid-CLI
    directory-absence edges), enforcing zero direct Makie calls and neutral non-ranking wording.
  - Documentation adds `docs/src/manual/collision_diagnostics.md` and refreshes the collision
    manual, script, and library pages (`docs/make.jl`, `docs/src/index.md`,
    `docs/src/manual/{lenard_bernstein,landau,initial_conditions,methods,plotting}.md`,
    `docs/src/scripts/{index,collisions}.md`, `docs/src/library/{index,models}.md`) to cover
    particle and pure B-spline operators, formulations, diagnostics, benchmarks, and unified
    drivers with zero stale references.
- **`plot_conservation` unifies 1D and 2D conservation drift plotting across particle and spline
  collision runs**, dispatching on `NamedTuple` runs (`momentum` vector in 1D vs `2 × n` matrix in
  2D, single-run and multi-run overlays) as well as the generic `(t, quantities; labels, title)`
  relative-drift form, with zero-drift floor clamping and finite positive logarithmic axis limits.
- **`plot_moments` unifies 1D and 2D velocity-moment and cumulant relaxation diagnostics**,
  plotting 1D cumulants (`kappa3`, `kappa4`) or `temperature` against analytical exponential decay
  and 2D fourth moments (`bkw`, `ring`) or anisotropic second moments (`T11`, `T22`, optional `T12`)
  against `bkw_fourth_moment` and the Maxwell-molecule rate `λ = 8νn`.
- **`animate_collision_evolution` records four-panel 1D and 2D collision evolution animations**
  (velocity distribution, conservation drifts, discrete entropy `S_h`, and velocity moments or
  cumulants) for both particle runs and pure B-spline runs (`v = nothing`, `w = nothing`).
- **`animate_collision_comparison` records six-panel 1D and 2D comparison animations** for two
  collision runs and their spline difference `f_{s,1} - f_{s,2}`, supporting particle-vs-particle,
  particle-vs-spline, and spline-vs-spline comparisons independently per run.
- **`plot_distribution` and `plot_entropy` extend via multiple dispatch to 1D and 2D
  `SplineDistribution`s, pure-spline arrays, and multi-run `NamedTuple` collision histories**,
  rendering dashed magenta `f_s = 0` undershoot contours/lines, particle-vs-spline overlays,
  single-step entropy increments `ΔS_h`, multi-run differences on the overlapping time grid, and
  optional relative entropy `H(f | f_eq)` panels, while preserving one-point `plot_entropy(t, S)`.
- **Pure B-spline metriplectic `MetriplecticLenardBernstein` and `Landau` collision operators
  dispatch directly on `SplineDistribution`**, using the same model types, brackets
  (`DoughertyBracket`, `JeyakumarBracket`), discrete gradients (`AVFGradient`,
  `GonzalezGradient`), `discrete_gradient_step!`, and `CollisionIntegrator` interface as the
  particle collision operators.
  - `MetriplecticLenardBernstein(::SplineDistribution, ::CollisionEntropy; ν = 1.0, bracket = DoughertyBracket(), mobility = abs)`
    supports 1D and 2D velocity spaces via an $O(Q)$ sparse-plus-rank-$(d+1)$ factorisation of
    $\mathbb{L}_{\mathrm{D}}$ (scaled by $n_\mu / \theta_\mu$ for `JeyakumarBracket`) using
    $\mu$-consistent moments $(n_\mu, u_\mu, \theta_\mu)$, with zero-allocation matrix-free
    `apply_bracket!`, `entropy_gradient!`, `entropy_value`, and `collisional_vectorfield!`,
    plus `assemble_bracket_matrix!` for diagnostics.
  - `Landau(::SplineDistribution, ::CollisionEntropy; γ = -3, ν = 1.0, formulation = :sparsified, mobility = abs)`
    supports 2D velocity spaces in both matrix-free `:sparsified` $(A, K)$ form ($O(Q + M)$
    storage) and chunked `:dense` form ($O(Q \cdot \text{chunk} + M^2)$ storage), with
    `mobility = abs` keeping $\mathbb{L}_{\mathrm{L}}$ symmetric positive semi-definite even on
    sign-changing $f_h$ and `mobility = identity` providing the signed Kraus–Hirvijoki mobility.
  - `discrete_gradient!`, `discrete_gradient_step!`, and `CollisionIntegrator` support pure
    spline models, advancing them with `GeometricSolvers.Newton` (default `AVFGradient(5)`,
    dense `LUFactorization` for $M \le 128$ and Kronecker frozen-stiffness preconditioned
    `GMRES` for larger $M$), reusing the preallocated solver workspace
    (`discrete_gradient_step!` from the model, `CollisionIntegrator` from its own buffers)
    with ≤ 1 KiB warm step allocations while conserving mass, momentum, and kinetic energy and
    satisfying the discrete H-theorem in `Float32` and `Float64`.
- **`CollisionIntegrator` unifies collision time stepping across `MetriplecticLenardBernstein`
  (1D and 2D), `Landau`, `PairwiseLandau`, and the non-metriplectic `LenardBernstein`,
  `ConservativeLenardBernstein` and `RescaledConservativeLenardBernstein`, which it steps with
  `MidpointScheme()`.** It owns its nonlinear solver workspace, working buffers, and history
  buffers (`state_prev`, `rhs_history`, `state_work`), dispatching
  across `MidpointScheme()` and `DiscreteGradientScheme(gradient)` with ≤ 1 KiB steady-state
  allocations from step 4 onward in `Float32` and `Float64` for `MidpointScheme()` and
  `AVFGradient` `DiscreteGradientScheme` on default methods.
- **`MidpointScheme` selects implicit-midpoint collision stepping in `CollisionIntegrator`**,
  with optional startup midpoint extrapolation (steps 1–3) and cubic Hermite extrapolation from
  step 4 onward, preserving `MetriplecticLenardBernstein` trial `DomainError` fallback recovery
  and `Landau` max-norm fixed-point solving.
- **`DiscreteGradientScheme` selects discrete-gradient collision stepping in `CollisionIntegrator`**,
  wrapping `GonzalezGradient()` or `AVFGradient(nq)` for any metriplectic `CollisionOperator`
  implementing `state_array`, `entropy_value`, `entropy_gradient!`, and `apply_bracket!`
  (1D/2D `MetriplecticLenardBernstein` with `DoughertyBracket` or `JeyakumarBracket`, and
  `PairwiseLandau`).
- **`step!` advances a `CollisionIntegrator` by one step in place** and returns
  `(iterations = …, residual = …)`, validating accepted states before updating stored particle
  velocities and leaving state and history buffers untouched on non-convergence or `DomainError`;
  `run!(integrator, nsteps)` and `run!(integrator, h5file, nsteps)` advance multiple steps (with
  `nsteps == 0` returning cleanly without mutating state or calling the solver).
- **Generic `discrete_gradient!` and `discrete_gradient_step!` support 1D and 2D
  `MetriplecticLenardBernstein` (both `DoughertyBracket` and `JeyakumarBracket`) in addition to
  `PairwiseLandau`**, in `Float32` and `Float64`, conserving momentum and kinetic energy and
  satisfying the discrete H-theorem via the unified `state_array`, `entropy_value`,
  `entropy_gradient!`, and `apply_bracket!` (without `ν`) interface.
- **`MetriplecticLenardBernstein` supports arbitrary velocity dimensions (`VD ≥ 1`, tested in 1D
  and 2D) via the covariant Gram-determinant Dougherty and Jeyakumar brackets.** Both
  `DoughertyBracket()` and `JeyakumarBracket()` conserve momentum and kinetic energy to round-off
  for non-uniform weights and anisotropic velocities in `Float32` and `Float64`, with a
  symmetric positive semi-definite bracket operator, zero allocations in `collisional_vectorfield!`
  and `compute_J!`, exact `ForwardDiff.Dual` derivatives, and a two-pass compensated centred
  temperature `θ_h = (1 / (d * n_h)) Σ w_γ |v_γ - u_h|²`, whose computation avoids catastrophic
  cancellation at large drift velocities. The spread guard still throws a `DomainError` where
  `θ_h ≤ eps(T) ε`, with `ε` the mean square speed, even where `θ_h` itself is computed accurately
  (12 particles at `u ± δ` with `u = 100` and `δ = 1e-6`, K251), and so does a cloud of velocities
  whose squares underflow or overflow (K246).
- **A call of a function of a package extension that is not loaded names the packages to load.**
  The 16 plotting functions, `train_hnn` and the 7 frontends of the multi-modal autoencoder have
  their methods in `VlasovMethodsMakieExt`, `VlasovMethodsHNNExt` and `MultiModalAutoEncoderExt`.
  Where such a call raises a `MethodError` and its extension is not loaded, the printed error ends
  with a hint that names the extension and its packages: for `train_hnn`, "which loads with
  AbstractNeuralNetworks and GeometricOptimizers: run `using AbstractNeuralNetworks,
  GeometricOptimizers` first." The plotting functions name `CairoMakie`, the frontends
  `GeometricMachineLearning`. Once the extension is loaded, a call that matches none of its
  methods prints the plain `MethodError`.
- **`velocity_moments` dispatches uniformly across 1D and 2D `ParticleDistribution`,
  `SplineDistribution`, and raw velocity/weight arrays** in `Float32` and `Float64`. In 1D it
  returns `(mass, momentum, mean_velocity, energy, temperature, M3, M4, kappa3, kappa4)` with
  cumulants `kappa3 = M3` and `kappa4 = M4 - 3T²`; in 2D it returns
  `(mass, P1, P2, momentum, mean_velocity, energy, temperature, T11, T22, T12, M4)` with
  `SVector{2}` momentum and mean velocity.
- **`relative_entropy` computes the Kullback–Leibler divergence `H(f_s | M)` on 1D and 2D
  `SplineDistribution`s** in `Float32` and `Float64`, either against the moment-matched Maxwellian
  or against a supplied positive reference density callable `eq_func(v)`.
- **`discrete_h_residual` computes single-step H-functional increments `ΔS_k = S_{k+1} - S_k`**,
  returning `(increments, max_increase, monotone)` with optional tolerance `atol` (default `0`).
- **`fisher_information` computes the discrete Fisher information `∫ |∇f_s|² / |f_s| dv`** on 1D
  and 2D `SplineDistribution`s in `Float32` and `Float64`, matching `n d / T` on a Maxwellian.
- **`positivity_metrics` reports `(min_value, negative_mass_fraction)`** on the quadrature grid of
  a 1D or 2D `SplineDistribution` in `Float32` and `Float64`.
- **`density_errors` computes `(L1, L2, Linf)` errors of a 1D or 2D `SplineDistribution`** against
  an analytical density callable on the quadrature grid in `Float32` and `Float64`.
- **`decay_rate` fits the exponential decay rate `-d/dt log|y(t)|` of an arbitrary time series**
  (`T12`, `kappa3`, `kappa4`, or anisotropy gaps) above `threshold * |y[1]|` in `Float32` and
  `Float64`, returning `NaN` when fewer than two samples qualify or have zero time spread.
- **`mehler_density` evaluates the exact 1D conservative Dougherty / Lenard–Bernstein Mehler-kernel
  solution** for arbitrary Gaussian mixtures (and `SkewedBimodal`) in `Float32` and `Float64`,
  conserving mass, mean velocity, and variance while higher cumulants decay as `exp(-m ν t)`.
- **`bkw_density` evaluates the exact 2D Maxwell-molecule Bobylev–Krook–Wu density** in `Float32`
  and `Float64` with unit mass, unit kinetic energy, and fourth moment `bkw_fourth_moment`.
- **`bkw_entropy` evaluates the exact 2D Maxwell-molecule BKW H-functional** `∫ f log f dv` in
  closed form via the exponential integral in `Float32` and `Float64`.
- **`SkewedBimodal` provides a 1D asymmetric Gaussian-mixture benchmark** with non-zero bulk
  momentum, skewness (`kappa3`), and excess kurtosis (`kappa4`), exact `VlasovMethods.density`,
  `mehler_density`, stratified particle sampling, and `SplineDistribution` `L²`-projection
  initialisation.
- **`RingDistribution` provides the 2D Rosenbluth–MacDonald–Judd hollow-core ring benchmark** with
  exact analytical normalisation, exact polar sampling, `VlasovMethods.density`, and
  `SplineDistribution` `L²`-projection initialisation.
- **`AnisotropicBiMaxwellian` accepts `mean` and `angle` keywords** (defaulting to centred and
  unrotated) for Galilean-shifted and rotated covariance `R(θ) diag(σ1², σ2²) R(θ)ᵀ`, and
  `initialize!(sdist::SplineDistribution, example)` projects `NormalDistribution`,
  `ShiftedNormalV`, `DoubleMaxwellian`, `SkewedBimodal`, `AnisotropicBiMaxwellian`,
  `DoubleMaxwellian2D`, `BKWDistribution`, and `RingDistribution` onto `sdist.basis` via
  `l2_projection!`.
- **`anisotropy_decay_rate`, `commensurate_bin_edges`, `weighted_histogram_2d` and
  `bkw_fourth_moment` measure a 2D Landau run**, each exported and available in `Float64` and
  `Float32`. `anisotropy_decay_rate` gives the exponential decay rate of the temperature
  anisotropy, `commensurate_bin_edges` gives histogram bin edges commensurate with a uniform
  lattice, `weighted_histogram_2d` gives a weighted 2D histogram, and `bkw_fourth_moment` is the
  closed-form fourth moment of the 2D BKW solution of the Maxwell molecules.
- **`scripts/landau_experiments.jl` runs the three 2D Landau reference cases under both
  `PairwiseLandau` and `Landau`**: `bimaxwellian`, `double-maxwellian` and `bkw`, each method on
  the same deterministic weighted lattice. A run writes the HDF5 record
  `landau_experiment_<case>_<method>_gamma<γ>.hdf5`, with one attribute per option, and the PDF
  figures and GIF animations of that stem. It also writes comparison figures of the stem
  `landau_experiment_<case>_compare_gamma<γ>` and the summary `landau_summary.md`. `--plot-only`
  redraws the figures from the records, `--no-anim` skips the animations, and `--quick` takes a
  smaller lattice and fewer steps. A run that stops early, on a `DomainError` or on a solve that
  does not converge, keeps its reached steps in the record with `stopped_at` and `stop_reason`,
  and the script exits `1` after it has written all its files.
- **`animate_velocity_projections(path, frames; vdomain, framerate = 10)` writes the spline
  projection and the right-hand side of a collision run as an animation**, one frame per element
  of `frames`, into `path`, whose extension (`.gif`, `.mp4`) selects the format. The solution
  panel (the spline projection, its derivative and, for particle frames, the histogram) is on the
  left and the right-hand side on the right. Each frame has the fields of a panel of
  `plot_velocity_projections` and the right-hand side `v̇` at its `v`. Both panels keep one set
  of limits over the whole animation, taken from all frames, so that the frames compare. The
  right-hand side of a relaxing cloud shrinks by orders of magnitude (about 40 times from
  `t = 0` to `t = 0.5` under `LenardBernstein` from the normal distribution of
  `scripts/lenard_bernstein.jl`, on its former basis of 41 knots), so its later frames lie close
  to zero.
- **A panel of `plot_velocity_projections` takes the optional field `rhs_title`**, by default
  `"right-hand side at "` followed by the `title` of the panel, where the title was the fixed
  `"right-hand side at t = 0"`, so that a right-hand side evaluated at another time names it.
- **`plot_velocity_projections` and `animate_velocity_projections` draw pure B-spline
  distributions as well as particle clouds.** A panel or frame with `v = nothing` (or without a
  field `v`) and a callable `rhs`, the time derivative `∂ₜf_s(v)`, takes the place of the fields
  `v` and `v̇` of a particle panel. Its solution panel draws the spline `f` and its dashed
  derivative `df` without a histogram, and its right-hand side panel draws `rhs` over `vdomain`
  as a curve, where a particle panel draws `v̇` against `v` as a scatter. The frames of one
  animation are all particle frames or all pure B-spline frames, and a mixture throws an
  `ArgumentError`.
- **`scripts/lenard_bernstein.jl` is the one Lenard–Bernstein driver: it absorbs
  `scripts/lenard_bernstein_metriplectic.jl`, which is removed, and runs every pair of
  `--case normal|shifted-normal|double-maxwellian|uniform` and
  `--method lb|clb|rclb|dougherty|jeyakumar`.** `normal`, the default case, is the former example
  of `lenard_bernstein.jl`, `NormalDistribution()` at `seed 2`, `dt = 0.01`, `t ∈ [0, 1]`; the
  other three are the MP-LB cases of the metriplectic driver with their manuscript defaults
  (`seed 1`, `ν = 1`). Every case takes the shared basis of the collision manuscripts, `--nbasis`
  cubic basis functions, `41` by default, on the uniform knots of `[−10, 10]`. `lb`, `clb` (the
  default) and `rclb` are `LenardBernstein`, `ConservativeLenardBernstein` and
  `RescaledConservativeLenardBernstein`, each stepped by its `GeometricIntegrator` through
  `integrate!` of `scripts/pd_lb_common.jl`; `dougherty` and `jeyakumar` are
  `MetriplecticLenardBernstein` with that bracket, stepped by the Picard solve of the former
  metriplectic driver, and take `--maxiters`. `--quick --case shifted-normal --method dougherty`
  stops at step 15 on a Picard solve that ends `MAXITERS`, where `main` completes (K252). The rate
  check of the temperature runs, as before,
  with `--case shifted-normal` and a metriplectic method, and only there is `--tolerance` taken.
  The six MP-LB commands are now
  `lenard_bernstein.jl --case shifted-normal|double-maxwellian|uniform --method dougherty|jeyakumar`.
  A run writes `lenard_bernstein_<case>_<method>.hdf5`, where the metriplectic driver wrote
  `lenard_bernstein_metriplectic_<case>_<bracket>.hdf5` and `lenard_bernstein.jl` wrote
  `lenard_bernstein_<model>.hdf5`; `--bracket` is now `--method`, and the `lenard_bernstein.jl`
  flags `--model`, `--nknot` and `--order` are gone. **The normal case moves from the basis of 41
  knots, 43 cubic functions, onto the shared basis of 41 functions on 38 cells, so its numbers
  shift slightly** against the former `lenard_bernstein.jl`; at its defaults, `clb` and `rclb`
  hold both drifts at round-off, of order `1e-15`, and `lb` drifts by `0.632` in the momentum and
  `0.0612` in the energy, where the former basis gave `0.63` and `0.060`. `scripts/gate.jl` runs all
  twenty pairs with `--quick`, where it ran the six metriplectic ones, and its time limit rises
  from 900 s to 1500 s: a whole gate run now takes about 660 s.
- **`scripts/lenard_bernstein.jl` writes the same diagnostics for every case and method**,
  through `save_collision_diagnostics` of the new `scripts/collision_diagnostics.jl`, all figures
  as PDF, with the stem `<stem>` of each run: `<stem>_initial_final_distribution`, the initial and
  the final particles in phase space; `<stem>_projections_initial_final`,
  `<stem>_projections_initial` and `<stem>_projections_final`, the right-hand side and the
  projections at the first and the last time; `<stem>_projections.gif`, their animation over
  `--frames` evenly spaced times, `101` by default; `<stem>_conservation`, the relative drift of
  the mass, the momentum and the energy; and `<stem>_entropy` and `<stem>_entropy_log`, the
  entropy `S_h` and its relative change. A run prints the largest relative drift of the momentum
  and of the energy and the entropy at both ends of the run, and records the mass, the momentum,
  the energy and `S_h` in its HDF5 file. The former `lenard_bernstein.jl` wrote `<stem>.png`
  alone, the right-hand side at `t = 0` and the projections at both ends; that figure is now
  `<stem>_projections_initial_final.pdf`. The former metriplectic driver wrote the distribution,
  the conservation and the logarithmic entropy figures alone. `diagnostics` moves from
  `scripts/pd_lb_common.jl` into the new file, which `pd_lb_common.jl` includes.
- **`wigner_distribution` and `husimi_distribution` read out a `CoadjointMaxwellState`** in the
  mechanical velocity `v1 = p1 - q * A1_bar`, gauge invariantly: the Wigner correlation carries
  the straight-line Wilson-line (Peierls) phase `exp(-(iq/ħ) ∫ A₁)` over `[x - s/2, x + s/2]`,
  and the Husimi Gabor wavepackets are dressed by `exp((iq/ħ) ∫_x^y A₁)` along the unwrapped
  shortest periodic displacement. `A₁` is the uniform `state.A1_bar`; on a
  `CoadjointFourierBasis` a large gauge transform `A1_bar ↦ A1_bar + 2πħn/(qL)`,
  `ψ ↦ e^{2πinx/L} ψ` leaves the Husimi readout unchanged for every `n`, and the Wigner readout
  unchanged when neither the orbitals nor the transformed orbitals have a component in the
  Nyquist mode (the trigonometric interpolant splits that mode into a cosine, so a transform
  that moves a component onto or off it changes the Wigner readout). At `A1_bar = 0` they
  reproduce the electrostatic readouts of the same orbitals. Both methods
  accept `x` and `v1` as vectors of reals (no `Bool`, no empty vector), return a `Matrix{T}` in
  the state precision, and take a slice index `l` to return the contribution of one `p2` slice,
  so the slices sum to the full readout. The Husimi `sigma` keeps the package window
  `exp(-d²/(2σ²))`; for a window that the grid resolves and that decays well inside the period,
  `hx ≪ σ ≪ L`, its kinetic energy exceeds that of the state by approximately `ħ²/(4σ²) · M`,
  and for a window comparable to `L` or wider this does not hold.
  Internal Fourier-basis kernels take nodal values of a non-uniform `A₁` and integrate its
  trigonometric interpolant exactly, with the Nyquist mode split.
- **Adiabatic-electron closure, guiding-center equilibria, and pure density seeding** for 2D2V and
  3D3V coadjoint-orbit Vlasov–Poisson solvers: exports `coadjoint_adiabatic_electrons!` (the
  standard adiabatic closure for `zonal = :adiabatic` (the default), and for `zonal = :zero` a
  variant that sets the Green multiplier of every zonal mode to zero, which removes the electron
  response to the zonal density and keeps the zonal potential at zero; it is not the
  flux-surface-averaged modified closure, because it does not determine the zonal potential from
  the ion constraint, so there are no zonal flows; any other `zonal` value throws; optional
  symmetric spectral low-pass cutoffs `mx_max`, `my_max`, `mz_max`). The closure writes
  `basis.G_hat`, which every distribution, workspace and Vlasov–Maxwell state on that basis reads,
  so a Poisson or Vlasov–Maxwell run needs a separate basis. Also exports
  `coadjoint_guiding_center_distribution` (discrete magnetic-torus guiding-center Maxwellian
  equilibria with per-column truncation and optional per-column density normalisation for
  inhomogeneous ``n(R_x)``, ``T_\perp(R_x)``, and ``T_\parallel(R_x)``). The guiding-center basis
  is exact only when the flux quantum number ``N_\Phi = |q B_0| L_x L_y / (2\pi \hbar)`` divides
  `Ny`, so the function throws an `ArgumentError` otherwise, and also when `rmax < N_Φ`, because
  each guiding-center column needs one mode. The construction is a dense `Float64`
  eigendecomposition, with cost ``O((N_x N_y)^3)``. Its state is stationary under
  `coadjoint_step!` only with `zonal = :zero` adiabatic electrons, and then up to the
  second-order splitting error of the magnetic substep (K210). Its charge `q` defaults to
  `+one(T)`, because the kinetic species of an adiabatic-electron model is the ions. Finally exports
  `coadjoint_seed_density!` (exact thin-QR and ``R \times R`` SVD density modulation preserving
  ``U^\dagger U = I`` and ``\Lambda \ge 0`` with zero initial velocity kick), all supporting
  `Float32` and `Float64`.
- **Uniform external magnetic field `B0`** across the 2D2V and 3D3V coadjoint-orbit Vlasov–Poisson
  and Vlasov–Maxwell solvers (`CoadjointOrbitDistribution2D`, `CoadjointMaxwellState2D`,
  `CoadjointOrbitDistribution3D`, `CoadjointMaxwellState3D`, `CoadjointWorkspace`, and
  `CoadjointMaxwellWorkspace`): adds `B0::T` (default `zero(T)`). A nonzero `B0` must satisfy
  periodic Dirac flux quantisation `q * B0 * Lx * Ly / (2π * ħ) ∈ ℤ \ {0}`; `B0 = 0` is accepted
  without it. The validators refuse a nonzero `B0` that rounds to zero in `T`, a half-integer flux
  at large flux counts (the tolerance is capped at a quarter flux quantum, K213), and a flux too
  large to verify in `T` (`16 eps(T) |flux| ≥ 1/4`, that is above `2^17` in `Float32` and `2^46`
  in `Float64`). Exports `coadjoint_magnetic_hbar`, which refuses a flux count too large to verify
  in `T` and a result below `floatmin(T)`, the smallest `hbar` the Fourier bases accept,
  `coadjoint_landau_distribution`, and
  `coadjoint_landau_maxwell_state` for magnetic-periodic Landau–Fourier initial states (the 3D3V
  `coadjoint_landau_distribution` with a nonuniform `g_xyz` applies `rtol` to the spectrum after
  the spatial modulation). The 2D2V/3D3V Vlasov–Poisson solvers use the symmetric `mp(2)` 3-shear
  Landau kinetic propagator (with subcycling for large cyclotron steps), and the 2D2V/3D3V
  Vlasov–Maxwell solvers use Landau-gauge Peierls substeps (with symmetric cyclotron subcycling,
  total `Bz = Bz_self + B0`, and gauge-covariant Weyl currents and kinetic invariants), with 0 B
  warm step allocation in `Float32` and `Float64`. With `B0 ≠ 0`, `Jx` and `Jy` of the 3D3V
  `coadjoint_maxwell_fields` use the wrapped kinetic velocity of the magnetic substeps (Peierls
  transform, with the external and dynamical shifts wrapped together into the Brillouin zone). On
  the finite grid the 3-shear map approximates `exp(-iτ H_mag/ħ)` of the discrete magnetic
  Hamiltonian with a local error `O(τ³)`: the Strang and Yoshida orders hold, but a discrete
  Landau eigenstate is not exactly stationary (K210). The Landau gauge factor `G_xy` is
  evaluated in `Float64` with a compensated phase and exact reduction, so its error does not grow
  with the flux number in `Float32` or `Float64` (K212). Known limits: the 2D2V `B0 ≠ 0`
  invariants are untested (K211), and the magnetic Maxwell substeps repeat the `G_xy` loops
  (K214).
- **`CoadjointSineBasis`** adds a 1D reflecting-wall Dirichlet sine basis for the 1D1V
  coadjoint-orbit representation on a bounded domain `(a, b)`, in `Float32` and `Float64`: `K`
  orthonormal orbitals `√(2/L) sin(mπ(x - a)/L)` on the `K` interior DST-I nodes
  `a + j L/(K + 1)`, exact diagonal kinetic eigenvalues `(ħ mπ/L)²/2`, and a Dirichlet Poisson
  solve of `-∂ₓ²ϕ = n - n̄` with `ϕ(a) = ϕ(b) = 0` and the uniform background `n̄ = mass / L`,
  both through FFTW's orthonormal DST-I (`RODFT00`). The density vanishes at both walls.
  `CoadjointOrbitDistribution(basis, U, Λ)`, `CoadjointWorkspace`, `coadjoint_invariants` and
  `coadjoint_step!` (Strang order 2 and Yoshida order 4, allocation-free on a warm workspace,
  with bit-exact rollback of `d.U` on a phase overflow) accept it. The phase-space constructor
  `CoadjointOrbitDistribution(basis, f0)` throws an `ArgumentError` on this basis. The 1D
  workspace check of `coadjoint_step!`, `CoadjointIntegrator` and `run!` compares the basis
  types, so a sine-basis distribution with a spline-basis workspace, or the reverse, throws an
  `ArgumentError` before any write to `d.U` or to the output file.
- **`CoadjointMaxwellState3D`** represents an exact full-3D rank-`R` positive coadjoint-orbit
  Vlasov–Maxwell state in Coulomb gauge (`Nx × Ny × Nz × R` orbitals `U`, weights `Λ ≥ 0`,
  `Ax`, `Ay`, `Az`, `Ex_perp`, `Ey_perp`, `Ez_perp`, nonzero charge `q` defaulting to `-one(T)`)
  over `CoadjointFourierBasis3D` in `Float32` and `Float64`, with a copying direct constructor
  (optional `project_coulomb = false`) and an `O(Nx^3 + Ny^3 + Nz^3)` separable positive
  square-root factorisation constructor accepting array or callable initial fields (defaulting to
  `project_coulomb = true`, which also removes the x-Nyquist mode of `Ax` and `Ex_perp`, the
  y-Nyquist mode of `Ay` and `Ey_perp`, and the z-Nyquist mode of `Az` and `Ez_perp`, consistent
  with the Nyquist-zeroed first derivative). Extends `coadjoint_maxwell_fields` (`n`, `ϕ`,
  `Ex_long`, `Ey_long`, `Ez_long`, `Ex`, `Ey`, `Ez`, exact 3D spectral curl `Bx`, `By`, `Bz`,
  independent copies of `Ax`, `Ay`, `Az`, `Ex_perp`, `Ey_perp`, `Ez_perp`, and exact Weyl currents
  `Jx`, `Jy`, `Jz`),
  `coadjoint_maxwell_invariants` (exact 3D Peierls kinetic energies `energy_kinetic_x`,
  `energy_kinetic_y`, `energy_kinetic_z`, `energy_kinetic`, Nyquist-consistent `energy_B` via full
  `basis.k2`, `purity_casimir` and `cubic_casimir`, and `div_B_error`,
  `div_A_error`, `div_E_perp_error`, and orthonormality residuals), `CoadjointMaxwellWorkspace`
  (basis parameter bound extended to `AbstractCoadjointBasis3D` alongside the 1D and 2D abstract
  bases, accepting either `CoadjointMaxwellState3D` or `(basis, rank; q)` with batched 1D/3D FFTW
  plans and seven-field rollback buffers), and `coadjoint_maxwell_step!` (five-piece
  Peierls–Coulomb exact Hamiltonian splitting `H_EM^dia + H_phi + H_x^dia + H_y^dia + H_z^dia` at
  orders `2` and `4` with `diamagnetic ∈ (true, false)`, dynamic
  `ωp² = q² sum(Λ) / (Lx * Ly * Lz)`, exact 3D Leray-projected continuity currents of the x, y and
  z substeps, which remove the same Nyquist modes, 0 B warm allocation, and bit-exact seven-field
  rollback of `(U, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp)` with unchanged `rethrow()` on any
  exception). The state, fields, invariants, and step evaluate in plain `T` arithmetic without
  rescaling intermediate quantities, so values near `floatmin(T)` or `floatmax(T)` can underflow or
  overflow; an overflow in the step throws an `ErrorException` and restores all seven fields
  bit-exact (K203). `div_B_error` is the round-off of `k_d1 · (k_d1 × Â)` and cannot detect a
  nonzero divergence of `B`, so it checks neither the state nor the step; it is documented as a
  structural identity, and a discrete continuity test checks the step.
- **`CoadjointFourierBasis3D`** defines a uniform 3D periodic Fourier spectral basis on
  `x_domain × y_domain × z_domain` (or `(0, Lx) × (0, Ly) × (0, Lz)`) in `Float32` and `Float64`
  with even `Nx, Ny, Nz ≥ 2`, cell volume `dV`, FFTW-ordered wavenumbers `kx`/`ky`/`kz`,
  Nyquist-zeroed first-derivative wavenumbers `kx_d1`/`ky_d1`/`kz_d1`, velocity lattices
  `vx`/`vy`/`vz`, kinetic eigenvalues `Tx`/`Ty`/`Tz`, 3D Laplacian multipliers `k2` and `k2_d1`,
  and zero-mean 3D periodic Poisson Green multipliers `G_hat`.
- **`CoadjointOrbitDistribution3D`** represents an exact full-3D rank-`R` positive coadjoint-orbit
  Vlasov–Poisson state (`Nx × Ny × Nz × R` orbitals `U`, weights `Λ ≥ 0`, nonzero charge `q`
  defaulting to `-one(T)`) in `Float32` and `Float64`, with a copying direct constructor and a
  separable positive square-root factorisation constructor from `(fx, fy, fz)` that factorises each
  axis in `O(Nx^3 + Ny^3 + Nz^3)` and fills the `R` product orbitals in `O(Nx Ny Nz R)`. Extends
  `coadjoint_invariants` (exact 3D periodic Poisson solve, 3D momenta,
  `purity_casimir = Tr((G_ov Λ)^2) / (16π^3 ħ^3)`,
  `cubic_casimir = Tr((G_ov Λ)^3) / (192π^6 ħ^6)`, and `max_orthonormality_error`),
  `CoadjointWorkspace` (basis type parameter extended with unexported `AbstractCoadjointBasis3D`
  alongside the 1D and 2D abstract bases; concretely typed with batched 3D FFTW plans, 1D kinetic
  phase vectors `(phx, phy, phz)`, and `U_backup`), and `coadjoint_step!` (symmetric Strang
  `T(τ/2) ∘ V(τ) ∘ T(τ/2)` and 4th-order Yoshida triple jump with 0 B warm allocation and
  bit-exact rollback of `d.U` on any exception, which it rethrows unchanged). The state, invariants,
  and step evaluate in plain `T` arithmetic without rescaling intermediates (`τ * T / hbar`,
  `τ * (q * ϕ) / hbar`, Yoshida weights, `Λ^2`, `Λ^3`, `ħ^3`, `ħ^6`, FFTs, SVDs, and density
  sums), so values near `floatmax(T)` or `floatmin(T)` can underflow or overflow; an overflow in
  the step throws an `ErrorException` and restores `d.U` bit-exact (K204).
- **`CoadjointMaxwellState2D`** represents an exact full-2D rank-`R` positive coadjoint-orbit
  Vlasov–Maxwell state in Coulomb gauge (`U`, `Λ ≥ 0`, `Ax`, `Ay`, `Ex_perp`, `Ey_perp`, nonzero
  charge `q` defaulting to `-one(T)`) over `CoadjointFourierBasis2D` in `Float32` and `Float64`,
  with a copying direct constructor and a positive square-root kinetic factorisation constructor
  supporting matrix or callable initial fields, optional Leray projection (`project_coulomb =
  true`, which also removes the x-Nyquist mode of `Ax` and `Ex_perp` and the y-Nyquist mode of
  `Ay` and `Ey_perp`, consistent with the Nyquist-zeroed first derivative), index-based `cispi` DFT phases, and the exact canonical shift `(vx, vy) = (px - q Ax,
  py - q Ay)`. Extends `coadjoint_maxwell_fields` (`n`, `ϕ`, `Ex`, `Ey`, `Bz`, and copied `Ax`,
  `Ay`, `Ex_perp`, `Ey_perp`), `coadjoint_maxwell_invariants` (exact Peierls kinetic energies,
  Nyquist-consistent `energy_B` via full `basis.k2`, `purity_casimir` and `cubic_casimir`, and
  discrete Gauss, Coulomb-divergence, and orthonormality residuals; the Gauss residual is
  round-off for every state and detects no Gauss-law violation, a structural identity),
  `CoadjointMaxwellWorkspace` (now also accepts a `CoadjointMaxwellState2D` or
  `CoadjointMaxwellState3D`; concretely typed with batched 1D/2D FFTW plans and five-field
  rollback buffers in 2D; its basis parameter is bounded by
  `Union{AbstractCoadjointBasis{T}, AbstractCoadjointBasis2D{T}, AbstractCoadjointBasis3D{T}}`,
  and the data-carrying constructor takes only a
  `Union{AbstractCoadjointBasis2D{T}, AbstractCoadjointBasis3D{T}}`, so a vector or a 1D basis
  there is a `MethodError`), and `coadjoint_maxwell_step!` (four-piece Peierls–Coulomb exact
  Hamiltonian splitting `H_EM^dia + H_phi + H_x^dia + H_y^dia` at orders `2` and `4` with
  `diamagnetic ∈ (true, false)`, dynamic `ωp² = q² sum(Λ) / (Lx * Ly)`, Leray-projected exact
  continuity currents, zero warm allocations, exact five-field rollback on overflow, and an
  `ArgumentError` before any write when two of `Ax`, `Ay`, `Ex_perp` and `Ey_perp` share
  storage). The state, fields, invariants and step evaluate in plain `T` arithmetic without
  rescaling: each phase is `θ = -(τ * value) / hbar` with the Yoshida weight multiplied into
  `τ`, and `ωp²`, the Poisson product `q * G_hat`, the current products and the two Casimirs are
  plain `T` products, so a step, state or basis near `floatmax(T)` or `floatmin(T)` can underflow
  or overflow. An overflow in the step throws an `ErrorException` and restores all five fields
  `(U, Ax, Ay, Ex_perp, Ey_perp)` exactly (K198). The plain-`T` FFTs, SVDs, density sums and
  field squares have the same limit (K194).
- **`CoadjointFourierBasis2D`** defines a uniform 2D periodic Fourier spectral basis on
  `x_domain × y_domain` (or `(0, Lx) × (0, Ly)`) in `Float32` and `Float64` with even
  `Nx, Ny ≥ 2`, FFTW-ordered wavenumbers `kx`/`ky`, Nyquist-zeroed first-derivative wavenumbers
  `kx_d1`/`ky_d1`, velocity lattices `vx`/`vy`, kinetic eigenvalues `Tx`/`Ty`, 2D Poisson Green
  multipliers `G_hat`, and orthogonal 2D Leray projection matrices `Pxx`, `Pxy`, `Pyy`.
- **`CoadjointOrbitDistribution2D`** represents an exact full-2D rank-`R` positive coadjoint-orbit
  Vlasov–Poisson state (`Nx × Ny × R` orbitals `U`, weights `Λ ≥ 0`, nonzero charge `q` defaulting
  to `-one(T)`) in `Float32` and `Float64`, with direct (copying), general 2D positive
  square-root factorisation, and `O(Nx^3 + Ny^3)` separable factorisation constructors. Extends
  `coadjoint_invariants` (exact 2D Poisson solve, `purity_casimir` and `cubic_casimir`,
  and `max_orthonormality_error`), `CoadjointWorkspace` (parameterised on a basis
  type bounded to the 1D, 2D, and 3D abstract coadjoint bases, so 2D workspaces are concretely
  typed with batched 2D FFTW plans and `U_backup`; the data-carrying three-argument constructor
  accepts only a 2D or 3D basis, so `CoadjointWorkspace([1.0, 2.0], 5, nothing)` throws a
  `MethodError`), and `coadjoint_step!` (symmetric Strang `T(τ/2) ∘ V(τ) ∘ T(τ/2)` and 4th-order
  Yoshida triple jump with 0 B warm allocation and exact rollback of `d.U` on phase overflow). The
  step computes each phase `θ = -(τ_sub * value) / hbar` in plain `T` arithmetic, with the Yoshida
  weight already multiplied into `τ_sub`, and the two Casimirs evaluate `Λ^2`, `Λ^3`, `ħ^2` and
  `ħ^4` in plain `T` arithmetic, all without rescaling, so a step, state or basis near
  `floatmax(T)` or `floatmin(T)` can underflow or overflow; an overflow in the step throws an
  `ErrorException` and restores `d.U` exactly (K196). Unscaled plain-`T` FFTs, SVDs, and density
  sums have the same limit (K192).
- **`CoadjointMaxwellSplitting`** configures CFL-free exact Lie–Poisson three-piece split-step
  time integration (`order ∈ (2, 4)`, `diamagnetic = true`, `tol = nothing`,
  `max_iterations = 20`) of a 1D2V `CoadjointMaxwellState` on both `CoadjointFourierBasis` and
  `CoadjointSplineBasis`, moving the Casimir diamagnetic terms `(L / 2) ω_p² A1_bar²` and
  `(1 / 2) ω_p² ‖A2‖²` into the exact trigonometric electromagnetic substep when
  `diamagnetic = true`. With `diamagnetic = true` the non-uniform plasma response is integrated
  by an implicit, exactly unitary Cayley plasma substep, so neither the uniform nor the
  non-uniform plasma oscillation sets a stability step limit on either basis up to the tested
  `ωp·dt = 3.5`; the substep's Picard iteration converges only up to a step that depends on the
  state, and beyond it the step throws and rolls back (K222). With `diamagnetic = false` the
  explicit split keeps a plasma-frequency step limit.
- **`CoadjointMaxwellWorkspace`** preallocates all field/orbital scratch buffers, batched FFTW
  plans, full-state rollback backups (`U_backup`, `A2_backup`, `E2_backup`), and (on
  `CoadjointSplineBasis`) circulant derivative eigenvalues `D_imag`, bare electromagnetic
  frequencies `ω_em`, sparse potential quadrature tables, Padé-[2/2] sparse matrices, and two
  reusable SimpleSplines `CyclicBandedLU` factorisations in `Complex{T}`.
- **`coadjoint_maxwell_step!`** advances a `CoadjointMaxwellState` in place (with preallocated
  `CoadjointMaxwellWorkspace` or a three-argument convenience form) in `Float32` and `Float64`,
  recomputing `ω_p² = q² sum(Λ) / L` dynamically from `st.Λ`, allocating 0 B per warm call
  with a preallocated `CoadjointMaxwellWorkspace` on either basis, conserving slice
  orthonormality, mass, purity Casimir, canonical `p₂` momentum, and discrete Poisson Gauss's law,
  being time-reversible, and rolling back all five mutable fields (`U`, `A1_bar`, `E1_bar`, `A2`,
  `E2`) on overflow or spline Picard failure. The step evaluates in plain `T` arithmetic without
  rescaling, so a step, state or domain whose phases, plasma frequency, potentials or fields
  approach `floatmin(T)` or `floatmax(T)` (reached easily in `Float16`) can underflow or overflow;
  an overflow throws and rolls back (K188).
- **`CoadjointMaxwellIntegrator`** (`<: VlasovMethod`) and its `run!` method drive multi-step 1D2V
  coadjoint-orbit Vlasov–Maxwell trajectories into HDF5 files (`t`, `Lambda`, `p2_nodes`,
  `p2_weights`, `U_real`, `U_imag`, `A1_bar`, `E1_bar`, `A2`, `E2`, and attributes `hbar`, `q`,
  `status`), validating all inputs and HDF5 datatypes before opening the file and recording
  `"failed at step <s>: <E>"` cleanly on step failure.
- **`CoadjointMaxwellState`** represents the 1D2V Coulomb-gauge canonical-`p₂` block-diagonal
  coadjoint-orbit Vlasov–Maxwell state on both `CoadjointFourierBasis` and `CoadjointSplineBasis`
  in `Float32` and `Float64`, supporting direct factor/field construction (copying all mutable
  inputs) and positive square-root factorisation from `f0(x, v1, v2)` with the exact canonical
  shift `v2 = p2_l - q * A2(x)`, midpoint `p₂` quadrature, vector or callable `A2_init`/`E2_init`,
  rank truncation (`rmax`, `rtol`), mass rescaling, and clean zero-slice handling.
- **`coadjoint_maxwell_fields`** evaluates the typed (`Vector{T}`) electromagnetic fields and
  moments `(; n, ϕ, E1, E2, B3, J2)` of a `CoadjointMaxwellState` on both Fourier spectral and
  periodic B-spline Galerkin bases, solving periodic Poisson Gauss's law `-∂_x² ϕ = q (n - n̄)`
  and computing `B3 = ∂_x A2` and transverse current `J2`. A state whose `Λ`, `A2` or `E2` has
  been resized in place throws a `DimensionMismatch`; the Fourier Nyquist
  mode contributes nothing to the nodal `E1` and `B3`, because its derivative vanishes at every
  node.
- **`coadjoint_maxwell_invariants`** evaluates the exact operator invariants `(; mass,
  energy_kinetic_x, energy_kinetic_y, energy_E1, energy_E2, energy_B3, energy, purity_casimir,
  momentum_x, momentum_y_canonical, momentum_y_physical, max_orthonormality_error)`
  of a `CoadjointMaxwellState` in `T`, with exact energy additivity, exact canonical-`p₂` momentum
  relation, and slicewise purity Casimir normalisation by
  `1 / (4π ħ p2_weights[l])`. `energy_E1`, `energy_B3` and `momentum_y_physical`
  include the Fourier Nyquist mode with its full `k_N²` weight, the form that an exact per-mode
  rotation at frequency `|k_m|` conserves; the Nyquist mode contributes nothing to `momentum_x`.
  Like the fields, the function throws a `DimensionMismatch` for a `Λ`, `A2` or `E2` resized in
  place.
  Both functions evaluate in plain `T` arithmetic without rescaling, so a state whose orbitals,
  weights or fields approach `floatmin(T)` or `floatmax(T)` (reached easily in `Float16`) can
  underflow or overflow (K186, K187).
- **`CoadjointSplitting`** configures CFL-free exact-Lie–Poisson split-step time integration of
  a `CoadjointOrbitDistribution` at 2nd order (symmetric Strang splitting) or 4th order (symmetric
  Yoshida triple-jump composition) on both `CoadjointFourierBasis` (exact unitary potential kicks
  and FFT kinetic drift) and `CoadjointSplineBasis` (exact-`M`-unitary midpoint Padé-[2/2]
  potential substeps with exact circulant FFT kinetic exponentials), resolving `tol = nothing` to
  `64 * eps(T)` in the distribution's precision `T`.
- **`CoadjointWorkspace`** preallocates orbital/Poisson scratch buffers, FFTW plans, and (on
  `CoadjointSplineBasis`) the sparse potential assembly quadrature tables, Padé-[2/2] sparse
  matrices sharing `basis.M`'s sparsity pattern, and two reusable SimpleSplines `CyclicBandedLU`
  factorisations in `Complex{T}`.
- **`coadjoint_step!`** advances a `CoadjointOrbitDistribution` in place (with preallocated
  `CoadjointWorkspace` or a convenience three-argument form), validating workspace compatibility,
  step and tolerance finiteness, and state finiteness before any write, conserving orbit rank,
  orthonormality, mass, spectral Casimirs, and time-reversibility (up to round-off on
  `CoadjointFourierBasis`, up to the Picard tolerance `tol` on `CoadjointSplineBasis`), and rolling
  back `d.U` on phase overflow, on overflow of the spline Picard floor, or on spline Picard
  non-convergence across both Strang and Yoshida substeps. The step evaluates in plain `T`
  arithmetic without rescaling, so a step, state or domain whose phases, potentials or Picard
  floor approach `floatmin(T)` or `floatmax(T)` can underflow or overflow; an overflow throws and
  rolls back (K191).
- **`CoadjointIntegrator`** (`<: VlasovMethod`) and its `run!` method drive multi-step
  coadjoint-orbit trajectories into HDF5 files (`t`, `Lambda`, `U_real`, `U_imag`, and attributes
  `hbar` and `status`), validating HDF5 datatype support before opening the file and recording
  failure status cleanly if a step throws.
- **`CoadjointLindbladCollision`** holds a linear quantum Fokker–Planck (Lindblad) collision
  operator on a `CoadjointFourierBasis`: four thermal momentum-ladder jump operators whose heating
  jumps carry the detailed-balance factor `exp(-ΔE / (2 T_eq))`, so that the generator vanishes on
  the discrete Gibbs state `exp(-T_kin / T_eq)`, with collision rate `γ ≥ 0`, temperature
  `T_eq > 0`, rank cap `rmax` (default `N`) and weight cutoff `rtol` (default `0`). The
  constructor throws an `ArgumentError` for a negative `γ`, a non-positive `T_eq`, an `rtol`
  outside `[0, 1]` (checked as passed, so an `rtol` just above 1 that rounds to 1 in `Float32`
  still throws), a non-finite or `Bool` argument, a nonzero argument that underflows to zero
  in the working precision, and an `rmax` outside `1:N`.
- **`CoadjointCollisionWorkspace`** preallocates the Kraus operator `K0`, the dense mixed-density
  buffers, the LAPACK `?heevr` work arrays of the partial eigendecomposition, a rollback copy of
  the state, and the rank-`rmax` `CoadjointWorkspace` of the collisionless substep.
- **`coadjoint_collision_step!`** applies the exact trace-preserving Kraus channel
  `K0 = (I + γ dt Σ Lᴴ L)^(-1/2)`, `K_m = √(γ dt) L_m K0` to a `CoadjointOrbitDistribution` and
  re-diagonalises the result to rank `rmax`, so that the weights stay non-negative, the orbitals
  orthonormal and the mass conserved to round-off (each step rescales the weights to the mass
  before the step) for every `dt ≥ 0` with a finite `γ dt`, from subnormal steps to
  `floatmax(T)`; at a fixed rank a step allocates no heap memory. `γ = 0` and `dt = 0` return the
  state untouched. A positive mass whose mixed density matrix underflows to zero in `T` throws an
  `ErrorException` and leaves `d` unchanged, instead of committing an all-zero spectrum. A
  Strang-split method `coadjoint_step!(d, method, coll, ws, τ)` combines two half collision steps
  with the collisionless step; a `d` below the rank cap is first re-diagonalised to rank `rmax`
  without applying the `rtol` cutoff, so with `γ = 0` the step is the collisionless step. An
  explicit-Euler Lindblad update of the same state breaks positivity at the same step, which the
  tests show. The overflow of the mixed density matrix and of the mass sum for weights near
  `floatmax(T)` is K220.
- **`CoadjointFourierBasis`** provides a 1D periodic Fourier spectral spatial basis for the
  1D1V coadjoint-orbit density-operator representation in `Float32` and `Float64` on a finite
  periodic domain `(a, b)` whose grid nodes stay distinct in the working precision (the
  constructor throws an `ArgumentError` for any other element type such as `Float16` or
  `BigFloat`, for a subnormal `ħ` or velocity spacing, and for nodes that collapse), storing
  spatial nodes, FFTW-ordered wavenumbers and momentum-lattice velocities, periodic Poisson Green
  multipliers, and kinetic eigenvalues. `FFTW` (`1.10` compat, already resolved via
  `PoissonSolvers`) joins `[deps]` as a direct dependency.
- **`CoadjointSplineBasis`** wraps a uniform `PeriodicBSplineBasis` with precomputed
  `SplineQuadrature`, sparse evaluation and Galerkin matrices (`B0`, `M`, `K`, `D`), and
  circulant eigenvalues (`M_eig`, `K_eig`, `K_pinv_eig`, `T_eig`) for the 1D1V coadjoint-orbit
  representation in `Float32` and `Float64`, the element types that LAPACK factorises. Both
  constructors throw an `ArgumentError` for any other element type such as `Float16` or
  `BigFloat`, so the failure comes at construction and not later in the `svd!` of
  `CoadjointOrbitDistribution`.
- **`coadjoint_hbar`** computes the decoupled semiclassical parameter `ħ(r) = L * V_eff / (π * r)`
  for a given spatial period `L`, effective velocity half-width `V_eff`, and target rank `r`. It
  evaluates in plain `T` arithmetic without rescaling, so an `L * V_eff` or a quotient near
  `floatmin(T)` or `floatmax(T)` can underflow or overflow, and a result that is not finite and
  positive throws an `ArgumentError` (K191).
- **`CoadjointOrbitDistribution`** represents a positive rank-`r` 1D1V phase-space density
  operator `ρ = U Λ U†` (`DistributionFunction{T, 1, 1}`) with both direct `(basis, U, Λ)`
  construction and positive square-root factorisation `(basis, f0; rmax, rtol, rescale_mass)`
  yielding Euclidean-orthonormal Fourier orbitals or `M`-orthonormal B-spline orbitals, mass
  rescaling on truncation, and clean zero-distribution handling.
- **`coadjoint_invariants`** evaluates the exact operator mass, momentum, kinetic energy,
  electrostatic potential energy, total energy, and purity Casimir `Tr(ρ²) / (4π ħ)` on both
  `CoadjointFourierBasis` and `CoadjointSplineBasis`.
- **`wigner_distribution`** evaluates the discrete Wigner phase-space distribution on arbitrary
  `(x_eval, v_eval)` grids using exact `2N` split-Nyquist zero-padded FFT upsampling (or
  shifted trigonometric evaluation off-grid) on Fourier bases and exact periodic B-spline
  evaluation on spline bases, and backs `evaluate(d, x, v)` / `d(x, v)`.
- **`husimi_distribution`** evaluates the non-negative unwrapped periodic Gabor coherent-state
  Husimi readout using shortest periodic displacements in both the periodised Gaussian envelope
  and plane-wave phase, avoiding off-lattice boundary phase jumps on arbitrary velocity grids.
- **`ParityMidpoint` full-order Schur-reduced coupled implicit-midpoint parity integrator (grid
  and spline).** `ParityMidpoint(model, tspan, tstep; background, tol, max_iterations)` advances
  1D1V `GridDistribution` and `TensorSplineDistribution` Vlasov–Poisson models by eliminating
  the odd midpoint state algebraically onto the half-velocity even midpoint and solving the
  reduced nonlinear system by matrix-free Newton–GMRES with the exact analytic Schur JVP. The
  step removes the parity-splitting CFL restriction while preserving quadratic energy
  (`H` or `H̃`), the `L²` Casimir `C₂`, total mass and momentum (up to spline boundary flux),
  and `R`-reversibility to `tol`. On splines it coincides with monolithic `GalerkinMidpoint`.
- **`LowRankParityMidpoint` CFL-free coupled implicit-midpoint dynamical low-rank parity
  integrator (grid and spline).** `LowRankParityMidpoint(rank; tol, minrank, truncation,
  weight_sigma, solver_tol, kl_solver_tol, max_iterations)` advances a
  `LowRankParityDistribution` via `lowrank_step!` on both `LowRankFields1D1V`
  (`PeriodicVelocityClosure`) and `SplineLowRankFields1D1V` (`UnshiftedKineticEnergy` and
  `ShiftedKineticEnergy`). All three substeps (`K`, `L`, `S`) couple `f⁺` and `f⁻` implicitly
  at the midpoint via Schur elimination; the S-step uses precomputed rectangular block
  operators without square zero-padding and caches potential contractions across GMRES inner
  iterations, preserving both quadratic energy and `C₂` on the augmented S-step.
- **Weighted macro-micro moment-preserving truncation (`truncation = :weighted`) for
  `LowRankParitySplitting` and `LowRankParityMidpoint`.** Both low-rank parity methods now
  accept `truncation = :unweighted | :weighted` and `weight_sigma > 0` (defaulting to
  `:unweighted` in `LowRankParitySplitting` for backward compatibility and `:weighted` in
  `LowRankParityMidpoint`); `LowRankParitySplitting{TT, ST, WT}` stores `weight_sigma::WT` as its
  third type parameter (`WT <: Real`). Under `:weighted`, truncation splits off the
  Gaussian-weighted macro projection onto `exp(-v² / (2σ²)){1, v²}` (even) and
  `exp(-v² / (2σ²)){v}` (odd) via oblique projection against `{1, v²}` and `{v}`, keeping
  density, kinetic energy and momentum exact without leaving uncancelled polynomial residuals at
  the velocity boundaries and storing `nfixed = 0` on both `Y.plus` and `Y.minus`. Under
  `truncation = :unweighted`, `lowrank_step!` of `LowRankParitySplitting` throws an `ArgumentError`
  before `iszero(τ)` and before any write when `(Y.plus.nfixed, Y.minus.nfixed) != (2, 1)` (such
  as a state left by a `:weighted` step), whereas `LowRankParitySplitting` with
  `truncation = :weighted` and `LowRankParityMidpoint` accept either `(2, 1)` or `(0, 0)`.
- **The array fields of the coadjoint states other than the 1D distribution are `const`.** `U`
  and `Λ` of `CoadjointOrbitDistribution2D` and `CoadjointOrbitDistribution3D`, `U`, `Λ`, `A2`
  and `E2` of `CoadjointMaxwellState`, and `U`, `Λ` and the vector potential and transverse
  electric field components of `CoadjointMaxwellState2D` and `CoadjointMaxwellState3D` cannot be
  rebound: `st.U = V` throws an `ErrorException`, and `st.U .= V` writes in place. The
  constructors copy every input array, so no two fields of a state share storage and no array of
  these states changes its shape. `A1_bar` and `E1_bar` of `CoadjointMaxwellState` stay
  assignable, and so do `U` and `Λ` of `CoadjointOrbitDistribution`, which the collisional
  `coadjoint_step!` replaces when it changes the rank.
- **A zero solver tolerance stops at a round-off floor in the Newton–GMRES solves of the low-rank
  parity methods, rather than failing every step.** `LowRankParityMidpoint` with `solver_tol = 0`
  or `kl_solver_tol = 0`, and `LowRankParitySplitting` with `stage2_solver = :gmres` and
  `solver_tol = 0`, keep the round-off floor `4 * eps(T)` times a norm of the substep in the
  residual tolerance, as the `:fixedpoint` path does. The norm is that of the substep state in
  `LowRankParitySplitting`, and that of the background term `f0` of each coupled K-, L- or S-step
  in `LowRankParityMidpoint`. The residual a solve can reach grows with the norm of the substep's
  increment `τ R(y₀)`, which the floor does not see. Where that increment is of the order of the
  substep state or smaller, `tol = 0` reaches the floor: on the fixture of
  `test/lowrank/parity_midpoint.jl` (12 × 24 nodes, rank (4, 4), one step of τ = 0.1) with the
  spatial factor `1 + 0.15cos(x/2)` and with `exp(3cos(x/2))`, in `Float64` and `Float32`, on both
  methods. Where the increment is orders of magnitude larger, the floor can lie below the reachable
  residual, and the step then throws `MAXITERS`: with the spatial factor `exp(8cos(x/2))`,
  `‖τ R(y₀)‖` is 1.8e6 to 9.3e6 against a state norm of 1.4e3 to 1.9e3, and in `Float64`
  `LowRankParityMidpoint` stops its S-substep with `solver_tol = 0` at `‖F‖ = 2.49e-9` and its
  K-substep with `kl_solver_tol = 0` at `1.16e-10`, and `LowRankParitySplitting` with `:gmres` and
  `solver_tol = 0` stops its L-substep at `6.63e-8`, while the default tolerances pass. A tolerance
  relative to the solve's scale, such as `solver_tol = kl_solver_tol = 4eps(T)` in
  `LowRankParityMidpoint`, passes on that state in `Float64` and `Float32` (K242).
- **Newton–GMRES Stage-2 solver for `LowRankParitySplitting` (K185).** `LowRankParitySplitting`
  now accepts the keywords `stage2_solver::Symbol = :fixedpoint` (`:fixedpoint` or `:gmres`),
  `solver_tol::Union{Nothing, Real} = nothing` (defaulting at step time to `4096 * eps(T)` for
  `:fixedpoint` and `64 * eps(T)` for `:gmres` in the state's element type `T`), and
  `max_iterations::Integer = 10`, keeping `:fixedpoint` as the default so existing grid and spline
  callers keep their exact path unchanged. Under `stage2_solver = :gmres`, all three Stage-2
  substeps (`K`, `L`, and `S`) solve the affine implicit-midpoint equation with
  `GeometricSolvers.Newton` and matrix-free `GMRES` (`maxiter = 100`, `restart = 30`,
  `FixedForcing(1e-3)`) using exact potential-only Jacobian–vector products (`_kfield_potential!`,
  `_lfield_potential!`, and `_sfield_potential!`) on both `LowRankFields1D1V` (periodic closure)
  and `SplineLowRankFields1D1V` (both `UnshiftedKineticEnergy` and `ShiftedKineticEnergy`), with
  no `nx × nv` array allocation (`< nx * nv ÷ 2` elements per allocation at `512 × 512`, rank
  `(4, 4)` under `Profile.Allocs`). Non-convergence on any substep throws an `ErrorException`
  naming the substep, status code, residual norm, and iteration count while rolling back `Y.minus`
  so `Y` stays unchanged; non-finite states or Euler predictors return without throwing so
  truncation reports `status = false`, while finite residual-scale overflow throws an
  `ErrorException`.
- **A globalized Newton step of the `MetriplecticLenardBernstein` midpoint path of
  `CollisionIntegrator` backs off from a trial outside the velocity domain, and the default method
  runs its second member after such a trial.** The residual of the solve is `NaN` at a trial point
  where the model throws a `DomainError` (a particle outside the velocity domain, an invalid value
  of the projected distribution), for
  every `method`, where the solve stopped on the first such trial before. A globalization of
  GeometricSolvers (a line search, the dogleg, Levenberg–Marquardt) then shortens the step.
  `Picard`, `Anderson` and `Broyden` stop `NONFINITE` at the first `NaN` residual, and a
  `Fallback` runs its next member, so the default `method` now tries its damped second member
  when the first leaves the domain. A solve that does not return `SUCCESS` after such a trial
  (`NONFINITE`, `MAXITERS`, `STALLED`) throws the last `DomainError` of the model that its trials
  met, and an accepted state outside the domain throws the `DomainError` of the model too (K36);
  a failed solve without such a trial throws the "did not converge" error as before. The default
  step at `ti ≥ 4` still allocates 0 bytes. The `Landau` midpoint path of `CollisionIntegrator`
  and `discrete_gradient_step!` refuse every method that reads a Jacobian, so they do not change;
  the trial `DomainError` is caught for particle `MetriplecticLenardBernstein` and for the pure
  B-spline models (`_catch_trial_domain_error`), and not for particle `Landau`.
  `Backtracking` ends `MAXITERS` after such a trial (K182); on the fixtures of
  `test/integration/metriplectic_solve.jl`, `DogLeg`, `LevenbergMarquardt` and `StrongWolfe`
  converge to the root of the default method. This does not address the positivity failures K8
  and K94, where the exact solution has `f_s ≤ 0`. The testset "a trial outside the velocity
  domain" checks each case.
- **`UnshiftedKineticEnergy`** is the default kinetic-energy gauge (`energy_gauge =
  UnshiftedKineticEnergy()`) of `VlasovPoisson(::TensorSplineDistribution, ::Potential)` and
  `SplineLowRankFields1D1V`, keeping the unshifted Hamiltonian `h = ϕ(x) + v²/2` and energy `H` on
  any velocity domain.
- **`ShiftedKineticEnergy`** is the opt-in shifted kinetic-energy gauge (`energy_gauge =
  ShiftedKineticEnergy()`) of `VlasovPoisson(::TensorSplineDistribution, ::Potential)` and
  `SplineLowRankFields1D1V` on a symmetric velocity domain `[-V, V]`. It uses
  `h̃ = ϕ(x) + (v² - V²)/2`, eliminating the `O(V² / (h_x h_v))` boundary-streaming stiffness of the
  cyclically averaged spline bracket while conserving the shifted quadratic energy
  `H̃ = H - (V²/2) M` and the `L²` norm and preserving the boundary mass flux; it propagates to
  `GalerkinMidpoint` and `ImplicitMidpointSubsteps` automatically. Requires exact endpoint symmetry
  (`leftendpoint(domain(vbasis)) == -rightendpoint(domain(vbasis))`) on any uniform or nonuniform
  symmetric velocity mesh, throwing an `ArgumentError` otherwise; invalid `energy_gauge` values
  throw a `TypeError`.
- **`ParitySplitting` on `TensorSplineDistribution`** extends the full-order parity Strang
  splitting to the spline 1D1V Vlasov–Poisson model on a clamped `Free()` `BSplineBasis` over a
  symmetric `UniformMesh` `[-V, V]`, supporting both `UnshiftedKineticEnergy` and
  `ShiftedKineticEnergy` gauges. It accepts a default `x`-mean background, a velocity vector
  `f0(v)`, or an `x`-dependent `R_v`-even `nx × nv` matrix background `f0(x, v)` (via new matrix
  overloads of `parity_split` and `parity_merge`), and selects the Stage 2 midpoint linear solver
  through `stage2_solver` (`:fixedpoint` by default with `tol = 4096 * eps(T)`, or `:gmres` using
  GeometricSolvers' `Newton` + `GMRES` with the exact affine JVP and `tol = 64 * eps(T)`).
  `run!(method, h5file)` writes the HDF5 `z` and `t` datasets in `T`, closes the file on any
  error, and leaves `model.distribution.coefficients` untouched when Stage 2 fails to converge.
- **`ParitySplitting`** is the parity Strang splitting of the grid 1D1V Vlasov–Poisson model, at
  full rank on the grid. On a velocity grid symmetric about 0 it writes the state as
  `f = 1 ⊗ f0 + f⁺ + f⁻`, with an even background `f0` over `v`, and takes a step as a half step
  of the odd part `f⁻`, an implicit midpoint step of the even part `f⁺` with `f⁻` frozen, and a
  second half step of `f⁻`. The discrete energy depends on `f⁺` alone and the `f⁺` step is
  skew-gradient for it, so the splitting keeps the energy to the tolerance of the `f⁺` solve; it
  is of second order and keeps the mass. The `f⁺` solve is GeometricSolvers' `Newton` with the
  matrix-free `GMRES` and a Jacobian–vector product, to the residual test
  `‖F‖₂ ≤ tol ‖1 ⊗ f0 + f⁺ + f⁻‖₂` with `tol = 4eps(T)` by default; a solve that does not converge
  throws an `ErrorException`. `ParitySplitting(model, tspan, tstep; background, tol,
  max_iterations)` refuses a velocity grid that is not symmetric, a background that is not even,
  depends on `x`, or is not a vector of `nv` values, non-finite input, a step that is not finite
  and positive, a time span that is not finite or runs backward, a negative or `NaN` tolerance,
  and an iteration limit outside `0:typemax(Int32)`. `run!(method, h5file)` writes the HDF5
  layout of `run!(::GeometricIntegrator, h5file)` on the same time grid.
- **`parity_split`** splits grid values `f` into the even part `f⁺` about a background `f0` and
  the odd part `f⁻`, by the reflection `v ↦ -v` of the velocity nodes.
- **`parity_merge`** returns `1 ⊗ f0 + f⁺ + f⁻`, and inverts `parity_split`.
- **`LowRankParityDistribution`** is the state of the parity splitting in low-rank form: the even
  background `f0` and two `LowRankDistribution`s, the even part `f⁺` with the fixed velocity
  modes `{1, v²}` (`nfixed = 2`) and the odd part `f⁻` with the fixed mode `v` (`nfixed = 1`).
  Every column of the two velocity bases is even or odd bit for bit, by a weighted QR on the half
  grid. `LowRankParityDistribution(dist, (r⁺, r⁻); background)` factorises a `GridDistribution`
  with the background rule of `ParitySplitting`, and keeps the density, the momentum and the
  kinetic energy at every x node; it refuses a velocity grid that is not symmetric, a background
  that is not even, depends on `x` or is not a vector of `nv` values, non-finite input, and ranks
  outside `2:min(nx, cld(nv, 2))` and `1:min(nx, fld(nv, 2))`. `GridDistribution(Y)` forms the
  values.
- **`LowRankParitySplitting`** is the low-rank parity splitting, a method for `lowrank_step!` on
  a `LowRankParityDistribution`: a half step of `f⁻` that adds the exact low-rank increment of its
  constant right-hand side, a step of `f⁺` with `f⁻` frozen that is an augmented BUG step with its
  S-step on the closed spatial space `[X̂, 1, G X̂]`, and a second half step of `f⁻`. Its substeps
  are implicit midpoint steps, solved by fixed-point iterations until the residual of an iterate
  is at most `4096 eps(T)` of its increment plus `4 eps(T)` of the start; on the grid two
  iterations solve each substep exactly, and a substep stops there after one residual check. A
  substep whose residual is above that after 10 iterations throws an `ErrorException` that names
  the substep, and the step then leaves the state as it was. Its truncations keep the moments of
  the fixed modes exactly and leave an upper triangular `S`, so on the grid the step keeps the
  energy and the mass to round-off by its formulation; it keeps `nfixed`, and evaluates its
  fields on the factors without a reconstruction of `f`; its workspace depends on the augmented
  ranks. `LowRankParitySplitting(rank; tol, minrank)` takes the ranks, the
  tolerances relative to the norm of each part, and the least ranks of `f⁺` and `f⁻`; the ranks
  stay fixed by default, and a tolerance of 1 or more keeps the least rank. On the grid the step
  runs on the fields of the periodic velocity closure only, and refuses another closure. It
  refuses a state with a rank below `minrank`. A step of `τ = 0` returns the state unchanged. A
  substep that leaves a non-finite core does not throw: its part keeps the rank that it has at
  the start of the substep, with a core of `NaN`.
- **`LowRankParitySplitting` steps a spline state.** `LowRankParityDistribution(dist, (r⁺, r⁻);
  background)` factorises the coefficients of a `TensorSplineDistribution` on its
  `SplineFactorSpace`, with a clamped velocity basis of a uniform mesh of a symmetric interval,
  where the reversal of the velocity coefficients is the reflection `v ↦ -v`. Its fixed modes are
  the L² projections of `{1, v²}` and `v`, its velocity bases are orthonormal in the mass matrix
  `Mv` and even or odd bit for bit, and it keeps the density, the momentum and the kinetic-energy
  coefficients `F Mv c` of the coefficients `F`, for `c` those of `1`, `v` and `v²`; it refuses
  what the grid factorisation refuses, and a velocity basis that is not symmetric.
  `TensorSplineDistribution(Y)` forms the coefficients. `lowrank_step!(Y,
  LowRankParitySplitting(rank), VlasovMethods.SplineLowRankFields1D1V(space), t, τ)` takes the
  step of the grid with the L² inner products of the space and the factored fields of the spline
  Galerkin model, without an `nx × nv` array: the bytes of a step at rank (4, 4) grow by a
  factor of about 2 from `nx = nv = 256` to `512`, and no single allocation holds `nx nv / 2`
  elements or more. Over 400 steps of `τ = 1e-3` from the state
  `(1 + 0.2 cos(x/2)) M(v) (1 + 0.3 v)` on 16 × 32 cubic splines of [0, 4π) × [−7.5, 7.5] at
  the ranks (6, 6), (4, 4) and (2, 1), the energy of the spline model drifts by at most 1.1e-14
  in Float64 and 1.3e-5 in Float32. The mass is not kept: the averaged bracket of the spline
  model moves it by the boundary flux at `±V`, where `f` does not vanish. The `f⁻` substep is an
  explicit increment, so the step is stable only for small `τ` against the spectral radius of
  the field, 523 at that state. A mismatched built-in workspace (wrong kind, element type, or
  grid/spline space) throws an `ArgumentError` before any substep.
- **`ImplicitMidpointSubsteps`, implicit-midpoint substeps of `ProjectorSplitting`**, a reference
  method for the energy. `ProjectorSplitting(composition; substeps = ImplicitMidpointSubsteps())`
  makes each K-, S- and L-substep one implicit-midpoint step of the bracket at the Hamiltonian
  gradient projected onto the factors that the substep keeps fixed, `P_V h`, `P_X P_V h` and
  `P_X h`, so each substep keeps the discrete Hamiltonian and the L² norm up to the tolerance of
  its solve. `:lie` is K(τ) S(τ) L(τ), and `:strang` the symmetric K(τ/2) S(τ/2) L(τ) S(τ/2)
  K(τ/2) with self-consistent fields, in place of the frozen-potential Strang of the RK4
  substeps. `projected = false` takes the plain gradient, which does not keep the energy: the
  control. Each substep solves with GeometricSolvers' `Newton` and `GMRES` under
  `EisenstatWalkerChoice2`, through the analytic product of the quadratic field, from the explicit
  Euler predictor, with the residual test `‖R‖₂ ≤ tol ‖y₀‖₂`
  (`f_reltol = 0, rate_test = false`); `tol` is `32 eps(T)` by default, and `max_iterations` 50.
  A solve that does not return `SUCCESS` throws an `ErrorException` that names the substep, the
  return code and `‖R‖₂/‖y₀‖₂`, and leaves the state as it was. A step refuses, with an
  `ArgumentError` and before any solve, a non-finite `τ` and a `τ` that is zero in the element
  type of the state (`1e-50` in `Float32`), a non-finite entry of `X`, `S` or `V`, a `tol`
  outside `[eps(T), 1)`, a field of another type than `LowRankFields1D1V` and
  `SplineLowRankFields1D1V`, a workspace whose kind, element type, or grid/spline space does not
  match the state's factor space, and a field of the `BoundedVelocityClosure`. The fields are
  evaluated on the factors for a separable gradient of
  rank 2, without the `nx × nv` array; each substep computes the terms of the factor that it keeps
  fixed once for its solve.
  Over 10⁴ steps of `τ = 0.05` on an 8 × 16 grid
  at rank 4, the largest relative drift of the energy and of the L² norm stays below
  `8 · (substeps per step) · (steps) · eps(T)`, in `Float64` at `tol = 1e-14` and in `Float32` at
  the default `tol`; the plain-gradient control drifts by more than ten times that.
- **`ProjectorSplitting` takes the keyword `substeps`**, stored in the field `substeps` whose type
  is the new second type parameter, `ProjectorSplitting{C, B}`. Its default `nothing` keeps the RK4
  substeps and their results; `ProjectorSplitting{:lie}` and `ProjectorSplitting{:strang}` still
  match every `B`. Any other value than `nothing` or an `ImplicitMidpointSubsteps` throws an
  `ArgumentError`.
- **`TensorSplineDistribution`** is a 1D1V distribution `f(x, v) = Σᵢⱼ A[i, j] Bᵢ(x) Cⱼ(v)` on a
  periodic B-spline basis in `x` and a B-spline basis in `v` that reproduces `v²`, such as a
  clamped (`Free()`) cubic basis, with the `nx × nv` coefficient matrix `A` in the layout of a
  `GridDistribution`'s values. It is built from a coefficient matrix or as the L² projection of a
  function `f(x, v)`. `evaluate(dist, x, v)` evaluates it at real numbers or at one-element
  vectors, and `dist(x, v)` or `dist([x], [v])` at those of its element type.
  `VlasovPoisson(dist, potential)` on it, with a `PoissonSolverSpline` potential on its x-basis,
  is the spline Galerkin model of 1D1V Vlasov–Poisson whose field is the cyclic average of the
  Galerkin form `T(a, b, c) = ∫∫ a {b, c} dx dv`: on clamped velocity splines `T` keeps boundary
  terms in `v`, and the average is totally antisymmetric, so the field keeps the quadratic energy.
  The mass is not kept where `f` reaches the ends of the velocity domain: its rate is the boundary
  flux `(1/3) ∫ φ' (f(x, V) − f(x, −V)) dx`.
- **`GalerkinMidpoint`** is the implicit midpoint rule of the spline Galerkin model, with a
  Newton–GMRES solve on GeometricSolvers to `‖F‖₂ ≤ tol ‖A‖₂`, `tol = 4eps(T)` by default. It keeps
  the energy to the solve. The four files `test/verification/spline_galerkin_*.jl`, in a test
  group `galerkin` of their own, assert a relative energy drift of at most `1e-12` in `Float64`
  and `1e-4` in `Float32` over 10⁴ steps of `τ = 0.05` from a Landau state on 16 × 100 splines of
  `[0, 4π) × [−25, 25]`, and the Landau and two-stream rates on 64 × 128 splines. The group runs
  on Ubuntu × Julia 1 for a pull request and a push, and on every entry for the weekly, tag and
  manual runs. `run!(method, h5file)` writes the states and the times as
  `run!(::GeometricIntegrator, h5file)` does, and a solve that does not converge raises an error
  that names its return code.
- **`SplineFactorSpace`** is the second factor space of `LowRankDistribution`: the coefficient
  vectors of the periodic x-basis and of the velocity basis of a `TensorSplineDistribution`, with
  the L² inner products of the two mass matrices. `SplineFactorSpace(xbasis, vbasis)` and
  `SplineFactorSpace(dist)` take the bases that `TensorSplineDistribution` takes and refuse the
  others with the same exception types; the factors are orthonormal in the mass matrices, by the
  Householder QR of the upper Cholesky factor times the factor.
  `LowRankDistribution(space, F, r; fixed)` and
  `LowRankDistribution(dist::TensorSplineDistribution, r; fixed)` factorise a coefficient matrix
  with the algorithm of the grid factorisation in the L² norm, so the velocity modes of `fixed`,
  such as the coefficients of `1`, `v` and `v²`, keep their moments; `TensorSplineDistribution(d)`
  forms the coefficients `X S Vᵀ`. The unexported workspace `SplineLowRankFields1D1V(space)` adds
  methods of `_kfield!`, `_lfield!`, `_sfield!` and `_potential!` that evaluate the projections of
  the field of the spline Galerkin model on the factors, without the `nx × nv` array, and the
  methods through which `lowrank_step!(Y, ProjectorSplitting(c), w, t, τ)` steps a spline state;
  `LowRankParitySplitting` steps one too, as its own entry says.
  The projected field keeps the energy when `1` and `v²` lie in the span of `V`, and moves the
  mass at the full-order mass rate, one third of the boundary flux, when `1` does. The unexported
  `reflect_v(space, A)` reverses velocity coefficients, the reflection `v ↦ -v` on the clamped
  `Free()` velocity basis of a uniform mesh of a symmetric interval. It throws an `ArgumentError`
  for any other basis, a `RecombinedBSplineBasis` included: a one-sided basis such as
  `(Constraint(0,0,0,1), Free())` of degree 3 reproduces `v²` and passes the constructor, but its
  reversed coefficients do not represent `f(-v)`. The fields on factors of one parity have the
  grading of the parity splitting.
- **`BUG`, `AugmentedBUG` and `MidpointBUG`** step a low-rank spline state,
  `lowrank_step!(Y, method, w, t, τ)` with `Y` on a `SplineFactorSpace` and the workspace
  `w = SplineLowRankFields1D1V(space)` of the same element type. The algorithm is that of the
  grid with the weights of the grid replaced by the inner products of the space: the bases are
  orthonormal in the mass matrices, the S-steps start from `(X̂ᵀ Mx X) S (Vᵀ Mv V̂)`, and the
  tolerance of `AugmentedBUG(tol; rmin, rmax)` bounds the L² norm of the discarded part. The
  contract of the grid step holds, its non-finite τ, its rank bounds and its non-finite cores
  included, and `LowRankIntegrator` and `run!` run a spline state. The grid steps keep their
  arithmetic. The unexported `_cholesky_qr` of the spline space returns the full basis of a
  direction for a matrix of more columns than functions, which the augmented bases need for
  `2r > nx`; `orthonormalize_x` and `orthonormalize_v` still refuse such a matrix with the same
  `ArgumentError`.
- **`ImplicitMidpointSubsteps` steps a low-rank spline state**:
  `lowrank_step!(Y, ProjectorSplitting(c; substeps = ImplicitMidpointSubsteps()), w, t, τ)` with
  `Y` on a `SplineFactorSpace` and `w = SplineLowRankFields1D1V(space)`. The step code, the
  solves and the compositions are those of the grid; new methods of the internal substep fields,
  products and caches for the spline workspace evaluate the cyclically averaged spline bracket at
  a separable gradient on the factors, without the `nx × nv` array, at the projected gradient
  `Q Ĥ`, `Ĥ = ϕ ⊗ 1 + 1 ⊗ c_k` in coefficients, with the projections `P_V b = V Vᵀ Mv b` and
  `P_X a = X Xᵀ Mx a` in the mass matrices. Each substep keeps the energy of the spline model and
  the L² norm `tr(Fᵀ Mx F Mv)` up to the tolerance of its solve; a test bounds the drift over
  200 steps by `8 · s · N · tol`, with `s` substeps per step. A step refuses a grid workspace on
  a spline state and a spline workspace on a grid state with an `ArgumentError` that starts
  "ImplicitMidpointSubsteps takes a field of the state's factor space", and a field of another
  type with one that names both workspace types.

### Bug Fixes

- **`mehler_density`, the `density` of `AnisotropicBiMaxwellian`, `velocity_moments`,
  `decay_rate` and `anisotropy_decay_rate` evaluate in `BigFloat` on Windows.**
  `frexp(::BigFloat)` returns its exponent as a C `long`, which is `Int32` on Windows, and the
  scale-safe mantissa-exponent helpers of `src/collisions/diagnostics.jl` accepted only an `Int`
  exponent, so every function that reaches them with a `BigFloat` stopped with a `MethodError`
  there. The helpers and the exponential decay-rate fit take any `Integer` exponent.
- **`test/helpers/generate_collision_reference.jl` regenerates the pinned collision references
  again.** It called the removed `Picard_iterate_over_particles` and stopped with an
  `UndefVarError`, so the reference of the metriplectic midpoint step could not be rewritten. It
  takes that step with `CollisionIntegrator(model, Δt; scheme = MidpointScheme())` and `step!`.
  The regenerated files in `test/data/` agree with the committed ones to a relative `6.7e-16` at
  most, below the `64 eps` tolerance of the pins.
- **`scripts/landau.jl --rate-check` runs the rate check and nothing else.** It writes
  `<stem>_rate.md` and the record `<stem>_rate.hdf5`, runs no time integration, writes no figure,
  and exits non-zero where a check fails. It ran the bimaxwellian `γ = 0` case afterwards, so its
  exit status also depended on that run, which stops early at the default final time (K275).
- **Every documented `scripts/landau.jl` command exits 0: the default final times end below the
  times at which some runs stop (K275).** `pairwise` on `bimaxwellian` ends at `t = 0.02` at
  `γ = 0` and at `t = 0.5` at `γ = −3`; on `ring` at `γ = −3`, `pairwise` ends at `t = 0.002` and
  `particle-spline` at `t = 0.04`. These runs stop at a time that no smaller step moves, so the
  relaxation of these runs to their equilibrium is not reached with the defaults; K275 holds the
  stopping times. The other cases and methods keep their final times.
- **The convenience constructor `SplineDistribution(xdim, vdim, nknots, s_order, domain, …)`
  allocates its coefficients in the floating-point type of its mesh.** It allocated them with
  `zeros(Float64, …)`, so a `Float32` `domain` gave `Float64` coefficients on a `Float32` basis.
  The coefficients take `float(eltype(mesh))`: the type of `domain`, promoted with
  `length_big_cell` where that is positive, and `Float64` for an integer `domain`, as before.
- **A warm `coadjoint_step!` and `coadjoint_maxwell_step!` on `CoadjointSplineBasis` allocate
  0 B, and the spline steps run faster (K226, 1D2V only).** Each Picard iteration refactorises two
  Padé-[2/2] matrices `M + c V`, in 1D2V for every `p₂` slice; they are banded modulo `N`. The
  steps factorised them with UMFPACK in `ComplexF64`, whose `lu!` allocates, and copied every
  right-hand side into a `ComplexF64` buffer and back. They now use SimpleSplines'
  `CyclicBandedLU`, an LU without pivoting in `Complex{T}` that refactorises and solves in place;
  it exists for these matrices, since `Im c ≠ 0` for every nonzero step. The `RHS`, `RHS_lu` and
  `C_lu` buffers of both workspaces are gone. In `Float64` the orbitals after 19 steps agree with
  UMFPACK's to a relative `3e-14`. In `Float32` the solve now runs in `ComplexF32`, and they differ
  by a relative `2e-5`. Measured with `scripts/coadjoint_spline_step_cost.jl` (cubic splines,
  `τ = 0.05`, rank 8 in 1D1V and 4 ranks × 4 `p₂` slices with `diamagnetic = false` in 1D2V, one
  BLAS thread, Julia 1.13.5, median of 15 warm steps, the first of two cold runs per tree; the
  second agrees within 7 %, and its bytes are equal). The base is `cb64e2ea` with SimpleSplines
  0.5.0; the change was measured with SimpleSplines 0.6.1, whose `CyclicBandedLU` 0.6.4 leaves
  unchanged:

  | step | `T` | `N` | base bytes | base ms | bytes | ms |
  |:--|:--|--:|--:|--:|--:|--:|
  | `coadjoint_step!` | Float64 | 64 | 1679808 | 0.85 | 0 | 0.50 |
  | `coadjoint_step!` | Float64 | 256 | 3333760 | 1.32 | 0 | 0.88 |
  | `coadjoint_step!` | Float64 | 1024 | 6160192 | 2.83 | 0 | 1.92 |
  | `coadjoint_step!` | Float32 | 64 | 559936 | 0.35 | 0 | 0.22 |
  | `coadjoint_step!` | Float32 | 256 | 1666880 | 0.68 | 0 | 0.47 |
  | `coadjoint_step!` | Float32 | 1024 | 6160192 | 2.73 | 0 | 1.93 |
  | `coadjoint_maxwell_step!` | Float64 | 64 | 6722304 | 2.47 | 0 | 1.34 |
  | `coadjoint_maxwell_step!` | Float64 | 256 | 13337472 | 4.06 | 0 | 2.30 |
  | `coadjoint_maxwell_step!` | Float32 | 64 | 2240768 | 1.03 | 0 | 0.53 |
  | `coadjoint_maxwell_step!` | Float32 | 256 | 6668544 | 2.13 | 0 | 1.18 |

  The `[compat]` floors rise to `SimpleSplines = "0.6.4"`, `GeometricBrackets = "0.4.2"` and
  `PoissonSolvers = "0.9.1"`; the entry on SimpleSplines 0.9 under Breaking Changes raises them
  further. The last two are the first versions that admit SimpleSplines 0.6.
  SimpleSplines 0.6.1 is the first with `CyclicBandedLU`; 0.6.2 and 0.6.3 refuse the invertible mass
  matrix on a domain of very wide cells because their circulance defect bound overflows, and 0.6.4
  bounds it without overflow (K244): with 0.6.2, `CoadjointSplineBasis((-floatmax(T) / 64, 0), 16,
  3; hbar = 1)` threw an `ArgumentError` ("has a zero eigenvalue") in `Float64` and `Float32`,
  although the mass matrix is invertible.
- **A 1D1V spline step whose Padé matrix entries overflow throws `ErrorException`, as its
  docstring states.** `coadjoint_step!` on `CoadjointSplineBasis` wrote `M + c V` without a
  finiteness check, so with `c V` beyond `floatmax(T)` the factorisation threw instead: UMFPACK's
  `SingularException` before the switch above, `CyclicBandedLU`'s `ArgumentError` after it (on
  `L = 4π`, 16 cubic elements, `hbar = 0.1`, `Λ = [6000, 4000]`, `τ = 0.05 floatmax(T)`). It now
  checks the entries as the 1D2V step does, and throws `ErrorException("coadjoint_step!: spline
  Padé matrix overflowed in T")`; `d.U` is restored in every case.
- **`wigner_distribution`, `husimi_distribution` and `coadjoint_invariants` of a
  `CoadjointOrbitDistribution` check the shape of `d.U` and `d.Λ`.** Both fields are assignable,
  and the kernels index them `@inbounds`, so a `U` with other than `length(d.basis)` rows or a `Λ`
  of other than `size(d.U, 2)` entries gave a wrong result or read and wrote out of bounds, up to
  a segmentation fault. All three now throw a `DimensionMismatch`, with the messages of the shape
  check of `coadjoint_step!`.
- **A time axis spans the whole run, from its first to its last time, with no padding.**
  `plot_series`, `plot_groups`, `plot_conservation`, `plot_entropy` and `plot_error` set the limits of
  their `x` axis to `t[1]` and `t[end]`, and `plot_damping` to the smallest first and the largest
  last time of its runs. Before, Makie fitted the axis to the drawn points and padded it by 5 % on
  each side, so a run's figure started before its initial time. `plot_conservation(t, quantities)` and `plot_error`,
  which drop the zero drift or error at `t[1]` from a logarithmic axis, fitted their axis to the
  times from `t[2]`, so it started before or after `t[1]` with the number of times: after it for
  fewer than 22 evenly spaced times. `plot_damping` cuts its dashed `reference` line at that span
  before it draws it, keeping the points inside the span and the line's values at the two ends, so
  its `y` axis fits only what is drawn within the span. Where `t` is not sorted, `t` holds a time
  that is not finite, such as a `NaN` whose pair is dropped from a line, or `t[1] < t[end]` does
  not hold, as for one time, Makie still chooses the limits. `plot_damping` applies the same rule to
  the `t` of every run, and sets no span unless all of them are sorted and finite. It draws the
  reference whole where its own `t` is not sorted or holds a time that is not finite.
- **The Dirichlet potential of `CoadjointSineBasis` converges as `K⁻⁴` instead of `K⁻²`, and
  `energy_potential` is the functional whose gradient is the kick (#218).** The uniform
  neutralising background is now solved in closed form,
  `ϕ = DST-solve(n) - n̄ (x - a)(b - x)/2`, instead of being pushed through the DST-I, whose
  sine expansion of a constant converges slowly at the walls. For a smooth mode-1 state (`Float64`)
  the relative max error of `ϕ` is `6.2e-3 → 4.8e-5` at `K = 16`, `4.2e-4 → 2.2e-7` at `K = 64`
  and `2.7e-5 → 9.0e-10` at `K = 256`. The `energy_potential` of `coadjoint_invariants` on this
  basis is now `½ hx Σ_j (n_j ϕ_j - n̄ q_j n_j) + mass² L / 24` with `q = (x - a)(b - x)/2`. The
  last term is the background energy `½ n̄² ∫ q dx = ½ n̄² L³ / 12`, evaluated exactly instead of by
  the node sum `hx Σ q_j`, which carried a `K⁻²` error. It depends on the mass alone, so the
  gradient of the reported energy with respect to `n_j` is still `hx ϕ_j` up to a constant, and
  the kick stays a gradient of the reported energy. For the mode-1 state on `(0, 2)` with
  `ħ = 0.3` (`Float64`) the relative error of `energy_potential` against the exact `L/(16π²)` is
  `+1.19e-3 → 9.1e-8` at `K = 16` and `+2.11e-5 → 7.5e-12` at `K = 64`. Results computed with this
  basis since #218 change in the `ϕ` and potential-energy digits accordingly.
- **`using VlasovMethods` leaves the global logger alone, and Logging and TerminalLoggers are no
  dependencies.** The module body called `global_logger(TerminalLogger())`, which ran when the
  package precompiled and never in the session that loads it, so the logger of a session was a
  `ConsoleLogger` before and after `using VlasovMethods`. The call and the two dependencies are
  removed; no behaviour changes.
- **`IntegratorParameters` that compare equal hash equally.** `==` compared the fields, and
  `hash` was the default identity hash, so equal parameters were two keys of a `Dict` or a `Set`.
- **`reduced_integrate_vp` refuses `χ = Inf`**, with the `ArgumentError` of `integrate_vp`: both
  marches take a finite, positive timestep scale.
- **`Bump`, `BumpOnTail` and `SumMaxwellian` promote their parameters to one type.** A `Float32`
  or an integer keyword of `Bump` or `BumpOnTail` threw a `MethodError`, and
  `SumMaxwellian(mean_one = 0, var_two = 2.5)` an `InexactError`, because the element type was
  that of the defaults or of `mean_one` alone.
- **The Landau step starts from a third-order guess.** From the fourth step on,
  the Landau midpoint path of `CollisionIntegrator` with `MidpointScheme` (which replaces
  `Picard_iterate_Landau_nls!`, see Breaking Changes) extrapolates the guess by Hermite
  interpolation. `Picard_iterate_Landau_nls!` took the midpoint vector fields of the last two
  steps as the derivatives at their end points, which made the guess second order in `Δt`. The
  path takes the linear extrapolations of the two midpoint fields to the end points,
  `(3s₁ - s₂)/2` and `(s₁ + s₂)/2`, at no extra vector-field evaluation, and the guess is third
  order. On the 256-particle fixture of `test/integration/landau_solver.jl`
  (`ν = 0.7`, `abstol = 1e-12`), the default method takes 6 instead of 8 evaluations per step at
  `Δt = 1e-3` from the fourth step on. Over 20 steps, the states agree with those of the old guess
  to `4e-14`.
- **`CoadjointMaxwellSplitting` with `diamagnetic = true` has no non-uniform plasma-frequency
  stability step limit up to the tested `ωp·dt = 3.5` (K190, #196).** The 1D2V
  `coadjoint_maxwell_step!` split the non-uniform plasma response between the potential and the
  kinetic substeps, so a non-uniform perturbation grew from `ωp·dt = 0.9` on (on `L = 4π`,
  `N = 16`, `ωp = 2`), and on `CoadjointSplineBasis` a uniform state grew from its rounding-level
  content. With `diamagnetic = true` and `ωp ≠ 0`, the substep between the two halves of the
  electromagnetic rotation is now one implicit plasma substep: the Cayley transform of the kinetic
  and potential Hamiltonian at frozen `A1_bar` and `A2`, with the potential of the mean of the old
  and new density, solved by a preconditioned Picard iteration with Anderson acceleration. It is
  exactly unitary in the metric of the basis, so orthonormality and the purity Casimir stay at
  round-off, and keeps order 2 and order 4 in the Strang and Yoshida compositions. On the issue's
  fixture, a `1e-10` seed in `A2` or in the orbital stays below `1e-6` over 500 steps up to
  `ωp·dt = 3.5`, on both bases and both orders.
  The step is not the same as before. It removes the plasma *stability* limit and adds a kinetic
  *accuracy* condition: its Cayley transform reproduces the exact kinetic phase of an occupied
  Fourier mode only up to a phase of `π/2` per substep, so a state with a wide spread of kinetic
  frequencies can need a smaller step than with `diamagnetic = false`, also at small `ωp·dt`
  (the state of K223 errs by `1.17` at 64 steps, against `4.5e-4`), and the result jumps as
  `ωp → 0`, where the step takes the exact explicit split (K223). Its error constant is larger
  than that of the explicit split at both orders (on a smooth perturbed state, in the asymptotic
  range of both methods, the error of `diamagnetic = true` is about 1.5 times that of
  `diamagnetic = false` at order 2 and about 20 times at order 4 on the Fourier basis, and 2.3 and
  49 times on the spline basis; at order 4 the ratio grows at larger steps), and `tol` and
  `max_iterations` now also bound a Picard iteration on `CoadjointFourierBasis`, which throws
  `ErrorException` and rolls back all five state fields when it does not converge. The Picard
  iteration converges only up to a step that depends on the state: on a perturbed state with 32
  cubic spline elements, order 4 throws at `ωp·dt = 5.16` (K222). A warm step allocates 0 B on
  both bases; on `CoadjointSplineBasis` it allocated before. A `Bool` step now throws
  `ArgumentError`. `diamagnetic = false`, and a state with `ωp = 0`, keep the explicit split.
  Order 4 grows on the issue's fixture at `ωp·dt = 20` (K224).
- **One Nyquist convention for the 2D and 3D coadjoint Poisson solve, structural residuals
  documented, and a discrete continuity test (K200, K205, K208).** The Poisson Green multipliers
  `G_hat` of `CoadjointFourierBasis2D` and `CoadjointFourierBasis3D` are now zero at every mode
  with a Nyquist index `N ÷ 2 + 1` along any axis (closing K208). The Nyquist-zeroed first
  derivative drops only the field component along a Nyquist axis, and the Leray projection only
  the own-axis Nyquist plane of each transverse component, so this filter is an additional one:
  it removes every charge mode whose field would carry only part of its potential energy. This changes behaviour
  for a charge at a Nyquist index: it now has no potential, no longitudinal field and no share of
  `energy_E_long` or `energy_potential`, so the potential kick of `coadjoint_step!` and
  `coadjoint_maxwell_step!` no longer acts on it. Before, `energy_E_long` counted the Nyquist
  modes that `Ex`, `Ey` (and `Ez`) dropped: for a 2D charge with x-, y- and mixed Nyquist modes,
  the field energy of the returned `Ex`, `Ey` was 40 % of `energy_E_long`, and 25 % in 3D; it now
  equals it to round-off, in both 2D and 3D. `coadjoint_invariants` and
  `coadjoint_maxwell_invariants` return no Gauss's law residual in 1D, 2D or 3D: `-Δϕ` of the
  potential that the same Poisson solve returns measures round-off only and detects no Gauss-law
  violation (closing K200). The docstrings and the manual state that the 3D `div_B_error` is a
  structural identity that measures round-off only and detects no nonzero `∇ · B`; it stays in
  the returned `NamedTuple` (closing K205), and its test assertions in `test/coadjoint/` say that
  they are round-off checks.
  New tests check what the residuals cannot: a charge at a Nyquist index gives `Ex`, `Ey` (`Ez`)
  whose field energy equals `energy_E_long`, and each kinetic substep of the 2D and 3D
  Vlasov–Maxwell step satisfies the discrete continuity equation
  `q (n1 - n0) + ∂ ΔQ = 0` between the change of the density and the current that it deposits,
  on every mode off the Nyquist plane of its axis, at 0.7–2.1 `eps(T) · |q| max n` in `Float32`
  and `Float64`. A current off by 1 % gives a residual of 1e-2, a current of the wrong sign one of
  2.5 to 13, against a bound of `64 eps(T) · |q| max n`.
- **Unified parity midpoint iteration, finite-overflow guard, and shifted-gauge low-rank parity
  coverage (K163, K165, K166).** Full-order spline `ParitySplitting` (`:fixedpoint` Stage 2) and
  `LowRankParitySplitting` (`_midpoint`) now share one implicit-midpoint fixed-point helper
  `_parity_midpoint`. Any non-finite iterate (`!all(isfinite, ynext)`) is returned immediately
  without throwing, so low-rank truncation reports a false step status (closing K163). The
  full-order spline step has no status, so it throws an `ErrorException` on a non-finite iterate,
  and `run!` leaves the coefficients unchanged, as before. When all iterates are finite and the
  difference norm `r = norm(ynext .- y)` overflows (`!isfinite(r)`), `_parity_midpoint` throws an
  `ErrorException` instead of returning a diverged finite iterate (closing K166); when
  `norm(y .- y₀)`, `norm(y₀)`, or `F0 .+ fp` overflows on finite iterates, the increment and
  round-off floor are scaled by a power of two without dividing `r` or `abs_floor` by the scale
  factor in the convergence check so neither `tol * Inf` nor underflow of `r / s` accepts an
  unconverged iterate.
  The spline `lowrank_step!` docstring of `LowRankParitySplitting` now documents
  `ShiftedKineticEnergy` (`(v² - V²)/2`) beside `UnshiftedKineticEnergy` (`v²/2`), completing the
  shifted-gauge coverage alongside `test/lowrank/spline_parity.jl`'s 400-step shifted-gauge test
  (closing K165).
- **Unified workspace guard across all low-rank step families and `LowRankIntegrator` (K137, K149,
  K151, K164).** Every `lowrank_step!` of `BUG`/`AugmentedBUG`/`MidpointBUG`, `ProjectorSplitting`
  (RK4 and `ImplicitMidpointSubsteps`, `:lie` and `:strang`), and `LowRankParitySplitting`, as
  well as the `LowRankIntegrator` constructor, now checks a built-in workspace (`LowRankFields1D1V`
  or `SplineLowRankFields1D1V`) against the state's factor space before checking `τ`, `iszero(τ)`,
  or rank bounds and before any substep or write, throwing an `ArgumentError` on mismatch while
  leaving the state unchanged. `SplineLowRankFields1D1V` is matched by factor-space kind, element
  type, and basis value equality (`field.space === space || (field.space.xbasis == space.xbasis &&
  field.space.vbasis == space.vbasis)`), so independently constructed equal spline spaces (such as
  `LowRankParityDistribution(dist, ...)` paired with `SplineLowRankFields1D1V(SplineFactorSpace(dist))`)
  pass while differing x/v domains, degrees, or warped meshes of the same size are refused.
  `LowRankFields1D1V` keeps its existing struct fields `(:arakawa, :G, :kinetic, :closure)` and is
  matched with zero heap allocations by factor-space kind, element type, grid size `(nx, nv)`,
  grid spacings `(hx, hv)` to `4 eps(T)` relative, and `field.kinetic` against `space.v` and
  `field.closure` to `8 eps(T) max(v²)/2` per node, computed as `(8 eps(T) m)(m/2)` with
  `m = max|v|`, so the tolerance stays finite where `max(v²)` overflows, and a field whose
  kinetic energy holds an `Inf` is refused there. The same grid in another form, such as a
  `LinRange` for the state's `range` given to the three-argument constructor, differs by
  round-off: at most `1.0 eps(T)` relative in a spacing and `4.01 eps(T) max(v²)/2` in the kinetic
  energy between the two workspaces over 20000 random grids in each precision, on Julia 1.13.4
  (`scripts/workspace_guard_roundoff.jl`, which builds both with the constructors). An exact
  comparison refused
  such a field, for example on the `Float64` grid of 8 × 16 nodes on `[0, 4π) × [−6, 6]`, whose
  kinetic energy differs by `24 eps(Float64)` at a node. Custom fields
  that join `ProjectorSplitting` RK4 through `_lowrank_*` pass untouched. K183 is removed: it
  records no defect, because the opposite-sign mirrored 3-node velocity grids under
  `BoundedVelocityClosure` that the guard cannot tell apart give the same `hx`, `hv` and
  `kinetic`, so the step gives the same result on either grid.
- **`collisional_vectorfield!` of `Landau` returns `v̇ = −ν K⁺ L J` of the appendix, the
  minimum-norm solution for the stacked matrix (K96).** It returned `v̇_c = ν (K_c \ LJ)`, a
  pivoted-QR least-squares solve for each velocity component alone, with the opposite sign of the
  appendix. It now solves once for the stacked matrix `K = [K₁ K₂]` (`M × 2N`), by one pivoted QR
  factorised in place in the cache's `Kc`, which grows from `M × N` to `M × 2N`. The vector field
  of `Landau` changes in sign and in value, so any result computed with `Landau` before changes,
  and a caller's numbers change with it. `PairwiseLandau` is unchanged. On the weighted 60×60
  lattice with 16×16 quadratic cells (`M = 324`) at `γ = 0`, the instantaneous rate
  `(d gap/dt)/gap` of `gap = T₁₁ − T₂₂` is now `−8.0053` against the closed form `−8`, where it
  was `+8.0055` (`PairwiseLandau` gives `−8.0095`). `test/data/collision_landau_reference.txt` is
  regenerated with the fixed vector field.
  New tests close K10. "a run conserves the momentum and the energy and dissipates the entropy"
  in `test/integration/landau_solver.jl` takes 20 implicit-midpoint steps and checks the momentum
  to rounding, the energy within the solver-tolerance bound, and that `S_h` falls at each step at
  the rate `−ν Jᵀ L J` up to a second-order truncation error. In `test/models/landau.jl` the
  vector-field checks now test the stacked residual `K x = −ν L J` and the minimum-norm property,
  and the testset "the anisotropy decays at the closed rate of the Maxwell molecules" checks the
  rate `−8ν` within 1 %.
- **`collisional_vectorfield!` of `Landau` throws a `DomainError` where the stacked `K` is below
  the rank `M − 1` that the appendix needs (K9).** The minimum-norm solve of `v̇ = −ν K⁺ L J` is
  now the SVD of a `GeometricSolvers.LinearProblem` with `SVDFactorization()`, truncated at the
  numerical rank of `K`, the number of its singular values above `√max(M, 2N) eps σ₁`, in place of the
  pivoted QR of `\`, and the vector field went on at any rank before. The model's cache holds the
  `GeometricSolvers.LinearSolver` of that SVD, built once and refactorised with `refactorize!!` on
  each evaluation, so an evaluation allocates nothing, where the pivoted QR allocated 394 kB to
  1.6 MB per evaluation (base `452545f`, `Float32` and `Float64`, `N = 256` and `576`, `M = 121`);
  the solver keeps 0.65 MB to 2.6 MB in the cache there. `Landau` and `PairwiseLandau` take
  `Float32` or `Float64`: the SVD of GeometricSolvers supports no other element type, so their
  construction in `Float16` or `BigFloat` throws a `MethodError`. The error carries the rank as
  its value and names the number of zero rows of `K`, the basis functions with no particle in their
  support. Where the rank is `M − 1`, the vector field agrees with the pivoted QR to
  `2.9 κ eps` relative, with `κ = σ₁ / σ_{M−1}` of `K` (7.4 to 8.6 on the test lattices); the
  rates of `scripts/landau_compare.jl` agree to the four digits of its table. A caller whose
  particles leave a support empty now gets the error at the first evaluation where it got a
  vector field that does not satisfy `K K⁺ L J = L J`. All three spline runs of
  `scripts/landau_cases.jl` stop so at their first step, the two quick spline runs of
  `scripts/gate.jl` among them, and the spline rows of `N = 144` at `M = 289` and `M = 324` of
  `scripts/landau_compare.jl` print `stops, rank r`; the gate checks both outcomes, and
  `docs/src/scripts/collisions.md` describes them (K176). K170 is re-measured for the SVD
  cutoff: on the weighted lattice at `M = 324` both `N = 400` and `N = 3600` keep the rank 323,
  where the pivoted QR took 319 at `N = 400`, and `scripts/landau_rank_cutoff.jl` compares the
  singular values with the new cutoff. In `test/models/landau.jl`, "a stacked K
  below the rank M − 1 throws" removes the 4 particles of a corner cell, rank `M − 2`, and checks
  the error, and "Landau buffers" checks the SVD solve against the pivoted QR within `8 κ eps` and
  that an evaluation allocates nothing.
- **A substep solve of `ImplicitMidpointSubsteps` stops only at `f_abstol` (K156).** Each solve
  passed `f_reltol = tol` beside `f_abstol = tol ‖y₀‖₂` with GeometricSolvers' default
  `rate_test = true`, so GeometricSolvers returned `SUCCESS` at
  `‖R‖₂ ≤ max(f_abstol, f_reltol ‖R(x₀)‖₂)` or on contraction-rate convergence. Where the scale
  of the state inflates the residual of the explicit Euler predictor, a solve returned far above
  `f_abstol`, and the step returned with no error: a Lie step of a spline state with `S` scaled by
  `1e8` moved the L² norm by a factor of about 5e12 in Float64, and a step of the grid state with
  `S` scaled by `1e6` moved it by a factor of about 3e12 in Float32. Each solve now passes
  `f_reltol = 0, rate_test = false`, so a substep returns only at `‖R‖₂ ≤ tol ‖y₀‖₂`, and
  otherwise throws the solve's error and leaves the state as it was. A step that returned before
  at a residual above `tol ‖y₀‖₂` now throws, and so does a step whose `tol` lies below the
  round-off floor of a solve, which grows with the scale of the state (K169). On each scaled state
  that the tests refuse, the first solve, the K-substep, throws: the step of the grid state in
  Float32 with `S` scaled by `3e8` throws there, where it threw `NONFINITE` at a later substep.
  New testsets of `test/lowrank/projector_splitting_midpoint.jl` and
  `test/lowrank/spline_midpoint.jl` take a step of the states scaled by `1e8` on both workspaces,
  by `1e6` on the grid and by `3e2` on the grid in Float64 and Float32, which keeps the L² norm
  and the energy to `3 tol`, and five steps at `tol = eps(T)` on both workspaces.
- **The default `ImplicitMidpoint()` of the grid 1D1V `GeometricIntegrator` holds no dense
  `(nx nv) × (nx nv)` matrix (K202).** It built SimpleSolvers' Newton, which holds four of them:
  4.003 GiB in `Float32` and 8.006 GiB in `Float64` at 64 × 256 nodes, and 105 s per step in
  `Float64`. `GeometricIntegrator(model::VlasovPoisson{1,1,<:GridDistribution}, tspan, tstep,
  method = ImplicitMidpoint(); closure, solver)` takes the new keyword `solver`, which it passes
  on to the `GeometricIntegrator` of GeometricIntegrators. For `ImplicitMidpoint()` it defaults to
  `GeometricSolvers.Newton(; linsolve = GeometricSolvers.GMRES(; forcing =
  GeometricSolvers.FixedForcing(64eps(T))))`, with `T` the element type of
  `model.distribution.values`, which solves each Newton step by GMRES on the forward-mode
  Jacobian–vector product of the residual, so the integrator holds about `66 nx nv` values
  (0.0038 GiB and 0.0076 GiB at 64 × 256 after one step, which builds the GMRES workspace). The
  solver's storage grows linearly in `nx nv`; the dense `nx × nx` Green's matrix of the model
  comes on top. A step takes 0.0181 s at 64 × 256 and 0.0006 s at
  16 × 64 in `Float64`, against 105 s and 0.053 s, and 11.7 ms at the Landau grid 64 × 1025 with
  a step of 0.05. The forcing is fixed because GMRES's default, the Eisenstat–Walker forcing,
  leaves each step short of round-off. In `Float64` GeometricSolvers' relative stop `√eps` ends
  a step at a residual of about `1e-10`: on the bounded-velocity-closure run of
  `test/verification/bounded_closure.jl` (16 × 32, `10⁴` steps of 0.05) the energy drift reaches
  `5.44e-11` and the per-step mass balance `86.8 eps`, and with the fixed forcing `1.33e-15` and
  `5.2 eps`, the dense Newton's level. In `Float32` the absolute residual bound `1024 eps` is met
  after one loose inexact Newton step (forcing 0.5), which leaves an error over every entry: the
  columns next to the velocity edges of the 16 × 64 run (40 steps) reach `33 eps` relative to
  the maximum, and `4.8e-4 eps` with the fixed forcing. The edge columns stay exactly zero. For
  every other method the default is `nothing`, the method's own solver; `solver = nothing` with
  `ImplicitMidpoint()` restores the dense Newton. A caller's results change by round-off only:
  on the 16 × 64 conservation runs of `test/gridbased/vlasov_poisson_1d1v.jl` (`Float64`, 40
  steps of 0.05; `Float32`, 14 steps of 0.2) the energy drift is `3.1e-15` relative in `Float64`
  (`2.8e-15` with the dense Newton) and `1.7e-6` in `Float32`, the dense Newton's, and the final
  states agree with it to `33 eps(Float64)` and `2.6 eps(Float32)` relative to the largest value.
  Julia 1.13.4, GeometricIntegrators 0.19.1, GeometricSolvers 0.1.6, one BLAS thread. The testsets
  "the matrix-free implicit midpoint agrees with the dense Newton" (final states agree with
  `solver = nothing` to `nsteps · 2eps(T)` relative to the largest value) and "the default implicit
  midpoint holds no dense matrix" (at most `128 nx nv` values, with `solver = nothing` as the
  control) check both, and `seeded_problem` builds its problem with the default method; the
  file passes 337/337 and the verification group 4712/4712. The peak resident memory of the file
  falls from 11.76 GiB to 1.08 GiB, and that of `runtests.jl core --jobs=2` from 12.50 GiB to
  2.38 GiB. The manual page `docs/src/manual/vlasov_poisson.md` no longer recommends `RK4()` on
  fine grids.
- **The implicit midpoint rule of the 1D Lenard–Bernstein particle models holds no dense
  `N × N` matrix.** The `GeometricIntegrator` of `LenardBernstein{1, 1}`,
  `ConservativeLenardBernstein{<:Any, 1}` and `RescaledConservativeLenardBernstein{<:Any, 1}`
  takes the keyword `solver`, passed on to the `GeometricIntegrator` of GeometricIntegrators, as
  for the grid 1D1V model. With `ImplicitMidpoint()`, the default of the two conservative models
  and the method that `scripts/pd_lb_fig11.jl` passes to `LenardBernstein`, it defaults to
  `GeometricSolvers.Newton(; linsolve = GeometricSolvers.GMRES(; maxiter = max(30, M + 3),
  forcing = GeometricSolvers.FixedForcing(64eps(T))))`, for the `M` basis functions of the spline
  of the entropy and the element type `T` of the particle velocities; for every other method it
  is `nothing`, and `solver = nothing` with `ImplicitMidpoint()` takes the method's default of
  GeometricIntegratorsBase, GeometricSolvers' dense `Newton()`. The Jacobian of each right-hand
  side is a diagonal plus a matrix of rank at most `M + 2`; GMRES without a preconditioner takes
  at most 12 inner iterations per Newton step at `M = 41` and at most 15 on every run measured,
  below the cap, and a Jacobi preconditioner, measured on the dense Jacobians, saves 0 to 3 of 7
  to 16 iterations (2 of 12 at the setup of `scripts/pd_lb_fig11.jl`), so none is used;
  GeometricSolvers has no built-in one. With a `solver`, the integrator's residual test is
  absolute, `f_reltol = 0`: GeometricIntegrators'
  relative test `√eps ‖F(x₀)‖` ended a matrix-free step after a quadratic Newton step at a
  midpoint residual of up to 3110 eps in `Float64`, where the dense Newton reaches round-off. With
  `f_reltol = 0` every step ends at round-off, at the residual of the dense Newton. At the setup
  of `scripts/pd_lb_fig11.jl` (1000 particles, `M = 41`, 200 steps of 0.005) a step of
  `LenardBernstein` takes 0.0048 s against
  0.134 s with the dense Newton, and one of `ConservativeLenardBernstein` 0.0079 s against
  0.213 s; the integrator holds 0.93 MiB against 31.5 MiB, and the states are those of the dense
  Newton, bit for bit. `scripts/pd_lb_fig11.jl` runs in 32.3 s instead of 56.0 s, with the same
  errors of the fourth cumulant. At 200 particles the integrator holds 0.28 MiB against 1.49 MiB.
  The new script `scripts/pd_lb_solver.jl` measures the times per step, the storage, the
  iteration counts, the residuals with `f_reltol = 0` and the states; `scripts/Project.toml` adds
  `ForwardDiff` for its dense Jacobians. Julia 1.13.4, GeometricIntegrators 0.19.1,
  GeometricSolvers 0.1.6, one thread. The testsets of
  `test/models/lenard_bernstein_solver.jl`, in the `collisions` group, check the default solver,
  its storage (at most `(2 maxiter + 128) N` values, with `solver = nothing` as the control), a
  midpoint residual below `4eps(T)` and the agreement with the dense Newton in `Float32` and
  `Float64`, and the conservation of the momentum and the energy and the decrease of the entropy
  of the two conservative models, with the explicit Euler rule as the control. The helper that
  builds the default solver is shared with the grid 1D1V model, whose solver does not change. The
  manual pages `docs/src/manual/lenard_bernstein.md` and `docs/src/manual/methods.md` name the
  keyword.

### Breaking Changes

- **`run!(::SplittingMethod, h5file)`, and `run!(::GeometricIntegrator, h5file)` of a model of a
  `ParticleDistribution`, write a `ParticleTrajectory` of ParticleMethods 0.3 at the root group of
  the file, in place of the dataset `z`.** The rows of the variables, the parameters, the
  per-particle parameters and the species of the model's list are written once, and the matrix of
  the list and the time once per step, one step per time of the solution of the same problem, the
  initial state included. A file of a splitting run now holds its times, and `traj[s].w` holds the
  weights of the particles: a row of each step where `w` is a variable, written once where it is a
  per-particle parameter. Read a run with `h5open(h5file, "r")` and `ParticleTrajectory(h5)`:
  `traj[s].z` replaces `z[:, :, s]` of a `SplittingMethod`, `traj[s].v[1, :]` replaces `z[:, s]`
  of a Lenard–Bernstein `GeometricIntegrator`, and `timesteps(traj)` replaces `t`. A grid model's
  `GeometricIntegrator` still writes `z` and `t`, and so does `run!(integrator, h5file, nsteps)`
  of a `CollisionIntegrator`, also for a model of a `ParticleDistribution`. The steps before a
  step that throws stay in the file, which is closed. The tests, the script
  `scripts/vlasov_poisson.jl`, the manual pages `external_fields.md`, `getting_started.md`,
  `lenard_bernstein.md`, `vlasov_poisson.md` and `methods.md`, and the docstring of
  `plot_phase_space` read the trajectory; `scripts/Project.toml` adds ParticleMethods for the
  script.
- **The weights of `ParticleDistribution(xdim, vdim, npart)` are a per-particle parameter, not a
  variable.** The list holds a matrix of `xdim + vdim` rows with the variables `x`, `v` and `z`,
  and the weights as the per-particle parameter `w = zeros(1, npart)` of ParticleMethods 0.3, so
  that a constant weight is stored once and not with every state. `size(dist)` is
  `(xdim + vdim, npart)`, where it was `(xdim + vdim + 1, npart)`, and `w` is no key of
  `dist.particles.indices`. `dist.particles.w` is a `Matrix{Float64}` of size `(1, npart)`, so
  `w[1, n]`, `w[1, :] .= …` and `sum(w)` work as before. A caller's `particle_parameters` are
  stored beside `w`; one that names `w` throws an `ArgumentError`. A scheme that changes the
  weights passes a `ParticleList` with `w` as a variable to `ParticleDistribution(xdim, vdim,
  particles)`, which wraps any list as before.
- **`plot_velocity_projections(v, v̇, panels; vdomain)` is replaced by
  `plot_velocity_projections(panels; vdomain)`: the positional arguments `v` and `v̇` are
  removed, with no deprecated alias.** The figure has one column per panel, with the solution on
  top and its right-hand side directly below, each right-hand side panel with its own vertical
  limits, in `700 * length(panels) × 700` pixels. It was one row of `1600 × 450` pixels with a
  single right-hand side panel first, drawn from the one `v` and `v̇`.
  Use `plot_velocity_projections(panels; vdomain)`, with `v̇` and the optional `rhs_title` as
  fields of each panel.
- **`plot_collision_distribution` is removed with no deprecated alias.** Use
  `plot_distribution(f_init, f_final; xdomain, vdomain, nx = 100, nv = 100)`.
- **`plot_drift` is removed with no deprecated alias.** Use
  `plot_conservation(t, quantities; labels, title)` or `plot_conservation(runs; title)`.
- **`plot_landau_distribution` is removed with no deprecated alias.** Use
  `plot_distribution(v_init, v_final, w, f_init, f_final, grid_v[, edges]; domain, ...)` or
  `plot_distribution(f_init, f_final, grid_v; domain, ...)` for pure-spline distributions.
- **`plot_landau_conservation` is removed with no deprecated alias.** Use
  `plot_conservation(runs; title)`.
- **`plot_landau_entropy` is removed with no deprecated alias.** Use
  `plot_entropy(runs; title)`.
- **`plot_landau_moments` is removed with no deprecated alias.** Use
  `plot_moments(runs; case, gamma, nu, bkw_t0, title)`.
- **`animate_landau_evolution` is removed with no deprecated alias.** Use
  `animate_collision_evolution(path, run, frames; case, gamma, nu, bkw_t0, title, ref_label, framerate)`.
- **`animate_landau_comparison` is removed with no deprecated alias.** Use
  `animate_collision_comparison(path, run1, run2, frames; case, gamma, nu, bkw_t0, title, ref_label, framerate)`.
  `ext/landau_plotting.jl` is replaced by `ext/collision_plotting.jl`.
- **`velocity_moments_2d` is removed in favour of multiple dispatch on `velocity_moments`.**
  `src/particles/landau_diagnostics.jl` is replaced by `src/collisions/diagnostics.jl` with no
  deprecated alias: callers compute 1D and 2D particle, spline, and array moments through
  `velocity_moments`.
- **`Picard_iterate_over_particles` is removed with no deprecated alias (closes K42).** Use
  `CollisionIntegrator(model, Δt; scheme = MidpointScheme(), ...)` with `step!` or `run!`.
- **`Picard_iterate_over_particles!` is removed with no deprecated alias (closes K49, K161, K172).**
  Use `CollisionIntegrator(model, Δt; scheme = MidpointScheme(), ...)` with `step!` or `run!`.
  `Picard_iterate_Landau_nls!` and `src/methods/Landau_solver.jl` are likewise removed and
  folded into `src/methods/collision_integrator.jl`, `MetriplecticLenardBernstein` replaces its
  `picard` field with a preallocated discrete-gradient `solver` field.
- **`Landau` and `PairwiseLandau` subtype `CollisionOperator`, rename `dist` to `distribution`,
  decouple `PairwiseLandau` onto `PairwiseLandauCache`, and unify `collisional_vectorfield!(v̇, v, model)`
  to three arguments (closes K159, K168).** `Landau` replaces its `dist` field with `distribution`
  and `PairwiseLandau` drops its wrapped `landau::Landau` field in favour of direct `distribution`,
  `entropy`, `ν`, `γ`, `cache`, and `solver` fields (with accessors `distribution(m)` and
  `entropy(m)` and no deprecated aliases). Both `LandauCache` and the new lightweight
  `PairwiseLandauCache` subtype `EntropyCache` (renaming `vals` to `values`), sharing the single
  `compute_J!(J, sdist, cache::EntropyCache)` implementation, the Landau `kernel(v_α, v_β, γ)`,
  `_check_landau_exponent`, and `compute_K!` without duplication. `PairwiseLandau` rejects a kernel
  exponent `γ` that is not finite or not above `-6` with an `ArgumentError` that starts
  `PairwiseLandau:`, where it started `Landau:` while `PairwiseLandau` wrapped a `Landau`.
  `PairwiseLandauCache` omits `LandauCache`'s `L`, `U11`/`U12`/`U22`, `X`, `XU`/`XUt`, `Kc`, and SVD solver buffers (K168): on
  16 × 16 quadratic cells (`M = 324`) and `N = 100` particles, `Base.summarysize(PairwiseLandau)`
  drops from 31.5 MB to 754 KB in `Float64` (41.8× smaller) and from 16.2 MB to 402 KB in `Float32`
  (40.2× smaller). `discrete_gradient_step!` reuses `PairwiseLandau`'s preallocated
  `GeometricSolvers` solver workspace via `_run_solve!` and cached work arrays (`m`, `∇̄S`, `f`,
  `x0`, `last_x`) on default-method calls (K159), reducing warm `AVFGradient(3)` steady-state
  allocations to 416 B in `Float64` and 128 B in `Float32` (measured in a cold Julia 1.13.5
  process, down from ~154 KB and ~77 KB on base `bd3bb920`), while leaving the cached solver
  untouched on custom `method` calls. The 4-argument `collisional_vectorfield!(v̇, v, params, model)` methods on
  `Landau` and `PairwiseLandau` are replaced by 3-argument `collisional_vectorfield!(v̇, v, model)`
  returning `v̇` with 0 B warm allocation in `Float32` and `Float64`; `collisional_vectorfield!`,
  `apply_G!`, `entropy_gradient!`, `compute_K!`, and `discrete_gradient!` validate shapes,
  1-based indexing, and non-aliasing before mutation, and `compute_L!` and `compute_J!` validate
  shapes, 1-based indexing, and cache quadrature identity.
- **Lenard–Bernstein collision operators share `CollisionOperator <: VlasovModel`, unified fields
  `distribution` and `entropy`, unified cache `LenardBernsteinCache`, and 3-argument
  `collisional_vectorfield!(v̇, v, model)` (closes K24).** `LenardBernstein`,
  `ConservativeLenardBernstein`, `RescaledConservativeLenardBernstein`, and
  `MetriplecticLenardBernstein` all subtype `CollisionOperator`, rename their `dist` and `ent`
  fields to `distribution` and `entropy` (with accessors `distribution(m)` and `entropy(m)` and no
  deprecated aliases), and `CollisionEntropy` renames `dist` to `distribution`.
  `LenardBernsteinCache` replaces `LBCache`, `CLBCache`, and `RCLBCache`, and dimension-agnostic
  `compute_J!(J, sdist, cache)` moves into `src/entropies/collision_entropy.jl`. The obsolete
  helpers `LB_rhs!` (K24), `LB_rhs_GI!`, `CLB_rhs_GI!`, `RCLB_rhs_GI!`, `compute_entropy`, and
  `compute_dS_discrete_gradient!`, along with the 4-argument `collisional_vectorfield!` method on
  `MetriplecticLenardBernstein`, are removed. Empty velocity arrays throw `DomainError`,
  mismatched `v`, `v̇`, `dS`, `J`, or evaluation buffers throw `DimensionMismatch`, and
  non-1-based arrays, aliased output/input buffers, or multi-dimensional calls on the 1D-only
  Lenard–Bernstein operators throw `ArgumentError` before mutating output buffers. The aliasing
  check of `MetriplecticLenardBernstein` covers `compute_dS!`, where `dS` aliasing `v` or `J`, or
  an evaluation buffer (`buf`, `vals[k]`, `ders[k]`) aliasing `dS`, `v`, `J` or another evaluation
  buffer throws, and `collisional_vectorfield!`, where an output `v̇` that aliases the entropy
  gradient `cache.dS` throws before any write. `compute_J!` restricts its cache argument to
  `EntropyCache` (which `MLBCache` subtypes).
- **`_apply_∫dv!` is no longer exported.** It is the internal rectangle-rule stencil behind
  `velocity_moments`, and the only exported name with a leading underscore. Code that calls it
  imports it by name, `using VlasovMethods: _apply_∫dv!`, or qualifies it as
  `VlasovMethods._apply_∫dv!`. It is not declared `public` either.
- **`SplineDistribution(xdim, vdim, nknots, s_order, domain, …)` returns a distribution whose
  coefficients, and whose `SplineDistribution` type parameter, are `float(eltype(mesh))`**, where
  it returned `Float64` coefficients for every `domain` (see Bug Fixes). A `Float32`, `Float16` or
  `BigFloat` `domain` gives a `SplineDistribution{Float32}`, `SplineDistribution{Float16}` or
  `SplineDistribution{BigFloat}`, where it returned a `SplineDistribution{Float64}`, for `vdim`
  1 and 2. A `Float32` `domain` with an integer or `Float32` `length_big_cell > 0` gives
  `Float32`; with a `Float64` `length_big_cell > 0` the mesh promotes to `Float64`. An integer or
  `Float64` `domain` gives `Float64`, as before.
- **The re-exported B-spline bases are those of SimpleSplines 0.9.** Against `v0.5.1`, the
  `[compat]` bounds move from SimpleSplines `"0.4, 0.5"` to `"0.9"`, from PoissonSolvers
  `"0.6.2, 0.7"` to `"0.12"`, from GeometricBrackets `"0.3.2, 0.4"` to `"0.5"` and from
  GeometricBase `"0.15.1"` to `"0.15.7"`. PoissonSolvers 0.12 and GeometricBrackets 0.5 are the
  first releases of the two that admit SimpleSplines 0.9 and no other SimpleSplines; SimpleSplines
  0.9 and GeometricBrackets 0.5 require GeometricBase 0.15.7. These raise the floors that the
  entry of the spline steps (K226, K244) under Bug Fixes, the entry on PoissonSolvers 0.9.1 under
  Internal and the entry of GeometricIntegrators 0.21 below set: SimpleSplines `"0.6.4"`,
  GeometricBrackets `"0.4.2"`, PoissonSolvers `"0.9.1"` and GeometricBase `"0.15.5"`.
  SimpleSplines 0.9 keeps both `CyclicBandedLU` and the overflow-free mass-matrix defect bound
  that the entry of the spline steps (K226, K244) relies on (see Bug Fixes). In SimpleSplines 0.6
  `BSplineBasis`, `PeriodicBSplineBasis` and `RecombinedBSplineBasis`, which VlasovMethods
  re-exports, subtype SimpleSplines' `AbstractSplineBasis` and no longer
  `CompactBasisFunctions.Basis` or `QuasiArrays.AbstractQuasiMatrix`: code that dispatches on
  those supertypes for these bases dispatches on `SimpleSplines.AbstractBSplineBasis` instead.
  In SimpleSplines 0.9 a one-dimensional basis has no `axes`, `size`, `length` or `ndims` and no
  lazy derivative `b'`, and `grid` is removed: use `eachindex(b)`, `nbasis(b)`,
  `evaluate(b, j, x, d)` and `nodes(b)`. The re-exported `nbasis` is GeometricBase's generic.
  VlasovMethods used none of these names except an unused import of `grid`, and its results do
  not change.
- **The package moves to GeometricIntegrators 0.21 and GeometricIntegratorsBase 0.8, and `run!`
  reads the status of each step.** `[compat]` bounds `GeometricIntegrators` by `"0.21"`,
  `GeometricIntegratorsBase` by `"0.8"`, `GeometricBase` by `"0.15.5"` (the entry above raises it
  to `"0.15.7"`), `GeometricEquations` by `"0.21.9"` and `ReducedComplexityModeling` by `"0.6.1"`
  (the first that admits GeometricSolutions 0.7), and `test/Project.toml` bounds
  `GeometricSolutions` by `"0.7.4"`; these raise the floors that the entry of
  GeometricIntegratorsBase `0.7.3` under Internal sets, to the floors that GeometricIntegrators 0.21
  and GeometricIntegratorsBase 0.8 require. GeometricSolvers stays at
  `"0.1.8"` (the entry on `[compat] julia` below), above the 0.1.5 that GeometricIntegrators 0.21
  requires. An environment on GeometricIntegrators 0.19 or 0.20 does not resolve this version.
  GeometricIntegratorsBase 0.8 drops its GeometricSolvers extension: the `solver` field of the
  integrator of a `GeometricIntegrator` is GeometricSolvers' own `NonlinearSolver`, whose public
  fields `method` and `options` replace those of the extension's wrapper, and which has no field
  `held`; `GeometricSolvers.max_inner_iterations(int.solver)`, which GeometricSolvers 0.1.8 does
  not declare public, reads the inner GMRES iterations.
  The solver holds the given method adapted to the real type of the iterate, so in `Float32` it
  is another object than a `Float64` method passed as `solver`. `solver = nothing` with
  `ImplicitMidpoint()` takes GeometricIntegratorsBase's default, GeometricSolvers' `Newton()` with
  a dense LU factorisation of the Jacobian, which holds the dense ``N \times N`` Jacobian where
  SimpleSolvers' Newton held four dense ``N \times N`` matrices, and every solver takes the
  absolute residual test `f_reltol = 0`, the default of GeometricIntegratorsBase 0.8. A step of
  GeometricIntegratorsBase 0.8 returns its `GeometricSolvers.SolverStatus` instead of throwing, so
  `run!(::GeometricIntegrator, h5file)` reads it: a step whose status is `NONFINITE` or
  `SINGULAR` ends the run with an `ErrorException` that names the code and the step, before that
  step's state is written and with the model not written back, where GeometricIntegratorsBase 0.7
  threw its `NonlinearSolverException`; any other failed status is counted, warned by
  VlasovMethods at the failures 1, 2, 4, 8, … of the run with the code and the step, and the run
  goes on. Without it a run whose steps all end `MAXITERS`, or whose first step is `NONFINITE`,
  completes with no warning and writes states that no step finished. The tests read the new
  solver: `test/models/lenard_bernstein_solver.jl` asserts the status `SUCCESS` of type
  `SolverStatus{T}` for each step, the dense LU of `solver = nothing` and, as the storage
  control, one dense matrix of `T`; `test/gridbased/vlasov_poisson_1d1v.jl` asserts the dense LU
  and the storage control for the grid model and runs `run!` from a state with one `NaN` node; and
  `test/methods/geometric_integrator.jl` runs `run!` with one Newton iteration per step and reads
  each return code. K100 names the free parameter of the GeometricSolvers solver.
- **The 1D example distributions draw from their own seeded generator.** `NormalDistribution`,
  `UniformDistribution`, `ShiftedNormalV`, `ShiftedUniformDistribution`, `DoubleMaxwellian`,
  `SumMaxwellian`, `Bump` and `BumpOnTail` take a keyword `seed` (default `20261107`), and
  `initialize!` draws from `Random.MersenneTwister(seed)`, as the 2D reference cases do. A sample
  depends on the seed alone: `Random.seed!` before `initialize!` does not change it, and the sample
  of an existing call is another one. Pass `seed = …` to the constructor to choose a sample. The
  `draw!` methods of `Bump` and `BumpOnTail` take the generator as their last argument. The
  scripts pass their `--seed` to the constructor; the figures they record were measured on the
  samples of the global generator and need a re-run (K241).
- **`CoadjointMaxwellSplitting` with `diamagnetic = true` (the default) takes an implicit plasma
  substep in 1D2V, a `Bool` step throws, and a workspace can leave out the implicit buffers
  (K190, K223, #196).** With `ωp ≠ 0`, a 1D2V step of the default method now gives other results
  than before: it trades the plasma-frequency stability limit for a kinetic accuracy condition
  (see Bug Fixes and K223). `coadjoint_maxwell_step!` throws `ArgumentError` on a `Bool` step,
  and `CoadjointMaxwellIntegrator` on a `Bool` step or span time; `promote` turned them into
  `1.0` and `0.0` before. `CoadjointMaxwellWorkspace(st; implicit = true)` takes a new keyword:
  with `implicit = false` the workspace holds none of the implicit buffers, among them the
  `N × (min(N, 64) + 1)` complex Arnoldi basis of the Krylov solve, and a `diamagnetic = true`
  step on it throws `ArgumentError` before any write. The three-argument
  `coadjoint_maxwell_step!` and `CoadjointMaxwellIntegrator` without a workspace build one with
  `implicit = method.diamagnetic`.
- **A `diamagnetic = true` step above `N = 64` can throw where the dense solve completed
  (K219).** The implicit plasma substep solves its Cayley system by restarted GMRES with a budget
  of 600 Arnoldi products per solve (see Internal). At `ωp·dt = 5.16` on the state of K219 the
  budget runs out at step 13 or 14 with `N = 128` and `N = 256`, and the step throws
  `ErrorException` and rolls back, where the dense LU solve completed 15 steps.
- **Mismatched built-in low-rank workspaces throw `ArgumentError` instead of `MethodError` or
  silent acceptance (K137, K149, K151, K164).** `lowrank_step!` for `BUG`/`AugmentedBUG`/
  `MidpointBUG` and `LowRankParitySplitting` now accepts `Union{LowRankFields1D1V,
  SplineLowRankFields1D1V}` of any element type and validates it through the shared workspace
  guard; a wrong workspace kind, wrong element type, or wrong grid/spline space raises an
  `ArgumentError` naming the mismatch before any substep or write (where `BUG`,
  `LowRankParitySplitting`, and `ProjectorSplitting` previously raised `MethodError` for
  cross-precision or cross-kind pairs, or silently accepted a workspace of another space of the
  same size). `LowRankIntegrator` enforces the same guard at construction.
- **`[compat] julia` rises from 1.12 to 1.13, GeometricSolvers is a new dependency, and
  SimpleSolvers is removed.** The module loads GeometricSolvers with `import GeometricSolvers`
  for its nonlinear and linear solves: `ParitySplitting` calls it for its `f⁺` solve,
  `ImplicitMidpointSubsteps` for the solves of its substeps, `GalerkinMidpoint` for its
  Newton–GMRES solve, `MetriplecticLenardBernstein` and `Landau` for the `MidpointScheme` of
  `CollisionIntegrator`, and `PairwiseLandau` for `discrete_gradient_step!`.
  GeometricSolvers 0.1.0 requires Julia 1.13, so a caller on Julia 1.12 can no longer install
  this release. GeometricSolvers is bounded by `"0.1.8"` from the General registry, with
  `[sources]` removed. 0.1.8 is the first release that declares `GMRESWorkspace`, `GMRESInfo`,
  `init_gmres_workspace` and `gmres_solve!` public, which the GMRES solve of the implicit Cayley
  system of the coadjoint Maxwell integrator uses; with it,
  `check_all_qualified_accesses_are_public(VlasovMethods)` names no GeometricSolvers name. The
  GeometricSolvers extension of GeometricIntegratorsBase 0.7.3 to 0.7.7 admits 0.1.8, and an
  environment that holds GeometricSolvers below 0.1.8 does not resolve this version.
  `SimpleSolvers` is removed from `[deps]` and `[compat]` (closing K41 of
  `KNOWN_ISSUES.md`).
- **Particle collision nonlinear solvers move to `GeometricSolvers` with Anderson acceleration.**
  - The `MetriplecticLenardBernstein` midpoint path of `CollisionIntegrator` with
    `MidpointScheme` (which replaces `Picard_iterate_over_particles!` and its wrapper, see
    Breaking Changes) and `scripts/lenard_bernstein.jl`'s `relax_frozen` replace
    `SimpleSolvers.FixedPointSolver` and damped Picard with `GeometricSolvers.solve!!`,
    defaulting to
    `GeometricSolvers.Fallback(GeometricSolvers.Anderson(4), GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 8; c_s = 0.01, M_alpha = 1e4))`.
    An optional `method` keyword overrides the nonlinear solver. The `m` and `β` arguments that
    the wrapper `Picard_iterate_over_particles` forwarded into `Anderson` or `Picard` have no
    counterpart: the wrapper is removed. The iteration limit (`max_iters` of
    `CollisionIntegrator`, `maxiters` of `relax_frozen`) changes meaning: it is a step budget,
    where it was the `max_iterations` of the solve. The solve evaluates the residual at the guess
    and takes `maxiters - 1` outer iterations, so a plain `Picard` makes at most `maxiters`
    vector-field evaluations. A `Fallback` of `m` members runs every member, each from the guess,
    with `fld(maxiters - 1, m)` iterations, so no member's share falls as `maxiters` grows, and a
    small budget gives each member few or no iterations. The default `maxiters = 1000` gives each
    of the two members of the default method 499 iterations, and a single method `maxiters - 1`.
    All six manuscript runs of the metriplectic methods of
    `scripts/lenard_bernstein.jl`, all 20 shifted-normal seeds, and all 1250 steps of
    `relax_frozen` now converge (closing K95 and updating K106). `relax_frozen` gives each member
    of the fallback the whole `RATE_SOLVER_ITERATIONS = 1000`, not a share of it, and over the
    seeds 1 to 20 one step of the rate check still does not return `SUCCESS` in three of the 40
    runs, which each still march to their final time and exit 0 (K162).
    Both take, on acceptance, the fixed-point update `vⁿ + Δt v̇((vⁿ + v_k)/2)` at the accepted
    iterate `v_k`, as the Landau steps below do, so the velocities belong to the vector field of
    their own step. On a 1D two-Maxwellian sample (1000 particles, 41 knots, 50 steps of `1e-2`,
    one seed; `scripts/lenard_bernstein_metriplectic_exit_update.jl`) the update lowers the error
    of the final state against a run at `abstol = 1e-13` 2.0- to 3.6-fold at
    `abstol = 1e-6`–`1e-8`, for both brackets. The relative energy drift falls for
    `JeyakumarBracket` at each tolerance (`2.8e-11` to `7.1e-12` at `1e-6`); for
    `DoughertyBracket` it stays at the same order (`3.3e-11` without, `5.2e-11` with, at
    `1e-6`). Momentum holds to `8e-16` with and without. The update costs one
    vector-field evaluation per step, and a step with `ti ≥ 4` and the default method still
    allocates nothing. The rate check of `relax_frozen` gives the same fitted rates to six digits.
  - The `Landau` midpoint path of `CollisionIntegrator` with `MidpointScheme` (which replaces
    `Picard_iterate_Landau_nls!`, see Breaking Changes) and `discrete_gradient_step!` replace
    their hand-written Picard loops with `GeometricSolvers` using `GeometricSolvers.MaxNorm()`, an
    optional `method` keyword defaulting to
    `GeometricSolvers.Fallback(GeometricSolvers.Anderson(4), GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 6; c_s = 0.01, M_alpha = 1e4))`,
    and a final fixed-point update on acceptance so momentum conservation stays at round-off.
    The `max_iters` keyword of both changes meaning: it is a solver-step budget, where it was the
    number of vector-field evaluations. A step runs `max_iters - 1` outer solver iterations after
    the first evaluation, so a plain `Picard` makes at most `max_iters` vector-field evaluations. A
    `Fallback` of `m` members runs every member, each from the guess, with
    `fld(max_iters - 1, m)` iterations, so no member's share falls as `max_iters` grows, and a
    small `max_iters` gives each member few or no iterations. The default `max_iters = 100` gives
    each member of the default 49 iterations. The `iterations` of the returned named tuple is still
    the number of vector-field evaluations. Both steps refuse, with an
    `ArgumentError` before any evaluation, a `method` that needs a Jacobian or a Jacobian–vector
    product, such as a `Newton` (matrix-free with `GMRES` or not) or a `Fallback` with a `Newton`
    member, because the steps evaluate no Jacobian.
    `discrete_gradient_step!` now converges at the 12 × 12, 24 × 24 and 32 × 32 cell meshes of
    K91. `scripts/lenard_bernstein.jl`, for its metriplectic methods, and
    `scripts/landau_cases.jl` add a `--maxiters` flag.
- **`Landau` has a new last type parameter `ST` and a field `solver`.** The type is
  `Landau{D, G, XD, VD, DT, ET, CT, ST}`, so code that writes `Landau{…}` with all seven
  positional parameters needs an eighth; the earlier parameters keep their places. `solver` is
  `nothing` (`ST` is `Nothing`) for a `Landau` of a `ParticleDistribution`, whose
  `CollisionIntegrator` owns the workspace of its steps. For a pure B-spline `Landau` it is the
  `GeometricSolvers.Newton` workspace that `discrete_gradient_step!` reuses, which the spline
  constructor builds once from the element type and the length of the distribution, so a step
  does not allocate it. The constructor `Landau(dist, ent; γ, ν)` is unchanged, and a new inner
  constructor `Landau(dist, ent, ν, γ, cache, solver)` takes the workspace as its last argument.
- **`ProjectorSplitting{C}` is no longer a concrete type.** `ProjectorSplitting` gains a second
  type parameter and a field, the `substeps` of New Features below. So
  `typeof(ProjectorSplitting(:lie))` is `ProjectorSplitting{:lie, Nothing}`, where it was
  `ProjectorSplitting{:lie}`, and `isconcretetype(ProjectorSplitting{:lie})` is `false`. A method
  or an `isa` on `ProjectorSplitting{:lie}` or `ProjectorSplitting{:strang}` still matches. Code
  that compares the type with `===` or `==`, keys a collection on it, or dispatches on the exact
  `Type{ProjectorSplitting{:lie}}` now needs `ProjectorSplitting{:lie, Nothing}`, or `<:` to
  cover every `B`.
- **`SplineFactorSpace` has a new last type parameter `ET` and the fields `Eplus`, `Eminus`,
  `Uplus` and `Uminus`.** The type is `SplineFactorSpace{T, XB, VB, XQ, VQ, MT, UT, ET}`. Code
  that writes all seven earlier parameters needs an eighth. The earlier parameters keep their
  places, and both constructors are unchanged.
- **`VlasovPoisson{XD, VD, DT, PT, WT}` is no longer a concrete type.** `VlasovPoisson` gains a
  sixth type parameter `GT <: KineticEnergyGauge` and field `energy_gauge::GT`, defaulting to
  `UnshiftedKineticEnergy()`. All existing 2-argument constructors keep `energy_gauge =
  UnshiftedKineticEnergy()`, and methods dispatching on up to five type parameters still match.
  Code that names all five previous type parameters as a concrete type now needs the sixth
  parameter `UnshiftedKineticEnergy` (or `<:`).
- **`LowRankFields1D1V` has the new fields `scratch` and `buffers`.** They hold the arrays that
  the field evaluations write, and arrays by name and size for a step that takes the workspace.
  The type parameters and the constructors are unchanged. The object holds mutable scratch, so one
  workspace serves one task at a time.
- **`SplineLowRankFields1D1V` has the new fields `scratch` and `buffers`**, as
  `LowRankFields1D1V` has. The type parameters and the constructor are unchanged, and one
  workspace serves one task at a time.

### Scripts

- **`scripts/lenard_bernstein.jl` writes the projection figures for pure B-spline runs as well as
  for particle runs**: `<stem>_projections_initial_final.pdf`, `<stem>_projections_initial.pdf`,
  `<stem>_projections_final.pdf` and the animation `<stem>_projections.gif`, each showing the
  spline `f`, its derivative and the right-hand side `∂ₜf_s` over the velocity domain. The three
  PDF figures put the right-hand side below the solution; the animation puts it to the right.
- **The skewed-bimodal Mehler check of `scripts/lenard_bernstein.jl` takes tolerances derived from
  the discretisation error, and `scripts/gate.jl` checks them.** The pure B-spline check passes
  where the `L²` error of the density at `t = 0.4` against `mehler_density` is below `2.2e-4` (it
  was `5e-3`) and the `κ₃` and `κ₄` rates are within `1.5e-2` of their closed forms (the default of
  `--tolerance`; it was `0.02`). Each bound is twice the sum of the Richardson estimates of the time,
  cell-width and domain-truncation errors, which the new `scripts/collision_tolerances.jl`
  computes for both brackets at `t = 0.4` and at the `0.2` of `--quick`, together with the
  controls that must lie outside the bounds. A new `L²` control against the Mehler density of the
  other bracket's `ν_eff` is printed, recorded as `mehler_control_l2_error`, and must lie at or
  above the bound, so a check that cannot tell the brackets apart fails. The rate-check tolerance
  `0.02` of `scripts/landau.jl` stays: it is an empirical literal, documented as such, because the
  bound derived by the same script (`7.5e-2` at the largest) is looser than the largest measured
  difference `5.3e-3`, and each control differs by `0.99` or more.
- **The collision drivers run to longer default final times**: `scripts/lenard_bernstein.jl`
  defaults to `normal` `T = 2`, `shifted-normal` `T = 5`, `double-maxwellian` `T = 10`, `uniform`
  `T = 5` and `skewed-bimodal` `T = 2`, for particle and pure B-spline runs alike (`--quick` is
  unchanged). The frozen-coefficient rate check stays capped at `t ≤ 1` (`RATE_FINAL_TIME`) and
  the Mehler and cumulant check runs over `t ≤ 0.4`, so the longer runs do not change what those
  checks compare. `scripts/landau.jl` defaults to `T = 10` for `bkw` and for `spline` on
  `double-maxwellian` at `γ = -3`. On `double-maxwellian` at `γ = -3`, `pairwise` and
  `particle-spline` default to `T = 1`, below the times near `t = 1.362` and `t = 1.386` where a
  particle leaves `[-3, 3]²` and the runs stop (K276), so their default runs exit 0.
- **`scripts/lenard_bernstein.jl` prints the time of the Mehler check and records it as the HDF5
  attribute `mehler_check_time`**, the last step at or before `min(T, 0.4)`, so that a record of a
  run to `T = 2` says at which time its `mehler_l2_error` and cumulant rates hold.
  `scripts/gate.jl` checks that the quick skewed-bimodal pure B-spline runs print and record
  `t = 0.2`, and adds two checks that reach the caps of the transient window, which the quick runs
  end before: `mehler_check` of a skewed-bimodal spline run to `t = 0.6` checks at `t = 0.4` with
  the result of the run to `t = 0.4`, and the rate check `relax_frozen` at `T = 2` and the step
  `0.25` ends at `RATE_FINAL_TIME = 1` after 4 steps. Removing either cap fails the gate.
- **`scripts/geometric_integrators_scaling.jl` records the version of GeometricSolvers in place
  of SimpleSolvers.** The implicit midpoint step of GeometricIntegrators 0.21 runs
  GeometricSolvers' Newton; SimpleSolvers is no dependency of GeometricIntegrators 0.21 and
  loads only through GeometricBrackets, so its version described no solver that the script
  measures. `test/integration/geometric_integrators_scaling.jl` asserts the same package list.
- **`scripts/coadjoint_ehrenfest_bea_benchmarks.jl`** checks `CoadjointOrbitDistribution` past
  the Ehrenfest time and the backward error of `ParitySplitting` and `ParityMidpoint`, each check
  a `@test` of one top-level testset, so a failed check exits nonzero. The sweep runs the
  nonlinear Landau state at N = 24, 48, 72, 96 (ħ = L V / (π N)) against N = 128 and checks that
  the field error over t ≤ 4 falls strictly with N, that the Wigner error at t = 16 is smaller at
  N = 96 than at N = 24, and that the mass and the purity Casimir drift by at most 1e-10. On the
  grid model it checks that the L² deviation of `ParitySplitting` is of order 2 in τ and bounded,
  with the energy and the mass kept to 100 times the solve tolerance, and that a step of
  `ParityMidpoint` followed by its reflected step returns the initial state to 1e-10. The script
  also runs four negative controls, which must fail these checks: a Lie composition, the coarsest
  run as the sweep reference, two forward steps and a drifted deviation. It writes a TOML record
  only with `--results-dir`; `src/` is unchanged.
- **`scripts/maxwell_matrix_free_benchmark.jl`** measures the workspace bytes, the step time,
  the warm-step allocation and the Krylov counters of `CoadjointMaxwellSplitting(2;
  diamagnetic = true)` on both 1D bases and both element types, at N = 256 and 1024 by default,
  and writes `scripts/maxwell_matrix_free_results.md` with the commit, the Julia version and the
  load.
- **`scripts/velocity_knots.jl` runs the stopping cases of K94 on the manuscript's uniform knots, on
  knots at the quantiles of the initial sample and on two knot vectors that are coarser in the
  tails (`tails2`, `tails8`), and examines the state at which the runs on the uniform knots stop**
  (K8, K94): figure 1 of `scripts/pd_lb_fig1_2.jl` at `M = 25`, the runs of
  `scripts/pd_lb_fig3_6.jl` and `scripts/pd_lb_fig7_8.jl` at seed 1, and seed sweeps over figures
  1 and 2 and over both runs of `scripts/pd_lb_fig3_6.jl`. The bases are built from `GeneralMesh`,
  `BSplineBasis`, `SplineQuadrature` and the five-argument `SplineDistribution` constructor, the
  `uniform` and `tails8` knots by `DRIVER_KNOTS` of `scripts/pd_lb_common.jl`, which the drivers
  share; `src/` is unchanged. For the runs of `scripts/pd_lb_fig3_6.jl` and
  `scripts/pd_lb_fig7_8.jl` at seed 1 it records, per knot vector, the stop, the minimum of `f_s`
  at the particles, the drift of mass, momentum and energy, the final entropy, the condition
  number of the mass matrix, the cell widths, the wall-clock time and the quadrature error of the
  moments `k = 0…4`; for figure 1 at seed 1 the stop, the minimum of `f_s`, the condition number,
  the cell widths and the moment errors; for the sweeps the stops at each seed. It throws where
  the moments `0, 1, 2` of a projection miss `1e-12`. The case `stop_state` logs the evaluations
  of the right-hand side in the stopping step of the 1000-particle run of
  `scripts/pd_lb_fig3_6.jl` and of `scripts/pd_lb_fig7_8.jl`, and solves that step again with a
  copy of the right-hand side without the check `f_s > 0`. The measured numbers are in K94. It
  runs with `julia --startup-file=no --project=scripts scripts/velocity_knots.jl`.
- **The Lenard–Bernstein drivers take the option `--knots tails8|uniform`.
  `scripts/pd_lb_fig3_6.jl`, `pd_lb_fig7_8.jl`, `pd_lb_fig9_10.jl` and `pd_lb_fig11.jl` build
  their basis on the `tails8` knots by default; `scripts/pd_lb_fig1_2.jl` keeps the manuscript's
  uniform knots by default** (K8, K94, K184). The `tails8` default differs from the setup that
  the manuscript states, 41 uniform cubic splines on `[−10, 10]`: each run takes its knots from
  its initial sample, equal cells on the core between the 0.5 % and 99.5 % quantiles of the
  initial velocities and 8 geometrically growing cells on each side out to `±10`, with the same
  number `M` of basis functions. `--knots uniform` gives the manuscript's setup.
  `pd_lb_fig1_2.jl` is a convergence study in `M`, and on the `tails8` knots, whose 8 tail cells
  widen as `M` grows, its figure 1 fits the exponent `0.071` (K184); with `--knots tails8`
  figure 1 builds each basis from its `10⁵` velocities and figure 2 from each sample of `N`.
  `M < 20` leaves no core cell on the `tails8` knots and stops the driver with an
  `ArgumentError`, as an unknown `--knots` value does before the run. The default seed of
  `pd_lb_fig3_6.jl` is 1, where both of its runs reach `t = 1` on the `tails8` knots; at the
  seed 2 its run of 1000 particles stops in its first step on those knots, and
  `--knots uniform --seed 2` gives the previous default run. The builder moves from
  `scripts/velocity_knots.jl` to `DRIVER_KNOTS` of `scripts/pd_lb_common.jl`, so both use one
  definition, and the script's records do not change. Each record carries the attribute `knots`.
  With `--knots uniform`, and `--seed 2` for `pd_lb_fig3_6.jl`, the drivers write the datasets of
  the previous defaults bit for bit, and the same stops and figure files. One run of each driver
  with the defaults: `pd_lb_fig1_2.jl` gives the stops of K94 and the exponents `3.36` and
  `0.76`, `pd_lb_fig3_6.jl` and `pd_lb_fig9_10.jl` reach `t = 1`, `pd_lb_fig7_8.jl` reaches
  `t = 5`, and `pd_lb_fig11.jl` reaches `t = 1`. K94 holds the numbers. `scripts/gate.jl`
  checks the attribute `knots` of every quick record and of the default records of
  `pd_lb_fig1_2.jl`, starts both quick records of `pd_lb_fig3_6.jl` from the seed 1, checks the
  `ArgumentError` of `M = 3` with `--knots tails8`, and checks the first step of
  `pd_lb_fig11.jl` on the knots that its record names.
- **The Landau scripts and the collisions page follow the stacked solve of K96.**
  `scripts/landau_cases.jl` keeps refusing `--rate-check` with `--method spline`, with a message
  that names `scripts/landau_compare.jl`, and `scripts/landau_compare.jl` drops its K96 notes.
  `scripts/gate.jl` checks that at `N = 400`, `M = 324` the rate of each method is negative, where
  it checked the spline rate positive. `docs/src/scripts/collisions.md` has the new spline rows:
  the three spline runs of `scripts/landau_cases.jl` drift the energy by `6.1e-8`, `3.0e-8` and
  `8.6e-9` and the momentum by up to `3.4e-9`, `1.6e-9` and `2.3e-9`, because their samples leave
  44 to 55 of the `M = 100` supports empty, so the stacked `K` has rank 44 to 55, not `M − 1 = 99`
  (recorded under K176). The pairwise BKW row of that table is re-measured, with
  Julia 1.13.4 and GeometricSolvers 0.1.0: the energy drifts by `2.1e-16` and the momentum by
  `8.3e-17`, and `S_h` runs from `−2.838474` to `−2.838576`, so the row starts at the same `S_h` as
  the spline BKW row. `docs/src/manual/landau.md` drops its K96 warning and states the stacked
  minimum-norm solve.
- **`scripts/landau_rank_cutoff.jl` measures the singular values of the stacked `K` against the
  rank cutoff `√max(M, 2N) eps` of its SVD solve** on the weighted lattice of
  `scripts/landau_compare.jl` at `N = 400` and `3600`, `M = 324`, and the size of `v̇` on the
  particles of the smallest weights (K170). It runs with
  `julia --startup-file=no --project=scripts scripts/landau_rank_cutoff.jl`.
- **`scripts/lowrank_overflow.jl` measures four inputs of the low-rank factorisations whose
  entries are finite in `T` but whose products, norms or singular values overflow**, in Float64
  and Float32, the last in Float32 only: the NaN bases of the grid and the spline space (K152),
  the non-finite core of the spline factorisation (K153), the overflowing rank threshold of the
  grid factorisation (K154), and the fixed-mode projection that the scaling of the spline
  factorisation loses (K155). It runs with
  `julia --startup-file=no --project=. scripts/lowrank_overflow.jl`.
- **`scripts/lenard_bernstein.jl` and `scripts/profile.jl` take `--seed`, by default `2`**; the
  three MP-LB cases of `scripts/lenard_bernstein.jl` default to `1`. `scripts/lenard_bernstein.jl`
  calls `Random.seed!(seed)` before `initial_distribution` of `scripts/pd_lb_common.jl` draws the
  particles, and `scripts/profile.jl` calls `Random.seed!(OPT.seed)` inside `step_clb`, so both the
  warm call and the profiled `--model clb` call draw the same sample. Without seeding,
  `NormalDistribution` draws from the unseeded global generator (K104), so a run can draw a sample
  whose `L²` spline projection undershoots below zero and throws a `DomainError` (K8). At
  `--case normal`, with 1000 particles, 41 basis functions, `h = 0.01` and `t = 1`, `lb` completes
  at 19 of the seeds 1 to 20 (all but `8`), and `clb` and `rclb` each complete at 14 of them
  (`2, 3, 4, 5, 6, 10, 11, 12, 13, 15, 16, 17, 18, 20`), the same 14 for both, so all three
  methods complete at those 14. The `clb` step of `scripts/profile.jl`, on its own basis
  (`nknot = 41`, `order = 4`) with `dt = 0.001` and `t = 0.001`, completes at 13 of the seeds 1 to
  20 (`2, 3, 5, 6, 10, 11, 12, 13, 15, 16, 17, 18, 20`). Those 13 seeds are the ones at which both
  scripts complete, and `2` is the first such seed from 1. `scripts/lenard_bernstein.jl` prints
  the seed in its status line, and `scripts/profile.jl` writes `--seed` in its report.
- **Spline parity benchmark and structural probe scripts (`scripts/spline_parity_benchmark.jl`,
  `scripts/spline_parity_probes.jl`).** `scripts/spline_parity_benchmark.jl` pins BLAS to one
  thread and measures wall-clock time per step, allocations per step, energy drift and L² drift
  for `GalerkinMidpoint`, full-order spline `ParitySplitting`, `LowRankParitySplitting` (under
  both `UnshiftedKineticEnergy` and `ShiftedKineticEnergy`), and `ProjectorSplitting(:strang)` (RK4
  and `ImplicitMidpointSubsteps`) on linear Landau, nonlinear Landau (`α = 0.5`) and two-stream
  fixtures over `[-10, 10]`, writing `spline_parity_benchmark.toml` to `--results-dir`. The energy
  drift of an entry is relative to its own initial energy in its own gauge (`H` unshifted, `H̃`
  shifted), so it does not compare across gauges; each entry also records the absolute drift as
  `energy_drift_abs`. `scripts/spline_parity_probes.jl` measures
  the constant Galilean shift `u0 = P / M` on drifted two-stream and bump-on-tail distributions
  and compares the discrete momentum self-force of the `C²` cubic spline Poisson solver against
  the 1D de Rham compatible triple on a warped periodic x-mesh, writing `spline_parity_probes.toml`
  to `--results-dir`. `scripts/Project.toml` adds `SimpleSplines` to `[deps]`.
- **`scripts/landau_damping_1d1v.jl` steps with `ImplicitMidpoint()` and the default matrix-free
  solver instead of `RK4()` (K202).** The fitted rates are `γ = -0.153347` (`nv = 1025`,
  `dt = 0.05`) and `-0.153427` (`nv = 2049`, `dt = 0.025`), where `RK4()` gave `-0.153534` and
  `-0.153474`; both pass the script's checks (within `1.5e-3` of `-0.1533`, and halving the step
  moves the rate by `8.0e-5`, below `1.5e-4`). The run takes about 67 s instead of 37 s.
- **`scripts/grid_parity_solver_build.jl`** measures what one GeometricSolvers solver per run
  would save in a step of the grid `ParityMidpoint` and `ParitySplitting`, on a 64 × 128 grid in
  Float64 at `tstep = 0.05`. For the one Newton–GMRES solve of each step, on the step's own
  residual, method and `Options`, it measures the bytes (the minimum over three calls after a
  warm-up call) and the lower median time of 20 calls of `GeometricSolvers.solve`, which builds
  the solver state in every call, and of `solve!` on one solver from `init`, and prints the
  difference per step and as a share of the step. It throws where the two paths take different
  Newton iterations or Jacobian–vector products, or reach solutions that differ by more than the
  step's tolerance times the norm of the solution. It also throws where the new f⁺ of the step in
  `src/` and the one that the solution of the `solve` path gives differ by more than the step's
  tolerance times the norm of f⁺, so the measured solve is the step's own. With
  GeometricSolvers 0.1.9 on Julia 1.13.5, at base commit `ab7e2d87`, the `solve` path allocates
  1 366 704 bytes in a `ParityMidpoint` step of 1 662 240 bytes (82 %) and 2 709 248 bytes in a
  `ParitySplitting` step of 2 906 048 bytes (93 %); the `solve!` path allocates 0 bytes. The
  times vary with the load of the machine and the script reports them only. `src/` is unchanged.

### Documentation

- **The docstring of `discrete_gradient_step!` again has a `# Tolerance` section, and its
  `# Structure` section again says where the H-theorem holds.** `# Tolerance` names the residual
  floor that `abstol` must exceed; for `GonzalezGradient` the floor grows as the displacement
  `|Δv|` falls, so near equilibrium a run with the default gradient can stop with `MAXITERS`
  (K271). `# Structure` says that the H-theorem holds for the fixed point of the iteration, and
  that the accepted state differs from the accepted iterate by the residual, of at most `abstol`.
- **The docstring of `CollisionIntegrator` and the manual page "methods" name the three
  non-metriplectic Lenard–Bernstein operators** `LenardBernstein`, `ConservativeLenardBernstein`
  and `RescaledConservativeLenardBernstein`, which `CollisionIntegrator` steps with
  `MidpointScheme()`.

### Internal

- **Four `_default_scheme` methods of `CollisionIntegrator` that repeated the generic
  `CollisionOperator` methods are removed.** The resolved default scheme of every model and
  gradient is unchanged, and a test pins it for the particle models.
- **The `Float32` and `Float64` identity checks of `GonzalezGradient` and `AVFGradient` on
  `MetriplecticLenardBernstein` take their bounds from rounding.** The bounds follow from the
  rounding of the two entropies and of the dot product, and for `AVFGradient` also from its
  quadrature error, estimated against the 32-point rule, with `|Δv| = 0.25` in `Float32`. A mutant
  that evaluates the gradient at the midpoint fails in both precisions.
- **The momentum bounds of the midpoint tests of `test/integration/landau_solver.jl` and
  `test/integration/metriplectic_solve.jl` no longer add `abstol` terms**, because the momentum of
  the accepted state is conserved to rounding. The 2D Dougherty midpoint test asserts the energy
  bound `(Δt/2) · abstol · Σ w‖f‖₁` plus rounding.
- **A new test checks that the endpoint Hermite guess of the `MetriplecticLenardBernstein`
  midpoint path is third order**: the first residual falls by a factor of about 8 when `Δt` is
  halved.
- **The reference generators `test/helpers/generate_metriplectic_reference.jl` and
  `generate_metriplectic_trajectory.jl` take their steps with `CollisionIntegrator` and
  `MidpointScheme()`**, at the absolute tolerance `3e-16·√N` of the committed solves, so the data
  in `test/data/` can be regenerated with the current API. They reproduce the committed files and
  throw where the step (the trajectory: step `k`) differs by more than `2·abstol` (`2k·abstol`).
  On Julia 1.13.5 the largest differences are `0.65·abstol` and `0.56·abstol`; the data is
  unchanged.
- **The seven Newton–GMRES solves build their forcing in the element type of the state, and the
  results do not change in `Float64` or in `Float32`.** The solves of the grid and spline
  `ParitySplitting` and `ParityMidpoint`, of `LowRankParitySplitting` and `LowRankParityMidpoint`,
  and of the spline `GalerkinMidpoint` built `GeometricSolvers.FixedForcing(1e-3)`, a
  `FixedForcing{Float64}` whatever the element type of the state. They build
  `FixedForcing(T(1e-3))`, a `FixedForcing{T}`, with `T` the element type of the state. The value
  that reaches the solve is the same: GeometricSolvers (0.1.8, the `[compat]` floor, and 0.1.9)
  converts the forcing to the real type `R` of the state in its Newton solve,
  `η = R(compute_forcing(...))`, and `compute_forcing(::FixedForcing{R})` returns
  `max(f.η, 2eps(R))`. So `FixedForcing(1e-3)` and `FixedForcing(T(1e-3))` give the same `η` in
  `Float32` and in `Float64`. What changes is the type of the forcing object, and a check: the
  quality test `test/quality/source_scan.jl` parses `src/` and refuses a `FixedForcing` of a
  floating-point literal.
- **The 20-step conservation test of `CoadjointSineBasis` bounds the drift by the step count
  (K233, test-only).** The testset "CoadjointSineBasis conservation and wall density" asserted the
  fixed bounds `1e-5` in `Float32` and `1e-12` in `Float64` on `opnorm(UᴴU - I)` and on the
  relative mass and purity drifts after 20 steps. The drift grows by up to about `8.5 eps(T)` per
  step, and the `Float32` purity drift reached `1.0442985f-5` on Apple silicon and on macOS CI, so
  the test failed on correct code. It now asserts `32 n eps(T)` with `n = 20`, the bound that the
  same testset asserts over 200 steps: `7.6e-5` in `Float32`, looser than before, and `1.4e-13`
  in `Float64`, tighter than before. A sine kinetic phase that is not unitary by `1 + 4 eps(T)`
  still fails it.
- **The low-rank parity and RK4 steps allocate less: the parity bases factorise no mass matrix,
  the RK4 substeps reuse their stages, and the Newton–GMRES residual reuses its midpoint.**
  `SplineFactorSpace` holds the half maps `Eplus` and `Eminus` of the even and the odd velocity
  subspace and the upper Cholesky factors `Uplus` and `Uminus` of their mass matrices
  `Eᵀ Mv E`, built once by its constructor (the type change is under Breaking Changes); each
  parity basis of a spline state factorised `Eᵀ Mv E` again. Each step of `BUG`,
  `AugmentedBUG`, `MidpointBUG` and `ProjectorSplitting` with RK4 substeps takes the four stages
  and the stage input of its substeps from one set of arrays per state shape, where every
  substep allocated them; each substep still writes its result into an array of its own. The
  residual of the `:gmres` stage-2 solve of `LowRankParitySplitting` forms its midpoint in one
  buffer per solve.
  The tests compare the steps with the reference path to `8 * eps(T)` in norm; in the runs at
  head, on the development machine and on Ubuntu CI, the states also agreed bit for bit.
  `scripts/lowrank_parity_cost.jl` reports the least bytes of 5 steps, each from a copy of the
  same state, after one compiling step. With Julia 1.13.5, `--check-bounds=auto`, 2 BLAS
  threads, SimpleSplines 0.5.0 and PoissonSolvers 0.9.1, in Float64 on macOS on Apple silicon, a
  `LowRankParitySplitting` step on the 16 × 32 cubic spline test case at the ranks (6, 6)
  allocates 3 831 424 bytes at head `693acee` instead of 3 914 176 at the base commit `ab7e2d87`
  with `:unweighted` truncation, and 4 114 272 instead of 4 528 032 with `:weighted`; a `BUG`
  step on the 64 × 64 grid at rank 64 allocates 2 289 152 instead of 2 813 632 bytes. Each tree
  gave the same bytes in both of its two cold processes. The times depend on the load of the
  machine.
- **The package module imports every name explicitly (K82, in part).** Each bare `using` of
  `src/VlasovMethods.jl` — `FFTW`, `HDF5`, `LinearAlgebra`, `Parameters`, `ParticleMethods`,
  `PoissonSolvers`, `ProgressMeter`, `Random`, `Sobol`, `SpecialFunctions`, `StaticArrays` and
  `SimpleSplines` — names the bindings that the package takes from it, and
  `test/quality/explicit_imports.jl` asserts `check_no_implicit_imports(VlasovMethods)`. The
  public checks of the package stay out, and K82 keeps them.
- **The long relaxation-run testset of the collision operator has its own `Float32` mass bound
  (test-only).** "Relative entropy to the fixed point decreases towards Gibbs" in
  `test/coadjoint/collisions.jl` bounds the mass error of the whole run by `1.0f-4` in `Float32`,
  about `840 eps(Float32)`, where it shared the single-step bound `1.0f-5`; the run reached
  `3.64e-5` on x86_64 CI, so the old bound failed on round-off accumulated over the steps. The
  single-step bounds and the `Float64` bounds are unchanged. No API and no result changes.
- **The Newton–GMRES residuals and Jacobian–vector products of the grid `ParitySplitting` and
  `ParityMidpoint` allocate nothing.** They evaluate the Arakawa bracket by `poisson_apply!` and
  the field `G ρ ⊗ 1` by `mul!` into buffers that `run!` allocates once per run, where every
  call allocated three to twelve state-sized arrays. On a 64 × 128 grid in Float64, at
  `tstep = 0.05`, a `ParityMidpoint` step allocates 1.7 instead of 10.2 MB, and a
  `ParitySplitting` step 2.9 instead of 4.7 MB, against the base commit `b35c9b63`, with
  `scripts/grid_parity_allocations.jl`. Both steps are faster, by a factor that depends on the
  machine. The states agree bit for bit. Most of the allocation that remains is the Krylov basis,
  which each solve builds.
- **The implicit plasma substep of `CoadjointMaxwellSplitting` with `diamagnetic = true` solves
  its Cayley system matrix-free, and its workspace grows as `O(N R)` (K219).** The 1D2V
  `coadjoint_maxwell_step!` formed, per p2 slice and per Picard iterate, the dense
  Fourier-space Cayley matrix `S = diag(eph) + i a diag(cfac) F G F⁻¹` and factorised it by LU,
  so a `CoadjointMaxwellWorkspace` with the implicit buffers held two `N × N` complex matrices
  (32 N² bytes in Float64, 512 MiB at N = 4096) and a step cost `O(N³)`. Each orbital column is
  now solved by the GMRES of GeometricSolvers (`gmres_solve!`, modified Gram–Schmidt) with
  restart `min(N, 64)`, right-preconditioned by `diag(eph)`, on an operator that applies `G`
  (the potential on the Fourier grid, or its banded Galerkin matrix on the spline basis)
  through the 1D FFT plans. A solve stops at a true relative residual of `4 eps(T)`, or at
  `16 eps(T)` after a GMRES call whose Givens estimate has converged, in both element types and
  independent of `tol`, so the Cayley transform stays unitary to rounding at every `tol`; each
  Picard iterate after the first starts from the last solution of its column. On the 8-column
  state of `scripts/maxwell_matrix_free_benchmark.jl` (commit `3a2c44c`, Julia 1.13.5) the
  workspace takes 2.4 MiB (Fourier) and 8.6 MiB (spline) at N = 1024 in Float64, and a step
  13.7–34.7 ms; a warm step still allocates 0 B. The substep agrees with a dense solve of the
  same system to within 13 eps(T) on the fixtures of the tests. Above N = 64 the GMRES
  restarts and can stall where the dense solve succeeded: each solve has a budget of 600
  Arnoldi products, and a solve that exhausts it, or that produces a non-finite iterate, throws
  `ErrorException` naming the basis and rolls back all five state fields, as a Picard failure
  does.
- **The 3D3V Vlasov–Maxwell operators share one kernel for x, y and z (K206).** The three kinetic
  substeps, the three Peierls decompositions, and the per-axis Weyl currents, longitudinal fields
  and kinetic energies were copies that differed in the axis. Each is now one function that takes
  the axis as `Val(1)`, `Val(2)` or `Val(3)`, modelled on the 2D2V kernel. The Leray projection of
  the axis current takes its axis as a `Val` instead of a runtime `axis::Int` branch and drops its
  `label` argument. `src/coadjoint/maxwell_3d.jl` shrinks from 1941 to 1550 lines. The results
  are unchanged: on a 32³ grid with 4 orbitals, `coadjoint_maxwell_step!` with
  `CoadjointMaxwellSplitting(2)` takes 13.1 ms before and 13.4 ms after in `Float64` and 9.2 ms
  before and 9.4 ms after in `Float32`, allocates 0 bytes in both, and gives the same energy to
  every printed digit. Measured on `origin/main` (`431d4f9`) against this change, one cold
  process each, minimum of 7 steps, Julia 1.13.5. The internal helpers `_maxwell_3d_step_x!`,
  `_maxwell_3d_step_y!` and `_maxwell_3d_step_z!` are replaced by `_maxwell_3d_step_axis!`.
- **`dual_parity_modes` and `klimontovich_deposition` solve with the factors of their Kronecker
  products.** `dual_parity_modes` returned `kron(Ψ⁻, Φ) / B` with `B = -K_v ⊗ D_x`, a dense LU
  of size `(mv mx)²`; it now returns `kron(-(Ψ⁻ / K_v), Φ / D_x)`, by
  `(A ⊗ C)(E ⊗ F)⁻¹ = A E⁻¹ ⊗ C F⁻¹`, with the solves of size `mv` and `mx`. The deposition
  layer held the dense Cholesky factors of the two spline mass matrices and returned
  `(M_x \ c) / M_v`; it now holds the `KroneckerMass` of SimpleSplines, circulant in `x` on a
  uniform mesh and banded in `v`, and solves in place in the moment matrix. The results agree
  with the dense solves to `10 eps(T)` times the condition numbers of the factors, in `Float32`
  and `Float64`.
  Measured on `origin/main` (`e259780`) against this change with BenchmarkTools, one BLAS
  thread, Julia 1.13.4: at `mx = mv = 32` modes on 64 × 131 cubic splines, with the Fourier
  modes `k = 1, …, 16` in `x` and the velocity modes `Λ_k ± Λ_{n+1-k}`, `dual_parity_modes`
  takes 24 ms and 75 MiB instead of 400 ms and 230 MiB. A forward pass of the deposition of
  10⁵ particles on 64 × 131 cubic splines takes 5.2 ms either way and allocates 69 KiB instead of
  197 KiB; its mass solve alone takes 182 µs instead of 126 µs there, 2.97 ms instead of
  4.42 ms on 256 × 515: its time grows linearly in the number of coefficients, and that of the
  dense solve grows faster. Zygote still cannot differentiate the bridge loss, and the
  structured solve has no AD rule (K207); ForwardDiff in the parameters of the spline frontend
  gives the gradient of the dense solve. The circulant mass operator writes a scratch buffer of
  its own on every solve, so a deposition layer belongs to one task, as its docstring now says.
- **The known issue of the two fixed-point iterations of `LowRankParitySplitting` on the grid is
  K185.** It was filed as K157, an ID that the branch of #170 had already taken for an entry that
  it removed before its merge. `KNOWN_ISSUES.md` never reuses an ID, so the entry takes the next
  free one.
- **The default background of `ParitySplitting` and `LowRankParityDistribution` divides before it
  sums (K135, K141).** The x-mean of the even part divided by `nx` after the sum over x, so finite
  values whose even part sums past `floatmax(T)` in a column, such as `floatmax(T)` in two rows of
  a column and its mirror, made a non-finite background, and both constructors refused the finite
  values as not finite. Each value is now divided by `2nx` before the sum, and both constructors
  accept such values, in `Float32` and `Float64`. On such values the Hamiltonian and the bracket
  term that `run!` evaluates are still not finite.
- **The `f⁺` solve of `ParitySplitting` converges on a state whose even part is zero or small
  against its odd part, on the grid and with the spline `stage2_solver = :gmres` (K128).** Its
  residual bound was `tol ‖1 ⊗ f0 + f⁺‖₂`, which scales with the even part alone, while the
  residual also holds the bracket term of `f⁻`. On such a state the bound was below the round-off
  of the residual, so the solve ended `MAXITERS` and `run!` threw on the first step, as from
  `(1 + 0.2 cos(x/2)) e^{-v²/2} v` on 16 × 32 grid nodes at `τ = 0.1`, and from its
  antisymmetrised coefficients on 16 × 32 cubic splines with a zero background at `τ = 0.025`,
  in `Float32` and `Float64`. The bound is now `tol ‖1 ⊗ f0 + f⁺ + f⁻‖₂`, the norm of the state,
  in both models. On the grid state at τ from 0.01 to 0.5 the residual floor measured 0 to
  `0.11` times `eps(T) ‖f⁻‖₂`, against 0 to `2.8` times `eps(T) τ ‖P(f⁻, h)‖₂`, the other term
  considered, so the default `tol = 4eps(T)` meets the bound with the wider margin; Julia 1.13.4,
  `scripts/parity_residual_floor.jl`. The spline `:fixedpoint` solver is unchanged.
- **The two parity constructors share their checks (K140).** One helper beside
  `_parity_background` checks the symmetry of the velocity grid, the finiteness of the values
  and of the background and the evenness of the background, and symmetrises the background, for
  `ParitySplitting` and `LowRankParityDistribution`. Each constructor keeps its messages.
  `LowRankParityDistribution` now checks the background before the ranks, so an input with both a
  bad background and a bad rank gets the message of the background.
- **The truncation rank of `AugmentedBUG` and `LowRankParitySplitting` names a tolerance that is
  `NaN` or negative (K143).** `_least_rank` throws
  `ArgumentError: the tolerance of the truncation is a real ≥ 0; got …` where it threw
  `collection must be non-empty`. Neither method passes such a tolerance to it.
- **`LowRankDistribution(space::SplineFactorSpace, F, r; fixed)` factorises a finite `F` whose
  L² norm overflows and whose L² singular values are finite (K150).** The rank threshold
  `max(nx, nv) eps(T) ‖Ux F Uvᵀ‖_F` was `Inf` for such an `F`, for example entries near
  `floatmax(T) / 2`, so no singular vector of `F` was kept and `V` was only the deterministic
  completion. Where that norm overflows, the factorisation works on `F / s`, with `s` the power
  of two of `maximum(abs, F)`, and scales `S` back by `s`; elsewhere `s = 1`, so an entry far
  below the largest keeps its projection on a fixed mode. At full rank on 16 × 100 cubic
  splines, such an `F` is reconstructed to `7 eps(T) max |F|` (`Float64`) and
  `15 eps(T) max |F|` (`Float32`), where it missed by `4.5e15` and `8.4e6` of those units, on
  Julia 1.13.4. For `F` of scale `1e-3` to `1e3`, at the ranks 4 and 16, with and without fixed
  modes, the factors were bitwise those of the base 97510c9 in all 72 cases measured.
- **The energy bounds of the 400-step testsets of `LowRankParitySplitting` come from the
  round-off of the step, in `Float32` and `Float64` (test-only).** The 400-step testsets of
  `LowRankParitySplitting`, "an odd number of velocity nodes and the least ranks" in
  `test/lowrank/parity.jl` and the two 400-step testsets of `test/lowrank/spline_parity.jl`, bound
  the energy drift by one `eps(T)` per step, `400 eps(T)`. On Julia 1.13.4, with and without
  `--check-bounds=yes`, their drift grows linearly with the step count by about the same number
  of `eps(T)` in `Float32` and `Float64`, at most `0.31 eps(Float32)` and `0.47 eps(Float64)` per
  step, so it is round-off; at most `122 eps(Float32)` and `187 eps(Float64)` is measured. The
  shifted-gauge testset "400-step shifted LowRankParitySplitting energy conservation" in the same
  file adds no growth after step 200 (`3.0 eps(Float32) = 3.5e-7`), and its bound is two energy
  evaluations of `8 eps(T)` each, `16 eps(T)`, against at most `3.0 eps(Float32)` and
  `7.4 eps(Float64)` measured. Scaling `f0` by `1 + 2 eps(T)` after each step drifts by 630 to
  910 eps, and by `1 + eps(T)` by 397 to 404 eps on the shifted case, in both precisions; the
  `RK4` truncation drift of `ProjectorSplitting(:strang)` at rank 6 on the shifted case is
  `6.0e-6` to `7.9e-6` in `Float32` and `1.0e-5` in `Float64`. The bounds catch these in both
  precisions, where the earlier `Float64` bound of `1e-12`, about `4500 eps(Float64)`, passed the
  scaled `f0`. The explicit control of `test/verification/lowrank_parity.jl` asserts a drift above
  the pass bound `400 eps(T)` of `test/lowrank/parity.jl`; it drifts by `5.6e-3` in both
  precisions.
- **The `SpecialFunctions` compat floor rises from `2` to `2.2` (compat only).** SpecialFunctions
  2.2 is the first release that admits IrrationalConstants 0.2. GeometricSolvers 0.1.0 bounds its
  weak dependency IntervalArithmetic at `1.0.14 - 1`, which Makie brings in through
  DelaunayTriangulation and ExactPredicates, and IntervalArithmetic 1.0.5 and later bound their
  weak dependency IrrationalConstants at `0.2.6 - 0.2`, so SpecialFunctions 2.0 and 2.1 cannot be
  resolved together with them. An environment that holds `SpecialFunctions` at `2.0` or `2.1` does
  not resolve this version. No API and no result of this package changes.
- **The test project's `ForwardDiff` and `JET` floors rise (test-only).** `test/Project.toml`
  raises `ForwardDiff` from `"1"` to `"1.4"`, because GeometricSolvers 0.1.0 requires
  ForwardDiff 1.4, and `JET` from `"0.10.1, 0.11, 0.12, 0.13"` to `"0.12, 0.13"`, because JET
  0.10 and 0.11 admit Julia 1.12 only, below the package floor of 1.13. The advisory Downgrade
  job could not resolve the old floors. Both are test-only dependencies: no
  environment that installs the package changes, and no API and no result does.
- **`[compat]` drops GeometricIntegrators 0.18 and bounds `GeometricIntegratorsBase` at `0.7.3`
  (compat only; K202).** `GeometricIntegrators` reads `"0.19"`, where it read `"0.18.6, 0.19"`,
  because 0.18 needs GeometricIntegratorsBase 0.6. `GeometricIntegratorsBase` joins `[deps]` as a
  direct dependency with `"0.7.3"`, the first release whose GeometricSolvers extension takes a
  GeometricSolvers method as the `solver` of a `GeometricIntegrator`, which the default solver of
  the grid 1D1V `ImplicitMidpoint()` above is. GeometricIntegratorsBase 0.7.2 has no such
  extension and types the solver method as `SolverMethod`, so that default raises a `MethodError`
  there. No package is installed that was not already: GeometricIntegrators brings in
  GeometricIntegratorsBase, and the bound only narrows resolution. An environment that holds
  GeometricIntegrators 0.18 or GeometricIntegratorsBase below 0.7.3 does not resolve this version.
  The grid tests pass on GeometricIntegrators 0.19.0 with GeometricIntegratorsBase 0.7.3 and
  GeometricSolvers 0.1.1, the lowest GeometricSolvers that 0.7.3 admits, and on GeometricSolvers
  0.1.6. The floor of GeometricBase rises with it, from `0.15.1` to `0.15.4`, the lowest version
  that GeometricIntegratorsBase 0.7.3 admits, so that the `[compat]` floor names a version that
  resolves.
- **`[compat]` raises the PoissonSolvers floor to 0.9.1 (compat only).** The entry sets
  `PoissonSolvers = "0.9.1"`, where it was `"0.6.2, 0.7"`; PoissonSolvers 0.6.2 and 0.7 are no
  longer admitted, and the reason for the floor is in the K226 entry under Bug Fixes. No code
  changes for 0.9, which carries the changes of 0.8. PoissonSolvers 0.8 adds the 2D tensor-product
  and the Helmholtz spline solvers and restricts the 1D call methods of `Potential` to a vector
  coefficient type, which every 1D potential has. PoissonSolvers 0.9 makes `PoissonSolverSpline` one
  type for every dimension, with the dimension as its second type parameter; the bound
  `PT <: PoissonSolverSpline{T}` of `SplineLowRankFields1D1V` keeps its meaning, and the spline
  Vlasov–Poisson model still refuses a 2D potential, by its basis check. PoissonSolvers 0.9 also
  deflates a periodic 1D spline solve on a non-uniform mesh with the mass; the spline models solve a
  load of zero mean and shift the result to `∫φ dx = 0` themselves, so their potential changes by
  round-off only. The test groups `core` and `quality` passed with PoissonSolvers 0.6.2, 0.7.1,
  0.8.0 and 0.9.1 on Julia 1.13.4, while the bound still admitted them. The entry on SimpleSplines
  0.9 under Breaking Changes raises the bound to `"0.12"`, which admits no 0.9 release.
- **The `ParticleMethods` compat bound moves from `0.2` to `0.3` (compat only).** ParticleMethods
  0.3 adds per-particle parameters and `ParticleTrajectory`, which the weight of a `ParticleList`
  and the trajectory output of `run!` will build on. ParticleMethods 0.3 defines no `h5save` and
  `h5load` of its own and adds its methods to GeometricBase's; the `h5save` and `h5load` of this
  package are ReducedComplexityModeling's, and no file of `src/`, `ext/`, `test/` or `scripts/`
  saves or loads a `ParticleList`. None of them uses the other parts that 0.3 removes or changes:
  the field `particles` of a `ParticleList` and `eachparticle`, its field-wise constructor and type
  parameters, the type of its species index, `chargeweights` and `ChargeWeights`, a single index
  other than an integer, `propertynames`, and the order of its parameters. The full suite passes
  with ParticleMethods 0.3.0. No other bound changes, and no API or result of this package changes.
- **The plotting extension checks for an empty `ParticleList` with `isempty`.** ParticleMethods
  0.1.2 raised `BoundsError` from `isempty` on an empty list, so `plot_distribution`,
  `plot_particles` and the collision plots of `ext/collision_plotting.jl` tested
  `iszero(length(...))`, and a comment called the fix unreleased. ParticleMethods 0.2.0 and 0.3.0
  return `true`, and the six checks use `isempty`; an empty distribution still raises the same
  `ArgumentError`. The link to ParticleMethods in `docs/src/manual/distributions.md` names its
  repository, `JuliaGNI`, in place of `JuliaPlasma`.
- **The `ParticleMethods` compat floor rises from `0.1.2` to `0.2` (compat only).** The bound
  was `"0.1.2, 0.2"`. A `ParticleList` of ParticleMethods 0.1.2 holds one `view` per particle for
  each variable, 48 bytes each; 0.2.0 holds a lazy `eachslice`. Under the lowest versions, the
  default implicit midpoint of the three Lenard–Bernstein models at Float32, N = 200, then
  measures 163748 bytes in `Base.summarysize` against the bound of 150400 in
  `test/models/lenard_bernstein_solver.jl`; with ParticleMethods 0.2.0 and every other package
  at its floor it measures 130964. No API and no result of this package changes.
- **The spline `:gmres` refusal test of `LowRankParitySplitting` takes its strict-stopping case
  at one iteration.** With the round-off floor of the Newton–GMRES solve, `solver_tol = 0` stops
  at `4 * eps(T)` times the norm of the substep state, and five iterations bring ‖F‖ within a
  small multiple of that floor on the fixture of `test/lowrank/spline_parity.jl` (Float64
  K-substep: 1.3e-15 against a floor of 2.7e-16), so whether the case refuses depends on
  round-off: it converged in the Julia 1 and Julia min core jobs of CI and refused on macOS arm64
  with Julia 1.13.5. After one iteration ‖F‖ is 8e-4 to 3e-2 in every substep and both
  precisions, and the step refuses with `MAXITERS`. Only the test changes.
- **The Jacobian–vector product of `GalerkinMidpoint` reuses the potential of the midpoint that
  the residual solved at the same Newton iterate.** Each GMRES matvec solved the Poisson equation
  of the midpoint `(A + Y)/2` once more, although it depends only on the iterate. The residual
  now stores a copy of its iterate and the Hamiltonian values of its midpoint in a store that
  each step creates once; the product takes them when its iterate equals the stored one in every
  element, and solves the potential again otherwise, so a solver that calls the product at
  another iterate gets the same result. The states agree bit for bit.
- **The combined call `f(E, X, w, t)` of a `ReducedElectricField` whose evaluation basis is its
  position basis lifts `Ψ X` once.** It deposited at `Ψₓ X` and lifted `X` again by `Ψₚ` into a
  second buffer, though the three-argument constructor passes one `Ψ` as both; it now evaluates
  the field at the one lift. A field with another `Ψₚ`, such as a `DEIMElectricField`, keeps both
  lifts, and so do separate `update!` and `efield!` calls, which may get different `X`. The field
  agrees bit for bit.
- **The low-rank K-, L- and S-fields allocate nothing once warm.** Each field of
  `LowRankFields1D1V` and `SplineLowRankFields1D1V`, with and without a given potential, takes its
  scratch from its workspace, one array per key and size, so a warm call allocates 0 bytes at
  every rank that the workspace has seen: on the grid with both velocity closures, and on the
  spline space on a uniform periodic x-mesh. On a non-uniform periodic x-mesh the Poisson solve
  of PoissonSolvers still allocates. Each workspace also gains block methods of its fields at a
  frozen potential — the columns `cols` of the K- and the L-field, and the rows `rows` of the
  columns `cols` of the S-field — which evaluate the whole field and copy the block, and both
  factor spaces gain in-place forms of `inner_x` and `inner_v`. The tests compare the fields and
  the steps of `BUG`, `AugmentedBUG`, `MidpointBUG`, `ProjectorSplitting` and
  `LowRankParitySplitting` with the code of the base commit `2930dab2`, to `8 * eps(T)` in norm.
  With Julia 1.13.5, `--check-bounds=auto`, 2 BLAS threads, SimpleSplines 0.6.6 and
  PoissonSolvers 0.9.2, in Float64 on macOS on Apple silicon, `scripts/lowrank_parity_cost.jl`
  reports for a `LowRankParitySplitting` step on the 16 × 32 cubic spline test case at the ranks
  (6, 6) 719 200 bytes instead of 3 831 424 at `2930dab2` with `:unweighted` truncation, and
  1 002 000 instead of 4 114 272 with `:weighted`; a `BUG` step on the 64 × 64 grid at rank 64
  allocates 1 068 672 instead of 2 289 152 bytes. Each tree gave the same bytes in two cold
  processes. The medians of the step times, in those two processes each, were 0.72–0.74 ms
  instead of 0.90–0.96 ms (`:unweighted`), 0.82–0.83 ms instead of 0.87–0.90 ms (`:weighted`)
  and 56.9–57.0 ms instead of 57.0–57.2 ms (`BUG`), at a load average between 8 and 13.
- **The low-rank steps keep their intermediates in the store of the field workspace.** On a
  `LowRankFields1D1V` or a `SplineLowRankFields1D1V`, the steps of `BUG`, `AugmentedBUG`,
  `MidpointBUG` and `ProjectorSplitting` take their RK4 stages and the arrays of their products,
  padded factors and stacked bases from the workspace, the same arrays on every step; a field of
  another kind under `ProjectorSplitting` takes a new RK4 workspace per step. The factors that a
  step assigns to the state are new arrays. `LowRankParitySplitting` evaluates the f⁻ block and
  the K-, L- and S-rates of its f⁺ step through the block methods of the fields on stacked factors
  in the workspace, so that each of these seven evaluations allocates 0 bytes once warm, in Float32
  and Float64. It forms the velocity range into the workspace without a `reduce(hcat, …)`, and its
  weighted truncation writes the moment bases, their Gram matrix and its LU pivots into the
  workspace on every call. The fixed-point midpoint of the parity splittings keeps its midpoint and
  its two iterates in three arrays per call. The tests compare these steps with the code of
  `2930dab2`, to `8 * eps(T)` in norm. Against `6599f859`, the merge of the field workspaces,
  `scripts/lowrank_parity_cost.jl` (the same script at both commits) reports for a
  `LowRankParitySplitting` step on the 16 × 32 cubic spline test case at the ranks (6, 6) 329 184
  bytes instead of 719 200 with `:unweighted` truncation, and 596 640 instead of 1 002 000 with
  `:weighted`; a `BUG` step on the 64 × 64 grid at rank 64 allocates 311 984 instead of 1 068 672
  bytes. Both processes of each commit gave the same bytes. The step time does not change
  measurably. The medians of the step times, in two fresh processes per commit that alternate,
  are 0.724–0.726 ms at the head and 0.736–0.743 ms at `6599f859` (`:unweighted`), 0.830–0.833 ms
  and 0.829–0.841 ms (`:weighted`), and 60.1–60.6 ms and 58.3–60.3 ms (`BUG`). The setup is Julia
  1.13.5, `--check-bounds=auto`, 2 BLAS threads, SimpleSplines 0.6.6 and PoissonSolvers 0.9.2, in
  Float64 on macOS on Apple silicon, at a load average between 13 and 13.5.
- **The periodic, bounded and potential-only grid fields of `LowRankFields1D1V` share one
  implementation (K115).** The bounded K-, L- and S-fields run on the periodic helpers
  `_shifted_gram!` and `_shifted_apply!`, over copies of `V` and `L` whose rows `1` and `nv` are
  zero, with the indicator of the unknowns, shifted by the velocity offset, as the weight of the
  term of the potential; the four range-restricted loops `_cut_gram!` and `_cut_apply!` and the
  range `_unknowns` are gone. Each periodic field and its potential-only twin share one body, which
  leaves out the kinetic term for the twin. The copies and the weight are arrays of the scratch of
  the workspace, so a warm call still allocates 0 bytes. The three periodic helpers
  `_shifted_gram!` (both methods) and `_shifted_apply!` run the rows `i` with `i + s` inside `1:n`
  without the periodic wrap and add the one wrapped row before (`s < 0`) or after (`s > 0`) them,
  so the order of each sum is unchanged. The bounded K-, L- and S-fields take less time than at the
  base commit `d1b0f8ee`; for (nx, nv, r) = (64, 64, 8), (256, 256, 16) and (1024, 512, 32) K takes
  0.088, 1.6 and 20.2 ms instead of 0.13, 2.4 and 29.3, L 0.10, 1.8 and 27.5 instead of 0.14, 2.5
  and 33.6, and S 0.082, 1.7 and 29.0 instead of 0.15, 2.9 and 38.1. The periodic K-, L- and
  S-fields and the potential-only K-, L- and S-fields take 25 % to 57 % less time, for example the
  periodic S-field 0.038, 0.86 and 14.2 ms instead of 0.087, 1.58 and 19.8. Every grid field takes
  18 % to 57 % less time than at `d1b0f8ee`, in Float64 and Float32; the gain is smallest, 18 %,
  for the bounded L-field at the largest size. `src/lowrank/fields.jl` is 36 lines shorter. The
  times are the minimum of 30 `@belapsed` samples, in two cold processes per tree run
  alternately, with Julia 1.13.5, `--check-bounds=auto` and 1 BLAS thread, at a load average
  between 11 and 12. The bounded L-field and the potential-only K-field multiply the factors of a
  term in another order, which changes their results by round-off. The tests compare each field
  with the code of `d1b0f8ee` to `8 * eps(T)` in norm, except where a result can lie far below its
  terms, which they compare to `8 * eps(T)` of the size of the terms: the bounded L-field and the
  potential-only K-field at every rank, because both cancel on some draws at r ≥ 1, and the bounded
  S-field and the potential-only L- and S-fields at rank 1, where the S-fields vanish. The
  three-step `:gmres` test of `LowRankParitySplitting` compares the ranks and the grid values of the
  result with the reference, in place of its factors: the trailing columns of `X` and `V` belong to
  singular values of `S` far below the largest, so the order of the products of the potential-only
  K-field changes them by more than `8 * eps(T)`, while the grid values agree to `8 * eps(T)`.
- **A new testset of `test/methods/splitting.jl` runs `run!(::SplittingMethod, h5file)` on a
  model of `ParticleDistribution(xdim, vdim, npart)`, whose weights are a per-particle parameter
  (test-only).** It checks that the file holds `w` once, as a per-particle parameter and not as a
  variable, that each step holds the `xdim + vdim` rows of the state, that the first and the last
  step carry the model's weights, and that the trajectory has one step per time of the solution.
  A `run!` that writes `w` as a row of each step, and one that drops `w`, both fail it.

## [0.5.1] — 2026-11-25

### Internal

- **`[compat]` admits SimpleSplines 0.5 (compat only).** The bound is `SimpleSplines = "0.4, 0.5"`.
  SimpleSplines 0.5 throws an `ArgumentError` for a mesh that 0.4 built silently and wrong: a
  domain whose length overflows, or breakpoints that are not finite and strictly increasing. It
  also fixes the derivatives of a periodic basis at the seam for `ForwardDiff.Dual` arguments,
  and the double count just below the right end in periodic `evaluate`. No API of this package
  changes. SimpleSplines 0.5 resolves with GeometricBrackets 0.4.1 and PoissonSolvers 0.7.1,
  which the existing bounds admit.

## [0.5.0] — 2026-11-24

### Bug Fixes

- **`NormalDistribution` draws independent positions and velocities (K104).** `initialize!` called
  `Random.seed!(1234)` between the draw of the positions and the draw of the velocities. After a
  caller's `Random.seed!(1234)`, as in the default run of `scripts/vlasov_poisson.jl`, both were the
  same normal draws, and every particle lay on one line of phase space; every call also returned
  the same velocities, and reset the global generator for the draws after it. The velocities are
  now drawn from the global generator without the reseed, so a sample of a given seed differs
  from before. A new testset of `test/distributions/particle_distribution.jl` checks the
  correlation of the positions and the velocities, and that two calls draw different velocities.
  `scripts/pd_lb_fig1_2.jl` took its fixed sample from the reseed; it now takes `--seed`, 1 by
  default, seeds the draw of figure 1 and each draw of figure 2 with it, and records it in both
  HDF5 files. At the seed 1, figure 2 stops at `N = 3162` and `N = 17783` where it stopped at
  `N = 5623` and `N = 31623` (K94). `scripts/gate.jl` checks the convergence figures within bounds
  instead of at their stop points: it runs the driver with its defaults, checks that each record
  holds the points that do not stop and `stopped_at` at the first that does, that each sweep
  computes at least a quarter of its points, and that the fitted exponents lie in `[3, 5]` and
  `[0.1, 2]`, bounds that every seed from 1 to 20 meets. The edge runs of `pd_lb_fig7_8.jl`,
  `lenard_bernstein_metriplectic.jl` and `landau_cases.jl` that stop check that the record holds
  the steps reached and `stopped_at` the step after them, not the step at which they stop.
- **`ShiftedNormalV` draws its velocities from the caller's stream (K105).** `initialize!` called
  `Random.seed!(1234)` between the draw of the positions and the draw of the velocities, so every
  call returned the same velocities, whatever the caller seeded, and reset the global generator
  for the draws after it. The velocities are now drawn from the global generator without the
  reseed, so a sample of a given seed differs from before. A new testset of
  `test/distributions/particle_distribution.jl` checks that the seeds 1 and 2 give different
  velocities. `scripts/pd_lb_fig3_6.jl` takes `--seed`, 2 by default, and seeds both of its runs
  with it: 2 is the first seed at which both reach `t = 1`, and at the seed 1 the run of 1000
  particles stops at `t = 0.0016` (K94). `scripts/lenard_bernstein_metriplectic.jl` seeds the
  shifted normal with `--seed`, 1 by default, as its other two cases, and
  `scripts/lenard_bernstein_metriplectic_rate_stalls.jl` seeds its sample with the driver's
  default seed. At the seed 1 the shifted normal with the Dougherty form reaches
  `t = 1`, and the Jeyakumar form stops at `t = 0.0016` (K95). The edge run of `scripts/gate.jl`
  whose Picard solve does not converge now takes the Jeyakumar form. The gate's quick runs of the
  shifted normal reach their final time and meet the 5 % tolerance at the default seeds but not
  at every seed (K106, K107).
- **The metriplectic paths take `log|f_s|`, as the Landau and Lenard-Bernstein manuscripts do.**
  `CollisionEntropy` evaluates `S_h = ∫ f_s log|f_s|` (`eq:disc_entropy`), `compute_J!` of
  `Landau` and of `MetriplecticLenardBernstein` project `1 + log|f_s|` (`eq:defn_Lk`), and
  `compute_entropy` sums `f log|f|`. Where `f_s > 0` nothing changes. Where the L² projection of
  the particles undershoots below zero at a quadrature node, each returns a finite value; before,
  each threw a `DomainError`. A node where `f_s` is zero or not finite throws a `DomainError`;
  before, an infinite value passed the guard. `compute_J!` gives the exact gradient of
  `CollisionEntropy` with respect to the particle velocities on a sign-changing projection: the
  new tests compare it with a central difference, for `Landau` and for
  `MetriplecticLenardBernstein`. `compute_coefficients` of `ConservativeLenardBernstein` and
  `compute_coefficients_rclb` of `RescaledConservativeLenardBernstein` keep their `DomainError`
  for `f_s ≤ 0`, because both operators assume `f_s > 0`: the ratio `f_s'/f_s` is undefined at
  `f_s = 0`, and the PD-LB manuscript states the Lenard-Bernstein H-theorem for a strictly
  positive `f` (K8).
- **`compute_L!` of `Landau` weights the grid by the mobility `|f_s|`**, the `M(f) = |f|` of the
  Landau manuscript's appendix bracket `eq:landau_bracket_modified`. With the signed weight
  `W_a f_s(v_a)`, `𝕃` had a negative eigenvalue where `f_s` changes sign — `−2.08e-3` times
  `max|𝕃|` on the projection of the unit Gaussian on 7 knots of order 3 — and the discrete
  H-theorem failed. Now `𝕃` is symmetric and positive semi-definite for every finite `f_s`, and
  `𝕃 1 = 0` wherever the basis functions sum to one; where `f_s > 0` it is unchanged.
- **`Picard_iterate_Landau_nls!` iterates to a tolerance and stores velocities and a vector field
  that belong together (K5, K6).** It stops at the first iterate `v_k` whose max-norm residual
  `‖v_k − v_prev − Δt f_k‖∞` is at most `abstol`, with `f_k` the vector field at the midpoint
  `(v_k + v_prev)/2`, gives the particles `v_prev + Δt f_k` and stores `f_k` for the next step's
  Hermite guess. Before, it ran exactly five iterations and kept the last iterate
  `v_5 = v_prev + Δt f_4` beside `f_5`. On the 16 × 16 lattice of
  `test/integration/landau_solver.jl` at `Δt = 1e-3`, the five iterations left a max-norm
  residual of `2.9e-9` and drifted the energy by `1.2e-11`; with `abstol = 1e-12` the step takes 9
  evaluations and drifts the energy by `4.4e-16`, within the bound
  `(Δt/2) · abstol · Σ w ‖f_k‖₁` that the new test derives. At `Δt = 1e-2` the iteration does not
  contract, and the step now throws instead of returning.
  K10 of `KNOWN_ISSUES.md` names the new test of the momentum and the energy of one step.
- **The guess of `Picard_iterate_Landau_nls!` takes a view as `v_prev` at `ti < 4`, and a `Δt`
  and a `t` of different float types on both sides of `ti ≥ 4` (K86).** `_landau_startup_guess!`
  gives the `ODEProblem` of its midpoint extrapolation a copy of `v_prev`, because the
  `StateVariable` of `GeometricBase` takes no view (JuliaGNI/GeometricBase.jl#41); before, a view
  such as `view(v, :, :, k)` threw a `MethodError`. The midpoint guess of `ti < 4` and the Hermite
  guess of `ti ≥ 4` promote `t` and `Δt` to one type; before, a `Float64` `Δt` beside a `Float32`
  `t` threw a `MethodError` in either. Each step gives the particles of the same step from a
  `Matrix`, or from a `t` of the type of `Δt`.
- **The particle histogram of `plot_distribution` drops a particle whose weight is `NaN` or
  `Inf`**, as it drops one whose position is not finite. Before, such a weight became the value
  of its whole cell, and the finite weights beside it in that cell were lost.
- **`plot_distribution` refuses a reversed, empty or infinite domain and a cell count below one
  with an `ArgumentError` (K57, K92).** Before, a reversed domain gave a histogram of negative
  density, a cell count of zero threw a `BoundsError`, and an infinite or `NaN` domain end threw
  Base's `ArgumentError` of `range` or an `InexactError` from the cell index.
- **`run!(::GeometricIntegrator, h5file)` steps over the solution's own time grid (K93).** It sized
  its datasets by `ntime(equation) + 1` and indexed the range `t₀:Δt:t₁` up to that count. The range
  is one point shorter than that wherever `ntime` counts a partial last step: on GeometricEquations
  0.21.5 to 0.21.7 on any span that is not a whole number of steps in floating point, and from
  0.21.8 on a span whose last step ends a few ulps past `t₁`. A run to `0.05` with the step `8e-4`
  threw a `BoundsError` before its last step on 0.21.5 to 0.21.7; on every version up to 0.21.9, so
  did a run to `prevfloat(prevfloat(62 * 8e-4))`, where `ntime` is 62 and the range has 62 points
  and ends at `0.0488`. The datasets now hold one slice per time of the solution that
  `GeometricIntegrators.integrate` returns, and the loop takes the steps that it takes, as
  `run!(::SplittingMethod, h5file)` does (K127). A partial last step counts as a step only where
  it ends within `8 * eps(T) * max(abs(t₀), abs(t₁))` past `t₁`; otherwise the grid ends at the last
  whole step at or below `t₁`: for `t₁ = 0.05` and `Δt = 8e-4` the last time written is `0.0496`
  (62 steps), as for `GeometricIntegrators.integrate`. A span that is a whole number of steps gives
  the same file as before.
- **`initialize!(ParticleDistribution(1, 1, n), Bump())` draws the bump (K68).** Its `draw!`
  bound `ParticleDistribution{1, 1}`, whose first parameter is the element type, so no
  distribution matched and the call threw a `MethodError`. A new testset checks the weights
  `1/n` and that every velocity lies in `[-b, b]`.
- **`size(rt, i)` and `axes(rt, i)` of a `ReducedCollisionTensor` give `1` and `Base.OneTo(1)`
  for `i > 3` (K30)**, from the `AbstractArray` fallbacks. The methods of the type indexed past
  its three dimensions and threw a `BoundsError`.
- **`run!(::SplittingMethod, h5file)` and `run!(::GeometricIntegrator, h5file)` write one state
  per time of the solution that `GeometricIntegrators.integrate` returns, on every
  GeometricSolutions release (K127).** Both stepped over the range `t₀:Δt:t₁`, which is the time
  grid of a solution up to GeometricSolutions 0.7.0. From 0.7.1 the grid has `ntime(equation) + 1`
  times, so on a span whose last step ends a few ulps past `t₁` a run took one step fewer than
  `integrate` and wrote one state fewer, with no error: for the span
  `(0.0, prevfloat(prevfloat(62 * 8e-4)))` and the step `8e-4`, 62 states where `integrate` gives
  63, and the model kept the state of the 61st step. Both methods now take their times from
  `GeometricIntegrators.TimeSeries(t₀, t₁, Δt)`, the constructor of the solution's grid, so the
  last state is at `t₀ + ntime(equation) * Δt` from GeometricSolutions 0.7.1 and at
  `last(t₀:Δt:t₁)` up to 0.7.0. A span that is a whole number of steps gives the same file as
  before. No released version of the package reaches the defect: every 0.4.x requires
  ReducedComplexityModeling 0.5, which bounds GeometricSolutions to 0.6, and GeometricSolutions 0.7
  resolves only through the ReducedComplexityModeling 0.6 that this release requires, so the fix
  keeps that bump from shortening the run. `test/methods/splitting.jl` and
  `test/methods/geometric_integrator.jl` compare the file with the solution of `integrate` and
  check the length of the grid of the GeometricSolutions release that resolves.

### Breaking Changes

- **`LB_rhs`, `CLB_rhs` and `RCLB_rhs` are deleted.** Nothing in the package called these
  plotting copies of the right-hand sides. 0.3.0 unexported `LB_rhs` and `CLB_rhs` and pointed
  their callers to `VlasovMethods.LB_rhs` and `VlasovMethods.CLB_rhs`; such a call now throws an
  `UndefVarError`. The models' right-hand sides are `LB_rhs_GI!`, `CLB_rhs_GI!` and
  `RCLB_rhs_GI!`. K24 stays, narrowed to `LB_rhs!`, which the tests use as an oracle.
- **`MetriplecticLenardBernstein` runs the Dougherty form by default.** Its right-hand side is
  `eq:semidiscrete_equations_of_motion` of the metriplectic Lenard-Bernstein manuscript, which
  the manuscript derives from its bracket `eq:lb_bracket_discrete`. Before, the model ran that
  equation times `n/(ε − u²)`. The factor is one scalar on every term, so the ratio of friction to
  diffusion is unchanged; it changes the rate of relaxation, and the two forms share their
  equilibria. A model built without the new keyword `bracket` therefore gives other velocities and
  another solve; `bracket = JeyakumarBracket()` gives the former right-hand side bit for bit.
- **The right-hand side of `MetriplecticLenardBernstein` throws a `DomainError` where the
  velocities have no spread that the precision resolves**: where `Σ w (v − u)² / n ≤ eps(T) ε`,
  as for one particle or all particles at one velocity, or where the computed `ε − u²` is not
  positive. Before, it divided by `ε − u²` there, which is zero or a rounding residue of either
  sign. A `NaN` velocity is not refused and propagates, as before.
- **`Picard_iterate_Landau_nls!(landau, Δt, ti, t, v_prev, v_prev_2, rhs_prev; abstol,
  max_iters = 100)` replaces the twelve positional arguments (K5).** `tol`, `ftol`, `β`, `m` and
  `chunksize` were never read and are gone; `abstol` has no default. The step returns
  `(iterations, residual)`, the number of vector-field evaluations and the last max-norm
  residual, in place of the histories `(v, v̇)` of six iterates. It throws an `ArgumentError`
  for an `abstol` that is not finite and positive or a `max_iters` below 1, and an
  `ErrorException` when no iterate meets `abstol` within `max_iters` evaluations; then neither
  the particles nor `rhs_prev` are written. The `@debug` residual is the max-norm, where it was
  the 2-norm.
- **`Landau` has a new second type parameter `G`, the type of the kernel exponent `γ`.** The type
  is `Landau{D, G, XD, VD, DT, ET, CT}`, so `XD`, `VD` and the parameters after them move one place
  to the right; code that writes `Landau{…}` with positional parameters changes with it.
- **The package needs ReducedComplexityModeling 0.6 and ReducedBasisMethods 0.5, and its
  extensions need AbstractNeuralNetworks 0.10, GeometricOptimizers 0.10 and
  GeometricMachineLearning 0.10.** `[compat]` reads `ReducedComplexityModeling = "0.6"`,
  `ReducedBasisMethods = "0.5"`, `AbstractNeuralNetworks = "0.10"`, `GeometricOptimizers = "0.10"`
  and `GeometricMachineLearning = "0.10"`, where it read `"0.5"`, `"0.4"`, `"0.9.3"`, `"0.9.2"`
  and `"0.9"`. The `ProgressMeter` floor rises from `"1.3.3"` to `"1.5"`, the floor that
  GeometricMachineLearning 0.10 sets. These releases are on KernelAbstractions 0.10, so an
  environment that holds KernelAbstractions 0.9, or one of the five packages on its former line,
  does not resolve this release. ReducedComplexityModeling depends on AbstractNeuralNetworks, and
  its 0.5 line requires AbstractNeuralNetworks 0.9, so the move applies to every caller and not
  only to the callers of the extensions: the `ParameterSpace` that `ReducedBasis` takes and the
  generics `h5save` and `h5load` come from ReducedComplexityModeling 0.6. The calls of the package
  and of the extensions `MultiModalAutoEncoderExt` and `VlasovMethodsHNNExt` do not change, and no
  code in `src/` or `ext/` changes for these releases. A caller's own code meets their changes:
  the name `GPU` is no longer exported by AbstractNeuralNetworks and GeometricMachineLearning,
  `CPU()` is the PoCL backend of KernelAbstractions 0.10 and takes no keyword, and the internal
  `WeightTiedAutoencoderLayer` of GeometricMachineLearning is `LeftInverseAutoencoderLayer`.

### New Features

- **`GeometricIntegrator(model::LenardBernstein, tspan, tstep, method = RK438())` takes the time
  integrator as its fourth argument**, in the position the grid constructor of `VlasovPoisson`
  takes it, and has a docstring. The default is the former fixed `RK438()`, so a call without it
  gives the same run. `scripts/pd_lb_fig11.jl` passes `ImplicitMidpoint()` and `scripts/gate.jl`
  evaluates the right-hand side through the constructor's problem, in place of their copies of
  its parameters and of `LB_rhs_GI!`.
- **`GeometricIntegrator` of `ConservativeLenardBernstein` and of
  `RescaledConservativeLenardBernstein` takes the time integrator as its fourth argument**, as
  that of `LenardBernstein` does, so a caller can choose a method other than the implicit
  midpoint rule. The default is `ImplicitMidpoint()`, the former fixed method, so a call without
  it gives the same run (K97).
- **`LenardBernsteinBracket`, `DoughertyBracket` and `JeyakumarBracket`** select the metric
  bracket of `MetriplecticLenardBernstein` through its keyword `bracket`. `DoughertyBracket()`, the
  default, is the manuscript's form; `JeyakumarBracket()` is that form times `n/(ε − u²)`. Both
  brackets conserve momentum `Σ w v` and energy `Σ w v²` for any entropy gradient and any
  weights, and both are symmetric. They are negative semi-definite when every weight is positive,
  since a negative weight makes the bracket matrix indefinite. Their docstrings give the equations
  of motion. The tests that read the reference files of the model in `test/data/` build it with
  `JeyakumarBracket()`, and the files are unchanged.
- **`Landau` takes the exponent of its kernel as the keyword `γ`.** `Landau(dist, ent; γ = -3, ν =
  1.0)` holds `γ` in the kernel `U(u) = |u|^{γ+2} (I − u uᵀ/|u|²)`, which `kernel` and so
  `compute_L!` use. The default `γ = -3` is the Coulomb kernel and gives the former kernel bit for
  bit, so `test/data/collision_landau_reference.txt` is unchanged; `γ = 0` is Maxwell molecules,
  `|u|² I − u uᵀ`. A `γ` that is not finite or is at most `-6` throws an `ArgumentError`: in two
  dimensions, for splines of degree at least 2, the integrand of `𝕃` behaves as `|u|^{γ+4}` near `u
  = 0`, integrable exactly for `γ > -6`. `kernel` returns the zero matrix at `u = 0` for every `γ`.
  For `γ ≠ -3` the kernel is evaluated as `|u|^{γ+2}` times the projector onto the complement of `û
  = u / hypot(u)`, without forming `|u|²` or `|u|⁻³`, so it stays finite at radii near the ends of
  the range of the element type, which the new tests check for `γ = -1.5` and `0`. The default `γ =
  -3` keeps its former Coulomb evaluation, and its range is unchanged. The new tests check the
  kernel for `γ` = −5.5, −3, −1.5, 0 and 1, and that `𝕃` is symmetric, positive semi-definite and
  annihilates constants for `γ` = −5.5, −3 and 0; the allocation and inference tests run for `γ =
  -3` and `γ = 0`.
- **`PairwiseLandau`** is the particle-pair Landau scheme of the Landau manuscript's main text,
  `v̇ = ν 𝔾(v) ∇S_h(v)` (`eq:landau_sd_gradient_form`, `eq:G_semi-disc`, `eq:eom_line3`).
  `PairwiseLandau(dist, ent; ν = 1.0, γ = -3)` holds a `Landau` of the same arguments and takes
  its projection, `∇S_h`, `kernel` and buffers; its `collisional_vectorfield!` and the product
  with `𝔾` cost `O(N²)` kernel evaluations and allocate nothing. Two particles of equal velocities
  throw a `DomainError`, as do, for `γ < -2`, two velocities closer than a threshold of the
  element type at which the kernel stops being finite and not zero (`2.0e-13` in `Float32` for
  `γ = -3`), a particle weight that is not positive and finite an `ArgumentError` that names the
  particle, in the constructor and at each call of the product with `𝔾`, the vector field and
  `discrete_gradient_step!`, which read the weights of the distribution at the call (K90), and an
  array whose size is not `2 × N`, with `N` the number of particles of the
  model, a `DimensionMismatch` that names the argument. The tests compare the vector field with
  `eq:eom_line3` written out,
  check that it conserves momentum and energy and decreases `S_h` for `γ = -3` and `γ = 0`, and
  that the kernel of `𝔾` has the dimension 3. K4 of `KNOWN_ISSUES.md` now names it as the
  main-text method and `Landau` as the appendix method.
- **`discrete_gradient_step!`** takes one step of `PairwiseLandau` by `eq:disc_grad_update_rule`,
  with `𝔾` at the midpoint (`eq:midpoint_G`), by a fixed-point iteration to the max-norm residual
  `abstol`, and returns `(iterations, residual)` as `Picard_iterate_Landau_nls!` does. It refuses
  a `Δt` that is not finite and positive in the element type of the velocities, so a `Float64`
  `Δt` that is zero or `Inf` in `Float32` throws an `ArgumentError` (K89). The step conserves
  momentum to rounding and energy within `(Δt/2) · abstol · Σ w ‖f‖₁` plus rounding, and `S_h`
  decreases at each of 20 steps of the new test, beside controls with `𝔾(vⁿ)`, with the
  midpoint gradient, and with the last iterate accepted, which break them. K10 of
  `KNOWN_ISSUES.md` names that test and stays for the appendix model `Landau`.
- **`GonzalezGradient`** is the discrete gradient of the step, the manuscript's
  (`eq:disc_grad_props`), and the default of its keyword `gradient`. It satisfies
  `S_h(v1) − S_h(v0) = (v1 − v0) · ∇̄S` to rounding and returns `∇S_h(v0)` at `v1 = v0`.
- **`AVFGradient`** is the second discrete gradient of the step, the averaged-vector-field rule:
  the mean of `∇S_h` along the segment from `vⁿ` to `vⁿ⁺¹`, taken by an `nq`-point Gauß–Legendre
  rule on `[0, 1]`, `∇̄S = Σᵢ ωᵢ ∇S_h(vⁿ + τᵢ (vⁿ⁺¹ − vⁿ))`. `AVFGradient(nq = 5)` holds the
  nodes and weights, computed in `Float64` in the constructor by Newton's method on the Legendre
  polynomial; a weight or a node is converted to the element type of the velocities at each use,
  so the rule runs in `Float32` as in `Float64`. A call takes `nq` evaluations of `∇S_h` and no
  `S_h`, except at `v1 = v0`, where it takes one and returns `∇S_h(v0)` bit for bit, as
  `GonzalezGradient` does; so the first evaluation of each step takes one `∇S_h`, not `nq`. A call
  allocates nothing after a warm call, and an `nq` below 1 throws an `ArgumentError`. Its
  identity holds to the quadrature error and not to rounding, because `S_h` is not a polynomial,
  where the `GonzalezGradient`'s holds to rounding; `nq = 1` is the midpoint gradient. A step
  projects the accepted state before the particles take it, so a state outside the domain of the
  spline basis throws the projection's `DomainError` with either rule: the rule's nodes lie
  strictly inside the segment, and the state they accept can be outside the domain where none of
  them is.
  At the state relaxed by 250 steps, and at 15 copies of it moved by up to 2 ulps, the
  evaluations 11 to 40 of the iteration have a largest increment `‖vₖ₊₁ − vₖ‖∞`, divided by the
  step displacement `‖vₖ₊₁ − vⁿ‖∞ ≈ 6.65e-4`, of at most `6.7e-13` with `AVFGradient(5)`: one
  rounding unit of the largest velocity, `eps(3.70) = 4.4e-16`, over the displacement. With
  `GonzalezGradient` the same figure lies between `1.50e-11` and `4.71e-11`.
- **`AnisotropicBiMaxwellian`** is the centred bi-Maxwellian of two temperatures, one of the three
  2D reference cases of the Landau collision methods. `AnisotropicBiMaxwellian(σ1², σ2²; seed)`
  fills the two velocity components from `Random.MersenneTwister(seed)`, which the type holds as the
  field `seed`, so that the sample is the seed's own and not the global RNG's, and it sets the
  weights to `1/N`, as the other examples in `src/examples/` do. At `10⁵` particles and the seed
  `20261107` its means, variances and covariance deviate from `0`, `0`, `0.5`, `0.3` and `0` by
  `1.37`, `0.04`, `0.44`, `−0.98` and `−0.05` standard errors, and over the four seeds `20261107`,
  `1`, `2` and `3` none by more than `2.18`. A variance that is not positive and finite throws an `ArgumentError`, and a distribution
  of one or three velocity components a `DimensionMismatch`.
- **`DoubleMaxwellian2D`** is the sum of two displaced Maxwellians, the second 2D reference case.
  `DoubleMaxwellian2D(; weights, variances, means, seed)` draws each component from the seed's own
  generator, the first taking the share `round(weights[1] * N)` of the `N` particles, and it sets
  the weights to `1/N`. At `10⁵` particles its mean deviates from the exact `(0.08, 0)` by `2.02`
  and `−0.85` of the standard errors `√(0.42/N)` and `√(0.38/N)` of a sample of fixed component
  counts, and its two variances from the mixture's `0.5736` and `0.38` by `0.44` and `−0.08` of
  the Gaussian standard error `σ²√(2/N)`. Weights that are negative or sum to other than one throw
  an `ArgumentError`, as do a component count other than two, a variance or mean pair of other than
  two velocity components, a variance that is not positive and finite, and a mean that is not
  finite.
- **`BKWDistribution`** samples the two-dimensional BKW solution of Carrillo, Hu, Wang and Wu
  (2020), Appendix A, at the time `t₀`, the third 2D reference case: mass one and temperature one,
  `f = (2πK)⁻¹ exp(−v²/(2K))[(4K − 2)/(2K) + (1 − K)v²/(2K²)]` at `K(t) = 1 − exp(−2t)/2`, which is
  the paper's `K = 1 − exp(−t/8)/2` at the rate the factor sixteen gives between its kernel
  `(|z|² I − z ⊗ z)/16` and this package's `U = |z|² (I − û ûᵀ)`. At `10⁵` particles and the seed
  `20261107` its two variances deviate from `1` by `−1.38` and `−0.17` standard errors and its
  fourth moment from the profile's `7.1013` by `−0.51` of the sample's own standard error, which
  tells it from a Gaussian's `8`. A time that is not finite, or that is negative, throws an
  `ArgumentError`. The new file `test/examples/reference_cases.jl` holds the three types' tests, in
  the `collisions` group.
- **`plot_collision_distribution`, `plot_drift`, `plot_entropy`, `plot_error`, `plot_convergence`
  and `plot_cost`** draw the figures of the collision runs, each into a `Figure` that a script
  saves without building a figure itself. They are defined in the package extension, so
  `CairoMakie` must be loaded. `plot_collision_distribution(f, g; xdomain, vdomain)` draws the
  initial and the final particle histogram in two panels, each as `plot_distribution` computes it,
  with the Maxwellian that carries `f`'s mass, momentum and energy as a contour on both; like
  `plot_distribution`, it refuses a reversed, empty or infinite domain and a cell count below one
  with an `ArgumentError`, and an `f` or a `g` with no particle with one that names it;
  a particle whose position, velocity or weight is not finite takes no part in the Maxwellian's
  moments.
  `plot_drift(t, (mass, momentum, energy))` draws `|Q − Q(t₁)|/|Q(t₁)|` of each quantity on a
  logarithmic axis, `plot_entropy` draws `S_h` against `t`, `plot_error` an error and its closed
  form on a logarithmic axis, `plot_convergence` the error against the cell width on logarithmic
  axes with the least-squares line `C h^p` and `p` in the axis label, and `plot_cost` the error
  against the wall-clock time of each run. These five share their edges: an empty argument throws
  an `ArgumentError` that names it, and arguments of different lengths a `DimensionMismatch` that
  names the shorter one; a pair with a `NaN` or an `Inf` is dropped; a series of one value is a
  marker; on a logarithmic axis a zero is dropped from a series that has a positive value, such as
  the drift at `t₁`, and a series that is zero throughout, such as the drift of an exactly
  conserved quantity, is drawn one decade below the smallest positive value on the axis, or at
  `floatmin` of the element type where the axis has none, while a negative value, or the single
  value zero, throws an `ArgumentError`. A logarithmic axis whose every value is the same `c`
  spans a decade on each side of `c`: Makie's own limits span the decades between `c²` and one,
  and `c²` is zero for `floatmin` of `Float64`, so the figure would not save. A relative drift
  whose initial value is zero or not finite is not defined and throws an `ArgumentError`; the
  drift of a series of one value is the single value zero, which is refused; `plot_convergence`
  throws one with fewer than two positive finite pairs to fit or with one width only, and
  `plot_cost` one where no run has a place on both axes.
- **`plot_groups`, `plot_damping` and `plot_phase_space`** draw the figures of the drivers
  outside the collision manuscripts, each into a `Figure` that a script saves; like the other
  plotting functions they are defined in the package extension, so `CairoMakie` must be loaded.
  `plot_groups(t, ["HFM" => series, …])` draws every line of a group in the group's colour at half
  opacity, with one legend entry per group. `plot_damping(runs, reference)` draws `log|E₁|` of each
  run with its fitted peaks as markers and a dashed reference line, on a figure of 1200 × 500
  pixels. `plot_phase_space(z, slices; xdomain, titles)` draws the particles of a `(2, npart,
  ntime)` trajectory at each slice in a row of panels of 1500 × 400 pixels, each particle coloured
  by the sign of its first velocity, with the `v` axis limited by the largest finite speed of all
  the slices it draws, rounded up to an integer. A position is wrapped periodically onto `xdomain`,
  and one that wraps exactly to `last(xdomain)` is drawn at `first(xdomain)`, as `plot_particles`
  draws it, because the two ends of a periodic domain are one point. Each throws an `ArgumentError`
  for an empty argument, and `plot_phase_space` also for a `z` of other than two rows, for a slice
  outside it, and when no drawn slice holds a finite nonzero velocity, which leaves the `v` axis no
  extent. `plot_groups` and `plot_damping` throw a `DimensionMismatch` for series of different
  lengths and for fewer colours than they draw, and `plot_phase_space` one for a title count other
  than its slice count. `plot_series` takes `yscale`, `identity` by default or `log10`, the scale
  of its `y` axis. With `yscale = log10`, `plot_series` and `plot_groups` throw an `ArgumentError`
  at the call for a negative value, which Makie would otherwise refuse only when the figure is
  saved; a zero is accepted, and drawn as a `NaN`, where its line breaks, because Makie leaves a
  line that holds a zero out of the axis limits. `plot_series`, `plot_groups` and `plot_damping`
  label a legend entry with the `string` of its label or group name, as `plot_drift` does, so a
  `Symbol` such as `:HFM` names its entry; Makie's legend fails on a `Symbol` label. `plot_groups`
  takes its groups as a vector of pairs or as a `Dict`, whose iteration order sets the colours.
- **`plot_velocity_projections(v, v̇, panels; vdomain)`** draws the figure of
  `scripts/lenard_bernstein.jl` (K99): the right-hand side `v̇` against `v` at the initial
  condition, then per panel the particles' histogram on 80 bins of `vdomain`, normalised as a
  density, with the spline projection and its derivative on 201 points, in a row of panels of
  1600 × 450 pixels. Each panel is a named tuple of `v`, `f`, `df` and `title`. It throws an
  `ArgumentError` for an empty `v`, `v̇` or panel, for no panel, and for an empty or reversed
  `vdomain`, and a `DimensionMismatch` for a `v̇` of another length than `v`.
- **`LowRankDistribution`** holds a 1D1V distribution function in the factored form `f ≈ X S Vᵀ`,
  the state of the dynamical low-rank methods: the factor space, the factors `X`, `S` and `V`, and
  the number `nfixed` of leading columns of `V` that span fixed velocity modes. It is a mutable
  `DistributionFunction`, so a step can replace the factors by factors of another rank.
  The factors are `Matrix{DT}` values, with `DT` the element type of the space, so a step can
  assign the `Matrix` results of a QR, a substep or a truncation; an assignment of another matrix
  type, such as a view or a `Diagonal`, converts it. `LowRankDistribution(space, X, S, V; nfixed)`
  takes factors on any factor space, stores a `Matrix{DT}` factor without a copy, converts any
  other `AbstractMatrix{DT}` to a new `Matrix{DT}`, and checks the sizes, the rank and `nfixed`.
  So `lowrank_step!` of every low-rank integrator takes a state built from views or a `Diagonal`
  `S`, and steps it as the state built from the same factors as `Matrix` values; this closes
  K118.
  `LowRankDistribution(dist::GridDistribution, r; fixed)` factorises the node values of a grid
  distribution at the rank `r` by a weighted truncated SVD:
  the modes of `fixed`, such as `[1 v v²]`, are the first columns of `V`, so the density, the
  momentum and the energy of `velocity_moments` are kept; the next columns are the leading right
  singular vectors of the part of `f` outside them; a basis below the rank is completed by a
  Householder QR, without random numbers. It throws an `ArgumentError` for a rank outside
  `1:min(nx, nv)`, for more fixed modes than the rank, for linearly dependent fixed modes and for
  a non-finite entry. `GridDistribution(d)` forms `X S Vᵀ` on the grid, for tests and diagnostics;
  `velocity_moments(d)` takes the three moments from the factors, and `evaluate(d, x, v)` the
  bilinear interpolant of the grid distribution from two rows of `X` and of `V`, both without the
  `nx × nv` array.
- **`GridFactorSpace`** is the factor space of the grid of a `GridDistribution`, with the
  weighted inner products `inner_x` and `inner_v` of the rectangle rules of the grid and the
  orthonormalisations `orthonormalize_x` and `orthonormalize_v` in them, by Householder QR. These
  four functions and the supertype `AbstractFactorSpace`, which a factor space implements, are
  documented but not exported, and are reached as `VlasovMethods.inner_x` and so on.
- **`LowRankFields1D1V`** is the workspace of the K-, L- and S-fields of 1D1V Vlasov–Poisson on
  the Arakawa grid, the fields through which a dynamical low-rank step evolves its factors.
  `_kfield!(K̇, K, V, w)`, `_lfield!(L̇, X, L, w)` and `_sfield!(Ṡ, X, S, V, w)` write
  `K̇ = F(K Vᵀ) hv V`, `L̇ = F(X Lᵀ)ᵀ hx X` and `Ṡ = hx hv Xᵀ F(X S Vᵀ) V`, with `F` the
  right-hand side of `_grid_1d1v_rhs!`, and `_potential!` writes the potential of `f = K Vᵀ` or
  `f = X S Vᵀ`. They work on the factors and never form the `nx × nv` array: the Hamiltonian has
  rank 2, so each term of Arakawa's stencil projects through `r × r` matrices of shifted columns.
  Each field also takes a frozen potential `ϕ` as its last argument. The workspace is built from
  an `Arakawa` bracket with the velocity nodes, a `GridFactorSpace`, or a `LowRankDistribution` on
  one, each with the Green's matrix. The five names are documented but not exported.
- **`BoundedVelocityClosure`** is a bounded closure of the velocity grid of the grid 1D1V
  Vlasov–Poisson model, with zero inflow. The unknowns are the nodes `j = 2 … nv-1`; `f` and the
  Hamiltonian are read as zero on and beyond the end nodes, and the field is
  `ḟ = χ ∘ [Ph, χ ∘ f]` with `Ph = χ ∘ (ϕ ⊗ 1 + 1 ⊗ v²/2)` and the density summed over the
  unknowns, zero at the end nodes. The discrete energy is kept by the field, because Arakawa's
  form is totally antisymmetric on grid functions that vanish at the end nodes, so the implicit
  midpoint rule keeps it to the Newton solve. The mass is not kept: its rate is the flux through
  the end nodes. `GeometricIntegrator(model, tspan, tstep[, method]; closure)` of the grid model
  takes the closure as a keyword: with `BoundedVelocityClosure()` the vector field is the new
  `_grid_1d1v_bounded_rhs!`, which reads no stored value of `f` in the end columns and allocates
  nothing, and the initial state has zero end columns, without a change to `model.distribution`.
  `LowRankFields1D1V(…; closure)` takes the same keyword on its three constructors, and on a
  bounded workspace `_kfield!`, `_lfield!`, `_sfield!` and `_potential!` give the fields and the
  potential of the bounded field, without the `nx × nv` array. The runs of
  `test/verification/bounded_closure.jl`, in the `verification` group, check the energy, the
  mass balance against the boundary flux, and the agreement with the periodic run where `f`
  vanishes, to round-off, on the two outermost nodes at each end, `j ∈ {1, 2, nv-1, nv}`; with `f`
  zero on the end nodes alone the two closures give different fields. The abstract type
  `VelocityClosure` is documented but not exported; the `closure` keyword of the grid model and of
  the three `LowRankFields1D1V` constructors takes `PeriodicVelocityClosure()` or
  `BoundedVelocityClosure()`, and throws a `TypeError` for any other value, a further subtype of
  `VelocityClosure` included.
- **`PeriodicVelocityClosure`** is the periodic closure of the velocity grid, which the grid model
  and the low-rank fields have used so far. It is the default of the `closure` keyword, so a call
  without the keyword builds the same problem and the same fields as before.
- **`BUG`** is the fixed-rank basis-update & Galerkin integrator of Ceruti & Lubich 2022
  (doi 10.1007/s10543-021-00873-0), a reference method of dynamical low rank: the K- and
  L-steps from the old bases, the new bases from their results, and the S-step on the new bases.
- **`AugmentedBUG`** is the augmented basis-update & Galerkin integrator of Ceruti, Kusch & Lubich
  2022 (doi 10.1007/s10543-021-00907-7): the S-step runs on the bases of `[K(τ) X₀]` and
  `[L(τ) V₀]`, and the SVD of its result truncates the step. `AugmentedBUG()` truncates to the
  rank of the step's input, `AugmentedBUG(tol; rmin = 1, rmax)` to the least rank whose discarded
  singular values have a norm of at most `tol`, clamped to `rmin:rmax`. The truncated `S` is the
  diagonal of the leading singular values. The constructor throws an `ArgumentError` unless `tol`
  is a finite real `≥ 0` and `rmin` and `rmax` are integers with `1 ≤ rmin ≤ rmax`, and a step
  throws one for a state whose rank lies outside `rmin:rmax`.
- **`MidpointBUG`** is the midpoint basis-update & Galerkin integrator, "Midpoint BUG (4r)" of
  Ceruti, Einkemmer, Kusch & Lubich 2024 (doi 10.1007/s10543-024-01032-x), truncated to the rank
  of its input: an augmented step of `τ/2` without truncation, bases augmented by the field at its
  result, a Galerkin step of `τ` on them, and the truncation.
- **`lowrank_step!`** takes one step `lowrank_step!(Y, method, field, t, τ)` of `BUG`,
  `AugmentedBUG` or `MidpointBUG` in place on a `LowRankDistribution` on a `GridFactorSpace`, with
  the workspace `LowRankFields1D1V` of the fields, and returns `Y`. Each substep is one step of the
  classical RK4 tableau, and no field or step forms the `nx × nv` array. The step converts `τ` to
  the element type `T` of `Y` and throws an `ArgumentError` before any write for a `τ` that is not
  finite in `T`, with one message for the BUG methods and `ProjectorSplitting`,
  `the step τ is not finite in the element type T of the state; got τ = <τ>`, in which `τ` is
  printed as it was given: the finite `τ = 1e300` on a `Float32` state reads `got τ = 1.0e300`
  (K111, K116). The step counts the fixed modes in the rank and sets `nfixed = 0`. A step whose
  S-step or Galerkin step leaves a non-finite value does not throw, and `all(isfinite, Y.S)` is
  the status that a caller tests. `BUG()` keeps its factors of rank `r`, non-finite as they come.
  `AugmentedBUG` and `MidpointBUG` skip the truncation and install the first `r` columns of the
  augmented bases and an `r × r` core of `NaN`, with `r` the rank of the input, so the state stays
  a valid `LowRankDistribution` also on a grid with `nx ≠ nv` (K120).
- **`LowRankIntegrator`** holds a run of a method with a `lowrank_step!` that keeps the rank, or
  of `AugmentedBUG(tol; rmin, rmax)`, whose rank stays within `rmax`, from a
  `LowRankDistribution` over a span with a step, and `run!(int, h5file)` writes the times, the
  ranks and the factors `X`, `S` and `V` of every state into an HDF5 file, zero beyond each rank.
  The constructor throws an `ArgumentError` for a step that is not finite and positive, for a
  span that is not finite or has `t₁ < t₀`, for a span of `typemax(Int)` steps or more, such as
  `(0.0, 1e300)` with the step `1e-300` (K125), and for a span whose grid `t₀:tstep:t₁` does not
  increase strictly in the element type of `Y`, in which every step reads its time: on a
  `Float32` state, the span `(16777216.0, 16777218.0)` with the step `1.0` repeats its first time
  (K121).
  The datasets `X`, `S` and `V` have the initial rank `R` as their width, or
  `min(rmax, nx, nv)` for `AugmentedBUG(tol; rmin, rmax)`. A step that grows the rank beyond the
  `R` stored columns stops the run: `run!` sets the file attribute `status` to
  `"failed at step <s>: rank <r> beyond the <R> stored columns"`, closes the file and throws an
  `ArgumentError`.
  A step that leaves a non-finite `S` stops the run without an error and sets the file attribute
  `status` to `"failed at step <s>"`; a complete run sets `"ok"`. A step that throws sets
  `status` to `"failed at step <s>: <E>"`, with `E` the name of the exception type, and the
  exception propagates from `run!` (K123). `run!` throws an `ArgumentError` before it opens the
  file when the step is zero or not finite in the element type of `Y`, as a `Float64` step
  `1e-50` is on a `Float32` state, because the run would not advance in time, and this holds for
  every method (K123). It throws the same error, before it opens the file, for an element type of
  the times or of `Y` that HDF5 does not store, such as `Int128`, `Float16` or `BigFloat`, so an
  existing file keeps its bytes (K122).
- **`ProjectorSplitting`** is the projector-splitting integrator of dynamical low rank (Lubich and
  Oseledets 2014), a reference method. `ProjectorSplitting(:lie)` is the first-order K–S–L
  composition with the backward S-substep; `ProjectorSplitting(:strang)` is the second-order
  composition of Einkemmer and Lubich 2018 (Algorithm 1), whose L-substeps run at a frozen
  potential, with the midpoint potential predicted by a half step. Any other composition throws
  an `ArgumentError`. Each substep is one RK4 step, and `K` and `L` are orthonormalised by a QR in
  the weighted products of the factor space.
- **`lowrank_step!`**`(Y, method, field, t, τ)` advances a `LowRankDistribution` by one step of a
  `ProjectorSplitting` in place, with the fields `LowRankFields1D1V` of the grid, or any field with
  methods of the internal K-, S- and L-right-hand sides, as `field`. It forms no `nx × nv` array
  and sets `nfixed = 0`. `τ` is a signed step, converted to the element type of the state; a step
  that is not finite there throws the `ArgumentError` of the BUG methods before it writes the
  state (K111, K116). At full rank the Lie step agrees with the full-order RK4 step, and the
  Strang step with the full-order step of the same frozen-potential composition, to `1e-10`
  relative over 20 steps in `Float64`; the Lie step
  from `A(t)` is exact for the field `F(Y, t) = Ȧ(t)`, which does not depend on the state, on a
  path `A` of rank at most `r` whose derivative RK4 integrates exactly, where `A(t + τ) V₀` has
  the rank of `A(t + τ)`, `V₀` the velocity factor at `t` (for rank exactly `r`:
  `V(t + τ)ᵀ V₀` nonsingular); for a field that depends on the state, the substeps evaluate it
  off the path, and exactness is not claimed; the fitted orders are within 0.2 of 1 and 2; and at
  rank 16 on 64 × 256 nodes the Landau damping rate is within 2 % and the two-stream growth rate
  within 5 % of the roots of the dispersion relation, which
  `test/verification/projector_splitting_rates.jl` checks.

### Scripts

- **`scripts/landau_turn_level.jl` shows that the late rise of E₁ in the grid Landau run is
  not an instability but the edge of the velocity grid:** every eigenvalue of the linearised
  operator is imaginary to round-off, the exact linear evolution turns where RK4 does, and the
  v-averaging of Arakawa's streaming stretches the perturbation outward in v until it reaches
  ±vmax, so the turn moves later and lower with vmax at fixed hᵥ and as hᵥ falls at fixed vmax,
  comes with either velocity closure, and does not move with nₓ or τ.
- **`scripts/geometric_integrators_scaling.jl` measures the RK4 step of GeometricIntegrators on
  the state of the grid 1D1V Vlasov–Poisson model** against a hand-written RK4 loop with the same
  tableau, at the grids 64 × 128, 256 × 512 and 1024 × 1024 of the Landau problem, with the step
  `0.5 hₓ / 8.6`. The two codes take the same steps from the same state, alternating in samples,
  and their states must agree to `8 · nsteps · eps` relative, or the run stops with no record.
  The verdict is "accepted" when the integrator's time per step is at most 1.2 times the loop's
  at every size and its bytes per step do not increase from one size to the next, and "rejected"
  otherwise. The implicit midpoint rule is measured alone where its dense Newton Jacobian takes at
  most a quarter of the memory. The record goes to `--results-dir` as
  `geometric_integrators_scaling.toml`, with the thread counts, `uptime`, the load average and the
  versions of the nine packages a step runs. `test/integration/geometric_integrators_scaling.jl`,
  in the group `slow`, tests its functions and runs its `scaling_record` at the smallest grid;
  `scripts/Project.toml` lists `TOML`.
- **The eleven figures of the Lenard–Bernstein manuscript have one driver per figure group.**
  `scripts/pd_lb_fig1_2.jl`, `pd_lb_fig3_6.jl`, `pd_lb_fig7_8.jl`, `pd_lb_fig9_10.jl` and
  `pd_lb_fig11.jl` default to the manuscript's parameters, draw each figure with the plotting
  functions of the Makie extension into `--results-dir`, write one HDF5 file per run into
  `--runs-dir` with the attributes `commit`, `command`, `script` and one per option, and print their
  wall-clock time; `command` holds the driver's arguments as `Base.shell_escape` quotes them;
  `--quick` replaces some parameters with smaller ones. `M` is the number of cubic basis
  functions, so the manuscript's "41 elements" are 41 basis functions on 38 cells. A
  projection that is not positive at a particle stops a run with its `DomainError`: the driver
  writes the HDF5 file of that run with the attribute `stopped_at`, the time of the step that
  threw, and the steps reached, writes no figure for that run and exits non-zero. The sweeps of
  figures 1 and 2 leave such a point out of their figure, record the first one as `stopped_at` and
  exit 0. K94 of `KNOWN_ISSUES.md` records these stops. A `--runs-dir` or
  `--results-dir` that cannot be created stops a driver with an `ArgumentError` that names the
  flag and the path given.
  `pd_lb_fig11.jl` is the cumulant experiment of the appendix, so K11 leaves `KNOWN_ISSUES.md`: it
  runs `LenardBernstein`, whose coefficients are fixed at `A₁ = 0` and `A₂ = 1`, with the implicit
  midpoint rule of the manuscript in place of the model's own `RK438`, and compares the fourth
  cumulant of the particles with the closed form `κ₄(0) exp(−4 ν t)` at the first three steps,
  exiting non-zero above a relative `5 %`; at the manuscript's parameters the three relative errors
  are `8.4e-4`, `1.5e-3` and `1.8e-3`. The drivers that draw velocities from the global random
  number generator take `--seed 1`, because with the seed `1234` the implicit midpoint step of
  figure 11 sends a particle out of the velocity domain (K94). The drivers take their steps
  themselves, `final_time / tstep` rounded up after rounding the quotient to eight digits.
  `scripts/gate.jl` runs each driver with `--quick` and checks its files, its records and its edges,
  a forced stop of figures 7 and 8 among them. `docs/src/scripts/collisions.md` gives each
  command.
- **`scripts/lenard_bernstein_metriplectic.jl` runs the three tests of the metriplectic
  Lenard–Bernstein manuscript with either bracket.** `--case` takes `shifted-normal`, the default,
  `double-maxwellian` or `uniform`, each with the parameters of the PD-LB figures of the same
  distribution, and `--bracket` takes `dougherty`, the default, or `jeyakumar`; any other value
  stops the driver with an `ArgumentError` that names the flag and the value. Each run writes one
  HDF5 file with `commit`, `command`, `script` and one attribute per option, and the figures
  `initial_final_distribution`, `conservation` and `entropy_log` through
  `plot_collision_distribution` and `plot_drift`; a step that throws stops the run as a single
  PD-LB run stops, and its record carries the rate check's series where the run made one. The
  driver no longer runs the cell-centred lattice on `[−2, 2]` over a list of particle numbers, and
  its Picard solve takes the absolute tolerance `8·eps·‖v⁰‖₂`, a fixed multiple of the round-off of
  the residual's norm, in place of `3e-16·√N`. With the shifted normal it first runs a rate check:
  the bracket's density and mean frozen at those of the initial particles and its temperature at
  `T₀ = 2`, the particles scaled about their mean to `T₀ / 2`, and the fitted relaxation
  rate of the temperature against the closed form `2ν` of the Dougherty form and
  `2ν n₀ / T₀ = ν n₀` of the Jeyakumar form, with the other form's rate as the control. The
  driver exits non-zero where the fit differs from the closed form by more than `--tolerance`,
  `0.05` by default, or from the control by no more than that; only the shifted normal takes
  `--tolerance`. At the manuscript's parameters and the default `--seed 1` the fits differ from
  the closed forms by `7.0e-3` and `8.6e-3` and from the controls by `9.9e-1` and `5.0e-1`. Five
  of the six runs at these parameters stop where the Picard solve of a step does not converge
  (K95), so `docs/src/scripts/collisions.md` lists the stops in place of figures.
  `scripts/gate.jl` runs the six quick runs, the two unknown values, `--tolerance` on the uniform
  case, a stopped run and two runs whose rate check fails, one on its closed form and one on its
  control.
  `scripts/lenard_bernstein_metriplectic_rate_stalls.jl` probes each step on which the rate
  check's fixed-point solve stalls, and prints the step, its residual, the velocity of the particle
  with the largest residual, and the sample's mean and standard deviation (K95). It then runs the
  driver's own `relax_frozen` and exits non-zero where that run's stalled count or largest residual
  differs from the probe's, so a probe that has drifted from the driver cannot pass unnoticed.
- **`scripts/reference_forms.jl` derives the two closed forms of the 2D reference cases and checks
  them against the moment equations.** The header derives the rate of the second moments at the
  Maxwell molecules of `γ = 0` — `d(T₁₁ − T₂₂)/dt = −8 (T₁₁ − T₂₂)` at density one, unit mass and
  `ν = 1`, from the weak form of the Landau operator over the bi-Maxwellian — and the BKW profile
  above with its fourth moment `8K(2 − K)` and the equation of that moment, `dM₄/dt = 32 (1 − K)²`,
  which is what fixes the rate of `K(t)` and not only its value. `--check` integrates the weak form
  by a product Gauss–Hermite rule of the envelope: the rate of `φ = v₁²` and of `φ = v₂²` at the
  four temperature ratios `1.2`, `1.5`, `2` and `3`, and the profile's mass, energy, temperature
  and fourth moment with the equation of the fourth moment at the four times `0.1`, `0.3`, `0.6`
  and `0.9`. Every comparison agrees to `1e-10` relative, measured between `1.6e-15` and `5.6e-14`,
  and the control, the rate's constant `4` in place of `8`, misses by a relative `1.0`. The
  profile's sample of `10⁵` particles at `t₀ = 0.2` lies within `1.38` standard errors of its
  moments. The conservation of mass by the weak form is an identity of the test function — `φ = 1`
  has no gradient — and the conservation of energy an identity of the kernel, `U(u) u = 0`, so
  neither is among the checks: the file states both and checks only what can fail. A run without
  `--check` prints the same table and writes it, with the command line, into `--results-dir`.
- **`scripts/landau_cases.jl` runs the three 2D reference cases of the Landau operator under
  either method, and `scripts/landau_compare.jl` sets the two methods side by side.**
  `landau_cases.jl` takes `--method pairwise` (`PairwiseLandau` with its discrete gradient step)
  or `--method spline` (`Landau`, the appendix method, with its implicit midpoint step); the flag
  has no default. `--case` takes `bimaxwellian`, the default, `double-maxwellian` or `bkw`, drawn
  by `AnisotropicBiMaxwellian`, `DoubleMaxwellian2D` and `BKWDistribution`, and `--gamma` the
  exponent of the kernel, `−3` by default. A method or a case that is none of these stops the
  script with an `ArgumentError` that names the flag and the value, and a missing method with one
  that names the flag, before any directory is created. Each run writes one HDF5 file with
  `commit`, `command`, `script` and one attribute per option, and the figures `conservation` and
  `entropy` through `plot_drift` and `plot_entropy`; a step that throws stops the run as a PD-LB
  run stops. `--rate-check` checks the pairwise method at `γ = 0` on a weighted lattice of `60²`
  particles with `16 × 16` quadratic cells: the instantaneous `λ = −(d gap/dt) / gap` of
  `gap = T₁₁ − T₂₂` at `t = 0` against the closed rate `8` that `rate_checks` of
  `reference_forms.jl` gives, within `2 %`, with the constant `4` as the control. It measures
  `8.009493`, `1.2e-3` from `8`. The check refuses `γ ≠ 0`, where no closed rate exists, and
  `--method spline`, whose vector field has the opposite sign of the appendix's: on the same
  particles its `(d gap/dt) / gap` is `+8.0055`, where the pairwise method's is `−8.0095` (K96 of
  `KNOWN_ISSUES.md`). `landau_compare.jl` measures both methods at `γ = 0` over lattices of `N`
  particles and splines of `M` basis functions: the instantaneous `(d gap/dt) / gap` with its
  sign, its relative error against the closed form `−8`, the wall-clock time of one evaluation of
  the vector field, the appendix's rank condition `dN ≥ M − 1` on every row and whether every
  support holds a particle, in a Markdown table and one figure per method through `plot_cost`.
  `scripts/gate.jl` runs the quick runs of both scripts, the rate check, a stopped run and a rate
  check that fails, and checks the refused rate checks, the unknown and missing values, the rank
  column of every row and a search for ranking words over the output, the tables, the docs
  section and this entry. `--quick` of `landau_cases.jl` takes 200 particles, 5 steps and 4 cells
  per axis. The gate's time limit for every driver rises from 240 s to 900 s: whole gate runs
  take 230 s to 340 s, and the limit catches a driver that hangs, not a run on a loaded machine.
- **Seven drivers outside the collision manuscripts build no figure themselves.**
  `scripts/analytic_quadratic.jl`, `bump_on_tail_testing.jl`, `bump_on_tail_train_hnn.jl`,
  `landau_damping_1d1v.jl` and `vlasov_poisson.jl` draw each figure with a plotting function,
  `plot_series`, `plot_groups`, `plot_damping`, `plot_phase_space`, `plot_particles` or
  `spectrumplot` of `ReducedBasisMethods`, and save it under the name it had. Their short runs
  write the same files as before, and the same PNG files byte for byte, except
  `vlasov_poisson.png`: its driver drew the positions of its particles with no seed until its
  `--seed` option (K98), and `plot_phase_space` limits the `v` axis by the largest speed of every
  drawn slice, where the driver took that of the first slice only, so a trajectory whose speed
  grows past that of the first slice is now drawn whole. These five, `bump_on_tail_training.jl` and `bump_on_tail_projections.jl` read their options through
  `driver_options` and run `main` only where they are the program, so `vlasov_poisson.jl` now runs
  inside a `main`. `scripts/gate.jl` runs the seven, with small options where a driver takes them,
  and checks that each writes exactly the files of the same run before the change, that no script
  in `scripts/` calls a Makie function that builds a figure, axis,
  legend, colorbar, plot or axis limit, plain or qualified (`lines(`, `hist(`, `Colorbar`, `Axis3`,
  `xlims!`, `CairoMakie.lines!`), found in the parsed source, so that a comment or a string that
  names one does not count, and that each takes its default options without a flag; it also runs
  `test/plotting.jl` with
  `test/integration/makie_extension.jl`, and the docs build.
- **`scripts/lenard_bernstein.jl` builds no figure itself either (K99).** It draws its figure with
  `plot_velocity_projections` and writes the same files as before, the PNG byte for byte. The
  gate's search for Makie calls reads every script in `scripts/`, so a new script that builds a
  figure fails it.
- **`scripts/vlasov_poisson.jl` takes `--seed`, by default `1234` (K98)**, and seeds the global
  generator with it before `NormalDistribution` draws the positions, as
  `test/integration/vlasov_poisson.jl` does, so one command writes the same trajectory and figure.
- **`scripts/electric_field_timing.jl` refuses more than one argument with an `ArgumentError`
  (K75).** It timed the path of the first and dropped the others in silence.
- **`scripts/gate.jl` checks `drift_report` of `scripts/analytic_quadratic.jl` on a synthetic
  energy history (K78)**, which exceeds the bound at the second save after `t = 0`, and on one
  within the bound. A count of the exceedance from `t = 0` fails it; no run of the driver did.
- **Three probes of the dynamical low-rank design**, in the scripts environment with the standard
  library only. `scripts/dlr_energy_tangency.jl` shows on the doubly periodic Arakawa grid that the
  projected field keeps the energy when 1 and v² lie in the velocity basis, and not without them.
  `scripts/dlr_ksl_energy.jl` runs the projector-splitting integrator with implicit-midpoint
  substeps, once with the projected gradient of the energy and once with the plain gradient, and
  reports the drifts of the energy and the L² norm. `scripts/parity_splitting.jl` checks the
  parity grading of the Arakawa bracket and runs the parity Strang splitting, its energy drift and
  its order against a fine RK4 reference. Each returns its numbers as a named tuple.

### Documentation

- **The documentation is a manual.** The home page gives an overview of the models and their time
  integrators and no longer renders the API. Thirteen manual pages, under `docs/src/manual/` and
  in the topical sections "Distribution functions", "Collisionless models", "Collision operators"
  and "Model reduction" of the navigation, describe the package from the bottom up: getting started, the distribution functions, the initial
  conditions, the projections, the methods and their output, Vlasov–Poisson on particles and on a
  grid, external electromagnetic fields, the Lenard–Bernstein and the Landau operators, the grid
  reduced tensors, the reduced-order models, the autoencoder frontends and the plotting functions.
  Most pages run their examples in the build: a Vlasov–Poisson run on particles and the Landau
  damping of the grid model, a gyro-orbit in a uniform field, the conservative and the metriplectic
  Lenard–Bernstein operators and the pairwise Landau method, each with its conservation checked.
  The pages of the papers' experiments form the section "Scripts", `docs/src/scripts/`, with an
  overview of the scripts environment, the options and the gate; their headings name what each
  figure shows, not its number in a manuscript. The docstrings are in the section "Library",
  `docs/src/library/`, on five pages ordered by the sections of the manual; one page
  would be 318 KiB, above the 200 KiB that Documenter allows. `docs/Project.toml` adds
  `GeometricBrackets`, `GeometricIntegrators` and `HDF5`, which the examples load.
- **Every exported name has a docstring.** The 17 that had none are documented:
  `ParticleDistribution`, `initialize!`, the eight one-dimensional initial conditions,
  `LenardBernstein`, `ConservativeLenardBernstein`, `RescaledConservativeLenardBernstein`,
  `Landau`, `SplittingMethod`, both methods of `run!` and `_apply_∫dv!`; `GeometricIntegrator` has
  a docstring for its type beside those of its constructors. The `Landau` docstring states the
  vector field that the code computes, `ν (K_c \ LJ)` for each component, and cites K96 for its
  difference from the appendix.
- **The docs state that no discrete H-theorem holds for the appendix Landau method (K4).** The
  docstring of `Picard_iterate_Landau_nls!` and the page of the Landau operator say that its
  implicit midpoint rule is not a discrete gradient, so the entropy of a step need not decrease,
  and that the discrete H-theorem holds for `discrete_gradient_step!` of `PairwiseLandau`.
- **Comments and docstrings state what the code does (K26, K33, K55, K58, K59, K62).** The
  `LB_rhs!` docstring and comment are in the present tense. The comment of `CollisionTensor`
  gives its size, `(nx·nv) × (nx·nv) × (nx·nv)`. The comment of `ConservativeLenardBernstein`
  gives the measured bound `3e-14` of `scripts/verify_conservation.jl` for the reproduction of
  `1`, `v` and `v²`. The `plot_distribution` docstring says that the grid heatmap's cells are
  centred on the nodes, and that the particle histogram drops a particle with a non-finite `v`,
  which a new testset of `test/integration/makie_extension.jl` checks. `docs/make.jl` passes
  `Remotes.GitHub`, so the manual's navbar links the repository.

- **The docstrings follow the manuscripts' text.** `CollisionEntropy` gives `S_h` as the
  H-functional of `S = ∫ f log f`, which decreases; the `kernel` docstring no longer says that the
  manuscript's Coulomb kernel differs from it; the `CLB_rhs_GI!` docstring no longer says that
  `eq:velocity_ode` of the Lenard-Bernstein manuscript has the opposite sign. K8 of
  `KNOWN_ISSUES.md` says which paths run where `f_s` changes sign and which refuse it.
- **K7 of `KNOWN_ISSUES.md` leaves the file, and the `kernel` docstring loses its warning, because
  the coincident value was never a defect.** In `𝕃` the kernel at a point pair multiplies the two
  gradient differences `∇φ_i(v) − ∇φ_i(v')`, which vanish at `v = v'`, so the coincident term of
  the quadrature sum is `0ᵀ U 0` and any finite value of the kernel at `u = 0` gives the same `𝕃`.
  The expanded assembly of `compute_L!` adds the coincident terms to its kernel sums and subtracts
  them in its coupled term, so they cancel there too; the new testset "the coincident value does
  not matter" evaluates that form with `U = 0` and with `U = 7 I` at the coincident pairs and finds
  the same `𝕃`. The error of `𝕃` from the shared quadrature nodes falls under cell refinement. The
  `compute_L!` docstring names `γ`.
- **The Landau collision operator has a page of its own**, `manual/landau.md`, which describes
  both Landau methods; the docstrings of `kernel`, `compute_K!`, `compute_L!`, the `Landau` method
  of `compute_J!`, `Picard_iterate_Landau_nls!`, `PairwiseLandau`, `entropy_gradient!`,
  `apply_G!`, the discrete gradients and `discrete_gradient_step!` are on the page
  `library/landau.md`. The home page no longer renders them, which keeps its HTML under
  Documenter's size threshold.
- **The figures of the collision manuscripts have a page of their own**, `scripts/collisions.md`,
  with one section per driver of the Lenard–Bernstein manuscript: its command, its parameters, its
  files and how its figures differ from the manuscript's.
- **The plotting functions have a page of their own**, `manual/plotting.md`, which lists
  `plot_distribution`, `plot_particles`, `plot_series`, `plot_groups`, `plot_damping` and
  `plot_phase_space` and the six collision figures; their docstrings are on the page
  `library/plotting.md`. The home page no longer renders them: with them, its HTML was 199.54 KiB of the
  200 KiB that Documenter allows.
- **The dynamical low-rank methods have a section of their own**, "Dynamical low rank", with the
  manual page `manual/lowrank.md`, which describes `LowRankDistribution`, its factorisation and
  `GridFactorSpace`, and the library page `library/lowrank.md` of their docstrings. The page
  says what a BUG step is at full rank: the RK4 step of the full-order model for `AugmentedBUG()`
  and `MidpointBUG()`, and not for `AugmentedBUG(tol; rmin, rmax)`, whose truncation applies at
  full rank too, so its step differs from the RK4 step by up to `tol` (K119).
- **The low-rank pages describe the projector splitting**: a section of `manual/lowrank.md` on
  `ProjectorSplitting` and `lowrank_step!`, with an example of ten Strang steps, and a block of
  their docstrings on `library/lowrank.md`.

### Internal

- **The low-rank steps share their helpers and one docstring of their contract.**
  `src/lowrank/integrator.jl` holds the docstring of the generic `lowrank_step!`, which states the
  contract of every method; the RK4 substep and the τ guard that the BUG methods and
  `ProjectorSplitting` share; and `LowRankIntegrator` and `run!`. The docstring of each method
  holds its algorithm and its fields, and the library page shows the generic docstring in a
  section of its own. `test/verification/projector_splitting_rates.jl` takes its rate fits from
  `test/helpers/rate_fits.jl`.
- **`kernel` is inlined into `compute_L!`, and skips the power `|u|^{γ+2}` at the default
  `γ = -3`.** On the 8 × 8 cubic basis of `test/models/landau.jl` (M = 121, Q = 1600), one
  `compute_L!` takes 44 ms where it took 54 ms on `1897780` (minimum of 20 calls, two cold runs
  per tree, load 12–20).
- **ExplicitImports also checks self-qualified accesses.** `test/quality/explicit_imports.jl` runs
  `check_no_self_qualified_accesses` on the package and on `MultiModalAutoEncoderExt`. The file
  calls single checks, so this one, which `test_explicit_imports` runs by default, was missing.
- **The right-hand sides of `MetriplecticLenardBernstein` have one function.** `bracket_rhs!`
  has one method per bracket and replaces the unexported `rhs!`, which had no caller, and
  `rhs_downstairs_factor!`. `test/models/lenard_bernstein_metriplectic.jl` compares the Dougherty
  form with the manuscript's equation term by term, the Jeyakumar form with the former right-hand
  side, and checks the bracket matrix of each form, beside a control that drops a term of the
  Dougherty form.
- **The tests of `discrete_gradient_step!` and `GonzalezGradient` have a file of their own,
  `test/methods/discrete_gradient.jl`**, which mirrors `src/methods/discrete_gradient.jl`.
  `test/models/landau_pairwise.jl` keeps the tests of `PairwiseLandau`, and both files include
  the fixture `test/helpers/pairwise_landau.jl`.
- **GeometricIntegrators 0.19 is admitted.** `[compat]` reads `GeometricIntegrators =
  "0.18.6, 0.19"`. The one breaking change of 0.19 exchanges the meaning of `SymplecticEulerARK`
  and `SymplecticEulerBRK`, and of the tableaus `SymplecticEulerA` and `SymplecticEulerB` of
  GeometricIntegratorsBase 0.7. VlasovMethods uses neither method, so its results do not change.
  The suite passes on GeometricIntegrators 0.19.0 with GeometricIntegratorsBase 0.7.0, and at the
  `[compat]` floors. A caller who calls a symplectic Euler method directly gets the other method
  on 0.19.
- **Dead code is deleted (K1, K14, K23, K31, K47).** `src/particles/poisson.jl`, which was not
  included and named the undefined `PoissonSolverPBSplines`; the one-argument
  `update_potential!(model)`, which deposited from `model.distribution` and had no caller in
  `src/`; `_stencil_indices_v`, which had no caller; two commented-out lines of
  `src/models/lenard_bernstein.jl`; and the unused locals that `fatou lint` reported in
  `src/gridbased/moments.jl` and `test/distributions/spline_distribution.jl`.
- **The CairoMakie extension imports each name explicitly (K60).**
  `test/quality/explicit_imports.jl` loads CairoMakie and runs `check_no_implicit_imports` and
  `check_no_stale_explicit_imports` on `VlasovMethodsMakieExt`.
- **The tests fall into the groups `core`, `slow` and `collisions`**, as
  `test/ci-groups.toml` lists them. `collisions` takes the ten Landau, Lenard–Bernstein,
  metriplectic and collision-tensor test files out of `core`. `Pkg.test()` runs every group.
  `.github/workflows/CI.yml`, `codecov.yml` and the git hooks in `.githooks/` follow the
  Harness template, which checks the group files.
- **The test files run in parallel worker processes, and CI runs one job per test group and
  matrix entry.**
  `test/runtests.jl` hands its 54 files to ParallelTestRunner, which runs each in a worker process
  of its own, in place of the `@safetestset` blocks of SafeTestsets; `test/Project.toml` lists
  `ParallelTestRunner = "2.10"` and no longer SafeTestsets. The groups are `core`, `quality`,
  `slow`, `collisions` and `verification`, and `Pkg.test()` runs all of them. `quality` takes the
  Aqua, JET and ExplicitImports checks and the two plotting tests out of `core`; `verification`
  holds the seven files under `test/verification/`. `test/ci-groups.toml` sets `split = true`, so
  each matrix entry of the test jobs runs one job per group, with the required checks ending in
  ` - <group>`, while the advisory `pre` and `nightly` jobs run the whole suite in one job. It
  also sets `once = ["quality", "verification"]`, so a pull request and a push run those two
  groups on Ubuntu with Julia 1 only. An argument that starts with `--`, such as `--jobs=4`, goes
  to the runner, and an unknown group name stops the run.
- **The dispersion-rate tests of the BUG integrators are three files** of the `verification`
  group, the Landau rates and the two-stream rates in Float64 and in Float32, with their runs in
  `test/helpers/lowrank_bug_rates.jl`, so that CI spreads them over the workers of the job that
  runs `verification`. Together they take about 68 minutes on a CI runner. On a slow runner the
  `verification` job can still run past its timeout of 120 minutes (K124).
- **GeometricBrackets 0.4, ParticleMethods 0.2 and PoissonSolvers 0.7 are admitted, and
  GeometricSolutions 0.7 in the tests.** `[compat]` reads `GeometricBrackets = "0.3.2, 0.4"`,
  `ParticleMethods = "0.1.2, 0.2"` and `PoissonSolvers = "0.6.2, 0.7"`, and `test/Project.toml`
  `GeometricSolutions = "0.6.6, 0.7"`; the floors stay. No code changes for them: GeometricBrackets
  0.4 types the field `names` of `Trajectory`, which the package does not use; ParticleMethods 0.2
  gives a `ParticleList` a species table of one species of charge and mass one unless it is built
  with one, and reserves the variable names `species` and `speciesindex`, which the package does
  not use; PoissonSolvers 0.7 checks the lengths of `solve!` and changes the last bits of a
  matrix-free solve. `SimpleSplines` stays at `"0.4"`: GeometricBrackets 0.4.0 and PoissonSolvers
  0.7.0 admit SimpleSplines 0.4 and no later release, so no environment can test 0.5 yet. The test
  groups `core`, `quality`, `collisions` and `slow` pass with GeometricBrackets 0.4.0,
  ParticleMethods 0.2.0, PoissonSolvers 0.7.0, ReducedComplexityModeling 0.6.1, ReducedBasisMethods
  0.5.0, GeometricSolutions 0.7.3, AbstractNeuralNetworks 0.10.0, GeometricOptimizers 0.10.1 and
  GeometricMachineLearning 0.10.0.

## [0.4.1] — 2026-11-04

### New Features

The Vlasov frontends of a multi-modal symplectic autoencoder join as the package extension
`MultiModalAutoEncoderExt`, which loads with `GeometricMachineLearning` 0.9. The seven functions
below are exported from `src/` with no methods; the extension defines them and the types they
return, so loading the package alone does not load `GeometricMachineLearning`.

- **`build_spline_parity_factors`.** `build_spline_parity_factors(basis_x, basis_v, mx, mv)`
  returns a `BilinearStiefelLayer` of a tensor-product spline whose decoded modes are orthonormal
  in the mass matrices, with `metric_factors = (R_x, R_v)`. `R_x` is the upper Cholesky factor of
  `M_x`; `R_v = Sᵀ(R⁺ ⊕ R⁻)S` is a square-root factor of `M_v` built from the Cholesky factors of
  its two parity blocks, because a triangular factor of the whole `M_v` does not commute with the
  velocity reflection, and an even latent state would decode to a function that is not even. The
  velocity basis is a clamped `BSplineBasis`. A velocity basis that is not symmetric about
  `v = 0`, or that has an odd number `N + p` of functions, is refused with an `ArgumentError`.

- **`build_grid_parity_factors`.** `build_grid_parity_factors(grid_x, grid_v, mx, mv)` returns
  the layer of a uniform phase-space grid, with the factors `√Δx` and `√Δv`, so that each value
  carries `√(Δx Δv)`. A velocity grid that is not symmetric, or that has an odd number of nodes,
  is refused.

- **`tie_continuum_frontends!`.** Sets the bases of a grid layer and of a `LowRankStiefelLayer`
  from those of a spline layer, through the nodal evaluation matrices `E_x` and `E_v`. A function
  given as a spline, as its grid values or as a low-rank factorisation of them maps to the same
  latent state up to the quadrature error of the grid: for `(1 + 0.1 cos x) M(v)` the difference
  falls at a fitted order of at least `p + 0.5` over 16 to 129 cells. The velocity bases are tied
  through the even modes, so the odd coordinates agree at a lower order (K83).

- **`dual_parity_modes`.** `dual_parity_modes(x_modes, even_v, odd_v, df0)` returns the odd
  modes `h = e B⁻¹`, `B = -D_x ⊗ K_v`, for which the Vlasov bracket linearised at `f₀(v)` is
  canonical on the even and odd coordinates. It holds for the Maxwellian and for the two-stream
  equilibrium `v² M(v)`. Odd modes on another basis than the even ones, x modes on a non-periodic
  basis, a constant spatial mode, a `cos mx` without its `sin mx`, unequal even and odd dimensions
  and a numerically singular `K_v` each raise an `ArgumentError` that names the condition.

- **`klimontovich_deposition`.** Deposits weighted particles on a tensor-product spline space
  and returns the coefficients `M_x⁻¹ c M_v⁻¹` of the `L²` projection of the Klimontovich
  density, not the moments `c`.

- **`klimontovich_bridge_loss`.** The relative latent discrepancy between a particle frontend
  and the spline frontend applied to the deposited coefficients.

- **`kruskal_oberman_free_energy`.** `kruskal_oberman_free_energy(df0, grid_v, wavenumbers)`
  returns the Kruskal–Oberman free energy of the linearised Vlasov–Poisson equations at a
  monotone `f₀`, on spatial Fourier modes and a symmetric velocity grid, with its gradient and the
  vector field of the skew operator `[0 𝒜; 𝒜 0]`, `𝒜 = f₀' ∂ₓ`, which is the linearised
  Vlasov–Poisson right-hand side. An empty `wavenumbers`, a wavenumber `0`, two wavenumbers of the
  same `|k|` and an `f₀` with `v f₀'(v) ≥ 0` at any node are refused; the last message names
  `dual_parity_modes`, the construction for a non-monotone `f₀`.

### Internal

- **The GeometricOptimizers floor is 0.9.2.** The `[compat]` floor of `GeometricOptimizers`, a weak
  dependency of the HNN extension, is `0.9.2`, not `0.9.1`. GeometricMachineLearning 0.9.0, the only
  0.9 release, requires `0.9.2 - 0.9`, so the lower-bound check cannot resolve `0.9.1`. An
  environment that holds `GeometricOptimizers` at `0.9.1` does not resolve this version.

- **The test project's bounds hold at the merged downgrade check.** The CI Downgrade job resolves
  `Project.toml` and `test/Project.toml` together at their lower bounds and runs the tests there.
  `test/Project.toml` raises `ForwardDiff` from `"0.10, 1"` to `"1"`, the floor that
  GeometricMachineLearning 0.6 and later set. It adds a bound for each test
  dependency that had none, because without one the check takes the oldest release:
  `Aqua = "0.8.18"`, because before 0.8.14 the piracy check does not run on Julia 1.12, before
  0.8.17 the persistent-tasks check resolves its subprocess's environment anew and gets newer
  versions than the tests load, and 0.8.17 fails where the manifest lists a weak dependency that
  is not installed; `JET = "0.10.1, 0.11, 0.12, 0.13"`, because JET 0.10.0 errors with
  `unhandled LimitedAccuracy` in the analysis of `Picard_iterate_over_particles!`;
  `OffsetArrays = "1.14"`, because 1.13.0 redefines `Base.fill` on Julia 1.12 and the packages
  that load it fail to precompile; `SafeTestsets = "0.1"`; and `StableRNGs = "0.1, 1"`.

- **ExplicitImports joins the suite.** `test/quality/explicit_imports.jl` checks that the
  package lists no stale explicit import, and that the extension `MultiModalAutoEncoderExt`
  imports every name explicitly, from its owner, and none it does not use. The implicit and
  public checks of the package itself fail and are left out (K82).

- **The docs page of the examples says where each one comes from.** The analytic quadratic model is
  the experiment of the reduced-order paper. The self-consistent bump-on-tail problem is not in the
  paper, which names the self-consistent Poisson field as future work, and comes from the notebooks
  and the `bump_on_tail_*.jl` scripts of ReducedBasisMethods. The page said that the paper has both.
  The scripts and their parameters do not change.

## [0.4.0] — 2026-11-03

### New Features

- **`ScaledField`.** `ScaledField(field, χ)` wraps any `ElectricField` and divides the field of
  `efield!` and the value of `energy` by `χ²`, while `update!` and `coefficients` forward to
  `field` unchanged, because the deposit and the solve carry no amplitude. It is an
  `ElectricField`, so a reduced march wraps it as `ReducedElectricField(ScaledField(f, χ), Ψ, X₀)`
  and marches in the scaled time. `integrate_vp` and `reduced_integrate_vp` take the scale from
  `params.χ`, the one source of `χ`, and refuse a `ScaledField` built at another `χ` (next entry).
  The energy divides by `χ²` and not by `χ⁴`, because `wᵢ·E(xᵢ)/χ²` is the force of the energy
  `W/χ²`. A `χ` that is not finite and positive throws an
  `ArgumentError`, and each division converts `χ` to the element type of the value it divides, so
  a `Float32` field with a `Float64` `χ` stays `Float32`.

- **A march refuses a `χ` that it would discard.** `integrate_vp` and `reduced_integrate_vp` throw
  an `ArgumentError` that names both values when the field they are given is a `ScaledField`, or a
  `ReducedElectricField` over one, built at another `χ` than `params.χ`. A march takes its one `χ`
  from `params.χ`, for the timestep and the field together, so a stored `χ` that differs would be
  discarded in silence. A `ScaledField` built at `params.χ`, where an integer `χ` equals its
  float, and a plain field march as before. The message prints each value with `repr`, so a
  `Float32` `0.1f0` against a `Float64` `0.1` reads as two values. A `ScaledField` over a
  `ScaledField` is refused at any `χ`, the march's own included: it divides the field by both
  `χ²`, and the comparison of the outer `χ` alone would let it through.

- **`integrate_vp`.** The full-order leapfrog march, `reduced_integrate_vp` with no reduced basis
  and no cache: the same `Δt = IP.dt·χ`, the same save slots, and the same `X`, `V`, `Φ`, `W`, `K`
  and `M` written into the `Snapshots`. No function in `src/` filled a `Snapshots` from a
  full-order march before, so the full-order side of every ROM-against-HFM diagnostic had no
  producer. The march copies `P₀` and holds its own buffers, so it writes none of the caller's
  state, and on an identity basis it agrees with `reduced_integrate_vp` bit for bit.

- **`trajectory_errors`.** `trajectory_errors(Xh, Vh, Xr, Vr)` is the error of a full-order state
  against a reduced one, as the `NamedTuple` `(x2, xmax, v2, vmax)`: `x2` and `v2` the root mean
  square over the particle axis, the root sum of squares divided by `√nₚ`, so they do not change
  when the particles are duplicated, `xmax` and `vmax` the largest
  absolute difference, the `L∞` error. Each argument takes one saved state per `(ts, p)` as a
  `(nₚ, nₛ, nparam)` array or a `(nₚ, nₛ)` matrix, and each result has the trailing shape of its
  argument.

- **`potential_error`.** The error of a reduced potential against a full-order one: the root sum of
  squares of `Φh - Φr` over the coefficient axis, per saved time and parameter. It is an absolute
  error, with no divisor.

- **`field_energy_error`.** `abs.(Wh .- Wr) ./ Wh`, the relative error of a reduced field energy
  per saved time and parameter. A field energy is `½ϕᵀKϕ ≥ 0` by construction, so no guard is
  needed: a `Wh` of `0` gives `Inf`, or `NaN` where `Wr` is also `0`, and both propagate.

- **`energy_drift`.** `(H .- H[1]) ./ H[1]`, the energy at each saved time against the initial one.
  The energies of a conservative model are constant, so the drift is its discretisation error. An
  empty `H`, and an `H[1]` of `0`, throw an `ArgumentError`, because a relative drift needs a
  non-zero reference.

- **`saved_indices`.** The three saved states that a plot of one trend uses: the final one, the one
  nearest three quarters of the way and the one nearest halfway. `saved_indices(10001)` is
  `(10001, 7501, 5001)`. A `nₛ` below `2` throws an `ArgumentError`.

- **`growth_rate`.** `growth_rate(t, W; window = 2, maxima = 2:5)` is the field's growth rate `γ`,
  **half** the least-squares slope of `log W` over the selected local maxima, because
  `W ∝ |E|² ∝ e^{2γt}`. A maximum is a point no lower than the `window` points on each side whose
  first differing sample on its right is lower, so a flat maximum counts once, at its first index,
  and a rising shoulder is no maximum. The notebook this package's reduced-order work follows
  plotted the slope itself under the name `γ`, so the rates here are half the figures it drew.
  The fit runs in
  `eltype(W)` in closed form, so the package takes no `Statistics` dependency. A `t` and a `W` of
  different lengths throw a `DimensionMismatch`. A `window` below `1`, a `maxima` that repeats an
  index, selects fewer than two maxima, reaches past the maxima found or reaches an index below
  `1`, and a `W` that is not positive at a selected maximum, where `log` is not defined, each throw
  an `ArgumentError`. This closes K63 and K64 in `KNOWN_ISSUES.md`, which recorded a `BoundsError`
  at these inputs.

- **`best_and_worst`.** The indices of the smallest and of the largest of `abs.(γr .- γh)`: the
  parameters of a sweep whose growth rates agree and disagree most. A tie takes its first index.

- **`plot_series`.** `plot_series(t, series; labels = nothing, xlabel = "t", ylabel = "")` draws
  one line per element of `series` against `t`, so one function plots the error norms of
  `trajectory_errors` and `potential_error`, the field energies and the energy drift of a march
  against the saved times, and the growth rates of a sweep against the equation parameter.
  `labels` names the lines in a legend, one label per series; a count that differs throws a
  `DimensionMismatch`. The axis is linear, so set a log scale on the returned `Figure` to read a
  decaying error. It is defined in the package extension, so `CairoMakie` must be loaded.

- The `plot_particles` method on a `Snapshots` draws one saved state,
  `SS.X[1, :, ts, p]` against `SS.V[1, :, ts, p]`, so one frame of a march is one call.

- **`train_hnn`, the HNN of the reduced field.** `train_hnn(model, ps₀, data, target; η, epochs,
  batchsize, rng, batches = nothing)` trains a three-layer Hamiltonian network on the reduced
  positions and accelerations that `bump_on_tail_projections.jl` writes, with the step from
  `GeometricOptimizers` (`GradientMethod()`, `linesearch = η`), and returns the parameters and the
  loss of every epoch. The parameter gradient of the loss is written out by hand, as reverse mode
  through the network's input gradient, for `Chain`s of `Dense` layers of `tanh` or `identity`; an
  epoch allocates nothing, and the first call compiles in about a second at any width. It is a
  package extension on `GeometricOptimizers` and `AbstractNeuralNetworks`, two weak dependencies
  bounded `0.9.1` and `0.9.3`: loading this package does not load `GeometricOptimizers`, and
  `train_hnn` has no method until both are loaded. `AbstractNeuralNetworks` is loaded with
  `ReducedComplexityModeling`, which depends on it. The curve is checked against a reference
  trainer in `test/helpers/hnn_reference.jl`, which computes the same loss with nested forward-mode
  derivatives from ForwardDiff: from the same weights and batches at `m = 10`, the trainer matches
  its first epoch to `1e-12` and every one of its 1000 epochs to `1e-8`, and leaves it when the step
  size changes by a hundredth of itself. The driver `scripts/bump_on_tail_train_hnn.jl` reads the
  two files of the projections script and draws the curve at its default `m = 10`, and `hnn_data`
  in `scripts/bump_on_tail_common.jl` forms its training data.

- **The paper's two examples as scripts.** `scripts/bump_on_tail_training.jl`,
  `bump_on_tail_projections.jl` and `bump_on_tail_testing.jl` run the bump-on-tail example in three
  steps: the full-order training sweep of ten wave numbers, the cotangent-lift basis of the
  particles and the POD basis of the field, and the marches of ten test wave numbers by the
  full-order model and by two reduced models, with the DEIM field and with the full field of the
  lifted particles. `scripts/analytic_quadratic.jl` runs the analytic quadratic model, its full-order
  closed form and its ODE and PODE reduced forms. They are ported from the `bump_on_tail_*.jl`
  scripts and the `reference/` files of ReducedBasisMethods onto the marches, the diagnostics and
  the plots of this package. Every script writes into `--runs-dir` and `--results-dir`, and names
  each figure `item<NN>_<what>.png` after the item of the paper it draws, on the axes of the
  reference notebooks. The projections script also writes the particle basis and the reduced data
  `X` and `A` that the HNN reads. Every HDF5 file records the commit and the command that wrote
  it as attributes, and a bump-on-tail file also the seed. `scripts/bump_on_tail_common.jl` holds
  what the four bump-on-tail scripts share, and `test/integration/bump_on_tail_scripts.jl` tests
  it; `test/integration/bump_on_tail_runs.jl`, in the group `slow`, runs the three bump-on-tail
  scripts and the analytic model at small options. `scripts/Project.toml` gains
  `ReducedComplexityModeling`, at the package's bound `0.5`. The scripts call `spectrumplot` of
  `ReducedBasisMethods`, which every release in the package's bound `0.4` has.

- **The docs page "The paper's examples"** says how to run the five scripts, and gives the paper
  command, the measured run time and the files of each.

- **Check 3 runs to `T = 100` in the suite and to `T = 1000` from `scripts/analytic_quadratic.jl`.**
  The testset `"Reduced Equations at T = 100"`, in the group `slow`, marches the PODE form, the
  `k = 20` cotangent basis by `LobattoIIIAIIIB(2)` at `dt = 1e-4`, over `10^3` chunks of `1000`
  steps and asserts `maximum(drift) ≤ (β·dt)² = 3.6e-7`. It marched the ODE form too and ran to
  `T = 1000`, which took 68 of the 112 minutes of the job `Julia min - windows-latest` on PR #96
  (run 41179693589), whose limit is 120. The script now writes the root attributes `bound`,
  `max_drift` and `first_exceedance` on `analytic_ode_k5.h5` and `analytic_pode_k20.h5`, and prints
  them. Its paper command, `--final-time 1000 --saves 10000`, run on commit `be39325` on 2026-10-31
  with Julia 1.13.3 on Darwin arm64 (Apple M4 Max), gives `bound = 3.6e-7` for both forms, the ODE
  form (POD `k = 5`, `RK4`) `max_drift = 2.7063313296820274e-11` and `first_exceedance = 0`, and
  the PODE form `max_drift = 8.978506025917879e-8` and `first_exceedance = 0`. The script trains on
  the closed form at its own 10 001 saved times, spacing `0.1`, and the test on 1001 times, spacing
  `1`, so these are the paper command's numbers and not the test's to the bit.

- **`Picard_iterate_over_particles!`, the metriplectic Picard step in place.**
  `Picard_iterate_over_particles!(v, vn, vn_minus_one, dv_history, ti, t, Δt, abstol, reltol, mlb;
  maxiters = 1000)` writes the step into `v` and takes no `dv`, `m` or `β`. The model keeps the
  `SimpleSolvers` solver and its state for the element type of its particles, built with the model
  at the particle count, and the model's cache of that element type keeps the work arrays of the
  vector field. A call with other `abstol`, `reltol` or `maxiters` than those the solver was built
  for builds it again, a step whose `vn` has another element type than the particles builds a new
  solver on each call, and a step with `ti ≥ 4` allocates nothing when `vn` has the element type of
  the model's particles, where each step built a new solver and its unused `N×N` Jacobian cache
  before (K40, removed). The first three steps still allocate
  for their midpoint guess. `Picard_iterate_over_particles` keeps its signature and calls the
  in-place form, so its results are the same to the last bit:
  `test/data/lenard_bernstein_metriplectic_trajectory.txt` holds ten steps of a seeded state from
  commit `472dd42`, and both forms reproduce them with `==` on macOS aarch64, where the file was
  written, and to `rtol = 64·eps(Float64)` elsewhere. The in-place form throws a `DimensionMismatch`
  for a `v`, a `vn` or a `vn_minus_one` of another length than the model's particle count, and for
  a `dv_history` that is not `(N, 2)`, with `N` the particle count. It throws an `ArgumentError` for
  a `v` that shares memory with `vn`, `vn_minus_one` or `dv_history`, and for a `vn` or a
  `vn_minus_one` that shares memory with `dv_history`. The wrapper therefore refuses a `vn` or a
  `vn_minus_one` of another length than the model's particle count too. K42 now names only the
  wrapper, and K47 counts thirteen lines in four files, because the six commented-out lines of the
  old step body are gone.

### Bug Fixes

- **`GeometricIntegrator` of a 2D conservative Lenard–Bernstein model is refused.** The
  `GeometricIntegrator(model, tspan, tstep)` methods of `ConservativeLenardBernstein` and of
  `RescaledConservativeLenardBernstein` dispatch on `{<:Any, 1}`: a 1D velocity space and any
  spatial dimension, so a 0D1V model builds its integrator. For a 2D velocity space they built a
  1D ODE on `v[1, :]` and silently ignored the second velocity component, so the run finished with
  a wrong answer and no error. A 2D velocity space raises a `MethodError`. A 1D1V model is
  unchanged.

- **`initialize!(dist, BumpOnTail())` draws.** Both `draw!` methods of the bump-on-tail example
  bound `ParticleDistribution{1, 1}`, whose first parameter is the element type, so no 1D1V
  distribution matched them and the call raised a `MethodError`. They now take a 1D1V
  `ParticleDistribution` of any element type. The importance-sampling method also read a field
  `a` that `BumpOnTail` does not have; it reads the tail share `α`.

- **The grid right-hand side allocates nothing (K53).** `_grid_1d1v_rhs!`, the vector field of the
  grid 1D1V Vlasov–Poisson model, runs at every stage and every Newton iteration of a step, and it
  allocated the density, `ϕ`, `h` and the bracket's product on each call. The `params` that
  `GeometricIntegrator` builds hold buffers for them, in the element type of the distribution, and
  a state of that type writes into them through GeometricBrackets' `poisson_apply!`: a call
  allocates 0 bytes, where the allocating form allocated 8 800 bytes (Float32, 16 × 64 grid) up to
  264 096 bytes (Float64, 64 × 256). Per call it is as fast as or faster than the allocating form
  at every measured size, and the results do not change. A state of another element type, such as
  the `ForwardDiff.Dual` numbers of the implicit midpoint's Jacobian, takes buffers of its own
  type, as the next entry says. Two concurrent calls on one `params` are unsafe, because they share
  the buffers. `GeometricBrackets` 0.3 is the first release with `poisson_apply!`; the bound is
  `0.3.2` (Breaking Changes).

- **The Lenard–Bernstein right-hand sides and the grid right-hand side of a `Dual` state allocate
  nothing (K45).** `LB_rhs_GI!`, `CLB_rhs_GI!` and `RCLB_rhs_GI!` projected the particles with the
  allocating `projection`, and evaluated `f_s` and `f_s'` with the allocating point evaluation of
  SimpleSplines: two evaluations per particle in `LB_rhs_GI!`, four in the other two, of which
  `compute_coefficients` and `compute_coefficients_rclb` made two. The cache of each model
  holds the load vector and the evaluation buffer in the element type of the state, the projection
  runs through `_projection!`, and each evaluation through SimpleSplines' `evaluate!`.
  `LenardBernstein` gets a cache of the same form, and the two coefficient functions take the
  buffer as an optional fourth argument; without it, they allocate one. The grid right-hand side
  of a state of another element type than the distribution's, such as the `ForwardDiff.Dual`
  numbers of the implicit midpoint's Jacobian, takes its buffers from `params.cache`, a
  `CacheDict` that builds them on the first call of a type. `LB_rhs!` keeps the allocating path.
  Two results change outside the model's own element type. `LenardBernstein` on particles and a
  spline of different element types, such as `Float32` particles and a `Float64` spline, raises a
  `MethodError` at construction, as the two conservative models already did; at `5d3c427` it
  built. A state of another element type than the model's, such as a `Float32` state on a
  `Float64` model, is projected and evaluated in the state's type, where `5d3c427` promoted to the
  model's; the right-hand sides then differ from those of a `Float64` state by 2.7e-6 to 3.2e-6 of
  their largest value on 256 particles and by 1.6e-5 to 3.6e-5 on 2000, a gap whose cause is not
  located (K81). Bytes of one call after a warm call, in a cold process
  on Julia 1.13.3, at `5d3c427` and with this change:

  | right-hand side | state | size | `5d3c427` | this change |
  |:--|:--|:--|--:|--:|
  | `LB_rhs_GI!` | `Float64` | N = 256, 2000 | 49 472, 384 320 | 0, 0 |
  | `LB_rhs_GI!` | `Float32` | N = 256, 2000 | 41 184, 320 224 | 0, 0 |
  | `CLB_rhs_GI!`, `RCLB_rhs_GI!` | `Float64` | N = 256, 2000 | 98 624, 768 320 | 0, 0 |
  | `CLB_rhs_GI!`, `RCLB_rhs_GI!` | `Float32` | N = 256, 2000 | 82 144, 640 224 | 0, 0 |
  | `CLB_rhs_GI!`, `RCLB_rhs_GI!` | `Dual{Nothing, Float64, 12}` | N = 256, 2000 | 494 624, 3 843 104 | 0, 0 |
  | `_grid_1d1v_rhs!` | `Dual{Nothing, Float64, 12}` | 16 × 64, 64 × 256 | 235 120, 3 429 792 | 0, 0 |
  | `_grid_1d1v_rhs!` | `Dual{Nothing, Float32, 12}` | 16 × 64, 64 × 256 | 134 080, 1 715 104 | 0, 0 |

  A `Float32` state on a `Float64` model allocates 0 bytes per call in `CLB_rhs_GI!` and
  `RCLB_rhs_GI!`. `compute_coefficients` and `compute_coefficients_rclb` convert each weight to the
  state's element type, so they return `Float32` coefficients, inferred concretely. Their particle
  sums use compensated summation (`GeometricBase.Utils.compensated_summation`) in that type, so
  that on 2000 particles of equal weight the coefficients of a `Float32` state differ from sums in
  `BigFloat` by at most 8 ulp of `Float32`, where plain sums differ by 2e-5; the right-hand sides
  of a `Float64` state differ from those of a `BigFloat` state by at most 6e-14 of their largest
  value.

  `@collision_cache` gives every cache it generates the element type of its spline (K45).
  `CacheDict` stores its parent under that type, and `CLBCache`, `RCLBCache` and `MLBCache` had
  none, so the first lookup of the parent's type built a second cache, and the three
  Lenard–Bernstein operators projected into that cache's copy of the spline. The lookup
  returns the parent, so they project into the spline of the entropy, as `Landau` does. The
  `evaluate!` of SimpleSplines is new in SimpleSplines 0.4.

  `CacheDict` keys its caches by the element type alone. It keyed them by the thread id and the
  type, so a model built on one thread and evaluated on another, as under `Threads.@spawn` with
  two threads, built a cache of its own there and projected into that copy of the spline, not
  into the spline of the entropy. A model and its caches belong to one task: two tasks that
  evaluate one model at once share its buffers.

- **The Landau vector field allocates only its two least-squares solves, and
  `Picard_iterate_Landau_nls!` no longer prints (K43).** `LandauCache` now holds every buffer of
  one evaluation of `collisional_vectorfield!`: the gradient tabulations of its quadrature grid,
  which it builds once where `compute_L!` built them on every call, the kernel blocks and the
  factors of `compute_L!`, the sample and the workspace of `compute_J!`, the evaluation buffers
  of `compute_K!`, and the load array and the mass workspace of the particle projection, which
  runs through a new in-place `_projection!` for a velocity space of more than one dimension.
  Each point evaluation goes through SimpleSplines' `evaluate!`. `compute_L!`, `compute_J!`,
  `compute_K!` and the projection then allocate nothing. The two solves `K1 \ LJ` and `K2 \ LJ`
  keep LAPACK's pivots, reflectors, workspace and result, and factorise a copy of `K` held in the
  cache with the pivoted QR. Where the number of particles is the number of basis functions
  (Np == M), `K` is square: `\` took an LU factorisation there and the solve now takes the pivoted
  QR, and the bound "no more than its two least-squares solves" holds only for Np ≠ M. Because
  `compute_J!` and `compute_L!` read the buffers and tabulations of the cache's quadrature grid,
  each raises an `ArgumentError` for an `sdist` whose quadrature is not the cache's, where it built
  its result on that distribution's grid before. The Picard step takes its iterate from the cache,
  keeps its guess and its five iterates in histories of fixed length, and writes the residual of
  each iterate as a `@debug` message rather than to `stdout`; K43 is removed. The guess of its first
  three steps asserts the type of its `ODEProblem`, as `_mlb_startup_guess!` does, so `extrapolate!`
  no longer dispatches at run time. `compute_L!` loses its `chunk` keyword: the kernel blocks are
  the cache's, `_LANDAU_CHUNK = 256` rows high, or `Q` where `Q < 256`.
  The gradient tabulations are `SparseMatrixCSC`, with a few stored entries per grid point, and so
  are the factors `X = D diag(s)` of `compute_L!`, which have the pattern of `D`: `compute_L!`
  rescales their stored values in place. The first term of `L` is accumulated from the stored
  entries of `D` straight into `L`, and the coupled term multiplies the sparse factors with the
  kernel block column by column, so the cache holds no dense `M × Q` factor and no `M × M` block
  for them. VlasovMethods now depends on the standard library `SparseArrays`. At `M = 361`,
  `compute_L!` takes 1.27 s, against 3.50 s and 126 MB per call at the base of the branch; it now
  allocates nothing, and its results agree with the base to about `1e-15` relative. Each timing is
  the median of nine calls in a cold process on Julia 1.13.3, `--check-bounds=auto`, with a cubic
  clamped basis and 24 × 24 particles; the two processes ran one after the other, on a machine at
  load average 10 to 13.
  A `Landau` on a velocity space of one dimension, which no method of `compute_L!` accepted, now
  raises a `MethodError` at construction. The vector field matches its reference at the
  tolerance of the collision tests, `64 * eps`. Bytes of one call after a warm call, in a cold
  process on Julia 1.13.3, on a cubic clamped basis of 8 × 8 cells, at `b512046` and with this
  change; the solves column is the bytes of `K1 \ LJ` plus `K2 \ LJ` on the same matrices:

  | call | type | particles | `b512046` | now | solves |
  |:--|:--|:--|--:|--:|--:|
  | `collisional_vectorfield!` | `Float64` | 256, 576 | 23 141 840, 24 497 616 | 894 368, 1 627 552 | 1 418 816, 2 774 592 |
  | `collisional_vectorfield!` | `Float32` | 256, 576 | 13 506 368, 14 203 648 | 450 112, 819 712 | 712 416, 1 409 696 |
  | `Picard_iterate_Landau_nls!`, `ti = 4` | `Float64`, `Float32` | 256 | 138 938 784, 81 083 264 | 5 416 544, 2 726 432 | |
  | `Picard_iterate_Landau_nls!`, `ti = 1` | `Float64`, `Float32` | 256 | 995 285 824, 580 885 296 | 38 591 216, 19 431 984 | |

  A step from the fourth on allocates its six vector fields, its histories of 49 920 bytes
  (`Float64`) and 416 bytes more.

  The commented-out `# println("projection")` of `collisional_vectorfield!` goes with the call
  it named, so K47 counts twelve such lines in three files.

- **`Picard_iterate_over_particles` checks its arguments before it writes.** Before this release, a
  history with one row too few let the solve run, wrote column 2 of the history, and only then
  threw a bare broadcast `DimensionMismatch`. A `vn` that was a view of the history, such as
  `view(dv_history, :, 1)`, was overwritten by the history update after the solve, so the caller's
  `vn` changed by up to 6.63 in a 64-particle probe. In the Hermite guess of `ti ≥ 4`, a one-entry
  `vn_minus_one` was broadcast over the particles, the solve wrote `v`, and in a 64-particle probe
  the call then threw an unrelated `DomainError`; lengths 63 and 65 threw a bare broadcast
  `DimensionMismatch`. A `vn_minus_one` that was a view of the history, such as
  `view(dv_history, :, 2)`, was overwritten by the history update at `ti = 1`, so the caller's
  `vn_minus_one` changed by 2.0 in a 64-particle probe. The wrapper now throws a `DimensionMismatch`
  for a `dv_history` that is not `(N, 2)`, and for a `vn_minus_one` of another length than the
  model's particle count, with `N` the model's particle count, and an `ArgumentError` for a `vn` or
  a `vn_minus_one` that shares memory with `dv_history`, all before it writes to any argument.

### Breaking Changes

- **`[compat]` bounds narrowed since 0.3.0.** Seven entries lost versions between `v0.3.0` and
  this release, so a manifest that resolved against one of the dropped versions has to move with
  them:

  | entry | `v0.3.0` | `0.4.0` |
  |:--|:--|:--|
  | `julia` | `1.11` | `1.12` |
  | `GeometricBrackets` | `0.2` | `0.3.2` |
  | `PoissonSolvers` | `0.6` | `0.6.2` |
  | `ReducedBasisMethods` | `0.2.1` | `0.4` |
  | `ReducedComplexityModeling` | `0.1.1` | `0.5` |
  | `SimpleSolvers` | `0.14.1` | `0.14.2` |
  | `SimpleSplines` | `0.3.1` | `0.4` |

  The entries that joined `[compat]` in the same interval, `AbstractNeuralNetworks`,
  `GeometricOptimizers` and `SparseArrays`, have no row. No export of `v0.3.0` is removed.

  Pkg no longer resolves the package on Julia 1.11; nothing in `src/` branches on the version.
  `GeometricBrackets` 0.3 is the first release with `poisson_apply!`, which the grid right-hand
  side calls. ReducedBasisMethods 0.4 is the first release that binds ReducedComplexityModeling
  0.5; 0.2 and 0.3 bind 0.1, so the two bounds move together, and `scripts/Project.toml` takes
  ReducedComplexityModeling `0.5` with them. `ParameterSpace`, `h5save` and `h5load` are
  ReducedComplexityModeling's, so a caller moves across its breaking releases 0.2 to 0.5. An HDF5
  round trip of a `ReducedBasis` or of `Snapshots` keeps the written order of its parameters now,
  where ReducedComplexityModeling 0.1 returned them in alphabetical order. SimpleSolvers 0.14.1
  bounds `NeuralNetworkParameters` to 0.4, and ReducedComplexityModeling 0.5 requires 0.5, so the
  old floors could not be resolved together; GeometricOptimizers 0.9, the HNN extension's,
  requires SimpleSolvers 0.14.2 as well. SimpleSplines 0.4 is the first release with the
  caller-buffer `evaluate!`, and PoissonSolvers 0.6.2 and GeometricBrackets 0.3.2 are the first
  releases of theirs that admit it. In SimpleSplines 0.4 a `Float64` spline evaluated at a
  `Float32` point returns a `Float32`; a caller that evaluates a spline of this package's results
  at a narrower point gets the precision of the point.

- **Calls that behave differently.** Each is described in its entry above:
  - `compute_L!` loses its `chunk` keyword, and `compute_L!` and `compute_J!` raise an
    `ArgumentError` for an `sdist` whose quadrature is not the cache's, where they built the result
    on that distribution's grid (the Landau entry).
  - `LenardBernstein` on particles and a spline of different element types raises a `MethodError`
    at construction, where it built (K45).
  - A Lenard–Bernstein right-hand side of a state of another element type than the model's, such
    as a `Float32` state on a `Float64` model, is computed in the state's type: `LB_rhs_GI!`
    whole, and the coefficients of `CLB_rhs_GI!` and `RCLB_rhs_GI!`, which promoted to the type of
    the weights (K45, K81).
  - `GeometricIntegrator` of a conservative Lenard–Bernstein model with a 2D velocity space raises
    a `MethodError`, where it built a 1D ODE and ignored the second velocity component.
  - `Landau` on a velocity space of one dimension raises a `MethodError` at construction, where it
    built.
  - `Picard_iterate_over_particles` throws an `ArgumentError` for a `vn` or `vn_minus_one` that
    shares memory with `dv_history`, where it returned and overwrote the caller's array. It throws
    a `DimensionMismatch` for a `vn_minus_one` of another length than the particle count at any
    `ti`, and for a `dv_history` that is not `(N, 2)`, where a call with `ti < 4` or a wider
    history returned.
  - A model and its caches, and the `params` of the grid model, belong to one task. Two threads
    that evaluate one of them at once share its buffers and can get wrong results with no error,
    where `v0.3.0` kept a collision cache per thread and the grid right-hand side allocated.

### Internal

- **`KNOWN_ISSUES.md` K44 leaves the file.** The reference generators stay in `test/helpers/`.
  Three of them write `test/data/` — `generate_collision_reference.jl`,
  `generate_metriplectic_reference.jl` and `generate_metriplectic_trajectory.jl`, each through
  a path relative to its own file, `joinpath(@__DIR__, "..", "data", …)`. A generator moved to
  `scripts/` would resolve that to `<root>/data/<name>`, where no `data/` directory exists, so
  `open` would throw a `SystemError`: it creates no intermediate directory.
  `vlasov_ode_reference.jl` writes nothing and stays because
  `test/particles/reduced_equations.jl` includes it.

- **`KNOWN_ISSUES.md` states which number a new entry takes.** It is the number after the highest
  `K<n>` that the file, `CHANGELOG.md` or their history has ever named, so the ID of an entry that
  has left the file, or that lived only on a merged branch, is not given again.
  "The next `K<n>`" read as the next number after the highest one left in the file, and that
  reuses a deleted ID.

- **The advections, the moments, the external-field vector fields and the collision-tensor index
  are asserted type-stable and allocation-free.** A test asserts `@inferred` and `== 0` bytes, in
  `Float32` and `Float64`, for `v_advection!` and `s_advection!` at 256 particles, for the value
  `h(t, x, params)` of `AnalyticHamiltonian` at a state of 512 entries, and for the six velocity
  moments `_apply_∫dv!`, `_apply_∫dvᵀ!`, `_apply_∫dv_μ!`, `_apply_∫dvᵀ_μ!`, `_apply_∫vdv!` and
  `_apply_∫v²dv!` on grids of `16 × 64` and `64 × 256`. It asserts `== 0` bytes for `v_drift!`
  and `v_lorentz!` at 256 particles in a `UniformField`, whose inference was already asserted,
  and both halves for the `getindex` of `CollisionTensor` at three `CartesianIndex`es, which was
  reached only through the `getindex` of `ReducedCollisionTensor`. Each reading is the minimum of
  three through a barrier of fixed arity, after a warm call and an `@inferred` call, beside a
  positive control on the same barrier, and does not run under coverage. No source file changes.

## [0.3.0] — 2026-10-16

### Bug Fixes

- **The `Vlasov–Poisson` model is constructible and its splitting method matches it.** The first
  parameter of `DistributionFunction` is the element type, but seven declarations bound their
  `XD` to it, so `VlasovPoisson{Float64, 1, …}` carried a `Float64` dimension and
  `SplittingMethod(::VlasovPoisson)` matched no model. The declarations now bind
  `DistributionFunction{<:Any, XD, VD}`, so the two named parameters are the dimensions.

- **`run!(::SplittingMethod, h5file)` works with GeometricIntegrators 0.18.** One solution step
  is advanced step by step through the time span, with each step written to HDF5 as computed
  and the final state copied into the model's particles. The output is bit-identical to
  `GeometricIntegrators.integrate` on the same problem for Float64 and Float32.

- **`run!(::GeometricIntegrator, h5file)` works with GeometricIntegrators 0.18.** It read the
  problem's `tspan` field, which GeometricEquations no longer has, so every Lenard–Bernstein run
  threw `FieldError` before its first step. It now advances one solution step as
  `run!(::SplittingMethod, h5file)` does, and its output is bit-identical to
  `GeometricIntegrators.integrate` on the same problem.

- **The grid collision operator works.** `CollisionTensor` is indexed by three
  `CartesianIndex`es or three `Int`s, returning `ct.f(I, J, K)`; `ReducedCollisionTensor`
  projects it. `QuadraticCollisions(nx, nv, hx, hv, v)` has `v` as a type parameter
  `VT <: AbstractVector{DT}`, throws `DimensionMismatch` if `length(v) ≠ nv`, and
  `ArgumentError` if `nv < 3` (at `nv = 2` the neighbours coincide). Both
  `_get_MC̃_cubic` and `_get_MC̃_quadratic` take the velocity grid as their fifth argument,
  throw `DimensionMismatch` when `length(v) ≠ size(ci, 2)`, and return `eltype(V)` tensors.
  The `v`-stencils wrap the bounded grid periodically; conservation holds only while `f`
  vanishes at the ends, recorded in `KNOWN_ISSUES.md` (K27). K2 is closed.

- **`d(x, v)` with scalar arguments threw `MethodError`.** The `Vararg` call operator of every
  `DistributionFunction` used `view` on a `Tuple`, which does not support it. It now builds the two
  `SVector`s directly.

- **Twelve dependencies the package never used are gone.** `AdaptiveRejectionSampling`,
  `LaTeXStrings`, `LinearSolve`, `NaNMath`, `OffsetArrays`, `Plots`, `QuadratureRules`,
  `SciMLBase`, `SimpleSolvers`, `StatsBase`, `StatsPlots` and `Trapz` all left `[deps]`, together
  with their `[compat]` entries and their `using` lines in `src/VlasovMethods.jl`. Installing
  VlasovMethods no longer pulls in the `Plots` or `LinearSolve` stacks. `SimpleSolvers`, one of
  the twelve, returns below for the metriplectic solve; the other eleven stay gone. Nothing about
  the API changes: `using X` inside a module re-exports nothing, and all 68 exported names still
  resolve.

  Each removal was checked by matching the package's exported names against the *parsed syntax
  tree* of the 37 files `src/VlasovMethods.jl` includes, so that a name inside a comment, a string
  or a docstring does not count as a use. Four of the twelve are invisible to a plain `grep`:
  every name `LinearSolve` exports is also exported by `NonlinearSolve` (which this release also
  removes); `QuadratureRules` matched only a local variable named `weights`; `SimpleSolvers` and
  `NaNMath` were reached only from commented-out code, and `SimpleSolvers` returns below.
  `LaTeXStrings`, `OffsetArrays` and `Plots` were reached only from `src/electric_field.jl` and
  `src/visualisation.jl`, which no `include` names, and both were deleted; the
  `src/electric_field.jl` the reduced field brings back uses none of them. `SciMLBase` was
  reached only from `scripts/`, and the `scripts/` rewrite recorded under *Removals* leaves no
  caller of it anywhere.

- **`AdaptiveRejectionSampling` no longer constrains a runtime install.** It was used in one line
  of `test/projections/projections.jl` and nowhere in `src/`, yet it sat in `[deps]` rather than
  `[extras]` — so a test-only package capped `ForwardDiff` at `0.10` for everyone installing
  VlasovMethods. It was the only dependency doing so. The density the test samples is exactly the
  normal with mean `1/2` and standard deviation `1/(2π)`, so the test now draws from that
  directly, redrawing the ~0.17% of points that fall outside the domain.

- **`[compat]` bounds two dependencies that had none.** `SimpleSolvers` is bounded
  (CompatHelper #32, restored for the metriplectic solve; the bound is in the `GeometricBase` 0.15
  entry below), and `Parameters` gains `0.13`. Those are
  all that is left of the eight open CompatHelper requests: the other six still name a dependency
  this release deletes — `NonlinearSolve = "4"` is now among them, since `NonlinearSolve` itself
  leaves `[deps]`, while `SimpleSolvers` leaves that group because it returns.

- **The package is on the `GeometricBase` 0.15 line, and only that line (K35).** `[compat]` reads
  `GeometricBrackets = "0.2"`, `GeometricEquations = "0.21.5"`, `GeometricIntegrators = "0.18.6"`,
  `SimpleSolvers = "0.14.1"`, `SimpleSplines = "0.3.1"` and `PoissonSolvers = "0.6"`. Each floor is
  the first release on that line, so no floor admits a version that cannot resolve.
  `SimpleSolvers` 0.14.1 requires `GeometricBase` 0.15, and `GeometricBrackets` 0.2 requires
  `SimpleSolvers` 0.14.1 and `SimpleSplines` 0.3, which no `PoissonSolvers` below 0.6 admits.
  `PoissonSolvers` 0.6 and `SimpleSplines` 0.3 had to widen together for the same reason.
  The 0.14 line, the `SimpleSolvers` 0.13 bound and the `PoissonSolvers` 0.4 and 0.5 releases are
  no longer admitted, so an environment that pins one of them does not resolve. `src/` is
  unchanged. `GeometricBrackets` 0.2 rejects `PoissonTensor(Float32, nx, nv, ::Arakawa{Float64})`
  on construction with an `ArgumentError`, where 0.1 built it and `ReducedTensor` then threw a
  `MethodError`.

- **`ReducedBasisMethods` joins `[deps]`, and `MultiIndexArrays` rises to `0.1.2`.** `0.1.2` is
  the first `MultiIndexArrays` that exports `GridTensor`, and the floor of `ReducedBasisMethods`
  0.2, whose `ReducedTensor` the three reduced grid tensors are built on. An environment that
  pins `MultiIndexArrays` 0.1.1 does not resolve.

- **Three more `[compat]` floors name a version that resolves.** `HDF5` `0.16, 0.17` becomes
  `0.17`: no `HDF5` 0.16 release resolves with `GeometricIntegrators` 0.18.6, which requires
  `GeometricSolutions` 0.6.6, and that release admits only `HDF5` 0.17. `ParticleMethods` `0.1`
  becomes `0.1.2`, the first release that admits `HDF5` 0.17. `StaticArrays` `1` becomes
  `1.9.13`, the floor that `SimpleSolvers` 0.14.1 sets. The old floors could not be selected, so
  the advisory `Downgrade` job stopped at `forcedeps`. No environment that resolved before stops
  resolving.

- **`PoissonSolvers` and `StaticArrays` are no longer listed in `[extras]`.** Both are genuine
  `src/` dependencies and are already in `[deps]`, where the test environment picks them up.
  Listing them in both places was redundant. `OffsetArrays` was listed there too; the one file
  that used it, `test/electric_field.jl`, was in the `broken` group of `test/runtests.jl`
  (issue #56), and the `src/electric_field.jl` it covered was commented out. The
  `test/electric_field.jl` and `test/particles/electric_field.jl` the reduced field brings back
  run in `core` and use no `OffsetArrays`, which stays a test-only dependency of
  `test/Project.toml`.

- **`scripts/` has its own environment.** Until now the scripts ran against the package's own
  `Project.toml`, which forced every package they use — `GLMakie` among them — to be a dependency
  of `VlasovMethods` itself, or to go undeclared. `GLMakie` was in fact undeclared and worked only
  by accident of the shared environment.

- `src/models/vlasov_poisson.jl` is now Unicode NFC-normalised. It stored `ż` as a base letter
  plus a combining mark, inherited from macOS rather than chosen. Nothing about the compiled code
  changes — Julia's parser normalises identifiers to NFC — but a `grep` pattern or an editor
  search typed in NFC now matches, where before it silently matched nothing. The file is
  byte-equal to the NFC normalisation of its predecessor, and no string literal was affected.
  `scripts/charged_particles.jl`, normalised in the same commit, is deleted by the `scripts/`
  rewrite recorded under *Removals*.

- **`run!(::SplittingMethod, h5file)` steps over the solution's own time grid.** It sized its
  dataset by `ntime(equation)`, which rounds the step count up, and then indexed the range
  `t₀:Δt:t₁`, which is one point shorter whenever the span is not an exact multiple of the step: a
  run raised a `BoundsError` before its last step. The dataset now holds one slice per time point
  of the solution, the loop takes the steps `GeometricIntegrators.integrate` takes, and the HDF5
  chunk of a run with no particles no longer has a zero extent.

- **Charge deposition works, and its test is enabled.** `projection!` onto a
  `PoissonSolvers.Potential` could never run: it was written against `BSplineKit`, dispatching on
  `Potential{<:PeriodicBSplineBasis}` where that name resolves to the `SimpleSplines` type, so no
  method matched and `update_potential!` raised a `MethodError`. Its body then called
  `Splines.PeriodicVector`, which this package imports nowhere. It is rewritten on
  `evaluate_all!` and `basis_index`, and `test/projections/projections.jl` — commented out in
  `runtests.jl` — now runs, reconstructing a sampled density from a million particles to
  `2.5e-2`.

  It deposits onto a **`DirichletBasisSpline` as well as a periodic one**, which are the two
  bases a `Potential` can hold. A recombined basis has no single block width, so `evaluate_all!`
  pads the tail of its buffer with zeros whose indices run past `nbasis`; depositing those
  entries raised a `BoundsError` on every Dirichlet potential. They are skipped, and a nonzero
  value at an out-of-range index still raises rather than being folded onto another basis
  function.

  The test now also checks the deposited load vector **against a direct sum over every basis
  function**, on both bases. The density reconstruction alone does not: it still passes when the
  periodic contributions are dropped instead of wrapped, which is the property the rewrite
  turns on. The sampler is seeded, so the tolerance is asserted against the same draw each run.

- **`scripts/vlasov_poisson.jl` runs again.** It called `PeriodicBasisBSplineKit`, which
  `PoissonSolvers` 0.4 removed, so the only driver of the deposition path above was an
  `UndefVarError`. It calls `PeriodicBasisSpline` instead. The argument is unchanged in meaning:
  the old `nknots` built `nknots + 1` breakpoints, so it already counted cells.

- **`scripts/lenard_bernstein.jl` runs again.** Its animation loop called `Derivative(1) * f`, a
  name `BSplineKit` used to supply; that package is gone from `[deps]`, so the first frame raised
  an `UndefVarError`. `projection` returns a `SimpleSplines.Spline`, so the line becomes
  `derivative(f)` — what the `BSplineKit` migration table under *Breaking Changes* prescribes. A
  `SplineDerivative` is callable, so the `df.(xgrid)` plot below it is unchanged, and the
  rewritten driver draws the same curve.
  Six further `Derivative(1) * f` lines stood in `scripts/`, all commented out; they go with the
  scripts the rewrite recorded under *Removals* deletes or merges.

- **The package loads again.** `using VlasovMethods` failed outright. The `[compat]` bound
  `GeometricIntegrators = "0.16"` held `RungeKutta` at `0.5`, which still depends on
  `GenericLinearAlgebra`; that package guards a `LinearAlgebra.eigencopy_oftype` definition with
  `VERSION < v"1.14"`, and Julia 1.13's `LinearAlgebra` now defines the same method itself, so
  precompilation aborted with `Method overwriting is not permitted`. Raising the bound to
  `"0.18"` drops `GenericLinearAlgebra` from the manifest entirely. `QuadratureRules` had to move
  from `"0.1.6"` to `"0.2"` in the same step, because `GeometricIntegrators 0.18` requires it;
  the accessors this package uses (`nnodes`, and the `nodes`/`weights` fields of a
  `QuadratureRule`) are unchanged across that bump.

- **`GeometricIntegrators` was never imported under its own name.** `import A.B` binds only `B`,
  so the four call sites qualifying `GeometricIntegrators.integrate!`,
  `GeometricIntegrators.GeometricIntegrator`, `RK438` and `Strang` threw `UndefVarError` at run
  time — and had done so under `0.16` as well. `src/methods/splitting.jl`,
  `src/models/lenard_bernstein.jl` and `src/models/vlasov_poisson.jl` were affected.

- **The `Extrapolators` submodule no longer exists.** It was flattened in
  `GeometricIntegrators 0.18`; `extrapolate!`, `HermiteExtrapolation` and `MidpointExtrapolation`
  now live in `GeometricIntegratorsBase` and are re-exported at the top level. `import
  GeometricIntegrators.Extrapolators` only *warns* rather than failing, leaving the binding
  undefined, so the eight call sites in `src/methods/Landau_solver.jl` and
  `src/models/lenard_bernstein_metriplectic.jl` threw when reached. The three names are now
  imported directly and the call sites de-qualified, rather than a `const Extrapolators = …`
  shim standing in for a module that is gone.

- **The rescaled conservative operator ran the unrescaled one.** Its `GeometricIntegrator`
  wired `CLB_rhs_GI!` instead of `RCLB_rhs_GI!`, so every run built as a
  `RescaledConservativeLenardBernstein` integrated the conservative operator and
  `RCLB_rhs_GI!` was dead code. Separately, `compute_coefficients_rclb` — which solves the
  correct system for the rescaled parametrisation — was **never called**: both consumers called
  the conservative `compute_coefficients`, feeding `A₁ = -u/σ²` in as the multiplier of
  `f_s'/f_s` and `A₂ = 1/σ²` as the constant drift. Fixing the wiring is what first exposed the
  second bug.

- **The two-dimensional deposition allocated once per particle.** The `ntuple(D) do k … end`
  closure in `_deposit!` assigned to two captured variables, which boxes them, and `_deposit!`
  is the innermost loop of every step. Measured on a cubic 11-knot tensor basis with 2000
  particles: **4 611 136 B → 3 136 B** per `projection`, i.e. 2305.6 B per particle down to a
  fixed cost, with `Core.Box` gone from `code_typed`. The one-dimensional method never had it.
  At five Picard iterations per step this was ~23 MB of garbage per time step, in the operator
  whose headline is the `O(M²n⁴n_q⁴) → O(Q²)` speedup.

- **`compute_L!` evaluated the collision kernel five times per node pair.** `A^{cd}` swept the
  `Q²` pairs once, and the chunked second term then swept them again for each of the four
  `(c,d)` components, discarding three of the four returned components every time. The kernel is
  symmetric in `(c,d)`, so one sweep per block now fills all three independent components and
  the four contractions are read off them. The chained triple product also allocated a fresh
  `M×Q` and `M×M` per pass and now goes through scratch. Measured at `M = 169`, `Q = 2500`:
  **0.89 s → 0.49 s** and **49.1 MB → 36.4 MB** per call, agreeing with the previous result to
  `7.8e-16` relative.

- **`scripts/landau_profile.jl` still did not run.** It bound `pdist` and then read `dist` at
  five sites and `sdist2` at one, neither of which exists; the previous round fixed the same
  class of defect two lines away and stopped short. It also passed `rhs_full[:, :, 2]` — a copy
  — as an output argument, so the write went to a temporary. `scripts/landau_new.jl` had the
  same copy-as-output bug; `landau_newer.jl` already used a `view`. All three are among the
  scripts the rewrite recorded under *Removals* deletes or merges, because no Landau run gets
  past the positivity guard of K8; the profile they carried is
  `scripts/profile.jl --model landau`.

- **Three docstrings documented nothing.** A comment between a docstring and its definition
  detaches it silently: `(ent::CollisionEntropy)()` produced *no* documentation at all, and the
  file-header blocks in `projections/density.jl` and `projections/distribution.jl` were inert.
  The comment now precedes the docstring, and the two header blocks — which are file prose, not
  API documentation — are `#` comments. The formatter, the linters, the load test and
  `Pkg.test()` all pass either way; only a docs build sees it.

- **The metriplectic bracket docstring sat on the wrong function.** It states `L_αβ` with the
  `ε_h - u_h²` denominator, which is what `rhs_downstairs_factor!` computes and is the live
  right-hand side; it was attached to `rhs!`, which computes `(ε-u²)·L·dS`. The two now carry
  their own. `compute_dS!`'s signature line was also missing the `pdist` argument it takes.

- **`evaluate` is exported again.** It was dropped from the export list while two
  `evaluate(::SplineDistribution, …)` methods remained and the `DistributionFunction` call
  operators dispatched through it, so `using VlasovMethods` could not reach it and the tests
  worked around it with `VM.evaluate`.

- **`similar(AT, ::SplineDistribution)` no longer collides with five dependencies.** `AT` is an
  element type, but the argument was untyped, so the method read as
  `similar(::Any, ::SplineDistribution)` and was ambiguous against the `similar` of
  `Polynomials` (three), `RecursiveArrayTools` and `GeometricEquations`. Annotating it `::Type`
  takes `detect_ambiguities` from **7 to 1**; the remaining pair is the pre-existing
  `DistributionFunction{T,XD,0}` / `{T,0,VD}` call operators.

- **`compute_K!` left stale entries in `K1` and `K2`.** They are cache arrays written only at
  the entries the current particle positions overlap, and were never cleared, so as particles
  moved between cells `K` accumulated nonzeros from earlier Picard iterations and earlier time
  steps — making `K⁺` the pseudo-inverse of something that was not `w_α ∇φ_k(v_α)`.

- **Out-of-support contributions were aliased rather than discarded.** `compute_K!` bounded only
  the flattened index: with `i = 0`, `j = 3`, `M = 10` the flat index `(j-1)M + i = 20` passes a
  `1 ≤ k ≤ M²` test and decodes to `(10, 2)`, an unrelated basis function. Every index is now
  bounded per component. Relatedly, the gradient evaluators applied no periodic wrap while the
  spline evaluator did, so `∇φ` and the `f_s` it differentiates disagreed on a periodic basis;
  both now go through `basis_index`.

- **The particle weights were missing from the conservative coefficient system** — from all five
  sums. Both the matrix and the right-hand side are linear in `w`, so uniform weights cancel and
  no published result changes; what the old code annihilated was `Σ_α v̇_α` rather than
  `Σ_α w_α v̇_α`, so with the non-uniform weights `examples/bumpontail.jl` produces, momentum and
  energy conservation were lost. The same `w[1]`-for-every-particle substitution was in both
  metriplectic right-hand sides and in its entropy derivative, where `1/length(dS)` stood in for
  `w_α`.

- **The collision frequency `ν` was ignored** by both `Landau` and
  `MetriplecticLenardBernstein`: declared, stored, and never read, so any value other than the
  default `1.0` was silently discarded.

- **The plain Lenard-Bernstein operator was missing its `1/f_s`.** It computed
  `-ν (f_s' + v f_s)`, the collisional *flux*, where the advection coefficient is
  `-ν (f_s'/f_s + v)`. The equilibrium condition is the same either way, so the fixed point was
  right, but particles in the tails were barely advected.

- **Several names used in live code were never imported**, so the lines threw when reached:
  `Spline` in `projections/density.jl` (the derivative branch), `Splines.PeriodicVector` in
  `projections/potential.jl`, and `Integrals` / `HCubatureJL` in `project_Maxwellian`. The first
  and third are gone with the rewrite.

- **`CollisionEntropy` had no working implementation.** It routed a one-dimensional spline
  through a hard-coded two-dimensional quadrature that built `SVector{2}` sample points, took
  `nquad` as a positional default rather than a keyword, and applied `log` unguarded — which is
  why the entropy computations of `scripts/` were commented out. They leave with the rewrite
  recorded under *Removals*: two in scripts it deletes or merges, the third in
  `lenard_bernstein_metriplectic.jl`, which survives with the comments dropped. It now integrates
  on the basis's own Gauß-Legendre grid in any number of velocity dimensions.

- **`Cache`/`CacheType` referred to fields that do not exist** on `Landau`,
  `ConservativeLenardBernstein`, `RescaledConservativeLenardBernstein` and
  `MetriplecticLenardBernstein` (`pdist`/`sdist`, or a stale `clb` binding). Unreachable, since
  `CacheDict`'s parent is a `*Cache` and the `*Cache` methods are the ones that fire, but wrong
  as written. `eltype` is now defined for `LandauCache`, which was making the seeded cache entry
  key on `Any` and never be retrieved.

- **`MLBCache`'s midpoint buffer was hard-coded `Float64`** (`zeros(N)` rather than
  `zeros(T, N)`), truncating the midpoint under any wider element type.

- **Two unused `where {DT}` type parameters** are removed from `GeometricIntegrator` methods,
  and `lenard_bernstein.jl` no longer qualifies names as `GeometricIntegrators.` where
  `Integrators.` is meant.

- **`test/distributions/particle_distribution.jl` was flaky at roughly one run in four**, and had
  never run at all: `runtests.jl` included only the two spline test files. It asserts
  `mean(v) ≈ centre atol = 3.5/sqrt(np)`, which for a uniform distribution of width `w` — whose
  standard error of the mean is `w/sqrt(12 np)` — is about 3.0 standard errors, so each of the
  120 such assertions fails about 0.27 % of the time. Adding the file to the suite also made it
  sensitive to whatever RNG state the preceding testset left behind. Now seeded, so the outcome
  is deterministic and a failure is reproducible. The 3σ tolerance is left as it was; widening it
  would change what the tests assert. Its `using Statistics` also had to be declared in
  `[targets] test`.

- **`Cthulhu` is removed from `[deps]`.** Dead — the only occurrences anywhere were two
  commented-out `using Cthulhu` lines in the two Landau drivers the `scripts/` rewrite recorded
  under *Removals* deletes — with no `[compat]` entry, and it does not precompile against Julia
  1.14-DEV (`UndefVarError: ConstPropResult not defined in Compiler`), which was the sole cause of
  the advisory `nightly` CI job failing. Anyone using it interactively should add it to their own
  environment rather than to the package's dependencies.

- **Three Landau driver scripts contained invalid Julia and had never been runnable.**
  `const landau_rhs!(v̇, v, params) = …` is a syntax error — `const` takes an assignment, not a
  function definition — in `scripts/landau_new.jl`, `scripts/landau_newer.jl` and
  `scripts/landau_profile.jl`. Found by JuliaFormatter, which could not reparse its own output.
  The last of the three also called `collisions_rhs!`, which does not exist. All three are
  among the scripts the rewrite recorded under *Removals* deletes or merges.

- **The singular-system guards missed the `±Inf` half of the failure.** Both
  `compute_coefficients` and `compute_coefficients_rclb` tested `isnan(A₁) || isnan(A₂)`, which a
  vanishing determinant produces only when the numerator vanishes with it. With a nonzero
  numerator the division gives `±Inf`, the guard passed, and non-finite coefficients reached the
  right-hand side. Both now test `isfinite`; the message is unchanged.

- **The Landau vector field did the `O(Q²)` kernel sum before checking that `f_s > 0`.**
  `compute_L!` and `compute_J!` are independent, but the positivity check on the quadrature grid
  lives in `compute_J!`, which ran second — so a non-positive projection threw only after the
  expensive work. They are simply swapped. No results change.

- **Four driver scripts still declared `using QuadGK`** after the dependency was dropped from
  `Project.toml`, so each failed at load in the package environment. Every `quadgk` call site in
  them is commented out, so the import goes rather than the dependency coming back. Three of the
  four — `lenard_bernstein_conservative.jl`, `lenard_bernstein_metriplectic_scaling.jl` and
  `rescaled_lenard_bernstein_conservative.jl` — are among the scripts the rewrite recorded under
  *Removals* deletes or merges; the fourth, `lenard_bernstein_metriplectic.jl`, survives, so
  nothing under `scripts/` names `QuadGK` at all.

### Breaking Changes

- **`[compat]` bounds narrowed since 0.2.1.** Eight entries lost versions between `v0.2.1` and
  this release, so a manifest that resolved against one of the dropped versions has to move with
  them:

  | entry | `v0.2.1` | `0.3.0` |
  |:--|:--|:--|
  | `julia` | `1.8` | `1.11` |
  | `GeometricEquations` | `0.14` | `0.21.5` |
  | `GeometricIntegrators` | `0.13` | `0.18.6` |
  | `HDF5` | `0.15, 0.16, 0.17` | `0.17` |
  | `ParticleMethods` | `0.1` | `0.1.2` |
  | `PoissonSolvers` | `0.3` | `0.6` |
  | `ProgressMeter` | `1` | `1.3.3` |
  | `StaticArrays` | `1` | `1.9.13` |

  The dependencies that left or joined `[deps]` in the same interval have no row. Every name
  `v0.2.1` exported was its own or `Base`'s, so a dependency that left takes no name from a
  caller, and one that joined had no `v0.2.1` range to narrow. The names this release
  re-exports from its dependencies, such as `Spline` and `derivative`, are new exports; the
  `SimpleSplines` bullet of this section maps the `BSplineKit` calls they replace.

- **The metriplectic Lenard–Bernstein solve uses `SimpleSolvers`.** The one live
  `NonlinearSolve.NLsolveJL` call, in `Picard_iterate_over_particles`, is replaced by an
  unaccelerated `SimpleSolvers` Picard solve, so `NonlinearSolve` leaves `[deps]` and
  `SimpleSolvers` joins it at `0.13`; the dead `NonlinearProblem` construction it had supplied a
  name for in `Picard_iterate_Landau_nls!` goes with it. The solve no longer prints `@time` or an
  NLsolve trace, and it throws when it does not converge or meets a non-finite residual, giving
  the residual norm and the iteration count. The convergence test is
  `((x_settled || f_settled) && ‖F‖₂ ≤ abstol + reltol·‖F₀‖) || ‖F‖₂ ≤ abstol`, where
  `NLsolve` used `maximum(abs, F)`; the drivers set `reltol = 1e-50`, so it reduces to
  `‖F‖₂ ≤ abstol`, which is stricter than the old test and can turn a former success into a throw.
  `Picard_iterate_over_particles` now returns the solved velocity vector instead of an NLsolve
  solution object, so a caller that read `.u` or `SciMLBase.successful_retcode` changes, and it
  gains a `maxiters` keyword (default `1000`). The parameters `dv`, `m`, and `β` stay in
  the signature and are ignored. A one-step pin test in
  `test/integration/metriplectic_solve.jl` matches the pre-change result to `3e-16·√N` in `Float64`
  and to `3e-16·√N · eps(Float32)/eps(Float64)` in `Float32`.

- **`[compat] julia` rises from 1.10 to 1.11.** `GeometricBrackets` requires 1.11.

- **`projection_energy` is now `projection_second_moment`.** It returns `Σ_α v_α² f_s(v_α)`, the
  particle-sampled second moment of the spline distribution, with no factor `½`, so it is not an
  energy. The name was not exported; a caller of `VlasovMethods.projection_energy` renames the
  call.

- **The spline machinery is now `SimpleSplines`, and `BSplineKit` is gone.** `src/splines/` —
  `SplineND`, `TwoDSpline`, `NDSpline`, and the `gauss_quad*` / `eval_bfd` /
  `evaluate_der_2d*` / `remap_unit_interval` / `unique_knots` helpers — is deleted, together
  with `src/test.jl`. What replaces it:

  | was | is |
  |:--|:--|
  | `SplineND`, `TwoDSpline` | `SimpleSplines.TensorProductBasis` + `Spline` |
  | one basis shared by every velocity axis | one basis **per axis**, with its own degree, mesh, domain and boundary condition |
  | `cholesky(kron(M, M))`, dense | `KroneckerMass` — `D` one-dimensional solves, never assembled |
  | `L2projection!`, `O(M² n^{2D} n_q^{2D})` | `l2_projection!`, `D` sparse contractions |
  | `BSplineKit.Spline`, `Derivative(1) * fs` | `Spline`, `derivative(fs)` |
  | `BSplineKit.galerkin_projection` + `ldiv!` | `l2_projection!` |
  | `BSplineKit.evaluate_all` + hand-written `mod1` | `evaluate_all!` + `basis_index` |

  `SimpleSplines` is bounded by `[compat] SimpleSplines = "0.3.1"` and resolves from the registry.
  `FastGaussQuadrature` and `QuadGK` are dropped, having no remaining caller.

- **`SplineDistribution`'s boundary-condition argument takes a type, and its default changed
  to `Free()`.** It was `:Dirichlet`. The old symbols `:Dirichlet`, `:Periodic` and `:nothing`
  still map to the spaces they used to select, so no script changes meaning, but an
  unrecognised symbol now throws instead of falling through an `else` branch to the
  unconstrained basis — which is how `:nothing` used to work, and how a typo used to work too.

- **The lumped-mass option is removed.** The trailing `compute_mass_galerkin::Bool` is gone.
  Passing `false` assembled the mass matrix with a trapezoidal rule, which for a B-spline basis
  samples at the knots where `φ_i(t_j) = δ_ij` and therefore produced a **diagonal** matrix —
  a mass-lumped discretisation, not a cheaper assembly of `M_ij = ∫ φ_i φ_j`, and not the one
  either manuscript describes. Three Landau drivers passed `false`. A call with the old flag is
  now a `MethodError` rather than being silently reinterpreted.

- **`VlasovPoisson`'s field follows the particles.** `v_acceleration!` and `s_acceleration!`
  deposited from `model.distribution`, which the integrator never writes, so every step evaluated
  the field of the initial state. They now deposit from the state `z` the integrator steps, so
  the field is that of the current positions. This changes the numerical result of any
  `VlasovPoisson` run.

- **The `Vlasov–Poisson` right-hand side allocates nothing, and adds a buffer type parameter.**
  `VlasovPoisson` now holds a `work` buffer of the width the deposit and the field evaluation
  need — a fifth type parameter `WT` — and the two fields fill it rather than allocating one per
  evaluation. Code that names `VlasovPoisson` with four type parameters stops matching. Because
  the constructor allocates that buffer, a **particle or spline** `VlasovPoisson` on a basis with no
  deposit-buffer method — an `FFTWBasis` or a `FiniteDifferenceBasis` — now throws at
  construction rather than at the first deposit (K19).

- **A particle outside the velocity domain is an error.** It used to be dropped silently in the
  one-dimensional projection and printed a per-particle warning in the two-dimensional one.
  Either way its weight left `f_s` while the particle kept moving, and `f_s` then evaluated to
  zero at its position, making the `f_s'/f_s` of every operator here a division by zero — which
  the Lenard-Bernstein manuscript names in its closing remarks. `projection` now throws, naming
  the count and the domain.

- **A non-positive `f_s` is an error.** An `L²` projection of a particle distribution
  undershoots into negative values where the sampling is thin. The metriplectic operator wrote
  `1 + 0.5*log(f_s^2)`, which is `log|f_s|` — finite, plausible-looking, and wrong: `S = ∫ f
  log f` needs `f > 0`, and where `f_s < 0` the H-theorem *reverses*. The construction turned a
  visible failure into an invisible one and removed the only diagnostic that would have caught
  it. Positivity is now checked wherever a logarithm or a `1/f_s` appears. This is the problem
  the Landau manuscript's commented-out "Positivity-preserving projections" appendix names and
  does not solve.

- **`MaxwellianDistribution` is normalised for the dimension it is called in**,
  `(2π)^{-d/2} exp(-|v|²/2)`. It was fixed at `1/(2π)`, correct only for `d = 2`; in one
  dimension a "normalised" Maxwellian integrated to `0.399`.

- **`test/spline_tests.jl` and `test/spline_basis_tests.jl` are deleted.** They tested only
  `SplineND`, `TwoDSpline` and the helper functions, all of which are gone. The dimension counts
  they encoded per boundary condition — `n+p` clamped, `n` periodic, `n+p-2` Dirichlet — are now
  asserted in `SimpleSplines`, and `test/distributions/spline_distribution.jl` covers the
  `SplineDistribution` level.

- **The guards throw typed exceptions rather than `ErrorException`.** A caller can now tell the
  three failures apart, and a test can assert which one it got. A non-positive `f_s`, and a
  particle outside the velocity domain, throw `DomainError`; a singular conservative-coefficient
  system throws `ArgumentError`. Nine sites across `landau.jl`, `collision_entropy.jl`,
  `projections/distribution.jl` and the three Lenard-Bernstein models. Code catching
  `ErrorException` around a projection or an entropy needs updating.

- **`Picard_iterate_Landau_nls!` no longer takes `n`.** The argument was threaded into
  `params.n` and read by nothing once the quadrature became the basis's own; the drivers passed
  it under the comment `n = 1 # number of quadrature nodes`, which named a quantity that no
  longer exists. The parameter is dropped rather than kept as an ignored placeholder.

- **`SplineDistribution`'s `domain` argument is typed `Union{Tuple, AbstractVector}`.** Left
  untyped it made every array-valued domain an ambiguous call against the low-level
  `SplineDistribution(xdim, vdim, basis, quadrature, coefficients)` constructor, so
  `SplineDistribution(1, 1, 41, 4, [-10.0, 10.0])` was a `MethodError` — while the docstring
  reads `domain` only through `first`/`last`, so a vector or a range is the natural thing to
  pass. All three forms now work and agree.

- **`:Natural` is not a boundary-condition symbol.** It belonged to the deleted `SplineND` API,
  never to `SplineDistribution`, and the migration mapped it to `Free()` — while the exported
  `Natural` type means something else, giving a different spline space (23 basis functions and
  polynomial reproduction 3, against 21 and 1). Passing it is now an `ArgumentError`. Nothing
  in `src/`, `test/` or `scripts/` used it.

- **`PoissonSolvers` 0.4 is now required**, and 0.3 no longer works. Its spline backend moved to
  `SimpleSplines` as well, so one spline library is loaded where two were. Three consequences
  here: the potential's derivative is `ϕ(x, 1)` rather than `ϕ(x, Derivative(1))`, the basis and
  coefficients are reached with `basis(p)` and `coefficients(p)` rather than `p.basis` and
  `p.coefficients`, and `Potential`'s first type parameter is the solution type rather than the
  basis type.

- **`SimpleSplines` is resolved from the registry.** Its 0.1.0 is registered, so the `[sources]`
  table that existed to support it is gone. This removes the `[sources]` table that RegistryCI
  rejects outright. This covers the `CHANGELOG.md` half of `KNOWN_ISSUES.md` K33: the sentence
  that told a reader the dependencies without a `[compat]` bound were recorded in a section this
  file does not have is gone.

- **`DiffEqIntegrator` and the `DifferentialEquations` paths it ran are gone.**
  `DifferentialEquations` was never imported — `src/VlasovMethods.jl` carried its `import` only as
  a comment — so every `DifferentialEquations.ODEProblem` and `DifferentialEquations.solve` call
  threw `UndefVarError` when reached. The exported type, its `run!` and `run` methods, the file
  `src/methods/diffeq_integrator.jl`, and the `DiffEqIntegrator` constructor methods for
  `LenardBernstein{1,1}` and `ConservativeLenardBernstein{1,1}` are deleted. The one script that
  called the deleted constructor, `scripts/lenard_bernstein.jl`, was rewritten against
  `GeometricIntegrator` in the same release; the rewrite is recorded under *Removals*.

- **`run` is no longer exported.** Its only method was in the deleted `DiffEqIntegrator`
  type; removing the export keeps `names(VlasovMethods)` from listing `Base.run`. The one live
  call, in `scripts/lenard_bernstein.jl`, is rewritten under *Removals* onto `run!`.

- **`LB_rhs` is no longer exported.** It is still defined, so a caller that reached it through
  `using VlasovMethods` writes `VlasovMethods.LB_rhs`. The collision operators are built with
  `LB_rhs_GI!`, which the `GeometricIntegrator` constructors name, so no run changes.

- **`CLB_rhs` is no longer exported.** The same, under the conservative model:
  `VlasovMethods.CLB_rhs`, and `CLB_rhs_GI!` is what the constructors name.

- **The `Vlasov–Poisson` acceleration pair carries its model instead of reading it from the
  parameters.** `v_acceleration!` and `s_acceleration!` are replaced by the callable structs
  `VAcceleration` and `SAcceleration`, built as `VAcceleration(model)` and called with the
  arguments the two functions took; neither is exported, and `SplittingMethod` and
  `sodeensemble` are the two places in `src/` that build them. The model, its potential and its
  work buffer leave the problem's parameters, which now hold the weights of the deposit alone;
  `SplittingMethod` passes `(w = model.distribution.particles.w,)`, the live view of the
  model's own weights, so its trajectories are unchanged, bit-identical in `Float64` and
  `Float32`. `update_potential!(model, z)` becomes
  `update_potential!(model, z, w)`, whose `w` is the first row of weights the deposit reads. A
  caller of the two old names, or of the two-argument `update_potential!`, builds
  `VAcceleration(model)` or `SAcceleration(model)` once and calls it, or passes the weights.

### Removals

- **Four `scripts/` drivers are deleted and four merge into a survivor.** The fifteen `.jl` files
  the rewrite triaged under `scripts/` become eight — seven drivers and one shared parser — beside
  `electric_field_timing.jl`, which the rewrite does not touch. `bump_on_tail.jl` goes:
  `using VlasovMethods.BumpOnTail` names a module that does not exist and six further names are
  absent, and nothing under `scripts/` reproduces the bump-on-tail set. `charged_particles.jl`
  goes: it never loads VlasovMethods and calls an API `GeometricIntegrators` 0.18 lacks.
  `landau_new.jl` and `landau_newer.jl` go: each meets the positivity guard of K8 at step 0, so
  no Landau time-stepping run gets past it at any parameters tried, and one solver step lives in
  `test/integration/landau_solver.jl`. `landau_profile.jl` merges into `profile.jl` as its
  `--model landau`, `lenard_bernstein_conservative.jl` and
  `rescaled_lenard_bernstein_conservative.jl` merge into `lenard_bernstein.jl` as two further
  `--model` values, and `lenard_bernstein_metriplectic_scaling.jl` merges into
  `lenard_bernstein_metriplectic.jl` as its `--npart` list. This covers `KNOWN_ISSUES.md` K20,
  K22 and K37, which leave the file.

- **Five dead `src/` files are deleted.** `vlasov_poisson.jl`, `electric_field.jl` and
  `visualisation.jl` were included by nothing and had only commented-out `include` and `export`
  lines; `methods/lbm_solver.jl` was included by nothing and duplicated the `IM_rule!` method
  of `src/methods/Landau_solver.jl` (same signature and body); `examples/twostream.jl` was
  included but held a newline and no code. The `include` and `export` lines that named them in
  `src/VlasovMethods.jl` go with them, as does the commented `# include("sampling.jl")` and
  `# export` block at the end of that file. The `@safetestset "Electric Fields"` line of
  `test/runtests.jl` goes too, since its `test/electric_field.jl` covered the deleted source. A
  sixth orphan the audit named, `src/hdf5.jl`, exists in no commit, so there is nothing to
  delete. This covers `KNOWN_ISSUES.md` K12, which leaves the file.

- **`lorentz_force!` is deleted.** It evaluated the field through `update_potential!`, which
  projects `model.distribution` and never the stepped `z`, so the self-consistent field stayed
  frozen at its initial value. No code called it.

- **`CLB_rhs!` is deleted.** Deleting the `DiffEqIntegrator` constructors left it with no caller,
  and its body duplicated `CLB_rhs_GI!`; its sign-convention docstring moves to `CLB_rhs_GI!`.

- **The dead `IM_rule!` and the dead untyped `f!` are deleted.** Both lived in
  `src/methods/Landau_solver.jl` with no caller: `IM_rule!` is reached only from commented-out
  code, and the untyped `f!` duplicates the typed `f!` of the metriplectic model, which every
  call site dispatches to. This covers `KNOWN_ISSUES.md` K25 and K39, which leave the file.

- **`Distances` leaves `[deps]`.** Its one use, `euclidean` in the two residual prints of
  `Picard_iterate_Landau_nls!`, becomes `norm`, which `LinearAlgebra` already provides; the
  printed residual can differ in its last digits, from rounding alone.

### New Features

- **Every `scripts/` driver that writes files reads its output directories from the command line.**
  A new `scripts/options.jl` is the shared argument parser, and `electric_field_timing.jl` does
  not include it: that driver writes no file and takes one positional argument, the name of the
  path (`reduced` or `deim`) its cold subprocess times. The parser accepts `--runs-dir` and
  `--results-dir`, defaulting to `runs/` and `results/` at the repository root, creates both, and
  rejects an unrecognised flag, or one given twice, with an `ArgumentError` rather than ignoring
  it. Each such driver writes its numbers under `--runs-dir` and a figure or a report under
  `--results-dir`, so a run at the defaults adds no untracked path and `git status --short` is
  unchanged. The first run creates both ignored directories; `/runs` and `/results` join
  `.gitignore`. The surviving drivers draw with CairoMakie, and `scripts/Project.toml` loses
  `Plots`, `LaTeXStrings`, `GLMakie`, `ParticleMethods`, `SciMLBase`, `TerminalLoggers` and
  `Logging` and gains `CairoMakie`. Their defaults are measured to run: `lenard_bernstein.jl`
  steps `dt = 1e-2` over `t ∈ [0, 1]` for all three of its models, where the `dt = 0.1` over
  `t ∈ [0, 10]` it carried fails for every one of them, and `lenard_bernstein_metriplectic.jl`
  starts from the cell-centred lattice on `[-2, 2]`, which keeps the projection positive where
  the shifted double Maxwellian on `[-10, 10]` did not. `lenard_bernstein.jl` builds all three
  models on a `Free()` basis, the one condition under which the spline moments equal the
  particles'; `profile.jl --model clb` uses `Free()` too, and its default is one step
  (`--final-time 1e-3`, equal to `--tstep`).

- **The grid 1D1V Vlasov–Poisson scheme.** `VlasovPoisson(dist::GridDistribution,
  potential::Potential)` is a new method of the exported constructor, and
  `VlasovMethods.GeometricIntegrator(model, tspan, tstep, method = Integrators.ImplicitMidpoint())` steps it.
  The state is `vec(dist.values)` and the right-hand side is GeometricBrackets' Arakawa bracket,
  `∂ₜf = −[f, v²/2 + ϕ]` with `ϕ` the potential's own solve, so the scheme holds the discrete
  Hamiltonian `hx·hv·Σ f v²/2 + (hx/2)·Σ ρᵢϕᵢ` to round-off, and the `L¹` norm `hx·hv·Σ|f|` to
  round-off plus twice the negative mass it accumulates, over a horizon long enough to distinguish
  that from a passing tolerance.

  - The field is solved once, at construction, as the `nx × nx` Green's matrix of the potential's
    backend: `ϕ = Gρ` for `ρᵢ = hv·Σⱼ f_ij`, which makes `∂H/∂f = hx·hv·h` exact. `G` is stored in
    `VlasovPoisson`'s `work` field, whose type parameter `WT` widens from `AbstractVector` to
    `AbstractArray`: `work` is the deposit buffer of a particle distribution and this matrix for a
    grid one. Code that requires `work` to be a vector stops matching.
  - The constructor throws `ArgumentError` unless the potential's solver is a `PoissonSolverFFT`
    or a `PoissonSolverMatrixFree` — on a spline basis the density at the nodes is not a Galerkin
    load vector — `DimensionMismatch` unless it has one degree of freedom per `x`-node, and
    `ArgumentError` unless its `x`-grid is the distribution's.
  - The scheme is **periodic in `v`** as well as in `x`: Arakawa's stencil conserves at a boundary
    only where `h` is constant along it, and `h = v²/2 + ϕ(x)` is not constant on `v = v_b`. A run
    is valid only while `f` vanishes to `eps(T)·maximum(f)` at both ends of the velocity range,
    which the docstrings state and the tests assert at every step.
  - `run!(::GeometricIntegrator, h5file)` works with the grid model. At the end it writes the
    final state back into the model's distribution: the velocities of a `ParticleDistribution`,
    the row the particle models step, with the positions left as they were, and
    `distribution.values`, reshaped, for a `GridDistribution`.
  - `GeometricIntegrator` is a `VlasovMethod` and no longer a `ParticleMethod`, because it steps
    the grid model too. Code that dispatches on `ParticleMethod` no longer reaches it.
  - `scripts/landau_damping_1d1v.jl` fits the linear Landau damping rate to the peaks of
    `|E₁(t)|` and reproduces the textbook `γ ≈ −0.1533` for `k = 0.5` and unit thermal velocity.
    Run with `julia --project=scripts scripts/landau_damping_1d1v.jl`, it measures
    `γ = −0.153534` at `nv = 1025`, `dt = 0.05` and `γ = −0.153474` at `nv = 2049`, `dt = 0.025`
    — an error of `2.3e-4` and a change of `6.0e-5` — and requires the first to be within
    `1.5e-3` of `−0.1533` and the two to agree to `1.5e-4`. That second requirement is the reason
    the 1% tolerance is defensible, and `nv = 513` fails it.

- **`Snapshots`, the snapshots of a parameter sweep, and the two reduced bases built from them:
  `particle_basis` and `field_basis`.** `Snapshots{T}` holds the positions `X`, the velocities
  `V`, the accelerations `A`, the potential `Φ` and the diagnostics `W`, `K` and `M` of a sweep on
  a `ParameterSpace`, with `X`, `V` and `A` of size `(nd, nₚ, nₛ, nparam)` and `Φ` of size
  `(nh, nₛ, nparam)`. `Snapshots(particles, poisson, nₛ, paramspace)` reads `nd` and `nₚ` from the
  particle list and `nh` from its Poisson solver, so a 2D particle list gives `size(X, 1) == 2`,
  and throws an `ArgumentError` when `v` holds a different component count than `x`, which the
  cotangent lift cannot pair. `Snapshots(T, nd, nₚ, nh, nₛ, paramspace)` is the zero array form, for
  a sweep of a model with no potential; with `nh = 0` its empty `Φ` round-trips through HDF5.
  The inner constructor takes plain `Array`s only: a view or an `OffsetArray` throws a `MethodError`.
  `==` and `isequal` compare all eight fields, `paramspace` included, and `hash` agrees with them.
  `h5save` and `h5load` write and read the eight fields under the keys `X`, `V`, `A`, `Φ`, `W`,
  `K` and `M` and the `parameterspace` group, through the generics of `ReducedComplexityModeling`,
  which take an open file or a file path. `particle_basis(algorithm, s; parameters, …)` reduces the
  stacked `[Q; P]` of `X` and `V` with any of the five `ReducedBasisMethods` tags, and
  `field_basis(algorithm, s; …)` reduces `A` with one of the two POD tags. The tags are
  `ReducedBasisMethods`' and VlasovMethods does not export them. Both pass the `ParameterSpace` and
  every keyword other than `parameters`, such as `k` or `tolerance`, to `ReducedBasis` unchanged.
  A snapshot matrix is the `(nd·nₚ) × (nₛ·nparam)` reshape of the four-dimensional array, so its column
  `(p−1)·nₛ + t` is `vec(X[:, :, t, p])`. The reduced-basis driver this replaces reshaped to
  `(nₚ, nₛ·nparam)` — the layout of `nd == 1` alone — and fed the acceleration to the field basis
  through that same particle-shaped reshape, so a sweep of a particle list with two position
  components threw a `DimensionMismatch` instead of reducing. `Φ` loses the component axis of that
  layout, which held the filled first row and the zeros of `nd − 1` more.

- **`VlasovWithExternalFields`, one species in an external electromagnetic field, and the
  `ElectromagneticFields` extension that supplies such a field.** `VlasovWithExternalFields`,
  `UniformField`, `electric_field` and `magnetic_field` are exported.

  - The model holds the particles of a `ParticleDistribution{T,3,3}` and the field they move in,
    with `charge` and `mass` keywords stored as `T`; the two-argument constructor throws an
    `ArgumentError` unless the converted mass is positive. `SplittingMethod(model, tspan, tstep)`
    integrates it: a Strang splitting of the drift `ẋ = v` and the Lorentz force
    `v̇ = (q/m)(E + v×B)`, whose rotational step is a Boris push, so a constant magnetic field
    moves a particle along the analytic gyro-orbit to second order and holds `½|v|²` to round-off.
  - An empty particle list is a **vacuum run**, and the constructor does not warn: the model, its
    `SplittingMethod` and `run!` work over the empty state. This needs `GeometricBase` 0.15.1,
    whose `State` keeps the vector field of an empty state variable. `GeometricBase` is a direct
    dependency, and `[compat]` bounds it at `0.15.1`, so a `GeometricBase` 0.15.0 does not resolve
    with this version.
  - `electric_field(field, t, x)` and `magnetic_field(field, t, x)` are the field interface, each
    returning an `SVector{3,T}` in Cartesian components, with `T` the element type of `x`. There
    is no abstract field type and no fallback method: a field defines one method of each.
  - `UniformField(E, B)` is the field type this package ships, constant in `x` and in `t`.
  - `ElectromagneticFields` is a **weak** dependency. The extension
    `VlasovMethodsElectromagneticFieldsExt` adds the two methods for a `FieldFunctions` of a
    Cartesian chart, so `FieldFunctions(ABCEquilibrium(a, b, c))` goes to the constructor as it
    is. It is confined to Cartesian charts by dispatch — `B♯` and `E♯` are the Cartesian
    components only where the chart is the identity map — so a curvilinear field raises its
    `MethodError` at the first kick. `[compat]` is `ElectromagneticFields = "0.9.1"`, the first
    release on `GeometricBase` 0.15.

- **`GridDistribution`, the distribution function on a 1D1V phase-space grid.** It is a third
  `DistributionFunction{DT, 1, 1}`, beside `ParticleDistribution` and `SplineDistribution`, and
  both `GridDistribution` and `velocity_moments` are exported.

  - It stores node values as an `nx × nv` matrix, in the column-major order `_apply_∫dv!` uses.
    The `x`-grid is uniform and periodic, and its right end is not stored. The `v`-grid is
    uniform and bounded, and both of its ends are nodes.
  - `d(x, v)` interpolates bilinearly. It is periodic in `x` and zero outside the `v`-range.
  - `velocity_moments(dist)` returns `(density, momentum, energy)` at each `x`-node, by the
    rectangle rule of `_apply_∫dv!`, `_apply_∫vdv!` and `_apply_∫v²dv!`. `energy` is the
    kinetic energy density `½ ∫ v² f dv`. The rule is exact up to
    `hv/2` times the two end values, so it is first order where `f` does not vanish there.
  - `xdim` and `vdim`, unexported, are defined once on `DistributionFunction`, so the spline
    distribution answers them too. It had neither.

  The tests show that the grid moments of a Maxwellian that vanishes at the ends of the range
  agree with the spline's L²-projected moments to `1e-12`. Bilinear evaluation is second order.
  On a truncated range the moments are first order, and second order once the end term is
  subtracted.

- **The reduced phase-space tensors and velocity moments, imported from ReducedBasisMethods.**
  Every function and struct body is byte-identical to its source, except
  `src/gridbased/collisions.jl`, whose working form is described under *Bug Fixes* above, and
  the three tensors of `src/gridbased/reduced_tensors.jl`, described below.
  Three files arrive under `src/gridbased/`:

  - `reduced_tensors.jl` — `PotentialReducedTensor`, `VelocityReducedMatrix` and
    `FullyReducedTensor`, described in the entry for the three reduced grid tensors below.
  - `moments.jl` — `_apply_∫dv!` and its transpose, the weighted pair `_apply_∫dv_μ!` /
    `_apply_∫dvᵀ_μ!`, and the first and second moments `_apply_∫vdv!` and `_apply_∫v²dv!`.
    Only `_apply_∫dv!` is exported, as before. The Laplace and nullspace stencils that shared
    the source file went to `PoissonSolvers` instead.
  - `collisions.jl` — `CollisionTensor`, `QuadraticCollisions`, `ReducedCollisionTensor` and
    the two `_get_MC̃_*` assemblers. ReducedBasisMethods never included this file, so none of
    it was reachable there. It **is** included here, and these five names are defined in the
    module; the run-time faults they arrived with are repaired under *Bug Fixes* above.

  New dependencies: `GeometricBrackets`, for `Arakawa`, which `bracket_tensor` takes, and for
  `poisson_apply`; `MultiIndexArrays`, for `multiindex`, `linearindex`, `GridTensor`,
  `MultiIndexAxis` and `MultiIndexLazyArray`; and `ReducedBasisMethods`, for the `ReducedTensor`
  the three tensors are built on.

- **The three reduced grid tensors, on `ReducedBasisMethods`' `ReducedTensor`.** Each of
  `PotentialReducedTensor`, `VelocityReducedMatrix` and `FullyReducedTensor` takes a bracket's
  rank-3 `MultiIndexArrays.GridTensor`, which `bracket_tensor` builds from an `Arakawa` bracket on
  that bracket's own grid, and the projections of its first two indices.
  `PotentialReducedTensor` is the only struct, a lazy `AbstractArray{DT, 3}`;
  `VelocityReducedMatrix` and `FullyReducedTensor` are functions over it.
  `VelocityReducedMatrix` returns `view(prt, :, :, 1)` of the `PotentialReducedTensor` whose
  one-column projection carries `v²[n₂] / 2` for each node, and `FullyReducedTensor` returns the
  `PotentialReducedTensor` whose projection has the row `Px[n₁, :]` for each node. Each builds
  `ReducedTensor(tensor, Pi, Pj)` from them first, so that its checks on the rows, on the element
  types and on the stencil width run once and live in one place. With `R` that reduced tensor and
  `(n₁, n₂)` the grid indices of the node `K`, `PotentialReducedTensor[i, j, k] = ∑_K R[i, j, K]
  · Pk[K, k]` projects the third index onto a basis of `size(Pk, 2)` modes over the `N` nodes,
  `FullyReducedTensor[i, j, k] = ∑_K R[i, j, K] · Px[n₁, k]` projects it onto the potential's
  modes at the node's `x` index, and `VelocityReducedMatrix[i, j] = ∑_K R[i, j, K] · v²[n₂] / 2`
  contracts it with the squared velocity nodes. `Px` has one row per `x` node and not one per
  phase-space node, and `v²` has one entry per velocity node, so it holds the `nv` squared
  velocity nodes `dist.v .^ 2` and not one entry per grid node; the `½` is written `/ 2`, so a
  `Float32` sum stays in `Float32`. `FullyReducedTensor` is constructed from the `x`-node
  projection `Px` (K3). `getindex` and materialisation into a preallocated output (`copyto!`)
  allocate 0 bytes for all three. `PotentialReducedTensor` defines no `size` or `axes` past its
  own rank, so `size(rt, d)` and `axes(rt, d)` answer as `AbstractArray` does, and the view of
  `VelocityReducedMatrix` answers through `SubArray` (K15). No `Base.materialize` method exists:
  `collect` and `Array` materialise them (K16). All three are exported; `ReducedTensor` is not,
  and stays `ReducedBasisMethods`' type. A grid mismatch cannot arise through `bracket_tensor`,
  which reads the grid from its bracket (K17). A tensor written by hand is assumed to be on its
  bracket's grid, as the docstrings state.

- **`scripts/verify_conservation.jl`** measures the two conservation claims of the manuscripts
  and separates them, because they are not the same claim and the obvious reading is wrong.
  The particle sums `Σ w v̇` and `Σ w v v̇` vanish at round-off on **every** boundary condition,
  since `A₁` and `A₂` are solved from exactly those constraints. What the span requirement of
  `main.tex:226` controls is the *other* claim, `∫ vᵏ f_s dv = Σ w v^k`: measured on a cubic
  basis over `[-8,8]`, `Free()` reproduces `1`, `v`, `v²` to `3e-14`, `Periodic()` gets `v`
  wrong by `1.2` and `v²` by `0.12`, and `Dirichlet()` gets even the constant wrong by `4e-2`.
  So the boundary condition decides whether `f_s` has the moments the particles do, and hence
  whether the entropy and the H-theorem refer to the distribution being evolved.

- **`polynomial_reproduction`** is re-exported from `SimpleSplines`, and
  `check_conservation_basis` turns it into an assertion. `ConservativeLenardBernstein` warns
  once when built on a basis that cannot reproduce `v` and `v²`.

- **`project_function`** projects any function onto a distribution's basis, and
  **`project_Maxwellian`** now works in any number of velocity dimensions. It previously existed
  only for `VD == 2` and called `Integrals.solve` with `HCubatureJL`, neither of which was
  imported, so it raised `UndefVarError` whenever it was reached.

- **`L` is now checked against the double sum it rearranges.** `compute_L!` expands the two
  gradient differences of `eq:discrete-landau-matrix` into four terms and folds them in pairs
  using the symmetry of `U`. The suite previously asserted only that `L` was finite and
  symmetric, both of which survive a wrong folding; it now also evaluates the defining
  `O(Q²M²)` sum directly on a deliberately tiny basis (`M = 16`, `Q = 36`) and compares. This
  is what makes the identity claim in the docstring a verified one.

- **A deposition allocation test.** `test/distributions/spline_distribution.jl` asserts that the
  cost of `projection` is independent of the particle count, so a boxed closure in `_deposit!`
  cannot come back unnoticed — nothing else in the suite would see it, since the results stay
  correct and only the run time changes. Guarded on `--check-bounds=auto`, because `Pkg.test()`'s
  default `=yes` inflates allocation counts and would make the ceiling meaningless.

- **`sodeensemble`, the training data of a `Vlasov–Poisson` model as an `EnsembleProblem`.** It
  is exported. `sodeensemble(model, members, tspan, tstep)` takes one `ParticleDistribution` per
  member and returns a `GeometricEquations.SODEEnsemble`, which
  `GeometricIntegrators.integrate(ens, Strang())` solves into one
  `GeometricSolutions.EnsembleSolution`.

  - Each member keeps its own initial condition `(q = copy(m.particles.z),)` and its own weights
    `(w = copy(m.particles.w),)`, which are what the deposit reads: an importance-sampled draw
    gives each member different ones, so weights held in the shared model would be wrong for
    every member but one. They are copied, so a later change to a member's distribution does not
    reach the problem. A member whose weights and state name different particle counts throws an
    `ArgumentError`, and so does an empty member list. A member of another element type than the
    model throws a `MethodError`.
  - The problem carries the Hamiltonian
    `h(t, q, w) = ½Σᵢ wᵢvᵢ² + ½∫(∂ₓϕ)²dx` as its invariant, so `invariants(ens)` is a `NamedTuple`
    and not `NullInvariants()`. `hashamiltonian` stays `false`, the equation being an `SODE`. The
    field term is the Gauss quadrature of `(∂ₓϕ)²` at the quadrature points of the potential's
    basis, tabulated once in the `VlasovHamiltonian` constructor, so a call allocates nothing. Every
    term of that sum is non-negative, so the sum keeps the relative accuracy of its terms.
  - The weights alone are what HDF5 can store, so the solution round-trips with
    `GeometricBase.h5save` and `h5load` against the same problem, per-member parameters
    included. Their `EnsembleSolution` methods come from the HDF5 extension of
    `GeometricSolutions` 0.6.6, so `GeometricSolutions` joins
    `test/Project.toml` as a test-only dependency. `GeometricBase` is already a dependency of the
    package; `test/Project.toml` lists it so that the test can load `h5save` and `h5load` from it.
    Nothing in `src/` calls `GeometricSolutions`.

- **`plot_distribution` and `plot_particles` are exported and drawn by a CairoMakie package
  extension.** Their methods live in `ext/VlasovMethodsMakieExt.jl`, which loads with `CairoMakie`;
  `src/plotting.jl` declares the two names and documents them. `plot_distribution(dist::GridDistribution)`
  draws `dist.values` as one heatmap on the grid's own nodes, untransposed.
  `plot_distribution(dist::ParticleDistribution{T,1,1}; xdomain, vdomain, nx = 100, nv = 100)` draws
  the weighted particle histogram: each cell holds its summed weight divided by `hx·hv`, `x` is
  wrapped into the periodic `xdomain`, and a particle whose `v` lies outside `[va, vb)`, or whose
  `x` is not finite, is dropped rather than clamped into an end cell.
  `plot_particles(dist::ParticleDistribution{T,1,1}; xdomain, vdomain)` draws the wrapped `x` against
  `v`, with the axis limits set to the two domains. Both particle methods throw `ArgumentError` on a
  distribution with no particles. `CairoMakie` is a weak dependency, so the package installs and
  loads with no Makie; without the extension loaded, each name has no methods, and calling it throws
  `MethodError`. `[compat] CairoMakie` is `"0.15"`, the only version the extension is tested
  against.

- **`ElectricField`, the electric field of a particle Vlasov–Poisson problem, and `PoissonField`,
  the field of a `PoissonSolvers.Potential`.** Both are exported. `ElectricField` is the interface
  a reduced field lifts into. `update!(f, x, w, t)` deposits the positions `x` with the weights
  `w` and re-solves the potential; `efield!(f, e, x)` writes ``E(x) = -\partial_x\phi(x)`` at each
  position into `e`. The call forms are `f(e, x, w, t)` (both steps), `f(e, x)` (`efield!` alone)
  and `f(x, w, t)` (both steps, into an `e` the call allocates). `update!` and `efield!` are not
  exported; reach them as `VlasovMethods.update!` and `VlasovMethods.efield!`. `PoissonField`
  implements the interface on a B-spline potential, and its `update!` and `efield!` are
  type-stable and allocation-free in `Float64` and `Float32`. `energy(f)`, the field energy
  ``\tfrac12\int(\partial_x\phi)^2\,\mathrm{d}x``, is allocation-free too.

- **`ReducedElectricField` and `DEIMElectricField`, the reduced electric field and its hyper-reduced
  counterpart.** Both are exported. `ReducedElectricField(field, Ψ, X)` lifts the reduced
  coordinates `X` by `Ψ`, deposits and solves, evaluates the field at every lifted position, and
  projects back by `Ψ'`. At full basis size, lifted back by `Ψ`, it equals the full-order field to
  `√eps(T)`, the only size at which the two must agree exactly. `DEIMElectricField(field, Ψₓ, Ψₑ,
  p, X)` is the DEIM path. `p` holds the DEIM row indices of the field basis `Ψₑ`, from
  `ReducedBasisMethods.get_DEIM_indices`, and the field is lifted by `Ψₓ[p, :]` and projected by
  `ΨₓᵀΨₑ Ψₑ[p, :]⁻¹`, so no dense `n × kₑ` matrix `Πₑ` is formed. With `Πₑ = I[:, p]`, the path is
  ``E = \Psi_x^T \Psi_e (\Pi_e^T \Psi_e)^{-1} E(\Pi_e^T \Psi_x X)``, with `X` the reduced
  coordinates: the field is evaluated at the `kₑ` interpolation points `p` rather than at every
  particle. It agrees with the reduced path to the DEIM error bound of
  `ReducedBasisMethods.get_DEIM_interpolation_matrix`, and it is measurably cheaper: `0.86 ms`
  against `2.12 ms` per field evaluation at 5·10⁴ particles and `k = 20` (measured by
  `scripts/electric_field_timing.jl`). Both are type-stable and allocation-free in `Float64` and
  `Float32`, and their buffers follow the element types of the bases and of the coordinates. The
  three-argument constructor accepts a `Matrix` basis. Interpolation points are chosen by the
  `max|r|` selection of `ReducedBasisMethods` 0.2, so `ΠₑᵀΨₑ` stays nonsingular when a column's
  largest entry is negative. `DEIMElectricField(field, Ψₓ, Ψₑ, Πₑ, X)` takes the matrix of
  `get_DEIM_interpolation_matrix` instead of `p`, reads the row of each unit column, and calls the
  index form; the two give bit-identical fields. The `[compat]` floor of `ReducedBasisMethods` is
  `0.2.1`, the first release that exports `get_DEIM_indices`, the function that produces `p`.

- **`reduced_integrate_vp`, the reduced particle march of the analytic quadratic model, with the
  χ-scaled timestep; `AnalyticHamiltonian`, its Hamiltonian in the forms of
  `ReducedBasisMethods.reduced_ode` and `reduced_pode`; and `lift_solution`, which lifts one of
  their solutions back to `(q, p)`.** All five of `reduced_integrate_vp`, `IntegratorParameters`,
  `ReducedIntegratorCache`, `AnalyticHamiltonian` and `lift_solution` are exported.

  `reduced_integrate_vp(P₀, Ψ, params, efield, SS, IP, IC, p)` advances the reduced state of a
  `ParticleList` — `Ψ'·vec(P₀.x)` and `Ψ'·vec(P₀.v)` — `IP.nₜ` steps of `IP.dt` by a leapfrog: half
  an advection, the reduced acceleration of a `ReducedElectricField` at the new position, and
  the second half advection. The step is `Δt = IP.dt·T(params.χ)`, and the times handed to the
  field are unscaled: the kick of step `it` is at its midpoint `(it - ½)·IP.dt`, and a save of
  step `it` is at `it·IP.dt`. `χ` scales the timestep and nothing else; it is converted to the
  march's element type before the product, so a `Float32` march with a `Float64` `χ` steps in
  `Float32`. For a time-independent field, `(dt, χ = 2)` equals `(2dt, χ = 1)` state for state.
  The initial state is saved at `zero(T)` and then every `nsave = nₜ/(nₛ - 1)`-th step, which is
  10001 states for `nₜ = 10^7` and `nₛ = 10001`. The constructor of `IntegratorParameters`
  refuses, with an `ArgumentError`, `nₜ < 1`; `nₛ < 2`; and an `nₛ - 1` that does not divide
  `nₜ`. The HDF5 constructor applies the same checks to the stored counts. The march refuses,
  before the loop, snapshots that do not hold `nₛ` saved times; a component count other than one,
  which the scalar momentum `M = dot(w, v)` needs; a basis with a zero column count or more columns
  than rows; and a `χ` that is not `> 0`, which refuses `NaN` too. `params` without a `χ`
  raises the `NamedTuple`'s own error: there is no default. The step and the save are internal,
  type-stable and allocation-free.

  `AnalyticHamiltonian(β)` is `½|p|² + ½β²|q|²` for `x = [q; p]`. Called as `∇H!(g, t, x, params)`
  it writes the gradient whose first block is `β²q` and second `p` — in the argument order
  `reduced_ode` and `reduced_pode` call, and under a name that is not RBM's `hamiltonian_gradient!`
  — and called as `h(t, x, params)` it returns the value. It accepts any element type, which the
  Lobatto IIIA–IIIB(2) run of the PODE form needs: Newton's `JacobianAutodiff` passes it
  `ForwardDiff.Dual` states. `lift_solution(b, sol)` returns the two blocks of
  `lift(b, [sol.q; sol.p])`, each of `N` rows and one column per stored time; for a cotangent lift
  those blocks are `Φ*sol.q` and `Φ*sol.p`, and a complex SVD mixes the two solution halves.

  The march and the reduced forms are tested at `T = 1000` in the new `slow` group: the leapfrog at
  `k = 20` on the analytic model against its closed form, and the PODE form — PSD cotangent, `k =
  20`, Lobatto IIIA–IIIB(2) — which holds the Hamiltonian to `3.6e-7` over the horizon. The ODE
  form — POD, `k = 5`, RK4 — runs beside it, and its separation from the bound is logged, not
  asserted: its drift is round-off, so whether and when it leaves the bound depends on the
  platform. `src/particles/time_marching.jl`, which had
  never loaded, now does: its dead `PoissonSolvers` import and its two unused `LinearAlgebra` names
  go, it is included after `particles/electric_field.jl`, and the march decides its saves on the
  step index, where the file it replaces tested a counter it advanced only on a save, which wrote
  state 0 and nothing after it for `nsave ≥ 2`. `KNOWN_ISSUES.md` K1 then covers
  `src/particles/poisson.jl` alone.

### Documentation

- **The manual gains a page on projecting between the three representations of the distribution
  function.** `docs/src/projections.md` is the map of the directions between
  `ParticleDistribution`, `SplineDistribution` and `GridDistribution`: every direction that a
  method implements runs as an executed `@example` block, so the page fails its own build when a
  call drifts from the API, and every direction that no method implements is named as absent
  rather than left out. Deposition is the worked example of `test/projections/projections.jl` —
  the same million particles, seed, sampler and tolerance — and it ends in a CairoMakie figure of
  the particle histogram, the projected density and the analytic density on one axis. The page
  names `spline → particles` as absent, and K54 records why. `docs/Project.toml` gains CairoMakie,
  PoissonSolvers, SimpleSplines and Random, and a `[sources]` entry so that the examples run
  against the checkout instead of the registered package. The build warns that the navbar carries
  no repository link, which K55 records.

### Internal

- **`KNOWN_ISSUES.md` K1 covers the two files of `src/particles/` that stay out of the module.**
  `src/particles/snapshots.jl` is included now, and its `ParameterSpace` binding comes from
  `ReducedComplexityModeling`, so the clause that named both leaves the entry; the comment above
  the new `include` in `src/VlasovMethods.jl` names what remains. `src/particles/electric_field.jl`
  and `src/electric_field.jl` are included now as well, so K1 covers `poisson.jl` and
  `time_marching.jl` alone.

- **The `ProgressMeter` compat floor rises to `1.3.3`.** The CairoMakie test dependency brings in
  TiffImages, whose 0.10 releases require `ProgressMeter` 1.3.3 or later, and the Downgrade job
  resolves every floor to its oldest admissible version: with `ProgressMeter = "1"` it reports
  `Unsatisfiable requirements detected for package TiffImages` and runs no test.

- **The `MultiIndexArrays` compat floor rises to `0.1.2`.** `ReducedBasisMethods` 0.2, which this
  release requires, depends on `MultiIndexArrays` in `0.1.2 - 0.1`, and the Downgrade job resolves
  every floor to its oldest admissible version: with `MultiIndexArrays = "0.1.1"` its forcedeps
  check reports `MultiIndexArrays resolved to 0.1.2 but lower bound is 0.1.1` and fails.

- **CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a
  test job saves the Julia cache only when it succeeds.**

- **Test suite reorganized to mirror `src/` structure.** Test files grouped under
  `test/distributions/`, `test/projections/`, and `test/gridbased/`; dependencies moved from
  `Project.toml` to `test/Project.toml`, where `OffsetArrays` returns as a test-only dependency.
  Pass totals unchanged (257, 53, 875, 3, 12). New `test/quality/aqua.jl` runs `Aqua.test_all`
  with ambiguity checking marked broken (issue #57); its `stale_deps` check runs unmarked and
  passes, which settles K13. Unreachable `test/electric_field_tests.jl` is now
  `test/electric_field.jl` in the broken group, with a fixed seed; it loads, then throws
  `UndefVarError` at line 19 before its first `@test` (issue #56). `test/profile.jl` moved to
  `scripts/profile.jl`.

- **A runtime dispatch on the projection path now fails the suite.** New `test/quality/jet.jl`,
  in the `core` group after `quality/aqua.jl`, runs `JET.report_opt` on the vector and the
  matrix method of `projection` onto a `SplineDistribution` — the calls that
  `test/distributions/spline_distribution.jl` asserts with `@allocated` — at the `Float64`
  argument types of those tests. Neither reports, so both are
  `@test`. Where JET does not work on the running Julia, the file records one `@test_skip`. `JET`
  joins `test/Project.toml` with no `[compat]` bound, and the five `[compat]` entries there for
  dependencies of `Project.toml` are removed, since the package's own bounds apply in the test
  environment: `GeometricBrackets = "0.1.1"`, `LinearAlgebra = "1"`,
  `PoissonSolvers = "0.4, 0.5, 0.6"`, `Random = "1"` and `SimpleSplines = "0.1, 0.2, 0.3"`. JET
  loads Revise, which prints EMFILE errors into the test log; K18 records it.

- **The collision operators are deduplicated.** The four `Cache`/`CacheType` method pairs that
  re-type a collision cache for a new element type are generated by one `@collision_cache` macro
  in `src/cache.jl` instead of being written once per cache, and the dead `Cache`/`CacheType`
  methods on the models themselves go (unreachable — `CacheDict`'s parent is always the cache).
  About 570 lines of commented-out and dead code go with them. Nothing about the arithmetic
  changes: a one-step pin of each of the five collision operators on a `StableRNGs`-seeded input
  matches the pre-change result to `rtol = 64*eps(Float64)`, in
  `test/integration/collision_operators.jl`. The testset "Re-type a collision cache to Float32"
  in that file re-types the cache of each of the four models the macro covers to `Float32`, and
  asserts the new spline's element type and that the particle distribution is shared. This covers
  `KNOWN_ISSUES.md` K46, which leaves the file.
