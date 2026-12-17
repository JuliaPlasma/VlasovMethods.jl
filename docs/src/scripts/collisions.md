```@meta
CurrentModule = VlasovMethods
```

# The collision manuscripts

This page reproduces the experiments of the three collision manuscripts: PD-LB, the particle
discretisation of the Lenard–Bernstein operator; MP-LB, its metriplectic particle methods; and
MP-L, the metriplectic particle methods for the Landau operator. The models are described in
[Lenard–Bernstein collisions](../manual/lenard_bernstein.md) and
[Landau collisions](../manual/landau.md).

Each figure on this page has one driver in `scripts/` and one command that makes it.
A driver reads its flags through `scripts/options.jl`, defaults to the manuscript's parameters
but for the knots of four PD-LB drivers below, writes its figures into `--results-dir` and one
HDF5 file per run into `--runs-dir`, and prints its wall-clock time, the package loads included.
Each HDF5 file carries the attribute `commit`,
the `git rev-parse HEAD` of the checkout or `"unknown"` outside one, the attribute `command`, the
driver's arguments quoted for the shell by `Base.shell_escape`, the attribute `script`, the
driver's file name, and one attribute per option. A directory that does not exist is created.

A driver loads `CairoMakie` and draws each figure with one of the collision figures' plotting
functions, which the page [Plotting](../manual/plotting.md) documents; it builds no figure itself.

The flag `--quick` replaces some of the manuscript's parameters with smaller ones.
`scripts/gate.jl` runs every driver with it, in a process of its own and into a temporary
directory, and checks that each exits 0 within 1500 s, writes its figures and its HDF5 files, and
records `commit`, `command` and the parameters of `--quick`:

```
julia --startup-file=no --project=scripts scripts/gate.jl
```

## Particle discretisation of the Lenard–Bernstein operator

The drivers `scripts/pd_lb_*.jl` make the eleven figures of the Lenard–Bernstein manuscript
(PD-LB). They share `scripts/pd_lb_common.jl`. Every spline is cubic, on the velocity domain
`[−10, 10]`, and `M`, the flag `--nbasis`, is the number of its basis functions: a cubic basis on
`ncell` cells has `ncell + 3` of them, so the manuscript's "41 elements" are 41 basis functions on
38 cells. The knots of the basis are the flag `--knots`. The default of the relaxation drivers
and of the cumulant driver, `tails8`, differs from the setup that the manuscript states, 41
uniform cubic splines on `[−10, 10]`: each run takes its knots from its initial sample, equal
cells on the core between the 0.5 % and 99.5 % quantiles of the initial velocities and 8 cells on
each side whose widths grow geometrically out to `±10`, with the same `M`. It needs `M ≥ 20`, and
a smaller `M` stops the driver with an `ArgumentError`. `--knots uniform` gives the manuscript's
uniform knots and reproduces its setup, and is the default of the convergence driver
`pd_lb_fig1_2.jl`; the numbers of these drivers name the knots they were measured on. Where a
projection is not positive at a particle, or a particle leaves the velocity domain, a run stops
with the model's `DomainError`: the driver writes the HDF5 file of that run with the attribute
`stopped_at`, the time of the step that threw, and the times `t` and the velocities `z` of the
steps reached, writes no figure for that run, and exits non-zero. The convergence sweeps are the
exception: a point of a sweep where the operator stops is left out of its figure, and the driver
exits 0. A run to the time `t` with the step `h` takes `t / h` steps, rounded up, so the quick
run of the shifted normal distribution takes 63 steps of `8e-4` and ends at `t = 0.0504`. K94 of
`KNOWN_ISSUES.md` records each stop at the manuscript's parameters, on both knot vectors.

### Convergence in the basis size and in the particle number

```
julia --project=scripts scripts/pd_lb_fig1_2.jl
```

Figure 1 is the norm `‖v̇‖₂` of the right-hand side at `10⁵` normal velocities, drawn by
`NormalDistribution` with the seed `--seed 1`, which goes to its constructor, and never projected,
with the Maxwellian projected onto `M = 24, …, 78` basis functions, against the cell width.
Figure 2 is the sample variance `Σ v̇² / N` of `N` projected normal velocities on 41 basis
functions, against `1 / N`, for `N` from `10²` to `10⁵` in steps of a quarter decade, each sample
drawn with the same seed. Files: `pd_lb_fig1.pdf`, `pd_lb_fig2.pdf`, `pd_lb_fig1.hdf5`,
`pd_lb_fig2.hdf5`. Both figures depart from the PD-LB manuscript's, which draws `‖v̇‖₂` against
`M` with the reference curve `M⁻⁴` and the sample variance against `N` with the reference curve
`1 / N`, where these draw them against
the cell width and against `1 / N`, with the least-squares line `C h^p` of `plot_convergence` and
its exponent `p`.

With the defaults the driver exits 0. Where the projection is not positive at a particle, the
`DomainError` of `compute_coefficients`, the operator stops at that point of the sweep: the
driver prints the stop, leaves the point out of the figure and goes on, and the HDF5 file of the
figure records the first such `M` or `N` as the attribute `stopped_at` beside the points it
computed. A sweep that computes fewer than two points leaves `plot_convergence` nothing to fit,
and its `ArgumentError` stops the driver.

Which points stop depends on the sample. The numbers of a run are expected to change within
bounds as the package develops: the scripts reproduce the manuscript's figures qualitatively, and
quantitatively within bounds, not to the last digit. `scripts/gate.jl` checks the bounds: each
sweep computes at least a quarter of its points, and the fitted exponents lie in `[3, 5]` for
figure 1, around the manuscript's `M⁻⁴`, and in `[0.1, 2]` for figure 2, a variance that
decreases with `N`, around its `1 / N`, on the uniform knots. One run with the defaults, on the
uniform knots, with Julia 1.13.4 on 2026-11-20, stops figure 1 at `M = 25` and draws the other
54 values of `M`, with the exponent `3.36`; it stops figure 2 at `N = 3162` and `N = 17783` and
draws the other 11 values of `N`, with the exponent `0.76`. Over the seeds 1 to 20, the exponents
lie between `3.34` and `3.50` and between `0.21` and `1.19`, and figure 2 draws 5 to 12 of the 13
values of `N`: the exponent of figure 2 depends on the sample far more than that of figure 1.

The default knots of this driver are the uniform knots, unlike those of the other
Lenard–Bernstein drivers, because figure 1 is a convergence study in `M`. With `--knots tails8`
each basis takes its knots from its own sample: figure 1 from the `10⁵` velocities, figure 2 from
each sample of `N`, and the cell width of figure 1 is the mean cell width `20 / (M − 3)`. One run
with `--knots tails8`, with Julia 1.13.4 on 2026-12-02, stops figure 1 at `M = 24` and figure 2
at `N = 316` and `N = 56234`, and fits the exponents `0.071` and `1.11`. Above `M = 33` the norm
of figure 1 stays between `1.1` and `2.3`: the 8 tail cells of each side widen as the core cells
narrow, from a widest cell of `1.00` at `M = 25` to `3.00` at `M = 78`, so the error at the
particles in the tails does not decrease with `M` (K184 of `KNOWN_ISSUES.md`).

`--quick` takes 2000 velocities, `M ∈ {24, 41, 78}` and `N` from 100 to 1778. Six values of `N`
up to 1778 are too few for the exponent of figure 2 to mean anything.

### Relaxation of a shifted normal distribution

```
julia --project=scripts scripts/pd_lb_fig3_6.jl
```

The relaxation of the normal distribution of mean 2 under `ConservativeLenardBernstein` and its
implicit midpoint rule: 1000 particles, 41 basis functions, `h = 8e-4`, `ν = 1`, to `t = 1`, both
runs drawn by `ShiftedNormalV` with the seed `--seed 1`, which goes to its constructor. Figure 3
is the initial and the final distribution, figure 4 the relative drift of the mass, the momentum
and the energy, figure 5 the entropy `S_h`, and figure 6 the initial and the final distribution
of the same run with 200 particles. Files: `pd_lb_fig3.pdf` to `pd_lb_fig6.pdf`,
`pd_lb_fig3_5.hdf5`, `pd_lb_fig6.hdf5`. The figures depart from the PD-LB manuscript's: there,
figures 3 and 6 are histograms over `v` with the projected spline `f_s`, here histograms over
`(x, v)` with the contour of the Maxwellian of the initial moments; figure 4 there is the signed
relative error of the momentum and the energy on a linear axis, here the absolute relative drift
of the mass, the momentum and the energy on a logarithmic axis; and figure 5 there is
`S_h / |S_h(0)|`, here `S_h`.

With the defaults, the `tails8` knots and the seed 1, both runs reach `t = 1` and the driver
exits 0. Which runs stop depends on the sample and the knots. Over the seeds 1 to 20 on the
`tails8` knots, the run of 1000 particles stops at 3 seeds and the run of 200 particles at 5; at
the seed 2 the run of 1000 particles stops in its first step, where the projection is
`−9.71e-4` at `v = −0.661`. On the uniform knots, at the seed 1 the run of 1000 particles stops
in its second step, at `t = 0.0016`, where the projection is `−2.66e-4` at `v = 4.93`; over the
seeds 1 to 20 the run of 1000 particles stops at 7 seeds and the run of 200 particles at 4, and
`--knots uniform --seed 2`, the first seed at which both runs reach `t = 1` on these knots,
exits 0 (K94 of `KNOWN_ISSUES.md`). As with the convergence sweeps, the numbers of a run are
expected to change within bounds as the package develops.

`--quick` takes 200 particles and `t = 0.05`.

### Relaxation of a bi-Maxwellian

```
julia --project=scripts scripts/pd_lb_fig7_8.jl
```

The relaxation of the bi-Maxwellian of the two normal distributions of mean `±2` under
`ConservativeLenardBernstein`: 1000 particles, `h = 8e-4`, to `t = 5`, drawn by
`DoubleMaxwellian` with the seed `--seed 1`, which goes to its constructor. Figure 7 is the
initial and the final distribution, and figure 8 the entropy. Files: `pd_lb_fig7.pdf`,
`pd_lb_fig8.pdf`, `pd_lb_fig7_8.hdf5`. Both figures depart from
the PD-LB manuscript's: there, figure 7 is a histogram over `v` with the projected spline `f_s`,
here a histogram over `(x, v)` with the contour of the Maxwellian of the initial moments, and
figure 8 there is `S_h / |S_h(0)|`, here `S_h`.

The run with the manuscript's parameters and `--knots uniform`, 6250 steps, stops in the step
1768 to `t = 1.4144`: the projection of the particles is `-1.58e-7` at `v = -6.42`, and the
conservative operator, which requires `f_s > 0`, throws the `DomainError` of
`compute_coefficients`. As the rule above says for a single run, the driver writes
`pd_lb_fig7_8.hdf5` with `stopped_at = 1.4144` and the 1767 steps reached, writes no figure and
exits non-zero; K94 records the stop. One run with the defaults, on the `tails8` knots, with
Julia 1.13.4 on 2026-12-02, reaches `t = 5` and exits 0.

`--quick` takes 200 particles, `t = 0.2`, and `--seed 2`. At `--seed 1`, the quick run stops in
step 18, where the projection is not positive at a particle (K274 of `KNOWN_ISSUES.md`).

### Relaxation of a uniform distribution

```
julia --project=scripts scripts/pd_lb_fig9_10.jl
```

The relaxation of the uniform distribution on `[−2, 2]` under `ConservativeLenardBernstein`: 200
particles, `h = 1e-4`, to `t = 1`, seeded with `--seed 1`. Figure 9 is the initial and the final
distribution, and figure 10 the entropy. Files: `pd_lb_fig9.pdf`, `pd_lb_fig10.pdf`,
`pd_lb_fig9_10.hdf5`. Both figures depart from the PD-LB manuscript's: there, figure 9 is a
histogram over `v` with the projected spline `f_s`, here a histogram over `(x, v)` with the
contour of the Maxwellian of the initial moments, and figure 10 there is `S_h / |S_h(0)|`, here
`S_h`.

With the defaults, on the `tails8` knots, the driver exits 0.

`--quick` takes `h = 1e-3` and `t = 0.05`.

### Decay of the fourth cumulant

```
julia --project=scripts scripts/pd_lb_fig11.jl
```

The cumulant appendix fixes the coefficients at `A₁ = 0` and `A₂ = 1`, which is the right-hand
side of `LenardBernstein`, and runs it with the implicit midpoint scheme of the time
discretisation, which the driver uses in place of the model's own `RK438`. The bi-Maxwellian of
the relaxation above with 1000 particles, 41 basis functions, `h = 5e-3`, to `t = 1`, seeded with
`--seed 1`.
The closed form of the appendix is `κ₄(t) = κ₄(0) exp(−4 ν t)` at the equilibrium variance
`1 / A₂ = 1`. The driver prints the relative error of the particles' fourth cumulant against it at
the first three steps, and exits non-zero where one exceeds `--tolerance`, 5 %. Figure 11 is the
error and the closed form, both relative to `κ₄(0)`. Files: `pd_lb_fig11.pdf`, `pd_lb_fig11.hdf5`.
The figure departs from the PD-LB manuscript's, which draws `κ₄` and `κ₅`, each divided by its
initial value, with their closed forms as dashed lines: this figure draws the error of `κ₄` and
no `κ₅`. With `--seed 1234` and `--knots uniform`, the implicit midpoint step sends a particle
out of the velocity domain at `t = 0.035`, and the run stops (K94 of `KNOWN_ISSUES.md`).

With `--knots uniform` the driver exits 0, and the three relative errors are `8.4e-4`, `1.5e-3`
and `1.8e-3`. With the defaults, on the `tails8` knots, with Julia 1.13.4 on 2026-12-02, it exits
0 with `7.0e-4`, `1.6e-3` and `2.4e-3`.

`--quick` takes 200 particles, `h = 1e-2`, `t = 0.1`, and `--seed 2`, where the three relative
errors are `1.0e-3`, `1.8e-3` and `2.6e-3`. At `--seed 1`, a particle leaves the velocity domain
in the first step, and the quick run stops (K274 of `KNOWN_ISSUES.md`).

The `GeometricIntegrator` solves each implicit midpoint step with its default solver,
GeometricSolvers' matrix-free Newton–GMRES. The driver below compares it at the same setup with
the dense Newton of `solver = nothing`, for `LenardBernstein` and `ConservativeLenardBernstein`:

```
julia --project=scripts scripts/pd_lb_solver.jl
```

It prints the time per step, the storage of the integrator, the inner GMRES iterations, the
largest residual of the midpoint rule and the largest difference of the two runs, and the GMRES
iterations on the dense Jacobian of the midpoint residual with and without a Jacobi
preconditioner. With Julia 1.13.4 on 2026-12-09, one thread, a step takes 0.0048 s against
0.134 s for `LenardBernstein` and 0.0079 s against 0.213 s for `ConservativeLenardBernstein`, the
integrator holds 0.93 MiB against 31.5 MiB, and the two runs give the same states. `--quick`
takes 200 particles, where the run of `ConservativeLenardBernstein` stops on `f_s ≤ 0` (K8 of
`KNOWN_ISSUES.md`).

## Metriplectic particle and spline Lenard–Bernstein runs

The driver `scripts/lenard_bernstein.jl` runs one-dimensional Lenard–Bernstein relaxations in
either particle discretisation (`--discretisation particle`, the default) or pure B-spline
Galerkin discretisation (`--discretisation spline`), using [`CollisionIntegrator`](@ref),
unified diagnostics from `src/collisions/diagnostics.jl`, and unified plotting from
`VlasovMethodsMakieExt`. All CLI flags and combinations are validated before any output
directory is created.

`--case` selects the initial condition and its defaults:

  - `normal` (the default): `NormalDistribution()` (1000 particles, `h = 1e-2`, `t = 2`,
    `--seed 2`; pure B-spline: 33 cubic basis functions on `(-5, 5)`, `h = 2e-2`, `t = 2`;
    `--quick` uses `t = 0.1`, `--seed 3`);
  - `shifted-normal`: `ShiftedNormalV((-5, 5), 2)` (1000 particles, `h = 8e-4`, `t = 5`,
    `--seed 1`; pure B-spline: 33 cubic basis functions on `(-3, 7)`, `h = 2e-2`, `t = 5`;
    `--quick` uses 200 particles, `t = 0.05`, `--seed 2`, and `t = 0.1` for pure B-spline);
  - `double-maxwellian`: `DoubleMaxwellian(; domain = (-5, 5), shift = 2)` (1000 particles,
    `h = 8e-4`, `t = 10`, `--seed 1`; pure B-spline: 39 cubic basis functions on `(-6.5, 6.5)`,
    `h = 2e-2`, `t = 10`; `--quick` uses `t = 0.05`, and `t = 0.1` for pure B-spline);
  - `uniform` (`particle` only): `UniformDistribution((0, 1), (-2, 2))` (200 particles,
    `h = 1e-4`, `t = 5`, `--seed 1`; `--quick` uses `h = 1e-3`, `t = 0.05`);
  - `skewed-bimodal`: [`SkewedBimodal`](@ref) (particle: 1000 particles, `h = 2e-3`, `t = 2`;
    pure B-spline: 39 cubic basis functions on `(-5.5, 6.5)`, `h = 2e-2`, `t = 2`, with
    closed-form [`mehler_density`](@ref) ``L^2`` error and ``\kappa_3, \kappa_4`` cumulant decay
    checks evaluated over the transient window ``t \le 0.4``; `--quick` uses 200 particles,
    `h = 1e-3`, `t = 0.05`, and `t = 0.2` for pure B-spline).

`--method` takes `dougherty` ([`DoughertyBracket`](@ref), spline default) or `jeyakumar`
([`JeyakumarBracket`](@ref)) for [`MetriplecticLenardBernstein`](@ref), stepped by
[`CollisionIntegrator`](@ref) (`MidpointScheme()` for particles, `DiscreteGradientScheme(AVFGradient(5))`
for pure B-splines). Particle runs also accept `lb`, `clb` (particle default), and `rclb` for
[`LenardBernstein`](@ref), [`ConservativeLenardBernstein`](@ref), and
[`RescaledConservativeLenardBernstein`](@ref), each stepped by its [`GeometricIntegrator`](@ref).

A particle run writes `lenard_bernstein_<case>_<method>.hdf5` and, with the same stem, the PDF
figures `_initial_final_distribution.pdf` ([`plot_distribution`](@ref)),
`_projections_initial_final.pdf`, `_projections_initial.pdf`, `_projections_final.pdf`
([`plot_velocity_projections`](@ref)), `_projections.gif` ([`animate_velocity_projections`](@ref)),
`_conservation.pdf` ([`plot_conservation`](@ref)), `_entropy.pdf`, `_entropy_log.pdf`
([`plot_entropy`](@ref)), and `_moments.pdf` ([`plot_moments`](@ref)). A pure B-spline run
writes `lenard_bernstein_<case>_<method>_spline.hdf5` alongside `_initial_final_distribution.pdf`,
`_projections_initial_final.pdf`, `_projections_initial.pdf`, `_projections_final.pdf`,
`_projections.gif`, `_conservation.pdf`, `_entropy.pdf`, `_moments.pdf`, and `_evolution.gif`
([`animate_collision_evolution`](@ref)). A step that throws a `DomainError` or solver
non-convergence `ErrorException` writes `stopped_at` and the reached steps to HDF5, writes no
figure, and exits non-zero.

### Particle and pure B-spline commands

```
julia --project=scripts scripts/lenard_bernstein.jl --case shifted-normal --method dougherty
julia --project=scripts scripts/lenard_bernstein.jl --case shifted-normal --method jeyakumar
julia --project=scripts scripts/lenard_bernstein.jl --case double-maxwellian --method dougherty
julia --project=scripts scripts/lenard_bernstein.jl --case double-maxwellian --method jeyakumar
julia --project=scripts scripts/lenard_bernstein.jl --case uniform --method dougherty
julia --project=scripts scripts/lenard_bernstein.jl --case uniform --method jeyakumar
julia --project=scripts scripts/lenard_bernstein.jl --discretisation spline --case skewed-bimodal --method dougherty
julia --project=scripts scripts/lenard_bernstein.jl --discretisation spline --case skewed-bimodal --method jeyakumar
```

With Julia 1.13.5 on 2026-12-17, each of the eight commands runs to its final time and exits 0.
The rate checks of the two `shifted-normal` runs fit `λ = 1.991224` against `2`
(`dougherty`, relative difference `4.4e-3`) and `λ = 0.995023` against `1` (`jeyakumar`,
`5.0e-3`). The Mehler checks of the two pure B-spline runs give the ``L^2`` errors `4.4e-5`
(`dougherty`) and `2.6e-5` (`jeyakumar`), and the relative differences of the ``\kappa_3`` and
``\kappa_4`` rates `1.1e-4` and `5.7e-3` (`dougherty`), and `1.9e-4` and `4.1e-4` (`jeyakumar`).
Against the density of the other bracket's ``\nu_\mathrm{eff}``, the control, the ``L^2``
errors are `4.0e-2` in both runs.

The quick runs depend on the sample. At `--seed 1`, the quick `shifted-normal` run with
`--method dougherty` stops in step 15 with `MAXITERS` (K252 of `KNOWN_ISSUES.md`), and at
`--seed 2` the quick `normal` run stops in step 3 where the projection is not positive at a
particle (K274).

### The frozen-coefficient rate check and Mehler verification

With `--discretisation particle --case shifted-normal` and a metriplectic method (`dougherty` or
`jeyakumar`), the driver first runs the frozen-coefficient Ornstein–Uhlenbeck rate check on
``[0, \min(T, 1)]`` at ``T_0 = 2`` and density ``n_0 = 1``, scaling the initial sample to
temperature ``T_0 / 2 = 1`` and fitting ``\lambda`` to ``\ln(T_0 - T(t))`` against

```math
\lambda_\mathrm{Dougherty} = 2 \nu , \qquad
\lambda_\mathrm{Jeyakumar} = \frac{2 \nu n_0}{T_0} = \nu n_0 .
```

The check writes `<stem>_rate.md` and records `rate_t`, `rate_temperature`, and the fitted rate
attributes in HDF5, exiting non-zero if the fit misses its closed form by more than
`--tolerance` (default `0.05`) or lies within `--tolerance` of the control bracket's closed form.
Each step solves the implicit midpoint rule using the same `GeometricSolvers` Anderson-accelerated
fallback as [`CollisionIntegrator`](@ref).

With `--case skewed-bimodal`, the driver verifies the spline density at the last step at or before
``\min(T, 0.4)`` against [`mehler_density`](@ref) ([`density_errors`](@ref)) and fits the decay
rates of ``\kappa_3`` and ``\kappa_4`` ([`decay_rate`](@ref)) over the steps up to that time
against ``3 \nu_\mathrm{eff}`` and ``4 \nu_\mathrm{eff}`` (``\nu_\mathrm{eff} = \nu`` for
`dougherty`, ``\nu_\mathrm{eff} = \nu n_0 / \theta_0`` for `jeyakumar`), recording the errors and
rates as HDF5 attributes. It prints the time of the check and records it as
`mehler_check_time`. The window ends at `0.4` because the tolerances below are derived on it.
As a control, it computes the ``L^2`` error against the density of the other bracket's
``\nu_\mathrm{eff}``, which it prints and records as `mehler_control_l2_error`. In pure B-spline runs, the driver exits non-zero if the
``L^2`` density error is not below `2.2e-4`, if the control's ``L^2`` error is below `2.2e-4`, if
either cumulant decay rate misses its closed form by more than `--tolerance` (`1.5e-2` by
default), or if either rate lies within `--tolerance` of the control rates ``2 \nu_\mathrm{eff}``
and ``5 \nu_\mathrm{eff}``.

Both bounds come from the discretisation error. `scripts/collision_tolerances.jl` estimates the
time error by halving the step, the cell-width error by refining the mesh from 39 to 75 basis
functions, and the domain-truncation error by widening the domain to `(-7.5, 8.5)`, each by
Richardson extrapolation, and takes twice the sum of the three estimates. Over both brackets at
the transient horizon `0.4` and at `0.2` (`--quick`), the largest bounds are `2.13e-4` for the
``L^2`` error and `1.48e-2` for the relative difference of a rate; the two tolerances round them
up.
The controls lie outside them: the control ``L^2`` errors are `4.0e-2` or more, and the rates
differ from the control rates by `0.20` or more.

## Unified Landau driver

`scripts/landau.jl` runs 2D homogeneous Landau simulations, analytical Maxwell-molecule rate
checks, and method comparisons across all three methods of `VlasovMethods`:

  - `pairwise`: [`PairwiseLandau`](@ref) stepped by [`CollisionIntegrator`](@ref) with
    [`DiscreteGradientScheme`](@ref)`(`[`GonzalezGradient`](@ref)`())`;
  - `particle-spline`: particle-appendix [`Landau`](@ref) stepped by [`CollisionIntegrator`](@ref)
    with [`MidpointScheme`](@ref)`()`;
  - `spline`: pure B-spline Galerkin [`Landau`](@ref) (`formulation = :sparsified`,
    `mobility = abs`) stepped by [`CollisionIntegrator`](@ref) with
    [`DiscreteGradientScheme`](@ref)`(`[`AVFGradient`](@ref)`(5))`.

All CLI flags and combinations are validated in `landau_options` before `parse_arguments` creates
`--runs-dir` or `--results-dir`. Invalid flags or incompatible flag combinations throw an
`ArgumentError` naming the flag and value without creating any directory.

### Reference cases and unified outputs

`--method` accepts `pairwise` (default), `particle-spline`, `spline`, or `all`. `--case` accepts
`bimaxwellian` (default), `double-maxwellian`, `bkw`, `ring`, or `all`. `--gamma` sets the
kernel exponent (`-3` Coulomb by default, or `0` Maxwell molecules). Particle runs initialise a
deterministic weighted `n × n` lattice on `[-extent, extent]^2` weighted by `VlasovMethods.density`
and normalised to unit mass; pure B-spline runs project `VlasovMethods.density` onto
`[-domain, domain]^2` via `initialize!(sdist, example)`. All runs use quadratic clamped B-splines
(`order = 3`).

```
julia --project=scripts scripts/landau.jl --method pairwise --case bimaxwellian --gamma -3
julia --project=scripts scripts/landau.jl --method particle-spline --case bimaxwellian --gamma -3
julia --project=scripts scripts/landau.jl --method spline --case bkw --gamma 0
julia --project=scripts scripts/landau.jl --method all --case ring --gamma -3
```

With Julia 1.13.5 on 2026-12-16, each of the four commands runs to its final times and exits 0.
Some runs stop at a physical time that a smaller step does not move, and their default final
times end below it (K275 of `KNOWN_ISSUES.md`). `pairwise` on `bimaxwellian` ends at `t = 0.5` at
`γ = −3` and at `t = 0.02` at `γ = 0`; it stops near `t = 0.866` and near `t = 0.035`, where a
particle leaves `[−2.25, 2.25]²`. On `ring` at `γ = −3`, `pairwise` ends at `t = 0.002` and
`particle-spline` at `t = 0.04`. They stop near `t = 0.0032`, where the discrete gradient
iteration ends `MAXITERS`, and near `t = 0.07`, where the stacked `K` of 100 rows has the
numerical rank 95 (K176). On `double-maxwellian` at `γ = −3`, `pairwise` and `particle-spline`
end at `t = 1`; they stop near `t = 1.362` and `t = 1.386`, where a particle leaves `[−3, 3]²`
(K276). These runs do not reach the equilibrium. The other runs keep their final times: `t = 5`
on `bimaxwellian` and `t = 10` on `bkw` at `γ = −3`, `t = 10` for `spline` on `double-maxwellian`
at `γ = −3`, `t = 1` at `γ = 0`, `t = 1` for `spline` on `ring` at `γ = −3`, and `t = 0.5` for
every method on `ring` at `γ = 0`.

Each completed run writes `landau_<case>_<method>_gamma<γ>.hdf5` into `--runs-dir` (carrying
`commit`, `command`, `script`, and all option attributes, with booleans encoded as `Int`) and
produces unified PDF figures via [`plot_distribution`](@ref), [`plot_conservation`](@ref),
[`plot_entropy`](@ref), and [`plot_moments`](@ref), plus an animation via
[`animate_collision_evolution`](@ref) (skipped with `--no-anim`), comparison plots and
[`animate_collision_comparison`](@ref) when multiple methods run for the same case, and a
markdown summary table `landau_summary.md`. `--plot-only` regenerates figures from existing HDF5
records without re-running time integration, and throws an `ArgumentError` if a required HDF5
record is missing. When a step throws a `DomainError` or solver non-convergence `ErrorException`,
the driver records `stopped_at`, `stop_reason`, and the reached steps in HDF5, writes no figure
for the stopped run, and exits non-zero.

### Instantaneous Maxwell-molecule rate check (`--rate-check`)

With `--gamma 0 --case bimaxwellian --rate-check`, the driver evaluates the instantaneous
Maxwell-molecule relaxation rates (``\nu = 1``, unit mass) for the selected method on both:

  1. the aligned bi-Maxwellian `AnisotropicBiMaxwellian(0.5, 0.3)` (`λ = -(d(T₁₁ - T₂₂)/dt) / (T₁₁ - T₂₂)`), and
  2. the shifted rotated bi-Maxwellian `AnisotropicBiMaxwellian(0.5, 0.3; mean = (0.15, -0.1), angle = π/6)`,
     measuring both the rotated diagonal gap decay rate and the off-diagonal shear decay rate
     `λ_T12 = -(d T₁₂/dt) / T₁₂`.

```
julia --project=scripts scripts/landau.jl --method pairwise --gamma 0 --rate-check
julia --project=scripts scripts/landau.jl --method particle-spline --gamma 0 --rate-check
julia --project=scripts scripts/landau.jl --method spline --gamma 0 --rate-check
```

Each measured rate is checked against the closed form `8` from `scripts/reference_forms.jl`
within `--tolerance` (default `0.02`) and against the control `4` outside `--tolerance`. The
driver runs only the check: it writes `<stem>_rate.md` and the record `<stem>_rate.hdf5`, which
holds the options and the attributes `rate_measured`, `rate_rot_diag_measured`,
`rate_shear_measured`, `rate_closed`, `rate_control` and `rate_passes`, runs no time integration,
writes no figure, and exits non-zero where a check fails.

The default `0.02` is a measured value, not a derived bound. `scripts/collision_tolerances.jl
landau` estimates the discretisation error of each rate from its change on `3/4` of the cells
per axis, by Richardson extrapolation for the second order of the quadratic splines, and, for
the particle methods, from its change on twice the lattice points per axis. Twice the largest
estimate gives the looser bounds `7.5e-2` (`pairwise`), `6.7e-2` (`particle-spline`) and
`5.9e-2` (`spline`). The largest relative
difference of the three methods is `5.3e-3`, and the rates differ from the control by `0.99` or
more.

With Julia 1.13.5 on 2026-12-16, the three commands exit 0, and the three rate checks pass:

| method | aligned `T₁₁ − T₂₂` | rotated `T₁₁ − T₂₂` | rotated shear `T₁₂` |
|:--|--:|--:|--:|
| `pairwise` | `8.009493` | `7.966537` | `8.012858` |
| `particle-spline` | `8.005282` | `8.000490` | `8.026975` |
| `spline` | `8.007342` | `8.042130` | `7.998269` |

### Accuracy-vs-wall-clock comparison (`--compare`)

With `--compare` (requiring `--gamma 0` and `--case bimaxwellian`), the driver evaluates `collisional_vectorfield!` on the
aligned bi-Maxwellian across `pairwise`, `particle-spline`, and `spline` over the configured
particle lattices (`--lattice`, default `12,20,40,60`, quick `12,20`) and quadratic cell counts
(`--ncell`, default `4,8,15,16`, quick `8,15,16`), recording `(d gap/dt)/gap`, relative error
against `-8`, and minimum wall-clock time over `--repeats` (default `3`) warm evaluations.

```
julia --project=scripts scripts/landau.jl --compare
julia --project=scripts scripts/landau.jl --quick --compare
```

For `particle-spline`, the table reports the rank condition `dN ≥ M − 1` (`d = 2`) and whether
every basis support holds a particle; rows where the numerical rank of `K` falls below `M − 1`
(such as `N = 144` at `M = 289` and `M = 324`) report `stops, rank r`. Pure B-spline `spline`
evaluates directly on the `M`-dimensional spline coefficients without a particle lattice.
The comparison writes `landau_compare.md`, `landau_compare.hdf5`, and one [`plot_cost`](@ref)
figure `landau_compare_<method>.pdf` per method. With Julia 1.13.5 on 2026-12-16, both commands
exit 0, and the `particle-spline` rows of `N = 144` at `M = 289` and `M = 324` stop at the
numerical ranks 239 and 252.
