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

`--quick` takes 200 particles and `t = 0.2`.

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

`--quick` takes 200 particles, `h = 1e-2` and `t = 0.1`.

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

## Metriplectic particle methods for the Lenard–Bernstein operator

The driver `scripts/lenard_bernstein.jl` runs the three tests of the metriplectic Lenard–Bernstein
manuscript (MP-LB) under `MetriplecticLenardBernstein`, with the parameters of the PD-LB figures
of the same distribution, since MP-LB states none: 41 cubic basis functions on the uniform knots
of `[−10, 10]`, those of `--knots uniform`, and `ν = 1` throughout, and

- `--case shifted-normal`: 1000 velocities from the normal distribution of mean 2 and variance 1,
  `h = 8e-4`, to `t = 1`, seeded with `--seed 1`, as in the relaxation of a shifted normal
  distribution;
- `--case double-maxwellian`: 1000 velocities, half from the normal distribution of mean 2 and
  half from that of mean `−2`, `h = 8e-4`, to `t = 5`, seeded with `--seed 1`, as in the relaxation of a bi-Maxwellian;
- `--case uniform`: 200 velocities from the uniform distribution on `[−2, 2]`, `h = 1e-4`, to
  `t = 1`, seeded with `--seed 1`, as in the relaxation of a uniform distribution.

Its fourth case, `--case normal`, the default, is an example outside MP-LB: 1000 velocities from
`NormalDistribution()`, `h = 1e-2`, to `t = 1`, seeded with `--seed 2`, on the same basis.

`--method` takes `dougherty` for [`DoughertyBracket`](@ref), the bracket of MP-LB, or `jeyakumar`
for [`JeyakumarBracket`](@ref); each step is then the model's implicit midpoint step, solved by
`Picard_iterate_over_particles!` with at most `--maxiters` iterations. It also takes `lb`, `clb`,
the default, and `rclb` for [`LenardBernstein`](@ref), [`ConservativeLenardBernstein`](@ref) and
[`RescaledConservativeLenardBernstein`](@ref), each stepped by its own
[`GeometricIntegrator`](@ref). Every case runs with every method. A case or a method that is not
one of these stops the driver with an `ArgumentError` that names the flag and the value, before
any run.

A run writes `lenard_bernstein_<case>_<method>.hdf5` and, with the same stem, these figures, as
PDF for every case and method, and the animation:
`_initial_final_distribution.pdf`; `_projections_initial_final.pdf`, `_projections_initial.pdf` and
`_projections_final.pdf`, the right-hand side and the spline projection at the first and the last
time ([`plot_velocity_projections`](@ref)); `_projections.gif`, their animation over `--frames`
evenly spaced times, `101` by default ([`animate_velocity_projections`](@ref)); `_conservation.pdf`,
the relative drift of the mass, the momentum and the energy; `_entropy.pdf`, the entropy `S_h`; and
`_entropy_log.pdf`, its relative change `|S_h(t) − S_h(0)| / |S_h(0)|` on a logarithmic axis. A step
that throws, the `DomainError` of the projection or the error of a Picard solve that does not
converge, stops the run as a single run of PD-LB stops: the HDF5 file carries `stopped_at`, the
steps reached and, with the rate check, its times and temperatures, no figure is written, and the
driver exits non-zero.

### The six commands

```
julia --project=scripts scripts/lenard_bernstein.jl --case shifted-normal --method dougherty
julia --project=scripts scripts/lenard_bernstein.jl --case shifted-normal --method jeyakumar
julia --project=scripts scripts/lenard_bernstein.jl --case double-maxwellian --method dougherty
julia --project=scripts scripts/lenard_bernstein.jl --case double-maxwellian --method jeyakumar
julia --project=scripts scripts/lenard_bernstein.jl --case uniform --method dougherty
julia --project=scripts scripts/lenard_bernstein.jl --case uniform --method jeyakumar
```

At these parameters and the default seed 1, all six runs reach their final time and exit 0
(1250 steps for the shifted normal, 6250 for the double Maxwellian, and 10000 for the uniform
case). Over the seeds 1 to 20, the shifted normal completes at all 20 seeds with both brackets.
With the integrator methods on the same three cases, `lb`, `clb` and `rclb` complete the uniform
case and `lb` the double Maxwellian, and five runs stop with the `DomainError` of the projection
(K8, K94): the shifted normal under `lb` at `t = 0.0032`, where a particle leaves `[−10, 10]`, and
under `clb` and `rclb` in the second step, `t = 0.0016`; the double Maxwellian under `clb` at
`t = 1.4144` and under `rclb` at `t = 0.2664`, each on `f_s ≤ 0`. The case `normal` completes
under all five methods.

`--quick` takes 200 particles and `t = 0.05` for the shifted normal, 1000 particles and
`t = 0.05` for the double Maxwellian, and `h = 1e-3` and `t = 0.05` for the uniform case, as the
quick relaxation of the uniform distribution takes, and `t = 0.1` for the normal case. Each of the
twenty quick runs exits 0.

### The rate check

With the shifted normal and a metriplectic method, the driver first runs the rate check of its
bracket. The bracket's
density `n₀` and mean `u₀` are frozen at those of the initial particles and its temperature at
`T₀ = 2`, the coefficients of the Ornstein–Uhlenbeck limit. The particles are scaled about their
mean to the temperature `T₀ / 2 = 1`, from which they relax to `T₀`. In the continuum limit,
where `S_γ / w_γ` is `∂ᵥ log f`, the Dougherty form is
`v̇ = −ν T₀ ∂ᵥ log f − ν (v − u₀)`, and the Jeyakumar form is the same times `n₀ / T₀`, so the
temperature relaxes to `T₀` as `exp(−λ t)` with

```math
\lambda_\mathrm{Dougherty} = 2 \nu , \qquad
\lambda_\mathrm{Jeyakumar} = \frac{2 \nu n_0}{T_0} = \nu n_0 .
```

The Jeyakumar rate carries the temperature and the Dougherty rate does not. The weights of the
particles sum to `n₀ = 1`, so at `T₀ = 2` the two closed forms differ by two; at a temperature
near `n₀`, such as the unit variance of the sample, they would be equal up to its sampling
error. The driver fits `λ` to `ln(T₀ − T(t))` over the run, stops with an `ArgumentError` where
a temperature reaches or crosses `T₀`, and exits non-zero where the fit differs from the closed
form of its bracket by more than `--tolerance`, 5 %, or from the control, the closed form of the
other bracket, by less. Only the shifted normal with a metriplectic method takes `--tolerance`.
With the parameters above:

| bracket | fitted `λ` | closed form | relative difference | control | control's relative difference |
|:--|--:|--:|--:|--:|--:|
| Dougherty | 1.986001 | `2ν` = 2.000000 | `7.0e-3` | `ν n₀` = 1.000000 | `9.9e-1` |
| Jeyakumar | 0.991417 | `ν n₀` = 1.000000 | `8.6e-3` | `2ν` = 2.000000 | `5.0e-1` |

Each step of the check solves the implicit midpoint rule with the `GeometricSolvers` Anderson
fallback used by [`Picard_iterate_over_particles!`](@ref), and prints how many steps do not
return `SUCCESS`: 0 of the 1250 for both brackets. The quick run, 200 particles to `t = 0.05`,
fits `1.949225` against `2` and `0.963661` against `1`, within `2.5 %` and `3.6 %`, with controls
`95 %` and `52 %` away, and every step returns `SUCCESS`. With `--quick --npart 2000` the fits are
`1.984965` and `0.990136`, with controls `98.5 %` and `50.5 %` away.

The quick checks depend on the sample. Over the seeds 1 to 20, the quick fits differ from their
closed forms by up to `1.1e-1` and `1.5e-1`, and 6 seeds miss 5 % with one bracket or both (K107
of `KNOWN_ISSUES.md`); with 1000 particles to `t = 1`, every seed meets 5 %. The quick runs of
both brackets reach `t = 0.05` at all 20 seeds.

The check runs on the shifted normal only, because the closed form is not met at the stated
tolerance on every case. With the same scaling, the same frozen `T₀ = 2` and the
rate check's solver, the fits differ from their closed forms by:

| case | parameters | Dougherty | Jeyakumar |
|:--|:--|--:|--:|
| double Maxwellian | 1000 particles, `--seed 1`, `h = 8e-4`, `t = 0.05` | `4.2e-3` | `3.3e-3` |
| uniform | 200 particles, `--seed 1`, `h = 1e-3`, `t = 0.05` | `8.5e-2` | `9.6e-3` |
| uniform | 200 particles, `--seed 1`, `h = 1e-3`, `t = 1` | `3.7e-2` | `6.9e-2` |

The uniform case misses the 5 % tolerance at one bracket of each set, and the double Maxwellian
meets it at both; the controls lie between `49 %` and `99 %` away in every row.

## Particle methods for the Landau operator

The Landau manuscript (MP-L) states no numerical parameters, so the two Landau scripts run the
three 2D reference cases of the package, `AnisotropicBiMaxwellian`, `DoubleMaxwellian2D` and
`BKWDistribution`, at parameters of their own. Both take the kernel `|u|^{γ+2} (I − û ⊗ û)` at
`ν = 1`, with `γ = −3`, the Coulomb case, by default, and quadratic splines in two velocity
dimensions, `M = (ncell + 2)²` basis functions on `ncell` cells per axis.

### The three cases

`scripts/landau_cases.jl` runs one case under one method. `--method` has no default: `pairwise`
takes [`PairwiseLandau`](@ref) with [`discrete_gradient_step!`](@ref) and the step `h = 1e-5`,
and `spline` takes `Landau`, the appendix method, with [`Picard_iterate_Landau_nls!`](@ref) and
`h = 1e-8`; each step is solved to the absolute residual `1e-10`. `--case` takes

- `bimaxwellian`, the default: case (a), `AnisotropicBiMaxwellian(0.5, 0.3)`;
- `double-maxwellian`: case (b), `DoubleMaxwellian2D` of two halves of the variances
  `(0.5, 0.5)` and the means `(1, 0)` and `(−1, 0)`;
- `bkw`: case (c), `BKWDistribution(0.2)`, the BKW profile at `t₀ = 0.2`.

Each draws 1000 particles of the weight `1/1000` from `--seed 20261107` and takes 100 steps on
8 cells per axis of `[−L, L]²`, with `L` 1.5 times the largest velocity component of the sample.
A method or a case that is not one of these stops the script with an `ArgumentError` that names
the flag and the value, and a missing method with one that names the flag, before any directory
is created.

A run writes `landau_<case>_<method>_gamma<γ>.hdf5` with the times `t`, the velocities `v`, the
mass, the momentum, the energy and the entropy `S_h`, and two figures with the same stem:
`_conservation.pdf`, the relative drift of the mass and the energy, and `_entropy.pdf`, `S_h`
against `t`. The momentum of a sample is near zero, so the script prints its largest absolute
drift. A step that throws, the `DomainError` of the projection or the error of a solve that does
not converge, stops the run as a single run of PD-LB stops: the HDF5 file carries `stopped_at`
and the steps reached, no figure is written, and the script exits non-zero.

```
julia --project=scripts scripts/landau_cases.jl --method pairwise --case bimaxwellian
julia --project=scripts scripts/landau_cases.jl --method pairwise --case double-maxwellian
julia --project=scripts scripts/landau_cases.jl --method pairwise --case bkw
julia --project=scripts scripts/landau_cases.jl --method spline --case bimaxwellian
julia --project=scripts scripts/landau_cases.jl --method spline --case double-maxwellian
julia --project=scripts scripts/landau_cases.jl --method spline --case bkw
```

Each of the three pairwise runs reaches `t = 100 h = 1e-3` and exits 0. The column `measured` is
the wall-clock time of one run:

| case | method | relative energy drift | largest momentum drift | `S_h` from | to | measured |
|:--|:--|--:|--:|--:|--:|--:|
| bi-Maxwellian | pairwise | `1.5e-15` | `6.1e-17` | −1.836479 | −1.837553 | 30 s |
| double Maxwellian | pairwise | `1.1e-16` | `9.3e-16` | −2.544623 | −2.545089 | 44 s |
| BKW | pairwise | `2.1e-16` | `8.3e-17` | −2.838474 | −2.838576 | 32 s |

The pairwise method's `S_h` falls in each run. Each of the three spline runs stops at its first
step, `t = h = 1e-8`, which is the expected outcome: the samples do not meet the appendix's
condition `K K⁺ L J = L J`. 55 (bi-Maxwellian), 53 (double Maxwellian) and 44 (BKW) of the 100
basis functions, along the edges of the square domain, have no particle in their support, so the
stacked `K` has the rank 44, 45 and 55 where the appendix needs 99, and `collisional_vectorfield!`
throws a `DomainError` that names the rank. The run writes its record with `stopped_at = 1e-8`,
writes no figure and exits non-zero. K176 of `KNOWN_ISSUES.md` records the ranks, and the drift
of the energy and the momentum of the same runs without the check. `--quick` takes 200 particles,
5 steps and 4 cells per axis, `M = 36`; the two quick pairwise runs of the gate exit 0, and the two
quick spline runs stop at their first step, at the rank 24 and 25. With
`--quick --method pairwise --tstep 1e-3 --ncell 8` the third step does not converge and the run
stops at `t = 0.003`; on 4 cells the same run reaches `t = 0.005`.

### The rate check

At the Maxwell molecules, `γ = 0`, the difference `T₁₁ − T₂₂` of the second moments decays at the
closed rate `8` at `ν = 1` and density one, whatever the temperatures, which
`scripts/reference_forms.jl` derives; `--rate-check` reads the rate from its function
`rate_checks`. The check takes the `60 × 60` lattice of velocities on `[−3.4, 3.4]²`, weighted by
the bi-Maxwellian of the variances `0.5` and `0.3` and normalised to one, and `16 × 16` cells on
`[−3.5, 3.5]²`. The rate is instantaneous, `λ = −(d gap/dt) / gap` at `t = 0` with
`gap = T₁₁ − T₂₂` and its derivative from `collisional_vectorfield!`, so it needs neither a step
nor a seed. The script exits non-zero, after it has written its files, where `λ` differs from
`8` by more than `--tolerance`, `2 %`, or from the control, the same closed form with the constant
`4`, by less:

```
julia --project=scripts scripts/landau_cases.jl --method pairwise --gamma 0 --rate-check
```

| method | `T₁₁` | `T₂₂` | `λ` | closed form | relative difference | control | control's relative difference |
|:--|--:|--:|--:|--:|--:|--:|--:|
| pairwise | 0.499988 | 0.300000 | 8.009493 | 8.000000 | `1.2e-3` | 4.000000 | `1.0` |

Measured: 32 s, the run of case (a) at `γ = 0` included. The check runs only with
`--method pairwise`, `--gamma 0` and `--case bimaxwellian`; any other value with `--rate-check`
stops the script with an `ArgumentError` that names the flag and the value. At `γ ≠ 0` no closed
rate exists, and a run reports conservation and the entropy only. On the same particles the
spline method's `(d gap/dt) / gap` is `−8.0053`, which `scripts/landau_compare.jl` measures.

### The comparison

`scripts/landau_compare.jl` evaluates the vector field of both methods at `γ = 0` on the weighted
lattice of the rate check with `N = n²` particles, `--lattice 12,20,40,60`, and on
`--ncell 4,8,15,16` cells, `M = 36, 100, 289, 324`. It measures `(d gap/dt) / gap` with its sign,
its relative error against the closed form `−8`, and the smallest wall-clock time of three
evaluations of `collisional_vectorfield!` after one that compiles. Each row states the rank
condition of the appendix method, `dN ≥ M − 1` with `d = 2`, which the appendix needs for
`K K⁺ L J = L J` of the stacked matrix `K` of `M` rows and `dN` columns, and whether every support
of a basis function holds a particle, which it needs as well; a row where either fails is printed
as measured. Where the numerical rank of `K` is below `M − 1`, the vector field of the spline
method throws a `DomainError`, and its row prints `stops, rank r` in place of the rate, with no
error and no time. It writes `landau_compare.md`, `landau_compare.hdf5`, and the figures
`landau_compare_pairwise.pdf` and `landau_compare_spline.pdf` of [`plot_cost`](@ref), one marker
per row of the table with a measured rate.

```
julia --project=scripts scripts/landau_compare.jl
```

Measured: 64 s.

| method | N | M | dN | dN ≥ M − 1 | particles in every support | (d gap/dt)/gap | closed form | relative error | wall-clock time [s] |
|:--|--:|--:|--:|:--|:--|--:|--:|--:|--:|
| pairwise | 144 | 36 | 288 | holds | yes | -2.6794 | -8.0000 | 6.651e-01 | 1.978e-04 |
| pairwise | 144 | 100 | 288 | holds | yes | -10.4041 | -8.0000 | 3.005e-01 | 2.198e-04 |
| pairwise | 144 | 289 | 288 | holds | yes | +3.8729 | -8.0000 | 1.484e+00 | 2.880e-04 |
| pairwise | 144 | 324 | 288 | fails | yes | -9.7582 | -8.0000 | 2.198e-01 | 3.094e-04 |
| pairwise | 400 | 36 | 800 | holds | yes | -2.6792 | -8.0000 | 6.651e-01 | 1.364e-03 |
| pairwise | 400 | 100 | 800 | holds | yes | -12.4646 | -8.0000 | 5.581e-01 | 1.388e-03 |
| pairwise | 400 | 289 | 800 | holds | yes | -7.9938 | -8.0000 | 7.785e-04 | 1.475e-03 |
| pairwise | 400 | 324 | 800 | holds | yes | -7.9385 | -8.0000 | 7.687e-03 | 1.493e-03 |
| pairwise | 1600 | 36 | 3200 | holds | yes | -2.6743 | -8.0000 | 6.657e-01 | 2.118e-02 |
| pairwise | 1600 | 100 | 3200 | holds | yes | -12.1357 | -8.0000 | 5.170e-01 | 2.106e-02 |
| pairwise | 1600 | 289 | 3200 | holds | yes | -7.9639 | -8.0000 | 4.506e-03 | 2.175e-02 |
| pairwise | 1600 | 324 | 3200 | holds | yes | -7.9559 | -8.0000 | 5.518e-03 | 2.167e-02 |
| pairwise | 3600 | 36 | 7200 | holds | yes | -2.6730 | -8.0000 | 6.659e-01 | 1.069e-01 |
| pairwise | 3600 | 100 | 7200 | holds | yes | -12.2609 | -8.0000 | 5.326e-01 | 1.069e-01 |
| pairwise | 3600 | 289 | 7200 | holds | yes | -8.0118 | -8.0000 | 1.470e-03 | 1.091e-01 |
| pairwise | 3600 | 324 | 7200 | holds | yes | -8.0095 | -8.0000 | 1.187e-03 | 1.083e-01 |
| spline | 144 | 36 | 288 | holds | yes | +67.4044 | -8.0000 | 9.426e+00 | 7.338e-04 |
| spline | 144 | 100 | 288 | holds | yes | -2.0755 | -8.0000 | 7.406e-01 | 9.126e-03 |
| spline | 144 | 289 | 288 | holds | yes | stops, rank 239 | -8.0000 | — | — |
| spline | 144 | 324 | 288 | fails | yes | stops, rank 252 | -8.0000 | — | — |
| spline | 400 | 36 | 800 | holds | yes | +67.5690 | -8.0000 | 9.446e+00 | 1.037e-03 |
| spline | 400 | 100 | 800 | holds | yes | -5.7847 | -8.0000 | 2.769e-01 | 1.047e-02 |
| spline | 400 | 289 | 800 | holds | yes | -8.1443 | -8.0000 | 1.804e-02 | 1.401e-01 |
| spline | 400 | 324 | 800 | holds | yes | -7.9582 | -8.0000 | 5.222e-03 | 1.799e-01 |
| spline | 1600 | 36 | 3200 | holds | yes | +67.5971 | -8.0000 | 9.450e+00 | 2.301e-03 |
| spline | 1600 | 100 | 3200 | holds | yes | -6.0590 | -8.0000 | 2.426e-01 | 1.591e-02 |
| spline | 1600 | 289 | 3200 | holds | yes | -8.0410 | -8.0000 | 5.120e-03 | 1.642e-01 |
| spline | 1600 | 324 | 3200 | holds | yes | -8.0093 | -8.0000 | 1.160e-03 | 2.063e-01 |
| spline | 3600 | 36 | 7200 | holds | yes | +67.5988 | -8.0000 | 9.450e+00 | 4.144e-03 |
| spline | 3600 | 100 | 7200 | holds | yes | -6.0634 | -8.0000 | 2.421e-01 | 2.499e-02 |
| spline | 3600 | 289 | 7200 | holds | yes | -8.0137 | -8.0000 | 1.718e-03 | 2.029e-01 |
| spline | 3600 | 324 | 7200 | holds | yes | -8.0053 | -8.0000 | 6.602e-04 | 2.530e-01 |

The row `N = 144`, `M = 289` has `dN = M − 1` and meets the condition at its bound; `N = 144`,
`M = 324` fails it. Every lattice holds a particle in every support. The spline method stops on
both rows of `N = 144` at the higher `M`: at `M = 289` the numerical rank of `K` is 239 with these
weights and with uniform weights alike, so `dN ≥ M − 1` and a particle in every support do not
suffice there. `--quick` takes the lattices `12` and `20` and the cells `8`, `15` and `16`, and
the gate checks the verdict of every row of it against `dN ≥ M − 1`, and that the spline method
stops on the two rows of `N = 144` at `M = 289` and `324` and on no other row.

### Combined relaxation experiments and visualisations

`scripts/landau_experiments.jl` runs all three 2D reference cases (`bimaxwellian`,
`double-maxwellian`, `bkw`) under both `PairwiseLandau` (`discrete_gradient_step!`) and `Landau`
(`Picard_iterate_Landau_nls!`) on identical deterministic weighted `n × n` velocity lattices
(`--lattice 20`, `--ncell 8`, quadratic splines) with tight domain margins (`extent / domain ≈ 0.90`).
The driver supports both Maxwell molecules (`--gamma 0`, to the final time `t = 1` by default)
and Coulomb collisions (`--gamma -3`, to `t = 5`), handles early boundary-exit stops by writing
`stopped_at` and `stop_reason` alongside all reached states to HDF5 and exiting 1 after all its
files, and generates, with the file stem `landau_experiment_<case>_<method>_gamma<γ>`, static PDFs
([`plot_landau_distribution`](@ref), [`plot_landau_conservation`](@ref),
[`plot_landau_entropy`](@ref), [`plot_landau_moments`](@ref)), combined multi-panel animations
([`animate_landau_evolution`](@ref), [`animate_landau_comparison`](@ref)), and a summary table
(`landau_summary.md`). `--plot-only` regenerates figures from existing HDF5 records, `--no-anim`
skips GIF generation, and `--quick` runs a reduced lattice and step count.

```
julia --project=scripts scripts/landau_experiments.jl --gamma 0
julia --project=scripts scripts/landau_experiments.jl --gamma -3
```
