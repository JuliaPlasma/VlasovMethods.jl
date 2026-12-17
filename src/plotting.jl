# Plotting is a package extension. This file declares the plotting functions and documents them;
# `ext/VlasovMethodsMakieExt.jl` holds every method, so the package loads with no Makie
# installed, and each name is a function with no methods until `CairoMakie` is loaded.

@doc raw"""
    plot_distribution(dist::GridDistribution) -> Figure
    plot_distribution(dist::ParticleDistribution; xdomain, vdomain, nx = 100, nv = 100) -> Figure
    plot_distribution(dist::SplineDistribution; ...) -> Figure
    plot_distribution(f_init, f_final; ...) -> Figure
    plot_distribution(pdist::ParticleDistribution, sdist::SplineDistribution; ...) -> Figure
    plot_distribution(f_init, f_final, grid_v; ...) -> Figure
    plot_distribution(v_init, v_final, w, f_init, f_final, grid_v[, edges]; domain, ...) -> Figure

A phase-space or velocity-space portrait of one distribution or an initial/final comparison pair.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_distribution(dist)
```

The one-argument method for a [`GridDistribution`](@ref) draws `dist.values` as a single heatmap
whose cells are centred on the grid's nodes, untransposed: the columns of the matrix are the `v`
nodes, so the figure and the matrix have the same orientation.

The method for a 1D1V `ParticleDistribution` with `xdomain` and `vdomain` draws the weighted
particle histogram on `nx × nv` cells (`nx = 100, nv = 100`), with periodic wrapping in `x` and
bounded half-open cells in `v`. Non-finite positions, velocities, or weights are dropped.

The one-argument methods for a [`SplineDistribution`](@ref) render:
- in 1D: the spline curve ``f_s(v)`` on `npoints = 201` points of `vdomain` (defaulting to the
  basis domain), with an optional dashed magenta ``f_s = 0`` line when ``f_s`` takes negative
  values, an optional reference overlay (`ref`, `ref_label`), and an optional weighted particle
  histogram (`particles`, `nbins = 80`);
- in 2D: the spline density heatmap on `npoints × npoints` (`npoints = 65`) points of
  `[-domain, domain]^2` (defaulting to the basis domain), overlaid with `nlevels = 6` white
  contours, a dashed magenta ``f_s = 0`` contour where ``f_s`` takes negative values, optional
  dotted orange reference contours (`ref`, `ref_label`), and a colourbar.

Two-argument methods draw initial/final pairs or particle-vs-spline comparisons:
- `(f_init::ParticleDistribution, f_final::ParticleDistribution; xdomain, vdomain, nx = 100, nv = 100, title = "")`
  draws two phase-space panels titled `initial` and `final` overlaid with the Maxwellian carrying
  the mass, momentum, and energy of `f_init`;
- `(f_init::SplineDistribution, f_final::SplineDistribution; ...)` draws side-by-side 1D curves or
  2D heatmaps with contours and optional reference overlays (`ref_init`, `ref_final`);
- `(pdist::ParticleDistribution, sdist::SplineDistribution; ...)` overlays weighted particle
  histograms with the spline distribution in 1D or 2D.

Array-based methods render sampled 1D curves `(f_init, f_final, grid_v; ...)` or 2D fields
`(f_init, f_final, grid_v; domain, ...)` and
`(v_init, v_final, w, f_init, f_final, grid_v[, edges]; domain, ...)`. Passing `nothing` for
`v_init`, `v_final`, and `w` (or using the 3-argument form) draws pure-spline 2D heatmaps directly
without calling [`weighted_histogram_2d`](@ref).

# Throws

- `ArgumentError` when a distribution holds no particles, when a domain is non-finite, empty, or
  reversed, when `domain` is not positive and finite, when `npoints < 2`, when `nx`, `nv`, `nbins`,
  or `nlevels` is not positive, when `grid_v` or `edges` has fewer than two strictly increasing
  finite points, when `f_init` has no positive mass or temperature for a Maxwellian contour, when
  `ref` is neither a matching array nor callable, or when particle arrays are given without
  matching `w` and `edges`.
- `DimensionMismatch` when sampled field or reference arrays do not match `grid_v`, or when
  particle velocity matrices do not match `2 × length(w)`.
"""
function plot_distribution end

@doc raw"""
    plot_particles(dist; xdomain, vdomain) -> Figure
    plot_particles(SS, ts, p; xdomain, vdomain) -> Figure

The particles of a `ParticleDistribution` of one position and one velocity dimension, as
a single scatter of `(x, v)`.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_particles(dist; xdomain = (0.0, 2π), vdomain = (-4.0, 4.0))
```

`xdomain` is periodic and `x` wraps into it. Every particle's velocity is plotted as it is, and
the axis limits are set to `xdomain` horizontally and `vdomain` vertically, so a particle at
`v` outside `vdomain` is left at that `v` and lies outside the axes. A distribution with no
particles throws an `ArgumentError`.

The second method takes a [`Snapshots`](@ref), and draws its saved state: the positions and the
velocities of the one component, `SS.X[1, :, ts, p]` against `SS.V[1, :, ts, p]`, as the scatter
above, with `x` wrapped into `xdomain`. It plots the state that a march saved, so a frame of
`ts = saved_indices(nₛ)[1]` shows the final state of the sweep. `ts` and `p` must index the saved
times and the parameters, else an `ArgumentError` names the range it left.

There are no other keywords, and the two domains are required. Use the returned `Figure` to set
a title, a size or an axis label.
"""
function plot_particles end

@doc raw"""
    plot_series(t, series; labels = nothing, xlabel = "t", ylabel = "",
        yscale = identity) -> Figure

One line per element of `series` against the abscissae `t`, on one axis.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_series(ts, (x2, xmax); labels = ["x2", "xmax"], ylabel = "error", yscale = log10)
fig = plot_series(ts, (W_hfm, W_rom); labels = ["HFM", "ROM"], ylabel = "field energy")
fig = plot_series(μ, (γ_hfm, γ_rom); labels = ["HFM", "ROM"], xlabel = "parameter", ylabel = "γ")
```

`series` is any collection of vectors of `length(t)` values: the entries of the `NamedTuple` of
[`trajectory_errors`](@ref) for one parameter, or a column of each entry for `(nₚ, nₛ, nparam)`
input; the `potential_error` of each parameter; the field energies `W` of a full-order and a
reduced march, the energy `H` of a conservative one, or its drift `ΔH/H`, against the saved times;
or the [`growth_rate`](@ref) values of a sweep against the equation parameter. `t` holds the
abscissa of each value, so one figure holds the quantities that share it.

`labels` names the lines. It is `nothing`, which draws no legend, or a collection with one label
per element of `series`, in the same order, whose `string` is drawn as a legend of the axis.
`xlabel` and `ylabel` label the axes. `yscale` is the scale of the `y` axis: `identity`, linear,
or `log10`, to read a decaying error or values that span orders of magnitude.

The `x` axis spans `t[1]` to `t[end]` exactly, with no padding, so that a run's figure starts at
its initial time and ends at its final time. Where `t` is not sorted, `t` holds a time that is
not finite, such as a `NaN` whose pair is dropped from a line, or `t[1] < t[end]` does not hold,
Makie chooses the limits, so that an abscissa in any order, such as the parameters of a sweep,
hides no point.

# Throws

- `ArgumentError` when `series` holds no line, or a line holds no value, and when `yscale` is
  `log10` and a line holds a negative value. A zero is accepted: it has no place on the axis, so it
  is drawn as a `NaN`, where its line breaks.
- `DimensionMismatch` when a series is not as long as `t`, and when `labels` does not hold one
  label per series.
"""
function plot_series end

@doc raw"""
    plot_groups(t, groups; xlabel = "t", ylabel = "", yscale = identity,
        colors = (:blue, :orange, :green)) -> Figure

The lines of several groups against the abscissae `t`, on one axis, every line of a group in
the group's colour, with one legend entry per group.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_groups(t, ["HFM" => eachcol(W_hfm), "ROM" => eachcol(W_rom)]; ylabel = "W",
    yscale = log10)
```

`groups` is a collection of `name => series` pairs, such as a vector or a `Dict`, whose iteration
order numbers the groups, and `series` any collection of vectors of `length(t)` values, such as the
field energy of every sample of a sweep for one model. Group `i` draws each of its lines in
`colors[i]` at the opacity `0.5`, so that the lines of one group read as a band, and
`string(name)` is the label of a legend entry of that colour in the axis' top right corner.
`xlabel` and `ylabel` label the axes, `yscale` is the scale of the `y` axis, and the `x` axis
spans `t[1]` to `t[end]` exactly, as for [`plot_series`](@ref).

# Throws

- `ArgumentError` when `groups` holds no group, when a group holds no line, or a line holds no
  value, and when `yscale` is `log10` and a line holds a negative value. A zero is accepted, and
  drawn as a `NaN`, as for [`plot_series`](@ref).
- `DimensionMismatch` when a line is not as long as `t`, and when `colors` holds fewer colours
  than `groups` holds groups.
"""
function plot_groups end

@doc raw"""
    plot_damping(runs, reference; title = "", colors = (:steelblue, :firebrick)) -> Figure

The logarithm of the field's first mode, ``\log|E_1|``, of each run against `t`, with the peaks
that its damping rate is fitted through as markers, and a dashed reference line, on one axis of
a `Figure` of `1200 × 500` pixels.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
run = (t = times, y = logE, peak_t = ts, peak_y = ys, label = "nv = 1025: γ = -0.1533")
fig = plot_damping([run], (t = [8.0, 40.0], y = y₀ .- 0.1533 .* ([8.0, 40.0] .- t₀),
    label = "γ = -0.1533"); title = "k = 0.50")
```

Each element of `runs` has the fields `t` and `y`, the series drawn as a line, `peak_t` and
`peak_y`, its peaks drawn as markers of size 8, and `label`, whose `string` is the legend entry of
its line. Run `i` is drawn in `colors[i]`. `reference` has the fields `t`, `y` and `label`, a line
drawn black and dashed, such as the textbook rate laid through a peak, so that its slope compares
with the peaks of each run. The legend is in the axis' bottom left corner. `title` is the axis'
title. The `t` axis spans the runs exactly, with no padding: from the smallest first time of a run
to the largest last time. A reference line that reaches beyond them is cut at their ends, and the
`y` axis fits only what is drawn within them. Where the `t` of a run is not sorted or holds a
time that is not finite, or the first time is not below the last, Makie chooses the limits. The
reference line is drawn whole there, and where its own `t` is not sorted or holds a time that is
not finite.

# Throws

- `ArgumentError` when `runs` holds no run, or a run or the reference holds no value.
- `DimensionMismatch` when the `y` of a run or of the reference is not as long as its `t`, when
  the `peak_y` of a run is not as long as its `peak_t`, and when `colors` holds fewer colours
  than `runs` holds runs.
"""
function plot_damping end

@doc raw"""
    plot_phase_space(z, slices; xdomain, titles) -> Figure

The particles of a trajectory at the time slices `slices`, one scatter of `(x, v)` per slice in
a row of panels of one `Figure` of `1500 × 400` pixels.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using HDF5, VlasovMethods, CairoMakie
using VlasovMethods.ParticleMethods: ParticleTrajectory
z = h5open(file, "r") do h5
    traj = ParticleTrajectory(h5)
    stack(traj[s].z for s in eachindex(traj))
end
fig = plot_phase_space(z, [1, 67, 134, 201]; xdomain = (0.0, 1.0),
    titles = ["t = 0.0", "t = 6.6", "t = 13.3", "t = 20.0"])
```

`z` is the `(2, npart, ntime)` array of the states `traj[s].z` of the trajectory that
`run!(::SplittingMethod, h5file)` of a 1D1V model writes: `z[1, :, s]` holds the positions and
`z[2, :, s]` the velocities at time slice `s`. Panel `i` draws slice `slices[i]`, with the
positions wrapped into the periodic `xdomain`, under the title `titles[i]`. Each particle keeps
one colour in every panel: steel blue where its velocity at the first time slice, `z[2, k, 1]`, is
not negative, and fire brick where it is, so that the filamentation of each half of the cloud
reads apart. Every panel is limited to
`xdomain` horizontally and to `[-v_max, v_max]` vertically, with `v_max` the largest finite `|v|`
of all the slices in `slices` rounded up to an integer, and only the first panel labels its `v`
axis. A non-finite velocity draws no marker.

# Throws

- `ArgumentError` when `z` does not hold two rows, or holds no particle or no time slice, when
  `slices` holds no slice, when a slice is not a time slice of `z`, and when no slice in `slices`
  holds a finite nonzero velocity, so that `v_max` is zero.
- `DimensionMismatch` when `titles` does not hold one title per slice.
"""
function plot_phase_space end

@doc raw"""
    plot_velocity_projections(panels; vdomain) -> Figure

One column per element of `panels`, with the velocity distribution in the top row and the
model's right-hand side directly below it in the bottom row, in a `Figure` of
`700 * length(panels) × 700` pixels.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
panels = map((1, length(t))) do s
    f = deepcopy(projection(z[:, s], dist, sdist))
    (v = z[:, s], v̇ = v̇[:, s], f = f, df = derivative(f), title = "t = $(t[s])")
end
fig = plot_velocity_projections(panels; vdomain = (-10.0, 10.0))
```

`projection` writes into `sdist` and returns its spline, so a panel keeps a copy: without the
`deepcopy`, every panel draws the last projection.

Each element of `panels` is either:
- a **particle panel** with fields `v` (particle velocities), `v̇` (right-hand side at `v`),
  `f` and `df` (callables such as the spline projection and its `derivative`), `title`, and
  optional `rhs_title` (defaulting to `"right-hand side at " * string(panel.title)`); or
- a **pure B-spline panel** with `v = nothing` (or no `v` field), `rhs` (callable ``\partial_t f_s(v)``),
  `f`, `df`, `title`, and optional `rhs_title`.

Each top-row panel draws the spline density `f` and its dashed derivative `df` on 201 points of
`vdomain` (and, for particle panels, the normalised 80-bin histogram of `v` on `vdomain`), with the
legend in the top-left corner of the first column. Each bottom-row panel spans `vdomain`
horizontally and draws `v̇` against `v` as a scatter of marker size 2 (particle panels) or
`rhs` on `vdomain` as a curve (pure B-spline panels) with independent vertical limits fitted to that
column, so a multi-panel initial/final plot zooms in on the final right-hand side's vertical scale.

# Throws

- `ArgumentError` when `panels` holds no panel, when a particle panel's `v` is empty or lacks `v̇`,
  when a pure B-spline panel lacks `rhs`, and when `vdomain` is empty or reversed.
- `DimensionMismatch` when a particle panel's `v̇` is not as long as its `v`.
"""
function plot_velocity_projections end

@doc raw"""
    animate_velocity_projections(path, frames; vdomain, framerate = 10) -> path

The frames of a 1D collision run as an animation in the file `path`: in each frame, the solution
panel on the left and the model's right-hand side on the right, in a `Figure` of `1200 × 450`
pixels. The extension of `path`, such as `.gif` or `.mp4`, selects the format.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
frames = map(eachindex(t)) do s
    f = deepcopy(projection(z[:, s], dist, sdist))
    (v = z[:, s], v̇ = v̇[:, s], f = f, df = derivative(f), title = "t = $(t[s])")
end
animate_velocity_projections("projections.gif", frames; vdomain = (-10.0, 10.0))
```

Each element of `frames` is either a particle frame (`v`, `v̇`, `f`, `df`, `title`) or a pure
B-spline frame (`v = nothing` or omitted, `rhs`, `f`, `df`, `title`). The left panel, titled
`title`, draws `f` and dashed `df` on 201 points of `vdomain` (plus the 80-bin normalised histogram
of `v` for particle frames), with the legend in its top-left corner. The right panel, titled
`"right-hand side at "` followed by `title`, draws `v̇` against `v` with markers of size 2 (particle
frames) or `rhs` on `vdomain` as a curve (pure B-spline frames). The animation shows `framerate`
frames per second.

The limits of both panels are fixed over the animation so frames compare directly. The left panel
spans `vdomain` horizontally and the range of every value of the histograms (if any), `f`, and `df`
across all frames vertically; the right panel spans all `v` (or `vdomain` for pure B-spline frames)
horizontally and all right-hand-side values vertically. Each range includes zero and is widened on
both sides by 5 % of its width, or by 0.05 where all values are zero. Non-finite values are
ignored. The right-hand side of a relaxing distribution can shrink by orders of magnitude, so its
later frames can lie close to zero on the right panel.

# Throws

- `ArgumentError` when `frames` holds no frame, when `frames` mixes particle and pure B-spline
  entries, when a particle frame's `v` is empty or lacks `v̇`, when a pure B-spline frame lacks
  `rhs`, and when `vdomain` is empty or reversed.
- `DimensionMismatch` when a particle frame's `v̇` is not as long as its `v`.
"""
function animate_velocity_projections end

@doc raw"""
    plot_conservation(runs; title = "") -> Figure
    plot_conservation(t, quantities; labels = ("mass", "momentum", "energy"), title = "") -> Figure

Conservation drifts against time `t` on a logarithmic `y` axis, for 1D or 2D collision runs or an
arbitrary tuple of time series.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_conservation((t = t, mass = mass, momentum = momentum, energy = energy,
    label = "Pairwise Landau"))
fig = plot_conservation(t, (mass, momentum, energy))
```

In the `NamedTuple` form, `runs` is either a single `NamedTuple` or a non-empty collection of
`NamedTuple`s, each carrying `t`, `mass`, `momentum` (length-`n` vector in 1D or `2 × n` matrix in
2D), `energy`, and an optional `label`. Mass and energy are drawn as relative drifts
``|\Delta M| / |M_0|`` and ``|\Delta E| / |E_0|``; momentum is drawn as absolute drift
``|\Delta P|`` (1D) or Euclidean drift ``\|\Delta P\|_2`` (2D). Multiple runs overlay on the same
axis.

In the two-argument form `(t, quantities; labels = ("mass", "momentum", "energy"), title = "")`,
each element ``Q`` of `quantities` is drawn as its relative drift ``|Q(t) - Q(t_1)| / |Q(t_1)|``
with one legend entry per label.

Pairs whose time or drift is `NaN` or `Inf` are dropped. Zero drifts in a series that also takes
positive values are dropped in the two-argument form and clamped to one decade below the smallest
positive finite drift in the `NamedTuple` form; a quantity whose drift is identically zero is drawn
at one decade below the smallest positive drift on the axis, or at `1e-17` (`NamedTuple` form) or
`floatmin` (two-argument form) when every drift is zero, with finite positive logarithmic limits so
saving always succeeds. In the two-argument form, where every value on the axis is the same, as
where every drift is zero, the axis spans a decade on each side of it. The `t` axis spans
`[first(t), last(t)]` (or `[min(t), max(t)]` across runs) with zero horizontal padding.

# Throws

- `ArgumentError` when `runs` or `quantities` is empty, when a `NamedTuple` run holds fewer than
  two time steps, when `t` or a series in the two-argument form is empty or holds the single drift
  zero, when an initial mass, energy, or quantity value is zero or non-finite, when initial
  momentum is non-finite, or when no finite pair remains.
- `DimensionMismatch` when diagnostic arrays differ in length from `t`, when 2D `momentum` does not
  have two rows, or when `labels` does not match `quantities`.
"""
function plot_conservation end

@doc raw"""
    plot_entropy(t, S; title = "") -> Figure
    plot_entropy(runs; title = "") -> Figure

Discrete collision entropy diagnostics against time `t`.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_entropy(t, S)
fig = plot_entropy((t = t, entropy = S, label = "Pairwise Landau"))
```

The two-argument method `plot_entropy(t, S)` draws ``S_h(t)`` on a single linear axis; pairs with
non-finite time or entropy are dropped, a single-point series is drawn as a marker, and the `t`
axis spans `t[1]` to `t[end]` as for [`plot_series`](@ref).

The `NamedTuple` method accepts a single `NamedTuple` or a non-empty collection of `NamedTuple`s,
each carrying `t`, `entropy`, an optional `label`, and an optional `relative_entropy`
(``H(f \mid f_{\mathrm{eq}})``). For a single run, the panels draw ``S_h(t)``, the per-step
increments ``\Delta S_h = S_h(t_k) - S_h(t_{k-1})`` at each step whose `t[k]`, `entropy[k - 1]`
and `entropy[k]` are finite, and (when `relative_entropy` is provided)
``H(f \mid f_{\mathrm{eq}})`` over the span of its own finite pairs. For multiple runs, the
panels overlay ``S_h(t)`` and draw the difference ``S_h^{(1)} - S_h^{(2)}`` on the common overlapping time grid (plus overlaid
`relative_entropy` when provided).

# Throws

- `ArgumentError` when `runs`, `t`, or `S` is empty, when a `NamedTuple` run holds fewer than two
  time steps, when no finite `(t, entropy)` pair remains (or fewer than two finite pairs for
  `NamedTuple` runs), or when two compared runs share no overlapping time interval.
- `DimensionMismatch` when `entropy` or `relative_entropy` differs in length from `t`.
"""
function plot_entropy end

@doc raw"""
    plot_moments(runs; case, gamma = 0.0, nu = 1.0, bkw_t0 = 0.2, title = "") -> Figure

Two-panel velocity-moment and cumulant relaxation diagnostics for one or more 1D or 2D collision
runs against time `t`.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_moments((t = t, T11 = T11, T22 = T22, M4 = M4, label = "Pairwise Landau");
    case = "bimaxwellian", gamma = 0.0)
```

For 1D runs (carrying `kappa3` and/or `kappa4`, or `temperature`), the plotted panels are selected
by the run's fields, `nu` sets the analytical decay rate when positive, and `gamma` and `bkw_t0`
are validated and apply only to 2D cases:
- when cumulants `kappa3`/`kappa4` are present (such as `"skewed-bimodal"` or
  `"double-maxwellian"`), the left panel draws ``\kappa_3(t)`` and ``\kappa_4(t)`` alongside the
  exact exponential relaxation ``e^{-3\nu (t - t_1)}`` and ``e^{-4\nu (t - t_1)}`` (for `nu > 0`),
  and the right panel draws ``|\kappa_3|`` and ``|\kappa_4|`` on a logarithmic axis with fitted
  [`decay_rate`](@ref) annotations;
- when only `temperature` is provided, the left panel draws ``T(t)`` and the right panel draws
  either ``|T(t) - T_{\mathrm{eq}}|`` (or ``|T(t) - T(t_1)|``) on a logarithmic axis for a single
  run or ``T^{(1)} - T^{(2)}`` on the common time grid for two runs. The optional run field
  `T_eq` adds the line ``T = T_{\mathrm{eq}}`` to the left panel and, for a single run with
  `nu > 0`, the curve ``|T(t_1) - T_{\mathrm{eq}}| \, e^{-2\nu (t - t_1)}`` to the right panel.

Here ``t_1`` is the first time with a finite value of the series. The exact curves
``e^{-3\nu (t - t_1)}``, ``e^{-4\nu (t - t_1)}`` and ``e^{-2\nu (t - t_1)}`` hold for the linear
Lenard–Bernstein (Ornstein–Uhlenbeck) operator with a fixed mean velocity and a fixed temperature
(``T_{\mathrm{eq}}`` for the temperature curve); for another operator they do not hold in general.

For 2D runs (carrying `T11`, `T22`, `M4`, and optional `T12` and `mass`):
- for `case == "bkw"`, the left panel draws ``M_4(t)`` against [`bkw_fourth_moment`](@ref) (when
  `gamma == 0`) and the Maxwellian limit ``8 T_{\mathrm{eq}}^2`` (when finite), and the right panel
  draws the relative error against the exact curve (`gamma == 0`), the method difference
  ``M_4^{(1)} - M_4^{(2)}`` (multi-run, `gamma != 0`), or ``T_{11}, T_{22}`` (single run,
  `gamma != 0`);
- for `case == "ring"`, the left panel draws ``M_4(t)`` with the Maxwellian limit
  ``8 T_{\mathrm{eq}}^2`` (when finite) and the right panel draws ``|M_4(t) - 8 T_{\mathrm{eq}}^2|``
  (or ``|M_4(t) - M_4(t_1)|`` when ``8 T_{\mathrm{eq}}^2`` overflows) on a logarithmic axis with
  fitted [`decay_rate`](@ref) annotations;
- for any other non-empty `case` string (anisotropic cases such as `"bimaxwellian"` or
  `"double-maxwellian"`), the left panel draws ``T_{11}(t)``, ``T_{22}(t)``, and optional
  ``T_{12}(t)`` against the analytical ``\lambda = 8\nu n`` curves (when `gamma == 0`, with ``n``
  taken from `mass[1]` when present, else `1`), and the right panel draws ``|T_{11} - T_{22}|``
  (and optional ``|T_{12}|``) on a logarithmic axis with [`anisotropy_decay_rate`](@ref) fits.

# Throws

- `ArgumentError` when `runs` is empty, when `case` is empty, when any run holds fewer than two
  time steps, when 1D and 2D runs are mixed, when compared 1D runs do not share compatible moment
  fields, when a 2D run lacks `M4`, when `gamma` is non-finite or `nu` or `bkw_t0` is negative or
  non-finite, or when compared runs share no overlapping time interval.
- `DimensionMismatch` when any moment array differs in length from `t`.
"""
function plot_moments end

@doc raw"""
    plot_error(t, err, closed) -> Figure

The error `err` of a run against its closed form, and the closed form `closed` itself, against
`t`: one line each, labelled `error` and `closed form`, on a logarithmic `y` axis.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_error(t, abs.(T_run .- T_closed), T_closed)
```

A pair whose time or value is `NaN` or `Inf` is dropped, and the rest of the line is drawn. A zero
is dropped from a series that has a positive value; a series that is zero at every time is drawn
one decade below the smallest positive value on the axis, or at `floatmin` of its element type
where no value is positive, as [`plot_conservation`](@ref) describes. A series of one value is drawn as
a marker. Where every value on the axis is the same, as where both series are zero, the axis
spans a decade on each side of it. The `t` axis spans `t[1]` to `t[end]` exactly, as for
[`plot_series`](@ref).

# Throws

- `ArgumentError` when `t`, `err` or `closed` holds no value, when no pair of `t` and `err`, or
  of `t` and `closed`, is finite, when `err` or `closed` holds a negative value, and when either
  is the single value zero: `log10` has no value there.
- `DimensionMismatch` when the three differ in length; the message names the shorter one.
"""
function plot_error end

@doc raw"""
    plot_convergence(h, err) -> Figure

The error `err` against the cell width `h`, one marker per pair, on logarithmic axes, with the
fitted line ``C h^p`` and the exponent `p` in the `y` axis' label.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_convergence([0.4, 0.2, 0.1, 0.05], errors)
```

`p` and ``\ln C`` are the slope and the intercept of the least-squares line through the pairs
``(\ln h_i, \ln e_i)`` whose `h` and `err` are positive and finite, and the label shows `p` to
three significant digits.

A pair whose `h` or `err` is `NaN` or `Inf` is dropped, and so is a pair with a zero, which has no
logarithm: it is neither drawn nor fitted. Where every error is the same value, as for an error that does not depend on
`h`, the `y` axis spans a decade on each side of it, as [`plot_conservation`](@ref) describes.

# Throws

- `ArgumentError` when `h` or `err` holds no value, when no pair of them is finite, when fewer
  than two pairs are positive and finite, when every `h` of those pairs is the same, so that no
  slope can be fitted, and when either holds a negative value.
- `DimensionMismatch` when `h` and `err` differ in length; the message names the shorter one.
"""
function plot_convergence end

@doc raw"""
    plot_cost(cost, err) -> Figure

The error `err` of each run against its wall-clock cost `cost`, one marker per run, on
logarithmic axes.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_cost(seconds, errors)
```

A run whose cost or error is `NaN` or `Inf` is dropped. A run with a zero cost or error is dropped
where that series has a positive value; a series that is zero in every run is drawn at `floatmin`
of its element type. An axis whose every value is the same, such as an error that is zero in
every run, spans a decade on each side of it, as [`plot_conservation`](@ref) describes.

# Throws

- `ArgumentError` when `cost` or `err` holds no value, when no pair of them is finite, when
  either holds a negative value, when either is the single value zero, because `log10` has no
  value there, and when no run that is left has both a place on the cost axis and a place on the
  error axis.
- `DimensionMismatch` when `cost` and `err` differ in length; the message names the shorter one.
"""
function plot_cost end

@doc raw"""
    animate_collision_evolution(path, run, frames; case, gamma = 0.0, nu = 1.0, bkw_t0 = 0.2,
        title = "", ref_label = "eq. Maxwellian", framerate = 12) -> path

Records a four-panel evolution animation of a single 1D or 2D collision run into `path` (`.gif` or
`.mp4`): the velocity distribution (top left), live conservation drifts (top right), live discrete
entropy ``S_h(t)`` (bottom left), and live velocity moments or cumulants (bottom right).

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
animate_collision_evolution("collision.gif", run, frames; case = "bkw", gamma = -3.0)
```

`run` is a `NamedTuple` carrying `t`, `mass`, `momentum` (vector in 1D, `2 × n` matrix in 2D),
`energy`, `entropy`, `grid_v`, `domain` (a positive scalar half-width, or in 1D also a 2-tuple
`(va, vb)` or `vdomain`), optional `edges` (required when frames carry particles), optional
`label`, and the 1D (`kappa3`/`kappa4`/`temperature`) or 2D (`T11`, `T22`, `M4`) moment histories.
In 2D, `case` selects `"bkw"`, `"ring"`, or anisotropic second moments (any other non-empty
string); `gamma` and `bkw_t0` apply to 2D cases and are validated on all calls.

Each element of `frames` carries 1-based `index`, `t`, `fs` (length `length(grid_v)` in 1D or
`length(grid_v) × length(grid_v)` in 2D), optional `v` and `w` (`nothing` for pure-spline frames),
and optional `ref`. Pure-spline frames render the spline curve (1D) or heatmap (2D) directly
without calling [`weighted_histogram_2d`](@ref), with a dashed magenta ``f_s = 0`` indicator where
undershoots occur.

# Throws

- `ArgumentError` when `frames` is empty, when `case` is empty, when `gamma`, `nu`, or `bkw_t0` is
  invalid, when `run` lacks required fields or `run.t` has fewer than two entries, when `domain` is
  not positive and finite (or not a valid 1D interval), when `framerate < 1`, when `v` is provided
  without `w` (or vice versa), when particle and pure-spline frames are mixed, when particle frames
  lack `run.edges`, or when a frame index is non-integer or out of bounds.
- `DimensionMismatch` when any history or frame array does not match `run.t`, `run.grid_v`, or the
  particle velocity and weight dimensions.
"""
function animate_collision_evolution end

@doc raw"""
    animate_collision_comparison(path, run1, run2, frames; case, gamma = 0.0, nu = 1.0,
        bkw_t0 = 0.2, title = "", ref_label = "eq. Maxwellian", framerate = 12) -> path

Records a six-panel comparison animation of two 1D or 2D collision runs into `path` (`.gif` or
`.mp4`): the velocity distributions of `run1` and `run2`, their spline difference
``f_{s,1} - f_{s,2}``, and synchronized live panels for conservation drifts, discrete entropy
``S_h(t)``, and velocity moments or cumulants.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
animate_collision_comparison("compare.gif", run1, run2, frames; case = "bkw", gamma = -3.0)
```

`run1` and `run2` have the fields of [`animate_collision_evolution`](@ref) and must share the same
velocity dimensionality, matching `domain` and `grid_v`, and overlapping time intervals. Each
element of `frames` carries `t`, 1-based `idx1` and `idx2`, `fs1`, `fs2`, optional `v1`/`w1` and
`v2`/`w2` (independently allowed to be `nothing` for particle-vs-spline or spline-vs-spline
comparisons), and optional `ref`.

# Throws

- `ArgumentError` when `frames` is empty, when `case` is empty, when `gamma`, `nu`, or `bkw_t0` is
  invalid, when either run lacks required fields or holds fewer than two times, when `run1` and
  `run2` differ in dimensionality, `domain`, or `grid_v` values, or share no overlapping time
  interval, when `domain` is invalid, when `framerate < 1`, when a frame index is non-integer or
  out of bounds, or when particle/weight presence is inconsistent.
- `DimensionMismatch` when any history or frame array does not match the grid or particle velocity
  and weight dimensions.
"""
function animate_collision_comparison end
