# Plotting is a package extension. This file declares the plotting functions and documents them;
# `ext/VlasovMethodsMakieExt.jl` holds every method, so the package loads with no Makie
# installed, and each name is a function with no methods until `CairoMakie` is loaded.

@doc raw"""
    plot_distribution(dist) -> Figure
    plot_distribution(dist; xdomain, vdomain, nx = 100, nv = 100) -> Figure

A phase-space portrait of `dist` on one axis, `x` horizontally and `v` vertically.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_distribution(dist)
```

The one-argument method takes a [`GridDistribution`](@ref) and draws `dist.values` as a single
heatmap whose cells are centred on the grid's nodes, untransposed: the columns of the matrix are
the `v` nodes, so the figure and the matrix have the same orientation. The drawn `x` and `v`
ranges therefore extend half a cell width past the first and the last node of each grid.

The method with the two keywords takes a `ParticleDistribution` of one position and one
velocity dimension and draws the weighted particle histogram on `nx × nv` cells of `xdomain`
and `vdomain`. Cell `(i, j)` holds

```math
F_{ij} = \frac{1}{h_x h_v} \sum_k w_k ,
```

summed over the particles that fall in it, with ``h_x = (x_b - x_a) / n_x`` and
``h_v = (v_b - v_a) / n_v``, so the histogram integrates to the total weight of the particles
it keeps. A cell is half-open, `[x_a + (i-1) h_x, x_a + i h_x)` and likewise in `v`.

`xdomain` is periodic and `x` wraps into it. `vdomain` is bounded, and a particle outside it —
`v < v_a` or `v >= v_b` — is dropped from the histogram rather than clamped into an end cell,
and so is a particle with a non-finite `v`, which no cell holds. A particle with a non-finite
`x`, which the wrap cannot place, is dropped as well, and so is a particle with a non-finite
weight, which would make its whole cell `NaN` or infinite.
A distribution with no particles throws an `ArgumentError`, and so does a cell count that is not
positive, or a domain that does not run from its lower to its upper end or has an end that is not
finite.

There are no other keywords, and the two domains are required. Use the returned `Figure` to set
a title, a size or an axis label.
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
using VlasovMethods, CairoMakie
z = h5read(file, "z")
fig = plot_phase_space(z, [1, 67, 134, 201]; xdomain = (0.0, 1.0),
    titles = ["t = 0.0", "t = 6.6", "t = 13.3", "t = 20.0"])
```

`z` is the `(2, npart, ntime)` array of the trajectory that `run!(::SplittingMethod, h5file)` of
a 1D1V model writes: `z[1, :, s]` holds the positions and `z[2, :, s]` the velocities at time
slice `s`. Panel `i` draws slice `slices[i]`, with the positions wrapped into the periodic
`xdomain`, under the title `titles[i]`. Each particle keeps one colour in every panel: steel blue
where its velocity at the first time slice, `z[2, k, 1]`, is not negative, and fire brick where it
is, so that the filamentation of each half of the cloud reads apart. Every panel is limited to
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
    plot_velocity_projections(v, v̇, panels; vdomain,
        rhs_title = "right-hand side at t = 0") -> Figure

The right-hand side `v̇` of a velocity-only collision model at the velocities `v` as a scatter,
then one panel per element of `panels` with the particles' histogram, the spline projection and
its derivative, in a row of panels of one `Figure` of `1600 × 450` pixels.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
panels = map((1, length(t))) do s
    f = deepcopy(projection(z[:, s], dist, sdist))
    (v = z[:, s], f = f, df = derivative(f), title = "t = $(t[s])")
end
fig = plot_velocity_projections(v₀, v̇₀, panels; vdomain = (-10.0, 10.0))
```

`projection` writes into `sdist` and returns its spline, so a panel keeps a copy: without the
`deepcopy`, every panel draws the last projection.

The first panel, titled `rhs_title`, draws `v̇` against `v` with markers of size 2; a `v̇`
evaluated at another time than `t = 0` takes a title that names that time. Each element of
`panels` has the fields `v`, the particle velocities, `f` and `df`, two callables such as a spline
projection and its `derivative`, and `title`. Its panel draws the histogram of `v` on 80 equal
bins of `vdomain`, normalised as a probability density, and `f` and `df` on 201 points of
`vdomain`, `df` dashed; the first of these panels carries the legend in its top left corner.

# Throws

- `ArgumentError` when `v`, `v̇` or the `v` of a panel holds no value, when `panels` holds no
  panel, and when `vdomain` is empty or reversed.
- `DimensionMismatch` when `v̇` is not as long as `v`.
"""
function plot_velocity_projections end

@doc raw"""
    animate_velocity_projections(path, frames; vdomain, framerate = 10) -> path

The frames of a collision run as an animation in the file `path`: in each frame, the right-hand
side of the model as a scatter and the particles' histogram, the spline projection and its
derivative, the two panels of [`plot_velocity_projections`](@ref), in a `Figure` of
`1200 × 450` pixels. The extension of `path`, such as `.gif` or `.mp4`, selects the format.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
frames = map(eachindex(t)) do s
    f = deepcopy(projection(z[:, s], dist, sdist))
    (v = z[:, s], v̇ = v̇[:, s], f = f, df = derivative(f), title = "t = $(t[s])")
end
animate_velocity_projections("projections.gif", frames; vdomain = (-10.0, 10.0))
```

Each element of `frames` has the fields `v`, the particle velocities, `v̇`, the right-hand side
at `v`, `f` and `df`, two callables such as a spline projection and its `derivative`, and
`title`, such as the time of the frame. The left panel, titled "right-hand side at " followed by
`title`, draws `v̇` against `v` with markers of size 2; the right panel, titled `title`, draws the
histogram of `v` on 80 equal bins of `vdomain`, normalised as a probability density, and `f` and
`df` on 201 points of `vdomain`, `df` dashed, with the legend in its top left corner. The animation
shows `framerate` frames per second.

The limits of both panels are fixed over the animation, so that a frame can be compared with the
others. The left panel spans the range of every `v` of all frames horizontally and of every `v̇`
vertically; the right panel spans `vdomain` horizontally and the range of every value of the
histograms, `f` and `df` of all frames vertically. Each range includes zero and is widened on
both sides by 5 % of its width, or, where all its values are zero, by 0.05. A non-finite value
has no place on an axis and does not count. The right-hand side of a relaxing distribution can
shrink by orders of magnitude, so its later frames can lie close to zero on the left panel.

# Throws

- `ArgumentError` when `frames` holds no frame, when the `v` of a frame holds no value, and when
  `vdomain` is empty or reversed.
- `DimensionMismatch` when the `v̇` of a frame is not as long as its `v`.
"""
function animate_velocity_projections end

@doc raw"""
    plot_collision_distribution(f, g; xdomain, vdomain, nx = 100, nv = 100) -> Figure

The initial distribution `f` and the final distribution `g` of a collision run, in two panels of
one `Figure`, titled `initial` and `final`, with the Maxwellian of `f` drawn on each as a contour.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_collision_distribution(f, g; xdomain = (0.0, 1.0), vdomain = (-10.0, 10.0))
```

`f` and `g` are `ParticleDistribution`s of one position and one velocity dimension, and of one
element type. Each panel
is the weighted particle histogram of [`plot_distribution`](@ref) on `nx × nv` cells of
`xdomain` and `vdomain`, with the same cells, the same normalisation and the same particles
dropped, so each integrates to the total weight of the particles it keeps.

The contour is the Maxwellian that carries the mass, the momentum and the energy of `f`,
evaluated on the cell centres,

```math
M(x, v) = \frac{n}{\sqrt{2 \pi T}} \exp\left( - \frac{(v - u)^2}{2 T} \right) , \qquad
n = \frac{W}{x_b - x_a} , \quad
u = \frac{1}{W} \sum_k w_k v_k , \quad
T = \frac{1}{W} \sum_k w_k (v_k - u)^2 ,
```

with ``W = \sum_k w_k``, the sums running over the particles of `f` whose position, velocity and
weight are finite. A collision operator that conserves mass, momentum and energy relaxes a
spatially uniform `f` towards this Maxwellian, so the final panel shows how close `g` has come to
it.

# Throws

- `ArgumentError` when `nx` or `nv` is not positive, when a domain does not run from its lower
  to its upper end or has an end that is not finite, when `f` or `g` holds no particle, and when
  `f` has no positive mass or no positive temperature, which leaves no Maxwellian to draw.
"""
function plot_collision_distribution end

@doc raw"""
    plot_drift(t, (mass, momentum, energy); labels = ("mass", "momentum", "energy")) -> Figure

The relative drift of each conserved quantity against `t`, one line per quantity, on a
logarithmic `y` axis.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_drift(t, (mass, momentum, energy))
```

Each element of the second argument is the series of one quantity ``Q`` at the times `t`, and
its line is the drift relative to the initial value, ``|Q(t) - Q(t_1)| / |Q(t_1)|``.
`labels` names the lines in a legend, one label per quantity, in the same order; the default
names three, so fewer or more quantities need their own.

The drift at `t[1]` is zero, which a logarithmic axis cannot show. A zero drift is dropped from a
line that has a positive drift, as a pair whose time or drift is `NaN` or `Inf` is, and the rest
of the line is drawn. The line of a quantity whose drift is zero at every time, a quantity
conserved exactly, is drawn one decade below the smallest positive drift on the axis, or at the
smallest positive value of the element type, `floatmin`, where no drift is positive. A series of
one value has the single drift zero, and is refused. Where every value on the axis is the same
`c`, as where each quantity is conserved exactly, the axis spans a decade on each side of `c`,
within the positive finite `Float64`s. Makie's own limits would span the decades between `c²` and
one, and `c²` is zero for `floatmin` of `Float64`, so the figure would not save.

The `t` axis spans `t[1]` to `t[end]` exactly, with no padding, so that it starts at the initial
time, although the drift there is dropped, as for [`plot_series`](@ref).

# Throws

- `ArgumentError` when the second argument holds no quantity, when `t` or a quantity holds no
  value, when the initial value of a quantity is zero or not finite, so that its relative drift is
  not defined, when no pair of time and drift is finite, and when a drift is the single value
  zero.
- `DimensionMismatch` when a quantity is not as long as `t`, and when `labels` does not hold one
  label per quantity; the message names the shorter one.
"""
function plot_drift end

@doc raw"""
    plot_entropy(t, S) -> Figure

The entropy ``S_h`` against `t`, on a linear axis.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_entropy(t, S)
```

A pair whose time or entropy is `NaN` or `Inf` is dropped, and the rest of the line is drawn. A
series of one value is drawn as a marker. The `t` axis spans `t[1]` to `t[end]` exactly, as for
[`plot_series`](@ref).

# Throws

- `ArgumentError` when `t` or `S` holds no value, and when no pair of `t` and `S` is finite.
- `DimensionMismatch` when `t` and `S` differ in length; the message names the shorter one.
"""
function plot_entropy end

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
where no value is positive, as [`plot_drift`](@ref) describes. A series of one value is drawn as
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
`h`, the `y` axis spans a decade on each side of it, as [`plot_drift`](@ref) describes.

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
every run, spans a decade on each side of it, as [`plot_drift`](@ref) describes.

# Throws

- `ArgumentError` when `cost` or `err` holds no value, when no pair of them is finite, when
  either holds a negative value, when either is the single value zero, because `log10` has no
  value there, and when no run that is left has both a place on the cost axis and a place on the
  error axis.
- `DimensionMismatch` when `cost` and `err` differ in length; the message names the shorter one.
"""
function plot_cost end

@doc raw"""
    plot_landau_distribution(v_init, v_final, w, f_init, f_final, grid_v, edges;
        domain, title = "", subtitle_init = "Initial", subtitle_final = "Final",
        ref_init = nothing, ref_final = nothing, ref_label = "eq. Maxwellian",
        nlevels = 6) -> Figure

The initial and final 2D velocity distributions of a Landau collision run, drawn side by side on
`[-domain, domain]^2` with a shared colourbar (`Density f(v₁, v₂)`).

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_landau_distribution(v_init, v_final, w, f_init, f_final, grid_v, edges; domain = 3.2)
```

Each panel draws the weighted 2D particle histogram of [`weighted_histogram_2d`](@ref) on `edges`,
overlaid with solid white contours of the spline projection (`f_init`, `f_final`) sampled on
`grid_v × grid_v`, a dashed magenta ``f_s = 0`` contour where the spline projection takes negative
values, and optional dotted orange analytical contours (`ref_init`, `ref_final`) labelled
`ref_label`.

# Throws

- `ArgumentError` when `domain` is not positive and finite, when `nlevels < 1`, or when `grid_v`
  or `edges` has fewer than two points.
- `DimensionMismatch` when `v_init` or `v_final` does not match `2 × length(w)`, or when `f_init`,
  `f_final`, or a provided reference array does not match `length(grid_v) × length(grid_v)`.
"""
function plot_landau_distribution end

@doc raw"""
    plot_landau_conservation(runs; title = "") -> Figure

The conservation drifts of one or more 2D Landau runs against time `t` on a logarithmic `y` axis:
relative kinetic energy drift ``|\Delta E| / E_0``, Euclidean momentum drift ``\|\Delta P\|_2``,
and relative mass drift ``|\Delta M| / M_0``.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_landau_conservation((t = t, mass = mass, momentum = momentum, energy = energy,
    label = "Pairwise Landau"))
```

`runs` is either a single `NamedTuple` or a non-empty collection of `NamedTuple`s, each carrying
`t`, `mass`, `momentum` (`2 × n`), `energy`, and an optional `label`. The horizontal axis spans
the full time range `[min(t), max(t)]` with zero horizontal margin. Quantities whose drift is zero
at every time are drawn one decade below the smallest positive drift on the axis.

# Throws

- `ArgumentError` when `runs` is empty, when any run holds fewer than two time steps, or when an
  initial mass or energy is zero or non-finite.
- `DimensionMismatch` when the diagnostic arrays of a run do not match `length(t)` or `momentum`
  does not have two rows.
"""
function plot_landau_conservation end

@doc raw"""
    plot_landau_entropy(runs; title = "") -> Figure

Two-panel discrete collision entropy diagnostics for one or two 2D Landau runs against time `t`:
the left panel draws ``S_h(t)``; the right panel draws single-step entropy increments
``\Delta S_h = S_h(t_k) - S_h(t_{k-1})`` for a single run, or the method difference
``S_h^{(1)} - S_h^{(2)}`` on the common time grid when two runs are passed.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_landau_entropy((t = t, entropy = S, label = "Pairwise Landau"))
```

`runs` is either a single `NamedTuple` or a non-empty collection of `NamedTuple`s, each carrying
`t`, `entropy`, and an optional `label`. Each time axis spans `[min(t), max(t)]` with zero
horizontal margin.

# Throws

- `ArgumentError` when `runs` is empty or when a run holds fewer than two time steps.
- `DimensionMismatch` when `t` and `entropy` of a run differ in length.
"""
function plot_landau_entropy end

@doc raw"""
    plot_landau_moments(runs; case, gamma = 0.0, nu = 1.0, bkw_t0 = 0.2, title = "") -> Figure

Two-panel velocity-moment diagnostics for one or more 2D Landau runs against time `t`, spanning
`[min(t), max(t)]` with zero horizontal margin.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
fig = plot_landau_moments((t = t, T11 = T11, T22 = T22, M4 = M4, label = "Pairwise Landau");
    case = "bimaxwellian", gamma = 0.0)
```

For `case == "bkw"`, the left panel draws the fourth moment ``M_4(t)`` against the analytical
Maxwell-molecule curve [`bkw_fourth_moment`](@ref) (when `gamma == 0`) and the Maxwellian limit
``8 T_{\mathrm{eq}}^2``; the right panel draws the relative error against the exact curve (when
`gamma == 0`), the method difference ``M_4^{(1)} - M_4^{(2)}`` (when comparing two runs at
`gamma != 0`), or ``T_{11}(t)`` and ``T_{22}(t)`` (for a single run at `gamma != 0`).

For anisotropic cases such as `"bimaxwellian"` and `"double-maxwellian"`, the left panel draws
``T_{11}(t)`` and ``T_{22}(t)`` (with the exact ``\lambda = 8\nu`` curves when `gamma == 0`), and
the right panel draws ``|T_{11} - T_{22}|`` on a logarithmic axis together with the exponential
decay rate from [`anisotropy_decay_rate`](@ref).

The exact curves hold for the Maxwell molecules at density one, a run whose mass is one. The
anisotropy decays as ``e^{-8\nu (t - t_1)}`` from the first time ``t_1`` of the first run, and the
exact BKW curve takes `t = 0` as the BKW time `bkw_t0`.

# Throws

- `ArgumentError` when `runs` is empty or when a run holds fewer than two time steps.
- `DimensionMismatch` when `T11`, `T22`, or `M4` of a run differs in length from `t`.
"""
function plot_landau_moments end

@doc raw"""
    animate_landau_evolution(path, run, frames; case, gamma = 0.0, nu = 1.0, bkw_t0 = 0.2,
        title = "", ref_label = "eq. Maxwellian", framerate = 12) -> path

Records a combined four-panel animation of a single 2D Landau run into `path` (`.gif` or `.mp4`):
the 2D weighted particle histogram with spline projection contours and fixed colourbar (top left),
live conservation drifts (top right), live discrete entropy ``S_h(t)`` (bottom left), and live
velocity moments (bottom right).

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
animate_landau_evolution("landau.gif", run, frames; case = "bkw", gamma = -3.0)
```

`run` is a `NamedTuple` carrying `t`, `mass`, `momentum`, `energy`, `entropy`, `T11`, `T22`,
`M4`, `domain`, `edges`, `grid_v`, and optional `label`. Each element of `frames` carries `index`,
`t`, `v` (`2 × N`), `w` (`N`), `fs` (`length(grid_v) × length(grid_v)`), and optional `ref`
(matrix of the same size or `nothing`).

# Throws

- `ArgumentError` when `frames` is empty, when `run.t` has fewer than two entries, when `domain`
  is not positive and finite, or when `framerate < 1`.
- `DimensionMismatch` when a frame array does not match the grid or weight dimensions.
"""
function animate_landau_evolution end

@doc raw"""
    animate_landau_comparison(path, run1, run2, frames; case, gamma = 0.0, nu = 1.0,
        bkw_t0 = 0.2, title = "", ref_label = "eq. Maxwellian", framerate = 12) -> path

Records a combined six-panel comparison animation of two 2D Landau runs into `path` (`.gif` or
`.mp4`): the 2D velocity distributions of `run1` and `run2` with a shared colourbar and contours,
the spline difference ``f_{s,1} - f_{s,2}`` on a symmetric diverging colourbar, and synchronized
live panels for conservation drifts, discrete entropy ``S_h(t)``, and velocity moments.

Defined in a package extension: load `CairoMakie` to make it available.

```julia
using VlasovMethods, CairoMakie
animate_landau_comparison("compare.gif", run1, run2, frames; case = "bkw", gamma = -3.0)
```

`run1` and `run2` have the fields of [`animate_landau_evolution`](@ref). Each element of `frames`
carries `t`, `idx1`, `idx2`, `v1`, `w1`, `fs1`, `v2`, `w2`, `fs2`, and optional `ref`.

# Throws

- `ArgumentError` when `frames` is empty, when `run1.t` or `run2.t` has fewer than two entries,
  when `domain` is not positive and finite, or when `framerate < 1`.
- `DimensionMismatch` when a frame array does not match the grid or weight dimensions.
"""
function animate_landau_comparison end
