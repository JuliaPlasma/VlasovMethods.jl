module VlasovMethodsMakieExt

using CairoMakie: CairoMakie, Axis, Colorbar, Figure, Label, LineElement, Observable,
                  Point2, axislegend, barplot!, contour!, heatmap!, hist!, hlines!, lift,
                  lines!, record, scatter!, vlines!, xlims!, ylims!
using VlasovMethods: VlasovMethods, GridDistribution, ParticleDistribution, Snapshots,
                     SplineDistribution, anisotropy_decay_rate, bkw_fourth_moment,
                     breakpoints, decay_rate, weighted_histogram_2d

# `x` is periodic on `xdomain`, which is any object with a `first` and a `last`.
@inline function _wrap(x, xdomain)
    xa = first(xdomain)
    return xa + mod(x - xa, last(xdomain) - xa)
end

function VlasovMethods.plot_distribution(dist::GridDistribution)
    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "v")
    heatmap!(ax, dist.x, dist.v, dist.values)
    return fig
end

# The weighted particle histogram of `plot_distribution`: the cell edges in `x` and `v`, and the
# density of each of the `nx × nv` cells.
function _histogram(dist::ParticleDistribution{DT, 1, 1}, xdomain, vdomain,
        nx::Integer, nv::Integer) where {DT}
    # a domain end that is not finite leaves a cell index `NaN` or makes `range` refuse the
    # edges, and a reversed domain gives a negative density
    nx ≥ 1 && nv ≥ 1 || throw(ArgumentError("the cell counts must be positive"))
    all(isfinite, (first(xdomain), last(xdomain), first(vdomain), last(vdomain))) ||
        throw(ArgumentError("each domain must have finite ends"))
    first(xdomain) < last(xdomain) && first(vdomain) < last(vdomain) ||
        throw(ArgumentError("each domain must run from its lower to its upper end"))
    # `isempty` iterates a `ParticleList` and raises `BoundsError` on an empty list, so the
    # particle methods check its length directly. ParticleMethods K2 records the defect; the
    # fix is on its `main` and is not released.
    iszero(length(dist.particles)) && throw(ArgumentError("no particles to plot"))

    xa, xb = first(xdomain), last(xdomain)
    va, vb = first(vdomain), last(vdomain)
    hx = (xb - xa) / nx
    hv = (vb - va) / nv

    F = zeros(DT, nx, nv)
    for k in eachindex(dist.particles)
        x = dist.particles.x[1, k]
        v = dist.particles.v[1, k]
        w = dist.particles.w[1, k]
        # the wrap cannot place a non-finite position, no cell holds a `v` outside the domain,
        # and a non-finite weight would be the value of its whole cell
        isfinite(x) && va ≤ v < vb && isfinite(w) || continue
        # `mod(-1e-20, 2π) == 2π` in `Float64`, so the last cell needs the clamp.
        i = min(floor(Int, (_wrap(x, xdomain) - xa) / hx) + 1, nx)
        # `(v - va)/hv` can round up to `nv` for `v = prevfloat(vb)`, so the last cell needs the
        # clamp as well.
        j = min(floor(Int, (v - va) / hv) + 1, nv)
        F[i, j] += w / (hx * hv)
    end

    return range(xa, xb; length = nx + 1), range(va, vb; length = nv + 1), F
end

function VlasovMethods.plot_distribution(dist::ParticleDistribution{DT, 1, 1};
        xdomain, vdomain, nx::Integer = 100, nv::Integer = 100) where {DT}
    xedges, vedges, F = _histogram(dist, xdomain, vdomain, nx, nv)

    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "v")
    heatmap!(ax, xedges, vedges, F)
    return fig
end

function VlasovMethods.plot_particles(dist::ParticleDistribution{DT, 1, 1};
        xdomain, vdomain) where {DT}
    iszero(length(dist.particles)) && throw(ArgumentError("no particles to plot"))

    xa, xb = first(xdomain), last(xdomain)

    # `mod(-1e-20, 1.0) == 1.0` in `Float64` leaves a position at `xb`, which the half-open
    # domain excludes; the two ends of a periodic domain are one point, so it is plotted at `xa`.
    # A position that the wrap cannot place, a non-finite one, leaves `mod` as `NaN`, and neither
    # the `xb` test nor the axis places it: it is plotted as `NaN`.
    x = map(vec(dist.particles.x)) do x₀
        x̃ = _wrap(x₀, xdomain)
        x̃ == xb ? xa : x̃
    end

    fig = Figure()
    ax = Axis(fig[1, 1];
        xlabel = "x", ylabel = "v",
        limits = (xa, xb, first(vdomain), last(vdomain)))
    scatter!(ax, x, vec(dist.particles.v))
    return fig
end

function VlasovMethods.plot_particles(SS::Snapshots, ts::Integer, p::Integer;
        xdomain, vdomain)
    1 ≤ ts ≤ size(SS.X, 3) || throw(ArgumentError(
        "the saved times are 1:$(size(SS.X, 3)); got ts = $ts"))
    1 ≤ p ≤ size(SS.X, 4) || throw(ArgumentError(
        "the parameters are 1:$(size(SS.X, 4)); got p = $p"))

    xa, xb = first(xdomain), last(xdomain)

    # the wrap of the particle method above: the two ends of a periodic domain are one point, so a
    # position that wraps exactly to `xb` is plotted at `xa`
    x = map(SS.X[1, :, ts, p]) do x₀
        x̃ = _wrap(x₀, xdomain)
        x̃ == xb ? xa : x̃
    end

    fig = Figure()
    ax = Axis(fig[1, 1];
        xlabel = "x", ylabel = "v",
        limits = (xa, xb, first(vdomain), last(vdomain)))
    scatter!(ax, x, SS.V[1, :, ts, p])
    return fig
end

# The `t` axis of a figure over a whole run: it spans the first to the last time, `t₀` to `t₁`,
# with no padding. Where the two are not finite, or `t₀ < t₁` does not hold, such as for a series
# of one value, no span is set and Makie keeps its own limits. Returns whether the span is set.
function _time_limits!(ax, t₀, t₁)
    spanned = isfinite(t₀) && isfinite(t₁) && t₀ < t₁
    spanned && xlims!(ax, t₀, t₁)
    return spanned
end

# The span of the times `t` alone. Only a sorted `t` runs from `first(t)` to `last(t)`: on other
# abscissae, such as the parameters of a sweep in any order, the span would hide points, so Makie
# keeps its own limits. `issorted` orders a `NaN` after every number, and a sorted `t` between two
# finite ends holds only finite times, so a `t` that holds a time that is not finite has no span.
_time_limits!(ax, t::AbstractVector) = issorted(t) && _time_limits!(ax, first(t), last(t))

# The part of the line through the pairs of `t` and `y` within `t₀ ≤ t ≤ t₁`, for a sorted `t` of
# finite times: the pairs inside, and the values of the line at `t₀` and `t₁` where it reaches
# them. A line outside the span has no part in it.
function _clip_line(t, y, t₀, t₁)
    function value(s)
        i = searchsortedlast(t, s)
        t[i] == s && return y[i]
        return y[i] + (y[i + 1] - y[i]) * (s - t[i]) / (t[i + 1] - t[i])
    end
    pairs = vcat([(s, value(s)) for s in (t₀, t₁) if first(t) ≤ s ≤ last(t)],
        [(t[i], y[i]) for i in eachindex(t) if t₀ < t[i] < t₁])
    sort!(pairs; by = first)
    return first.(pairs), last.(pairs)
end

# The series of `plot_series` and of each group of `plot_groups`, and the labels of `plot_series`,
# checked before anything is drawn: an empty collection has no line to draw, an empty line holds
# no value, a line of another length would pair its values with the wrong abscissae, and a label
# count that differs from the series count would name the wrong lines.
function _check_series(t, series, labels)
    isempty(series) && throw(ArgumentError("no series to plot"))
    for y in series
        isempty(y) && throw(ArgumentError("a line holds no value"))
        length(y) == length(t) || throw(DimensionMismatch(
            "a series holds $(length(y)) values; the abscissae hold $(length(t))"))
    end
    isnothing(labels) || length(labels) == length(series) ||
        throw(DimensionMismatch(
            "the labels hold $(length(labels)) names; the series hold $(length(series)) lines"))
    return nothing
end

# The lines of `plot_series` and of `plot_groups` as they are drawn on the `y` axis of `yscale`.
# `log10` has no value at a negative number, which Makie refuses only when the figure is saved, so
# a negative value is refused here. A zero has no logarithm either: it is drawn as a `NaN`, where
# the line breaks, because Makie leaves a line that holds a zero out of the axis limits.
function _scaled_lines(series, yscale)
    yscale === log10 || return series
    return map(series) do y
        any(<(0), y) && throw(ArgumentError(
            "a line holds a negative value, which a logarithmic axis cannot show"))
        map(v -> iszero(v) ? oftype(float(v), NaN) : float(v), y)
    end
end

function VlasovMethods.plot_series(t::AbstractVector, series;
        labels = nothing, xlabel = "t", ylabel = "", yscale = identity)
    _check_series(t, series, labels)

    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = xlabel, ylabel = ylabel, yscale = yscale)
    for (i, y) in enumerate(_scaled_lines(series, yscale))
        if isnothing(labels)
            lines!(ax, t, y)
        else
            lines!(ax, t, y; label = string(labels[i]))
        end
    end
    isnothing(labels) || axislegend(ax)
    _time_limits!(ax, t)
    return fig
end

# The error of two series of different lengths, which names the shorter one: `a` and `b` pair a
# name with a length, and `what` names the entries that are counted.
function _mismatch(a::Pair, b::Pair, what)
    (short, nshort), (long, nlong) = last(a) < last(b) ? (a, b) : (b, a)
    return DimensionMismatch(
        "`$short` is shorter than `$long`: it holds $nshort $what, and `$long` holds $nlong")
end

# The arguments of a collision figure's series, checked before anything is drawn: each pairs its
# name with its values, an empty one holds nothing to draw, and one of another length than the
# first would pair its values with the wrong abscissae.
function _check_lengths(named::Pair...)
    for (name, y) in named
        isempty(y) && throw(ArgumentError("`$name` holds no value"))
    end
    first_name, first_values = first(named)
    for (name, y) in named
        length(y) == length(first_values) ||
            throw(_mismatch(name => length(y), first_name => length(first_values), "values"))
    end
    return nothing
end

# The pairs of `x` and `y` that have a place on the axes: a pair with a non-finite value is
# dropped. `xname` and `yname` name the two in the error of a series that keeps no pair.
# Iterates via `zip` so offset arrays and views work without requiring matching axes.
function _finite_pairs(x, y, xname, yname)
    Tx = isconcretetype(eltype(x)) ? eltype(x) : Float64
    Ty = isconcretetype(eltype(y)) ? eltype(y) : Float64
    xs = Tx[]
    ys = Ty[]
    for (xi, yi) in zip(x, y)
        if isfinite(xi) && isfinite(yi)
            push!(xs, Tx(xi))
            push!(ys, Ty(yi))
        end
    end
    isempty(xs) && throw(ArgumentError("no pair of `$xname` and `$yname` is finite"))
    return xs, ys
end

# The values of `y` on a logarithmic axis. `log10` has no value at a negative number, nor at the
# zero of a series of one value, so both are refused.
function _log_values(y, name)
    any(<(0), y) && throw(ArgumentError(
        "`$name` holds a negative value, which a logarithmic axis cannot show"))
    if length(y) == 1 && iszero(only(y))
        throw(ArgumentError(
            "`$name` holds the single value zero, which a logarithmic axis cannot show"))
    end
    return float.(y)
end

# The series `ys` that share one logarithmic axis, each as the mask of its pairs that are drawn
# and the values they are drawn at. A zero has no logarithm: in a series with a positive value it
# is dropped, as a non-finite value is, such as a drift at `t = 0`. A series that is zero at every
# pair, such as the drift of an exactly conserved quantity, is drawn one decade below the smallest
# positive value on the axis, or at `floatmin` of its element type where the axis holds none.
function _log_axis(ys)
    positive = (v for y in ys for v in y if v > 0)
    floor = isempty(positive) ? nothing : minimum(positive) / 10
    return map(ys) do y
        any(>(0), y) && return (y .> 0, y)
        T = eltype(y)
        level = isnothing(floor) ? floatmin(T) : max(T(floor), floatmin(T))
        return (trues(length(y)), fill(level, length(y)))
    end
end

# Makie widens a logarithmic range of zero width, every value at one `c`, to the decades between
# `c²` and one. The square underflows to zero for a `c` below about `1e-162`, such as the
# `floatmin` of an axis whose every series is zero, and overflows for a `c` above about `1e154`;
# Makie then refuses the limits when the figure is saved. `setlims!` gives such an axis one decade on each
# side of `c` instead, within the positive finite `Float64`s. `plotted` holds the values of each
# series on the axis.
function _flat_log_limits!(setlims!, ax, plotted)
    c = Float64(first(first(plotted)))
    all(y -> all(==(c), y), plotted) || return nothing
    setlims!(ax, max(c / 10, floatmin(Float64)), min(c * 10, floatmax(Float64)))
    return nothing
end

# One series on `ax`: a line, or a marker where the series holds one value, which a line cannot
# show. Line-only attributes (`linewidth`, `linestyle`) are dropped before calling `scatter!`.
function _series!(ax, x, y; kwargs...)
    if length(x) == 1
        scatter!(ax, x, y;
            (k => v for (k, v) in pairs(kwargs) if k !== :linewidth && k !== :linestyle)...)
    else
        lines!(ax, x, y; kwargs...)
    end
    return nothing
end

function VlasovMethods.plot_error(t::AbstractVector, err::AbstractVector,
        closed::AbstractVector)
    _check_lengths("t" => t, "err" => err, "closed" => closed)

    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "error", yscale = log10)
    series = (("err", err, "error"), ("closed", closed, "closed form"))
    checked = map(series) do (name, values, label)
        x, finite = _finite_pairs(t, values, "t", name)
        (label, x, _log_values(finite, name))
    end
    plotted = map(checked, _log_axis(map(last, checked))) do (label, x, _), (keep, y)
        _series!(ax, x[keep], y[keep]; label = label)
        y[keep]
    end
    _flat_log_limits!(ylims!, ax, plotted)
    _time_limits!(ax, t)
    axislegend(ax)
    return fig
end

function VlasovMethods.plot_convergence(h::AbstractVector, err::AbstractVector)
    _check_lengths("h" => h, "err" => err)
    x, y = _finite_pairs(h, err, "h", "err")
    # the values on the logarithmic axes, before the fit, so that a negative value is named as
    # such and not as a pair that the fit cannot use
    xs, ys = _log_values(x, "h"), _log_values(y, "err")

    # the least-squares line through the pairs whose logarithms are finite; a pair with a zero
    # has no logarithm, and is neither drawn nor fitted
    fitted = findall((xs .> 0) .& (ys .> 0))
    length(fitted) ≥ 2 || throw(ArgumentError(
        "fewer than two pairs of positive finite `h` and `err`, so no slope can be fitted"))
    lnh, lnerr = log.(x[fitted]), log.(y[fitted])
    # a test of the deviations from the mean cannot see equal widths: the rounded mean of three
    # or more equal values can miss each of them by an ulp
    allequal(lnh) &&
        throw(ArgumentError("every `h` is the same, so no slope can be fitted"))
    dh = lnh .- sum(lnh) / length(lnh)
    Shh = sum(abs2, dh)
    p = sum(dh .* lnerr) / Shh
    C = exp(sum(lnerr) / length(lnerr) - p * sum(lnh) / length(lnh))

    fig = Figure()
    ylabel = "error ∝ h^p, p = $(round(p; sigdigits = 3))"
    ax = Axis(fig[1, 1]; xlabel = "h", ylabel = ylabel, xscale = log10, yscale = log10)
    scatter!(ax, xs[fitted], ys[fitted])
    hs = sort(x[fitted])
    lines!(ax, hs, C .* hs .^ p)
    # the widths differ, so only the `y` axis can be flat: an error that is the same at each
    # width, which the fitted line of slope zero meets within rounding
    _flat_log_limits!(ylims!, ax, (ys[fitted],))
    return fig
end

function VlasovMethods.plot_cost(cost::AbstractVector, err::AbstractVector)
    _check_lengths("cost" => cost, "err" => err)
    x, y = _finite_pairs(cost, err, "cost", "err")

    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "wall-clock time", ylabel = "error",
        xscale = log10, yscale = log10)
    (xkeep, xs), = _log_axis((_log_values(x, "cost"),))
    (ykeep, ys), = _log_axis((_log_values(y, "err"),))
    keep = xkeep .& ykeep
    any(keep) || throw(ArgumentError(
        "no run has a positive `cost` and a positive `err`, so none has a place on both axes"))
    scatter!(ax, xs[keep], ys[keep])
    _flat_log_limits!(xlims!, ax, (xs[keep],))
    _flat_log_limits!(ylims!, ax, (ys[keep],))
    return fig
end

function VlasovMethods.plot_groups(t::AbstractVector, groups; xlabel = "t", ylabel = "",
        yscale = identity, colors = (:blue, :orange, :green))
    isempty(groups) && throw(ArgumentError("no group to plot"))
    length(colors) ≥ length(groups) || throw(DimensionMismatch(
        "the colours hold $(length(colors)) colours; the groups hold $(length(groups)) groups"))
    scaled = [(_check_series(t, series, nothing); _scaled_lines(series, yscale))
              for (_, series) in groups]

    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = xlabel, ylabel = ylabel, yscale = yscale)
    # every line of a group is drawn half transparent, so that the lines of a sweep read as a band
    shades = [(colour, 0.5) for (colour, _) in zip(colors, groups)]
    for (series, shade) in zip(scaled, shades)
        for y in series
            lines!(ax, t, y; color = shade)
        end
    end
    axislegend(ax, [LineElement(color = shade) for shade in shades],
        [string(name) for (name, _) in groups])
    _time_limits!(ax, t)
    return fig
end

function VlasovMethods.plot_damping(runs, reference; title = "",
        colors = (:steelblue, :firebrick))
    isempty(runs) && throw(ArgumentError("no run to plot"))
    length(colors) ≥ length(runs) || throw(DimensionMismatch(
        "the colours hold $(length(colors)) colours; the runs hold $(length(runs)) runs"))
    for run in runs
        _check_lengths("t" => run.t, "y" => run.y)
        length(run.peak_y) == length(run.peak_t) || throw(_mismatch(
            "peak_y" => length(run.peak_y), "peak_t" => length(run.peak_t), "values"))
    end
    _check_lengths("t" => reference.t, "y" => reference.y)

    fig = Figure(size = (1200, 500))
    ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "log|E₁|", title = title)
    for (run, colour) in zip(runs, colors)
        lines!(ax, run.t, run.y; color = colour, label = string(run.label))
        scatter!(ax, run.peak_t, run.peak_y; color = colour, markersize = 8)
    end
    # the runs are the simulation, and the reference line is cut at their span, so that the `y`
    # axis fits only what is drawn; a reference whose times are not sorted and finite is drawn whole
    t₀, t₁ = minimum(run -> first(run.t), runs), maximum(run -> last(run.t), runs)
    spanned = all(run -> issorted(run.t), runs) && _time_limits!(ax, t₀, t₁)
    t, y = reference.t, reference.y
    if spanned && issorted(t) && isfinite(first(t)) && isfinite(last(t))
        t, y = _clip_line(t, y, t₀, t₁)
    end
    lines!(ax, t, y; color = :black, linestyle = :dash, label = string(reference.label))
    axislegend(ax; position = :lb)
    return fig
end

function VlasovMethods.plot_phase_space(z::AbstractArray{<:Real, 3}, slices; xdomain, titles)
    size(z, 1) == 2 || throw(ArgumentError(
        "`z` holds $(size(z, 1)) rows; a 1D1V trajectory holds two, `x` and `v`"))
    size(z, 2) ≥ 1 || throw(ArgumentError("`z` holds no particle"))
    size(z, 3) ≥ 1 || throw(ArgumentError("`z` holds no time slice"))
    isempty(slices) && throw(ArgumentError("`slices` holds no slice"))
    for slice in slices
        1 ≤ slice ≤ size(z, 3) || throw(ArgumentError(
            "the time slices of `z` are 1:$(size(z, 3)); got $slice"))
    end
    length(titles) == length(slices) || throw(DimensionMismatch(
        "the titles hold $(length(titles)) titles; the slices hold $(length(slices)) slices"))

    # each particle keeps the colour of the sign of its first velocity, so that each half of the
    # cloud can be followed through the panels
    colours = ifelse.(z[2, :, 1] .>= 0, :steelblue, :firebrick)
    # the largest finite speed of every drawn slice; a non-finite velocity has no place on the
    # axis and is dropped, as `_finite_pairs` drops one, and Makie draws no marker for it
    speeds = (abs(v) for slice in slices for v in view(z, 2, :, slice) if isfinite(v))
    vmax = ceil(maximum(speeds; init = zero(eltype(z))))
    vmax > 0 || throw(ArgumentError(
        "no slice in `slices` holds a finite nonzero velocity, so the `v` axis has no extent"))
    xa, xb = first(xdomain), last(xdomain)
    limits = ((xa, xb), (-vmax, vmax))

    fig = Figure(size = (1500, 400))
    for (panel, (slice, title)) in enumerate(zip(slices, titles))
        ylabel = panel == 1 ? "v" : ""
        ax = Axis(fig[1, panel]; xlabel = "x", ylabel, title, limits)
        # the wrap of `plot_particles`: the two ends of a periodic domain are one point, so a
        # position that wraps exactly to `xb` is plotted at `xa`
        x = map(z[1, :, slice]) do x₀
            x̃ = _wrap(x₀, xdomain)
            x̃ == xb ? xa : x̃
        end
        scatter!(ax, x, z[2, :, slice]; color = colours, markersize = 2)
    end
    return fig
end

# The 201 points on which a projection panel draws `f` and `df`, and the 81 edges of its 80 bins.
function _velocity_grids(vdomain)
    va, vb = first(vdomain), last(vdomain)
    va < vb || throw(ArgumentError("`vdomain` is empty or reversed: $vdomain"))
    return range(va, vb; length = 201), range(va, vb; length = 81)
end

# The optional histogram of `v` (omitted when `v === nothing`) and the lines of `f` and `df` of
# one projection panel, with the legend in its top left corner where `legend` holds. `v` (when
# not `nothing`), `fvalues` and `dfvalues` are vectors, or observables of vectors for a panel of
# an animation.
function _projection_panel!(ax, v, fvalues, dfvalues, vgrid, edges; legend)
    if v !== nothing
        hist!(ax, v; bins = edges, normalization = :pdf, color = (:steelblue, 0.5),
            label = "particles")
        lines!(ax, vgrid, fvalues; color = :firebrick, label = "spline projection")
    else
        lines!(ax, vgrid, fvalues; color = :firebrick, label = "spline")
    end
    lines!(ax, vgrid, dfvalues; color = :black, linestyle = :dash, label = "derivative")
    legend && axislegend(ax; position = :lt)
    return nothing
end

_panel_has_particles(panel) = hasproperty(panel, :v) && panel.v !== nothing

function _panel_rhs_title(panel)
    if hasproperty(panel, :rhs_title) && panel.rhs_title !== nothing
        return string(panel.rhs_title)
    end
    return "right-hand side at " * string(panel.title)
end

function _validate_projection_entry(entry, kind::AbstractString)
    if _panel_has_particles(entry)
        isempty(entry.v) && throw(ArgumentError("the `v` of a $(kind) holds no value"))
        hasproperty(entry, :v̇) && entry.v̇ !== nothing ||
            throw(ArgumentError("a particle $(kind) must hold `v̇`"))
        length(entry.v̇) == length(entry.v) ||
            throw(_mismatch("v̇" => length(entry.v̇), "v" => length(entry.v), "values"))
    else
        hasproperty(entry, :rhs) && entry.rhs !== nothing ||
            throw(ArgumentError("a spline $(kind) must hold `rhs`"))
    end
    return nothing
end

function VlasovMethods.plot_velocity_projections(panels; vdomain)
    isempty(panels) && throw(ArgumentError("`panels` holds no panel"))
    panel_list = collect(panels)
    for panel in panel_list
        _validate_projection_entry(panel, "panel")
    end
    vgrid, edges = _velocity_grids(vdomain)
    xlimits = (first(vgrid), last(vgrid))

    fig = Figure(size = (700 * length(panel_list), 700))
    for (i, panel) in enumerate(panel_list)
        ax_sol = Axis(fig[1, i]; xlabel = "v", ylabel = "f", title = string(panel.title),
            limits = (xlimits, nothing))
        if _panel_has_particles(panel)
            _projection_panel!(
                ax_sol, panel.v, panel.f.(vgrid), panel.df.(vgrid), vgrid, edges;
                legend = i == 1)
            ax_rhs = Axis(fig[2, i]; xlabel = "v", ylabel = "v̇",
                title = _panel_rhs_title(panel),
                limits = (xlimits, _padded_limits(panel.v̇)))
            scatter!(ax_rhs, panel.v, panel.v̇; markersize = 2)
        else
            _projection_panel!(
                ax_sol, nothing, panel.f.(vgrid), panel.df.(vgrid), vgrid, edges;
                legend = i == 1)
            rhs_vals = panel.rhs.(vgrid)
            ax_rhs = Axis(fig[2, i]; xlabel = "v", ylabel = "∂ₜf",
                title = _panel_rhs_title(panel),
                limits = (xlimits, _padded_limits(rhs_vals)))
            lines!(ax_rhs, vgrid, rhs_vals; color = :steelblue)
        end
    end
    return fig
end

# The limits `(lo, hi)` of zero and the finite values of `values`, widened on both sides by 5 %
# of their width, or by 0.05 where every value is zero.
function _padded_limits(values)
    lo, hi = extrema(Iterators.filter(isfinite, values); init = (0.0, 0.0))
    span = hi - lo
    pad = (hi > lo && isfinite(span) ? span : 1.0) / 20
    ylo = isfinite(lo - pad) && isfinite(hi - (lo - pad)) ? lo - pad : lo
    yhi = isfinite(hi + pad) && isfinite((hi + pad) - ylo) ? hi + pad : hi
    return (ylo, yhi)
end

# The largest bar of the histogram of `v` on `edges`, normalised as a probability density as
# `hist!` normalises it: each bin is closed on the left and open on the right, and the values
# outside the bins, the last edge included, are not counted.
function _largest_density(v, edges)
    counts = zeros(Int, length(edges) - 1)
    for x in v
        bin = searchsortedlast(edges, x)
        1 ≤ bin < length(edges) && (counts[bin] += 1)
    end
    total = sum(counts)
    return total == 0 ? zero(step(edges)) : maximum(counts) / (total * step(edges))
end

# The figure of `animate_velocity_projections`, the indices of its frames, and a function that
# shows the frame of index `i` in the figure.
function _velocity_projection_animation(frames; vdomain)
    isempty(frames) && throw(ArgumentError("`frames` holds no frame"))
    frame_list = collect(frames)
    has_particles = _panel_has_particles(first(frame_list))
    for frame in frame_list
        _panel_has_particles(frame) == has_particles ||
            throw(ArgumentError("`frames` cannot mix particle and spline entries"))
        _validate_projection_entry(frame, "frame")
    end
    vgrid, edges = _velocity_grids(vdomain)
    xlimits = (first(vgrid), last(vgrid))

    current = Observable(1)
    show!(i) = (current[] = i)
    common(evaluated, key) = mapreduce(d -> eltype(d[key]), promote_type, evaluated)
    fig = Figure(size = (1200, 450))
    if has_particles
        let
            # every frame is evaluated before the first is drawn, so that the limits hold all of them
            evaluated = map(frame_list) do frame
                (v = frame.v, v̇ = frame.v̇, f = frame.f.(vgrid), df = frame.df.(vgrid),
                    title = string(frame.title))
            end
            # each series is a `Vector` of one element type over all frames: an observable keeps the type
            # of the first frame it shows and converts every later frame to it
            Tv = common(evaluated, :v)
            Tv̇ = common(evaluated, :v̇)
            Tf = common(evaluated, :f)
            Tdf = common(evaluated, :df)
            data = map(evaluated) do d
                (v = Vector{Tv}(d.v), points = Point2{promote_type(Tv, Tv̇)}.(d.v, d.v̇),
                    f = Vector{Tf}(d.f), df = Vector{Tdf}(d.df), title = d.title)
            end
            densities = (_largest_density(frame.v, edges) for frame in data)
            projection_limits = _padded_limits(Iterators.flatten((densities,
                (y for frame in data for y in frame.f),
                (y for frame in data for y in frame.df))))
            rhs_limits = (_padded_limits(v for frame in frame_list for v in frame.v),
                _padded_limits(v̇ for frame in frame_list for v̇ in frame.v̇))

            frame = lift(i -> data[i], current)
            ax = Axis(
                fig[1, 1]; xlabel = "v", ylabel = "f", title = lift(d -> d.title, frame),
                limits = (xlimits, projection_limits))
            _projection_panel!(ax, lift(d -> d.v, frame), lift(d -> d.f, frame),
                lift(d -> d.df, frame), vgrid, edges; legend = true)
            rhs = Axis(fig[1, 2]; xlabel = "v", ylabel = "v̇",
                title = lift(d -> "right-hand side at " * d.title, frame), limits = rhs_limits)
            scatter!(rhs, lift(d -> d.points, frame); markersize = 2)
            return fig, eachindex(data), show!
        end
    else
        let
            evaluated = map(frame_list) do frame
                (f = frame.f.(vgrid), df = frame.df.(vgrid), rhs = frame.rhs.(vgrid),
                    title = string(frame.title))
            end
            Tf = common(evaluated, :f)
            Tdf = common(evaluated, :df)
            Trhs = common(evaluated, :rhs)
            data = map(evaluated) do d
                (f = Vector{Tf}(d.f), df = Vector{Tdf}(d.df), rhs = Vector{Trhs}(d.rhs),
                    title = d.title)
            end
            projection_limits = _padded_limits(Iterators.flatten((
                (y for frame in data for y in frame.f),
                (y for frame in data for y in frame.df))))
            rhs_limits = (xlimits, _padded_limits(y for frame in data for y in frame.rhs))

            frame = lift(i -> data[i], current)
            ax = Axis(
                fig[1, 1]; xlabel = "v", ylabel = "f", title = lift(d -> d.title, frame),
                limits = (xlimits, projection_limits))
            _projection_panel!(ax, nothing, lift(d -> d.f, frame), lift(d -> d.df, frame),
                vgrid, edges; legend = true)
            rhs = Axis(fig[1, 2]; xlabel = "v", ylabel = "∂ₜf",
                title = lift(d -> "right-hand side at " * d.title, frame), limits = rhs_limits)
            lines!(rhs, vgrid, lift(d -> d.rhs, frame); color = :steelblue)
            return fig, eachindex(data), show!
        end
    end
end

function VlasovMethods.animate_velocity_projections(path::AbstractString, frames;
        vdomain, framerate = 10)
    fig, indices, show! = _velocity_projection_animation(frames; vdomain)
    record(show!, fig, path, indices; framerate)
    return path
end

include("collision_plotting.jl")

end
