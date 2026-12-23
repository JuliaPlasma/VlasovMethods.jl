using CairoMakie
using OffsetArrays: OffsetArray, OffsetVector
using ParticleMethods: ParticleList
using ReducedComplexityModeling: ParameterSpace, Parameter
using Test
using VlasovMethods

# The rendering tests of the plotting extension. Loading CairoMakie activates
# `VlasovMethodsMakieExt`, where every method of the plotting functions is defined;
# `test/plotting.jl` asserts the other half of that split, that no plotting name has a method
# until this file's `using` has run.
#
# The axis holds the caller's plots in `ax.scene.plots` and its own furniture -- background,
# spines, ticks -- in `ax.blockscene.plots`, so the tests read the former.

const XDOMAIN = (0.0, 1.0)
const VDOMAIN = (-4.0, 4.0)

# one 1D1V particle of weight `w` at position `x` and velocity `v`
particle(x, v; w = 1.0) = ParticleDistribution(1, 1, ParticleList([x], [v], [w]))

# the one axis of the figure, which holds the one plot the caller asked for
function only_axis(fig)
    @test fig isa Figure
    @test length(fig.content) == 1
    ax = fig.content[1]
    @test ax isa Axis
    @test length(ax.scene.plots) == 1
    return ax
end

# the one plot the axis of `fig` holds
function only_plot(fig)
    return only_axis(fig).scene.plots[1]
end

# the matrix the heatmap of that axis is drawn from
function plotted_matrix(fig)
    plot = only_plot(fig)
    @test plot isa Heatmap
    return plot[3][]
end

# the phrase of the exception a call raises, so that two guards of the same kind are told apart
function message_of(f)
    try
        f()
        return "no exception"
    catch thrown
        return sprint(showerror, thrown)
    end
end

@testset "CairoMakie activates the extension" begin
    @test Base.get_extension(VlasovMethods, :VlasovMethodsMakieExt) isa Module
end

@testset "a grid distribution is one untransposed heatmap" begin
    nx, nv = 8, 5
    values = reshape(1.0:(nx * nv), nx, nv)
    dist = GridDistribution(values, XDOMAIN, VDOMAIN)

    fig = plot_distribution(dist)
    plot = only_plot(fig)

    # the columns of the matrix are the `v` nodes, so its transpose fails both of these
    @test size(plotted_matrix(fig)) == (nx, nv)
    @test plotted_matrix(fig) == values

    # the heatmap's cells are centred on the grid's nodes, not on the array's indices
    @test plot.args[][1] == dist.x
    @test plot.args[][2] == dist.v

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0
end

@testset "the histogram is drawn on the cell edges" begin
    nx, nv = 8, 5
    dist = particle(first(XDOMAIN) + 0.5 * (last(XDOMAIN) - first(XDOMAIN)) / nx, 0.0)

    plot = only_plot(plot_distribution(dist;
        xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv))

    # a matrix of `nx × nv` cell values is drawn on the `nx + 1` and `nv + 1` cell edges, so a
    # heatmap of the same matrix on `nx` nodes is not this one
    @test size(plot[3][]) == (nx, nv)
    @test plot[1][] == collect(range(first(XDOMAIN), last(XDOMAIN); length = nx + 1))
    @test plot[2][] == collect(range(first(VDOMAIN), last(VDOMAIN); length = nv + 1))
end

@testset "the histogram's cell counts default to 100 by 100" begin
    plot = only_plot(plot_distribution(particle(0.5, 0.0);
        xdomain = XDOMAIN, vdomain = VDOMAIN))

    @test size(plot[3][]) == (100, 100)
    @test length(plot[1][]) == 101
    @test length(plot[2][]) == 101
end

@testset "one particle in the middle of the first cell" begin
    nx, nv = 8, 8
    hx = (last(XDOMAIN) - first(XDOMAIN)) / nx
    hv = (last(VDOMAIN) - first(VDOMAIN)) / nv

    dist = particle(first(XDOMAIN) + 0.5 * hx, first(VDOMAIN) + 0.5 * hv)
    F = plotted_matrix(plot_distribution(dist;
        xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv))

    # the normalisation `1/(hx hv)` is what makes the histogram a density
    @test F[1, 1] == 1 / (hx * hv)
    @test count(!iszero, F) == 1
end

@testset "a particle one period away lands in the same cell" begin
    period = last(XDOMAIN) - first(XDOMAIN)
    nx, nv = 8, 8
    hx = period / nx
    hv = (last(VDOMAIN) - first(VDOMAIN)) / nv
    v = first(VDOMAIN) + 0.5 * hv

    wrapped = plotted_matrix(plot_distribution(
        particle(first(XDOMAIN) + 0.5 * hx + period, v);
        xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv))
    centre = plotted_matrix(plot_distribution(
        particle(first(XDOMAIN) + 0.5 * hx, v);
        xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv))

    @test wrapped == centre
    @test wrapped[1, 1] == 1 / (hx * hv)
end

@testset "a position below the domain lands in the last cell" begin
    nx, nv = 8, 8
    hx = (last(XDOMAIN) - first(XDOMAIN)) / nx
    hv = (last(VDOMAIN) - first(VDOMAIN)) / nv

    # `mod(-1e-20, 1.0) == 1.0` in Float64, so the cell index of this particle is one past the
    # last cell without the clamp
    dist = particle(first(XDOMAIN) - 1e-20, first(VDOMAIN) + 0.5 * hv)
    F = plotted_matrix(plot_distribution(dist;
        xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv))

    @test F[nx, 1] == 1 / (hx * hv)
    @test count(!iszero, F) == 1
end

@testset "a velocity one rounding step below the upper end lands in the last cell" begin
    nx, nv = 8, 8
    for T in (Float32, Float64)
        xa, xb, va, vb = T(0), T(1), T(-4), T(4)
        hx = (xb - xa) / nx
        hv = (vb - va) / nv
        v = prevfloat(vb)
        @test va ≤ v < vb

        # the half-open cells put this particle in the last cell, but `(v - va)/hv` rounds up to
        # `nv` in both precisions, so the index needs the same clamp as the position's
        dist = ParticleDistribution(1, 1, ParticleList(T[0.5], T[v], T[1]))
        F = plotted_matrix(plot_distribution(dist;
            xdomain = (xa, xb), vdomain = (va, vb), nx = nx, nv = nv))

        @test F[5, nv] == 1 / (hx * hv)
        @test count(!iszero, F) == 1
    end
end

@testset "a velocity outside the domain is dropped, not clamped" begin
    nx, nv = 8, 8
    hx = (last(XDOMAIN) - first(XDOMAIN)) / nx
    hv = (last(VDOMAIN) - first(VDOMAIN)) / nv
    w_inside = 0.25

    # `v = vb` and `v = va - hv` both lie outside the half-open cells; clamping either of them
    # into an end cell, or admitting `v = vb`, changes the sum below
    dist = ParticleDistribution(1, 1,
        ParticleList([0.25, 0.5, 0.75],
            [last(VDOMAIN), first(VDOMAIN) - hv, 0.0],
            [1.0, 1.0, w_inside]))
    F = plotted_matrix(plot_distribution(dist;
        xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv))

    @test sum(F) * hx * hv == w_inside
    @test count(!iszero, F) == 1
end

@testset "a non-finite position is dropped from the histogram" begin
    # the wrap maps `NaN` and `Inf` to `NaN`, which no cell index can be taken from
    w_inside = 0.25
    dist = ParticleDistribution(1, 1,
        ParticleList([NaN, Inf, 0.5], [0.0, 0.0, 0.0], [1.0, 1.0, w_inside]))
    nx, nv = 8, 8
    hx = (last(XDOMAIN) - first(XDOMAIN)) / nx
    hv = (last(VDOMAIN) - first(VDOMAIN)) / nv
    F = plotted_matrix(plot_distribution(dist;
        xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv))

    @test sum(F) * hx * hv == w_inside
    @test count(!iszero, F) == 1
end

@testset "a non-finite velocity is dropped from the histogram" begin
    # `va ≤ v < vb` is false for `NaN` and for either infinity, so no cell holds these
    w_inside = 0.25
    dist = ParticleDistribution(1, 1,
        ParticleList(fill(0.5, 4), [NaN, Inf, -Inf, 0.0], [1.0, 1.0, 1.0, w_inside]))
    nx, nv = 8, 8
    hx = (last(XDOMAIN) - first(XDOMAIN)) / nx
    hv = (last(VDOMAIN) - first(VDOMAIN)) / nv
    F = plotted_matrix(plot_distribution(dist;
        xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv))

    @test sum(F) * hx * hv == w_inside
    @test count(!iszero, F) == 1
end

@testset "a non-finite weight is dropped from the histogram" begin
    # the particles share one cell with a finite one, whose weight a `NaN` or `Inf` would hide
    w_inside = 0.25
    dist = ParticleDistribution(1, 1,
        ParticleList([0.5, 0.5, 0.5], [0.0, 0.0, 0.0], [NaN, Inf, w_inside]))
    nx, nv = 8, 8
    hx = (last(XDOMAIN) - first(XDOMAIN)) / nx
    hv = (last(VDOMAIN) - first(VDOMAIN)) / nv
    F = plotted_matrix(plot_distribution(dist;
        xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv))

    @test sum(F) * hx * hv == w_inside
    @test count(!iszero, F) == 1
end

@testset "plot_particles wraps x into the domain" begin
    period = last(XDOMAIN) - first(XDOMAIN)
    dist = ParticleDistribution(1, 1,
        ParticleList([0.25, 0.25 + period], [-1.0, 1.0], [0.5, 0.5]))

    fig = plot_particles(dist; xdomain = XDOMAIN, vdomain = VDOMAIN)
    ax = only_axis(fig)
    plot = ax.scene.plots[1]
    @test plot isa Scatter

    points = plot[1][]
    @test length(points) == 2
    @test all(p -> first(XDOMAIN) ≤ p[1] < last(XDOMAIN), points)
    @test first.(points) == [0.25, 0.25]
    @test last.(points) == [-1.0, 1.0]
    @test ax.limits[] == (first(XDOMAIN), last(XDOMAIN), first(VDOMAIN), last(VDOMAIN))
end

@testset "a position below the domain is plotted inside the half-open domain" begin
    # `mod(-1e-20, 1.0) == 1.0` in Float64, which is the upper end the half-open domain excludes
    points = only_plot(plot_particles(particle(first(XDOMAIN) - 1e-20, 0.0);
        xdomain = XDOMAIN, vdomain = VDOMAIN))[1][]

    @test length(points) == 1
    @test all(p -> first(XDOMAIN) ≤ p[1] < last(XDOMAIN), points)
end

@testset "a non-finite position is plotted as NaN" begin
    # the wrap cannot place these: `mod` maps them to `NaN`, the `xb` test is false for it, and
    # the axis skips it; neither is moved onto an end
    for bad in (NaN, Inf)
        points = only_plot(plot_particles(particle(bad, 0.0);
            xdomain = XDOMAIN, vdomain = VDOMAIN))[1][]

        @test length(points) == 1
        @test isnan(points[1][1])
    end
end

@testset "a distribution with no particles is refused" begin
    empty = ParticleDistribution(1, 1, 0)
    @test iszero(length(empty.particles))
    @test_throws ArgumentError plot_distribution(empty; xdomain = XDOMAIN, vdomain = VDOMAIN)
    @test_throws ArgumentError plot_particles(empty; xdomain = XDOMAIN, vdomain = VDOMAIN)
end

@testset "plot_distribution refuses a domain or a cell count that has no cells" begin
    dist = particle(0.5, 0.0)
    # a reversed domain gives a negative density, an empty `x` domain a `NaN` cell index, and an
    # empty `v` domain a histogram that drops every particle
    for (xdomain, vdomain) in (((1.0, 0.0), VDOMAIN), (XDOMAIN, (4.0, -4.0)),
        (XDOMAIN, (4.0, 4.0)))
        @test occursin("each domain must run from its lower to its upper end",
            message_of(() -> plot_distribution(dist; xdomain, vdomain)))
    end
    # an infinite end gives a `NaN` cell index, or edges that `range` refuses without naming the
    # domain
    for (xdomain, vdomain) in ((XDOMAIN, (-Inf, 1.0)), ((0.0, Inf), VDOMAIN),
        ((NaN, 1.0), VDOMAIN), (XDOMAIN, (-1.0, NaN)))
        @test occursin("each domain must have finite ends",
            message_of(() -> plot_distribution(dist; xdomain, vdomain)))
    end
    for (nx, nv) in ((0, 4), (4, 0))
        @test occursin("the cell counts must be positive",
            message_of(() -> plot_distribution(dist; xdomain = XDOMAIN, vdomain = VDOMAIN,
                nx, nv)))
    end
end

@testset "the axes are labelled x and v and carry no title" begin
    grid = GridDistribution(reshape(1.0:15.0, 5, 3), XDOMAIN, VDOMAIN)
    middle = particle(0.5, 0.0)

    for fig in (plot_distribution(grid),
        plot_distribution(middle; xdomain = XDOMAIN, vdomain = VDOMAIN),
        plot_particles(middle; xdomain = XDOMAIN, vdomain = VDOMAIN))
        ax = only_axis(fig)

        @test ax.xlabel[] == "x"
        @test ax.ylabel[] == "v"
        @test ax.title[] == ""
    end
end

# `plot_series` holds the `(x, y)` pairs a `lines!` was handed, so the axis carries one plot per
# series and the read-back of plot `i` is the `Point`s of that series against its times.
function series_axis(fig, nplots)
    @test fig isa Figure
    @test length(fig.content) == 1
    ax = fig.content[1]
    @test ax isa Axis
    @test length(ax.scene.plots) == nplots
    return ax
end
function series_points(fig, i)
    plot = series_axis(fig, 2).scene.plots[i]
    @test plot isa Lines
    return plot[1][]
end

@testset "plot_series draws each series against the times, $T" for T in (Float64, Float32)
    t = collect(T, 0:0.25:2)
    s1, s2 = sin.(t), cos.(t)

    # the axis labels default to `t` and nothing, and the keywords set them
    fig = plot_series(t, (s1, s2))
    ax = series_axis(fig, 2)
    @test ax.xlabel[] == "t"
    @test ax.ylabel[] == ""
    @test ax.title[] == ""
    p1, p2 = series_points(fig, 1), series_points(fig, 2)
    @test first.(p1) == t && last.(p1) == s1
    @test first.(p2) == t && last.(p2) == s2

    labelled = plot_series(t, (s1, s2); xlabel = "parameter", ylabel = "γ")
    @test series_axis(labelled, 2).xlabel[] == "parameter"
    @test series_axis(labelled, 2).ylabel[] == "γ"

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # a single series is one plot, and a vector of series is as good as a tuple
    @test length(series_axis(plot_series(t, (s1,)), 1).scene.plots) == 1
    @test length(series_axis(plot_series(t, [s1, s2]), 2).scene.plots) == 2

    # the labels name the lines in a legend, in the order of the series
    named = plot_series(t, (s1, s2); labels = ["sin", "cos"])
    @test length(named.content) == 2
    ax, legend = named.content
    @test ax isa Axis
    @test legend isa Legend
    @test [p.label[] for p in ax.scene.plots] == ["sin", "cos"]
    @test [e.label[] for e in only(legend.entrygroups[])[2]] == ["sin", "cos"]
    save(file, named)
    @test filesize(file) > 0

    # a label that is not a string names its line as a string
    by_symbol = plot_series(t, (s1, s2); labels = (:sin, :cos))
    @test [e.label[] for e in only(by_symbol.content[2].entrygroups[])[2]] == ["sin", "cos"]
    save(file, by_symbol)
    @test filesize(file) > 0

    # no labels, no legend
    @test length(fig.content) == 1

    # a label count that differs from the series count would name the wrong lines
    @test_throws DimensionMismatch plot_series(t, (s1, s2); labels = ["sin"])
    @test_throws DimensionMismatch plot_series(t, (s1,); labels = ["sin", "cos"])

    # an empty collection holds no line, and a time vector of the wrong length would pair the
    # values with the wrong abscissae
    @test_throws ArgumentError plot_series(t, ())
    @test_throws DimensionMismatch plot_series(t, (s1, s2[1:(end - 1)]))
    @test_throws DimensionMismatch plot_series(t, (vcat(s1, s1),))

    # an empty line holds no value and is refused before its length is compared with `t`, so an
    # empty line under an empty `t` is refused too, while a non-empty line under an empty `t` is
    # the length mismatch. The phrases tell the two `ArgumentError`s apart, which the type alone
    # does not.
    @test occursin("no series to plot", message_of(() -> plot_series(t, ())))
    @test occursin("a line holds no value", message_of(() -> plot_series(T[], (T[],))))
    @test occursin("a line holds no value", message_of(() -> plot_series(t, (T[],))))
    @test_throws DimensionMismatch plot_series(T[], ([one(T)],))
end

@testset "plot_series draws on the scale that yscale names, $T" for T in (Float64, Float32)
    t = collect(T, 1:5)
    decay = exp.(-t)

    # linear by default
    @test series_axis(plot_series(t, (decay,)), 1).yscale[] === identity

    labels = ["e", "2e"]
    logarithmic = plot_series(t, (decay, 2 .* decay); labels, xlabel = "epoch",
        ylabel = "loss", yscale = log10)
    ax = logarithmic.content[1]
    @test ax.yscale[] === log10
    @test ax.xlabel[] == "epoch"
    @test ax.ylabel[] == "loss"
    @test [last.(p[1][]) for p in ax.scene.plots] == [decay, 2 .* decay]
    file = tempname() * ".png"
    save(file, logarithmic)
    @test filesize(file) > 0
end

@testset "a log axis of plot_series and plot_groups refuses a negative value and breaks at a zero, $T" for T in (Float64, Float32)
    t = collect(T, 1:4)
    positive = T[1, 0.1, 0.01, 0.001]
    negative = T[1, 0.1, -0.01, 0.001]
    with_zero = T[1, 0.1, 0, 0.001]

    # a negative value in any line, at the call and not at `save`
    @test_throws ArgumentError plot_series(t, (positive, negative); yscale = log10)
    @test occursin("a line holds a negative value",
        message_of(() -> plot_series(t, (negative,); yscale = log10)))
    @test_throws ArgumentError plot_groups(t, ["a" => [positive], "b" => [negative]];
        yscale = log10)
    @test occursin("a line holds a negative value",
        message_of(() -> plot_groups(t, ["a" => [negative]]; yscale = log10)))

    # a zero is accepted, also as the single value of a line, and drawn as a `NaN`, where its
    # line breaks: Makie leaves a line that holds a zero out of the axis limits, which then miss
    # the line's smallest value, `0.001`
    expected = T[1, 0.1, NaN, 0.001]
    for ax in (only(plot_series(t, (with_zero,); yscale = log10).content),
        first(plot_groups(t, ["a" => [with_zero]]; yscale = log10).content))
        @test isequal(last.(only(ax.scene.plots)[1][]), expected)
        colorbuffer(ax.parent)
        @test ax.finallimits[].origin[2] < T(0.001)
    end
    # a linear axis draws the zero as it is
    @test last.(only(plot_series(t, (with_zero,)).content[1].scene.plots)[1][]) == with_zero
    file = tempname() * ".png"
    for fig in (plot_series(t, (positive, with_zero); yscale = log10),
        plot_series(T[1], (T[0],); yscale = log10),
        plot_groups(t, ["a" => [positive], "b" => [with_zero]]; yscale = log10))
        save(file, fig)
        @test filesize(file) > 0
    end

    # a linear axis shows a negative value
    @test plot_series(t, (negative,)) isa Figure
    @test plot_series(t, (negative,); yscale = identity) isa Figure
    @test plot_groups(t, ["a" => [negative]]; yscale = identity) isa Figure
end

@testset "plot_groups draws every line of a group in its colour, $T" for T in (Float64, Float32)
    t = collect(T, 0:0.25:2)
    a1, a2, b1 = sin.(t), cos.(t), t .^ 2
    shade(colour) = Makie.to_color((colour, 0.5))

    fig = plot_groups(t, ["HFM" => [a1, a2], "ROM" => [b1]]; ylabel = "W")
    @test fig isa Figure
    @test length(fig.content) == 2
    ax, legend = fig.content
    @test ax isa Axis
    @test legend isa Legend
    @test ax.xlabel[] == "t"
    @test ax.ylabel[] == "W"
    @test ax.title[] == ""
    @test ax.yscale[] === identity

    # one line per series, in the order of the groups and of their series, each against `t`
    @test length(ax.scene.plots) == 3
    @test all(p -> p isa Lines, ax.scene.plots)
    @test all(p -> first.(p[1][]) == t, ax.scene.plots)
    @test [last.(p[1][]) for p in ax.scene.plots] == [a1, a2, b1]

    # the lines of a group share its colour at half opacity, and the legend holds one entry
    # per group, of that colour, in the axis' top right corner
    @test [p.color[] for p in ax.scene.plots] == shade.([:blue, :blue, :orange])
    entries = only(legend.entrygroups[])[2]
    @test [e.label[] for e in entries] == ["HFM", "ROM"]
    @test [Makie.to_color(only(e.elements).linecolor[]) for e in entries] ==
          shade.([:blue, :orange])
    @test (legend.halign[], legend.valign[]) == (:right, :top)

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # three groups take the three default colours, and `colors` and `yscale` replace the defaults
    three = plot_groups(t, ["a" => [a1], "b" => [a2], "c" => [b1]])
    @test [p.color[] for p in three.content[1].scene.plots] ==
          shade.([:blue, :orange, :green])
    custom = plot_groups(t, ["a" => [a1 .+ 2], "b" => [b1 .+ 1]]; xlabel = "κ",
        yscale = log10, colors = (:red, :black))
    @test custom.content[1].yscale[] === log10
    @test custom.content[1].xlabel[] == "κ"
    @test [p.color[] for p in custom.content[1].scene.plots] == shade.([:red, :black])
    save(file, custom)
    @test filesize(file) > 0

    # a `Dict` of groups is drawn, and a name that is not a string labels its entry as a string
    from_dict = plot_groups(t, Dict("a" => [a1]))
    @test only(only(from_dict.content[2].entrygroups[])[2]).label[] == "a"
    save(file, from_dict)
    @test filesize(file) > 0
    by_symbol = plot_groups(t, [:HFM => [a1], :ROM => [b1]])
    @test [e.label[] for e in only(by_symbol.content[2].entrygroups[])[2]] == ["HFM", "ROM"]
    save(file, by_symbol)
    @test filesize(file) > 0

    # nothing to draw, a group with no line, an empty line, a line of another length, and more
    # groups than colours
    no_group = Pair{String, Vector{Vector{T}}}[]
    @test_throws ArgumentError plot_groups(t, no_group)
    @test occursin("no group to plot", message_of(() -> plot_groups(t, no_group)))
    no_line = ["a" => Vector{T}[]]
    @test_throws ArgumentError plot_groups(t, no_line)
    @test occursin("no series to plot", message_of(() -> plot_groups(t, no_line)))
    empty_line = ["a" => [T[]]]
    @test_throws ArgumentError plot_groups(t, empty_line)
    @test occursin("a line holds no value", message_of(() -> plot_groups(t, empty_line)))
    @test_throws DimensionMismatch plot_groups(t, ["a" => [a1], "b" => [b1[1:(end - 1)]]])
    four = ["a" => [a1], "b" => [a2], "c" => [b1], "d" => [a1]]
    @test_throws DimensionMismatch plot_groups(t, four)
    @test occursin("the colours hold 3 colours; the groups hold 4 groups",
        message_of(() -> plot_groups(t, four)))
    four_colours = plot_groups(t, four; colors = (:red, :blue, :green, :black))
    @test length(four_colours.content[1].scene.plots) == 4
end

@testset "plot_damping draws the runs, their peaks and a reference, $T" for T in (Float64, Float32)
    t = collect(T, 0:0.5:10)
    run1 = (t = t, y = -T(0.15) .* t, peak_t = T[2, 6], peak_y = T[-0.3, -0.9],
        label = "nv = 1025")
    run2 = (t = t, y = -T(0.16) .* t, peak_t = T[3], peak_y = T[-0.48], label = "nv = 2049")
    reference = (t = T[2, 10], y = T[-0.3, -1.5], label = "γ = -0.1533")

    fig = plot_damping([run1, run2], reference; title = "k = 0.50")
    @test fig isa Figure
    @test fig.scene.viewport[].widths == [1200, 500]
    @test length(fig.content) == 2
    ax, legend = fig.content
    @test ax isa Axis
    @test legend isa Legend
    @test ax.xlabel[] == "t"
    @test ax.ylabel[] == "log|E₁|"
    @test ax.title[] == "k = 0.50"

    # a line and a scatter of the peaks per run, in its colour, then the dashed black reference
    plots = ax.scene.plots
    @test [typeof(p) <: Lines for p in plots] == [true, false, true, false, true]
    @test [typeof(p) <: Scatter for p in plots] == [false, true, false, true, false]
    @test last.(plots[1][1][]) == run1.y && first.(plots[1][1][]) == t
    @test first.(plots[2][1][]) == run1.peak_t && last.(plots[2][1][]) == run1.peak_y
    @test last.(plots[3][1][]) == run2.y
    @test first.(plots[4][1][]) == run2.peak_t
    @test first.(plots[5][1][]) == reference.t && last.(plots[5][1][]) == reference.y
    @test [p.color[] for p in plots] ==
          Makie.to_color.([:steelblue, :steelblue, :firebrick, :firebrick, :black])
    @test all(==(8), plots[2].markersize[]) && all(==(8), plots[4].markersize[])
    @test plots[1].linestyle[] === nothing
    @test plots[5].linestyle[] !== nothing
    @test [plots[i].label[] for i in (1, 3, 5)] == ["nv = 1025", "nv = 2049", "γ = -0.1533"]
    @test [e.label[] for e in only(legend.entrygroups[])[2]] ==
          ["nv = 1025", "nv = 2049", "γ = -0.1533"]
    @test (legend.halign[], legend.valign[]) == (:left, :bottom)

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # a label that is not a string names its line as a string
    by_symbol = plot_damping([(run1..., label = :run1)], (reference..., label = :textbook))
    @test [e.label[] for e in only(by_symbol.content[2].entrygroups[])[2]] ==
          ["run1", "textbook"]
    save(file, by_symbol)
    @test filesize(file) > 0

    # the title defaults to none, a run with no peak draws an empty scatter, and `colors`
    # replaces the two defaults
    bare = plot_damping([(run1..., peak_t = T[], peak_y = T[])], reference;
        colors = (:red,))
    @test bare.content[1].title[] == ""
    @test isempty(bare.content[1].scene.plots[2][1][])
    @test bare.content[1].scene.plots[1].color[] == Makie.to_color(:red)
    save(file, bare)
    @test filesize(file) > 0

    # nothing to draw, a series or a reference of another length, peaks of two lengths, and more
    # runs than colours
    @test_throws ArgumentError plot_damping(typeof(run1)[], reference)
    @test occursin("no run to plot", message_of(() -> plot_damping(typeof(run1)[], reference)))
    @test_throws ArgumentError plot_damping([(run1..., t = T[], y = T[])], reference)
    @test occursin("`t` holds no value",
        message_of(() -> plot_damping([(run1..., t = T[], y = T[])], reference)))
    @test_throws DimensionMismatch plot_damping([(run1..., y = run1.y[2:end])], reference)
    @test occursin("`y` is shorter than `t`",
        message_of(() -> plot_damping([(run1..., y = run1.y[2:end])], reference)))
    @test_throws DimensionMismatch plot_damping([(run1..., peak_y = T[-0.3])], reference)
    @test occursin("`peak_y` is shorter than `peak_t`",
        message_of(() -> plot_damping([(run1..., peak_y = T[-0.3])], reference)))
    @test_throws DimensionMismatch plot_damping([run1], (reference..., y = T[-0.3]))
    @test_throws ArgumentError plot_damping([run1], (reference..., t = T[], y = T[]))
    @test_throws DimensionMismatch plot_damping([run1, run2, run1], reference)
    @test occursin("the colours hold 2 colours; the runs hold 3 runs",
        message_of(() -> plot_damping([run1, run2, run1], reference)))
end

@testset "plot_phase_space draws one panel per slice, $T" for T in (Float64, Float32)
    # three particles over four slices: the second starts at a negative velocity, the third at
    # zero, the first leaves the domain to the right and the third to the left, and the speeds
    # grow past those of the first slice
    z = zeros(T, 2, 3, 4)
    z[1, :, 1] = T[0.25, 0.5, 0.75]
    z[2, :, 1] = T[1.5, -2.25, 0]
    for s in 2:4
        z[1, :, s] = z[1, :, 1] .+ T[0.5, 0, -1] .* (s - 1)
        z[2, :, s] = T[-1, 1, 1] .* z[2, :, 1] .* s
    end

    fig = plot_phase_space(z, [1, 2, 4]; xdomain = (T(0), T(1)), titles = ["a", "b", "c"])
    @test fig isa Figure
    @test fig.scene.viewport[].widths == [1500, 400]
    @test length(fig.content) == 3
    @test all(ax -> ax isa Axis, fig.content)
    @test [ax.title[] for ax in fig.content] == ["a", "b", "c"]
    @test [ax.xlabel[] for ax in fig.content] == ["x", "x", "x"]
    @test [ax.ylabel[] for ax in fig.content] == ["v", "", ""]
    # the largest |v| of the drawn slices, 9 in the last one, where the first reaches 2.25
    @test all(ax -> ax.limits[] == ((T(0), T(1)), (-T(9), T(9))), fig.content)
    # a slice that is not drawn sets no limit: slice 2 reaches 4.5, rounded up to 5
    @test all(ax -> ax.limits[] == ((T(0), T(1)), (-T(5), T(5))),
        plot_phase_space(z, [1, 2]; xdomain = (T(0), T(1)), titles = ["a", "b"]).content)

    for (ax, s) in zip(fig.content, (1, 2, 4))
        plot = only(ax.scene.plots)
        @test plot isa Scatter
        @test all(==(2), plot.markersize[])
        @test first.(plot[1][]) == mod.(z[1, :, s], T(1))
        @test last.(plot[1][]) == z[2, :, s]
        # the colour follows the sign of the first velocity, not of the slice's own
        @test plot.color[] == Makie.to_color.([:steelblue, :firebrick, :steelblue])
    end
    @test first.(only(fig.content[3].scene.plots)[1][]) == T[0.75, 0.5, 0.75]

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # rows other than `x` and `v`, no particle, no slice, a slice outside `z`, and a title count
    # that differs from the slice count
    draw(z, slices, titles) = () -> plot_phase_space(z, slices; xdomain = (0, 1), titles)
    @test_throws ArgumentError draw(zeros(T, 3, 3, 4), [1], ["a"])()
    @test occursin("`z` holds 3 rows", message_of(draw(zeros(T, 3, 3, 4), [1], ["a"])))
    @test_throws ArgumentError draw(zeros(T, 2, 0, 4), [1], ["a"])()
    @test occursin("`z` holds no particle", message_of(draw(zeros(T, 2, 0, 4), [1], ["a"])))
    @test_throws ArgumentError draw(zeros(T, 2, 3, 0), Int[], String[])()
    @test occursin("`z` holds no time slice",
        message_of(draw(zeros(T, 2, 3, 0), Int[], String[])))
    @test_throws ArgumentError draw(z, Int[], String[])()
    @test occursin("`slices` holds no slice", message_of(draw(z, Int[], String[])))
    for slice in (0, 5)
        @test_throws ArgumentError draw(z, [slice], ["a"])()
        @test occursin("the time slices of `z` are 1:4; got $slice",
            message_of(draw(z, [slice], ["a"])))
    end
    @test length(draw(z, [4], ["a"])().content) == 1
    @test_throws DimensionMismatch draw(z, [1, 2], ["a"])()
    @test occursin("the titles hold 1 titles; the slices hold 2 slices",
        message_of(draw(z, [1, 2], ["a"])))
end

@testset "plot_phase_space limits v by the finite speeds of the drawn slices, $T" for T in (Float64, Float32)
    z = zeros(T, 2, 2, 3)
    z[1, :, :] .= T(0.5)

    # a non-finite velocity in the first slice is dropped: the limits come from the finite
    # speeds, here 3.5 in the last slice, and the figure is saved
    z[2, :, 1] = T[NaN, 0.25]
    z[2, :, 2] = T[Inf, -1]
    z[2, :, 3] = T[-3.5, 1]
    fig = plot_phase_space(z, [1, 2, 3]; xdomain = (T(0), T(1)), titles = ["a", "b", "c"])
    @test all(ax -> ax.limits[] == ((T(0), T(1)), (-T(4), T(4))), fig.content)
    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # every drawn velocity zero, or none finite, leaves the `v` axis no extent
    draw(z, slices) = () -> plot_phase_space(z, slices; xdomain = (0, 1),
        titles = string.(slices))
    for still in (zeros(T, 2, 2, 3), fill(T(NaN), 2, 2, 3))
        @test_throws ArgumentError draw(still, [1, 3])()
        @test occursin("no slice in `slices` holds a finite nonzero velocity",
            message_of(draw(still, [1, 3])))
    end
    # a nonzero velocity in a slice that is not drawn does not help
    z[2, :, 1] .= 0
    @test_throws ArgumentError draw(z, [1])()
end

@testset "plot_phase_space plots a position below the domain inside the half-open domain" begin
    # `mod(-1e-20, 1.0) == 1.0` in Float64, which is the upper end the half-open domain excludes
    z = reshape([first(XDOMAIN) - 1e-20, 0.0, 0.5, 1.0], 2, 2, 1)
    points = only(only(plot_phase_space(z, [1]; xdomain = XDOMAIN,
        titles = ["a"]).content).scene.plots)[1][]

    @test first.(points) == [first(XDOMAIN), 0.5]
end

@testset "plot_velocity_projections draws each right-hand side below its solution, $T" for T in (Float64, Float32)
    f(x) = 1 - x^2 / 4
    df(x) = -x / 2
    panels = [
        (v = T[-1, 0, 1.5], v̇ = T[3, 0, -3], f, df, title = "t = 0.00"),
        (v = T[-0.5, 0.5, 1, 1.5], v̇ = T[0.01, 0, -0.02, 0.005],
            f = x -> 2f(x), df = x -> 2df(x), title = "t = 1.00")]
    fig = plot_velocity_projections(panels; vdomain = (T(-2), T(2)))
    @test fig isa Figure
    @test fig.scene.viewport[].widths == [1400, 700]
    axes = filter(c -> c isa Axis, fig.content)
    @test length(axes) == 4
    # order of creation: (sol 1, rhs 1, sol 2, rhs 2), with row 1 solution and row 2 rhs
    ax_sol1, ax_rhs1, ax_sol2, ax_rhs2 = axes
    @test [ax.title[] for ax in axes] ==
          ["t = 0.00", "right-hand side at t = 0.00",
        "t = 1.00", "right-hand side at t = 1.00"]
    @test [ax.xlabel[] for ax in axes] == ["v", "v", "v", "v"]
    @test [ax.ylabel[] for ax in axes] == ["f", "v̇", "f", "v̇"]

    # solution panels sit in row 1 above their right-hand-side panels in row 2
    @test ax_sol1.layoutobservables.suggestedbbox[].origin[2] >
          ax_rhs1.layoutobservables.suggestedbbox[].origin[2]
    @test ax_sol2.layoutobservables.suggestedbbox[].origin[2] >
          ax_rhs2.layoutobservables.suggestedbbox[].origin[2]
    @test ax_sol1.layoutobservables.suggestedbbox[].origin[1] <
          ax_sol2.layoutobservables.suggestedbbox[].origin[1]

    # every panel spans `vdomain` horizontally; each right-hand side panel spans its own `v̇`
    # vertically, widened by 5 % of the width on both sides: -3 to 3 by 0.3, and -0.02 to 0.01 by
    # 0.0015. The limits are computed in `T`, so they hold to a few ulps of `T`.
    rtol = 8 * eps(T)
    for ax in axes
        @test all(isapprox.(
            (ax.finallimits[].origin[1], ax.finallimits[].widths[1]), (-2, 4);
            rtol))
    end
    for (ax, (ylo, height)) in ((ax_rhs1, (-3.3, 6.6)), (ax_rhs2, (-0.0215, 0.033)))
        @test ax.finallimits[].origin[2] ≈ ylo rtol = rtol
        @test ax.finallimits[].widths[2] ≈ height rtol = rtol
    end

    vgrid = range(T(-2), T(2); length = 201)
    for (ax_sol, ax_rhs, panel) in ((ax_sol1, ax_rhs1, panels[1]), (
        ax_sol2, ax_rhs2, panels[2]))
        histogram, projection, derivative = ax_sol.scene.plots
        @test histogram isa Hist
        @test histogram[1][] == panel.v
        @test histogram.bins[] == range(T(-2), T(2); length = 81)
        @test histogram.normalization[] == :pdf
        @test projection isa Lines
        @test first.(projection[1][]) ≈ vgrid
        @test last.(projection[1][]) ≈ panel.f.(vgrid)
        @test derivative isa Lines
        @test projection.linestyle[] === nothing
        @test derivative.linestyle[] == Makie.to_linestyle(:dash)
        @test last.(derivative[1][]) ≈ panel.df.(vgrid)

        rhs_plot = only(ax_rhs.scene.plots)
        @test rhs_plot isa Scatter
        @test all(==(2), rhs_plot.markersize[])
        @test first.(rhs_plot[1][]) == panel.v
        @test last.(rhs_plot[1][]) == panel.v̇
    end
    # the legend sits in the first projection panel only
    @test count(c -> c isa Legend, fig.content) == 1

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0
    rm(file)

    # single panel with custom rhs_title
    single = plot_velocity_projections(
        [(panels[2]..., rhs_title = "custom rhs at t = 1.00")]; vdomain = (T(-2), T(2)))
    @test single.scene.viewport[].widths == [700, 700]
    @test [ax.title[] for ax in single.content if ax isa Axis] ==
          ["t = 1.00", "custom rhs at t = 1.00"]

    # pure B-spline panels (v = nothing, callable rhs)
    spline_panels = [
        (v = nothing, rhs = x -> T(-2) * x, f, df, title = "t = 0.00"),
        (v = nothing, rhs = x -> T(-0.02) * x,
            f = x -> T(0.5) * f(x), df = x -> T(0.5) * df(x),
            title = "t = 1.00")]
    sfig = plot_velocity_projections(spline_panels; vdomain = (T(-2), T(2)))
    saxes = filter(c -> c isa Axis, sfig.content)
    @test length(saxes) == 4
    @test [ax.ylabel[] for ax in saxes] == ["f", "∂ₜf", "f", "∂ₜf"]
    @test length(saxes[1].scene.plots) == 2
    @test all(p -> p isa Lines, saxes[1].scene.plots)
    srhs1 = only(saxes[2].scene.plots)
    srhs2 = only(saxes[4].scene.plots)
    @test srhs1 isa Lines
    @test srhs2 isa Lines
    @test last.(srhs1[1][]) ≈ spline_panels[1].rhs.(vgrid)
    @test last.(srhs2[1][]) ≈ spline_panels[2].rhs.(vgrid)
    # -4 to 4 widened by 0.4, and -0.04 to 0.04 widened by 0.004, over `vdomain`
    for (ax, (ylo, height)) in ((saxes[2], (-4.4, 8.8)), (saxes[4], (-0.044, 0.088)))
        @test all(isapprox.(
            (ax.finallimits[].origin[1], ax.finallimits[].widths[1]), (-2, 4);
            rtol))
        @test ax.finallimits[].origin[2] ≈ ylo rtol = rtol
        @test ax.finallimits[].widths[2] ≈ height rtol = rtol
    end
    sfile = tempname() * ".png"
    save(sfile, sfig)
    @test filesize(sfile) > 0
    rm(sfile)

    draw(ps; vdomain = (-2, 2)) = () -> plot_velocity_projections(ps; vdomain)
    @test_throws r"^ArgumentError: `panels` holds no panel$" draw(empty(panels))()
    @test_throws r"^ArgumentError: the `v` of a panel holds no value$" draw(
        [(panels[1]..., v = T[], v̇ = T[])])()
    @test_throws r"^ArgumentError: a particle panel must hold `v̇`$" draw(
        [(v = T[-1, 0], f, df, title = "t = 0")])()
    @test_throws r"^DimensionMismatch: `v̇` is shorter than `v`: it holds 2 values, and `v` holds 3$" draw(
        [(panels[1]..., v̇ = panels[1].v̇[1:2])])()
    @test_throws r"^ArgumentError: a spline panel must hold `rhs`$" draw(
        [(v = nothing, f, df, title = "t = 0")])()
    for vdomain in ((2, -2), (1, 1))
        @test_throws r"^ArgumentError: `vdomain` is empty or reversed: \(\d+, -?\d+\)$" draw(
            panels; vdomain)()
    end
end

@testset "animate_velocity_projections shows solution on the left and right-hand side on the right, $T" for T in (Float64, Float32)
    ext = Base.get_extension(VlasovMethods, :VlasovMethodsMakieExt)
    f(x) = 1 - x^2 / 4
    df(x) = -x / 2
    # the first frame's histogram has two values in one bin of width 0.05 among four values, so
    # its largest bar is 2 / (4 * 0.05) = 10; the second's bars are 1 / (3 * 0.05) ≈ 6.7, and its
    # `df` reaches -2 at v = 2; the right-hand side of the second frame is 100 times smaller, so
    # limits fitted to it would differ from those of all frames
    frames = [(v = T[-1, 0.01, 0.02, 1.5], v̇ = T[3, 0, -3, 1], f, df, title = "t = 0.00"),
        (v = T[0.5, 1, 1.5], v̇ = T[0.01, 0, -0.02], f = x -> 2f(x), df = x -> 2df(x),
            title = "t = 1.00")]
    vdomain = (T(-2), T(2))
    vgrid = range(T(-2), T(2); length = 201)

    fig, indices, show! = ext._velocity_projection_animation(frames; vdomain)
    @test indices == 1:2
    @test fig.scene.viewport[].widths == [1200, 450]
    ax, rhs = filter(c -> c isa Axis, fig.content)
    @test count(c -> c isa Legend, fig.content) == 1
    # solution panel sits to the left of the right-hand-side panel
    @test ax.layoutobservables.suggestedbbox[].origin[1] <
          rhs.layoutobservables.suggestedbbox[].origin[1]
    # zero to 10 and -2, widened by 5 % of the width 12 on both sides, for every frame
    limits = ((T(-2), T(2)), (-2.6, 10.6))
    # the right-hand side panel: v from -1 to 1.5, widened by 0.125, and v̇ from -3 to 3, widened
    # by 0.3, over both frames
    rhs_limits = ((-1.125, 1.625), (-3.3, 3.3))

    for i in (2, 1, 2)
        frame = frames[i]
        show!(i)
        @test ax.title[] == frame.title
        @test rhs.title[] == "right-hand side at " * frame.title
        points = only(rhs.scene.plots)
        @test points isa Scatter
        @test first.(points[1][]) == frame.v
        @test last.(points[1][]) == frame.v̇
        histogram, projection, derivative = ax.scene.plots
        @test histogram[1][] == frame.v
        @test histogram[1][] isa Vector{T}
        @test histogram.bins[] == range(T(-2), T(2); length = 81)
        @test last.(projection[1][]) ≈ frame.f.(vgrid)
        @test last.(derivative[1][]) ≈ frame.df.(vgrid)
        @test derivative.linestyle[] == Makie.to_linestyle(:dash)
        # both panels draw the limits of all frames, whichever frame they show
        for (panel, (xlimits, ylimits)) in ((ax, limits), (rhs, rhs_limits))
            drawn = panel.finallimits[]
            @test all(isapprox.(drawn.origin, (first(xlimits), first(ylimits)); atol = 1e-5))
            @test all(isapprox.(drawn.widths,
                (last(xlimits) - first(xlimits),
                    last(ylimits) - first(ylimits));
                atol = 1e-5))
        end
    end

    file = tempname() * ".gif"
    @test animate_velocity_projections(file, frames; vdomain, framerate = 2) == file
    @test filesize(file) > 0
    rm(file)

    # pure B-spline frames (solution on left, ∂ₜf curve on right)
    sframes = [
        (v = nothing, rhs = x -> T(-2) * x, f, df, title = "t = 0.00"),
        (v = nothing, rhs = x -> T(-0.1) * x,
            f = x -> T(0.5) * f(x), df = x -> T(0.5) * df(x),
            title = "t = 1.00")]
    sfig, sindices, sshow! = ext._velocity_projection_animation(sframes; vdomain)
    @test sindices == 1:2
    sax, srhs = filter(c -> c isa Axis, sfig.content)
    @test sax.ylabel[] == "f"
    @test srhs.ylabel[] == "∂ₜf"
    @test sax.layoutobservables.suggestedbbox[].origin[1] <
          srhs.layoutobservables.suggestedbbox[].origin[1]
    sshow!(2)
    @test last.(only(srhs.scene.plots)[1][]) ≈ sframes[2].rhs.(vgrid)
    sfile = tempname() * ".gif"
    @test animate_velocity_projections(sfile, sframes; vdomain, framerate = 2) == sfile
    @test filesize(sfile) > 0
    rm(sfile)

    animate(fs; vdomain = vdomain) = () -> animate_velocity_projections(file, fs; vdomain)
    @test_throws r"^ArgumentError: `frames` holds no frame$" animate(empty(frames))()
    @test_throws r"^ArgumentError: the `v` of a frame holds no value$" animate([(
        frames[1]..., v = T[], v̇ = T[])])()
    @test_throws r"^DimensionMismatch: `v̇` is shorter than `v`: it holds 1 values, and `v` holds 4$" animate([(
        frames[1]..., v̇ = T[1])])()
    @test_throws r"^ArgumentError: `frames` cannot mix particle and spline entries$" animate(
        Any[frames[1], sframes[1]])()
    @test_throws r"^ArgumentError: a spline frame must hold `rhs`$" animate(
        [(v = nothing, f, df, title = "t = 0")])()
    for vdomain in ((2, -2), (1, 1))
        @test_throws r"^ArgumentError: `vdomain` is empty or reversed: \(\d+, -?\d+\)$" animate(
            frames; vdomain)()
    end
end

@testset "animate_velocity_projections shows frames whose series differ in type" begin
    ext = Base.get_extension(VlasovMethods, :VlasovMethodsMakieExt)
    # the first frame's `v` is a view and its `v̇`, `f` and `df` take integer values; the second
    # frame's are vectors of fractional values, which do not convert to the types of the first
    z = [-1.0 0.5; 0.01 1.0; 0.02 1.5]
    frames = [
        (v = view(z, :, 1), v̇ = [3, 0, -3], f = x -> 1, df = x -> 0, title = "t = 0.00"),
        (v = z[:, 2], v̇ = [0.01, 0.0, -0.02], f = x -> 0.5, df = x -> 0.25,
            title = "t = 1.00")]
    vdomain = (-2.0, 2.0)

    fig, _, show! = ext._velocity_projection_animation(frames; vdomain)
    ax, rhs = filter(c -> c isa Axis, fig.content)
    for i in (2, 1, 2)
        frame = frames[i]
        show!(i)
        points = only(rhs.scene.plots)
        @test first.(points[1][]) == frame.v
        @test last.(points[1][]) == frame.v̇
        histogram, projection, derivative = ax.scene.plots
        @test histogram[1][] == frame.v
        @test all(==(frame.f(0)), last.(projection[1][]))
        @test all(==(frame.df(0)), last.(derivative[1][]))
    end

    file = tempname() * ".gif"
    @test animate_velocity_projections(file, frames; vdomain) == file
    @test filesize(file) > 0
    rm(file)
end

@testset "the largest bar of a histogram counts the values inside the bins" begin
    ext = Base.get_extension(VlasovMethods, :VlasovMethodsMakieExt)
    edges = range(0.0, 2.0; length = 5)
    # the value on the last edge and the one outside are not counted, as `hist!` counts them
    @test ext._largest_density([0.0, 0.1, 1.0, 2.0, 3.0], edges) ≈ 2 / (3 * 0.5)
    @test ext._largest_density([2.0, -1.0], edges) == 0
    # zero is inside the limits, and a range of zero width is widened by 0.05
    @test all(ext._padded_limits([1.0, 3.0, Inf]) .≈ (-0.15, 3.15))
    @test all(ext._padded_limits([0.0, 0.0]) .≈ (-0.05, 0.05))
end

@testset "plot_particles draws a saved state of the snapshots, $T" for T in (Float64, Float32)
    n, nₛ, nh = 5, 3, 2
    space = ParameterSpace(Parameter(:β, T(6), T(7), 2))
    SS = Snapshots(T, 1, n, nh, nₛ, space)

    # a state that lies inside the domains, so the plotted data are the input itself
    SS.X[1, :, 2, 1] .= T[0.1, 0.2, 0.3, 0.4, 0.5]
    SS.V[1, :, 2, 1] .= T[-1, -2, -3, -4, -5]

    fig = plot_particles(SS, 2, 1; xdomain = XDOMAIN, vdomain = VDOMAIN)
    ax = only_axis(fig)
    plot = ax.scene.plots[1]
    @test plot isa Scatter

    points = plot[1][]
    @test length(points) == n
    @test first.(points) == SS.X[1, :, 2, 1]
    @test last.(points) == SS.V[1, :, 2, 1]
    @test ax.limits[] == (first(XDOMAIN), last(XDOMAIN), first(VDOMAIN), last(VDOMAIN))

    # the plotted state is that of the parameter `p` the caller asked for, not of the first one
    SS.X[1, :, 2, 2] .= T[0.5, 0.4, 0.3, 0.2, 0.1]
    SS.V[1, :, 2, 2] .= T[1, 2, 3, 4, 5]
    other = only_plot(plot_particles(SS, 2, 2; xdomain = XDOMAIN, vdomain = VDOMAIN))
    @test first.(other[1][]) == SS.X[1, :, 2, 2]
    @test last.(other[1][]) == SS.V[1, :, 2, 2]
    @test first.(other[1][]) != first.(points)

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # `ts` and `p` index the saved times and the parameters of the snapshots
    @test_throws ArgumentError plot_particles(
        SS, 0, 1; xdomain = XDOMAIN, vdomain = VDOMAIN)
    @test_throws ArgumentError plot_particles(
        SS, nₛ + 1, 1; xdomain = XDOMAIN, vdomain = VDOMAIN)
    @test_throws ArgumentError plot_particles(
        SS, 1, 0; xdomain = XDOMAIN, vdomain = VDOMAIN)
    @test_throws ArgumentError plot_particles(
        SS, 1, 3; xdomain = XDOMAIN, vdomain = VDOMAIN)
    @test occursin("1:3", message_of(() -> plot_particles(
        SS, 4, 1; xdomain = XDOMAIN, vdomain = VDOMAIN)))
    @test occursin("1:2", message_of(() -> plot_particles(
        SS, 1, 3; xdomain = XDOMAIN, vdomain = VDOMAIN)))

    # `x` wraps into `xdomain`, as the particle method's does: one period away is the same point
    period = last(XDOMAIN) - first(XDOMAIN)
    SS.X[1, :, 3, 1] .= T[0.25 + period, 0.5, 0.75, 0.25, 0.5]
    wrapped = only_plot(plot_particles(SS, 3, 1; xdomain = XDOMAIN, vdomain = VDOMAIN))[1][]
    @test first.(wrapped) == T[0.25, 0.5, 0.75, 0.25, 0.5]
end

# The two panels of a collision figure, each an axis that holds a heatmap and a contour.
function collision_panels(fig)
    @test fig isa Figure
    @test length(fig.content) == 2
    return map(fig.content) do ax
        @test ax isa Axis
        @test length(ax.scene.plots) == 2
        heat, contour = ax.scene.plots
        @test heat isa Heatmap
        @test contour isa Contour
        (ax, heat, contour)
    end
end

@testset "plot_distribution(f, g) draws both 1D1V particle histograms and the Maxwellian of f" begin
    nx, nv = 8, 16
    hx = (last(XDOMAIN) - first(XDOMAIN)) / nx
    hv = (last(VDOMAIN) - first(VDOMAIN)) / nv

    # weights that sum to 3.5, at `v = ±1` with the mean zero: the Maxwellian of `f` has
    # `n = 3.5` on the unit domain, `u = 0` and `T = 1`
    f = ParticleDistribution(1, 1,
        ParticleList([0.1, 0.4, 0.6, 0.9], [-1.0, 1.0, -1.0, 1.0], [0.75, 0.75, 1.0, 1.0]))
    g = ParticleDistribution(1, 1,
        ParticleList([0.2, 0.5, 0.7], [0.0, 0.5, -0.5], [1.0, 1.0, 1.0]))
    keywords = (; xdomain = XDOMAIN, vdomain = VDOMAIN, nx = nx, nv = nv)

    fig = plot_distribution(f, g; keywords...)
    (initial, hf, cf), (final, hg, cg) = collision_panels(fig)
    @test (initial.title[], final.title[]) == ("initial", "final")

    # each histogram is the one `plot_distribution` draws of the same input, and integrates to
    # the particles' total weight
    @test hf[3][] == plotted_matrix(plot_distribution(f; keywords...))
    @test hg[3][] == plotted_matrix(plot_distribution(g; keywords...))
    @test sum(hf[3][]) * hx * hv ≈ 3.5
    @test sum(hg[3][]) * hx * hv ≈ 3.0

    # the Maxwellian of `f` on the cell centres, on both panels
    xc = first(XDOMAIN) .+ hx .* ((1:nx) .- 0.5)
    vc = first(VDOMAIN) .+ hv .* ((1:nv) .- 0.5)
    M = [3.5 / sqrt(2π) * exp(-v^2 / 2) for x in xc, v in vc]
    @test cf[3][] ≈ M
    @test cg[3][] ≈ M

    # weights that differ and a mean that is not zero, so that the weighted moments differ from
    # the unweighted ones and from a temperature about zero: `n = W = 4` on the unit domain,
    # `u = (3·0 + 1·2)/4 = 1/2` and `T = (3·(1/2)² + 1·(3/2)²)/4 = 3/4`, where the unweighted
    # mean, the unweighted temperature and the temperature about zero are each `1`
    skewed = ParticleDistribution(1, 1, ParticleList([0.25, 0.75], [0.0, 2.0], [3.0, 1.0]))
    (_, _, cs), _ = collision_panels(plot_distribution(skewed, g; keywords...))
    @test cs[3][] ≈
          [4 / sqrt(2π * 0.75) * exp(-(v - 0.5)^2 / (2 * 0.75)) for x in xc, v in vc]

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # no particle leaves nothing to draw, and the error names the empty distribution; one
    # particle has no temperature and no Maxwellian
    empty = ParticleDistribution(1, 1, 0)
    @test_throws r"^ArgumentError: `f_init` holds no particle$" plot_distribution(
        empty, g; keywords...)
    @test_throws r"^ArgumentError: `f_final` holds no particle$" plot_distribution(
        f, empty; keywords...)
    @test_throws r"^ArgumentError: the initial distribution has no positive temperature$" plot_distribution(
        particle(0.5, 0.0), g; keywords...)

    # a particle with a non-finite velocity takes no part in the moments, so a distribution of
    # such particles alone has no mass
    unplaced = ParticleDistribution(1, 1, ParticleList([0.5, 0.25], [NaN, Inf], [1.0, 1.0]))
    @test_throws r"^ArgumentError: the initial distribution has no positive mass$" plot_distribution(
        unplaced, g; keywords...)

    # a particle whose weight is not finite is dropped from the histogram and from the moments,
    # so both panels are those of the distributions without it
    for w in (NaN, Inf)
        f_w = ParticleDistribution(1, 1,
            ParticleList([0.1, 0.4, 0.6, 0.9, 0.3], [-1.0, 1.0, -1.0, 1.0, 0.5],
                [0.75, 0.75, 1.0, 1.0, w]))
        g_w = ParticleDistribution(1, 1,
            ParticleList([0.2, 0.5, 0.7, 0.3], [0.0, 0.5, -0.5, 0.5], [1.0, 1.0, 1.0, w]))
        (_, hf_w, cf_w), (_, hg_w, cg_w) = collision_panels(
            plot_distribution(f_w, g_w; keywords...))
        @test hf_w[3][] == hf[3][]
        @test hg_w[3][] == hg[3][]
        @test cf_w[3][] ≈ M
        @test cg_w[3][] ≈ M
    end

    # a reversed or empty domain would give a negative or an infinite density, and no cell
    # holds a particle where a cell count is zero
    for (xdomain, vdomain) in (((1.0, 0.0), VDOMAIN), (XDOMAIN, (4.0, -4.0)),
        (XDOMAIN, (4.0, 4.0)))
        @test_throws r"^ArgumentError: each domain must run from its lower to its upper end$" plot_distribution(
            f, g; xdomain, vdomain)
    end
    for (nx, nv) in ((0, 4), (4, 0))
        @test_throws r"^ArgumentError: the cell counts must be positive$" plot_distribution(
            f, g; xdomain = XDOMAIN, vdomain = VDOMAIN, nx, nv)
    end
    # an infinite end gives a `NaN` cell index, or edges that `range` refuses without naming the
    # domain; a `NaN` end is no end, and its orientation is not defined
    for (xdomain, vdomain) in ((XDOMAIN, (-Inf, Inf)), ((0.0, Inf), VDOMAIN),
        ((NaN, 1.0), VDOMAIN))
        @test_throws r"^ArgumentError: each domain must have finite ends$" plot_distribution(
            f, g; xdomain, vdomain)
    end
end

@testset "plot_conservation(t, quantities) draws the relative drift on a log axis, $T" for T in (
    Float64, Float32)
    t = collect(T, 0:0.5:2)
    mass = T[2, 2, 2, 2, 2]
    momentum = T[1, 1.5, 0.5, 1, 3]
    energy = T[4, 5, 6, 2, 4]

    fig = plot_conservation(t, (mass, momentum, energy))
    @test fig isa Figure
    @test length(fig.content) == 2
    ax, legend = fig.content
    @test ax isa Axis
    @test legend isa Legend
    @test ax.yscale[] === log10
    @test length(ax.scene.plots) == 3
    @test [p.label[] for p in ax.scene.plots] == ["mass", "momentum", "energy"]

    # `|Q - Q(t₁)| / |Q(t₁)|`: a zero is dropped from a line with a positive drift, and the line
    # of the conserved mass, zero at every time, is a decade below the smallest drift, 0.25
    floor = T(0.25) / 10
    expected = ((t, fill(floor, 5)), (t[[2, 3, 5]], T[0.5, 0.5, 2]),
        (t[[2, 3, 4]], T[0.25, 0.5, 0.5]))
    for (plot, (times, drift)) in zip(ax.scene.plots, expected)
        @test plot isa Lines
        points = plot[1][]
        @test first.(points) == times
        @test last.(points) == drift
    end

    # the axis spans the drawn values, and not down to the 1e-17 fallback
    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0
    @test ax.finallimits[].origin[2] > floor / 10

    # a non-finite value or time drops its pair, and the rest of the line is drawn
    dropped = plot_conservation(t, (T[2, 3, NaN, 4, 3],); labels = ["mass"])
    @test first.(only(dropped.content[1].scene.plots)[1][]) == t[[2, 4, 5]]
    t_inf = copy(t)
    t_inf[2] = Inf
    dropped = plot_conservation(t_inf, (mass,); labels = ["mass"])
    @test first.(only(dropped.content[1].scene.plots)[1][]) == t[[1, 3, 4, 5]]

    # extreme scales, views, and OffsetVectors save cleanly without overflow
    bigval = floatmax(T) * T(0.75)
    big_fig = plot_conservation(t, (T[bigval, -bigval, bigval, -bigval, bigval],);
        labels = ["big"])
    big_pts = only(big_fig.content[1].scene.plots)[1][]
    @test first.(big_pts) == t[[2, 4]]
    @test last.(big_pts) == T[2, 2]
    save(file, big_fig)
    @test filesize(file) > 0
    ov_t = OffsetVector(t, 0:4)
    ov_m = OffsetVector(mass, 0:4)
    ov_e = OffsetVector(energy, 0:4)
    ov_fig = plot_conservation(ov_t, (ov_m, ov_e, view(momentum, :)); labels = [
        "m", "e", "p"])
    save(file, ov_fig)
    @test filesize(file) > 0

    # a series of another length, and a label count that differs, name the shorter one
    @test_throws r"^DimensionMismatch: `momentum` is shorter than `t`: it holds 4 values, and `t` holds 5$" plot_conservation(
        t, (mass, momentum[1:(end - 1)], energy))
    @test_throws r"^DimensionMismatch: `t` is shorter than `mass`: it holds 4 values, and `mass` holds 5$" plot_conservation(
        t[1:(end - 1)], (mass, momentum, energy))
    two_labels = ["mass", "momentum"]
    @test_throws r"^DimensionMismatch: `labels` is shorter than `quantities`: it holds 2 entries, and `quantities` holds 3$" plot_conservation(
        t, (mass, momentum, energy); labels = two_labels)

    # nothing to draw, an initial value with no relative drift, and the single drift zero
    @test_throws r"^ArgumentError: `quantities` holds no quantity$" plot_conservation(t, ())
    @test_throws r"^ArgumentError: `t` holds no value$" plot_conservation(
        T[], (T[], T[], T[]))
    @test_throws r"^ArgumentError: the initial value of `momentum` is .*, so its relative drift is not defined$" plot_conservation(
        t, (T[0, 1, 1, 1, 1],); labels = ["momentum"])
    @test_throws r"^ArgumentError: the initial value of `mass` is .*, so its relative drift is not defined$" plot_conservation(
        t, (T[NaN, 1, 1, 1, 1],); labels = ["mass"])
    @test_throws r"^ArgumentError: `mass` holds the single value zero" plot_conservation(
        T[0], (T[2],); labels = ["mass"])
end

@testset "plot_entropy draws S_h on a linear axis, $T" for T in (Float64, Float32)
    t = collect(T, 0:0.5:2)
    S = T[1, 0.8, 0.7, 0.65, 0.62]

    fig = plot_entropy(t, S)
    ax = only_axis(fig)
    @test ax.yscale[] === identity
    plot = ax.scene.plots[1]
    @test plot isa Lines
    @test first.(plot[1][]) == t
    @test last.(plot[1][]) == S

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # a non-finite value drops its pair, and a series of one value is a marker
    dropped = only_plot(plot_entropy(t, T[1, Inf, 0.7, NaN, 0.62]))
    @test first.(dropped[1][]) == t[[1, 3, 5]]
    single = only_plot(plot_entropy(T[0], T[1]))
    @test single isa Scatter
    @test single[1][] == [Point2(zero(T), one(T))]

    @test_throws DimensionMismatch plot_entropy(t, S[1:(end - 1)])
    @test occursin("`S` is shorter than `t`", message_of(() -> plot_entropy(t, S[1:(end - 1)])))
    @test_throws ArgumentError plot_entropy(T[], T[])
    @test occursin("`t` holds no value", message_of(() -> plot_entropy(T[], T[])))
    @test_throws ArgumentError plot_entropy(t, fill(T(NaN), 5))
    @test occursin("no pair of `t` and `S` is finite",
        message_of(() -> plot_entropy(t, fill(T(NaN), 5))))
end

@testset "plot_error draws the error and the closed form, $T" for T in (Float64, Float32)
    t = collect(T, 0:0.5:2)
    closed = exp.(-t)
    err = T[0, 1e-3, 2e-3, 1e-3, 5e-4]

    fig = plot_error(t, err, closed)
    @test fig isa Figure
    @test length(fig.content) == 2
    ax = fig.content[1]
    @test ax isa Axis
    @test ax.yscale[] === log10
    @test length(ax.scene.plots) == 2
    @test all(p -> p isa Lines, ax.scene.plots)
    @test [p.label[] for p in ax.scene.plots] == ["error", "closed form"]
    error_line, closed_line = ax.scene.plots
    # the zero error at `t₁` is dropped from the error's line
    @test first.(error_line[1][]) == t[2:end]
    @test last.(error_line[1][]) == err[2:end]
    @test last.(closed_line[1][]) == closed

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # a series of one value is a marker, unless that value is zero
    single = plot_error(T[0], T[1e-3], T[1])
    @test all(p -> p isa Scatter, single.content[1].scene.plots)
    @test_throws ArgumentError plot_error(T[0], T[0], T[1])
    @test occursin("`err` holds the single value zero",
        message_of(() -> plot_error(T[0], T[0], T[1])))

    # a negative value has no logarithm
    @test_throws ArgumentError plot_error(t, -err, closed)
    @test occursin("`err` holds a negative value", message_of(() -> plot_error(t, -err, closed)))

    # a non-finite value drops its pair
    dropped = plot_error(t, T[NaN, 1e-3, 2e-3, 1e-3, 5e-4], closed)
    @test first.(dropped.content[1].scene.plots[1][1][]) == t[2:end]

    @test_throws DimensionMismatch plot_error(t, err, closed[1:(end - 1)])
    @test occursin("`closed` is shorter than `t`",
        message_of(() -> plot_error(t, err, closed[1:(end - 1)])))
    @test_throws ArgumentError plot_error(T[], T[], T[])
    @test occursin("`t` holds no value", message_of(() -> plot_error(T[], T[], T[])))
end

@testset "plot_convergence fits C h^p by least squares, $T" for T in (Float64, Float32)
    h = T[0.4, 0.2, 0.1, 0.05]
    err = T[0.17, 0.035, 0.011, 0.0026]

    fig = plot_convergence(h, err)
    @test fig isa Figure
    @test length(fig.content) == 1
    ax = fig.content[1]
    @test ax isa Axis
    @test ax.xscale[] === log10
    @test ax.yscale[] === log10
    @test length(ax.scene.plots) == 2
    markers, line = ax.scene.plots
    @test markers isa Scatter
    @test line isa Lines
    @test first.(markers[1][]) == h
    @test last.(markers[1][]) == err

    # the least-squares line of `ln err` against `ln h`, here from the normal equations of the
    # design matrix rather than from the centred sums of the code
    A = [ones(length(h)) log.(Float64.(h))]
    lnC, p = A \ log.(Float64.(err))
    # the line through the first and the last pair has another slope on these data, so a label
    # that held it fails the comparison below
    p_ends = log(err[end] / err[1]) / log(h[end] / h[1])
    @test abs(p_ends - p) > 0.02
    label = match(r"p = (\S+)$", ax.ylabel[])
    @test !isnothing(label)
    @test abs(parse(Float64, label.captures[1]) - p) ≤ 0.006
    @test first.(line[1][]) == sort(h)
    @test last.(line[1][]) ≈ exp(lnC) .* sort(Float64.(h)) .^ p rtol = 1e-4

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # a zero error is neither drawn nor fitted
    zeroed = plot_convergence(h, T[0.17, 0.035, 0.011, 0])
    zax = zeroed.content[1]
    @test first.(zax.scene.plots[1][1][]) == h[1:3]
    @test last.(zax.scene.plots[1][1][]) == T[0.17, 0.035, 0.011]
    p3 = last(A[1:3, :] \ log.(Float64.(err[1:3])))
    @test abs(parse(Float64, match(r"p = (\S+)$", zax.ylabel[]).captures[1]) - p3) ≤ 0.006

    # fewer than two finite pairs, or one width only, leave no slope
    @test_throws ArgumentError plot_convergence(T[0.1], T[0.01])
    @test occursin("fewer than two pairs", message_of(() -> plot_convergence(T[0.1], T[0.01])))
    @test occursin("fewer than two pairs",
        message_of(() -> plot_convergence(T[0.1, NaN], T[0.01, 0.02])))
    @test_throws ArgumentError plot_convergence(T[0.1, 0.1], T[0.01, 0.02])
    @test occursin("every `h` is the same",
        message_of(() -> plot_convergence(T[0.1, 0.1], T[0.01, 0.02])))
    # the rounded mean of three `log(0.06)` in `Float64` misses each of them by an ulp, so a test
    # of the deviations from the mean fits a slope of about -9e15
    @test occursin("every `h` is the same",
        message_of(() -> plot_convergence(T[0.06, 0.06, 0.06], T[0.01, 0.02, 0.03])))
    # a negative error is named as such, also where it leaves fewer than two pairs to fit
    @test_throws ArgumentError plot_convergence(T[0.2, 0.1], T[-1, 0.01])
    @test occursin("`err` holds a negative value",
        message_of(() -> plot_convergence(T[0.2, 0.1], T[-1, 0.01])))

    @test_throws DimensionMismatch plot_convergence(h, err[1:(end - 1)])
    @test occursin("`err` is shorter than `h`",
        message_of(() -> plot_convergence(h, err[1:(end - 1)])))
    @test_throws ArgumentError plot_convergence(T[], T[])
    @test occursin("`h` holds no value", message_of(() -> plot_convergence(T[], T[])))
end

@testset "plot_cost draws one marker per run on logarithmic axes, $T" for T in (Float64, Float32)
    cost = T[0.5, 2, 8, 30]
    err = T[1e-2, 3e-3, 1e-3, 2e-4]

    fig = plot_cost(cost, err)
    ax = only_axis(fig)
    @test ax.xscale[] === log10
    @test ax.yscale[] === log10
    plot = ax.scene.plots[1]
    @test plot isa Scatter
    @test first.(plot[1][]) == cost
    @test last.(plot[1][]) == err

    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0

    # a run with a non-finite cost is dropped, and a single run is one marker
    @test first.(only_plot(plot_cost(T[0.5, Inf, 8, 30], err))[1][]) == cost[[1, 3, 4]]
    @test length(only_plot(plot_cost(T[2], T[1e-3]))[1][]) == 1

    @test_throws DimensionMismatch plot_cost(cost, err[1:(end - 1)])
    @test occursin("`err` is shorter than `cost`",
        message_of(() -> plot_cost(cost, err[1:(end - 1)])))
    @test_throws ArgumentError plot_cost(T[], T[])
    @test occursin("`cost` holds no value", message_of(() -> plot_cost(T[], T[])))
    @test_throws ArgumentError plot_cost(-cost, err)
    @test occursin("`cost` holds a negative value", message_of(() -> plot_cost(-cost, err)))

    # a run with a zero error is dropped where another error is positive, and no run is left
    # where the zero cost and the zero error fall on different runs
    @test first.(only_plot(plot_cost(cost, T[1e-2, 0, 1e-3, 2e-4]))[1][]) == cost[[1, 3, 4]]
    @test_throws ArgumentError plot_cost(T[1, 0], T[0, 1])
    @test occursin("no run has a positive `cost` and a positive `err`",
        message_of(() -> plot_cost(T[1, 0], T[0, 1])))
end

# Save `fig` and return the limits set on its first axis, `(x, y)` with `nothing` where Makie
# chooses them.
function saved_log_limits(fig)
    ax = fig.content[1]
    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0
    return ax.limits[]
end

@testset "all-zero and flat log axes save cleanly at 1e-17, $T" for T in (Float64, Float32)
    t = collect(T, 0:0.5:1)
    floor_zero = T(1e-17)

    # exactly conserved quantities: every drift is zero, drawn at `T(1e-17)`
    fig_c1 = plot_conservation(t, (T[2, 2, 2],); labels = ["mass"])
    xlims, ylims = saved_log_limits(fig_c1)
    @test xlims == (first(t), last(t))
    @test isnothing(ylims)
    @test last.(only(fig_c1.content[1].scene.plots)[1][]) == fill(floor_zero, length(t))

    fig_c3 = plot_conservation(t, (T[2, 2, 2], T[1, 1, 1], T[4, 4, 4]))
    _, ylims = saved_log_limits(fig_c3)
    @test isnothing(ylims)
    for plot in fig_c3.content[1].scene.plots
        @test last.(plot[1][]) == fill(floor_zero, length(t))
    end

    # an error and a closed form that are zero, or one value of each that is the same
    fig_e0 = plot_error(t, zeros(T, 3), zeros(T, 3))
    _, ylims = saved_log_limits(fig_e0)
    @test isnothing(ylims)
    for plot in fig_e0.content[1].scene.plots
        @test last.(plot[1][]) == fill(floor_zero, length(t))
    end
    _, ylims = saved_log_limits(plot_error(T[0], T[1e-30], T[1e-30]))
    @test isnothing(ylims)

    # the costs and the errors of runs, each axis on its own
    fig_cy = plot_cost(T[1, 2, 4], zeros(T, 3))
    xlims, ylims = saved_log_limits(fig_cy)
    @test isnothing(xlims) && isnothing(ylims)
    @test last.(only(fig_cy.content[1].scene.plots)[1][]) == fill(floor_zero, 3)

    fig_cx = plot_cost(zeros(T, 3), T[1e-2, 1e-3, 1e-4])
    xlims, ylims = saved_log_limits(fig_cx)
    @test isnothing(xlims) && isnothing(ylims)
    @test first.(only(fig_cx.content[1].scene.plots)[1][]) == fill(floor_zero, 3)

    # an error that is the same at each width, which the fitted line of slope zero meets
    xlims, ylims = saved_log_limits(plot_convergence(T[0.5, 2], T[1, 1]))
    @test isnothing(xlims) && isnothing(ylims)

    # where the values differ, Makie's own limits stay: a conserved mass beside a drifting
    # energy, an error beside a closed form of another value, and errors that fall with `h`
    drifting = (T[2, 2, 2], T[4, 5, 4])
    _, ylims = saved_log_limits(plot_conservation(t, drifting; labels = ["m", "e"]))
    @test isnothing(ylims)
    _, ylims = saved_log_limits(plot_error(t, zeros(T, 3), T[1, 0.5, 0.25]))
    @test isnothing(ylims)
    _, ylims = saved_log_limits(plot_convergence(T[0.4, 0.2, 0.1], T[0.1, 0.02, 0.005]))
    @test isnothing(ylims)
end

@testset "all-zero log axes stay positive for Float16" begin
    t16 = Float16[0, 1]
    fmin = Float32(floatmin(Float16))
    fig_e16 = plot_error(t16, zeros(Float16, 2), zeros(Float16, 2))
    for plot in fig_e16.content[1].scene.plots
        @test last.(plot[1][]) == fill(fmin, 2)
    end
    fig_c16 = plot_conservation(t16, (Float16[2, 2],); labels = ("mass",))
    @test last.(only(fig_c16.content[1].scene.plots)[1][]) == fill(fmin, 2)
    fig_k16 = plot_cost(Float16[1, 2], zeros(Float16, 2))
    @test last.(only(fig_k16.content[1].scene.plots)[1][]) == fill(fmin, 2)
end

@testset "Unified 2D particle and pure-spline collision plotting and animations, $T" for T in (
    Float64, Float32)
    dom = T(2.25)
    edges = commensurate_bin_edges(T(2.0), dom, 8)
    grid_v = collect(range(-dom, dom; length = 17))
    axis = range(-T(2.0), T(2.0); length = 8)
    v_init = Matrix{T}(undef, 2, 64)
    w = Vector{T}(undef, 64)
    for (k, (x, y)) in enumerate(Iterators.product(axis, axis))
        v_init[1, k] = x
        v_init[2, k] = y
        w[k] = exp(-x^2 / T(1.0) - y^2 / T(0.6))
    end
    w ./= sum(w)
    v_final = copy(v_init)
    v_final[1, :] .*= T(0.95)
    v_final[2, :] .*= T(1.05)

    f_init = [exp(-x^2 - y^2 / T(0.6)) / T(2π) - T(1e-4) for x in grid_v, y in grid_v]
    f_final = [exp(-(x^2 + y^2) / T(0.8)) / T(2π) for x in grid_v, y in grid_v]
    ref_grid = [exp(-(x^2 + y^2) / T(0.8)) / T(2π) for x in grid_v, y in grid_v]

    png_file = tempname() * ".png"
    pdf_file = tempname() * ".pdf"

    # 2D particle + spline distribution (with undershoot f_s < 0 magenta contour)
    fig_dist = plot_distribution(v_init, v_final, w, f_init, f_final, grid_v, edges;
        domain = dom, title = "Bi-Maxwellian — Pairwise Landau",
        ref_init = ref_grid, ref_final = ref_grid)
    @test fig_dist isa Figure
    save(png_file, fig_dist)
    save(pdf_file, fig_dist)
    @test filesize(png_file) > 0
    @test filesize(pdf_file) > 0

    # 2D pure-spline distribution without particle arrays, including OffsetArray inputs
    fig_spline_3arg = plot_distribution(f_init, f_final, grid_v;
        domain = dom, title = "Pure spline (3-arg)",
        ref_init = ref_grid, ref_final = ref_grid)
    fig_spline_offset = plot_distribution(
        OffsetArray(f_init, 0:16, 0:16), OffsetArray(f_final, 0:16, 0:16),
        OffsetVector(grid_v, 0:16); domain = dom, title = "Pure spline (OffsetArray)")
    fig_spline_7arg = plot_distribution(nothing, nothing, nothing, f_init, f_final, grid_v;
        domain = dom, title = "Pure spline (7-arg)")
    fig_mixed_7arg = plot_distribution(v_init, nothing, w, f_init, f_final, grid_v, edges;
        domain = dom, title = "Particle init vs spline final")
    for fig in (fig_spline_3arg, fig_spline_offset, fig_spline_7arg, fig_mixed_7arg)
        @test fig isa Figure
        save(png_file, fig)
        @test filesize(png_file) > 0
    end
    # Undershoot panel carries a dashed magenta f_s = 0 contour
    ax_s1 = first(c for c in fig_spline_3arg.content if c isa Axis)
    @test any(p -> p isa Contour && p.levels[] == [0.0], ax_s1.scene.plots)

    # 2D SplineDistribution dispatch (single, pair, and particle-vs-spline comparison)
    sd2_init = SplineDistribution(1, 2, 9, 4, (-Float64(dom), Float64(dom)), 0, Free())
    sd2_final = SplineDistribution(1, 2, 9, 4, (-Float64(dom), Float64(dom)), 0, Free())
    initialize!(sd2_init, AnisotropicBiMaxwellian(1.0, 0.6))
    initialize!(sd2_final, AnisotropicBiMaxwellian(0.8, 0.8))
    # Inject a slight undershoot coefficient on sd2_init to exercise f_s = 0 contour
    sd2_init.coefficients[1, 1] = -0.05
    pd2 = ParticleDistribution(1, 2, ParticleList(zeros(T, 1, 64), v_init, reshape(w, 1, :)))
    for fig in (
        plot_distribution(sd2_init; domain = dom, npoints = 17,
        ref = (v1, v2) -> exp(-(v1^2 + v2^2) / 0.8) / (2π), title = "2D Spline"),
        plot_distribution(
        sd2_init, sd2_final; domain = dom, npoints = 17, title = "2D Spline Pair"),
        plot_distribution(
        pd2, sd2_init; domain = dom, npoints = 17, edges, title = "2D Particle vs Spline")
    )
        @test fig isa Figure
        save(png_file, fig)
        @test filesize(png_file) > 0
    end
    # nlevels = 1 is valid across every 2D plot_distribution overload
    for fig in (
        plot_distribution(sd2_init; domain = dom, npoints = 11, nlevels = 1),
        plot_distribution(sd2_init, sd2_final; domain = dom, npoints = 11, nlevels = 1),
        plot_distribution(pd2, sd2_init; domain = dom, npoints = 11, edges, nlevels = 1),
        plot_distribution(f_init, f_final, grid_v; domain = dom, nlevels = 1),
        plot_distribution(nothing, nothing, nothing, f_init, f_final, grid_v;
        domain = dom, nlevels = 1)
    )
        @test fig isa Figure
        save(png_file, fig)
        @test filesize(png_file) > 0
    end

    t = collect(range(zero(T), T(5.0); length = 11))
    run1 = (
        t = t,
        mass = ones(T, 11),
        momentum = zeros(T, 2, 11),
        energy = fill(T(0.4), 11) .+ T(1e-15) .* collect(T, 0:10),
        entropy = -T(1.87) .- T(0.03) .* (one(T) .- exp.(-t)),
        relative_entropy = T(0.2) .* exp.(-t),
        T11 = T(0.4) .+ T(0.1) .* exp.(-T(8) .* t),
        T22 = T(0.4) .- T(0.1) .* exp.(-T(8) .* t),
        T12 = T(0.05) .* exp.(-T(8) .* t),
        M4 = T(6.9) .+ T(0.7) .* (one(T) .- exp.(-t)),
        domain = dom,
        edges = edges,
        grid_v = grid_v,
        label = "Pairwise Landau"
    )
    run2 = merge(run1,
        (
            entropy = run1.entropy .- T(1e-4),
            relative_entropy = T(0.21) .* exp.(-t),
            M4 = run1.M4 .+ T(2e-3),
            edges = nothing,
            label = "Landau (spline)"
        ))
    # Exact-zero conservation drifts
    run_zero = merge(run1,
        (
            mass = fill(T(2.0), 11),
            momentum = fill(T(0.5), 2, 11),
            energy = fill(T(1.5), 11),
            relative_entropy = zeros(T, 11),
            label = "Exact conserved"
        ))

    for fig in (
        plot_conservation(run1; title = "Single 2D"),
        plot_conservation((run1, run2); title = "Compare 2D"),
        plot_conservation(run_zero; title = "Exact zero drift 2D"),
        plot_conservation((run_zero, run_zero); title = "Exact zero drift compare 2D"),
        plot_entropy(run1; title = "Single 2D + H"),
        plot_entropy((t = run1.t, entropy = run1.entropy); title = "Single 2D"),
        plot_entropy(run_zero; title = "Single 2D zero H"),
        plot_entropy((run1, run2); title = "Compare 2D"),
        plot_moments(run1; case = "bimaxwellian", gamma = 0.0, title = "BiM"),
        plot_moments((run1, run2); case = "bimaxwellian", gamma = -3.0, title = "BiM C"),
        plot_moments(run1; case = "double-maxwellian", gamma = 0.0, title = "DM2D"),
        plot_moments(run1; case = "bkw", gamma = 0.0, title = "BKW M"),
        plot_moments(run1; case = "bkw", gamma = -3.0, title = "BKW C"),
        plot_moments((run1, run2); case = "bkw", gamma = -3.0, title = "BKW Comp"),
        plot_moments(run1; case = "ring", gamma = 0.0, title = "Ring"),
        plot_moments((run1, run2); case = "ring", gamma = -3.0, title = "Ring Comp")
    )
        @test fig isa Figure
        save(png_file, fig)
        @test filesize(png_file) > 0
        ax = first(c for c in fig.content if c isa Axis)
        @test ax.limits[][1] == (0.0, 5.0)
    end
    # Relative entropy panel uses log10 when non-negative and identity when negative
    fig_rel_pos = plot_entropy(run1)
    rel_axes_pos = [c for c in fig_rel_pos.content if c isa Axis]
    @test length(rel_axes_pos) == 3
    @test rel_axes_pos[3].yscale[] === log10
    fig_rel_neg = plot_entropy(merge(run1, (relative_entropy = -T(0.1) .* ones(T, 11),)))
    rel_axes_neg = [c for c in fig_rel_neg.content if c isa Axis]
    @test length(rel_axes_neg) == 3
    @test rel_axes_neg[3].yscale[] === identity
    save(png_file, fig_rel_neg)
    @test filesize(png_file) > 0

    # Exact-zero drift conservation plot clamps every zero drift to the positive floor
    # and sets finite positive log limits so saving never fails.
    fig_z = plot_conservation(run_zero)
    save(png_file, fig_z)
    @test filesize(png_file) > 0
    ax_z = first(c for c in fig_z.content if c isa Axis)
    ylo_z, yhi_z = ax_z.limits[][2]
    @test isfinite(ylo_z) && isfinite(yhi_z) && 0 < ylo_z < yhi_z
    @test length(ax_z.scene.plots) == 3
    for p in ax_z.scene.plots
        pts = p[1][]
        @test length(pts) == length(t)
        @test all(pt -> isfinite(pt[2]) && pt[2] > 0, pts)
        @test all(pt -> pt[2] ≈ 1e-17, pts)
    end
    # When another quantity has positive drift, exact-zero quantities clamp one decade below it
    fig_r1 = plot_conservation(run1)
    ax_r1 = first(c for c in fig_r1.content if c isa Axis)
    for p in ax_r1.scene.plots
        @test all(pt -> isfinite(pt[2]) && pt[2] > 0, p[1][])
    end

    # Animations: 2D particle evolution, 2D pure-spline evolution,
    # particle-vs-particle, particle-vs-spline, spline-vs-particle, and spline-vs-spline
    gif1 = tempname() * ".gif"
    evo_frames = [
        (index = 1, t = t[1], v = v_init, w = w, fs = f_init, ref = ref_grid),
        (index = 11, t = t[end], v = v_final, w = w, fs = f_final, ref = ref_grid)
    ]
    @test animate_collision_evolution(gif1, run1, evo_frames;
        case = "bimaxwellian", gamma = 0.0, framerate = 2) == gif1
    @test filesize(gif1) > 0
    rm(gif1)

    # Pure-spline 2D evolution with v = nothing, w = nothing, and edges = nothing
    gif_sp = tempname() * ".gif"
    sp_evo_frames = [
        (index = 1, t = t[1], v = nothing, w = nothing, fs = f_init, ref = ref_grid),
        (index = 11, t = t[end], v = nothing, w = nothing, fs = f_final, ref = nothing)
    ]
    @test animate_collision_evolution(gif_sp, run2, sp_evo_frames;
        case = "ring", gamma = 0.0, framerate = 2) == gif_sp
    @test filesize(gif_sp) > 0
    rm(gif_sp)

    # Particle vs particle comparison
    gif2 = tempname() * ".gif"
    cmp_frames_pp = [
        (t = t[1], idx1 = 1, idx2 = 1, v1 = v_init, w1 = w, fs1 = f_init,
            v2 = v_init, w2 = w, fs2 = f_init, ref = ref_grid),
        (t = t[end], idx1 = 11, idx2 = 11, v1 = v_final, w1 = w, fs1 = f_final,
            v2 = v_final, w2 = w, fs2 = f_final, ref = ref_grid)
    ]
    @test animate_collision_comparison(
        gif2, run1, merge(run2, (edges = edges,)), cmp_frames_pp;
        case = "bkw", gamma = -3.0, framerate = 2) == gif2
    @test filesize(gif2) > 0
    rm(gif2)

    # Particle vs pure-spline comparison (v2 = nothing)
    gif3 = tempname() * ".gif"
    cmp_frames_ps = [
        (t = t[1], idx1 = 1, idx2 = 1, v1 = v_init, w1 = w, fs1 = f_init,
            v2 = nothing, w2 = nothing, fs2 = f_init, ref = ref_grid),
        (t = t[end], idx1 = 11, idx2 = 11, v1 = v_final, w1 = w, fs1 = f_final,
            v2 = nothing, w2 = nothing, fs2 = f_final, ref = ref_grid)
    ]
    @test animate_collision_comparison(gif3, run1, run2, cmp_frames_ps;
        case = "bimaxwellian", gamma = 0.0, framerate = 2) == gif3
    @test filesize(gif3) > 0
    rm(gif3)

    # Pure-spline vs particle comparison (v1 = nothing)
    gif4 = tempname() * ".gif"
    cmp_frames_sp = [
        (t = t[1], idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing, fs1 = f_init,
            v2 = v_init, w2 = w, fs2 = f_init, ref = ref_grid),
        (t = t[end], idx1 = 11, idx2 = 11, v1 = nothing, w1 = nothing, fs1 = f_final,
            v2 = v_final, w2 = w, fs2 = f_final, ref = ref_grid)
    ]
    @test animate_collision_comparison(gif4, run2, run1, cmp_frames_sp;
        case = "bkw", gamma = 0.0, framerate = 2) == gif4
    @test filesize(gif4) > 0
    rm(gif4)

    # Pure-spline vs pure-spline comparison (both nothing)
    gif5 = tempname() * ".gif"
    cmp_frames_ss = [
        (t = t[1], idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing, fs1 = f_init,
            v2 = nothing, w2 = nothing, fs2 = f_init),
        (t = t[end], idx1 = 11, idx2 = 11, v1 = nothing, w1 = nothing, fs1 = f_final,
            v2 = nothing, w2 = nothing, fs2 = f_final)
    ]
    @test animate_collision_comparison(gif5, run2, run2, cmp_frames_ss;
        case = "ring", gamma = 0.0, framerate = 2) == gif5
    @test filesize(gif5) > 0
    rm(gif5)

    # Error guards — assert no output file is created on rejected animations
    missing_gif = tempname() * "_must_not_exist.gif"
    @test_throws r"^ArgumentError: domain must be positive and finite" plot_distribution(
        v_init, v_final, w, f_init, f_final, grid_v, edges; domain = -one(T))
    @test_throws r"^ArgumentError: domain must be positive and finite" plot_distribution(
        f_init, f_final, grid_v; domain = zero(T))
    @test_throws r"^ArgumentError: domain must be positive and finite" plot_distribution(
        f_init, f_final, grid_v; domain = T(Inf))
    @test_throws r"^ArgumentError: nlevels must be at least 1" plot_distribution(
        f_init, f_final, grid_v; domain = dom, nlevels = 0)
    @test_throws r"^DimensionMismatch: f_init has size \(3, 3\); expected \(17, 17\)$" plot_distribution(
        v_init, v_final, w, zeros(T, 3, 3), f_final, grid_v, edges; domain = dom)
    @test_throws r"^DimensionMismatch: f_final has size \(3, 3\); expected \(17, 17\)$" plot_distribution(
        f_init, zeros(T, 3, 3), grid_v; domain = dom)
    @test_throws r"^DimensionMismatch: ref_init has size \(3, 3\); expected \(17, 17\)$" plot_distribution(
        f_init, f_final, grid_v; domain = dom, ref_init = zeros(T, 3, 3))
    @test_throws r"^ArgumentError: grid_v must hold at least two points$" plot_distribution(
        zeros(T, 1, 1), zeros(T, 1, 1), T[0.0]; domain = dom)
    @test_throws r"^ArgumentError: w must be provided when particle velocities are given$" plot_distribution(
        v_init, v_final, nothing, f_init, f_final, grid_v, edges; domain = dom)
    @test_throws r"^ArgumentError: edges must be provided when particle velocities are given$" plot_distribution(
        v_init, v_final, w, f_init, f_final, grid_v, nothing; domain = dom)
    @test_throws r"^ArgumentError: no collision run to plot$" plot_conservation(NamedTuple[])
    @test_throws r"^ArgumentError: a collision run must hold at least two times" plot_conservation(
        (t = T[0.0], mass = T[1.0], momentum = zeros(T, 2, 1), energy = T[1.0]))
    @test_throws r"^ArgumentError: initial mass must be finite and non-zero" plot_conservation(
        merge(run1, (mass = zeros(T, 11),)))
    @test_throws r"^ArgumentError: initial energy must be finite and non-zero" plot_conservation(
        merge(run1, (energy = fill(T(NaN), 11),)))
    @test_throws r"^DimensionMismatch: 2D momentum must have 2 rows, got 3$" plot_conservation(
        merge(run1, (momentum = zeros(T, 3, 11),)))
    @test_throws r"^ArgumentError: a collision run must hold at least two times" plot_entropy(
        (t = T[0.0], entropy = T[-1.0]))
    @test_throws r"^ArgumentError: the two collision runs share no overlapping time interval$" plot_entropy(
        (run1, merge(run2, (t = t .+ T(10.0),))))
    @test_throws r"^DimensionMismatch: T22 holds 10 values; t holds 11$" plot_moments(
        merge(run1, (T22 = run1.T22[1:(end - 1)],)); case = "bimaxwellian")
    @test_throws r"^ArgumentError: `frames` holds no frame$" animate_collision_evolution(
        missing_gif, run1, NamedTuple[]; case = "bimaxwellian")
    @test !isfile(missing_gif)
    @test_throws r"^ArgumentError: framerate must be at least 1" animate_collision_evolution(
        missing_gif, run1, evo_frames; case = "bimaxwellian", framerate = 0)
    @test !isfile(missing_gif)
    @test_throws r"^DimensionMismatch: frame 1 fs has size \(3, 3\); expected \(17, 17\)$" animate_collision_evolution(
        missing_gif, run1,
        [(index = 1, t = t[1], v = v_init, w = w, fs = zeros(T, 3, 3))];
        case = "bimaxwellian")
    @test !isfile(missing_gif)
    @test_throws r"^ArgumentError: frame 1 must provide both v and w or neither$" animate_collision_evolution(
        missing_gif, run1,
        [(index = 1, t = t[1], v = v_init, w = nothing, fs = f_init)];
        case = "bimaxwellian")
    @test !isfile(missing_gif)
    @test_throws r"^ArgumentError: `frames` holds no frame$" animate_collision_comparison(
        missing_gif, run1, run2, NamedTuple[]; case = "bkw")
    @test !isfile(missing_gif)
    @test_throws r"^ArgumentError: the two collision runs share no overlapping time interval$" animate_collision_comparison(
        missing_gif, run1, merge(run2, (t = t .+ T(10.0),)), cmp_frames_ps; case = "bkw")
    @test !isfile(missing_gif)
    @test_throws r"^DimensionMismatch: entropy holds 1 values; t holds 11$" animate_collision_evolution(
        missing_gif, merge(run1, (entropy = T[-1.0],)), evo_frames; case = "bimaxwellian")
    @test !isfile(missing_gif)

    # Additional documented validation edges (2D)
    @test_throws r"^ArgumentError: npoints must be at least 2" plot_distribution(
        sd2_init; domain = dom, npoints = 1)
    @test_throws r"^ArgumentError: nlevels must be at least 1" plot_distribution(
        sd2_init; domain = dom, npoints = 11, nlevels = 0)
    @test_throws r"^ArgumentError: domain must be positive and finite" plot_distribution(
        sd2_init; domain = -one(T), npoints = 11)
    @test_throws r"^ArgumentError: domain must be a positive scalar or a pair of 1D domains$" plot_distribution(
        sd2_init; domain = "bad", npoints = 11)
    @test_throws r"^DimensionMismatch: ref has size \(3, 3\); expected \(11, 11\)$" plot_distribution(
        sd2_init; domain = dom, npoints = 11, ref = zeros(T, 3, 3))
    @test_throws r"^ArgumentError: ref must be a matrix of size" plot_distribution(
        sd2_init; domain = dom, npoints = 11, ref = 123)
    pd2_empty = ParticleDistribution(1, 2, ParticleList(zeros(T, 1, 0), zeros(T, 2, 0), zeros(T, 1, 0)))
    @test_throws r"^ArgumentError: `pdist` holds no particle$" plot_distribution(
        pd2_empty, sd2_init; domain = dom, npoints = 11)
    @test_throws r"^ArgumentError: edges must be strictly increasing$" plot_distribution(
        pd2, sd2_init; domain = dom, npoints = 11, edges = T[dom, -dom])
    @test_throws r"^ArgumentError: w was provided without particle velocities$" plot_distribution(
        nothing, nothing, w, f_init, f_final, grid_v, edges; domain = dom)
    @test_throws r"^DimensionMismatch: ref_final has size \(3, 3\); expected \(17, 17\)$" plot_distribution(
        f_init, f_final, grid_v; domain = dom, ref_final = zeros(T, 3, 3))
    @test_throws r"^DimensionMismatch: weighted_histogram_2d requires 2 velocity rows" plot_distribution(
        zeros(T, 3, length(w)), v_final, w, f_init, f_final, grid_v, edges; domain = dom)

    @test_throws r"^DimensionMismatch: mass holds 10 values; t holds 11$" plot_conservation(
        merge(run1, (mass = run1.mass[1:(end - 1)],)))
    @test_throws r"^DimensionMismatch: energy holds 10 values; t holds 11$" plot_conservation(
        merge(run1, (energy = run1.energy[1:(end - 1)],)))
    @test_throws r"^DimensionMismatch: momentum holds 10 columns; t holds 11$" plot_conservation(
        merge(run1, (momentum = zeros(T, 2, 10),)))
    @test_throws r"^ArgumentError: initial momentum must be finite" plot_conservation(
        merge(run1, (momentum = fill(T(NaN), 2, 11),)))
    @test_throws r"^ArgumentError: `mass` must hold real numbers, not Bool$" plot_conservation(
        merge(run1, (mass = trues(11),)))
    @test_throws r"^ArgumentError: `mass` must hold real numbers, not Bool$" plot_conservation(
        merge(run1, (mass = Real[true; ones(T, 10)],)))
    @test_throws r"^ArgumentError: `momentum` must hold real numbers, not Bool$" plot_conservation(
        merge(run1, (momentum = trues(2, 11),)))
    @test_throws r"^ArgumentError: `momentum` must hold real numbers, not Bool$" plot_conservation(
        merge(run1, (momentum = Real[true fill(one(T), 1, 10); fill(one(T), 1, 11)],)))
    @test_throws r"^ArgumentError: `q` must hold real numbers, not Bool$" plot_conservation(
        t, (trues(11),); labels = ("q",))
    @test_throws r"^ArgumentError: `q` must hold real numbers, not Bool$" plot_conservation(
        t, (Real[true; ones(T, 10)],); labels = ("q",))
    @test_throws r"^ArgumentError: `quantities` holds no quantity$" plot_conservation(
        t, (); labels = ())

    @test_throws r"^ArgumentError: no collision run to plot$" plot_entropy(NamedTuple[])
    @test_throws r"^ArgumentError: a collision run must hold at least two finite" plot_entropy(
        (t = T[0.0, 1.0], entropy = T[-1.0, NaN]))
    @test_throws r"^DimensionMismatch: entropy holds 10 values; t holds 11$" plot_entropy(
        merge(run1, (entropy = run1.entropy[1:(end - 1)],)))
    @test_throws r"^DimensionMismatch: relative_entropy holds 10 values; t holds 11$" plot_entropy(
        merge(run1, (relative_entropy = run1.relative_entropy[1:(end - 1)],)))
    @test_throws r"^ArgumentError: the two collision runs share no overlapping time interval$" plot_entropy(
        (run1, run2, merge(run2, (t = t .+ T(10.0),))))
    @test_throws r"^ArgumentError: `t` must hold real numbers, not Bool$" plot_entropy(
        trues(2), T[1.0, 2.0])
    @test_throws r"^ArgumentError: `S` must hold real numbers, not Bool$" plot_entropy(
        T[0.0, 1.0], trues(2))
    @test_throws r"^ArgumentError: `S` must hold real numbers, not Bool$" plot_entropy(
        T[0.0, 1.0], Real[true, false])
    @test_throws r"^ArgumentError: `S` must hold real numbers, not Bool$" plot_entropy(
        T[0.0, 1.0], Union{T, Bool}[true, one(T)])

    @test_throws r"^ArgumentError: no collision run to plot$" plot_moments(
        NamedTuple[]; case = "bimaxwellian")
    @test_throws r"^ArgumentError: case must be a non-empty string$" plot_moments(
        run1; case = "  ")
    @test_throws r"^ArgumentError: gamma must be finite" plot_moments(
        run1; case = "bimaxwellian", gamma = NaN)
    @test_throws r"^ArgumentError: nu must be finite and non-negative" plot_moments(
        run1; case = "bimaxwellian", nu = -1.0)
    @test_throws r"^ArgumentError: bkw_t0 must be finite and non-negative" plot_moments(
        run1; case = "bkw", bkw_t0 = -0.1)
    @test_throws r"^ArgumentError: a collision run must hold at least two times" plot_moments(
        (t = T[0.0], T11 = T[1.0], T22 = T[1.0], M4 = T[1.0]); case = "bimaxwellian")
    @test_throws r"^ArgumentError: 2D run must carry M4$" plot_moments(
        merge(run1, (M4 = nothing,)); case = "bimaxwellian")
    @test_throws r"^ArgumentError: 2D run must carry M4$" plot_moments(
        (t = t, T11 = run1.T11, T22 = run1.T22); case = "bimaxwellian")
    @test_throws r"^DimensionMismatch: T11 holds 10 values; t holds 11$" plot_moments(
        merge(run1, (T11 = run1.T11[1:(end - 1)],)); case = "bimaxwellian")
    @test_throws r"^DimensionMismatch: M4 holds 10 values; t holds 11$" plot_moments(
        merge(run1, (M4 = run1.M4[1:(end - 1)],)); case = "bkw")
    @test_throws r"^DimensionMismatch: T12 holds 10 values; t holds 11$" plot_moments(
        merge(run1, (T12 = run1.T12[1:(end - 1)],)); case = "bimaxwellian")
    run2_disjoint = merge(run2, (t = t .+ T(20.0),))
    for (c_name, g_val) in (
        ("bimaxwellian", 0.0), ("ring", 0.0), ("bkw", 0.0), ("bkw", -3.0))
        @test_throws r"^ArgumentError: the two collision runs share no overlapping time interval$" plot_moments(
            (run1, run2_disjoint); case = c_name, gamma = g_val)
    end

    @test_throws r"^ArgumentError: case must be a non-empty string$" animate_collision_evolution(
        missing_gif, run1, evo_frames; case = "")
    @test_throws r"^ArgumentError: gamma must be finite" animate_collision_evolution(
        missing_gif, run1, evo_frames; case = "bkw", gamma = Inf)
    @test_throws r"^ArgumentError: nu must be finite and non-negative" animate_collision_evolution(
        missing_gif, run1, evo_frames; case = "bkw", nu = -0.5)
    @test_throws r"^ArgumentError: bkw_t0 must be finite and non-negative" animate_collision_evolution(
        missing_gif, run1, evo_frames; case = "bkw", bkw_t0 = NaN)
    @test_throws r"^ArgumentError: a collision run must hold at least two times" animate_collision_evolution(
        missing_gif,
        (t = T[0.0], mass = T[1.0], momentum = zeros(T, 2, 1), energy = T[1.0],
            entropy = T[-1.0], T11 = T[1.0], T22 = T[1.0], M4 = T[1.0],
            domain = dom, grid_v = grid_v),
        sp_evo_frames; case = "bkw")
    @test_throws r"^ArgumentError: domain must be positive and finite" animate_collision_evolution(
        missing_gif, merge(run1, (domain = -dom,)), evo_frames; case = "bkw")
    @test_throws r"^ArgumentError: 2D domain must be a positive finite scalar" animate_collision_evolution(
        missing_gif, merge(run1, (domain = (-dom, dom),)), evo_frames; case = "bkw")
    @test_throws r"^ArgumentError: run\.`M4` must not be nothing$" animate_collision_evolution(
        missing_gif, merge(run2, (M4 = nothing,)), sp_evo_frames; case = "bkw")
    @test_throws r"^ArgumentError: run must carry `T11`$" animate_collision_evolution(
        missing_gif,
        (t = t, mass = run1.mass, momentum = run1.momentum, energy = run1.energy,
            entropy = run1.entropy, T22 = run1.T22, M4 = run1.M4,
            domain = dom, grid_v = grid_v),
        sp_evo_frames; case = "bkw")
    @test_throws r"^ArgumentError: frame 1 index must lie in 1:11, got 0$" animate_collision_evolution(
        missing_gif, run2,
        [(index = 0, t = t[1], v = nothing, w = nothing, fs = f_init)]; case = "bkw")
    @test_throws r"^ArgumentError: frame 1 index must lie in 1:11, got 12$" animate_collision_evolution(
        missing_gif, run2,
        [(index = 12, t = t[1], v = nothing, w = nothing, fs = f_init)]; case = "bkw")
    @test_throws r"^ArgumentError: frame 1 index must be an integer in 1:11" animate_collision_evolution(
        missing_gif, run2,
        [(index = 1.5, t = t[1], v = nothing, w = nothing, fs = f_init)]; case = "bkw")
    @test_throws r"^ArgumentError: run must provide edges when frames carry particles$" animate_collision_evolution(
        missing_gif, run2, evo_frames; case = "bkw")
    @test_throws r"^ArgumentError: all frames of a single run must either carry particles or be pure-spline$" animate_collision_evolution(
        missing_gif, run1,
        [evo_frames[1], sp_evo_frames[2]]; case = "bkw")
    @test_throws r"^DimensionMismatch: frame 1 ref has size \(3, 3\); expected \(17, 17\)$" animate_collision_evolution(
        missing_gif, run2,
        [(index = 1, t = t[1], v = nothing, w = nothing,
            fs = f_init, ref = zeros(T, 3, 3))];
        case = "bkw")
    @test_throws r"^DimensionMismatch: T11 holds 10 values; t holds 11$" animate_collision_evolution(
        missing_gif, merge(run2, (T11 = run2.T11[1:(end - 1)],)), sp_evo_frames; case = "bkw")
    @test_throws r"^DimensionMismatch: M4 holds 10 values; t holds 11$" animate_collision_evolution(
        missing_gif, merge(run2, (M4 = run2.M4[1:(end - 1)],)), sp_evo_frames; case = "bkw")
    @test_throws r"^DimensionMismatch: 2D v must have 2 rows" animate_collision_evolution(
        missing_gif, run1,
        [(index = 1, t = t[1], v = zeros(T, 3, length(w)), w = w, fs = f_init)];
        case = "bkw")
    @test !isfile(missing_gif)

    @test_throws r"^ArgumentError: case must be a non-empty string$" animate_collision_comparison(
        missing_gif, run1, run2, cmp_frames_ps; case = "")
    @test_throws r"^ArgumentError: framerate must be at least 1" animate_collision_comparison(
        missing_gif, run1, run2, cmp_frames_ps; case = "bkw", framerate = 0)
    @test_throws r"^ArgumentError: gamma must be finite" animate_collision_comparison(
        missing_gif, run1, run2, cmp_frames_ps; case = "bkw", gamma = NaN)
    run1d_mismatch = (
        t = t, mass = ones(T, 11), momentum = zeros(T, 11), energy = ones(T, 11),
        entropy = run1.entropy, domain = dom, grid_v = grid_v)
    @test_throws r"^ArgumentError: cannot compare a 2D run with a 1D run$" animate_collision_comparison(
        missing_gif, run1, run1d_mismatch, cmp_frames_ps; case = "bkw")
    @test_throws r"^ArgumentError: run1 domain .* and run2 domain .* must match$" animate_collision_comparison(
        missing_gif, run1, merge(run2, (domain = dom * T(2),)), cmp_frames_ps; case = "bkw")
    @test_throws r"^ArgumentError: run1 and run2 must share matching grid_v values$" animate_collision_comparison(
        missing_gif, run1, merge(run2, (grid_v = grid_v .+ T(0.5),)), cmp_frames_ps;
        case = "bkw")
    @test_throws r"^DimensionMismatch: run2 grid_v has length 5; run1 has 17$" animate_collision_comparison(
        missing_gif, run1, merge(run2, (grid_v = collect(range(-dom, dom; length = 5)),)),
        cmp_frames_ps; case = "bkw")
    @test_throws r"^ArgumentError: run\.`M4` must not be nothing$" animate_collision_comparison(
        missing_gif, run1, merge(run2, (M4 = nothing,)), cmp_frames_ps; case = "bkw")
    @test_throws r"^ArgumentError: frame 1 idx2 must lie in 1:11, got 12$" animate_collision_comparison(
        missing_gif, run1, run2,
        [(t = t[1], idx1 = 1, idx2 = 12, v1 = v_init, w1 = w, fs1 = f_init,
            v2 = nothing, w2 = nothing, fs2 = f_init)]; case = "bkw")
    @test_throws r"^ArgumentError: frame 1 idx1 must be an integer in 1:11" animate_collision_comparison(
        missing_gif, run1, run2,
        [(t = t[1], idx1 = 1.5, idx2 = 1, v1 = v_init, w1 = w, fs1 = f_init,
            v2 = nothing, w2 = nothing, fs2 = f_init)]; case = "bkw")
    @test_throws r"^ArgumentError: all frames of run2 must either carry particles or be pure-spline$" animate_collision_comparison(
        missing_gif, run1, merge(run2, (edges = edges,)),
        [cmp_frames_pp[1], cmp_frames_ps[2]]; case = "bkw")
    @test_throws r"^DimensionMismatch: frame 1 fs2 has size \(3, 3\); expected \(17, 17\)$" animate_collision_comparison(
        missing_gif, run1, run2,
        [(t = t[1], idx1 = 1, idx2 = 1, v1 = v_init, w1 = w, fs1 = f_init,
            v2 = nothing, w2 = nothing, fs2 = zeros(T, 3, 3))]; case = "bkw")
    @test !isfile(missing_gif)
end

@testset "Unified 1D particle and pure-spline collision plotting and animations, $T" for T in (
    Float64, Float32)
    dom = T(4.0)
    grid_v = collect(range(-dom, dom; length = 33))
    edges = collect(range(-dom, dom; length = 17))
    v_init = collect(range(-T(2.5), T(2.5); length = 32))
    w = exp.(-v_init .^ 2 ./ T(2.0))
    w ./= sum(w)
    v_final = v_init .* T(0.9)
    f_init = [exp(-v^2 / T(2.0)) / sqrt(T(2π)) - T(1e-3) for v in grid_v]
    f_final = [exp(-v^2 / T(1.8)) / sqrt(T(1.8π)) for v in grid_v]
    ref_curve = [exp(-v^2 / T(2.0)) / sqrt(T(2π)) for v in grid_v]

    png_file = tempname() * ".png"

    # 1D SplineDistribution dispatch (single, pair, particle-vs-spline, and 3-arg array form)
    sd1_init = SplineDistribution(1, 1, 17, 4, (-Float64(dom), Float64(dom)), 0, Free())
    sd1_final = SplineDistribution(1, 1, 17, 4, (-Float64(dom), Float64(dom)), 0, Free())
    initialize!(sd1_init, SkewedBimodal())
    initialize!(sd1_final, NormalDistribution())
    sd1_init.coefficients[1] = -0.02
    pd1 = ParticleDistribution(
        1, 1, ParticleList(zeros(T, 1, 32), reshape(v_init, 1, :), reshape(w, 1, :)))

    fig_sd1 = plot_distribution(sd1_init; vdomain = (-dom, dom), npoints = 33,
        ref = v -> exp(-v^2 / 2) / sqrt(2π), title = "1D Spline")
    fig_sd1_pair = plot_distribution(
        sd1_init, sd1_final; vdomain = (-dom, dom), npoints = 33,
        ref_init = v -> exp(-v^2 / 2) / sqrt(2π), title = "1D Spline Pair")
    # 1D undershoot distribution carries a dashed magenta f_s = 0 HLines indicator
    ax_sd1 = first(c for c in fig_sd1.content if c isa Axis)
    @test any(p -> p isa HLines && p.label[] == "fₛ = 0", ax_sd1.scene.plots)
    ax_sd1_p1 = first(c for c in fig_sd1_pair.content if c isa Axis)
    @test any(p -> p isa HLines && p.label[] == "fₛ = 0", ax_sd1_p1.scene.plots)

    for fig in (
        fig_sd1,
        fig_sd1_pair,
        plot_distribution(pd1, sd1_init; vdomain = (-dom, dom), npoints = 33, nbins = 16,
        ref = v -> exp(-v^2 / 2) / sqrt(2π), title = "1D Particle vs Spline"),
        plot_distribution(f_init, f_final, grid_v;
        ref_init = ref_curve, ref_final = ref_curve, title = "1D Array Pair")
    )
        @test fig isa Figure
        save(png_file, fig)
        @test filesize(png_file) > 0
    end

    t = collect(range(zero(T), T(3.0); length = 11))
    run1d_p = (
        t = t,
        mass = ones(T, 11),
        momentum = fill(T(0.2), 11) .+ T(1e-14) .* collect(T, 0:10),
        energy = fill(T(0.5), 11) .+ T(1e-14) .* collect(T, 0:10),
        entropy = -T(1.4) .- T(0.1) .* (one(T) .- exp.(-t)),
        relative_entropy = T(0.15) .* exp.(-T(2) .* t),
        temperature = fill(T(1.0), 11),
        kappa3 = T(0.5) .* exp.(-T(3) .* t),
        kappa4 = T(0.8) .* exp.(-T(4) .* t),
        domain = dom,
        edges = edges,
        grid_v = grid_v,
        label = "1D Particle"
    )
    run1d_s = merge(run1d_p,
        (
            mass = ones(T, 11),
            momentum = fill(T(0.2), 11),
            energy = fill(T(0.5), 11),
            entropy = run1d_p.entropy .- T(1e-3),
            kappa3 = T(0.5) .* exp.(-T(3.05) .* t),
            kappa4 = T(0.8) .* exp.(-T(4.05) .* t),
            edges = nothing,
            label = "1D Spline"
        ))
    run1d_temp = (
        t = t,
        temperature = T(1.0) .+ T(0.2) .* exp.(-T(2) .* t),
        T_eq = T(1.0),
        label = "1D Temp"
    )

    for fig in (
        plot_conservation(run1d_p; title = "1D Particle Conservation"),
        plot_conservation(run1d_s; title = "1D Spline Zero Drift"),
        plot_conservation((run1d_p, run1d_s); title = "1D Particle vs Spline Conservation"),
        plot_entropy(run1d_p; title = "1D Particle Entropy"),
        plot_entropy((run1d_p, run1d_s); title = "1D Particle vs Spline Entropy"),
        plot_moments(run1d_p; case = "skewed-bimodal", nu = 1.0, title = "1D Cumulants"),
        plot_moments((run1d_p, run1d_s); case = "skewed-bimodal", nu = 1.0, title = "1D Cumulants Compare"),
        plot_moments(run1d_temp; case = "double-maxwellian", nu = 1.0, title = "1D Temp"),
        plot_moments(
        (run1d_temp,
            merge(run1d_temp, (
                temperature = run1d_temp.temperature .+ T(0.01), label = "1D Temp 2")));
        case = "double-maxwellian", nu = 1.0, title = "1D Temp Compare")
    )
        @test fig isa Figure
        save(png_file, fig)
        @test filesize(png_file) > 0
    end

    # 1D particle and pure-spline animations + 1D particle-vs-spline comparison
    gif_1dp = tempname() * ".gif"
    frames_1dp = [
        (index = 1, t = t[1], v = v_init, w = w, fs = f_init, ref = ref_curve),
        (index = 11, t = t[end], v = v_final, w = w, fs = f_final, ref = ref_curve)
    ]
    @test animate_collision_evolution(gif_1dp, run1d_p, frames_1dp;
        case = "skewed-bimodal", nu = 1.0, framerate = 2) == gif_1dp
    @test filesize(gif_1dp) > 0
    rm(gif_1dp)

    gif_1ds = tempname() * ".gif"
    frames_1ds = [
        (index = 1, t = t[1], v = nothing, w = nothing, fs = f_init, ref = ref_curve),
        (index = 11, t = t[end], v = nothing, w = nothing, fs = f_final, ref = nothing)
    ]
    @test animate_collision_evolution(gif_1ds, run1d_s, frames_1ds;
        case = "skewed-bimodal", nu = 1.0, framerate = 2) == gif_1ds
    @test filesize(gif_1ds) > 0
    rm(gif_1ds)

    gif_1dc = tempname() * ".gif"
    frames_1dc = [
        (t = t[1], idx1 = 1, idx2 = 1, v1 = v_init, w1 = w, fs1 = f_init,
            v2 = nothing, w2 = nothing, fs2 = f_init, ref = ref_curve),
        (t = t[end], idx1 = 11, idx2 = 11, v1 = v_final, w1 = w, fs1 = f_final,
            v2 = nothing, w2 = nothing, fs2 = f_final, ref = ref_curve)
    ]
    @test animate_collision_comparison(gif_1dc, run1d_p, run1d_s, frames_1dc;
        case = "skewed-bimodal", nu = 1.0, framerate = 2) == gif_1dc
    @test filesize(gif_1dc) > 0
    rm(gif_1dc)

    # 1D animations accept ParticleList 1×N v and w matrices and 2-tuple run.domain
    gif_1dpl = tempname() * ".gif"
    frames_1dpl = [
        (index = 1, t = t[1], v = pd1.particles.v, w = pd1.particles.w, fs = f_init),
        (index = 11, t = t[end], v = pd1.particles.v, w = pd1.particles.w, fs = f_final)
    ]
    run1d_tuple_dom = merge(run1d_p, (domain = (-dom, dom),))
    @test animate_collision_evolution(gif_1dpl, run1d_tuple_dom, frames_1dpl;
        case = "skewed-bimodal", nu = 1.0, framerate = 2) == gif_1dpl
    @test filesize(gif_1dpl) > 0
    rm(gif_1dpl)
    frames_1dc_pl = [
        (t = t[1], idx1 = 1, idx2 = 1, v1 = pd1.particles.v, w1 = pd1.particles.w,
            fs1 = f_init, v2 = nothing, w2 = nothing, fs2 = f_init),
        (t = t[end], idx1 = 11, idx2 = 11, v1 = pd1.particles.v, w1 = pd1.particles.w,
            fs1 = f_final, v2 = nothing, w2 = nothing, fs2 = f_final)
    ]
    @test animate_collision_comparison(
        gif_1dpl, run1d_tuple_dom, merge(run1d_s, (domain = (-dom, dom),)), frames_1dc_pl;
        case = "skewed-bimodal", nu = 1.0, framerate = 2) == gif_1dpl
    @test filesize(gif_1dpl) > 0
    rm(gif_1dpl)

    # Hostile scales, NaN/Inf dropping, OffsetVector & SubArray in NamedTuple collision runs
    t_nan = copy(t)
    t_nan[3] = T(NaN)
    e_nan = copy(run1d_p.energy)
    e_nan[4] = T(Inf)
    s_nan = copy(run1d_p.entropy)
    s_nan[5] = T(NaN)
    run_hostile = merge(run1d_p,
        (
            t = OffsetVector(t_nan, 0:10),
            mass = view(fill(T(1e-8), 11), :),
            momentum = fill(T(1e8), 11),
            energy = e_nan,
            entropy = s_nan
        ))
    for fig in (plot_conservation(run_hostile), plot_entropy(run_hostile))
        @test fig isa Figure
        save(png_file, fig)
        @test filesize(png_file) > 0
    end
    # Tiny subnormal / floatmin scale conservation
    tiny_val = nextfloat(zero(T))
    run_tiny = merge(run1d_p,
        (
            mass = fill(floatmin(T), 11),
            momentum = fill(tiny_val, 11),
            energy = fill(floatmax(T) / T(2), 11)
        ))
    fig_tiny = plot_conservation(run_tiny)
    save(png_file, fig_tiny)
    @test filesize(png_file) > 0

    # Mixing 1D and 2D runs is refused
    run2d_stub = (t = t, T11 = ones(T, 11), T22 = ones(T, 11), M4 = ones(T, 11))
    @test_throws r"^ArgumentError: cannot mix 1D and 2D runs" plot_moments(
        (run1d_p, run2d_stub); case = "skewed-bimodal")
    @test_throws r"^ArgumentError: no pair of `t` and `entropy` is finite$" plot_entropy(
        (t = t, entropy = fill(T(NaN), 11)))
    # `nothing` moment fields are refused as ArgumentError rather than missing-field errors
    @test_throws r"^ArgumentError: each run must provide 2D moments" plot_moments(
        (t = t, kappa3 = nothing); case = "skewed-bimodal")

    # Additional 1D documented validation edges
    missing_1d_gif = tempname() * "_must_not_exist_1d.gif"
    @test_throws r"^ArgumentError: npoints must be at least 2" plot_distribution(
        sd1_init; vdomain = (-dom, dom), npoints = 1)
    @test_throws r"^ArgumentError: nbins must be at least 1" plot_distribution(
        sd1_init; vdomain = (-dom, dom), nbins = 0)
    @test_throws r"^ArgumentError: vdomain must run from its lower to its upper end$" plot_distribution(
        sd1_init; vdomain = (dom, -dom))
    pd1_empty = ParticleDistribution(
        1, 1, ParticleList(zeros(T, 1, 0), zeros(T, 1, 0), zeros(T, 1, 0)))
    @test_throws r"^ArgumentError: `particles` holds no particle$" plot_distribution(
        sd1_init; vdomain = (-dom, dom), particles = pd1_empty)
    @test_throws r"^DimensionMismatch: ref holds 3 values; expected 33$" plot_distribution(
        sd1_init; vdomain = (-dom, dom), npoints = 33, ref = zeros(T, 3))
    @test_throws r"^ArgumentError: ref must be a vector of length" plot_distribution(
        sd1_init; vdomain = (-dom, dom), npoints = 33, ref = 123)
    @test_throws r"^ArgumentError: initial momentum must be finite" plot_conservation(
        merge(run1d_p, (momentum = fill(T(NaN), 11),)))
    @test_throws r"^DimensionMismatch: momentum holds 10 values; t holds 11$" plot_conservation(
        merge(run1d_p, (momentum = run1d_p.momentum[1:(end - 1)],)))
    @test_throws r"^ArgumentError: all compared 1D runs must provide compatible moment fields" plot_moments(
        (run1d_p, run1d_temp); case = "skewed-bimodal")
    @test_throws r"^ArgumentError: the two collision runs share no overlapping time interval$" plot_moments(
        (run1d_p, merge(run1d_s, (t = t .+ T(20.0),))); case = "skewed-bimodal")
    @test_throws r"^ArgumentError: the two collision runs share no overlapping time interval$" plot_moments(
        (run1d_temp, merge(run1d_temp, (t = t .+ T(20.0),))); case = "double-maxwellian")
    @test_throws r"^DimensionMismatch: kappa3 holds 10 values; t holds 11$" plot_moments(
        merge(run1d_p, (kappa3 = run1d_p.kappa3[1:(end - 1)],)); case = "skewed-bimodal")
    @test_throws r"^DimensionMismatch: kappa4 holds 10 values; t holds 11$" plot_moments(
        merge(run1d_p, (kappa4 = run1d_p.kappa4[1:(end - 1)],)); case = "skewed-bimodal")
    @test_throws r"^DimensionMismatch: temperature holds 10 values; t holds 11$" plot_moments(
        merge(run1d_temp, (temperature = run1d_temp.temperature[1:(end - 1)],));
        case = "double-maxwellian")
    @test_throws r"^DimensionMismatch: v must be a vector or a 1 × N matrix, got size \(2, 4\)$" animate_collision_evolution(
        missing_1d_gif, run1d_p,
        [(index = 1, t = t[1], v = zeros(T, 2, 4), w = fill(T(0.25), 4), fs = f_init)];
        case = "skewed-bimodal")
    @test_throws r"^DimensionMismatch: w must be a vector or a 1 × N matrix, got size \(2, 4\)$" animate_collision_evolution(
        missing_1d_gif, run1d_p,
        [(index = 1, t = t[1], v = zeros(T, 4), w = fill(T(0.25), 2, 4), fs = f_init)];
        case = "skewed-bimodal")
    @test_throws r"^ArgumentError: `v` must hold real numbers, not Bool$" animate_collision_evolution(
        missing_1d_gif, run1d_p,
        [(index = 1, t = t[1], v = trues(4), w = fill(T(0.25), 4), fs = f_init)];
        case = "skewed-bimodal")
    @test_throws r"^ArgumentError: domain must be a 2-tuple" animate_collision_evolution(
        missing_1d_gif, merge(run1d_s, (domain = "bad",)), frames_1ds;
        case = "skewed-bimodal")
    @test_throws r"^ArgumentError: run1 domain .* and run2 domain .* must match$" animate_collision_comparison(
        missing_1d_gif, run1d_p, merge(run1d_s, (domain = dom * T(2),)), frames_1dc;
        case = "skewed-bimodal")
    @test_throws r"^ArgumentError: run1 and run2 must share matching grid_v values$" animate_collision_comparison(
        missing_1d_gif, run1d_p, merge(run1d_s, (grid_v = grid_v .+ T(0.5),)), frames_1dc;
        case = "skewed-bimodal")
    @test_throws r"^DimensionMismatch: v1 must be a vector or a 1 × N matrix, got size \(2, 4\)$" animate_collision_comparison(
        missing_1d_gif, run1d_p, run1d_s,
        [(t = t[1], idx1 = 1, idx2 = 1, v1 = zeros(T, 2, 4), w1 = fill(T(0.25), 4),
            fs1 = f_init, v2 = nothing, w2 = nothing, fs2 = f_init)];
        case = "skewed-bimodal")
    @test !isfile(missing_1d_gif)

    # 1D particle-vs-spline overlay works when spatial dimensions differ (e.g. 1D1V vs 0D1V)
    sd1_0d = SplineDistribution(0, 1, 17, 4, (-Float64(dom), Float64(dom)), 0, Free())
    initialize!(sd1_0d, NormalDistribution())
    fig_xd = plot_distribution(pd1, sd1_0d; vdomain = (-dom, dom), npoints = 33, nbins = 16)
    @test fig_xd isa Figure
    save(png_file, fig_xd)
    @test filesize(png_file) > 0

    # Common-grid linear interpolation keeps bracketing endpoints outside the overlap
    ext = Base.get_extension(VlasovMethods, :VlasovMethodsMakieExt)
    tc1, dy1 = ext._collision_interp_common(
        T[0.25, 0.5, 0.75], T[0.25, 0.5, 0.75], T[0.0, 1.0], T[0.0, 1.0])
    @test tc1 ≈ [0.25, 0.5, 0.75]
    @test all(x -> isapprox(x, 0.0; atol = 8 * eps(Float64)), dy1)
    tc2, dy2 = ext._collision_interp_common(
        T[0.25, 0.5, 0.75], T[0.25, 0.5, 0.75], T[0.0, 0.5, 1.0], T[0.0, 0.5, 1.0])
    @test tc2 ≈ [0.25, 0.5, 0.75]
    @test all(x -> isapprox(x, 0.0; atol = 8 * eps(Float64)), dy2)
    tc3, dy3 = ext._collision_interp_common(
        T[0.0, 1.0], T[0.0, 1.0], T[0.25, 0.5, 0.75], T[0.25, 0.5, 0.75])
    @test tc3 ≈ [0.25, 0.5, 0.75]
    @test all(x -> isapprox(x, 0.0; atol = 8 * eps(Float64)), dy3)

    # Non-finite spline entries in comparison animations keep finite difference axis limits
    fs_nan = copy(f_init)
    fs_nan[2] = T(NaN)
    gif_nan = tempname() * ".gif"
    frames_nan = [
        (t = t[1], idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing, fs1 = fs_nan,
            v2 = nothing, w2 = nothing, fs2 = f_final),
        (t = t[end], idx1 = 11, idx2 = 11, v1 = nothing, w1 = nothing, fs1 = f_final,
            v2 = nothing, w2 = nothing, fs2 = f_final)
    ]
    @test animate_collision_comparison(gif_nan, run1d_s, run1d_s, frames_nan;
        case = "skewed-bimodal", nu = 1.0, framerate = 2) == gif_nan
    @test filesize(gif_nan) > 0
    rm(gif_nan)
end

@testset "Single-point _series! rendering, extreme T_eq overflow, and wide-span interpolation" begin
    mktempdir() do dir
        # 1. Valid 2-step runs, 1-point time overlaps, and 1-finite-pair curves render via scatter!
        # without forwarding line-only kwargs (`linewidth`, `linestyle`).
        single_point_figs = [
            "2-step plot_entropy" => plot_entropy((t = [0.0, 1.0], entropy = [-1.0, -1.1])),
            "1-pt overlap plot_entropy" => plot_entropy((
                (t = [0.0, 1.0], entropy = [-1.0, -1.1]),
                (t = [1.0, 2.0], entropy = [-1.1, -1.2])
            )),
            "1-pt overlap plot_moments 1D temp" => plot_moments(
                (
                    (t = [0.0, 1.0], temperature = [1.2, 1.1]),
                    (t = [1.0, 2.0], temperature = [1.1, 1.05])
                );
                case = "double-maxwellian"),
            "1-pt overlap plot_moments 2D bkw" => plot_moments(
                (
                    (t = [0.0, 1.0], T11 = [1.2, 1.1], T22 = [0.8, 0.9], M4 = [5.0, 6.0]),
                    (t = [1.0, 2.0], T11 = [1.1, 1.05], T22 = [0.9, 0.95], M4 = [6.0, 7.0])
                );
                case = "bkw",
                gamma = -3.0),
            "1-finite-pair plot_conservation" => plot_conservation((
                t = [0.0, 1.0], mass = [1.0, NaN], momentum = [0.0, 0.0], energy = [
                    1.0, 1.0])),
            "1-finite-pair plot_moments 1D" => plot_moments(
                (t = [0.0, 1.0], kappa3 = [0.5, NaN]); case = "skewed-bimodal"),
            "1-finite-pair plot_moments 2D" => plot_moments(
                (t = [0.0, 1.0], T11 = [0.5, NaN], T22 = [0.3, NaN], M4 = [1.0, NaN]);
                case = "bimaxwellian")
        ]
        for (i, (name, fig)) in enumerate(single_point_figs)
            @test fig isa Figure
            p = joinpath(dir, "sp_$i.png")
            save(p, fig)
            @test filesize(p) > 0
        end

        # 2. Extreme finite temperatures where `8.0 * T_eq^2` overflows to `Inf` keep finite
        # axis limits and finite plotted values in both animations and `plot_moments`.
        t_h = collect(range(0.0, 1.0; length = 5))
        gv_h = collect(range(-2.0, 2.0; length = 9))
        run_huge = (
            t = t_h, mass = ones(5), momentum = zeros(2, 5), energy = ones(5),
            entropy = collect(-1.0:-0.1:-1.4),
            T11 = fill(1e200, 5), T22 = fill(1e200, 5), M4 = fill(1e200, 5),
            domain = 2.0, grid_v = gv_h
        )
        frames_evo_h = [
            (index = 1, t = 0.0, v = nothing, w = nothing, fs = ones(9, 9)),
            (index = 5, t = 1.0, v = nothing, w = nothing, fs = ones(9, 9))
        ]
        frames_cmp_h = [
            (t = 0.0, idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing, fs1 = ones(9, 9),
                v2 = nothing, w2 = nothing, fs2 = ones(9, 9)),
            (t = 1.0, idx1 = 5, idx2 = 5, v1 = nothing, w1 = nothing, fs1 = ones(9, 9),
                v2 = nothing, w2 = nothing, fs2 = ones(9, 9))
        ]
        gif_h1 = joinpath(dir, "huge_evo.gif")
        gif_h2 = joinpath(dir, "huge_cmp.gif")
        @test animate_collision_evolution(
            gif_h1, run_huge, frames_evo_h; case = "bkw", gamma = -3.0, framerate = 2) ==
              gif_h1
        @test filesize(gif_h1) > 0
        @test animate_collision_comparison(
            gif_h2, run_huge, run_huge, frames_cmp_h;
            case = "bkw", gamma = -3.0, framerate = 2) == gif_h2
        @test filesize(gif_h2) > 0

        fig_ring_h = plot_moments(run_huge; case = "ring")
        ax_ring_1, ax_ring_2 = [c for c in fig_ring_h.content if c isa Axis]
        @test !any(p -> p isa HLines, ax_ring_1.scene.plots)
        @test ax_ring_2.ylabel[] == "|M₄(t) − M₄(t₁)|"
        @test all(pt -> isapprox(pt[2], 1e-17; rtol = 8 * eps(Float64)),
            ax_ring_2.scene.plots[1][1][])
        p_ring = joinpath(dir, "huge_ring.png")
        save(p_ring, fig_ring_h)
        @test filesize(p_ring) > 0

        # Non-constant huge M4 with overflowing 8*T_eq^2 plots |M4(t) - M4(t1)| faithfully.
        m4_nc = [1e200, 1.5e200, 2.0e200, 2.2e200, 2.5e200]
        run_huge_nc = merge(run_huge, (M4 = m4_nc,))
        fig_ring_nc = plot_moments(run_huge_nc; case = "ring")
        ax_nc_1, ax_nc_2 = [c for c in fig_ring_nc.content if c isa Axis]
        @test !any(p -> p isa HLines, ax_nc_1.scene.plots)
        @test ax_nc_2.ylabel[] == "|M₄(t) − M₄(t₁)|"
        pts_nc = ax_nc_2.scene.plots[1][1][]
        @test length(pts_nc) == 5
        @test all(pt -> isfinite(pt[2]) && pt[2] < floatmax(Float64) / 2, pts_nc)
        @test isapprox(pts_nc[1][2], 0.5e200 / 10.0; rtol = 8 * eps(Float64))
        for k in 2:5
            @test isapprox(pts_nc[k][2], abs(m4_nc[k] - m4_nc[1]); rtol = 8 * eps(Float64))
        end
        p_ring_nc = joinpath(dir, "huge_ring_nc.png")
        save(p_ring_nc, fig_ring_nc)
        @test filesize(p_ring_nc) > 0

        fig_bkw_h = plot_moments(run_huge; case = "bkw", gamma = -3.0)
        p_bkw = joinpath(dir, "huge_bkw.png")
        save(p_bkw, fig_bkw_h)
        @test filesize(p_bkw) > 0

        # 3. Linear interpolation rescales halves when `t_src[j+1] - t_src[j]` overflows `Float64`.
        ext = Base.get_extension(VlasovMethods, :VlasovMethodsMakieExt)
        y_mid = ext._linear_interp([-1e308, 1e308], [0.0, 2.0], [0.0])
        @test isapprox(y_mid[1], 1.0; rtol = 8 * eps(Float64))
    end
end

@testset "the exact anisotropy curves of plot_moments start at the run's first time" begin
    # A run on t ∈ [0.5, 1] that follows the closed law T₁₁ − T₂₂ = 0.2 e^{−8t} at ν = 1: each
    # exact curve must lie on that law, which a curve decaying from t = 0 misses by e^{−4}.
    t = collect(range(0.5, 1.0; length = 11))
    run = (t = t, T11 = 0.4 .+ 0.1 .* exp.(-8 .* t), T22 = 0.4 .- 0.1 .* exp.(-8 .* t),
        M4 = ones(11))
    fig = plot_moments(run; case = "bimaxwellian", gamma = 0.0)
    labelled(ax, prefix) = only(p
    for p in ax.scene.plots
    if haskey(p.attributes, :label) && p.label[] isa AbstractString &&
           startswith(p.label[], prefix))
    ax_T, ax_gap = [c for c in fig.content if c isa Axis]
    for (τ, y) in labelled(ax_T, "exact")[1][]
        @test isapprox(y, 0.4 + 0.1 * exp(-8τ); rtol = 16 * eps())
    end
    # The run's gap at t = 0.5 is the difference of two values near 0.4, which carries an absolute
    # rounding error of a few `eps(0.4)`; the curve inherits it relative to that gap.
    for (τ, y) in labelled(ax_gap, "exact")[1][]
        @test isapprox(y, 0.2 * exp(-8τ); rtol = 8 * eps(0.4) / (0.2 * exp(-4)))
    end
end

@testset "the collision figures draw the values that their runs determine" begin
    axes_of(fig) = [c for c in fig.content if c isa Axis]
    labelled(ax, prefix) = only(p
    for p in ax.scene.plots
    if haskey(p.attributes, :label) && p.label[] isa AbstractString &&
           startswith(p.label[], prefix))
    # The inputs below are dyadic, so each drawn value is exact up to the rounding of one
    # subtraction and one division or one histogram sum.
    rtol = 8 * eps()

    # plot_conservation: the mass drift is relative to a mass of 2, the momentum changes in its
    # second component only, and each quantity drifts by its own amount. The drift at t = 0 is
    # zero and is drawn at the floor, so the later samples carry the values.
    run = (t = [0.0, 1.0, 2.0], mass = [2.0, 2.25, 2.5], energy = [4.0, 5.0, 7.0],
        momentum = [0.5 0.5 0.5; 0.0 0.375 -0.5])
    energy, momentum, mass = only(axes_of(plot_conservation(run))).scene.plots
    for (series, drift) in ((mass, [0.125, 0.25]), (momentum, [0.375, 0.5]),
        (energy, [0.25, 0.75]))
        @test first.(series[1][]) == run.t
        @test isapprox(last.(series[1][])[2:end], drift; rtol)
    end

    # plot_distribution(particles, spline): the histogram of 4 bins of width 2 is the weight in
    # each bin divided by the width
    sd = SplineDistribution(1, 1, 17, 4, (-4.0, 4.0), 0, Free())
    initialize!(sd, NormalDistribution())
    pd = ParticleDistribution(1, 1,
        ParticleList(zeros(1, 3), [-3.5 0.5 0.75], [1.0 0.5 0.25]))
    ax = only(axes_of(plot_distribution(pd, sd; vdomain = (-4.0, 4.0), nbins = 4)))
    bars = only(p for p in ax.scene.plots if p isa BarPlot)
    @test isapprox(first.(bars[1][]), [-3.0, -1.0, 1.0, 3.0]; rtol)
    @test isapprox(last.(bars[1][]), [0.5, 0.0, 0.375, 0.0]; rtol)

    # plot_entropy: the per-step change is S(t_k) − S(t_{k−1}), with its sign, and a step
    # with a non-finite end has no change: the change from t = 0 to t = 2 is not a step
    for (entropy, t_steps, steps) in (
        ([-1.0, -0.75, -0.25, -0.5], [1.0, 2.0, 3.0],
        [0.25, 0.5, -0.25]),
        ([-1.0, NaN, -0.25, -0.5], [3.0], [-0.25]))
        _, ax_step = axes_of(plot_entropy((; t = [0.0, 1.0, 2.0, 3.0], entropy)))
        step = first(ax_step.scene.plots)
        @test first.(step[1][]) == t_steps
        @test isapprox(last.(step[1][]), steps; rtol)
    end
    # the relative entropy has a value at t = 0 where the entropy has none, and its axis
    # spans it
    _, _, ax_rel = axes_of(plot_entropy((t = [0.0, 1.0, 2.0],
        entropy = [NaN, -2.0, -3.0], relative_entropy = [0.375, 0.25, 0.125])))
    @test first(ax_rel.limits[]) == (0.0, 2.0)

    # plot_moments in 1D: the exact curves decay at 3ν and 4ν for the cumulants and at 2ν for
    # the temperature gap, from the first time of the run. The rounding of the exponent
    # `m ν (t − t₁)`, at most `4ν t₁` in size, carries into the curve relative to its value; the
    # gap `T(t₁) − T_eq` is a difference of two values near 1, so its absolute rounding of a few
    # `eps(1.0)` carries into the temperature curve relative to the gap.
    ν = 0.7
    t = collect(range(0.5, 2.0; length = 7))
    rtol_exp = 8 * eps() * (1 + 4ν * last(t))
    ax_κ, _ = axes_of(plot_moments(
        (t = t, kappa3 = 0.5 .* exp.(-3ν .* t), kappa4 = 0.8 .* exp.(-4ν .* t));
        case = "skewed-bimodal", nu = ν))
    for (prefix, m, c) in (("exact exp(−3ν", 3, 0.5), ("exact exp(−4ν", 4, 0.8))
        for (τ, y) in labelled(ax_κ, prefix)[1][]
            @test isapprox(y, c * exp(-m * ν * τ); rtol = rtol_exp)
        end
    end
    _, ax_gap = axes_of(plot_moments(
        (t = t, temperature = 1.0 .+ 0.2 .* exp.(-2ν .* t), T_eq = 1.0);
        case = "double-maxwellian", nu = ν))
    gap₁ = 0.2 * exp(-2ν * first(t))
    for (τ, y) in labelled(ax_gap, "exact")[1][]
        @test isapprox(y, 0.2 * exp(-2ν * τ); rtol = rtol_exp + 8 * eps(1.0) / gap₁)
    end
end

# The `x` limits that are set on the first axis of `fig`, and the span that is drawn once `fig` is
# saved, as `(lo, hi)`.
function time_limits(fig)
    ax = fig.content[1]
    file = tempname() * ".png"
    save(file, fig)
    @test filesize(file) > 0
    drawn = ax.finallimits[]
    return first(ax.limits[]), (drawn.origin[1], drawn.origin[1] + drawn.widths[1])
end

@testset "a time axis spans the first to the last time, with no padding, $T" for T in (Float64, Float32)
    # a run that starts at another time than zero, so that a span from zero fails
    t = collect(T, 0.5:0.25:3)
    t₀, t₁ = first(t), last(t)
    y = exp.(-t)
    drift = T(2) .+ T(0.1) .* sin.(t)

    figures = [
        "plot_series" => plot_series(t, (y,)),
        "plot_groups" => plot_groups(t, ["a" => [y], "b" => [2 .* y]]),
        # the drift and the error at `t₀` are zero and dropped, so the lines start at `t[2]`
        "plot_conservation" => plot_conservation(t, (drift,); labels = ["mass"]),
        "plot_entropy" => plot_entropy(t, y),
        "plot_error" => plot_error(t, abs.(drift .- first(drift)), y)
    ]
    @testset "$name" for (name, fig) in figures
        set, drawn = time_limits(fig)
        @test set == (t₀, t₁)
        # the drawn span is the set one; Makie draws the limits in `Float32`
        @test all(isapprox.(drawn, (t₀, t₁); rtol = 8 * eps(Float32)))
    end

    # the damping figure spans the runs, and cuts a reference line that reaches beyond them
    run1 = (t = t, y = -T(0.15) .* t, peak_t = T[1], peak_y = T[-0.15], label = "a")
    run2 = (t = t[3:end], y = -T(0.16) .* t[3:end], peak_t = T[2], peak_y = T[-0.32],
        label = "b")
    reference = (t = T[0, 4], y = T[0, -0.6], label = "reference")
    fig = plot_damping([run1, run2], reference)
    set, drawn = time_limits(fig)
    @test set == (t₀, t₁)
    @test all(isapprox.(drawn, (t₀, t₁); rtol = 8 * eps(Float32)))
    # the `y` axis fits what is drawn within the span, from `run2` at `t₁` to `run1` and the
    # reference at `t₀`, and leaves no room for the reference's ends at `t = 0` and `t = 4`
    ylo, yhi = -T(0.16) * t₁, -T(0.15) * t₀
    drawn = fig.content[1].finallimits[]
    lo, hi = drawn.origin[2], drawn.origin[2] + drawn.widths[2]
    @test lo < ylo && hi > yhi
    @test lo > ylo - (yhi - ylo) / 10 && hi < yhi + (yhi - ylo) / 10
    # a reference that lies beyond the runs has no part in the span
    set, _ = time_limits(plot_damping([run1], (
        t = T[4, 5], y = T[0, -1], label = "beyond")))
    @test set == (t₀, t₁)
    # a run whose times are not sorted has no first and last time: Makie chooses the limits
    unsorted = (
        t = T[1, 0, 2, 3], y = T[1, 2, 3, 4], peak_t = T[1], peak_y = T[1], label = "d")
    set, drawn = time_limits(plot_damping([unsorted], reference))
    @test isnothing(set)
    @test first(drawn) < 0
    late = (
        t = t[3:end], y = -T(0.2) .* t[3:end], peak_t = T[2], peak_y = T[-0.4], label = "c")
    set, _ = time_limits(plot_damping([late, run1], reference))
    @test set == (t₀, t₁)

    # one time has no span, a time that is not finite has no place on the axis, and a reversed
    # series has no first and last time: Makie chooses the limits
    set, _ = time_limits(plot_entropy(T[1], T[2]))
    @test isnothing(set)
    set, _ = time_limits(plot_series(T[0, 1, Inf], (T[1, 2, 3],)))
    @test isnothing(set)
    set, _ = time_limits(plot_entropy(T[0, NaN, 2, 3], T[1, 2, 3, 4]))
    @test isnothing(set)
    set, _ = time_limits(plot_series(T[2, 1, 0], (T[1, 2, 3],)))
    @test isnothing(set)

    # an abscissa in any order, such as the parameters of a sweep, with `t[1] < t[end]`: a span
    # from `t[1]` to `t[end]` would hide the point at `t = 0`
    set, drawn = time_limits(plot_series(T[1, 0, 2], (T[1, 2, 3],)))
    @test isnothing(set)
    @test first(drawn) < 0
end

@testset "Extreme-scale span matching, width-safe limits, and hostile inputs" begin
    ext = Base.get_extension(VlasovMethods, :VlasovMethodsMakieExt)

    @testset "_matching_span_atol and comparison grid/domain guards ($T)" for T in (Float32,
        Float64)
        # Branch-free half-scaled tolerance stays finite and symmetric across extreme spans.
        for (a1, b1, a2, b2) in (
            (-floatmax(T), floatmax(T), -one(T), one(T)),
            (-T(1.3e8), T(1.3e8), -one(T), one(T)),
            (T(1.3e-8), T(2.6e-8), T(1.3e-8), T(2.6e-8)),
            (floatmin(T), T(2) * floatmin(T), floatmin(T), T(2) * floatmin(T)),
            (nextfloat(zero(T)), T(2) * nextfloat(zero(T)), nextfloat(zero(T)),
            T(2) * nextfloat(zero(T))),
            (zero(T), zero(T), zero(T), zero(T))
        )
            atol_12 = ext._matching_span_atol(a1, b1, a2, b2)
            atol_21 = ext._matching_span_atol(a2, b2, a1, b1)
            @test atol_12 isa Float64
            @test isfinite(atol_12) && atol_12 ≥ 0.0
            @test atol_12 == atol_21
        end
        @test ext._matching_span_atol(-floatmax(T), floatmax(T), -one(T), one(T)) > 0.0

        mktempdir() do dir
            gif = joinpath(dir, "reject.gif")
            t = T[0, 1]
            # 2D grid_v mismatch across extreme and normal scales (both argument orders).
            gv_huge_list = T === Float64 ?
                           (T[-1e308, 1e308], T[-floatmax(T), floatmax(T)],
                T[-1.3e8, 1.3e8]) :
                           (T[-floatmax(T), floatmax(T)], T[-1.3e8, 1.3e8])
            run2_base = (
                t = t, mass = T[1, 1], momentum = zeros(T, 2, 2), energy = T[1, 1],
                entropy = T[-1, -1.1], T11 = T[1, 1], T22 = T[1, 1], M4 = T[8, 8],
                domain = T(2), grid_v = T[-1, 1]
            )
            frames2 = [(t = T(0), idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing,
                fs1 = zeros(T, 2, 2), v2 = nothing, w2 = nothing, fs2 = zeros(T, 2, 2))]
            for gv_big in gv_huge_list
                run2_big = merge(run2_base, (grid_v = gv_big,))
                @test_throws r"^ArgumentError: run1 and run2 must share matching grid_v values$" animate_collision_comparison(
                    gif, run2_big, run2_base, frames2; case = "bimaxwellian", framerate = 2)
                @test !isfile(gif)
                @test_throws r"^ArgumentError: run1 and run2 must share matching grid_v values$" animate_collision_comparison(
                    gif, run2_base, run2_big, frames2; case = "bimaxwellian", framerate = 2)
                @test !isfile(gif)
            end

            # 1D grid_v and domain mismatches across extreme and normal scales (both orders).
            run1_base = (
                t = t, mass = T[1, 1], momentum = zeros(T, 2), energy = T[1, 1],
                entropy = T[-1, -1.1], kappa3 = T[0.5, 0.4],
                domain = (T(-1), T(1)), grid_v = T[-1, 1]
            )
            frames1 = [(t = T(0), idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing,
                fs1 = zeros(T, 2), v2 = nothing, w2 = nothing, fs2 = zeros(T, 2))]
            for gv_big in gv_huge_list
                run1_big_gv = merge(run1_base, (grid_v = gv_big,))
                @test_throws r"^ArgumentError: run1 and run2 must share matching grid_v values$" animate_collision_comparison(
                    gif, run1_big_gv, run1_base, frames1;
                    case = "skewed-bimodal", framerate = 2)
                @test !isfile(gif)
                @test_throws r"^ArgumentError: run1 and run2 must share matching grid_v values$" animate_collision_comparison(
                    gif, run1_base, run1_big_gv, frames1;
                    case = "skewed-bimodal", framerate = 2)
                @test !isfile(gif)

                run1_big_dom = merge(run1_base, (domain = (gv_big[1], gv_big[2]),))
                @test_throws r"^ArgumentError: run1 domain \(.+\) and run2 domain \(.+\) must match$" animate_collision_comparison(
                    gif, run1_big_dom, run1_base, frames1;
                    case = "skewed-bimodal", framerate = 2)
                @test !isfile(gif)
                @test_throws r"^ArgumentError: run1 domain \(.+\) and run2 domain \(.+\) must match$" animate_collision_comparison(
                    gif, run1_base, run1_big_dom, frames1;
                    case = "skewed-bimodal", framerate = 2)
                @test !isfile(gif)
            end
        end
    end

    @testset "Width-safe _safe_padded_limits, linear axes, and 1D ax_diff overflow" begin
        # Exact branch-removal checks on `_safe_padded_limits`.
        y_lo, y_hi = ext._safe_padded_limits(8.0, floatmax(Float64), 0.05)
        @test (y_lo, y_hi) == (8.0, floatmax(Float64))
        @test isfinite(y_hi - y_lo)

        y_lo0, y_hi0 = ext._safe_padded_limits(0.0, floatmax(Float64), 0.05)
        @test (y_lo0, y_hi0) == (0.0, floatmax(Float64))
        @test isfinite(y_hi0 - y_lo0)

        for (lo, hi) in (
            (-floatmax(Float64) / 2, floatmax(Float64) / 2),
            (-0.9e308, 0.85e308)
        )
            a, b = ext._safe_padded_limits(lo, hi, 0.05)
            @test (a, b) == (lo, hi)
            @test isfinite(b - a)
        end

        for (lo, hi) in (
            (floatmax(Float64), floatmax(Float64)),
            (-floatmax(Float64), -floatmax(Float64)),
            (1e308, 1e308),
            (floatmin(Float64), 2 * floatmin(Float64)),
            (nextfloat(0.0), nextfloat(0.0)),
            (0.0, 0.0),
            (1.3e8, 2.6e8),
            (1.3e-8, 2.6e-8)
        )
            a, b = ext._safe_padded_limits(lo, hi, 0.05)
            @test isfinite(a) && isfinite(b) && b > a && isfinite(b - a)
        end

        mktempdir() do dir
            # Branch-removal test: ring case with M4 = floatmax(Float64) and m4_eq = 8.0.
            fig_ring_fmax = plot_moments(
                (t = [0.0, 1.0], T11 = [1.0, 1.0], T22 = [1.0, 1.0],
                    M4 = [floatmax(Float64), floatmax(Float64)]);
                case = "ring")
            p_ring_fmax = joinpath(dir, "ring_fmax.png")
            save(p_ring_fmax, fig_ring_fmax)
            @test filesize(p_ring_fmax) > 0

            # Branch-removal test: ring case with finite m4_eq where M4 - m4_eq overflows.
            fig_ring_gap = plot_moments(
                (t = [0.0, 1.0], T11 = [4e153, 4e153], T22 = [4e153, 4e153],
                    M4 = [-1e308, 1e308]);
                case = "ring")
            _, ax_ring_gap = [c for c in fig_ring_gap.content if c isa Axis]
            @test all(pt -> isfinite(pt[2]), ax_ring_gap.scene.plots[1][1][])
            p_ring_gap = joinpath(dir, "ring_gap_overflow.png")
            save(p_ring_gap, fig_ring_gap)
            @test filesize(p_ring_gap) > 0

            # Branch-removal test: 1D comparison animation with diff span overflowing 2.2 * dmax.
            run1_cmp = (
                t = [0.0, 1.0], mass = [1.0, 1.0], momentum = [0.0, 0.0],
                energy = [1.0, 1.0], entropy = [-1.0, -1.1], kappa3 = [0.5, 0.4],
                domain = (-1.0, 1.0), grid_v = [-1.0, 1.0]
            )
            for val in (1e308, floatmax(Float64))
                frames_bigdiff = [(t = 0.0, idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing,
                    fs1 = [0.0, val], v2 = nothing, w2 = nothing, fs2 = [0.0, 0.0])]
                gif_bd = joinpath(dir, "cmp1d_diff_$(val == 1e308 ? "1e308" : "fmax").gif")
                @test animate_collision_comparison(
                    gif_bd, run1_cmp, run1_cmp, frames_bigdiff;
                    case = "skewed-bimodal", framerate = 2) == gif_bd
                @test filesize(gif_bd) > 0
            end

            # All linear-scale axes in `plot_entropy`, `_plot_relative_entropy_panel!`, and
            # `plot_moments` survive extreme values up to `floatmax(Float64)`.
            extreme_figs = [
                "entropy_1_fmax" => plot_entropy((
                    t = [0.0, 1.0], entropy = [floatmax(Float64), floatmax(Float64)],
                    relative_entropy = [-1.0, floatmax(Float64)])),
                "entropy_2_1e308" => plot_entropy((
                    (t = [0.0, 1.0], entropy = [1e308, 1e308],
                        relative_entropy = [-1.0, 1e307]),
                    (t = [0.0, 1.0], entropy = [0.0, 1e308],
                        relative_entropy = [-2.0, 1e307])
                )),
                "entropy_2_fmax" => plot_entropy((
                    (t = [0.0, 1.0], entropy = [floatmax(Float64), floatmax(Float64)]),
                    (t = [0.0, 1.0], entropy = [0.0, 0.0])
                )),
                "entropy_2arg_1pt_fmax" => plot_entropy([0.0], [floatmax(Float64)]),
                "moments_1d_cum_fmax" => plot_moments(
                    (t = [0.0, 1.0], kappa3 = [floatmax(Float64), floatmax(Float64)],
                        kappa4 = [0.0, floatmax(Float64)]);
                    case = "skewed-bimodal", nu = 0.0),
                "moments_1d_temp_single_fmax" => plot_moments(
                    (t = [0.0, 1.0],
                        temperature = [floatmax(Float64), floatmax(Float64)],
                        T_eq = 1.0);
                    case = "double-maxwellian"),
                "moments_1d_temp_pair_fmax" => plot_moments(
                    (
                        (t = [0.0, 1.0], temperature = [0.0, floatmax(Float64)]),
                        (t = [0.0, 1.0], temperature = [0.0, 0.0])
                    );
                    case = "double-maxwellian"),
                "moments_2d_bkw_single_fmax" => plot_moments(
                    (t = [0.0, 1.0], T11 = [1.0, 1.0], T22 = [1.0, 1.0],
                        M4 = [0.0, floatmax(Float64)]);
                    case = "bkw", gamma = -3.0),
                "moments_2d_bkw_pair_fmax" => plot_moments(
                    (
                        (t = [0.0, 1.0], T11 = [1.0, 1.0], T22 = [1.0, 1.0],
                            M4 = [0.0, floatmax(Float64)]),
                        (t = [0.0, 1.0], T11 = [1.0, 1.0], T22 = [1.0, 1.0],
                            M4 = [0.0, 0.0])
                    );
                    case = "bkw", gamma = -3.0),
                "moments_2d_bkw_maxwell_fmax" => plot_moments(
                    (t = [0.0, 1.0], T11 = [1.0, 1.0], T22 = [1.0, 1.0],
                        M4 = [floatmax(Float64), floatmax(Float64)]);
                    case = "bkw", gamma = 0.0),
                "moments_2d_aniso_single_fmax" => plot_moments(
                    (t = [0.0, 1.0], T11 = [floatmax(Float64), floatmax(Float64)],
                        T22 = [floatmax(Float64), floatmax(Float64)],
                        M4 = [1.0, 1.0]);
                    case = "bimaxwellian", gamma = -3.0),
                "moments_2d_aniso_pair_fmax" => plot_moments(
                    (
                        (t = [0.0, 1.0], T11 = [0.0, floatmax(Float64)],
                            T22 = [0.0, floatmax(Float64)], M4 = [1.0, 1.0]),
                        (t = [0.0, 1.0], T11 = [0.0, 1.0], T22 = [0.0, 1.0],
                            M4 = [1.0, 1.0])
                    );
                    case = "bimaxwellian", gamma = -3.0)
            ]
            for (i, (_, fig)) in enumerate(extreme_figs)
                @test fig isa Figure
                p = joinpath(dir, "ext_$i.png")
                save(p, fig)
                @test filesize(p) > 0
            end
        end
    end

    @testset "Hostile-scale sweep across plotting and animations ($T)" for T in (Float32,
        Float64)
        mktempdir() do dir
            t = T[0, 1]
            # Representative positive scales: non-power-of-2, near floatmax, near floatmin,
            # subnormal, and zero (for quantities allowed to be zero).
            pos_scales = T === Float64 ?
                         (T(1.3e8), T(1.3e-8), T(1e308), floatmax(T), floatmin(T),
                nextfloat(zero(T))) :
                         (T(1.3e8), T(1.3e-8), floatmax(T), floatmin(T), nextfloat(zero(T)))

            for (si, s) in enumerate(pos_scales)
                r1 = (
                    t = t, mass = T[s, s], momentum = T[zero(T), zero(T)],
                    energy = T[s, s], entropy = T[s, s],
                    kappa3 = T[s, s], temperature = T[s, s]
                )
                r2 = (
                    t = t, mass = T[s, s], momentum = zeros(T, 2, 2),
                    energy = T[s, s], entropy = T[s, s],
                    T11 = T[s, s], T22 = T[s, s], M4 = T[s, s]
                )
                for (tag, fig) in (
                    ("cons1", plot_conservation(r1)),
                    ("cons2", plot_conservation(r2)),
                    ("ent1", plot_entropy(r1)),
                    ("mom_k", plot_moments(r1; case = "skewed-bimodal", nu = zero(T))),
                    ("mom_t",
                    plot_moments((t = t, temperature = T[s, s]);
                        case = "double-maxwellian")),
                    ("mom_bkw", plot_moments(r2; case = "bkw", gamma = T(-3))),
                    ("mom_ring", plot_moments(r2; case = "ring")),
                    ("mom_bi", plot_moments(r2; case = "bimaxwellian", gamma = T(-3)))
                )
                    @test fig isa Figure
                    p = joinpath(dir, "$(tag)_$(si).png")
                    save(p, fig)
                    @test filesize(p) > 0
                end
            end

            # Zero series, [0, floatmax(T)], [floatmin(T), 2*floatmin(T)], and 1-element 2-arg entropy.
            for (zi, vals) in enumerate((
                T[zero(T), zero(T)],
                T[zero(T), floatmax(T)],
                T[floatmin(T), T(2) * floatmin(T)]
            ))
                for (tag, fig) in (
                    ("ent_z", plot_entropy((t = t, entropy = vals))),
                    ("mom_k_z",
                    plot_moments((t = t, kappa3 = vals); case = "skewed-bimodal",
                        nu = zero(T))),
                    ("mom_t_z",
                    plot_moments((t = t, temperature = vals);
                        case = "double-maxwellian")),
                    ("mom_bi_z",
                    plot_moments((t = t, T11 = vals, T22 = vals, M4 = vals);
                        case = "bimaxwellian", gamma = T(-3)))
                )
                    @test fig isa Figure
                    p = joinpath(dir, "$(tag)_$(zi).png")
                    save(p, fig)
                    @test filesize(p) > 0
                end
            end
            fig_1pt = plot_entropy(T[0], T[1])
            @test fig_1pt isa Figure
            p_1pt = joinpath(dir, "ent_1pt.png")
            save(p_1pt, fig_1pt)
            @test filesize(p_1pt) > 0

            # 1D and 2D animations across extreme scales (keeping 2D heatmap colorrange below
            # upstream Colorbar ~1e307 limit K266 while testing extreme moment/entropy scales).
            anim_scales_1d = (T(1.3e8), T(1.3e-8), floatmax(T), floatmin(T),
                nextfloat(zero(T)), zero(T))
            for (ai, s) in enumerate(anim_scales_1d)
                m_val = iszero(s) ? one(T) : s
                r1_a = (
                    t = t, mass = T[m_val, m_val], momentum = zeros(T, 2),
                    energy = T[m_val, m_val], entropy = T[s, s],
                    kappa3 = T[s, s], domain = (T(-1), T(1)), grid_v = T[-1, 1]
                )
                fr_evo1 = [(
                    index = 1, t = T(0), v = nothing, w = nothing, fs = T[zero(T), s])]
                fr_cmp1 = [(t = T(0), idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing,
                    fs1 = T[zero(T), s], v2 = nothing, w2 = nothing, fs2 = zeros(T, 2))]
                g_e1 = joinpath(dir, "evo1_$(ai).gif")
                g_c1 = joinpath(dir, "cmp1_$(ai).gif")
                @test animate_collision_evolution(g_e1, r1_a, fr_evo1;
                    case = "skewed-bimodal", nu = zero(T), framerate = 2) == g_e1
                @test filesize(g_e1) > 0
                @test animate_collision_comparison(g_c1, r1_a, r1_a, fr_cmp1;
                    case = "skewed-bimodal", nu = zero(T), framerate = 2) == g_c1
                @test filesize(g_c1) > 0
            end
            if T === Float64
                fr_e1_fb = [
                    (index = 1, t = 0.0, v = nothing, w = nothing, fs = [0.0, 1.0]),
                    (index = 2, t = 1.0, v = nothing, w = nothing, fs = [0.0, 1.0])
                ]
                for (tag, e_vals) in (
                    ("fmax_const", [floatmax(T), floatmax(T)]),
                    ("fmax_span", [1.0, floatmax(T)])
                )
                    r1_fb = (
                        t = t, mass = [1.0, 1.0], momentum = zeros(T, 2),
                        energy = e_vals, entropy = [-1.0, -1.1],
                        domain = (-1.0, 1.0), grid_v = [-1.0, 1.0]
                    )
                    g_fb = joinpath(dir, "evo1_energy_fb_$(tag).gif")
                    @test animate_collision_evolution(g_fb, r1_fb, fr_e1_fb;
                        case = "skewed-bimodal", nu = 0.0, framerate = 2) == g_fb
                    @test filesize(g_fb) > 0
                end
            end

            anim_scales_2d = T === Float32 ?
                             (T(1.3e8), T(1.3e-8), floatmax(T) / T(2), floatmin(T),
                nextfloat(zero(T)), zero(T)) :
                             (T(1.3e8), T(1.3e-8), floatmin(T), nextfloat(zero(T)), zero(T))
            for (ai, s) in enumerate(anim_scales_2d)
                m_val = iszero(s) ? one(T) : s
                r2_a = (
                    t = t, mass = T[m_val, m_val], momentum = zeros(T, 2, 2),
                    energy = T[m_val, m_val], entropy = T[s, s],
                    T11 = T[s, s], T22 = T[s, s], M4 = T[s, s],
                    domain = T(2), grid_v = T[-1, 1]
                )
                fs2 = T[zero(T) s; zero(T) zero(T)]
                fr_evo2 = [(index = 1, t = T(0), v = nothing, w = nothing, fs = fs2)]
                fr_cmp2 = [(t = T(0), idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing,
                    fs1 = fs2, v2 = nothing, w2 = nothing, fs2 = zeros(T, 2, 2))]
                g_e2 = joinpath(dir, "evo2_$(ai).gif")
                g_c2 = joinpath(dir, "cmp2_$(ai).gif")
                @test animate_collision_evolution(g_e2, r2_a, fr_evo2;
                    case = "bimaxwellian", gamma = T(-3), framerate = 2) == g_e2
                @test filesize(g_e2) > 0
                @test animate_collision_comparison(g_c2, r2_a, r2_a, fr_cmp2;
                    case = "bimaxwellian", gamma = T(-3), framerate = 2) == g_c2
                @test filesize(g_c2) > 0
            end
            if T === Float64
                r2_fmax = (
                    t = t, mass = [floatmax(T), floatmax(T)], momentum = zeros(T, 2, 2),
                    energy = [floatmax(T), floatmax(T)],
                    entropy = [floatmax(T), floatmax(T)],
                    T11 = [floatmax(T), floatmax(T)], T22 = [floatmax(T), floatmax(T)],
                    M4 = [floatmax(T), floatmax(T)], domain = 2.0, grid_v = [-1.0, 1.0]
                )
                fr_e2_fm = [(index = 1, t = 0.0, v = nothing, w = nothing, fs = ones(2, 2))]
                fr_c2_fm = [(t = 0.0, idx1 = 1, idx2 = 1, v1 = nothing, w1 = nothing,
                    fs1 = ones(2, 2), v2 = nothing, w2 = nothing, fs2 = zeros(2, 2))]
                g_e2_fm = joinpath(dir, "evo2_fmax.gif")
                g_c2_fm = joinpath(dir, "cmp2_fmax.gif")
                @test animate_collision_evolution(g_e2_fm, r2_fmax, fr_e2_fm;
                    case = "bimaxwellian", gamma = -3.0, framerate = 2) == g_e2_fm
                @test filesize(g_e2_fm) > 0
                @test animate_collision_comparison(g_c2_fm, r2_fmax, r2_fmax, fr_c2_fm;
                    case = "bimaxwellian", gamma = -3.0, framerate = 2) == g_c2_fm
                @test filesize(g_c2_fm) > 0
            end

            # Empty / < 2 times throw anchored ArgumentError; partial NaN/Inf dropped cleanly;
            # all-non-finite curves and non-finite domain/grid_v throw anchored ArgumentError.
            @test_throws r"^ArgumentError: a collision run must hold at least two times, got 0$" plot_entropy((
                t = T[], entropy = T[]))
            @test_throws r"^ArgumentError: a collision run must hold at least two times, got 1$" plot_entropy((
                t = T[0], entropy = T[1]))
            @test_throws r"^ArgumentError: a collision run must hold at least two times, got 1$" plot_conservation((
                t = T[0], mass = T[1], momentum = T[0], energy = T[1]))
            @test_throws r"^ArgumentError: a collision run must hold at least two times, got 1$" plot_moments(
                (t = T[0], kappa3 = T[0.5]); case = "skewed-bimodal")

            fig_drop = plot_entropy((
                t = T[0, 0.5, 1, 1.5], entropy = T[-1, NaN, -1.2, Inf]))
            @test fig_drop isa Figure
            p_drop = joinpath(dir, "drop_nonfin.png")
            save(p_drop, fig_drop)
            @test filesize(p_drop) > 0

            @test_throws r"^ArgumentError: no pair of `t` and `entropy` is finite$" plot_entropy((
                t = T[0, 1], entropy = T[NaN, Inf]))
            @test_throws r"^ArgumentError: no pair of `t` and `S` is finite$" plot_entropy(
                T[0, 1], T[NaN, Inf])
            @test_throws r"^ArgumentError: domain must be positive and finite, got Inf" animate_collision_evolution(
                joinpath(dir, "bad_dom.gif"),
                (t = t, mass = T[1, 1], momentum = zeros(T, 2, 2), energy = T[1, 1],
                    entropy = T[-1, -1.1], T11 = T[1, 1], T22 = T[1, 1], M4 = T[8, 8],
                    domain = T(Inf), grid_v = T[-1, 1]),
                [(index = 1, t = T(0), v = nothing, w = nothing, fs = zeros(T, 2, 2))];
                case = "bimaxwellian", framerate = 2)
            @test_throws r"^ArgumentError: grid_v must hold finite points$" animate_collision_evolution(
                joinpath(dir, "bad_gv.gif"),
                (t = t, mass = T[1, 1], momentum = zeros(T, 2, 2), energy = T[1, 1],
                    entropy = T[-1, -1.1], T11 = T[1, 1], T22 = T[1, 1], M4 = T[8, 8],
                    domain = T(2), grid_v = T[NaN, 1]),
                [(index = 1, t = T(0), v = nothing, w = nothing, fs = zeros(T, 2, 2))];
                case = "bimaxwellian", framerate = 2)
        end
    end
end
