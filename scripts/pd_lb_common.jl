# The part that the drivers of the Lenard–Bernstein manuscript's figures share: `pd_lb_fig1_2.jl`,
# `pd_lb_fig3_6.jl`, `pd_lb_fig7_8.jl`, `pd_lb_fig9_10.jl` and `pd_lb_fig11.jl`, and the driver of
# the metriplectic manuscript's tests and the Lenard–Bernstein example, `lenard_bernstein.jl`.
# Each driver includes this file first. It holds the command line with `--quick`, the spline basis
# of `M` basis functions, the time stepping, the diagnostics, the HDF5 record and the saving of a
# figure.
#
# The knots of the basis are the option `--knots` of the five figure drivers (`DRIVER_KNOTS`).
# The default of `pd_lb_fig3_6.jl`, `pd_lb_fig7_8.jl`, `pd_lb_fig9_10.jl` and `pd_lb_fig11.jl`,
# `tails8`, differs from the setup that the manuscript states, 41 uniform cubic splines on
# [−10, 10]: it takes the knots from the initial sample of each run, equal cells on the core
# between the 0.5 % and 99.5 % quantiles of the initial velocities and 8 geometrically growing
# cells on each side out to ±10, with the same number `M` of basis functions, and needs `M ≥ 20`.
# `--knots uniform` gives the manuscript's uniform knots and reproduces its setup; it is the
# default of `pd_lb_fig1_2.jl`, whose figure 1 does not converge in `M` on `tails8` (K184).
# `scripts/velocity_knots.jl` measures where the runs stop on the `uniform`, `tails8`, `quantile`
# and `tails2` knots (K94).
#
# Every HDF5 file a driver writes carries the attributes `commit`, the `git rev-parse HEAD` of
# the checkout that holds this file or `"unknown"` outside a git checkout, and `command`, the
# driver's own arguments as `Base.shell_escape` quotes them for the shell, plus `script` and one
# attribute per option, so that the file names the command that regenerates it.

const STARTED = time()

include(joinpath(@__DIR__, "options.jl"))

using Printf

using CairoMakie
using HDF5
using SimpleSplines: SplineQuadrature
using Statistics: quantile
using VlasovMethods

import GeometricIntegrators

const VELOCITY_DOMAIN = (-10.0, 10.0)

# The order of the B-splines, 4 for the cubic splines of every figure.
const ORDER = 4

const COMMAND = Base.shell_escape(ARGS...)
const SCRIPT = basename(PROGRAM_FILE)

function git_commit()
    try
        return readchomp(pipeline(`git -C $(@__DIR__) rev-parse HEAD`; stderr = devnull))
    catch
        return "unknown"
    end
end

const COMMIT = git_commit()

function _flag_value_common(args, flag, default)
    i = findfirst(==(flag), args)
    return i === nothing || i == length(args) ? default : args[i + 1]
end

"""
    pd_lb_options(args; paper, quick) -> (quick::Bool, options::NamedTuple)

The options of a driver: `paper` holds the defaults of the full run, the manuscript's parameters
but for the knots `tails8` where it names them (`DRIVER_KNOTS`), and `quick` the defaults that
the flag `--quick` replaces them with, for the short run of `scripts/gate.jl`. `--quick` takes no
value. Every other flag goes to `parse_arguments`, which also creates `--runs-dir` and
`--results-dir`.
Where the options hold `knots`, a value that `DRIVER_KNOTS` does not name throws its
`ArgumentError` before `parse_arguments` creates any directory.
"""
function pd_lb_options(args; paper::NamedTuple, quick::NamedTuple)
    n = count(==("--quick"), args)
    n ≤ 1 || throw(ArgumentError("`--quick` is given twice"))
    defaults = n == 1 ? merge(paper, quick) : paper
    rest = filter(!=("--quick"), args)
    if hasproperty(defaults, :knots)
        choose(DRIVER_KNOTS, "--knots", _flag_value_common(rest, "--knots", defaults.knots))
    end
    options = parse_arguments(rest; defaults...)
    return n == 1, options
end

"""
    spline_distribution(nbasis)

The cubic spline distribution on `VELOCITY_DOMAIN` with `nbasis` basis functions. A basis of
order `ORDER` on `ncell` cells has `ncell + ORDER - 1` functions, so the mesh has
`nbasis - ORDER + 2` breakpoints. The manuscript's "41 elements" are 41 basis functions.
"""
function spline_distribution(nbasis::Integer)
    sdist = SplineDistribution(1, 1, nbasis - ORDER + 2, ORDER, VELOCITY_DOMAIN)
    @assert VlasovMethods.nbasis(sdist.basis) == nbasis
    return sdist
end

"""
    knot_distribution(breakpoints)

The `SplineDistribution` of the clamped cubic basis on `breakpoints`.
"""
function knot_distribution(breakpoints)
    basis = BSplineBasis(GeneralMesh(breakpoints), ORDER - 1, Free())
    return SplineDistribution(1, 1, basis, SplineQuadrature(basis), zeros(nbasis(basis)))
end

"""
    tail_widths(h, L, n)

The widths of `n` cells that fill a tail of length `L` from the core outward: `h rᵏ`,
`k = 0, …, n − 1`, with the ratio `r ≥ 1` that makes them sum to `L`, found by bisection. Where
`n` cells of the core width `h` already cover `L`, the `n` cells have the width `L / n`.
"""
function tail_widths(h, L, n)
    n * h ≥ L && return fill(L / n, n)
    total(r) = h * sum(r^k for k in 0:(n - 1))
    lo, hi = 1.0, 2.0
    while total(hi) < L
        hi *= 2
    end
    for _ in 1:200
        mid = (lo + hi) / 2
        total(mid) < L ? (lo = mid) : (hi = mid)
    end
    w = h .* hi .^ (0:(n - 1))
    return w .* (L / sum(w))
end

# The levels of the quantiles of the initial velocities that bound the core of `core_breakpoints`.
const CORE_LEVEL = 0.005

"""
    core_breakpoints(v, nbasis, ntail)

The breakpoints of a cubic basis of `nbasis` functions on `VELOCITY_DOMAIN`, so of
`ncell = nbasis − 3` cells: `ncell − 2 ntail` equal cells on the core `[a, b]` between the
quantiles of `v` at the levels `CORE_LEVEL` and `1 − CORE_LEVEL`, and `ntail` cells on each side
whose widths grow geometrically from the core width to the ends of the domain (`tail_widths`).
Throws an `ArgumentError` where `ncell ≤ 2 ntail`, which leaves no core cell.
"""
function core_breakpoints(v, nbasis, ntail)
    ncore = nbasis - ORDER + 1 - 2 * ntail
    ncore ≥ 1 ||
        throw(ArgumentError("$(nbasis) basis functions leave no core cell beside " *
                            "$(ntail) tail cells on each side"))
    lo, hi = quantile(v, (CORE_LEVEL, 1 - CORE_LEVEL))
    a, b = VELOCITY_DOMAIN
    h = (hi - lo) / ncore
    left = cumsum(reverse(tail_widths(h, lo - a, ntail)))
    right = cumsum(tail_widths(h, b - hi, ntail))
    return [a; a .+ left[1:(end - 1)]; collect(range(lo, hi; length = ncore + 1));
            hi .+ right[1:(end - 1)]; b]
end

"""
    DRIVER_KNOTS

The knot vectors of `--knots`, each a function `(v, nbasis) -> SplineDistribution` of the initial
velocities `v` and the number of cubic basis functions:

  - `"tails8"`, the default of the drivers but `pd_lb_fig1_2.jl`:
    `core_breakpoints(v, nbasis, 8)`, equal cells on the core between the 0.5 % and 99.5 %
    quantiles of `v` and 8 geometrically growing cells on each side out to `±10`. It needs
    `nbasis ≥ 20`, so at least one core cell; a smaller `nbasis` throws the `ArgumentError` of
    `core_breakpoints`;
  - `"uniform"`: `spline_distribution(nbasis)`, the manuscript's uniform knots, which ignore `v`,
    and the default of `pd_lb_fig1_2.jl`.
"""
const DRIVER_KNOTS = Dict(
    "tails8" => (v, nbasis) -> knot_distribution(core_breakpoints(v, nbasis, 8)),
    "uniform" => (v, nbasis) -> spline_distribution(nbasis))

"""
    velocity_distribution(knots, v, nbasis)

The cubic spline distribution of `nbasis` basis functions on `VELOCITY_DOMAIN` on the knot
vector `knots` of `DRIVER_KNOTS`, built from the initial velocities `v`. An unknown `knots`
throws the `ArgumentError` of `choose`.
"""
velocity_distribution(knots, v, nbasis) = choose(DRIVER_KNOTS, "--knots", knots)(v, nbasis)

"""
    initial_distribution(example, npart)

`npart` particles of one position and one velocity dimension, drawn from `example` with the seed
that `example` holds.
"""
function initial_distribution(example, npart::Integer)
    return initialize!(ParticleDistribution(1, 1, npart), example)
end

"""
    with_seed(example, seed)

The example of the same parameters as `example`, with the seed `seed`: the example of a constant
table, drawn at the seed of a run's options.
"""
function with_seed(example::NormalDistribution, seed)
    return NormalDistribution(example.domain; seed)
end
function with_seed(example::ShiftedNormalV, seed)
    return ShiftedNormalV(example.domain, example.shift; seed)
end
function with_seed(example::DoubleMaxwellian, seed)
    return DoubleMaxwellian(; domain = example.domain, shift = example.shift, seed)
end
function with_seed(example::UniformDistribution, seed)
    return UniformDistribution(example.xdomain, example.vdomain; seed)
end
function with_seed(example::SkewedBimodal, seed)
    return SkewedBimodal(example.weights, example.means, example.variances; seed)
end

"""
    diagnostics(z, dist, sdist) -> NamedTuple

The 1D velocity moments (`mass`, `momentum`, `energy`, `temperature`, `kappa3`, `kappa4`) from
`VlasovMethods.velocity_moments` and the discrete collision entropy `S_h = ∫ f_s log|f_s| dv` of
the projection onto `sdist`, at each column of `z`. `dist` gives the weights, which no step
changes; the projection overwrites the coefficients of `sdist`.
"""
function diagnostics(z, dist, sdist)
    w = dist.particles.w[1, :]
    entropy = CollisionEntropy(sdist)
    nt = size(z, 2)
    mass = Vector{Float64}(undef, nt)
    momentum = Vector{Float64}(undef, nt)
    energy = Vector{Float64}(undef, nt)
    temperature = Vector{Float64}(undef, nt)
    kappa3 = Vector{Float64}(undef, nt)
    kappa4 = Vector{Float64}(undef, nt)
    S = Vector{Float64}(undef, nt)
    for k in 1:nt
        v = z[:, k]
        m = velocity_moments(v, w)
        mass[k] = m.mass
        momentum[k] = m.momentum
        energy[k] = m.energy
        temperature[k] = m.temperature
        kappa3[k] = m.kappa3
        kappa4[k] = m.kappa4
        projection(v, dist, sdist)
        S[k] = entropy()
    end
    return (; mass, momentum, energy, temperature, kappa3, kappa4, entropy = S)
end

"""
    frame_slices(n, nframes) -> Vector{Int}

`min(n, nframes)` of the time slices `1:n`, evenly spaced, the first and the last included where
`nframes ≥ 2`, and the first alone where `nframes = 1`. A spacing of at least one slice keeps the
rounded slices distinct. An `ArgumentError` where `nframes < 1`.
"""
function frame_slices(n, nframes)
    nframes ≥ 1 ||
        throw(ArgumentError("an animation needs at least one frame, and `nframes` is $(nframes)"))
    nframes == 1 && return [1]
    return round.(Int, range(1, n; length = min(n, nframes)))
end

"""
    nsteps(final_time, tstep)

The number of steps of a run to `final_time`: `final_time / tstep` rounded up, after rounding the
quotient to eight digits, so that `0.07 / 5e-3`, which is `14.000000000000002` in floating point,
gives 14 steps and `0.05 / 8e-4` gives 63.
"""
nsteps(final_time, tstep) = ceil(Int, round(final_time / tstep; digits = 8))

"""
    integrate!(stopped, method::GeometricIntegrator, final_time, tstep) -> (t, z)

`nsteps(final_time, tstep)` steps of the integrator of `method` from its initial condition, and
the velocities of the particles at each step, written back into the model's particles at the end.
`t` holds the `n + 1` times `k * tstep`, and `z` the velocities, one column per time.

Where a step throws a `DomainError`, the model's own error, `stopped(t, z, time)` is called with
the times and the velocities of the steps reached and the time `k * tstep` of the step `k` that
threw, and the error is rethrown. The first step includes the extrapolation that starts the
solve, so a stop there gives `t = [0]`. Any other error passes through.

The steps are taken here and not by `run!`, because `run!` takes the steps of the solution of
`GeometricIntegrators.integrate`, which can hold one step fewer: 62 at `0.05` and `8e-4`, where
`nsteps` gives 63.
"""
function integrate!(stopped, method::GeometricIntegrator, final_time, tstep)
    problem = method.equation
    n = nsteps(final_time, tstep)
    z = zeros(length(problem.ics.q), n + 1)
    z[:, 1] = problem.ics.q
    reached = 0
    try
        step = GeometricIntegrators.GeometricIntegratorsBase.solutionstep(
            method.integrator, VlasovMethods.GeometricEquations.initialstate(problem))
        for k in 1:n
            GeometricIntegrators.reset!(step, k * tstep)
            GeometricIntegrators.integrate!(step, method.integrator)
            z[:, k + 1] = step.q
            reached = k
        end
    catch e
        times = collect(0:reached) .* tstep
        e isa DomainError && stopped(times, z[:, 1:(reached + 1)], (reached + 1) * tstep)
        rethrow()
    end
    method.model.distribution.particles.v[1, :] .= z[:, end]
    return collect(0:n) .* tstep, z
end

"""
    relax(example, npart, options; record, model = ConservativeLenardBernstein,
        integrator = GeometricIntegrator) -> NamedTuple

One run of a collision operator from `npart` particles of `example`, drawn with the seed that
`example` holds: the cubic spline of `options.nbasis` functions on the knots `options.knots` of
`DRIVER_KNOTS`, built from the initial velocities and fixed for the run, the collision frequency
`options.nu`, and the integrator `integrator(model, (0, options.final_time), options.tstep)`, by
default the model's own, the implicit midpoint rule for `ConservativeLenardBernstein`. Returns
the initial and the final particles, the times `t`, the velocities `z` and the `diagnostics`; the
driver writes the record `record` of a run that completes.

A projection that throws, on `f_s ≤ 0` at a particle or on a particle that left the velocity
domain, stops the run with its error. The record `record` is then written with the attribute
`stopped_at`, the time of the step that threw, and the datasets `t` and `z` of the steps reached,
before the error is rethrown, so that the driver writes no figure and exits non-zero.
"""
function relax(example, npart::Integer, options; record,
        model = ConservativeLenardBernstein, integrator = GeometricIntegrator)
    dist = initial_distribution(example, npart)
    initial = deepcopy(dist)
    sdist = velocity_distribution(options.knots, dist.particles.v[1, :], options.nbasis)
    collisions = model(dist, CollisionEntropy(sdist); ν = options.nu)
    method = integrator(collisions, (0.0, options.final_time), options.tstep)
    t, z = integrate!(method, options.final_time, options.tstep) do t, z, time
        @printf("  the operator stops at t = %g, after %d steps\n", time, length(t) - 1)
        write_record(record, merge(options, (; stopped_at = time)); t, z)
    end
    return (initial, final = dist, t, z, diagnostics = diagnostics(z, dist, sdist))
end

"""
    write_record(name, options; datasets...)

The HDF5 file `name` in `--runs-dir`, with the attributes `commit`, `command` and `script`, one
attribute per entry of `options`, and one dataset per keyword.
"""
function write_record(name, options; datasets...)
    path = runs_path(name)
    h5open(path, "w") do file
        attributes = HDF5.attrs(file)
        attributes["commit"] = COMMIT
        attributes["command"] = COMMAND
        attributes["script"] = SCRIPT
        for (key, value) in pairs(options)
            attributes[String(key)] = value isa Bool ? Int(value) : value
        end
        for (key, value) in pairs(datasets)
            file[String(key)] = value
        end
    end
    @printf("  wrote %s\n", path)
    return path
end

"""
    write_run(name, options, relaxed)

The record of a run of `relax`: its times `t`, its velocities `z` and each of its diagnostics as
a dataset.
"""
function write_run(name, options, relaxed)
    return write_record(name, options; relaxed.t, relaxed.z, relaxed.diagnostics...)
end

"""
    save_figure(name, fig)

`fig` as the file `name` in `--results-dir`.
"""
function save_figure(name, fig)
    path = results_path(name)
    save(path, fig)
    @printf("  wrote %s\n", path)
    return path
end

"""
    save_distribution(name, relaxed, xdomain)

The initial and the final particles of a run of `relax` as the figure of
`plot_distribution` on `xdomain` and `VELOCITY_DOMAIN`, saved as `name`.
"""
function save_distribution(name, relaxed, xdomain)
    return save_figure(name,
        plot_distribution(relaxed.initial, relaxed.final; xdomain,
            vdomain = VELOCITY_DOMAIN))
end

"""
    report_time()

Prints the wall-clock time since this file was included, the package loads included.
"""
report_time() = @printf("%s: wall-clock time %.1f s\n", SCRIPT, time() - STARTED)
