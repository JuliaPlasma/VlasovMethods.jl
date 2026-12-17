# The Lenard–Bernstein driver: one relaxation of a 1D particle cloud or pure B-spline distribution
# under the Lenard–Bernstein collision operators of the package, with unified diagnostics,
# analytical checks, figures, and animations.
#
#   julia --project=scripts scripts/lenard_bernstein.jl [--quick] \
#       [--discretisation particle|spline] \
#       [--case normal|shifted-normal|double-maxwellian|uniform|skewed-bimodal] \
#       [--method lb|clb|rclb|dougherty|jeyakumar] [--npart n] [--nbasis 41] [--tstep h] \
#       [--final-time t] [--nu 1.0] [--seed s] [--frames 101] [--maxiters 1000] \
#       [--tolerance tol] [--runs-dir dir] [--results-dir dir]
#
# `--discretisation` selects `particle` (the default) or `spline` (pure B-spline Galerkin
# `MetriplecticLenardBernstein`). `--case` selects the initial condition and its defaults:
# `normal` (`NormalDistribution`, seed 2), `shifted-normal` (`ShiftedNormalV`, seed 1),
# `double-maxwellian` (`DoubleMaxwellian`, seed 1), `uniform` (`UniformDistribution`, particle
# only, seed 1), and `skewed-bimodal` (`SkewedBimodal`, seed 1, with closed-form Mehler-kernel L²
# error and κ₃, κ₄ cumulant decay checks). `--method` selects `lb` (`LenardBernstein`), `clb`
# (`ConservativeLenardBernstein`, particle default), `rclb` (`RescaledConservativeLenardBernstein`),
# `dougherty` (`MetriplecticLenardBernstein` with `DoughertyBracket`, spline default), or
# `jeyakumar` (`MetriplecticLenardBernstein` with `JeyakumarBracket`).
#
# Particle `lb`, `clb`, and `rclb` step with `GeometricIntegrator` through `integrate!` of
# `pd_lb_common.jl`. Particle `dougherty` and `jeyakumar` step with `CollisionIntegrator` using
# `MidpointScheme()` to the absolute residual `SOLVER_SCALE · eps · ‖v⁰‖₂` with at most `--maxiters`
# evaluations. Pure B-spline `dougherty` and `jeyakumar` step with `CollisionIntegrator` using its
# default `DiscreteGradientScheme(AVFGradient(5))` to `SPLINE_ABSTOL`.
#
# All CLI flags and combinations are validated before calling `parse_arguments`, so invalid flags
# or incompatible combinations throw `ArgumentError` without creating `--runs-dir` or
# `--results-dir`.
#
# A run writes `<stem>.hdf5` into `--runs-dir` (`stem = lenard_bernstein_<case>_<method>` for
# `particle`, `lenard_bernstein_<case>_<method>_spline` for `spline`) with provenance attributes
# (`commit`, `command`, `script`, and option attributes) and diagnostic figures into `--results-dir`.
# On an early `DomainError` or solver non-convergence (`ErrorException`), the record is written with
# `stopped_at` and the reached steps, no figure is written, and the script exits non-zero.

include(joinpath(@__DIR__, "pd_lb_common.jl"))

import GeometricSolvers
using LinearAlgebra

const NAME = "lenard_bernstein"

const DISCRETISATIONS = Dict("particle" => "particle", "spline" => "spline")

const CASES = Dict(
    "normal" =>
        (example = NormalDistribution(), xdomain = NormalDistribution().domain,
            spline_vdomain = (-5.0, 5.0),
            paper = (npart = 1000, nbasis = 41, tstep = 1e-2, final_time = 2.0, nu = 1.0,
                seed = 2),
            quick = (final_time = 0.1, seed = 3),
            spline_paper = (nbasis = 33, tstep = 2e-2, final_time = 2.0, nu = 1.0),
            spline_quick = (final_time = 0.1,)),
    "shifted-normal" =>
        (example = ShiftedNormalV((-5.0, 5.0), 2.0), xdomain = (-5.0, 5.0),
            spline_vdomain = (-3.0, 7.0),
            paper = (npart = 1000, nbasis = 41, tstep = 8e-4, final_time = 5.0, nu = 1.0,
                seed = 1),
            quick = (npart = 200, final_time = 0.05, seed = 2),
            spline_paper = (nbasis = 33, tstep = 2e-2, final_time = 5.0, nu = 1.0),
            spline_quick = (final_time = 0.1,)),
    "double-maxwellian" =>
        (example = DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 2.0),
            xdomain = (-5.0, 5.0),
            spline_vdomain = (-6.5, 6.5),
            paper = (npart = 1000, nbasis = 41, tstep = 8e-4, final_time = 10.0, nu = 1.0,
                seed = 1),
            quick = (final_time = 0.05,),
            spline_paper = (nbasis = 39, tstep = 2e-2, final_time = 10.0, nu = 1.0),
            spline_quick = (final_time = 0.1,)),
    "uniform" =>
        (example = UniformDistribution((0.0, 1.0), (-2.0, 2.0)), xdomain = (0.0, 1.0),
            spline_vdomain = (-5.0, 5.0),
            paper = (npart = 200, nbasis = 41, tstep = 1e-4,
                final_time = 5.0, nu = 1.0, seed = 1),
            quick = (tstep = 1e-3, final_time = 0.05),
            spline_paper = NamedTuple(),
            spline_quick = NamedTuple()),
    "skewed-bimodal" =>
        (example = SkewedBimodal(; seed = 1), xdomain = (-5.0, 5.0),
            spline_vdomain = (-5.5, 6.5),
            paper = (npart = 1000, nbasis = 41, tstep = 2e-3, final_time = 2.0, nu = 1.0,
                seed = 1),
            quick = (npart = 200, tstep = 1e-3, final_time = 0.05),
            spline_paper = (nbasis = 39, tstep = 2e-2, final_time = 2.0, nu = 1.0),
            spline_quick = (final_time = 0.2,)))

# The model of each integrator method, and the bracket of each metriplectic one.
const METHODS = Dict("lb" => LenardBernstein, "clb" => ConservativeLenardBernstein,
    "rclb" => RescaledConservativeLenardBernstein,
    "dougherty" => DoughertyBracket(), "jeyakumar" => JeyakumarBracket())

const DEFAULT_DISCRETISATION = "particle"
const DEFAULT_CASE = "normal"
const DEFAULT_PARTICLE_METHOD = "clb"
const DEFAULT_SPLINE_METHOD = "dougherty"

# The format of every figure; the animation is a GIF.
const FIGURE_FORMAT = "pdf"

# The case of the frozen-coefficient rate check, and the temperature `T₀` at which it freezes the
# coefficients: away from the density `n₀ = 1` of the unit weights, so that the two closed forms
# differ by two.
const RATE_CASE = "shifted-normal"
const RATE_TEMPERATURE = 2.0
const RATE_FINAL_TIME = 1.0
const RATE_TOLERANCE = 0.05

# The tolerances of the pure B-spline skewed-bimodal Mehler check: twice the Richardson estimate
# of the time, cell-width and domain-truncation errors (`scripts/collision_tolerances.jl`), the
# largest over both brackets at the transient horizon `MEHLER_CHECK_TIME = 0.4` and at `0.2`
# (`--quick`), rounded up. The derived `L²` bounds are `1.24e-4` and `7.4e-5` at `t = 0.4` and
# `2.13e-4` and `1.09e-4` at `t = 0.2` (Dougherty, Jeyakumar), against the errors `4.4e-5`,
# `2.6e-5`, `9.3e-5` and `3.7e-5`; the derived rate bounds are `1.48e-2`, `2.0e-3`, `3.9e-3` and
# `1.0e-3`, against the largest relative differences `5.7e-3`, `4.1e-4`, `7.1e-4` and `2.3e-4`.
# Each control lies outside its bound: the density of the other bracket's `ν_eff` (`L²` error
# `4.0e-2` or more) and the closed forms `2ν_eff` and `5ν_eff` (relative differences `0.20` or
# more).
const MEHLER_CHECK_TIME = 0.4
const MEHLER_RATE_TOLERANCE = 1.5e-2
const MEHLER_L2_TOLERANCE = 2.2e-4

# The multiple of `eps · ‖v⁰‖₂` that the residual of each particle midpoint solve must reach.
const SOLVER_SCALE = 8
const SPLINE_ABSTOL = 1e-10

# The fixed-point solve of a step of the rate check: the residual relative to `vⁿ` at
# which it stops, and the most iterations of each member of the fallback.
const RATE_SOLVER_TOLERANCE = 1e-12
const RATE_SOLVER_ITERATIONS = 1000

metriplectic(method) = method isa VlasovMethods.LenardBernsteinBracket

"""
    lb_options(args) -> (discretisation, case_name, method_name, quick, options)

Validate all enum flags and incompatible flag combinations before calling `parse_arguments`, so
invalid arguments throw an `ArgumentError` without creating `--runs-dir` or `--results-dir`.
"""
function lb_options(args)
    disc_name = flag_value(args, "--discretisation", DEFAULT_DISCRETISATION)
    choose(DISCRETISATIONS, "--discretisation", disc_name)

    case_name = flag_value(args, "--case", DEFAULT_CASE)
    case = choose(CASES, "--case", case_name)

    default_method = disc_name == "spline" ? DEFAULT_SPLINE_METHOD : DEFAULT_PARTICLE_METHOD
    method_name = flag_value(args, "--method", default_method)
    method = choose(METHODS, "--method", method_name)

    if disc_name == "spline"
        metriplectic(method) || throw(ArgumentError(
            "`--discretisation spline` supports only `--method dougherty` or " *
            "`jeyakumar`, and `--method` is `$(method_name)`"))
        case_name == "uniform" && throw(ArgumentError(
            "`--discretisation spline` does not support `--case uniform`"))
    end

    rated = disc_name == "particle" && case_name == RATE_CASE && metriplectic(method)
    mehler_checked = disc_name == "spline" && case_name == "skewed-bimodal"

    base_paper = disc_name == "spline" ? case.spline_paper : case.paper
    base_quick = disc_name == "spline" ? case.spline_quick : case.quick

    paper = (;
        discretisation = DEFAULT_DISCRETISATION,
        case = DEFAULT_CASE,
        method = default_method,
        frames = 101,
        base_paper...,
        (metriplectic(method) ? (; maxiters = disc_name == "spline" ? 200 : 1000) : (;))...,
        (rated ? (; tolerance = RATE_TOLERANCE) : (;))...,
        (mehler_checked ? (; tolerance = MEHLER_RATE_TOLERANCE) : (;))...)
    quick, options = pd_lb_options(args; paper, quick = base_quick)
    return disc_name, case_name, method_name, quick, options
end

function method_label(method_name::AbstractString, disc_name::AbstractString)
    disc_tag = disc_name == "spline" ? " (spline)" : ""
    if method_name == "lb"
        return "Lenard–Bernstein"
    elseif method_name == "clb"
        return "Conservative LB"
    elseif method_name == "rclb"
        return "Rescaled Conservative LB"
    elseif method_name == "dougherty"
        return "Dougherty" * disc_tag
    elseif method_name == "jeyakumar"
        return "Jeyakumar" * disc_tag
    end
    return method_name
end

"""
    effective_nu(method_name, nu, mass, temperature)

Effective relaxation rate parameter `ν_eff` entering the exact Mehler-kernel solution and
cumulant decay `κ_m(t) = κ_m(0) exp(-m ν_eff t)` for 1D Lenard–Bernstein operators:
`ν` for `dougherty` and `rclb`, and `ν n / T` for `jeyakumar` and `clb`.
"""
function effective_nu(method_name::AbstractString, nu::Real, mass::Real, temperature::Real)
    if method_name in ("jeyakumar", "clb")
        return Float64(nu) * Float64(mass) / Float64(temperature)
    end
    return Float64(nu)
end

"""
    integrate_model(model, case, options; record) -> NamedTuple

The run of the particle collision operator `model`, a type of `METHODS`, from `options.npart`
particles of `case.example`, drawn with the seed `options.seed`, on the cubic spline of
`options.nbasis` functions, stepped by its `GeometricIntegrator` through `integrate!`.
"""
function integrate_model(model, case, options; record)
    dist = initial_distribution(with_seed(case.example, options.seed), options.npart)
    initial = deepcopy(dist)
    sdist = spline_distribution(options.nbasis)
    collisions = model(dist, CollisionEntropy(sdist); ν = options.nu)
    method = GeometricIntegrator(collisions, (0.0, options.final_time), options.tstep)
    t, z = integrate!(method, options.final_time, options.tstep) do t, z, time
        @printf("  the operator stops at t = %g, after %d steps\n", time, length(t) - 1)
        write_record(record, merge(options, (; stopped_at = time)); t, z)
    end
    problem = method.equation
    return (initial, final = dist, t, z, sdist, diagnostics = diagnostics(z, dist, sdist),
        rhs! = (v̇, t, v) -> problem.equation.v(v̇, t, v, problem.parameters))
end

"""
    march(case, bracket, options; record, data = (;)) -> NamedTuple

The particle run of `MetriplecticLenardBernstein` with `bracket` from `options.npart` particles
of `case.example`, stepped by `CollisionIntegrator` with `MidpointScheme()` for
`nsteps(options.final_time, options.tstep)` steps.
"""
function march(case, bracket, options; record, data = (;))
    example = hasproperty(options, :seed) ? with_seed(case.example, options.seed) :
              case.example
    dist = initial_distribution(example, options.npart)
    initial = deepcopy(dist)
    sdist = spline_distribution(options.nbasis)
    model = MetriplecticLenardBernstein(dist, CollisionEntropy(sdist); ν = options.nu, bracket)

    n = nsteps(options.final_time, options.tstep)
    z = zeros(options.npart, n + 1)
    z[:, 1] = dist.particles.v[1, :]
    abstol = SOLVER_SCALE * eps() * norm(z[:, 1])
    max_iters = get(options, :maxiters, 1000)
    integrator = CollisionIntegrator(model, options.tstep;
        scheme = MidpointScheme(), abstol, reltol = 0.0, max_iters)

    reached = 0
    try
        for k in 1:n
            step!(integrator)
            z[:, k + 1] = dist.particles.v[1, :]
            reached = k
        end
    catch e
        e isa Union{DomainError, ErrorException} || rethrow()
        stopped_at = (reached + 1) * options.tstep
        @printf("  the operator stops at t = %g, after %d steps\n", stopped_at, reached)
        write_record(record, merge(options, (; stopped_at));
            t = collect(0:reached) .* options.tstep, z = z[:, 1:(reached + 1)], data...)
        rethrow()
    end
    return (initial, final = dist, t = collect(0:n) .* options.tstep, z, model, sdist,
        diagnostics = diagnostics(z, dist, sdist),
        rhs! = (v̇, t, v) -> VlasovMethods.collisional_vectorfield!(v̇, v, model))
end

"""
    diagnostics_spline(z, sdist) -> NamedTuple

Compute 1D moments (`mass`, `momentum`, `energy`, `temperature`, `kappa3`, `kappa4`),
discrete entropy `S_h`, relative entropy `H(f_s | M)`, and positivity metrics across all
columns of the spline coefficient history `z`.
"""
function diagnostics_spline(z::AbstractMatrix, sdist::SplineDistribution)
    work = deepcopy(sdist)
    ent = CollisionEntropy(work)
    nt = size(z, 2)
    mass = Vector{Float64}(undef, nt)
    momentum = Vector{Float64}(undef, nt)
    energy = Vector{Float64}(undef, nt)
    temperature = Vector{Float64}(undef, nt)
    kappa3 = Vector{Float64}(undef, nt)
    kappa4 = Vector{Float64}(undef, nt)
    S = Vector{Float64}(undef, nt)
    rel_ent = Vector{Float64}(undef, nt)
    min_fs = Vector{Float64}(undef, nt)
    neg_mass = Vector{Float64}(undef, nt)
    for k in 1:nt
        work.coefficients .= z[:, k]
        m = velocity_moments(work)
        mass[k] = m.mass
        momentum[k] = m.momentum
        energy[k] = m.energy
        temperature[k] = m.temperature
        kappa3[k] = m.kappa3
        kappa4[k] = m.kappa4
        S[k] = ent()
        rel_ent[k] = relative_entropy(work)
        pm = positivity_metrics(work)
        min_fs[k] = pm.min_value
        neg_mass[k] = pm.negative_mass_fraction
    end
    return (; mass, momentum, energy, temperature, kappa3, kappa4, entropy = S,
        relative_entropy = rel_ent, min_fs, negative_mass_fraction = neg_mass)
end

"""
    march_spline(case, bracket, options; record) -> NamedTuple

Pure B-spline Galerkin run of `MetriplecticLenardBernstein` with `bracket`, initialised by
`initialize!(sdist, case.example)` and stepped by `CollisionIntegrator` (default
`DiscreteGradientScheme(AVFGradient(5))`).
"""
function march_spline(case, bracket, options; record)
    vdomain = case.spline_vdomain
    sdist = SplineDistribution(1, 1, options.nbasis - ORDER + 2, ORDER, vdomain)
    @assert VlasovMethods.nbasis(sdist.basis) == options.nbasis
    initialize!(sdist, case.example)
    initial = deepcopy(sdist)
    model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
        ν = options.nu, bracket)
    max_iters = get(options, :maxiters, 200)
    integrator = CollisionIntegrator(model, options.tstep;
        abstol = SPLINE_ABSTOL, max_iters)

    n = nsteps(options.final_time, options.tstep)
    z = zeros(options.nbasis, n + 1)
    z[:, 1] = sdist.coefficients
    reached = 0
    try
        for k in 1:n
            step!(integrator)
            z[:, k + 1] = sdist.coefficients
            reached = k
        end
    catch e
        e isa Union{DomainError, ErrorException} || rethrow()
        stopped_at = (reached + 1) * options.tstep
        @printf("  the operator stops at t = %g, after %d steps\n", stopped_at, reached)
        write_record(record, merge(options, (; stopped_at));
            t = collect(0:reached) .* options.tstep, z = z[:, 1:(reached + 1)])
        rethrow()
    end
    return (initial, final = sdist, t = collect(0:n) .* options.tstep, z, model, sdist,
        vdomain, diagnostics = diagnostics_spline(z, sdist),
        rhs! = (ċ, t, c) -> VlasovMethods.collisional_vectorfield!(ċ, c, model))
end

"""
    mehler_check(example::SkewedBimodal, run, method_name, disc_name, options) -> NamedTuple

Verify the spline density at the last step at or before `min(last(run.t), MEHLER_CHECK_TIME)`
against `mehler_density` (`density_errors`) and fit the exponential decay rates of `κ₃` and `κ₄`
(`decay_rate`) over the steps up to that time against `3 ν_eff` and `4 ν_eff`.
"""
function mehler_check(example::SkewedBimodal, run, method_name::AbstractString,
        disc_name::AbstractString, options)
    d = run.diagnostics
    ν_eff = effective_nu(method_name, options.nu, first(d.mass), first(d.temperature))
    t_target = min(last(run.t), MEHLER_CHECK_TIME)
    k = min(length(run.t), max(2, searchsortedlast(run.t, t_target + 1e-12)))
    t_check = run.t[k]
    check_sdist = deepcopy(run.sdist)
    if disc_name == "particle"
        projection(@view(run.z[:, k]), run.final, check_sdist)
    else
        check_sdist.coefficients .= @view(run.z[:, k])
    end
    err = density_errors(check_sdist, v -> mehler_density(example, v, t_check; ν = ν_eff))
    # The control: the density of the other bracket's `ν_eff`, which the check must reject.
    ν_ctrl = effective_nu(
        method_name == "dougherty" ? "jeyakumar" : "dougherty", options.nu,
        first(d.mass), first(d.temperature))
    ctrl_l2 = density_errors(check_sdist,
        v -> mehler_density(example, v, t_check; ν = ν_ctrl)).L2
    t_win = @view run.t[1:k]
    r3 = decay_rate(t_win, @view d.kappa3[1:k])
    r4 = decay_rate(t_win, @view d.kappa4[1:k])
    closed3 = 3.0 * ν_eff
    closed4 = 4.0 * ν_eff
    diff3 = abs(r3 - closed3) / closed3
    diff4 = abs(r4 - closed4) / closed4
    ctrl3 = 2.0 * ν_eff
    ctrl4 = 5.0 * ν_eff
    ctrl_diff3 = abs(r3 - ctrl3) / ctrl3
    ctrl_diff4 = abs(r4 - ctrl4) / ctrl4
    tol = get(options, :tolerance, MEHLER_RATE_TOLERANCE)
    passes = err.L2 < MEHLER_L2_TOLERANCE && ctrl_l2 ≥ MEHLER_L2_TOLERANCE &&
             diff3 ≤ tol && diff4 ≤ tol &&
             ctrl_diff3 > tol && ctrl_diff4 > tol
    return (;
        ν_eff, t_check, L1 = err.L1, L2 = err.L2, Linf = err.Linf, control_L2 = ctrl_l2,
        kappa3_rate = r3, kappa3_closed = closed3, kappa3_diff = diff3,
        kappa4_rate = r4, kappa4_closed = closed4, kappa4_diff = diff4, passes)
end

"""
    save_particle_diagnostics(stem, extension, run; rhs!, xdomain, vdomain, nframes,
        case_name, method_name, nu)

Save the unified figures and animation for a 1D particle Lenard–Bernstein run into `--results-dir`.
"""
function save_particle_diagnostics(stem, extension, run; rhs!, xdomain, vdomain, nframes,
        case_name, method_name, nu)
    (; t, z, initial, final, sdist, diagnostics) = run
    function save_result(name, write)
        path = results_path(stem * name)
        write(path)
        @printf("  wrote %s\n", path)
        return path
    end
    save_fig(name, fig) = save_result("_$(name).$(extension)", path -> save(path, fig))
    slices = frame_slices(length(t), nframes)

    save_fig("initial_final_distribution",
        plot_distribution(initial, final; xdomain, vdomain))

    function frame_at(slice)
        v = z[:, slice]
        v̇ = zero(v)
        rhs!(v̇, t[slice], v)
        f = deepcopy(projection(v, final, sdist))
        title = @sprintf("t = %.2f", t[slice])
        return (v = v, v̇ = v̇, f = f, df = derivative(f), title = title)
    end
    frames = map(frame_at, slices)
    first_frame, last_frame = frame_at(1), frame_at(length(t))
    save_fig("projections_initial_final",
        plot_velocity_projections([first_frame, last_frame]; vdomain))
    for (name, frame) in (("projections_initial", first_frame),
        ("projections_final", last_frame))
        save_fig(name, plot_velocity_projections([frame]; vdomain))
    end
    save_result("_projections.gif",
        path -> animate_velocity_projections(path, frames; vdomain))

    d = diagnostics
    relative_drift(Q) = maximum(q -> abs(q - first(Q)), Q) / abs(first(Q))
    @printf("  largest relative drift: momentum %.3e, energy %.3e\n",
        relative_drift(d.momentum), relative_drift(d.energy))
    @printf("  entropy S_h: %.6e at t = %g, %.6e at t = %g\n",
        first(d.entropy), first(t), last(d.entropy), last(t))
    save_fig("conservation", plot_conservation(t, (d.mass, d.momentum, d.energy)))
    save_fig("entropy", plot_entropy(t, d.entropy))
    save_fig("entropy_log", plot_conservation(t, (d.entropy,); labels = ("entropy",)))

    ν_eff = effective_nu(method_name, nu, first(d.mass), first(d.temperature))
    lbl = method_label(method_name, "particle")
    rec = (t = t, temperature = d.temperature, kappa3 = d.kappa3, kappa4 = d.kappa4,
        label = lbl)
    save_fig("moments", plot_moments(rec; case = case_name, nu = ν_eff,
        title = "$(case_name) — $(lbl)"))
    return nothing
end

"""
    save_spline_diagnostics(stem, extension, run; case_name, method_name, example, nu, nframes)

Save the unified figures and animation for a 1D pure B-spline Lenard–Bernstein run into
`--results-dir`.
"""
function save_spline_diagnostics(stem, extension, run; case_name, method_name, example,
        nu, nframes)
    (; t, z, initial, final, sdist, vdomain, diagnostics) = run
    function save_result(name, write)
        path = results_path(stem * name)
        write(path)
        @printf("  wrote %s\n", path)
        return path
    end
    save_fig(name, fig) = save_result("_$(name).$(extension)", path -> save(path, fig))

    d = diagnostics
    lbl = method_label(method_name, "spline")
    ν_eff = effective_nu(method_name, nu, first(d.mass), first(d.temperature))
    ref_init = example isa SkewedBimodal ?
               (v -> mehler_density(example, v, first(t); ν = ν_eff)) : nothing
    ref_final = example isa SkewedBimodal ?
                (v -> mehler_density(example, v, last(t); ν = ν_eff)) : nothing
    ref_label = example isa SkewedBimodal ? "exact Mehler" : "reference"

    save_fig("initial_final_distribution",
        plot_distribution(initial, final; vdomain, ref_init, ref_final, ref_label,
            title = "$(case_name) — $(lbl)"))

    slices = frame_slices(length(t), nframes)
    work = deepcopy(sdist)
    rhs_work = deepcopy(sdist)
    ċ = similar(sdist.coefficients)
    function spline_proj_frame_at(slice)
        c = z[:, slice]
        work.coefficients .= c
        run.rhs!(ċ, t[slice], c)
        rhs_work.coefficients .= ċ
        f = deepcopy(work.spline)
        rhs_f = deepcopy(rhs_work.spline)
        title = @sprintf("t = %.2f", t[slice])
        return (v = nothing, rhs = rhs_f, f = f, df = derivative(f), title = title)
    end
    proj_frames = map(spline_proj_frame_at, slices)
    first_proj, last_proj = spline_proj_frame_at(1), spline_proj_frame_at(length(t))
    save_fig("projections_initial_final",
        plot_velocity_projections([first_proj, last_proj]; vdomain))
    for (name, frame) in (("projections_initial", first_proj),
        ("projections_final", last_proj))
        save_fig(name, plot_velocity_projections([frame]; vdomain))
    end
    save_result("_projections.gif",
        path -> animate_velocity_projections(path, proj_frames; vdomain))

    rec = (
        t = t,
        mass = d.mass,
        momentum = d.momentum,
        energy = d.energy,
        entropy = d.entropy,
        relative_entropy = d.relative_entropy,
        temperature = d.temperature,
        kappa3 = d.kappa3,
        kappa4 = d.kappa4,
        grid_v = collect(range(vdomain[1], vdomain[2]; length = 201)),
        vdomain = vdomain,
        domain = max(abs(vdomain[1]), abs(vdomain[2])),
        label = lbl
    )

    h_res = discrete_h_residual(d.entropy)
    @printf("  drifts: mass %.3e, momentum %.3e, energy %.3e\n",
        maximum(abs.(d.mass .- first(d.mass))) / abs(first(d.mass)),
        maximum(abs.(d.momentum .- first(d.momentum))),
        maximum(abs.(d.energy .- first(d.energy))) / abs(first(d.energy)))
    @printf("  entropy S_h: %.6e at t = %g, %.6e at t = %g (max ΔS_h = %.2e)\n",
        first(d.entropy), first(t), last(d.entropy), last(t), h_res.max_increase)

    save_fig("conservation", plot_conservation(rec; title = "Conservation — $(case_name), $(lbl)"))
    save_fig("entropy", plot_entropy(rec; title = "Entropy — $(case_name), $(lbl)"))
    save_fig("moments", plot_moments(rec; case = case_name, nu = ν_eff,
        title = "$(case_name) — $(lbl)"))

    frames = map(slices) do idx
        work.coefficients .= z[:, idx]
        fs = [evaluate(work, 0.0, v) for v in rec.grid_v]
        ref = example isa SkewedBimodal ?
              [mehler_density(example, v, t[idx]; ν = ν_eff) for v in rec.grid_v] : nothing
        (index = idx, t = t[idx], fs = fs, ref = ref)
    end
    save_result("_evolution.gif",
        path -> animate_collision_evolution(path, rec, frames;
            case = case_name, nu = ν_eff, title = "$(case_name) — $(lbl)", ref_label))
    return nothing
end

"""
    frozen_rhs!(v̇, v, model, n₀, u₀, θ₀)

The equation of motion of the bracket of `model` at the velocities `v`, with the density, the
mean and the temperature of the bracket held at `n₀`, `u₀` and `θ₀` in place of the moments of
`v`, written into `v̇`.
"""
function frozen_rhs!(v̇, v, model, n₀, u₀, θ₀)
    cache = model.cache[Float64]
    pdist = model.distribution
    VlasovMethods._projection!(cache.rhs, cache.values, v, pdist, cache.sdist)
    VlasovMethods.compute_J!(cache.J, cache.sdist, cache)
    VlasovMethods.compute_dS!(cache.dS, cache.values, cache.J, v, cache.sdist, pdist)
    VlasovMethods.bracket_rhs!(v̇, v, pdist.particles.w, n₀, u₀, zero(u₀), θ₀, cache.dS,
        sum(cache.dS), dot(v .- u₀, cache.dS), model.bracket)
    return v̇ .*= model.ν
end

"""
    temperature(v, w)

The temperature `Σ w (v − u)² / Σ w` of the velocities `v` with the weights `w`, `u` their mean.
"""
temperature(v, w) = velocity_moments(v, w).temperature

"""
    relax_frozen(initial, bracket, options) -> NamedTuple

The rate check's run: the particles of `initial` scaled about their mean to the temperature
`T₀ / 2`, with `T₀ = RATE_TEMPERATURE`, and marched by the implicit midpoint rule on
`frozen_rhs!` of `bracket` with the density and the mean of `initial` and the temperature `T₀`,
to `min(options.final_time, RATE_FINAL_TIME)` at the step `options.tstep`.
"""
function relax_frozen(initial, bracket, options)
    GS = GeometricSolvers
    dist = deepcopy(initial)
    w = dist.particles.w[1, :]
    v₀ = dist.particles.v[1, :]
    m₀ = velocity_moments(v₀, w)
    n₀ = m₀.mass
    u₀ = m₀.mean_velocity
    T₀ = RATE_TEMPERATURE
    model = MetriplecticLenardBernstein(dist,
        CollisionEntropy(spline_distribution(options.nbasis)); ν = options.nu, bracket)

    n = nsteps(min(options.final_time, RATE_FINAL_TIME), options.tstep)
    h = options.tstep
    v = u₀ .+ (v₀ .- u₀) .* sqrt(T₀ / (2 * m₀.temperature))
    T = [temperature(v, w)]
    v_mid = similar(v)
    v̇ = similar(v)

    function frozen_residual!(y, x, p)
        p.v_mid .= (x .+ p.v) ./ 2
        frozen_rhs!(p.v̇, p.v_mid, p.model, p.n₀, p.u₀, p.T₀)
        y .= x .- (p.v .+ p.h .* p.v̇)
        return y
    end

    method = VlasovMethods._MLB_DEFAULT_METHOD
    prob = GS.NonlinearProblem(frozen_residual!, VlasovMethods._midpoint_no_jacobian!)
    rate_options(v) = GS.Options(Float64;
        f_abstol = RATE_SOLVER_TOLERANCE * norm(v),
        f_reltol = 0.0,
        x_abstol = 0.0,
        x_reltol = 0.0,
        max_iterations = RATE_SOLVER_ITERATIONS,
        max_stalls = 10,
        rate_test = false,
        roundoff = false)
    solver = GS.init(prob, copy(v), method, nothing; options = rate_options(v))

    stalled = 0
    residual = 0.0
    x = similar(v)
    for _ in 1:n
        copyto!(x, v)
        p = (model = model, v = v, v_mid = v_mid, v̇ = v̇, h = h, n₀ = n₀, u₀ = u₀, T₀ = T₀)
        xsol, status = VlasovMethods._run_solve!(solver, x, p, rate_options(v))
        if status.code !== GS.SUCCESS
            stalled += 1
            residual = max(residual, status.fnorm)
        end
        p.v_mid .= (xsol .+ v) ./ 2
        frozen_rhs!(p.v̇, p.v_mid, model, n₀, u₀, T₀)
        v .+= h .* p.v̇
        push!(T, temperature(v, w))
    end
    return (t = collect(0:n) .* h, T, n₀, T₀, stalled, residual)
end

"""
    fit_rate(t, T, T₀)

The rate `λ` of `T₀ − T(t) ∝ exp(−λ t)`, a temperature that relaxes to `T₀` from below: minus
the least-squares slope of `ln(T₀ − T(t))` against `t`. Throws an `ArgumentError` where a sample
of `T` reaches or crosses `T₀`.
"""
function fit_rate(t, T, T₀)
    all(<(T₀), T) || throw(ArgumentError(
        "the temperature of the rate check reaches or crosses T₀ = $(T₀): " *
        "its largest sample is $(maximum(T))"))
    y = log.(T₀ .- T)
    t̄ = sum(t) / length(t)
    ȳ = sum(y) / length(y)
    return -sum((t .- t̄) .* (y .- ȳ)) / sum((t .- t̄) .^ 2)
end

"""
    closed_rate(bracket, ν, n₀, T₀)

The closed form of the rate of the temperature under the frozen coefficients: `2ν` for
`DoughertyBracket`, and `2ν n₀ / T₀` for `JeyakumarBracket`.
"""
closed_rate(::DoughertyBracket, ν, n₀, T₀) = 2ν
closed_rate(::JeyakumarBracket, ν, n₀, T₀) = 2ν * n₀ / T₀

other_bracket(::DoughertyBracket) = JeyakumarBracket()
other_bracket(::JeyakumarBracket) = DoughertyBracket()

"""
    rate_check(initial, bracket, options) -> NamedTuple

The rate check of `bracket` from the particles `initial`: the run of `relax_frozen`, the fitted
rate, the closed form of `bracket`, the control, the closed form of the other bracket, the
relative difference of the fit to each, and whether the check passes at `options.tolerance`.
"""
function rate_check(initial, bracket, options)
    run = relax_frozen(initial, bracket, options)
    fitted = fit_rate(run.t, run.T, run.T₀)
    closed = closed_rate(bracket, options.nu, run.n₀, run.T₀)
    control = closed_rate(other_bracket(bracket), options.nu, run.n₀, run.T₀)
    difference = abs(fitted - closed) / closed
    control_difference = abs(fitted - control) / control
    passes = difference ≤ options.tolerance && control_difference > options.tolerance
    return (; run..., fitted, closed, control, difference, control_difference, passes)
end

function write_rate_table(name, method_name, rate, options)
    path = results_path(name)
    open(path, "w") do io
        println(io, "# The rate check of the temperature under frozen coefficients")
        println(io)
        println(
            io, "`", COMMAND, "`, commit `", COMMIT, "`, `T₀ = ", rate.T₀, "`, tolerance ",
            options.tolerance, ". ", rate.stalled, " of ", length(rate.t) - 1,
            " steps do not return `SUCCESS`, the largest residual ", rate.residual, ".")
        println(io)
        println(io, "| bracket | fitted λ | closed form | relative difference | control |",
            " control's relative difference |")
        println(io, "|:--|--:|--:|--:|--:|--:|")
        @printf(io,
            "| %s | %.6f | %.6f | %.3e | %.6f | %.3e |\n", method_name, rate.fitted,
            rate.closed, rate.difference, rate.control, rate.control_difference)
    end
    @printf("  wrote %s\n", path)
    return path
end

function main(args)
    disc_name, case_name, method_name, quick, options = lb_options(args)
    case = CASES[case_name]
    method = METHODS[method_name]
    rated = disc_name == "particle" && case_name == RATE_CASE && metriplectic(method)

    stem = disc_name == "spline" ? "$(NAME)_$(case_name)_$(method_name)_spline" :
           "$(NAME)_$(case_name)_$(method_name)"
    record = stem * ".hdf5"

    if disc_name == "spline"
        @printf("%s: %s spline run, case %s, method %s, M = %d, h = %g, t = %g\n",
            NAME, quick ? "quick" : "paper", case_name, method_name,
            options.nbasis, options.tstep, options.final_time)

        relaxed = march_spline(case, method, options; record)
        attributes = options
        mehler = nothing
        if case_name == "skewed-bimodal"
            mehler = mehler_check(case.example, relaxed, method_name, disc_name, options)
            @printf("  mehler check at t = %g: L2 error %.3e, κ₃ rate %.6f (closed %.6f, rel diff %.3e), κ₄ rate %.6f (closed %.6f, rel diff %.3e)\n",
                mehler.t_check, mehler.L2, mehler.kappa3_rate, mehler.kappa3_closed, mehler.kappa3_diff,
                mehler.kappa4_rate, mehler.kappa4_closed, mehler.kappa4_diff)
            @printf("  control: the other bracket's Mehler density, L2 error %.3e\n",
                mehler.control_L2)
            attributes = merge(attributes,
                (
                    mehler_check_time = mehler.t_check,
                    mehler_l1_error = mehler.L1,
                    mehler_l2_error = mehler.L2,
                    mehler_linf_error = mehler.Linf,
                    mehler_control_l2_error = mehler.control_L2,
                    kappa3_rate = mehler.kappa3_rate,
                    kappa3_closed = mehler.kappa3_closed,
                    kappa4_rate = mehler.kappa4_rate,
                    kappa4_closed = mehler.kappa4_closed))
        end

        write_record(record, attributes; relaxed.t, relaxed.z, relaxed.diagnostics...)
        save_spline_diagnostics(stem, FIGURE_FORMAT, relaxed;
            case_name, method_name, example = case.example, nu = options.nu,
            nframes = options.frames)
        report_time()

        if mehler !== nothing && !mehler.passes
            @printf("%s: the skewed-bimodal Mehler/cumulant check fails at tolerance %g\n",
                NAME, options.tolerance)
            exit(1)
        end
        return nothing
    end

    @printf("%s: %s run, case %s, method %s, %d particles, M = %d, h = %g, t = %g, seed %d\n",
        NAME, quick ? "quick" : "paper", case_name, method_name, options.npart,
        options.nbasis, options.tstep, options.final_time, options.seed)

    rate = nothing
    attributes = options
    if rated
        initial = initial_distribution(with_seed(case.example, options.seed), options.npart)
        rate = rate_check(initial, method, options)
        @printf("  rate check: fitted λ = %.6f, closed form %.6f, relative difference %.3e\n",
            rate.fitted, rate.closed, rate.difference)
        @printf("  control: the other form's rate %.6f, relative difference %.3e\n",
            rate.control, rate.control_difference)
        @printf("  %d of %d steps of the rate check do not return SUCCESS, %s %.3e\n",
            rate.stalled, length(rate.t) - 1, "the largest residual", rate.residual)
        write_rate_table(stem * "_rate.md", method_name, rate, options)
        attributes = merge(options,
            (rate_fitted = rate.fitted, rate_closed = rate.closed,
                rate_control = rate.control,
                rate_stalled = rate.stalled, rate_residual = rate.residual))
    end

    rate_data = rate === nothing ? (;) :
                (rate_t = rate.t, rate_temperature = rate.T)
    relaxed = metriplectic(method) ?
              march(case, method, attributes; record, data = rate_data) :
              integrate_model(method, case, attributes; record)

    if case_name == "skewed-bimodal" && method_name != "lb"
        mehler = mehler_check(case.example, relaxed, method_name, disc_name, options)
        @printf("  mehler check at t = %g: L2 error %.3e, κ₃ rate %.6f (closed %.6f, rel diff %.3e), κ₄ rate %.6f (closed %.6f, rel diff %.3e)\n",
            mehler.t_check, mehler.L2, mehler.kappa3_rate, mehler.kappa3_closed, mehler.kappa3_diff,
            mehler.kappa4_rate, mehler.kappa4_closed, mehler.kappa4_diff)
        @printf("  control: the other bracket's Mehler density, L2 error %.3e\n",
            mehler.control_L2)
        attributes = merge(attributes,
            (
                mehler_check_time = mehler.t_check,
                mehler_l1_error = mehler.L1,
                mehler_l2_error = mehler.L2,
                mehler_linf_error = mehler.Linf,
                mehler_control_l2_error = mehler.control_L2,
                kappa3_rate = mehler.kappa3_rate,
                kappa3_closed = mehler.kappa3_closed,
                kappa4_rate = mehler.kappa4_rate,
                kappa4_closed = mehler.kappa4_closed))
    end

    write_record(
        record, attributes; relaxed.t, relaxed.z, relaxed.diagnostics..., rate_data...)
    save_particle_diagnostics(stem, FIGURE_FORMAT, relaxed; relaxed.rhs!,
        xdomain = case.xdomain, vdomain = VELOCITY_DOMAIN, nframes = options.frames,
        case_name, method_name, nu = options.nu)

    report_time()

    if rate !== nothing && !rate.passes
        @printf("%s: the rate check fails at the tolerance %g\n", NAME, options.tolerance)
        exit(1)
    end
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
