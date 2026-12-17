# Unified 2D homogeneous Landau collision driver covering all three methods of `VlasovMethods`:
#   - `pairwise`:        `PairwiseLandau` with `CollisionIntegrator` (`DiscreteGradientScheme(GonzalezGradient())`)
#   - `particle-spline`: particle-appendix `Landau` with `CollisionIntegrator` (`MidpointScheme()`)
#   - `spline`:          pure B-spline Galerkin `Landau` (`formulation = :sparsified`, `mobility = abs`)
#                        with `CollisionIntegrator` (`DiscreteGradientScheme(AVFGradient(5))`)
#
#   julia --project=scripts scripts/landau.jl \
#       [--method pairwise|particle-spline|spline|all] \
#       [--case bimaxwellian|double-maxwellian|bkw|ring|all] \
#       [--gamma -3] [--nu 1.0] [--rate-check] [--compare] [--plot-only] [--no-anim] [--quick] \
#       [--lattice n] [--ncell m] [--extent E] [--domain L] [--tstep h] [--nsteps k] \
#       [--final-time T] [--maxiters 300] [--abstol 1e-10] [--tolerance 0.02] [--repeats 3] \
#       [--frames 60] [--fps 12] [--runs-dir dir] [--results-dir dir]
#
# All CLI flags and flag combinations are validated before calling `parse_arguments`, so invalid
# flags or incompatible combinations throw `ArgumentError` without creating `--runs-dir` or
# `--results-dir`.
#
# Particle runs (`pairwise`, `particle-spline`) initialise a deterministic weighted `n × n` lattice
# on `[-extent, extent]^2` weighted by `VlasovMethods.density` and normalised to unit mass; pure
# B-spline runs (`spline`) project `VlasovMethods.density` onto `[-domain, domain]^2` via
# `initialize!(sdist, example)`. All runs use quadratic clamped B-splines (`order = 3`).
#
# A completed run writes `<stem>.hdf5` (`stem = landau_<case>_<method>_gamma<γ>`) into `--runs-dir`
# with provenance attributes (`commit`, `command`, `script`, and option attributes) and diagnostic
# figures (`_initial_final.pdf`, `_conservation.pdf`, `_entropy.pdf`, `_moments.pdf`, and
# `_evolution.gif` unless `--no-anim`) into `--results-dir`, plus `landau_summary.md`.
#
# On an early `DomainError` or solver non-convergence (`ErrorException`), the driver writes
# `stopped_at`, `stop_reason`, and the reached steps to `<stem>.hdf5`, writes no figure for the
# stopped run, and exits non-zero.
#
# `--rate-check` (requires `--gamma 0` and `--case bimaxwellian`) checks the instantaneous
# Maxwell-molecule anisotropy decay rate `λ = -(d(T₁₁ - T₂₂)/dt)/(T₁₁ - T₂₂)` and the off-diagonal
# shear decay rate `λ_shear = -(d T₁₂/dt)/T₁₂` on a rotated shifted bi-Maxwellian against the
# closed form `8` (and control `4`) from `scripts/reference_forms.jl`. It runs only the check: it
# writes `<stem>_rate.md` and the record `<stem>_rate.hdf5`, no time integration and no figure,
# and exits non-zero where a check fails.
#
# `--compare` (requires `--gamma 0` and `--case bimaxwellian`) measures the accuracy and the
# wall-clock time of `collisional_vectorfield!` across `pairwise`, `particle-spline`, and
# `spline`, writing `landau_compare.md`, `landau_compare.hdf5`, and `landau_compare_<method>.pdf`.

include(joinpath(@__DIR__, "pd_lb_common.jl"))

module ReferenceForms
include(joinpath(@__DIR__, "reference_forms.jl"))
end

using LinearAlgebra
using SimpleSplines: quadratures

const NAME = "landau"
const LANDAU_ORDER = 3
const VELOCITY_DIMENSION = 2

const CASE_NAMES = ("bimaxwellian", "double-maxwellian", "bkw", "ring")
const METHOD_NAMES = ("pairwise", "particle-spline", "spline")

const CASE_CHOICES = Dict("all" => "all", (c => c for c in CASE_NAMES)...)
const METHOD_CHOICES = Dict("all" => "all", (m => m for m in METHOD_NAMES)...)

const RATE_LATTICE = 60
const RATE_EXTENT = 3.4
const RATE_NCELL = 16
const RATE_DOMAIN = 3.5
const ROTATED_LATTICE = 40
const ROTATED_EXTENT = 2.7
const ROTATED_NCELL = 12
const ROTATED_DOMAIN = 2.85
const COMPARE_DOMAIN = RATE_DOMAIN

"""
    landau_options(args) -> (method_name, case_name, quick, rate_check, compare, plot_only, no_anim, options)

Validate all CLI flags and combinations before calling `parse_arguments`, so invalid invocations
throw `ArgumentError` without creating `--runs-dir` or `--results-dir`.
"""
function landau_options(args)
    bool_flags = ("--rate-check", "--compare", "--plot-only", "--no-anim")
    for f in bool_flags
        count(==(f), args) ≤ 1 || throw(ArgumentError("`$(f)` is given twice"))
    end
    rate_requested = "--rate-check" in args
    compare_requested = "--compare" in args
    plot_only = "--plot-only" in args
    no_anim = "--no-anim" in args
    rest = filter(a -> !(a in bool_flags), args)

    compare_requested && rate_requested &&
        throw(ArgumentError(
            "`--compare` and `--rate-check` cannot be combined"))
    compare_requested && plot_only &&
        throw(ArgumentError(
            "`--compare` and `--plot-only` cannot be combined"))
    rate_requested && plot_only &&
        throw(ArgumentError(
            "`--rate-check` and `--plot-only` cannot be combined"))

    default_method = compare_requested ? "all" : "pairwise"
    default_case = "bimaxwellian"
    method_name = flag_value(rest, "--method", default_method)
    choose(METHOD_CHOICES, "--method", method_name)
    case_name = flag_value(rest, "--case", default_case)
    choose(CASE_CHOICES, "--case", case_name)

    default_gamma_str = compare_requested ? "0" : "-3"
    raw_gamma = flag_value(rest, "--gamma", default_gamma_str)
    gamma_val = tryparse(Float64, raw_gamma)

    if rate_requested
        gamma_val == 0 || throw(ArgumentError(
            "`--rate-check` requires Maxwell molecules (`--gamma 0`), and `--gamma` is `$(raw_gamma)`"))
        case_name == "bimaxwellian" || throw(ArgumentError(
            "`--rate-check` requires `--case bimaxwellian`, and `--case` is `$(case_name)`"))
    end

    if compare_requested
        gamma_val == 0 || throw(ArgumentError(
            "`--compare` requires Maxwell molecules (`--gamma 0`), and `--gamma` is `$(raw_gamma)`"))
        case_name == "bimaxwellian" || throw(ArgumentError(
            "`--compare` requires `--case bimaxwellian`, and `--case` is `$(case_name)`"))
        quick, options = pd_lb_options(rest;
            paper = (
                method = default_method,
                case = default_case,
                gamma = 0.0,
                nu = 1.0,
                lattice = [12, 20, 40, 60],
                ncell = [4, 8, 15, 16],
                repeats = 3
            ),
            quick = (lattice = [12, 20], ncell = [8, 15, 16]))
        return method_name, case_name, quick, rate_requested, compare_requested, plot_only,
        no_anim, options
    end

    paper = (;
        method = default_method,
        case = default_case,
        gamma = -3.0,
        nu = 1.0,
        lattice = 20,
        ncell = 8,
        extent = 0.0,
        domain = 0.0,
        tstep = 0.0,
        nsteps = 0,
        final_time = 0.0,
        maxiters = 300,
        abstol = 1e-10,
        frames = 60,
        fps = 12,
        # An empirical literal: the bound derived from the cell-width and lattice errors
        # (`scripts/collision_tolerances.jl landau`, twice the coarsening estimate) is looser,
        # `7.5e-2` at the largest, against the largest measured relative difference `5.3e-3` of
        # the three methods; each control (the constant `4`) differs by `0.99` or more.
        (rate_requested ? (; tolerance = 0.02) : (;))...)
    quick_defaults = (lattice = 16, ncell = 8, nsteps = 10, frames = 10)
    quick, options = pd_lb_options(rest; paper, quick = quick_defaults)
    return method_name, case_name, quick, rate_requested, compare_requested, plot_only,
    no_anim, options
end

function method_label(method::AbstractString)
    if method == "pairwise"
        return "Pairwise Landau"
    elseif method == "particle-spline"
        return "Landau (particle-spline)"
    elseif method == "spline"
        return "Landau (spline)"
    end
    return method
end

function case_title(case::AbstractString)
    if case == "bimaxwellian"
        return "Anisotropic Bi-Maxwellian"
    elseif case == "double-maxwellian"
        return "Double Maxwellian 2D"
    elseif case == "bkw"
        return "BKW Distribution"
    elseif case == "ring"
        return "Ring Distribution"
    end
    return case
end

function case_example(case::AbstractString)
    if case == "bimaxwellian"
        return AnisotropicBiMaxwellian(0.5, 0.3)
    elseif case == "double-maxwellian"
        return DoubleMaxwellian2D(;
            variances = ((0.5, 0.5), (0.5, 0.5)), means = ((1.0, 0.0), (-1.0, 0.0)))
    elseif case == "bkw"
        return BKWDistribution(0.2)
    elseif case == "ring"
        return RingDistribution(1.5, 0.3)
    end
    throw(ArgumentError("unknown case `$(case)`"))
end

# The default final times of `pairwise` on `bimaxwellian` and of `pairwise` and
# `particle-spline` on `ring` lie below the times at which these runs stop, which do not move
# with the step (K275 of `KNOWN_ISSUES.md`): `pairwise` stops near `t = 0.035` on `bimaxwellian`
# at `γ = 0` and near `t = 0.866` at `γ = −3`, and on `ring` at `γ = −3` `pairwise` stops near
# `t = 0.0032` and `particle-spline` near `t = 0.068`. On `double-maxwellian` at `γ = −3`,
# `pairwise` and `particle-spline` end at `t = 1`, below their stops near `t = 1.362` and
# `t = 1.386` (K276).
function case_defaults(case::AbstractString, method::AbstractString, gamma::Real)
    is_maxwell = gamma == 0
    if case == "bimaxwellian"
        dt = if method == "spline"
            5e-3
        elseif is_maxwell
            method == "pairwise" ? 5e-4 : 1e-4
        else
            1e-3
        end
        final_time = if method == "pairwise"
            is_maxwell ? 0.02 : 0.5
        else
            is_maxwell ? 1.0 : 5.0
        end
        return (extent = 2.0, domain = 2.25, tstep = dt, final_time)
    elseif case == "double-maxwellian"
        dt = if method == "spline"
            5e-3
        elseif is_maxwell
            method == "pairwise" ? 2e-4 : 1e-4
        else
            1e-3
        end
        final_time = is_maxwell || method != "spline" ? 1.0 : 10.0
        return (extent = 2.7, domain = 3.0, tstep = dt, final_time)
    elseif case == "bkw"
        dt = if method == "spline"
            5e-3
        elseif is_maxwell
            method == "pairwise" ? 5e-4 : 1e-3
        else
            1e-2
        end
        return (extent = 2.9, domain = 3.2, tstep = dt,
            final_time = is_maxwell ? 1.0 : 10.0)
    elseif case == "ring"
        dt = if method == "spline"
            5e-4
        elseif is_maxwell
            method == "pairwise" ? 1e-5 : 5e-5
        else
            5e-5
        end
        final_time = if is_maxwell
            0.5
        elseif method == "pairwise"
            0.002
        elseif method == "particle-spline"
            0.04
        else
            1.0
        end
        return (extent = 2.0, domain = 2.4, tstep = dt, final_time)
    end
    throw(ArgumentError("unknown case `$(case)`"))
end

function gamma_tag(gamma::Real)
    return isinteger(gamma) ? string(Int(gamma)) : replace(string(gamma), "." => "p")
end

function run_stem(case::AbstractString, method::AbstractString, gamma::Real)
    return "landau_$(case)_$(method)_gamma$(gamma_tag(gamma))"
end

function compare_stem(case::AbstractString, gamma::Real)
    return "landau_$(case)_compare_gamma$(gamma_tag(gamma))"
end

function landau_spline(ncell::Integer, halfwidth::Real)
    return SplineDistribution(
        1, 2, ncell + 1, LANDAU_ORDER, (-Float64(halfwidth), Float64(halfwidth)))
end

function weighted_lattice(example, n::Integer, extent::Real)
    dist = ParticleDistribution(1, 2, n^2)
    axis = range(-Float64(extent), Float64(extent); length = n)
    for (k, (v1, v2)) in enumerate(Iterators.product(axis, axis))
        dist.particles.v[1, k] = v1
        dist.particles.v[2, k] = v2
        dist.particles.w[1, k] = VlasovMethods.density(example, (v1, v2))
    end
    dist.particles.w ./= sum(dist.particles.w)
    return dist
end

function eval_spline_grid(sdist::SplineDistribution, grid_v::AbstractVector)
    n = length(grid_v)
    Z = Matrix{Float64}(undef, n, n)
    for (j, v2) in enumerate(grid_v), (i, v1) in enumerate(grid_v)

        Z[i, j] = evaluate(sdist, 0.0, (v1, v2))
    end
    return Z
end

function equilibrium_maxwellian(v1::Real, v2::Real, u1::Real, u2::Real, T_eq::Real)
    r2 = (v1 - u1)^2 + (v2 - u2)^2
    return exp(-r2 / (2 * T_eq)) / (2π * T_eq)
end

function build_reference_grid(case::AbstractString, gamma::Real, nu::Real,
        grid_v::AbstractVector, t::Real, u1::Real, u2::Real, T_eq::Real)
    ng = length(grid_v)
    Z = Matrix{Float64}(undef, ng, ng)
    if case == "bkw" && gamma == 0
        for (j, v2) in enumerate(grid_v), (i, v1) in enumerate(grid_v)

            Z[i, j] = bkw_density((v1, v2), t; t0 = 0.2, ν = nu)
        end
    else
        for (j, v2) in enumerate(grid_v), (i, v1) in enumerate(grid_v)

            Z[i, j] = equilibrium_maxwellian(v1, v2, u1, u2, T_eq)
        end
    end
    return Z
end

# ------------------------------------------------------------------------------
# Instantaneous Maxwell-molecule rate checks (diagonal anisotropy + rotated shear T₁₂)
# ------------------------------------------------------------------------------

function closed_gap_rate(T11, T22)
    return ReferenceForms.rate_checks(T11, T22).gap / (T11 - T22)
end

function control_gap_rate(T11, T22)
    return only(ReferenceForms.control_rows(T11, T22)).reference / (T11 - T22)
end

function particle_moment_rates(model, dist::ParticleDistribution)
    v = copy(dist.particles.v)
    v̇ = similar(v)
    w = vec(dist.particles.w)
    VlasovMethods.collisional_vectorfield!(v̇, v, model)
    m = velocity_moments(v, w)
    u1, u2 = m.mean_velocity
    c1 = v[1, :] .- u1
    c2 = v[2, :] .- u2
    dT11 = 2 * sum(w .* c1 .* v̇[1, :]) / m.mass
    dT22 = 2 * sum(w .* c2 .* v̇[2, :]) / m.mass
    dT12 = sum(w .* (c1 .* v̇[2, :] .+ c2 .* v̇[1, :])) / m.mass
    return (; m.mass, m.T11, m.T22, m.T12,
        rate_diag = (dT11 - dT22) / (m.T11 - m.T22),
        rate_shear = abs(m.T12) > 0 ? dT12 / m.T12 : NaN)
end

function spline_moment_rates(model, sdist::SplineDistribution)
    df = similar(sdist.coefficients)
    VlasovMethods.collisional_vectorfield!(df, sdist.coefficients, model)
    m = velocity_moments(sdist)
    sdot = deepcopy(sdist)
    sdot.coefficients .= df
    q1, q2 = quadratures(sdist.quadrature)
    X1, X2 = quadrature_nodes(q1), quadrature_nodes(q2)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    u1, u2 = m.mean_velocity
    dT11 = 0.0
    dT22 = 0.0
    dT12 = 0.0
    for (j, v2) in enumerate(X2), (i, v1) in enumerate(X1)

        wt = W1[i] * W2[j]
        val = evaluate(sdot, 0.0, (v1, v2))
        c1, c2 = v1 - u1, v2 - u2
        dT11 += wt * c1 * c1 * val
        dT22 += wt * c2 * c2 * val
        dT12 += wt * c1 * c2 * val
    end
    dT11 /= m.mass
    dT22 /= m.mass
    dT12 /= m.mass
    return (; m.mass, m.T11, m.T22, m.T12,
        rate_diag = (dT11 - dT22) / (m.T11 - m.T22),
        rate_shear = abs(m.T12) > 0 ? dT12 / m.T12 : NaN)
end

"""
    rate_check(method::AbstractString, tolerance::Real) -> NamedTuple

Instantaneous Maxwell-molecule (`γ = 0, ν = 1`) rate check on:
1. the aligned bi-Maxwellian `AnisotropicBiMaxwellian(0.5, 0.3)` (`λ = -(d(T₁₁ - T₂₂)/dt)/(T₁₁ - T₂₂)`),
2. the rotated shifted bi-Maxwellian `AnisotropicBiMaxwellian(0.5, 0.3; mean = (0.15, -0.1), angle = π/6)`
   (both diagonal anisotropy and off-diagonal shear `λ_shear = -(d T₁₂/dt)/T₁₂`).
"""
function rate_check(method::AbstractString, tolerance::Real)
    ex_aligned = AnisotropicBiMaxwellian(0.5, 0.3)
    ex_rotated = AnisotropicBiMaxwellian(0.5, 0.3; mean = (0.15, -0.1), angle = π / 6)

    aligned = if method == "spline"
        sd = landau_spline(RATE_NCELL, RATE_DOMAIN)
        initialize!(sd, ex_aligned)
        mod = Landau(sd, CollisionEntropy(sd); γ = 0, ν = 1.0, formulation = :sparsified)
        spline_moment_rates(mod, sd)
    else
        dist = weighted_lattice(ex_aligned, RATE_LATTICE, RATE_EXTENT)
        ent = CollisionEntropy(landau_spline(RATE_NCELL, RATE_DOMAIN))
        mod = method == "pairwise" ?
              PairwiseLandau(dist, ent; γ = 0, ν = 1.0) :
              Landau(dist, ent; γ = 0, ν = 1.0)
        particle_moment_rates(mod, dist)
    end

    rotated = if method == "spline"
        sd = landau_spline(ROTATED_NCELL, ROTATED_DOMAIN)
        initialize!(sd, ex_rotated)
        mod = Landau(sd, CollisionEntropy(sd); γ = 0, ν = 1.0, formulation = :sparsified)
        spline_moment_rates(mod, sd)
    else
        dist = weighted_lattice(ex_rotated, ROTATED_LATTICE, ROTATED_EXTENT)
        ent = CollisionEntropy(landau_spline(ROTATED_NCELL, ROTATED_DOMAIN))
        mod = method == "pairwise" ?
              PairwiseLandau(dist, ent; γ = 0, ν = 1.0) :
              Landau(dist, ent; γ = 0, ν = 1.0)
        particle_moment_rates(mod, dist)
    end

    λ = -aligned.rate_diag
    λ_rot_diag = -rotated.rate_diag
    λ_shear = -rotated.rate_shear
    closed = -closed_gap_rate(aligned.T11, aligned.T22)
    control = -control_gap_rate(aligned.T11, aligned.T22)

    difference = abs(λ - closed) / closed
    rot_diag_difference = abs(λ_rot_diag - closed) / closed
    shear_difference = abs(λ_shear - closed) / closed
    control_difference = abs(λ - control) / control
    shear_control_difference = abs(λ_shear - control) / control

    passes = difference ≤ tolerance &&
             rot_diag_difference ≤ tolerance &&
             shear_difference ≤ tolerance &&
             control_difference > tolerance &&
             shear_control_difference > tolerance
    return (; method, λ, λ_rot_diag, λ_shear, closed, control,
        difference, rot_diag_difference, shear_difference,
        control_difference, shear_control_difference, passes,
        T11 = aligned.T11, T22 = aligned.T22, T12_rot = rotated.T12)
end

function write_rate_table(name, rate, tolerance)
    path = results_path(name)
    open(path, "w") do io
        println(io, "# Maxwell-molecule instantaneous rate check (`γ = 0`, `ν = 1`)")
        println(io)
        println(io, "`", COMMAND, "`, commit `", COMMIT, "`, method `", rate.method,
            "`, tolerance ", tolerance, ".")
        println(io)
        println(io,
            "| method | quantity | measured `λ` | closed form | relative difference | control | control relative difference |")
        println(io, "|:--|:--|--:|--:|--:|--:|--:|")
        @printf(io,
            "| %s | aligned `T₁₁ − T₂₂` | %.6f | %.6f | %.3e | %.6f | %.3e |\n",
            rate.method, rate.λ, rate.closed, rate.difference, rate.control,
            rate.control_difference)
        @printf(io,
            "| %s | rotated `T₁₁ − T₂₂` | %.6f | %.6f | %.3e | %.6f | %.3e |\n",
            rate.method, rate.λ_rot_diag, rate.closed, rate.rot_diag_difference,
            rate.control, abs(rate.λ_rot_diag - rate.control) / rate.control)
        @printf(io,
            "| %s | rotated shear `T₁₂` | %.6f | %.6f | %.3e | %.6f | %.3e |\n",
            rate.method, rate.λ_shear, rate.closed, rate.shear_difference,
            rate.control, rate.shear_control_difference)
    end
    @printf("  wrote %s\n", path)
    return path
end

"""
    run_rate_checks(method_name, options)

The rate check of each method of `method_name` at `options.tolerance`, and nothing else: it
prints the rates and the control, writes `<stem>_rate.md` and the record `<stem>_rate.hdf5`
with the rates as attributes, and exits non-zero where a check fails.
"""
function run_rate_checks(method_name::AbstractString, options)
    methods = method_name == "all" ? collect(METHOD_NAMES) : [method_name]
    @printf("%s: rate check, methods %s, tolerance %g\n", SCRIPT, join(methods, ", "),
        options.tolerance)
    failed = String[]
    for method in methods
        stem = run_stem("bimaxwellian", method, 0.0)
        rate = rate_check(method, options.tolerance)
        @printf("  rate check (%s): λ = %.6f (closed %.6f, rel diff %.3e), rotated λ_diag = %.6f (rel diff %.3e), shear λ_T12 = %.6f (rel diff %.3e)\n",
            method, rate.λ, rate.closed, rate.difference,
            rate.λ_rot_diag, rate.rot_diag_difference,
            rate.λ_shear, rate.shear_difference)
        @printf("  control: closed form with constant 4, %.6f, rel diff %.3e (shear %.3e)\n",
            rate.control, rate.control_difference, rate.shear_control_difference)
        write_rate_table(stem * "_rate.md", rate, options.tolerance)
        write_record(stem * "_rate.hdf5",
            merge(options,
                (method = method, rate_check = 1, rate_measured = rate.λ,
                    rate_rot_diag_measured = rate.λ_rot_diag,
                    rate_shear_measured = rate.λ_shear, rate_closed = rate.closed,
                    rate_control = rate.control, rate_passes = Int(rate.passes))))
        rate.passes || push!(failed, method)
    end
    report_time()
    if !isempty(failed)
        @printf("%s: the rate check fails at the tolerance %g: %s\n", SCRIPT,
            options.tolerance, join(failed, ", "))
        exit(1)
    end
    return nothing
end

# ------------------------------------------------------------------------------
# Accuracy and wall-clock time of the vector field (`--compare`)
# ------------------------------------------------------------------------------

rank_condition(npart, nbasis) = VELOCITY_DIMENSION * npart ≥ nbasis - 1

function empty_supports(sdist, v)
    B = sdist.basis
    load = zeros(size(B)...)
    buffers = VlasovMethods._local_buffers(B, Float64)
    for p in axes(v, 2)
        VlasovMethods._deposit!(load, B, view(v, :, p), 1.0, buffers)
    end
    return count(iszero, load)
end

stops_at_rank(e) = e isa DomainError && occursin("numerical rank", e.msg)

function measure_compare_row(method_name::AbstractString, n::Integer, ncell::Integer,
        repeats::Integer)
    ex = AnisotropicBiMaxwellian(0.5, 0.3)
    sdist = landau_spline(ncell, COMPARE_DOMAIN)
    M = length(sdist)

    if method_name == "spline"
        initialize!(sdist, ex)
        model = Landau(sdist, CollisionEntropy(sdist); γ = 0, ν = 1.0,
            formulation = :sparsified)
        res = spline_moment_rates(model, sdist)
        closed = closed_gap_rate(res.T11, res.T22)
        measured = res.rate_diag
        df = similar(sdist.coefficients)
        seconds = minimum(1:repeats) do _
            @elapsed VlasovMethods.collisional_vectorfield!(df, sdist.coefficients, model)
        end
        return (method = String(method_name), npart = 0, nbasis = M, rank = true,
            empty = 0, measured, closed,
            error = abs(measured - closed) / abs(closed), seconds, stopped = -1)
    end

    dist = weighted_lattice(ex, n, RATE_EXTENT)
    supports = empty_supports(sdist, dist.particles.v)
    ent = CollisionEntropy(sdist)
    model = method_name == "pairwise" ?
            PairwiseLandau(dist, ent; γ = 0, ν = 1.0) :
            Landau(dist, ent; γ = 0, ν = 1.0)
    npart = n^2
    row = (method = String(method_name), npart, nbasis = M,
        rank = rank_condition(npart, M), empty = supports)
    m = velocity_moments(dist)
    closed = closed_gap_rate(m.T11, m.T22)
    measured = try
        particle_moment_rates(model, dist).rate_diag
    catch e
        stops_at_rank(e) || rethrow()
        return (; row..., measured = NaN, closed, error = NaN, seconds = NaN,
            stopped = Int(e.val))
    end
    v = copy(dist.particles.v)
    v̇ = similar(v)
    seconds = minimum(1:repeats) do _
        @elapsed VlasovMethods.collisional_vectorfield!(v̇, v, model)
    end
    return (; row..., measured, closed,
        error = abs(measured - closed) / abs(closed), seconds, stopped = -1)
end

const COMPARE_HEADER = "| method | N | M | dN | dN ≥ M − 1 | particles in every support |" *
                       " (d gap/dt)/gap | closed form | relative error | wall-clock time [s] |"

function compare_table_row(row)
    if row.method == "spline"
        return @sprintf("| %s | — | %d | — | — | — | %+.4f | %+.4f | %.3e | %.3e |",
            row.method, row.nbasis, row.measured, row.closed, row.error, row.seconds)
    end
    conditions = @sprintf("| %s | %d | %d | %d | %s | %s |",
        row.method, row.npart, row.nbasis, VELOCITY_DIMENSION * row.npart,
        row.rank ? "holds" : "fails", row.empty == 0 ? "yes" : "no, $(row.empty) empty")
    row.stopped ≥ 0 &&
        return @sprintf("%s stops, rank %d | %+.4f | — | — |", conditions, row.stopped,
            row.closed)
    return @sprintf("%s %+.4f | %+.4f | %.3e | %.3e |", conditions, row.measured,
        row.closed, row.error, row.seconds)
end

const COMPARE_CAPTION = "one marker per row of the table: the relative error of `(d gap/dt)/gap` " *
                        "against the closed form `−8` and the wall-clock time of one evaluation of " *
                        "`collisional_vectorfield!`; rows where evaluation stops are omitted."

function run_compare(method_name::AbstractString, quick::Bool, options)
    methods = method_name == "all" ? collect(METHOD_NAMES) : [method_name]
    @printf("%s: %s comparison sweep, methods %s, lattices %s, cells %s, γ = 0\n",
        SCRIPT, quick ? "quick" : "full", join(methods, ", "),
        join(options.lattice, ", "), join(options.ncell, ", "))

    rows = NamedTuple[]
    for m in methods
        if m == "spline"
            for ncell in options.ncell
                push!(rows, measure_compare_row(m, 0, ncell, options.repeats))
            end
        else
            for n in options.lattice, ncell in options.ncell

                push!(rows, measure_compare_row(m, n, ncell, options.repeats))
            end
        end
    end

    println(COMPARE_HEADER)
    foreach(row -> println(compare_table_row(row)), rows)

    table_path = results_path("landau_compare.md")
    open(table_path, "w") do io
        println(io, "# 2D Landau methods at the Maxwell molecules (`γ = 0`)")
        println(io)
        println(io, "`", COMMAND, "`, commit `", COMMIT, "`, ", quick ? "quick" : "full",
            " sweep: particle lattices `n = ", join(options.lattice, ", "),
            "` on `[−", RATE_EXTENT, ", ", RATE_EXTENT, "]²`, quadratic cells `ncell = ",
            join(options.ncell, ", "), "` per axis on `[−", COMPARE_DOMAIN, ", ",
            COMPARE_DOMAIN, "]²`, `ν = 1`; smallest wall-clock time of ", options.repeats,
            " evaluations of `collisional_vectorfield!` after warm-up.")
        println(io)
        println(io,
            "For `particle-spline`, the rank condition is `dN ≥ M − 1` (`d = 2`) with a particle ",
            "in every basis support; rows below numerical rank `M − 1` report `stops, rank r`. ",
            "Pure B-spline `spline` operates directly on the `M`-dimensional spline coefficients ",
            "without a particle lattice.")
        println(io)
        println(io, COMPARE_HEADER)
        println(io, "|:--|--:|--:|--:|:--|:--|--:|--:|--:|--:|")
        foreach(row -> println(io, compare_table_row(row)), rows)
        println(io)
        for m in methods
            println(io, "`landau_compare_", m, ".pdf`, `", m, "`: ", COMPARE_CAPTION)
        end
    end
    @printf("  wrote %s\n", table_path)

    datasets = Dict{Symbol, Any}()
    for m in methods
        tag = replace(m, "-" => "_")
        mrows = [r for r in rows if r.method == m]
        for field in (:npart, :nbasis, :measured, :closed, :error, :seconds, :empty, :stopped)
            datasets[Symbol(tag, "_", field)] = [getfield(r, field) for r in mrows]
        end
        datasets[Symbol(tag, "_rank")] = [Int(r.rank) for r in mrows]
    end
    write_record("landau_compare.hdf5", options; datasets...)

    for m in methods
        drawn = [r for r in rows if r.method == m && r.stopped < 0]
        if !isempty(drawn)
            save_figure("landau_compare_$(m).pdf",
                plot_cost([r.seconds for r in drawn], [r.error for r in drawn]))
        end
    end
    return rows
end

# ------------------------------------------------------------------------------
# Time integration & diagnostics for single runs
# ------------------------------------------------------------------------------

function run_simulation(case::AbstractString, method::AbstractString, options,
        extra_attrs::NamedTuple)
    defs = case_defaults(case, method, options.gamma)
    extent = options.extent > 0 ? options.extent : defs.extent
    domain = options.domain > 0 ? options.domain : defs.domain
    tstep = options.tstep > 0 ? options.tstep : defs.tstep
    nsteps_target = if options.nsteps > 0
        options.nsteps
    else
        tf = options.final_time > 0 ? options.final_time : defs.final_time
        max(1, nsteps(tf, tstep))
    end

    ex = case_example(case)
    sdist = landau_spline(options.ncell, domain)
    ent = CollisionEntropy(sdist)
    is_pure_spline = method == "spline"

    if is_pure_spline
        @printf("\n=== [%s | %s | γ=%g] ncell=%d, domain=%.2f, dt=%.3g, nsteps=%d ===\n",
            case, method, options.gamma, options.ncell, domain, tstep, nsteps_target)
        initialize!(sdist, ex)
        model = Landau(sdist, ent; γ = options.gamma, ν = options.nu,
            formulation = :sparsified, mobility = abs)
        integrator = CollisionIntegrator(model, tstep;
            abstol = options.abstol, max_iters = options.maxiters)
        state_hist = zeros(size(sdist)..., nsteps_target + 1)
        w = Float64[]
    else
        @printf("\n=== [%s | %s | γ=%g] lattice=%d×%d, ncell=%d, extent=%.2f, domain=%.2f, dt=%.3g, nsteps=%d ===\n",
            case, method, options.gamma, options.lattice, options.lattice, options.ncell,
            extent, domain, tstep, nsteps_target)
        dist = weighted_lattice(ex, options.lattice, extent)
        model = method == "pairwise" ?
                PairwiseLandau(dist, ent; γ = options.gamma, ν = options.nu) :
                Landau(dist, ent; γ = options.gamma, ν = options.nu)
        integrator = CollisionIntegrator(model, tstep;
            abstol = options.abstol, max_iters = options.maxiters)
        npart = size(dist.particles.v, 2)
        state_hist = zeros(2, npart, nsteps_target + 1)
        w = vec(copy(dist.particles.w))
    end

    mass = zeros(nsteps_target + 1)
    momentum = zeros(2, nsteps_target + 1)
    energy = zeros(nsteps_target + 1)
    entropy = zeros(nsteps_target + 1)
    rel_entropy = zeros(nsteps_target + 1)
    T11 = zeros(nsteps_target + 1)
    T22 = zeros(nsteps_target + 1)
    T12 = zeros(nsteps_target + 1)
    M4 = zeros(nsteps_target + 1)
    min_fs = zeros(nsteps_target + 1)
    neg_mass = zeros(nsteps_target + 1)
    iterations = zeros(Int, nsteps_target)
    residual = zeros(nsteps_target)

    function record_state!(idx::Int)
        if is_pure_spline
            state_hist[:, :, idx] .= sdist.coefficients
            m = velocity_moments(sdist)
        else
            v = model.distribution.particles.v
            state_hist[:, :, idx] .= v
            m = velocity_moments(v, w)
            projection(v, model.distribution, sdist)
        end
        mass[idx] = m.mass
        momentum[1, idx] = m.P1
        momentum[2, idx] = m.P2
        energy[idx] = m.energy
        T11[idx] = m.T11
        T22[idx] = m.T22
        T12[idx] = m.T12
        M4[idx] = m.M4
        entropy[idx] = ent()
        rel_entropy[idx] = relative_entropy(sdist)
        pm = positivity_metrics(sdist)
        min_fs[idx] = pm.min_value
        neg_mass[idx] = pm.negative_mass_fraction
        return nothing
    end

    t_start = time()
    record_state!(1)
    reached = 0
    stopped_at = NaN
    stop_reason = ""

    for k in 1:nsteps_target
        try
            res = step!(integrator)
            record_state!(k + 1)
            iterations[k] = Int(res.iterations)
            residual[k] = Float64(res.residual)
            reached = k
        catch e
            e isa Union{DomainError, ErrorException} || rethrow()
            stopped_at = k * tstep
            stop_reason = first(split(sprint(showerror, e), '\n'))
            @printf("  STOPPED at step %d (t = %.6g): %s\n", k, stopped_at, stop_reason)
            break
        end
    end
    wall_seconds = time() - t_start

    nsave = reached + 1
    t = collect(0:reached) .* tstep
    data = (
        case = String(case),
        method = String(method),
        gamma = Float64(options.gamma),
        nu = Float64(options.nu),
        lattice = is_pure_spline ? 0 : Int(options.lattice),
        ncell = Int(options.ncell),
        extent = Float64(extent),
        domain = Float64(domain),
        tstep = Float64(tstep),
        nsteps_target = Int(nsteps_target),
        nsteps_reached = Int(reached),
        abstol = Float64(options.abstol),
        maxiters = Int(options.maxiters),
        wall_seconds = Float64(wall_seconds),
        stopped_at = Float64(stopped_at),
        stop_reason = String(stop_reason),
        is_pure_spline = is_pure_spline,
        t = t,
        state = state_hist[:, :, 1:nsave],
        w = w,
        mass = mass[1:nsave],
        momentum = momentum[:, 1:nsave],
        energy = energy[1:nsave],
        entropy = entropy[1:nsave],
        relative_entropy = rel_entropy[1:nsave],
        T11 = T11[1:nsave],
        T22 = T22[1:nsave],
        T12 = T12[1:nsave],
        M4 = M4[1:nsave],
        min_fs = min_fs[1:nsave],
        negative_mass_fraction = neg_mass[1:nsave],
        iterations = iterations[1:reached],
        residual = residual[1:reached]
    )

    stem = run_stem(case, method, options.gamma)
    save_landau_hdf5(stem * ".hdf5", data, merge(options, extra_attrs))
    print_run_summary(data)
    return data
end

function save_landau_hdf5(name::AbstractString, data, options)
    base_attrs = merge(options,
        (
            case = data.case,
            method = data.method,
            gamma = data.gamma,
            nu = data.nu,
            lattice = data.lattice,
            ncell = data.ncell,
            extent = data.extent,
            domain = data.domain,
            tstep = data.tstep,
            nsteps_target = data.nsteps_target,
            nsteps_reached = data.nsteps_reached,
            abstol = data.abstol,
            maxiters = data.maxiters,
            wall_seconds = data.wall_seconds,
            is_pure_spline = Int(data.is_pure_spline),
            stop_reason = data.stop_reason
        ))
    attrs = isnan(data.stopped_at) ? base_attrs :
            merge(base_attrs, (; stopped_at = data.stopped_at))
    state_key = data.is_pure_spline ? :coefficients : :v
    return write_record(name, attrs;
        t = data.t,
        (; state_key => data.state)...,
        w = data.w,
        mass = data.mass,
        momentum = data.momentum,
        energy = data.energy,
        entropy = data.entropy,
        relative_entropy = data.relative_entropy,
        T11 = data.T11,
        T22 = data.T22,
        T12 = data.T12,
        M4 = data.M4,
        min_fs = data.min_fs,
        negative_mass_fraction = data.negative_mass_fraction,
        iterations = data.iterations,
        residual = data.residual)
end

function load_landau_hdf5(path::AbstractString)
    return h5open(path, "r") do f
        a = HDF5.attrs(f)
        is_pure_spline = haskey(a, "is_pure_spline") ? Bool(a["is_pure_spline"]) :
                         (String(a["method"]) == "spline")
        stopped_at = haskey(a, "stopped_at") ? Float64(a["stopped_at"]) : NaN
        state = is_pure_spline ? read(f["coefficients"]) : read(f["v"])
        (
            case = String(a["case"]),
            method = String(a["method"]),
            gamma = Float64(a["gamma"]),
            nu = Float64(a["nu"]),
            lattice = Int(a["lattice"]),
            ncell = Int(a["ncell"]),
            extent = Float64(a["extent"]),
            domain = Float64(a["domain"]),
            tstep = Float64(a["tstep"]),
            nsteps_target = Int(a["nsteps_target"]),
            nsteps_reached = Int(a["nsteps_reached"]),
            abstol = Float64(a["abstol"]),
            maxiters = Int(a["maxiters"]),
            wall_seconds = Float64(a["wall_seconds"]),
            stopped_at = stopped_at,
            stop_reason = String(get(a, "stop_reason", "")),
            is_pure_spline = is_pure_spline,
            t = read(f["t"]),
            state = state,
            w = read(f["w"]),
            mass = read(f["mass"]),
            momentum = read(f["momentum"]),
            energy = read(f["energy"]),
            entropy = read(f["entropy"]),
            relative_entropy = haskey(f, "relative_entropy") ? read(f["relative_entropy"]) :
                               zeros(length(read(f["t"]))),
            T11 = read(f["T11"]),
            T22 = read(f["T22"]),
            T12 = read(f["T12"]),
            M4 = read(f["M4"]),
            min_fs = read(f["min_fs"]),
            negative_mass_fraction = haskey(f, "negative_mass_fraction") ?
                                     read(f["negative_mass_fraction"]) :
                                     zeros(length(read(f["t"]))),
            iterations = read(f["iterations"]),
            residual = read(f["residual"])
        )
    end
end

function print_run_summary(d)
    dM = maximum(abs.(d.mass .- d.mass[1])) / abs(d.mass[1])
    dP = maximum(hypot.(d.momentum[1, :] .- d.momentum[1, 1],
        d.momentum[2, :] .- d.momentum[2, 1]))
    dE = maximum(abs.(d.energy .- d.energy[1])) / abs(d.energy[1])
    h_res = length(d.entropy) ≥ 2 ? discrete_h_residual(d.entropy) :
            (max_increase = 0.0, monotone = true)
    mean_it = isempty(d.iterations) ? 0.0 : sum(d.iterations) / length(d.iterations)
    max_it = isempty(d.iterations) ? 0 : maximum(d.iterations)
    status = isnan(d.stopped_at) ? "completed" : @sprintf("stopped at t=%.4g", d.stopped_at)
    @printf("  status=%s, reached=%d/%d (t=%.4g), wall=%.2fs, iters(mean/max)=%.1f/%d\n",
        status, d.nsteps_reached, d.nsteps_target, d.t[end], d.wall_seconds, mean_it,
        max_it)
    @printf("  drifts: dM/M0=%.2e, |dP|=%.2e, dE/E0=%.2e | S_h: %.6f -> %.6f (max dS=%.2e) | min(f_s)=%.2e\n",
        dM, dP, dE, d.entropy[1], d.entropy[end], h_res.max_increase, minimum(d.min_fs))
    @printf("  T11: %.4f -> %.4f, T22: %.4f -> %.4f, T12: %.4f -> %.4f, M4: %.4f -> %.4f\n",
        d.T11[1], d.T11[end], d.T22[1], d.T22[end], d.T12[1], d.T12[end],
        d.M4[1], d.M4[end])
end

# ------------------------------------------------------------------------------
# Unified plotting & animations (via VlasovMethodsMakieExt only)
# ------------------------------------------------------------------------------

function run_plot_record(d, grid_v, edges)
    base = (
        t = d.t,
        mass = d.mass,
        momentum = d.momentum,
        energy = d.energy,
        entropy = d.entropy,
        relative_entropy = d.relative_entropy,
        T11 = d.T11,
        T22 = d.T22,
        T12 = d.T12,
        M4 = d.M4,
        domain = d.domain,
        grid_v = grid_v,
        label = method_label(d.method)
    )
    return edges === nothing ? base : merge(base, (; edges))
end

function frame_indices(n::Int, nframes::Int)
    n ≤ 1 && return [1]
    k = min(n, max(2, nframes))
    return unique(round.(Int, range(1, n; length = k)))
end

function spline_field_at(d, idx::Int, sdist::SplineDistribution, grid_v, pdist)
    if d.is_pure_spline
        sdist.coefficients .= d.state[:, :, idx]
    else
        projection(d.state[:, :, idx], pdist, sdist)
    end
    return eval_spline_grid(sdist, grid_v)
end

function generate_single_outputs(d, options; no_anim::Bool)
    stem = run_stem(d.case, d.method, d.gamma)
    if !isnan(d.stopped_at) || length(d.t) < 2
        @printf("  %s: stopped or incomplete run, no figure written\n", stem)
        return nothing
    end
    grid_v = collect(range(-d.domain, d.domain; length = 65))
    edges = d.is_pure_spline ? nothing :
            commensurate_bin_edges(d.extent, d.domain, d.lattice)
    pdist = d.is_pure_spline ? nothing :
    begin
        pd = ParticleDistribution(1, 2, size(d.state, 2))
        pd.particles.w[1, :] .= d.w
        pd
    end
    sdist = landau_spline(d.ncell, d.domain)

    f_init = spline_field_at(d, 1, sdist, grid_v, pdist)
    f_final = spline_field_at(d, length(d.t), sdist, grid_v, pdist)

    u1 = d.momentum[1, 1] / d.mass[1]
    u2 = d.momentum[2, 1] / d.mass[1]
    T_eq = 0.5 * (d.T11[1] + d.T22[1])
    ref_init = build_reference_grid(d.case, d.gamma, d.nu, grid_v, d.t[1], u1, u2, T_eq)
    ref_final = build_reference_grid(d.case, d.gamma, d.nu, grid_v, d.t[end], u1, u2, T_eq)
    ref_label = (d.case == "bkw" && d.gamma == 0) ? "exact BKW" : "eq. Maxwellian"

    mesh_tag = d.is_pure_spline ? "$(d.ncell)×$(d.ncell) cells" :
               "$(d.lattice)×$(d.lattice) lattice, $(d.ncell)×$(d.ncell) cells"
    hdr = "$(case_title(d.case)) — $(method_label(d.method)) (γ = $(gamma_tag(d.gamma)), $(mesh_tag))"

    dist_fig = if d.is_pure_spline
        plot_distribution(f_init, f_final, grid_v;
            domain = d.domain,
            title = hdr,
            subtitle_init = @sprintf("Initial (t = %g)", d.t[1]),
            subtitle_final = @sprintf("Final (t = %.4g)", d.t[end]),
            ref_init, ref_final, ref_label)
    else
        plot_distribution(
            d.state[:, :, 1], d.state[:, :, end], d.w, f_init, f_final, grid_v, edges;
            domain = d.domain,
            title = hdr,
            subtitle_init = @sprintf("Initial (t = %g)", d.t[1]),
            subtitle_final = @sprintf("Final (t = %.4g)", d.t[end]),
            ref_init, ref_final, ref_label)
    end
    save_figure(stem * "_initial_final.pdf", dist_fig)

    rec = run_plot_record(d, grid_v, edges)
    g_str = gamma_tag(d.gamma)
    save_figure(stem * "_conservation.pdf",
        plot_conservation(rec;
            title = "Conservation — $(case_title(d.case)), $(method_label(d.method)) (γ = $(g_str))"))
    save_figure(stem * "_entropy.pdf",
        plot_entropy(rec;
            title = "Entropy — $(case_title(d.case)), $(method_label(d.method)) (γ = $(g_str))"))
    save_figure(stem * "_moments.pdf",
        plot_moments(rec;
            case = d.case, gamma = d.gamma, nu = d.nu,
            title = "$(case_title(d.case)) — $(method_label(d.method)) (γ = $(g_str))"))

    if !no_anim
        idxs = frame_indices(length(d.t), options.frames)
        frames = map(idxs) do idx
            fs = spline_field_at(d, idx, sdist, grid_v, pdist)
            ref = build_reference_grid(
                d.case, d.gamma, d.nu, grid_v, d.t[idx], u1, u2, T_eq)
            if d.is_pure_spline
                (index = idx, t = d.t[idx], v = nothing, w = nothing, fs = fs, ref = ref)
            else
                (index = idx, t = d.t[idx], v = d.state[:, :, idx], w = d.w, fs = fs,
                    ref = ref)
            end
        end
        gif_path = results_path(stem * "_evolution.gif")
        animate_collision_evolution(gif_path, rec, frames;
            case = d.case, gamma = d.gamma, nu = d.nu,
            title = "$(case_title(d.case)) — $(method_label(d.method)) (γ = $(g_str))",
            ref_label, framerate = options.fps)
        @printf("  wrote %s\n", gif_path)
    end
    return nothing
end

function generate_comparison_outputs(runs_for_case, options; no_anim::Bool)
    completed = filter(d -> isnan(d.stopped_at) && length(d.t) ≥ 2, runs_for_case)
    length(completed) ≥ 2 || return nothing

    d0 = first(completed)
    stem = compare_stem(d0.case, d0.gamma)
    g_str = gamma_tag(d0.gamma)
    grid_v = collect(range(-d0.domain, d0.domain; length = 65))

    recs = map(completed) do d
        edges = d.is_pure_spline ? nothing :
                commensurate_bin_edges(d.extent, d.domain, d.lattice)
        run_plot_record(d, grid_v, edges)
    end

    save_figure(stem * "_conservation.pdf",
        plot_conservation(recs;
            title = "Conservation comparison — $(case_title(d0.case)) (γ = $(g_str))"))
    save_figure(stem * "_entropy.pdf",
        plot_entropy(recs;
            title = "Entropy comparison — $(case_title(d0.case)) (γ = $(g_str))"))
    save_figure(stem * "_moments.pdf",
        plot_moments(recs;
            case = d0.case, gamma = d0.gamma, nu = d0.nu,
            title = "$(case_title(d0.case)) comparison (γ = $(g_str))"))

    if !no_anim
        d1, d2 = completed[1], completed[2]
        if d1.domain == d2.domain
            t_common_end = min(d1.t[end], d2.t[end])
            n1 = count(≤(t_common_end + 1e-12), d1.t)
            n2 = count(≤(t_common_end + 1e-12), d2.t)
            k_frames = min(max(2, options.frames), max(n1, n2))
            t_samples = collect(range(0.0, t_common_end; length = max(2, k_frames)))

            pdist1 = d1.is_pure_spline ? nothing :
            begin
                pd = ParticleDistribution(1, 2, size(d1.state, 2))
                pd.particles.w[1, :] .= d1.w
                pd
            end
            pdist2 = d2.is_pure_spline ? nothing :
            begin
                pd = ParticleDistribution(1, 2, size(d2.state, 2))
                pd.particles.w[1, :] .= d2.w
                pd
            end
            sdist1 = landau_spline(d1.ncell, d1.domain)
            sdist2 = landau_spline(d2.ncell, d2.domain)

            u1 = d1.momentum[1, 1] / d1.mass[1]
            u2 = d1.momentum[2, 1] / d1.mass[1]
            T_eq = 0.5 * (d1.T11[1] + d1.T22[1])
            ref_label = (d1.case == "bkw" && d1.gamma == 0) ? "exact BKW" : "eq. Maxwellian"

            frames = map(t_samples) do ts
                i1 = argmin(abs.(d1.t .- ts))
                i2 = argmin(abs.(d2.t .- ts))
                fs1 = spline_field_at(d1, i1, sdist1, grid_v, pdist1)
                fs2 = spline_field_at(d2, i2, sdist2, grid_v, pdist2)
                ref = build_reference_grid(
                    d1.case, d1.gamma, d1.nu, grid_v, ts, u1, u2, T_eq)
                (
                    t = ts, idx1 = i1, idx2 = i2,
                    v1 = d1.is_pure_spline ? nothing : d1.state[:, :, i1],
                    w1 = d1.is_pure_spline ? nothing : d1.w,
                    fs1 = fs1,
                    v2 = d2.is_pure_spline ? nothing : d2.state[:, :, i2],
                    w2 = d2.is_pure_spline ? nothing : d2.w,
                    fs2 = fs2,
                    ref = ref
                )
            end
            gif_path = results_path(stem * "_evolution.gif")
            animate_collision_comparison(gif_path, recs[1], recs[2], frames;
                case = d1.case, gamma = d1.gamma, nu = d1.nu,
                title = "$(case_title(d1.case)) comparison (γ = $(g_str))",
                ref_label, framerate = options.fps)
            @printf("  wrote %s\n", gif_path)
        end
    end
    return nothing
end

function write_summary_markdown(all_runs)
    isempty(all_runs) && return nothing
    path = results_path("landau_summary.md")
    open(path, "w") do io
        println(io, "# 2D Landau Collision Runs Summary")
        println(io)
        println(io, "Commit: `", COMMIT, "`  ")
        println(io, "Command: `", COMMAND, "`")
        println(io)
        println(io,
            "| γ | case | method | lattice | cells | extent / domain | dt | steps | t_end | wall [s] | iters (mean/max) | max |ΔM|/M₀ | max ‖ΔP‖₂ | max |ΔE|/E₀ | S_h (0 → end) | max ΔS_h | min f_s | status |")
        println(io, "|--:|:--|:--|--:|--:|:--|--:|--:|--:|--:|:--|--:|--:|--:|:--|--:|--:|:--|")
        for d in all_runs
            dM = maximum(abs.(d.mass .- d.mass[1])) / abs(d.mass[1])
            dP = maximum(hypot.(d.momentum[1, :] .- d.momentum[1, 1],
                d.momentum[2, :] .- d.momentum[2, 1]))
            dE = maximum(abs.(d.energy .- d.energy[1])) / abs(d.energy[1])
            max_dS = length(d.entropy) > 1 ? discrete_h_residual(d.entropy).max_increase :
                     0.0
            mean_it = isempty(d.iterations) ? 0.0 : sum(d.iterations) / length(d.iterations)
            max_it = isempty(d.iterations) ? 0 : maximum(d.iterations)
            status = isnan(d.stopped_at) ? "completed" :
                     @sprintf("stopped t=%.4g", d.stopped_at)
            lat_str = d.is_pure_spline ? "—" : "$(d.lattice)×$(d.lattice)"
            @printf(io,
                "| %g | %s | %s | %s | %d×%d | %.2f / %.2f | %.3g | %d/%d | %.4g | %.2f | %.1f / %d | %.2e | %.2e | %.2e | %.4f → %.4f | %.2e | %.2e | %s |\n",
                d.gamma, d.case, method_label(d.method), lat_str, d.ncell, d.ncell,
                d.extent, d.domain, d.tstep, d.nsteps_reached, d.nsteps_target, d.t[end],
                d.wall_seconds, mean_it, max_it, dM, dP, dE,
                d.entropy[1], d.entropy[end], max_dS, minimum(d.min_fs), status)
        end
        println(io)
        println(io, "## Moment and Reference Checks")
        println(io)
        println(io,
            "| γ | case | method | T₁₁ (0 → end) | T₂₂ (0 → end) | T₁₂ (0 → end) | M₄ (0 → end) | reference check |")
        println(io, "|--:|:--|:--:|:--:|:--:|:--:|:--:|:--|")
        for d in all_runs
            ref_str = if d.case == "bkw" && d.gamma == 0
                ex = [bkw_fourth_moment(τ; t0 = 0.2, ν = d.nu) for τ in d.t]
                rel = maximum(abs.(d.M4 .- ex) ./ ex)
                @sprintf("exact M₄(end)=%.4f, max rel err=%.2e", ex[end], rel)
            elseif d.case == "ring"
                T_eq = 0.5 * (d.T11[1] + d.T22[1])
                @sprintf("Maxwellian M₄=%.4f", 8 * T_eq^2)
            elseif d.gamma == 0
                λ = anisotropy_decay_rate(d.t, d.T11, d.T22)
                λ_ex = 8.0 * d.nu * d.mass[1]
                isnan(λ) ? "insufficient points" :
                @sprintf("fit λ=%.4f (exact %.2f, rel err=%.2e)", λ, λ_ex,
                    abs(λ - λ_ex) / λ_ex)
            else
                "Coulomb (no closed-form rate)"
            end
            @printf(io,
                "| %g | %s | %s | %.4f → %.4f | %.4f → %.4f | %.4f → %.4f | %.4f → %.4f | %s |\n",
                d.gamma, d.case, method_label(d.method),
                d.T11[1], d.T11[end], d.T22[1], d.T22[end],
                d.T12[1], d.T12[end], d.M4[1], d.M4[end], ref_str)
        end
    end
    @printf("  wrote %s\n", path)
    return path
end

function main(args)
    method_name, case_name, quick, rate_requested, compare_requested,
    plot_only, no_anim,
    options = landau_options(args)

    if compare_requested
        run_compare(method_name, quick, options)
        report_time()
        return nothing
    end
    if rate_requested
        run_rate_checks(method_name, options)
        return nothing
    end

    cases = case_name == "all" ? collect(CASE_NAMES) : [case_name]
    methods = method_name == "all" ? collect(METHOD_NAMES) : [method_name]

    @printf("%s: %s mode, cases=%s, methods=%s, γ=%g, runs=%s, results=%s\n",
        SCRIPT, quick ? "quick" : (plot_only ? "plot-only" : "full"),
        join(cases, ","), join(methods, ","), options.gamma, RUNS_DIR[], RESULTS_DIR[])

    ordered_runs = Any[]

    for case in cases
        case_runs = Any[]
        for method in methods
            stem = run_stem(case, method, options.gamma)
            h5path = runs_path(stem * ".hdf5")
            extra_attrs = (; rate_check = 0)

            d = if plot_only
                isfile(h5path) || throw(ArgumentError(
                    "HDF5 record not found for --plot-only: $(h5path)"))
                load_landau_hdf5(h5path)
            else
                run_simulation(case, method, options, extra_attrs)
            end
            push!(case_runs, d)
            push!(ordered_runs, d)
            generate_single_outputs(d, options; no_anim)
        end
        if length(case_runs) ≥ 2
            generate_comparison_outputs(case_runs, options; no_anim)
        end
    end

    write_summary_markdown(ordered_runs)
    report_time()

    stopped = filter(d -> !isnan(d.stopped_at), ordered_runs)
    if !isempty(stopped)
        @printf("%s: %d of %d runs stopped early: %s\n", SCRIPT, length(stopped),
            length(ordered_runs),
            join((run_stem(d.case, d.method, d.gamma) for d in stopped), ", "))
        exit(1)
    end
    return ordered_runs
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
