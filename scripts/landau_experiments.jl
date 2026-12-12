# Driver for the three 2D homogeneous Landau collision reference cases under both particle
# Landau methods in `VlasovMethods`:
#   - `pairwise`: `PairwiseLandau` with `discrete_gradient_step!` (default `GonzalezGradient()`)
#   - `spline`:   `Landau` with `VlasovMethods.Picard_iterate_Landau_nls!` (implicit midpoint)
#
#   julia --project=scripts scripts/landau_experiments.jl \
#       [--case all|bimaxwellian|double-maxwellian|bkw] \
#       [--method all|pairwise|spline] \
#       [--gamma 0.0] [--nu 1.0] [--lattice 20] [--ncell 8] \
#       [--extent 0.0] [--domain 0.0] [--tstep 0.0] [--nsteps 0] [--final-time 0.0] \
#       [--maxiters 300] [--abstol 1e-10] [--frames 60] [--fps 12] \
#       [--runs-dir dir] [--results-dir dir] [--quick] [--plot-only] [--no-anim]
#
# Each case uses a deterministic `n × n` lattice on `[-extent, extent]^2` weighted by the exact
# initial density `f₀(v)` and normalised to unit mass, so both methods start from identical
# particles and share the same quadratic spline basis (`order = 3`) on `[-domain, domain]^2`.
#
# A run writes the record `<stem>.hdf5` into `--runs-dir`, with the stem
# `landau_experiment_<case>_<method>_gamma<γ>`, and its figures `<stem>_*.pdf` and the animation
# `<stem>_evolution.gif` into `--results-dir`; the comparison of the two methods of a case takes
# the stem `landau_experiment_<case>_compare_gamma<γ>`, and the table of all runs is
# `landau_summary.md`. The record holds one attribute per option, with `case`, `method`,
# `extent`, `domain` and `tstep` those of the run, and the outcome of the run.
#
# Where a step stops early (`DomainError` or non-convergence), the reached steps and diagnostics
# are saved to HDF5 with `stopped_at` and `stop_reason` attributes, and plots are rendered for
# the reached portion of the trajectory; a run that reaches no step writes no figure. After all
# its files, the script names the runs that stopped and exits 1.

include(joinpath(@__DIR__, "pd_lb_common.jl"))

const LANDAU_ORDER = 3
const CASE_NAMES = ("bimaxwellian", "double-maxwellian", "bkw")
const METHOD_NAMES = ("pairwise", "spline")

const CASE_CHOICES = Dict("all" => "all", (c => c for c in CASE_NAMES)...)
const METHOD_CHOICES = Dict("all" => "all", (m => m for m in METHOD_NAMES)...)

function _flag_value(args, flag::AbstractString, default::AbstractString)
    i = findfirst(==(flag), args)
    return i === nothing || i == length(args) ? default : args[i + 1]
end

"""
    landau_experiment_options(args) -> (quick, plot_only, no_anim, options)

Parse CLI flags for `scripts/landau_experiments.jl`, validating boolean flags, `--case`, and
`--method` before creating output directories.
"""
function landau_experiment_options(args)
    bool_flags = ("--plot-only", "--no-anim")
    for f in bool_flags
        count(==(f), args) ≤ 1 || throw(ArgumentError("`$(f)` is given twice"))
    end
    plot_only = "--plot-only" in args
    no_anim = "--no-anim" in args
    rest = filter(a -> !(a in bool_flags), args)

    choose(CASE_CHOICES, "--case", _flag_value(rest, "--case", "all"))
    choose(METHOD_CHOICES, "--method", _flag_value(rest, "--method", "all"))

    quick, options = pd_lb_options(rest;
        paper = (
            case = "all",
            method = "all",
            gamma = 0.0,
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
            fps = 12
        ),
        quick = (lattice = 16, ncell = 8, nsteps = 20, frames = 10))
    return quick, plot_only, no_anim, options
end

function method_label(method::AbstractString)
    return method == "pairwise" ? "Pairwise Landau" : "Landau (spline)"
end

function case_title(case::AbstractString)
    if case == "bimaxwellian"
        return "Anisotropic Bi-Maxwellian"
    elseif case == "double-maxwellian"
        return "Double Maxwellian 2D"
    elseif case == "bkw"
        return "BKW Distribution"
    end
    return case
end

function case_defaults(case::AbstractString, method::AbstractString, gamma::Real)
    is_maxwell = gamma == 0
    if case == "bimaxwellian"
        if is_maxwell
            dt = method == "pairwise" ? 5e-4 : 1e-3
            return (extent = 2.0, domain = 2.25, tstep = dt, final_time = 1.0)
        else
            return (extent = 2.0, domain = 2.25, tstep = 5e-3, final_time = 5.0)
        end
    elseif case == "double-maxwellian"
        if is_maxwell
            dt = method == "pairwise" ? 2e-4 : 5e-4
            return (extent = 2.7, domain = 3.0, tstep = dt, final_time = 1.0)
        else
            return (extent = 2.7, domain = 3.0, tstep = 5e-3, final_time = 5.0)
        end
    elseif case == "bkw"
        if is_maxwell
            dt = method == "pairwise" ? 5e-4 : 1e-3
            return (extent = 2.9, domain = 3.2, tstep = dt, final_time = 1.0)
        else
            return (extent = 2.9, domain = 3.2, tstep = 1e-2, final_time = 5.0)
        end
    end
    throw(ArgumentError("unknown case `$(case)`"))
end

function initial_density(case::AbstractString, v1::Real, v2::Real)
    if case == "bimaxwellian"
        σ1², σ2² = 0.5, 0.3
        return exp(-v1^2 / (2 * σ1²) - v2^2 / (2 * σ2²)) / (2π * sqrt(σ1² * σ2²))
    elseif case == "double-maxwellian"
        σ² = 0.5
        g1 = exp(-((v1 - 1.0)^2 + v2^2) / (2 * σ²))
        g2 = exp(-((v1 + 1.0)^2 + v2^2) / (2 * σ²))
        return 0.5 * (g1 + g2) / (2π * σ²)
    elseif case == "bkw"
        return bkw_density(v1, v2, 0.0; t0 = 0.2, ν = 1.0)
    end
    throw(ArgumentError("unknown case `$(case)`"))
end

function bkw_density(v1::Real, v2::Real, t::Real; t0::Real = 0.2, ν::Real = 1.0)
    K = VlasovMethods.bkw_parameter(ν * t + t0)
    r2 = v1^2 + v2^2
    return exp(-r2 / (2 * K)) / (2π * K) * ((2 * K - 1) / K + (1 - K) / (2 * K^2) * r2)
end

function equilibrium_maxwellian(v1::Real, v2::Real, u1::Real, u2::Real, T_eq::Real)
    r2 = (v1 - u1)^2 + (v2 - u2)^2
    return exp(-r2 / (2 * T_eq)) / (2π * T_eq)
end

function landau_spline(ncell::Integer, halfwidth::Real)
    return SplineDistribution(
        1, 2, ncell + 1, LANDAU_ORDER, (-Float64(halfwidth), Float64(halfwidth)))
end

function weighted_case_lattice(case::AbstractString, n::Integer, extent::Real)
    dist = ParticleDistribution(1, 2, n^2)
    axis = range(-Float64(extent), Float64(extent); length = n)
    for (k, (v1, v2)) in enumerate(Iterators.product(axis, axis))
        dist.particles.v[1, k] = v1
        dist.particles.v[2, k] = v2
        dist.particles.w[1, k] = initial_density(case, v1, v2)
    end
    dist.particles.w ./= sum(dist.particles.w)
    return dist
end

function gamma_tag(gamma::Real)
    return isinteger(gamma) ? string(Int(gamma)) : replace(string(gamma), "." => "p")
end

function run_stem(case::AbstractString, method::AbstractString, gamma::Real)
    return "landau_experiment_$(case)_$(method)_gamma$(gamma_tag(gamma))"
end

function compare_stem(case::AbstractString, gamma::Real)
    return "landau_experiment_$(case)_compare_gamma$(gamma_tag(gamma))"
end

function eval_spline_grid(sdist::SplineDistribution, grid_v::AbstractVector)
    n = length(grid_v)
    Z = Matrix{Float64}(undef, n, n)
    for (j, v2) in enumerate(grid_v), (i, v1) in enumerate(grid_v)

        Z[i, j] = evaluate(sdist, 0.0, (v1, v2))
    end
    return Z
end

function min_quadrature_value(sdist::SplineDistribution)
    X = quadrature_nodes(sdist.quadrature)
    fmin = Inf
    for y in X[2], x in X[1]

        val = evaluate(sdist, 0.0, (x, y))
        if val < fmin
            fmin = val
        end
    end
    return fmin
end

function make_stepper(method::AbstractString, model, dist::ParticleDistribution,
        tstep::Float64; abstol::Float64, maxiters::Int)
    if method == "pairwise"
        return function (_k::Int)
            res = discrete_gradient_step!(model, tstep; abstol, max_iters = maxiters)
            return Int(res.iterations), Float64(res.residual)
        end
    elseif method == "spline"
        v_prev = copy(dist.particles.v)
        v_prev_2 = copy(v_prev)
        rhs = zeros(size(v_prev)..., 2)
        return function (k::Int)
            res = VlasovMethods.Picard_iterate_Landau_nls!(
                model, tstep, k, k * tstep, v_prev, v_prev_2, rhs;
                abstol, max_iters = maxiters)
            v_prev_2 .= v_prev
            v_prev .= dist.particles.v
            return Int(res.iterations), Float64(res.residual)
        end
    end
    throw(ArgumentError("unknown method `$(method)`"))
end

function run_simulation(case::AbstractString, method::AbstractString, options)
    defs = case_defaults(case, method, options.gamma)
    extent = options.extent > 0 ? options.extent : defs.extent
    domain = options.domain > 0 ? options.domain : defs.domain
    tstep = options.tstep > 0 ? options.tstep : defs.tstep
    nsteps = if options.nsteps > 0
        options.nsteps
    else
        tf = options.final_time > 0 ? options.final_time : defs.final_time
        max(1, round(Int, tf / tstep))
    end

    @printf("\n=== [%s | %s | γ=%g] lattice=%d×%d, ncell=%d, extent=%.2f, domain=%.2f, dt=%.3g, nsteps=%d ===\n",
        case, method, options.gamma, options.lattice, options.lattice, options.ncell,
        extent, domain, tstep, nsteps)

    dist = weighted_case_lattice(case, options.lattice, extent)
    sdist = landau_spline(options.ncell, domain)
    ent = CollisionEntropy(sdist)
    model = method == "pairwise" ?
            PairwiseLandau(dist, ent; γ = options.gamma, ν = options.nu) :
            Landau(dist, ent; γ = options.gamma, ν = options.nu)
    step! = make_stepper(method, model, dist, tstep;
        abstol = options.abstol, maxiters = options.maxiters)

    npart = size(dist.particles.v, 2)
    w = vec(copy(dist.particles.w))

    v_hist = zeros(2, npart, nsteps + 1)
    mass = zeros(nsteps + 1)
    momentum = zeros(2, nsteps + 1)
    energy = zeros(nsteps + 1)
    entropy = zeros(nsteps + 1)
    T11 = zeros(nsteps + 1)
    T22 = zeros(nsteps + 1)
    T12 = zeros(nsteps + 1)
    M4 = zeros(nsteps + 1)
    min_fs = zeros(nsteps + 1)
    iterations = zeros(Int, nsteps)
    residual = zeros(nsteps)

    function record_state!(idx::Int, v::AbstractMatrix)
        v_hist[:, :, idx] .= v
        m = velocity_moments_2d(v, w)
        mass[idx] = m.mass
        momentum[1, idx] = m.P1
        momentum[2, idx] = m.P2
        energy[idx] = m.energy
        T11[idx] = m.T11
        T22[idx] = m.T22
        T12[idx] = m.T12
        M4[idx] = m.M4
        projection(v, dist, sdist)
        entropy[idx] = ent()
        min_fs[idx] = min_quadrature_value(sdist)
        return nothing
    end

    t_start = time()
    record_state!(1, dist.particles.v)
    reached = 0
    stopped_at = NaN
    stop_reason = ""
    v_last = copy(dist.particles.v)

    for k in 1:nsteps
        v_last .= dist.particles.v
        try
            iters, res = step!(k)
            record_state!(k + 1, dist.particles.v)
            iterations[k] = iters
            residual[k] = res
            reached = k
        catch e
            e isa Union{DomainError, ErrorException} || rethrow()
            dist.particles.v .= v_last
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
        lattice = Int(options.lattice),
        ncell = Int(options.ncell),
        extent = Float64(extent),
        domain = Float64(domain),
        tstep = Float64(tstep),
        nsteps_target = Int(nsteps),
        nsteps_reached = Int(reached),
        abstol = Float64(options.abstol),
        maxiters = Int(options.maxiters),
        wall_seconds = Float64(wall_seconds),
        stopped_at = Float64(stopped_at),
        stop_reason = String(stop_reason),
        t = t,
        v = v_hist[:, :, 1:nsave],
        w = w,
        mass = mass[1:nsave],
        momentum = momentum[:, 1:nsave],
        energy = energy[1:nsave],
        entropy = entropy[1:nsave],
        T11 = T11[1:nsave],
        T22 = T22[1:nsave],
        T12 = T12[1:nsave],
        M4 = M4[1:nsave],
        min_fs = min_fs[1:nsave],
        iterations = iterations[1:reached],
        residual = residual[1:reached]
    )

    stem = run_stem(case, method, options.gamma)
    save_landau_hdf5(stem * ".hdf5", data, options)
    print_run_summary(data)
    return data
end

# The record of a run: one attribute per option, with `case`, `method`, `extent`, `domain` and
# `tstep` replaced by the values of the run, and the outcome of the run as further attributes.
function save_landau_hdf5(name::AbstractString, data, options)
    attrs = merge(options,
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
            stopped_at = data.stopped_at,
            stop_reason = data.stop_reason
        ))
    return write_record(name, attrs;
        t = data.t,
        v = data.v,
        w = data.w,
        mass = data.mass,
        momentum = data.momentum,
        energy = data.energy,
        entropy = data.entropy,
        T11 = data.T11,
        T22 = data.T22,
        T12 = data.T12,
        M4 = data.M4,
        min_fs = data.min_fs,
        iterations = data.iterations,
        residual = data.residual)
end

function load_landau_hdf5(path::AbstractString)
    return h5open(path, "r") do f
        a = HDF5.attrs(f)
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
            stopped_at = Float64(a["stopped_at"]),
            stop_reason = String(a["stop_reason"]),
            t = read(f["t"]),
            v = read(f["v"]),
            w = read(f["w"]),
            mass = read(f["mass"]),
            momentum = read(f["momentum"]),
            energy = read(f["energy"]),
            entropy = read(f["entropy"]),
            T11 = read(f["T11"]),
            T22 = read(f["T22"]),
            T12 = read(f["T12"]),
            M4 = read(f["M4"]),
            min_fs = read(f["min_fs"]),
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
    max_dS = length(d.entropy) > 1 ? maximum(diff(d.entropy)) : 0.0
    mean_it = isempty(d.iterations) ? 0.0 : sum(d.iterations) / length(d.iterations)
    max_it = isempty(d.iterations) ? 0 : maximum(d.iterations)
    status = isnan(d.stopped_at) ? "completed" : @sprintf("stopped at t=%.4g", d.stopped_at)
    @printf("  status=%s, reached=%d/%d (t=%.4g), wall=%.2fs, iters(mean/max)=%.1f/%d\n",
        status, d.nsteps_reached, d.nsteps_target, d.t[end], d.wall_seconds, mean_it,
        max_it)
    @printf("  drifts: dM/M0=%.2e, |dP|=%.2e, dE/E0=%.2e | S_h: %.6f -> %.6f (max dS=%.2e) | min(f_s)=%.2e\n",
        dM, dP, dE, d.entropy[1], d.entropy[end], max_dS, minimum(d.min_fs))
    @printf("  T11: %.4f -> %.4f, T22: %.4f -> %.4f, M4: %.4f -> %.4f\n",
        d.T11[1], d.T11[end], d.T22[1], d.T22[end], d.M4[1], d.M4[end])
end

function build_reference_grid(case::AbstractString, gamma::Real, nu::Real,
        grid_v::AbstractVector, t::Real, u1::Real, u2::Real, T_eq::Real)
    ng = length(grid_v)
    Z = Matrix{Float64}(undef, ng, ng)
    if case == "bkw" && gamma == 0
        for (j, v2) in enumerate(grid_v), (i, v1) in enumerate(grid_v)

            Z[i, j] = bkw_density(v1, v2, t; t0 = 0.2, ν = nu)
        end
    else
        for (j, v2) in enumerate(grid_v), (i, v1) in enumerate(grid_v)

            Z[i, j] = equilibrium_maxwellian(v1, v2, u1, u2, T_eq)
        end
    end
    return Z
end

function run_plot_record(d, grid_v, edges)
    return (
        t = d.t,
        mass = d.mass,
        momentum = d.momentum,
        energy = d.energy,
        entropy = d.entropy,
        T11 = d.T11,
        T22 = d.T22,
        M4 = d.M4,
        domain = d.domain,
        edges = edges,
        grid_v = grid_v,
        label = method_label(d.method)
    )
end

function frame_indices(n::Int, nframes::Int)
    n ≤ 1 && return [1]
    k = min(n, max(2, nframes))
    return unique(round.(Int, range(1, n; length = k)))
end

function generate_single_outputs(d, options; no_anim::Bool)
    stem = run_stem(d.case, d.method, d.gamma)
    if length(d.t) < 2
        @printf("  %s: no step reached, no figure written\n", stem)
        return nothing
    end
    grid_v = collect(range(-d.domain, d.domain; length = 65))
    edges = commensurate_bin_edges(d.extent, d.domain, d.lattice)
    dist = ParticleDistribution(1, 2, size(d.v, 2))
    dist.particles.w[1, :] .= d.w
    sdist = landau_spline(d.ncell, d.domain)

    projection(d.v[:, :, 1], dist, sdist)
    f_init = eval_spline_grid(sdist, grid_v)
    projection(d.v[:, :, end], dist, sdist)
    f_final = eval_spline_grid(sdist, grid_v)

    u1 = d.momentum[1, 1] / d.mass[1]
    u2 = d.momentum[2, 1] / d.mass[1]
    T_eq = 0.5 * (d.T11[1] + d.T22[1])
    ref_init = build_reference_grid(d.case, d.gamma, d.nu, grid_v, d.t[1], u1, u2, T_eq)
    ref_final = build_reference_grid(d.case, d.gamma, d.nu, grid_v, d.t[end], u1, u2, T_eq)
    ref_label = (d.case == "bkw" && d.gamma == 0) ? "exact BKW" : "eq. Maxwellian"

    stop_tag = isnan(d.stopped_at) ? "" : @sprintf(" [stopped at t=%.4g]", d.stopped_at)
    hdr = "$(case_title(d.case)) — $(method_label(d.method)) (γ = $(gamma_tag(d.gamma)), $(d.lattice)×$(d.lattice) lattice, $(d.ncell)×$(d.ncell) cells)$(stop_tag)"

    save_figure(stem * "_initial_final.pdf",
        plot_landau_distribution(
            d.v[:, :, 1], d.v[:, :, end], d.w, f_init, f_final, grid_v, edges;
            domain = d.domain,
            title = hdr,
            subtitle_init = @sprintf("Initial (t = %g)", d.t[1]),
            subtitle_final = @sprintf("Final (t = %.4g)", d.t[end]),
            ref_init, ref_final, ref_label))

    rec = run_plot_record(d, grid_v, edges)
    save_figure(stem * "_conservation.pdf",
        plot_landau_conservation(rec;
            title = "Conservation — $(case_title(d.case)), $(method_label(d.method)) (γ = $(gamma_tag(d.gamma)))"))
    save_figure(stem * "_entropy.pdf",
        plot_landau_entropy(rec;
            title = "Entropy — $(case_title(d.case)), $(method_label(d.method)) (γ = $(gamma_tag(d.gamma)))"))
    save_figure(stem * "_moments.pdf",
        plot_landau_moments(rec;
            case = d.case, gamma = d.gamma, nu = d.nu,
            title = "$(case_title(d.case)) — $(method_label(d.method)) (γ = $(gamma_tag(d.gamma)))"))

    if !no_anim
        idxs = frame_indices(length(d.t), options.frames)
        frames = map(idxs) do idx
            projection(d.v[:, :, idx], dist, sdist)
            fs = eval_spline_grid(sdist, grid_v)
            ref = build_reference_grid(
                d.case, d.gamma, d.nu, grid_v, d.t[idx], u1, u2, T_eq)
            (index = idx, t = d.t[idx], v = d.v[:, :, idx], w = d.w, fs = fs, ref = ref)
        end
        gif_path = results_path(stem * "_evolution.gif")
        animate_landau_evolution(gif_path, rec, frames;
            case = d.case, gamma = d.gamma, nu = d.nu,
            title = "$(case_title(d.case)) — $(method_label(d.method)) (γ = $(gamma_tag(d.gamma)))",
            ref_label, framerate = options.fps)
        @printf("  wrote %s\n", gif_path)
    end
    return nothing
end

function generate_comparison_outputs(d_pw, d_sp, options; no_anim::Bool)
    stem = compare_stem(d_pw.case, d_pw.gamma)
    if length(d_pw.t) < 2 || length(d_sp.t) < 2
        @printf("  %s: a run reached no step, no comparison written\n", stem)
        return nothing
    end
    grid_v = collect(range(-d_pw.domain, d_pw.domain; length = 65))
    edges = commensurate_bin_edges(d_pw.extent, d_pw.domain, d_pw.lattice)

    rec_pw = run_plot_record(d_pw, grid_v, edges)
    rec_sp = run_plot_record(d_sp, grid_v, edges)
    g_str = gamma_tag(d_pw.gamma)

    save_figure(stem * "_conservation.pdf",
        plot_landau_conservation((rec_pw, rec_sp);
            title = "Conservation comparison — $(case_title(d_pw.case)) (γ = $(g_str))"))
    save_figure(stem * "_entropy.pdf",
        plot_landau_entropy((rec_pw, rec_sp);
            title = "Entropy comparison — $(case_title(d_pw.case)) (γ = $(g_str))"))
    save_figure(stem * "_moments.pdf",
        plot_landau_moments((rec_pw, rec_sp);
            case = d_pw.case, gamma = d_pw.gamma, nu = d_pw.nu,
            title = "$(case_title(d_pw.case)) comparison (γ = $(g_str))"))

    if !no_anim
        t_common_end = min(d_pw.t[end], d_sp.t[end])
        n_pw = count(≤(t_common_end + 1e-12), d_pw.t)
        n_sp = count(≤(t_common_end + 1e-12), d_sp.t)
        k_frames = min(max(2, options.frames), max(n_pw, n_sp))
        t_samples = collect(range(0.0, t_common_end; length = max(2, k_frames)))

        dist_pw = ParticleDistribution(1, 2, size(d_pw.v, 2))
        dist_pw.particles.w[1, :] .= d_pw.w
        dist_sp = ParticleDistribution(1, 2, size(d_sp.v, 2))
        dist_sp.particles.w[1, :] .= d_sp.w
        sdist = landau_spline(d_pw.ncell, d_pw.domain)

        u1 = d_pw.momentum[1, 1] / d_pw.mass[1]
        u2 = d_pw.momentum[2, 1] / d_pw.mass[1]
        T_eq = 0.5 * (d_pw.T11[1] + d_pw.T22[1])
        ref_label = (d_pw.case == "bkw" && d_pw.gamma == 0) ? "exact BKW" : "eq. Maxwellian"

        frames = map(t_samples) do ts
            i1 = argmin(abs.(d_pw.t .- ts))
            i2 = argmin(abs.(d_sp.t .- ts))
            projection(d_pw.v[:, :, i1], dist_pw, sdist)
            fs1 = eval_spline_grid(sdist, grid_v)
            projection(d_sp.v[:, :, i2], dist_sp, sdist)
            fs2 = eval_spline_grid(sdist, grid_v)
            ref = build_reference_grid(
                d_pw.case, d_pw.gamma, d_pw.nu, grid_v, ts, u1, u2, T_eq)
            (t = ts, idx1 = i1, idx2 = i2, v1 = d_pw.v[:, :, i1], w1 = d_pw.w, fs1 = fs1,
                v2 = d_sp.v[:, :, i2], w2 = d_sp.w, fs2 = fs2, ref = ref)
        end
        gif_path = results_path(stem * "_evolution.gif")
        animate_landau_comparison(gif_path, rec_pw, rec_sp, frames;
            case = d_pw.case, gamma = d_pw.gamma, nu = d_pw.nu,
            title = "$(case_title(d_pw.case)) comparison (γ = $(g_str))",
            ref_label, framerate = options.fps)
        @printf("  wrote %s\n", gif_path)
    end
    return nothing
end

function write_summary_markdown(all_runs)
    isempty(all_runs) && return nothing
    path = results_path("landau_summary.md")
    open(path, "w") do io
        println(io, "# 2D Landau Collision Experiments Summary")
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
            max_dS = length(d.entropy) > 1 ? maximum(diff(d.entropy)) : 0.0
            mean_it = isempty(d.iterations) ? 0.0 : sum(d.iterations) / length(d.iterations)
            max_it = isempty(d.iterations) ? 0 : maximum(d.iterations)
            status = isnan(d.stopped_at) ? "completed" :
                     @sprintf("stopped t=%.4g", d.stopped_at)
            @printf(io,
                "| %g | %s | %s | %d×%d | %d×%d | %.2f / %.2f | %.3g | %d/%d | %.4g | %.2f | %.1f / %d | %.2e | %.2e | %.2e | %.4f → %.4f | %.2e | %.2e | %s |\n",
                d.gamma, d.case, method_label(d.method), d.lattice, d.lattice, d.ncell, d.ncell,
                d.extent, d.domain, d.tstep, d.nsteps_reached, d.nsteps_target, d.t[end],
                d.wall_seconds, mean_it, max_it, dM, dP, dE,
                d.entropy[1], d.entropy[end], max_dS, minimum(d.min_fs), status)
        end
        println(io)
        println(io, "## Moment and Reference Checks")
        println(io)
        println(io, "| γ | case | method | T₁₁ (0 → end) | T₂₂ (0 → end) | M₄ (0 → end) | reference check |")
        println(io, "|--:|:--|:--:|:--:|:--:|:--:|:--|")
        for d in all_runs
            ref_str = if d.case == "bkw" && d.gamma == 0
                ex = [bkw_fourth_moment(τ; t0 = 0.2, ν = d.nu) for τ in d.t]
                rel = maximum(abs.(d.M4 .- ex) ./ ex)
                @sprintf("exact M₄(end)=%.4f, max rel err=%.2e", ex[end], rel)
            elseif d.gamma == 0
                λ = anisotropy_decay_rate(d.t, d.T11, d.T22)
                λ_ex = 8.0 * d.nu
                isnan(λ) ? "insufficient points" :
                @sprintf("fit λ=%.4f (exact %.1f, rel err=%.2e)", λ, λ_ex,
                    abs(λ - λ_ex) / λ_ex)
            else
                "Coulomb (no closed-form rate)"
            end
            @printf(io,
                "| %g | %s | %s | %.4f → %.4f | %.4f → %.4f | %.4f → %.4f | %s |\n",
                d.gamma, d.case, method_label(d.method),
                d.T11[1], d.T11[end], d.T22[1], d.T22[end], d.M4[1], d.M4[end], ref_str)
        end
    end
    @printf("  wrote %s\n", path)
    return path
end

function main(args)
    quick, plot_only, no_anim, options = landau_experiment_options(args)
    cases = options.case == "all" ? collect(CASE_NAMES) : [options.case]
    methods = options.method == "all" ? collect(METHOD_NAMES) : [options.method]

    @printf("%s: %s mode, cases=%s, methods=%s, γ=%g, runs=%s, results=%s\n",
        SCRIPT, quick ? "quick" : (plot_only ? "plot-only" : "full"),
        join(cases, ","), join(methods, ","), options.gamma, RUNS_DIR[], RESULTS_DIR[])

    results = Dict{Tuple{String, String}, Any}()
    ordered_runs = Any[]

    for case in cases
        for method in methods
            stem = run_stem(case, method, options.gamma)
            h5path = runs_path(stem * ".hdf5")
            d = if plot_only
                isfile(h5path) || error("HDF5 record not found for --plot-only: $h5path")
                load_landau_hdf5(h5path)
            else
                run_simulation(case, method, options)
            end
            results[(case, method)] = d
            push!(ordered_runs, d)
            generate_single_outputs(d, options; no_anim)
        end
        if haskey(results, (case, "pairwise")) && haskey(results, (case, "spline"))
            generate_comparison_outputs(
                results[(case, "pairwise")], results[(case, "spline")], options; no_anim)
        end
    end

    write_summary_markdown(ordered_runs)
    report_time()

    stopped = filter(d -> !isnan(d.stopped_at), ordered_runs)
    if !isempty(stopped)
        @printf("%s: %d of %d runs stopped early: %s\n", SCRIPT, length(stopped),
            length(ordered_runs),
            join((run_stem(d.case, d.method, d.gamma) for d in stopped),
                ", "))
        exit(1)
    end
    return ordered_runs
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
