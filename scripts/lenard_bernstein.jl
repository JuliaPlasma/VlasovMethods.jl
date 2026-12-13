# The Lenard–Bernstein driver: one relaxation of a particle cloud under one of the five
# Lenard–Bernstein methods of the package, on the cubic spline basis of the collision manuscripts,
# with the diagnostics of the run as figures and an animation. Its three MP-LB cases are the tests
# of the metriplectic Lenard–Bernstein manuscript, at the parameters of the Lenard–Bernstein
# manuscript's figures (PD-LB), with the rate check of the temperature under frozen coefficients.
#
#   julia --project=scripts scripts/lenard_bernstein.jl [--quick] \
#       [--case normal|shifted-normal|double-maxwellian|uniform] \
#       [--method lb|clb|rclb|dougherty|jeyakumar] [--npart n] [--nbasis 41] [--tstep h] \
#       [--final-time t] [--nu 1.0] [--seed s] [--frames 101] [--maxiters 1000] \
#       [--tolerance 0.05] [--runs-dir dir] [--results-dir dir]
#
# `--case` picks the initial condition and its defaults. `normal`, the default, draws 1000
# velocities from `NormalDistribution()` and runs to `t = 1` with `h = 1e-2`, seeded with
# `--seed 2`. The other three are the cases of MP-LB, with the defaults of the PD-LB driver of the
# same distribution and `--seed 1`: `shifted-normal` draws 1000 velocities from the normal
# distribution of mean 2 and variance 1 (`ShiftedNormalV`) and runs to `t = 1`;
# `double-maxwellian` draws 1000 velocities, half from the normal distribution of mean 2 and half
# from that of mean −2 (`DoubleMaxwellian`), and runs to `t = 5`; both step with `h = 8e-4`.
# `uniform` draws 200 velocities from the uniform distribution on [−2, 2] (`UniformDistribution`)
# and runs to `t = 1` with `h = 1e-4`. Each case draws with the seed `--seed`, which goes to the
# example's constructor. Every case takes `--nbasis 41` cubic basis functions on the uniform knots
# of [−10, 10], unconstrained at the ends (`Free()`), the one condition under which the moments of
# the spline representation equal the particles', and `ν = 1`.
#
# `--method` picks the collision operator and its time stepping. `lb` is `LenardBernstein`, `clb`
# (the default) `ConservativeLenardBernstein`, which solves its two coefficients from the particle
# momentum and energy, and `rclb` `RescaledConservativeLenardBernstein`; each is stepped by its own
# `GeometricIntegrator`, through `integrate!` of `pd_lb_common.jl`. `dougherty` and `jeyakumar`
# are `MetriplecticLenardBernstein` with `DoughertyBracket` or `JeyakumarBracket`; each step is the
# model's implicit midpoint step, `Picard_iterate_over_particles!`, solved to the absolute residual
# `SOLVER_SCALE · eps · ‖v⁰‖₂` with at most `--maxiters` iterations, an option of these two methods
# alone. The bracket conserves the energy, so `‖v‖₂` stays at its initial value and the residual
# is a fixed multiple of the round-off of its norm. `LenardBernstein` conserves neither the
# momentum nor the energy; the other four methods conserve both. A case or a method that is not
# one of these throws an `ArgumentError` that names the flag and the value, before any run.
#
# A run writes, with the file stem `lenard_bernstein_<case>_<method>`, the record `<stem>.hdf5`
# into `--runs-dir`, with the attributes `commit`, `command`, `script` and one per option, the
# times `t`, the velocities `z`, one column per time, and the mass, the momentum, the energy and
# the entropy `S_h`, and into `--results-dir` the figures and the animation of
# `save_collision_diagnostics` in `collision_diagnostics.jl`, the figures as PDF for every case and
# method: the initial and the final distribution, the right-hand side and the projection at the
# first and the last time, their animation over `--frames` evenly spaced times, the relative drift
# of the mass, the momentum and the energy, and the entropy on a linear and its relative change on
# a logarithmic axis. Where a step throws — the `DomainError` of the projection, and, under a
# metriplectic method, the `ErrorException` of a Picard solve that does not converge — the run
# stops: the record is written with the attribute `stopped_at`, the time of that step, the steps
# reached and, after a rate check, its datasets, no figure is written, and the script exits
# non-zero.
#
# The rate check runs with `--case shifted-normal` and a metriplectic method, before the run
# itself. Its bracket keeps the density `n₀` and the mean `u₀` of the initial particles and the
# temperature `T₀ = 2` in place of the moments of the current ones: the frozen coefficients of the
# Ornstein–Uhlenbeck limit. In the continuum limit, where `S_γ / w_γ` is `∂ᵥ log f` at the
# particle, the bracket's equation of motion is then `v̇ = −ν T₀ ∂ᵥ log f − ν (v − u₀)` for the
# Dougherty form and the same times `n₀ / T₀` for the Jeyakumar form, so the temperature relaxes
# to `T₀` as `T(t) − T₀ ∝ exp(−λ t)` with the closed form `λ = 2ν` for the Dougherty form and
# `λ = 2ν n₀ / T₀ = ν n₀` for the Jeyakumar form. The weights of the initial particles sum to
# `n₀ = 1`, so the two closed forms differ by two; at `T₀ = n₀` they would be equal. The check
# scales the initial particles about their mean to the temperature `T₀ / 2`, takes the steps of
# the run with the implicit midpoint rule, fits `λ` to `ln(T₀ − T(t))` by least squares, and
# prints the fitted value, the closed form and their relative difference, the control, the other
# form's rate, and its relative difference to the fit, and the count of the steps whose
# fixed-point solve does not return `SUCCESS` (`relax_frozen`). The script exits non-zero, after
# it has written its files, where the relative difference exceeds `--tolerance`, `0.05` by
# default, or the control's does not. The table goes to `<stem>_rate.md` in `--results-dir`, the
# values to attributes of the record, and the times and the temperatures of the check to its
# datasets `rate_t` and `rate_temperature`. No other case and method runs a rate check or takes
# `--tolerance`: on the uniform case the fit of one bracket misses its closed form by more than
# `5 %` (`docs/src/scripts/collisions.md`).
#
# `--quick` takes the final time 0.1 for `normal`, 200 particles and the final time 0.05 for
# `shifted-normal`, the final time 0.05 for `double-maxwellian`, and the step 1e-3 and the final
# time 0.05 for `uniform`.

include(joinpath(@__DIR__, "pd_lb_common.jl"))

import GeometricSolvers
using LinearAlgebra

const NAME = "lenard_bernstein"

const CASES = Dict(
    "normal" =>
        (example = NormalDistribution(), xdomain = NormalDistribution().domain,
            paper = (npart = 1000, nbasis = 41, tstep = 1e-2, final_time = 1.0, nu = 1.0,
                seed = 2),
            quick = (final_time = 0.1,)),
    "shifted-normal" =>
        (example = ShiftedNormalV((-5.0, 5.0), 2.0), xdomain = (-5.0, 5.0),
            paper = (npart = 1000, nbasis = 41, tstep = 8e-4, final_time = 1.0, nu = 1.0,
                seed = 1),
            quick = (npart = 200, final_time = 0.05)),
    "double-maxwellian" =>
        (example = DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 2.0),
            xdomain = (-5.0, 5.0),
            paper = (npart = 1000, nbasis = 41, tstep = 8e-4, final_time = 5.0, nu = 1.0,
                seed = 1),
            quick = (final_time = 0.05,)),
    "uniform" =>
        (example = UniformDistribution((0.0, 1.0), (-2.0, 2.0)), xdomain = (0.0, 1.0),
            paper = (npart = 200, nbasis = 41, tstep = 1e-4,
                final_time = 1.0, nu = 1.0, seed = 1),
            quick = (tstep = 1e-3, final_time = 0.05)))

# The model of each integrator method, and the bracket of each metriplectic one.
const METHODS = Dict("lb" => LenardBernstein, "clb" => ConservativeLenardBernstein,
    "rclb" => RescaledConservativeLenardBernstein,
    "dougherty" => DoughertyBracket(), "jeyakumar" => JeyakumarBracket())

const DEFAULT_CASE = "normal"
const DEFAULT_METHOD = "clb"

# The format of every figure; the animation is a GIF.
const FIGURE_FORMAT = "pdf"

# The case of the rate check, and the temperature `T₀` at which it freezes the coefficients: away
# from the density `n₀ = 1` of the unit weights, so that the two closed forms differ by two.
const RATE_CASE = "shifted-normal"
const RATE_TEMPERATURE = 2.0
const RATE_TOLERANCE = 0.05

# The multiple of `eps · ‖v⁰‖₂` that the residual of each Picard solve must reach.
const SOLVER_SCALE = 8

# The fixed-point solve of a step of the rate check: the residual relative to `vⁿ` at
# which it stops, and the most iterations of each member of the fallback.
const RATE_SOLVER_TOLERANCE = 1e-12
const RATE_SOLVER_ITERATIONS = 1000

metriplectic(method) = method isa VlasovMethods.LenardBernsteinBracket

"""
    flag_value(args, flag, default)

The argument after the first `flag` in `args`, or `default` where `flag` is not given or is the
last argument. `parse_arguments` checks the command line itself afterwards.
"""
function flag_value(args, flag, default)
    i = findfirst(==(flag), args)
    return i === nothing || i == length(args) ? default : args[i + 1]
end

"""
    integrate_model(model, case, options; record) -> NamedTuple

The run of the collision operator `model`, a type of `METHODS`, from `options.npart` particles of
`case.example`, drawn with the seed `options.seed`, on the cubic spline of `options.nbasis`
functions, stepped by its `GeometricIntegrator` through `integrate!`. Returns the initial and the
final particles, the times `t`, the velocities `z`, the spline distribution `sdist` of its
projection, the `diagnostics` and `rhs!(v̇, t, v)`, the right-hand side that the integrator steps.

Where a step throws a `DomainError`, the record `record` is written with the attribute
`stopped_at`, the time of that step, and the times and the velocities of the steps reached, and
the error is rethrown.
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

The run of `MetriplecticLenardBernstein` with `bracket` from `options.npart` particles of
`case.example`, drawn with the seed `options.seed` where `options` holds one and with the seed of
`case.example` otherwise, on the cubic spline of `options.nbasis` functions, for
`nsteps(options.final_time, options.tstep)` steps. Returns the initial and the final particles,
the times `t`, the velocities `z`, the `model`, the spline distribution `sdist` of its projection,
the `diagnostics` and `rhs!(v̇, t, v)`, the model's collisional vector field.

Where a step throws a `DomainError` or an `ErrorException`, the record `record` is written with
the attribute `stopped_at`, the time of that step, the times and the velocities of the steps
reached, and the datasets `data`, and the error is rethrown.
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
    history = zeros(options.npart, 2)
    v, vn, vn_minus_one = similar(z[:, 1]), z[:, 1], z[:, 1]
    maxiters = get(options, :maxiters, 1000)
    reached = 0
    try
        for k in 1:n
            Picard_iterate_over_particles!(
                v, vn, vn_minus_one, history, k, k * options.tstep,
                options.tstep, abstol, 1e-50, model; maxiters)
            z[:, k + 1] = v
            v, vn, vn_minus_one = vn_minus_one, v, vn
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
    dist.particles.v[1, :] .= z[:, end]
    return (initial, final = dist, t = collect(0:n) .* options.tstep, z, model, sdist,
        diagnostics = diagnostics(z, dist, sdist),
        rhs! = (v̇, t, v) -> VlasovMethods.collisional_vectorfield!(v̇, v, nothing, model))
end

"""
    frozen_rhs!(v̇, v, model, n₀, u₀, ε₀)

The equation of motion of the bracket of `model` at the velocities `v`, with the density, the
mean and the energy moment of the bracket held at `n₀`, `u₀` and `ε₀` in place of the moments of
`v`, written into `v̇`.
"""
function frozen_rhs!(v̇, v, model, n₀, u₀, ε₀)
    cache = model.cache[Float64]
    VlasovMethods._projection!(cache.rhs, cache.values, v, model.dist, cache.sdist)
    VlasovMethods.compute_J!(cache.J, cache.g, cache.values, cache.sdist, model)
    VlasovMethods.compute_dS!(
        cache.dS, cache.values, cache.J, v, cache.sdist, model, model.dist)
    w = view(model.dist.particles.w, 1, :)
    VlasovMethods.bracket_rhs!(v̇, v, w, n₀, u₀, ε₀, cache.dS, sum(cache.dS),
        dot(v, cache.dS), model.bracket)
    return v̇ .*= model.ν
end

"""
    temperature(v, w)

The temperature `Σ w (v − u)² / Σ w` of the velocities `v` with the weights `w`, `u` their mean.
"""
function temperature(v, w)
    n = sum(w)
    u = dot(w, v) / n
    return sum(w .* (v .- u) .^ 2) / n
end

"""
    relax_frozen(initial, bracket, options) -> NamedTuple

The rate check's run: the particles of `initial` scaled about their mean to the temperature
`T₀ / 2`, with `T₀ = RATE_TEMPERATURE`, and marched by the implicit midpoint rule on
`frozen_rhs!` of `bracket` with the density and the mean of `initial` and the temperature `T₀`,
for the steps of `options`.

Each step solves `x - (vⁿ + h v̇((x + vⁿ) / 2)) = 0` with `GeometricSolvers` (using the default
Anderson-accelerated fallback method of `MetriplecticLenardBernstein`) until
`‖r‖₂ ≤ RATE_SOLVER_TOLERANCE ‖vⁿ‖₂`, with up to `RATE_SOLVER_ITERATIONS` iterations for each
member of the fallback; this is not the `maxiters` budget of `Picard_iterate_over_particles!`,
which the members share. Where a solve returns another code than `SUCCESS` (`MAXITERS`,
`STALLED` or `NONFINITE`), the run counts the step and keeps the largest residual of such a
step. Every step then takes the fixed-point update `vⁿ + h v̇((x + vⁿ) / 2)` at the iterate `x`
that the solve returns.

Returns the times `t`, the temperature `T` at each time, the density `n₀` of `initial`, the
temperature `T₀`, the count `stalled` of the steps whose solve did not return `SUCCESS` and the
largest residual `residual` of those, zero where none did.
"""
function relax_frozen(initial, bracket, options)
    GS = GeometricSolvers
    dist = deepcopy(initial)
    w = dist.particles.w[1, :]
    v₀ = dist.particles.v[1, :]
    n₀ = sum(w)
    u₀ = dot(w, v₀) / n₀
    T₀ = RATE_TEMPERATURE
    model = MetriplecticLenardBernstein(dist,
        CollisionEntropy(spline_distribution(options.nbasis)); ν = options.nu, bracket)

    n = nsteps(options.final_time, options.tstep)
    h = options.tstep
    v = u₀ .+ (v₀ .- u₀) .* sqrt(T₀ / (2 * temperature(v₀, w)))
    T = [temperature(v, w)]
    v_mid = similar(v)
    v̇ = similar(v)
    ε₀ = T₀ + u₀^2

    function frozen_residual!(y, x, p)
        p.v_mid .= (x .+ p.v) ./ 2
        frozen_rhs!(p.v̇, p.v_mid, p.model, p.n₀, p.u₀, p.ε₀)
        y .= x .- (p.v .+ p.h .* p.v̇)
        return y
    end

    method = VlasovMethods._MLB_DEFAULT_METHOD
    prob = GS.NonlinearProblem(frozen_residual!, VlasovMethods._mlb_no_jacobian!)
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
        p = (model = model, v = v, v_mid = v_mid, v̇ = v̇, h = h, n₀ = n₀, u₀ = u₀, ε₀ = ε₀)
        xsol, status = VlasovMethods._run_solve!(solver, x, p, rate_options(v))
        if status.code !== GS.SUCCESS
            stalled += 1
            residual = max(residual, status.fnorm)
        end
        # the fixed-point update at the iterate of the solve, as in `Picard_iterate_over_particles!`
        p.v_mid .= (xsol .+ v) ./ 2
        frozen_rhs!(p.v̇, p.v_mid, model, n₀, u₀, ε₀)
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
`DoughertyBracket`, and `2ν n₀ / T₀` for `JeyakumarBracket`, whose equation of motion is the
Dougherty one times `n₀ / T₀`. At the rate check's `T₀ = 2` the second is `ν n₀`.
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
    case_name = flag_value(args, "--case", DEFAULT_CASE)
    case = choose(CASES, "--case", case_name)
    method_name = flag_value(args, "--method", DEFAULT_METHOD)
    method = choose(METHODS, "--method", method_name)
    rated = case_name == RATE_CASE && metriplectic(method)
    # `--maxiters` is an option of the metriplectic methods, `--tolerance` of the rate check
    paper = (; case = DEFAULT_CASE, method = DEFAULT_METHOD, frames = 101, case.paper...,
        (metriplectic(method) ? (; maxiters = 1000) : (;))...,
        (rated ? (; tolerance = RATE_TOLERANCE) : (;))...)
    quick, options = pd_lb_options(args; paper, quick = case.quick)

    @printf("%s: %s run, case %s, method %s, %d particles, M = %d, h = %g, t = %g, seed %d\n",
        NAME, quick ? "quick" : "paper", case_name, method_name, options.npart,
        options.nbasis, options.tstep, options.final_time, options.seed)
    stem = "$(NAME)_$(case_name)_$(method_name)"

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
    record = stem * ".hdf5"
    relaxed = metriplectic(method) ?
              march(case, method, attributes; record, data = rate_data) :
              integrate_model(method, case, attributes; record)
    write_record(
        record, attributes; relaxed.t, relaxed.z, relaxed.diagnostics..., rate_data...)
    save_collision_diagnostics(stem, FIGURE_FORMAT, relaxed; relaxed.rhs!,
        xdomain = case.xdomain, vdomain = VELOCITY_DOMAIN, nframes = options.frames)

    report_time()

    if rate !== nothing && !rate.passes
        @printf("%s: the rate check fails at the tolerance %g\n", NAME, options.tolerance)
        exit(1)
    end
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
