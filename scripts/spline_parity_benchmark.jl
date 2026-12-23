# Wall-clock, allocation and conservation benchmark of the 1D1V spline Vlasov–Poisson methods:
# `GalerkinMidpoint`, full-order spline `ParitySplitting`, `LowRankParitySplitting` (unshifted and
# shifted kinetic-energy gauges), and `ProjectorSplitting(:strang)` (RK4 and
# `ImplicitMidpointSubsteps`), on basis counts `(64, 128)` and `(128, 256)` over `[-10, 10]`,
# ranks `{4, 8, 16, 32}`, and three problems (linear Landau, nonlinear Landau `α = 0.5`, and
# two-stream). Run from the repository root:
#
#   julia --project=scripts scripts/spline_parity_benchmark.jl [--results-dir dir] [--runs-dir dir]
#
# Each timed sample runs through a function barrier with `@timed`; `seconds_per_step` is the
# minimum sample time per step and `bytes_per_step` the maximum sample allocation per step.
#
# Each entry holds two energies. `initial_energy`, `energy_drift` and `energy_drift_abs` are those
# of the physical energy `H`. `initial_evolved_energy`, `evolved_energy_drift` and
# `evolved_energy_drift_abs` are those of the evolved energy, that of the entry's gauge: `H` when
# unshifted, `H̃ = H - (V²/2) M` with the mass `M` when shifted. A drift is the largest change of
# the states after the warm-up and after each sample, relative to the absolute initial value, and
# `_abs` is the same change without the division. `mass_drift` is the relative one of `M`; in the
# shifted gauge `ΔH - ΔH̃ = (V²/2) ΔM`.
#
# `main` pins BLAS to one thread. The record, with machine and package metadata, goes to
# `--results-dir` as `spline_parity_benchmark.toml`. Run it in a fresh process so timings measure
# compiled code.

include(joinpath(@__DIR__, "options.jl"))

using LinearAlgebra
using PoissonSolvers: Potential
using SimpleSplines: BSplineBasis, Free, PeriodicBSplineBasis, UniformMesh, (..)
using TOML
using VlasovMethods
using VlasovMethods: SplineLowRankFields1D1V, _midpoint_step, _spline_parity_step

"The options of the driver from the command line `args`: the two output directories alone."
driver_options(args) = parse_arguments(args)

"The phase-space basis counts `(nx, nv)` (mapping to `nx` periodic x-cells and `nv - 3` clamped v-cells)."
const SIZES = [(64, 128), (128, 256)]

"The velocity domain `[-V, V]`."
const VDOMAIN = (-10.0, 10.0)

"The low-rank truncation ranks."
const RANKS = [4, 8, 16, 32]

"The physics benchmark problems."
const PROBLEMS = ["linear_landau", "nonlinear_landau", "two_stream"]

"The file name of the record in `--results-dir`."
const RECORD = "spline_parity_benchmark.toml"

# The packages whose code a step runs, by the names the record gives their versions under.
const PACKAGES = ["VlasovMethods", "SimpleSplines", "PoissonSolvers",
    "GeometricSolvers", "GeometricIntegrators"]

gauge_label(::ShiftedKineticEnergy) = "shifted"
gauge_label(::UnshiftedKineticEnergy) = "unshifted"

"""
    per_step(times, bytes, nsteps) -> (; seconds, bytes)

The minimum time per step and the maximum allocated bytes per step across samples of `nsteps`
steps each.
"""
function per_step(times, bytes, nsteps)
    return (seconds = minimum(times) / nsteps, bytes = maximum(bytes) / nsteps)
end

"The changes of the invariants before the first step."
const NO_CHANGES = (mass = 0.0, energy = 0.0, evolved_energy = 0.0)

# The larger, for the mass and the two energies, of `changes` and of the absolute change of the
# invariants `now` from `start`.
function largest_changes(changes, start, now)
    names = keys(changes)
    return map((c, q0, q) -> max(c, abs(q - q0)), changes, start[names], now[names])
end

# The entries of a record for the two energies and the mass: `start` holds the invariants of the
# initial state and `changes` their largest absolute changes.
function conservation_entries(start, changes)
    return (
        "initial_energy" => start.energy,
        "energy_drift" => changes.energy / abs(start.energy),
        "energy_drift_abs" => changes.energy,
        "initial_evolved_energy" => start.evolved_energy,
        "evolved_energy_drift" => changes.evolved_energy / abs(start.evolved_energy),
        "evolved_energy_drift_abs" => changes.evolved_energy,
        "mass_drift" => changes.mass / abs(start.mass))
end

l2_norm_sq(space, A) = abs2(norm(space.Ux * A * space.Uv'))

function rel_l2_diff(space, A, A0)
    return norm(space.Ux * (A .- A0) * space.Uv') / norm(space.Ux * A0 * space.Uv')
end

# The step size for each gauge: `O(hx / V)` for the shifted gauge where `k0(±V) = 0`, and
# `O(hx * hv / V²)` for the unshifted gauge where `k0(±V) = V² / 2`. For nonlinear Landau damping in
# the shifted gauge it is above the limit `2/ρ` of `ParitySplitting` at the initial state: 0.0049
# against 0.0034 on 64 × 128 and 0.0025 against 0.0009 on 128 × 256 splines. A run longer than that
# of the driver can throw there.
method_tstep(L, nx, ncv, V, ::ShiftedKineticEnergy) = 0.25 * (L / nx) / V

function method_tstep(L, nx, ncv, V, ::UnshiftedKineticEnergy)
    return 0.25 * (L / nx) * (2 * V / ncv) / V^2
end

# Build the spline basis, initial distribution and factor space for one `(problem, nx, nv)` fixture.
function problem_setup(problem::AbstractString, nx::Integer, nv::Integer)
    ncv = nv - 3
    V = VDOMAIN[2]
    if problem == "linear_landau"
        L = 4π
        f = (x, v) -> (1 + 0.01 * cos(0.5 * x)) * exp(-v^2 / 2) / sqrt(2π)
    elseif problem == "nonlinear_landau"
        L = 4π
        f = (x, v) -> (1 + 0.5 * cos(0.5 * x)) * exp(-v^2 / 2) / sqrt(2π)
    elseif problem == "two_stream"
        L = 2π / 0.3
        f = (x, v) -> (1 + 0.01 * cos(0.3 * x)) *
                      (exp(-(v - 2.0)^2 / 2) + exp(-(v + 2.0)^2 / 2)) / (2 * sqrt(2π))
    else
        throw(ArgumentError("problem_setup has no problem `$(problem)`; accepted problems are " *
                            join(PROBLEMS, ", ")))
    end
    xb = PeriodicBSplineBasis(UniformMesh(nx, 0.0 .. L), 3)
    vb = BSplineBasis(UniformMesh(ncv, VDOMAIN[1] .. VDOMAIN[2]), 3, Free())
    dist = TensorSplineDistribution(xb, vb, f)
    space = SplineFactorSpace(xb, vb)
    return (; L, V, nx = Int(nx), nv = Int(nv), ncv = Int(ncv), xb, vb, dist, space)
end

# Function barriers for timed samples of each stepper family.
function galerkin_steps!(A, gm, start_step, nsteps)
    for k in 1:nsteps
        A .= _midpoint_step(gm, A, start_step + k)
    end
    return A
end

function parity_steps!(fp, fm, ps, F0, τ, nsteps)
    for _ in 1:nsteps
        fp, fm = _spline_parity_step(ps, F0, fp, fm, τ)
    end
    return fp, fm
end

function lowrank_steps!(Y, method, w, τ, nsteps)
    for _ in 1:nsteps
        lowrank_step!(Y, method, w, 0.0, τ)
    end
    return Y
end

function measure_galerkin(setup, problem; warmup, samples, steps)
    gauge = ShiftedKineticEnergy()
    τ = method_tstep(setup.L, setup.nx, setup.ncv, setup.V, gauge)
    model = VlasovPoisson(setup.dist, Potential(setup.xb); energy_gauge = gauge)
    nsteps = warmup + samples * steps
    gm = GalerkinMidpoint(model, (0.0, nsteps * τ), τ; tol = 64 * eps(Float64))

    A0 = copy(setup.dist.coefficients)
    A = copy(A0)
    start = invariants(model, A0)
    l2_0 = l2_norm_sq(setup.space, A0)

    galerkin_steps!(A, gm, 0, warmup)
    changes = largest_changes(NO_CHANGES, start, invariants(model, A))
    l2_drift = abs(l2_norm_sq(setup.space, A) - l2_0) / l2_0

    times = zeros(samples)
    bytes = zeros(samples)
    for k in 1:samples
        t = @timed galerkin_steps!(A, gm, warmup + (k - 1) * steps, steps)
        times[k], bytes[k] = t.time, t.bytes
        changes = largest_changes(changes, start, invariants(model, A))
        l2_drift = max(l2_drift, abs(l2_norm_sq(setup.space, A) - l2_0) / l2_0)
    end
    stats = per_step(times, bytes, steps)
    return Dict{String, Any}(
        "method" => "galerkin_midpoint",
        "problem" => problem,
        "nx" => setup.nx,
        "nv" => setup.nv,
        "gauge" => gauge_label(model.energy_gauge),
        "tstep" => τ,
        "warmup_steps" => warmup,
        "samples" => samples,
        "steps_per_sample" => steps,
        "seconds_per_step" => stats.seconds,
        "bytes_per_step" => stats.bytes,
        conservation_entries(start, changes)...,
        "l2_drift" => l2_drift,
        "state_change" => rel_l2_diff(setup.space, A, A0))
end

function measure_parity(setup, problem; warmup, samples, steps)
    gauge = ShiftedKineticEnergy()
    τ = method_tstep(setup.L, setup.nx, setup.ncv, setup.V, gauge)
    model = VlasovPoisson(setup.dist, Potential(setup.xb); energy_gauge = gauge)
    nsteps = warmup + samples * steps
    ps = ParitySplitting(model, (0.0, nsteps * τ), τ)
    F0 = repeat(permutedims(ps.background), setup.nx, 1)

    A0 = copy(setup.dist.coefficients)
    fp, fm = parity_split(A0, ps.background)
    start = invariants(model, A0)
    l2_0 = l2_norm_sq(setup.space, A0)

    fp, fm = parity_steps!(fp, fm, ps, F0, τ, warmup)
    A = parity_merge(ps.background, fp, fm)
    changes = largest_changes(NO_CHANGES, start, invariants(model, A))
    l2_drift = abs(l2_norm_sq(setup.space, A) - l2_0) / l2_0

    times = zeros(samples)
    bytes = zeros(samples)
    for k in 1:samples
        t = @timed parity_steps!(fp, fm, ps, F0, τ, steps)
        fp, fm = t.value
        times[k], bytes[k] = t.time, t.bytes
        A = parity_merge(ps.background, fp, fm)
        changes = largest_changes(changes, start, invariants(model, A))
        l2_drift = max(l2_drift, abs(l2_norm_sq(setup.space, A) - l2_0) / l2_0)
    end
    stats = per_step(times, bytes, steps)
    return Dict{String, Any}(
        "method" => "parity_splitting",
        "problem" => problem,
        "nx" => setup.nx,
        "nv" => setup.nv,
        "gauge" => gauge_label(model.energy_gauge),
        "tstep" => τ,
        "warmup_steps" => warmup,
        "samples" => samples,
        "steps_per_sample" => steps,
        "seconds_per_step" => stats.seconds,
        "bytes_per_step" => stats.bytes,
        conservation_entries(start, changes)...,
        "l2_drift" => l2_drift,
        "state_change" => rel_l2_diff(setup.space, A, A0))
end

function measure_lowrank_parity(
        setup, problem, rank, method_name, gauge; warmup, samples, steps)
    τ = method_tstep(setup.L, setup.nx, setup.ncv, setup.V, gauge)
    model = VlasovPoisson(setup.dist, Potential(setup.xb); energy_gauge = gauge)
    w = SplineLowRankFields1D1V(setup.space; energy_gauge = gauge)
    Y = LowRankParityDistribution(setup.dist, (rank, rank))
    method = LowRankParitySplitting((rank, rank))

    A0 = copy(TensorSplineDistribution(Y).coefficients)
    start = invariants(model, A0)
    l2_0 = l2_norm_sq(setup.space, A0)

    lowrank_steps!(Y, method, w, τ, warmup)
    A = TensorSplineDistribution(Y).coefficients
    changes = largest_changes(NO_CHANGES, start, invariants(model, A))
    l2_drift = abs(l2_norm_sq(setup.space, A) - l2_0) / l2_0

    times = zeros(samples)
    bytes = zeros(samples)
    for k in 1:samples
        t = @timed lowrank_steps!(Y, method, w, τ, steps)
        times[k], bytes[k] = t.time, t.bytes
        A = TensorSplineDistribution(Y).coefficients
        changes = largest_changes(changes, start, invariants(model, A))
        l2_drift = max(l2_drift, abs(l2_norm_sq(setup.space, A) - l2_0) / l2_0)
    end
    stats = per_step(times, bytes, steps)
    return Dict{String, Any}(
        "method" => method_name,
        "problem" => problem,
        "nx" => setup.nx,
        "nv" => setup.nv,
        "rank" => Int(rank),
        "gauge" => gauge_label(w.energy_gauge),
        "tstep" => τ,
        "warmup_steps" => warmup,
        "samples" => samples,
        "steps_per_sample" => steps,
        "seconds_per_step" => stats.seconds,
        "bytes_per_step" => stats.bytes,
        conservation_entries(start, changes)...,
        "l2_drift" => l2_drift,
        "state_change" => rel_l2_diff(setup.space, A, A0))
end

function measure_projector_splitting(
        setup, problem, rank, method_name, method; warmup, samples, steps)
    gauge = ShiftedKineticEnergy()
    τ = method_tstep(setup.L, setup.nx, setup.ncv, setup.V, gauge)
    model = VlasovPoisson(setup.dist, Potential(setup.xb); energy_gauge = gauge)
    w = SplineLowRankFields1D1V(setup.space; energy_gauge = gauge)
    Y = LowRankDistribution(setup.dist, rank)

    A0 = Y.X * Y.S * Y.V'
    start = invariants(model, A0)
    l2_0 = l2_norm_sq(setup.space, A0)

    lowrank_steps!(Y, method, w, τ, warmup)
    A = Y.X * Y.S * Y.V'
    changes = largest_changes(NO_CHANGES, start, invariants(model, A))
    l2_drift = abs(l2_norm_sq(setup.space, A) - l2_0) / l2_0

    times = zeros(samples)
    bytes = zeros(samples)
    for k in 1:samples
        t = @timed lowrank_steps!(Y, method, w, τ, steps)
        times[k], bytes[k] = t.time, t.bytes
        A = Y.X * Y.S * Y.V'
        changes = largest_changes(changes, start, invariants(model, A))
        l2_drift = max(l2_drift, abs(l2_norm_sq(setup.space, A) - l2_0) / l2_0)
    end
    stats = per_step(times, bytes, steps)
    return Dict{String, Any}(
        "method" => method_name,
        "problem" => problem,
        "nx" => setup.nx,
        "nv" => setup.nv,
        "rank" => Int(rank),
        "gauge" => gauge_label(w.energy_gauge),
        "tstep" => τ,
        "warmup_steps" => warmup,
        "samples" => samples,
        "steps_per_sample" => steps,
        "seconds_per_step" => stats.seconds,
        "bytes_per_step" => stats.bytes,
        conservation_entries(start, changes)...,
        "l2_drift" => l2_drift,
        "state_change" => rel_l2_diff(setup.space, A, A0))
end

# The version of each package of `PACKAGES`, read from the loaded modules.
function package_versions()
    modules = Dict(id.name => m for (id, m) in Base.loaded_modules)
    return Dict{String, Any}(name => string(pkgversion(modules[name])) for name in PACKAGES)
end

"""
    benchmark_record(sizes, ranks, problems; warmup = 1, samples = 3, steps = 5) -> Dict

Measure wall-clock time per step, bytes per step and the drifts of the physical energy, the evolved
energy, the mass and the L² norm across `sizes`, `ranks` and `problems`, returning a
TOML-serialisable dictionary with machine and package metadata. Throws an `ArgumentError`, before
building any solver, for empty inputs, unknown problem names, sizes with `nx < 4` or `nv < 4`,
ranks `< 2`, or invalid sample counts.
"""
function benchmark_record(sizes, ranks, problems; warmup = 1, samples = 3, steps = 5)
    isempty(sizes) && throw(ArgumentError("benchmark_record needs at least one size"))
    isempty(ranks) && throw(ArgumentError("benchmark_record needs at least one rank"))
    isempty(problems) && throw(ArgumentError("benchmark_record needs at least one problem"))
    for p in problems
        p in PROBLEMS || throw(ArgumentError(
            "unknown problem `$(p)`; accepted problems are " * join(PROBLEMS, ", ")))
    end
    all(s -> s[1] ≥ 4 && s[2] ≥ 4, sizes) ||
        throw(ArgumentError("benchmark_record needs nx ≥ 4 and nv ≥ 4; got $(collect(sizes))"))
    all(r -> r ≥ 2, ranks) ||
        throw(ArgumentError("benchmark_record needs ranks ≥ 2; got $(collect(ranks))"))
    warmup ≥ 0 || throw(ArgumentError("benchmark_record needs warmup ≥ 0; got $warmup"))
    samples ≥ 1 || throw(ArgumentError("benchmark_record needs samples ≥ 1; got $samples"))
    steps ≥ 1 || throw(ArgumentError("benchmark_record needs steps ≥ 1; got $steps"))

    entries = Dict{String, Any}[]
    for (nx, nv) in sizes, problem in problems

        setup = problem_setup(problem, nx, nv)
        push!(entries, measure_galerkin(setup, problem; warmup, samples, steps))
        push!(entries, measure_parity(setup, problem; warmup, samples, steps))
        for r in ranks
            push!(entries,
                measure_lowrank_parity(setup, problem, r, "lowrank_parity_unshifted",
                    UnshiftedKineticEnergy(); warmup, samples, steps))
            push!(entries,
                measure_lowrank_parity(setup, problem, r, "lowrank_parity_shifted",
                    ShiftedKineticEnergy(); warmup, samples, steps))
            push!(entries,
                measure_projector_splitting(setup, problem, r, "projector_splitting_rk4",
                    ProjectorSplitting(:strang); warmup, samples, steps))
            push!(entries,
                measure_projector_splitting(setup, problem, r,
                    "projector_splitting_midpoint",
                    ProjectorSplitting(:strang; substeps = ImplicitMidpointSubsteps());
                    warmup, samples, steps))
        end
    end

    return Dict{String, Any}(
        "sizes" => [[Int(nx), Int(nv)] for (nx, nv) in sizes],
        "vdomain" => [VDOMAIN[1], VDOMAIN[2]],
        "ranks" => collect(Int, ranks),
        "problems" => collect(String, problems),
        "julia_version" => string(VERSION),
        "threads" => Threads.nthreads(),
        "blas_threads" => LinearAlgebra.BLAS.get_num_threads(),
        "load_average" => collect(Sys.loadavg()),
        "packages" => package_versions(),
        "entries" => entries)
end

"""
    write_record(dir, record) -> String

Write the dictionary `record` as TOML to `joinpath(dir, RECORD)`, replacing any existing file,
and return the path.
"""
function write_record(dir, record)
    path = joinpath(dir, RECORD)
    open(path, "w") do io
        TOML.print(io, record)
    end
    return path
end

function main(options)
    LinearAlgebra.BLAS.set_num_threads(1)
    record = benchmark_record(SIZES, RANKS, PROBLEMS)
    path = write_record(options.results_dir, record)
    for e in record["entries"]
        rstr = haskey(e, "rank") ? " r=$(e["rank"])" : ""
        println(e["problem"], " ", e["nx"], "×", e["nv"], " ", e["method"], rstr,
            " (", e["gauge"], ", dt=", e["tstep"], "): ",
            e["seconds_per_step"], " s/step, ", e["bytes_per_step"], " B/step, ",
            "dH=", e["energy_drift"], " (physical), dHe=", e["evolved_energy_drift"],
            " (evolved), dM=", e["mass_drift"], ", dL2=", e["l2_drift"])
    end
    println("  wrote ", path)
    return nothing
end

# The test of this script includes it, so `main` runs only when the file is the program.
if abspath(PROGRAM_FILE) == @__FILE__
    main(driver_options(ARGS))
end
