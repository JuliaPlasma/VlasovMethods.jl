# Where and whether the runs of the Lenard–Bernstein figure drivers stop (K8, K94), on the uniform
# knots of the drivers and on knots at the quantiles of the initial sample.
#
#   julia --startup-file=no --project=scripts scripts/velocity_knots.jl \
#       [--cases fig1_2,fig3_6,fig7_8,sweep_fig1_2,sweep_fig3_6] [--knots uniform,quantile] \
#       [--seeds 1,2,…,20] [--fig7-8-final-time 5.0] [--runs-dir dir] [--results-dir dir]
#
# The knot vectors, each of `M` cubic basis functions, so of `M − 3` cells, on [−10, 10]:
#
#   - `uniform`: `spline_distribution(M)` of `pd_lb_common.jl`, the basis of every driver;
#   - `quantile`: the breakpoints `−10`, the quantiles of the initial velocities at the levels
#     `k / (M − 3)` for `k = 1, …, M − 4`, and `10`. Each interior cell then holds the same share
#     of the initial sample, and the basis stays fixed for the whole run.
#
# Both use the clamped `Free()` basis and the Gauß–Legendre quadrature of `SplineQuadrature`,
# five points per cell, which integrates `vᵏ f_s`, of degree `k + 3` on each cell, exactly for
# `k ≤ 6`. The L² projection of the particles keeps `Σ w vᵏ` for each `vᵏ` in the span of the
# basis, `k ≤ 3`. The script checks it: for each case and knot vector it projects the initial
# sample and compares the quadrature of `vᵏ f_s` with `Σ w vᵏ` for `k = 0, 1, 2` against
# `MOMENT_TOLERANCE` relative to `Σ w |v|ᵏ`, and throws where one misses. `k = 4` is not in the
# span of the basis, so its error must exceed the tolerance; the script throws where it does not,
# because the check could then not fail.
#
# The cases, at the drivers' parameters:
#
#   - `fig1_2`: figure 1 of `pd_lb_fig1_2.jl` at `M = 25`, seed 1: the exact Maxwellian projected
#     onto the basis and `compute_coefficients` at 100 000 normal velocities;
#   - `fig3_6`: the two runs of `pd_lb_fig3_6.jl` at seed 1, 1000 and 200 particles of
#     `ShiftedNormalV`, `M = 41`, `h = 8e-4`, to `t = 1`;
#   - `fig7_8`: the run of `pd_lb_fig7_8.jl`, 1000 particles of `DoubleMaxwellian`, `M = 41`,
#     `h = 8e-4`, seed 1, to `--fig7-8-final-time`;
#   - `sweep_fig1_2`: figure 1 at `M = 25` and figure 2 (`M = 41`, the 13 values of `N` from 100
#     to 100 000) of `pd_lb_fig1_2.jl` at each of `--seeds`;
#   - `sweep_fig3_6`: both runs of `fig3_6` at each of `--seeds`.
#
# A run of `ConservativeLenardBernstein` uses its implicit midpoint rule through `integrate!` of
# `pd_lb_common.jl`, as the drivers do. It stops at the first `DomainError`: for each run the
# script prints whether it reaches its final time and, where it stops, the step, the time, and
# the value and position of `f_s` that the error names. That value comes from the evaluation of
# the right-hand side that threw, inside the solve of that step, so it can belong to an iterate
# of the solver and not to a state that the run stores. For a run of `fig3_6` and `fig7_8` it also
# prints the minimum of `f_s` at the particles over the steps reached, the largest absolute
# change of the mass `Σ w`, the momentum `Σ w v` and the energy `Σ w v² / 2` from their initial
# values, the entropy `∫ f_s log|f_s| dv` at the last step reached, the 2-norm condition number of
# the mass matrix and the wall-clock time of the run. The time is that of the second run of the
# case: a run of two steps compiles the code first. Each case writes `velocity_knots_<case>.toml`
# to `--runs-dir` with these numbers, the versions of Julia, VlasovMethods, SimpleSplines,
# GeometricIntegrators and GeometricSolvers, and the output of `uptime` at its start.
#
# One run of every case with the defaults, with Julia 1.13.4 on 2026-12-02 at a load average of 30
# to 39, reproduces the stops of K94 on the uniform knots. On the quantile knots, figure 1 at
# `M = 25` stops at the 20 seeds, figure 2 stops at 4 to 7 of the 13 values of `N` (109 stops, 66
# on the uniform knots), the runs of `fig3_6` stop in their first step at 20 seeds (1000
# particles) and 19 seeds (200 particles), and `fig7_8` stops at step 43 (`t = 0.0344`). The mass
# matrix of the quantile knots has the condition number 196 to 732, that of the uniform knots 26.7
# (`M = 25`) and 26.8 (`M = 41`).

include(joinpath(@__DIR__, "pd_lb_common.jl"))

using LinearAlgebra: cond
using SimpleSplines: SplineQuadrature
using Statistics: quantile
using TOML

const OPT = parse_arguments(ARGS; cases = "fig1_2,fig3_6,fig7_8,sweep_fig1_2,sweep_fig3_6",
    knots = "uniform,quantile", seeds = collect(1:20), fig7_8_final_time = 5.0)

const MOMENT_TOLERANCE = 1e-12

# The parameters of the drivers.
const FIG1 = (npart = 100_000, nbasis = 25)
const FIG2 = (nbasis = 41, npart = round.(Int, 10 .^ (2:0.25:5)))
const FIG3_6 = (nbasis = 41, tstep = 8e-4, final_time = 1.0, nu = 1.0, npart = (1000, 200),
    example = ShiftedNormalV((-5.0, 5.0), 2.0))
const FIG7_8 = (nbasis = 41, tstep = 8e-4, final_time = OPT.fig7_8_final_time, nu = 1.0,
    npart = 1000, example = DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 2.0))

"""
    quantile_breakpoints(v, nbasis)

The breakpoints of a cubic basis of `nbasis` functions on `VELOCITY_DOMAIN`: its two ends and the
quantiles of `v` at the levels `k / ncell`, `k = 1, …, ncell − 1`, for `ncell = nbasis − 3`.
"""
function quantile_breakpoints(v, nbasis)
    ncell = nbasis - ORDER + 1
    return [first(VELOCITY_DOMAIN); quantile(v, (1:(ncell - 1)) ./ ncell);
            last(VELOCITY_DOMAIN)]
end

"""
    knot_distribution(breakpoints)

The `SplineDistribution` of the clamped cubic basis on `breakpoints`.
"""
function knot_distribution(breakpoints)
    basis = BSplineBasis(GeneralMesh(breakpoints), ORDER - 1, Free())
    return SplineDistribution(1, 1, basis, SplineQuadrature(basis), zeros(nbasis(basis)))
end

const KNOTS = Dict("uniform" => (v, M) -> spline_distribution(M),
    "quantile" => (v, M) -> knot_distribution(quantile_breakpoints(v, M)))

const CASES = split(OPT.cases, ",")
const KNOT_NAMES = [String(k) for k in split(OPT.knots, ",")]
foreach(k -> choose(KNOTS, "--knots", k), KNOT_NAMES)
foreach(CASES) do case
    choose(
        Dict(c => c
        for c in ("fig1_2", "fig3_6", "fig7_8", "sweep_fig1_2", "sweep_fig3_6")),
        "--cases", case)
end

mass_condition(sdist) = cond(Matrix(mass_matrix(sdist)))

"""
    check_moments(dist, sdist) -> Vector{Float64}

Projects the particles of `dist` onto `sdist` and returns the error of the quadrature of
`∫ vᵏ f_s dv` against `Σ w vᵏ`, relative to `Σ w |v|ᵏ`, for `k = 0, …, 4`. Throws where one of
`k = 0, 1, 2` exceeds `MOMENT_TOLERANCE`, or where `k = 4` does not.
"""
function check_moments(dist, sdist)
    v = dist.particles.v[1, :]
    w = dist.particles.w[1, :]
    projection(v, dist, sdist)
    x = vec(quadrature_nodes(sdist.quadrature))
    qw = vec(quadrature_weights(sdist.quadrature))
    fx = sdist.spline.(x)
    errors = map(0:4) do k
        abs(sum(qw .* x .^ k .* fx) - sum(w .* v .^ k)) / sum(w .* abs.(v) .^ k)
    end
    all(errors[1:3] .≤ MOMENT_TOLERANCE) || error("the quadrature of the moments 0, 1, 2 " *
          "misses the particle sums by $(errors[1:3]), above $(MOMENT_TOLERANCE)")
    errors[5] > MOMENT_TOLERANCE || error("the moment 4 is within $(MOMENT_TOLERANCE) " *
          "($(errors[5])), so the check cannot tell an exact moment from an inexact one")
    return errors
end

"""
    stop_record(e::DomainError) -> NamedTuple

The value and the position that the `DomainError` of `compute_coefficients` names, or the
message of any other `DomainError`, such as that of a particle that left the velocity domain.
"""
function stop_record(e::DomainError)
    m = match(r"at v = (\S+?), ", e.msg)
    m === nothing && return (; value = NaN, position = NaN, message = e.msg)
    return (; value = Float64(e.val), position = parse(Float64, m[1]),
        message = "f_s ≤ 0 at a particle")
end

"""
    figure1(seed, knots) -> NamedTuple

Figure 1 of `pd_lb_fig1_2.jl` at `M = FIG1.nbasis` and `seed`: the Maxwellian projected onto the
basis `knots` built from the sample, the minimum of `f_s` at the particles and its position, and
the stop of `compute_coefficients`, or `nothing`.
"""
function figure1(seed, knots)
    dist = initial_distribution(NormalDistribution(), FIG1.npart; seed)
    v = dist.particles.v[1, :]
    sdist = KNOTS[knots](v, FIG1.nbasis)
    moments = check_moments(dist, sdist)
    project_Maxwellian(sdist)
    fmin, i = findmin(sdist.spline.(v))
    stop = try
        VlasovMethods.compute_coefficients(sdist, dist, v)
        nothing
    catch e
        e isa DomainError || rethrow()
        stop_record(e)
    end
    return (; stop, fmin, vmin = v[i], condition = mass_condition(sdist), moments)
end

"""
    figure2(seed, knots) -> Vector{Int}

The values of `N` of figure 2 of `pd_lb_fig1_2.jl` at `seed` where `compute_coefficients` stops
on the basis `knots`, built from each sample of `N` velocities.
"""
function figure2(seed, knots)
    return filter(FIG2.npart) do N
        sample = initial_distribution(NormalDistribution(), N; seed)
        u = sample.particles.v[1, :]
        sdist = KNOTS[knots](u, FIG2.nbasis)
        projection(u, sample, sdist)
        try
            VlasovMethods.compute_coefficients(sdist, sample, u)
            false
        catch e
            e isa DomainError || rethrow()
            true
        end
    end
end

"""
    relax_with(example, npart, parameters, knots; seed, final_time) -> NamedTuple

One run of `ConservativeLenardBernstein` as `relax` of `pd_lb_common.jl` runs it, on the basis
`knots` built from the initial velocities, to `final_time`, and its numbers.
"""
function relax_with(example, npart, parameters, knots; seed,
        final_time = parameters.final_time)
    dist = initial_distribution(example, npart; seed)
    v₀ = dist.particles.v[1, :]
    sdist = KNOTS[knots](v₀, parameters.nbasis)
    condition = mass_condition(sdist)
    moments = check_moments(dist, sdist)
    model = ConservativeLenardBernstein(dist, CollisionEntropy(sdist); ν = parameters.nu)
    method = GeometricIntegrator(model, (0.0, final_time), parameters.tstep)
    z = reshape(v₀, :, 1)
    stop = nothing
    wall = @elapsed try
        _, z = integrate!(method, final_time, parameters.tstep) do t, zs, time
            z = zs
            stop = (; step = length(t), time)
        end
    catch e
        e isa DomainError || rethrow()
        stop = merge(stop, stop_record(e))
    end
    d = diagnostics(z, dist, sdist)
    fmin = minimum(eachcol(z)) do v
        projection(collect(v), dist, sdist)
        minimum(sdist.spline.(v))
    end
    drift(x) = maximum(abs.(x .- first(x)))
    return (; stop, steps = size(z, 2) - 1, fmin, mass = drift(d.mass),
        momentum = drift(d.momentum), energy = drift(d.energy), entropy = last(d.entropy),
        condition, wall, moments)
end

# A run of two steps first, so that the timed run does not compile.
function warm_relax(example, npart, parameters, knots; seed)
    relax_with(example, npart, parameters, knots; seed, final_time = 2 * parameters.tstep)
    return relax_with(example, npart, parameters, knots; seed)
end

function stop_text(stop)
    stop === nothing && return "reaches the end"
    hasproperty(stop, :step) ||
        return @sprintf("stops: f_s = %.3e at v = %.4f", stop.value,
            stop.position)
    isnan(stop.position) && return @sprintf("stops at step %d (t = %.4f): %s", stop.step,
        stop.time, stop.message)
    return @sprintf("stops at step %d (t = %.4f): f_s = %.3e at v = %.4f", stop.step,
        stop.time, stop.value, stop.position)
end

function print_run(label, knots, r)
    @printf("  %-22s %-9s %s\n", label, knots, stop_text(r.stop))
    @printf("  %-22s %-9s min f_s %.3e, drift mass %.1e momentum %.1e energy %.1e\n",
        "", "",
        r.fmin, r.mass, r.momentum, r.energy)
    @printf("  %-22s %-9s S_h %.6f at step %d, cond %.1f, %.1f s\n", "", "", r.entropy,
        r.steps, r.condition, r.wall)
    @printf("  %-22s %-9s moment errors k = 0…4: %s\n", "", "",
        join((@sprintf("%.1e", e) for e in r.moments), " "))
end

# TOML holds no `nothing` and no `NaN`, so a run without a stop records `"none"`, and `NaN` is
# the string `"NaN"`.
toml_value(x::Float64) = isnan(x) ? "NaN" : x
toml_value(x::Union{Integer, AbstractString, Bool}) = x
toml_value(x::AbstractVector) = toml_value.(x)
toml_value(x::NamedTuple) = Dict(String(k) => toml_value(v) for (k, v) in pairs(x))
toml_value(::Nothing) = "none"

function manifest_version(name)
    manifest = TOML.parsefile(joinpath(@__DIR__, "Manifest.toml"))
    return manifest["deps"][name][1]["version"]
end

const UPTIME = readchomp(`uptime`)
const VERSIONS = Dict("julia" => string(VERSION),
    (name => manifest_version(name)
    for name in ("VlasovMethods", "SimpleSplines", "GeometricIntegrators", "GeometricSolvers"))...)

function write_case(case, rows)
    path = runs_path("velocity_knots_$(case).toml")
    record = Dict("commit" => COMMIT, "command" => COMMAND, "uptime" => UPTIME,
        "versions" => VERSIONS, "rows" => toml_value.(rows))
    open(io -> TOML.print(io, record), path, "w")
    @printf("  wrote %s\n", path)
end

@printf("velocity_knots: cases %s, knots %s, seeds %s\n  %s\n  %s\n", OPT.cases, OPT.knots,
    OPT.seeds, UPTIME, join(("$k $v" for (k, v) in sort!(collect(VERSIONS))), ", "))

for case in CASES
    println(case)
    rows = NamedTuple[]
    if case == "fig1_2"
        for knots in KNOT_NAMES
            r = figure1(1, knots)
            @printf("  %-22s %-9s %s; min f_s %.3e at v = %.4f, cond %.1f\n",
                "M = $(FIG1.nbasis), seed 1", knots, stop_text(r.stop), r.fmin, r.vmin,
                r.condition)
            push!(rows, (; knots, seed = 1, r...))
        end
    elseif case == "fig3_6"
        for npart in FIG3_6.npart, knots in KNOT_NAMES

            r = warm_relax(FIG3_6.example, npart, FIG3_6, knots; seed = 1)
            print_run("$(npart) particles, seed 1", knots, r)
            push!(rows, (; knots, npart, seed = 1, r...))
        end
    elseif case == "fig7_8"
        for knots in KNOT_NAMES
            r = warm_relax(FIG7_8.example, FIG7_8.npart, FIG7_8, knots; seed = 1)
            print_run("$(FIG7_8.npart) particles, seed 1", knots, r)
            push!(rows, (; knots, npart = FIG7_8.npart, seed = 1, r...))
        end
    elseif case == "sweep_fig1_2"
        for knots in KNOT_NAMES
            stops1 = Int[]
            stops2 = Int[]
            for seed in OPT.seeds
                figure1(seed, knots).stop === nothing || push!(stops1, seed)
                N = figure2(seed, knots)
                push!(stops2, length(N))
                push!(rows, (;
                    knots, seed, figure1_stops = seed ∈ stops1, figure2_stops = N))
            end
            @printf("  %-9s figure 1 at M = %d stops at %d of %d seeds %s\n", knots,
                FIG1.nbasis, length(stops1), length(OPT.seeds), stops1)
            @printf("  %-9s figure 2 stops at %d to %d of %d values of N, %d in all\n", "",
                minimum(stops2), maximum(stops2), length(FIG2.npart), sum(stops2))
        end
    elseif case == "sweep_fig3_6"
        for npart in FIG3_6.npart, knots in KNOT_NAMES

            stops = Int[]
            for seed in OPT.seeds
                r = relax_with(FIG3_6.example, npart, FIG3_6, knots; seed)
                r.stop === nothing || push!(stops, seed)
                push!(rows, (; knots, npart, seed, r.stop, r.steps, r.fmin))
            end
            @printf("  %4d particles  %-9s stops at %d of %d seeds %s\n", npart, knots,
                length(stops), length(OPT.seeds), stops)
        end
    end
    write_case(case, rows)
end

report_time()
