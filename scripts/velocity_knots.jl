# Where and whether the runs of the Lenard–Bernstein figure drivers stop (K8, K94), on the uniform
# knots of the drivers, on knots at the quantiles of the initial sample and on knots that are
# coarser in the tails; and at which state of the solve the runs on the uniform knots stop.
#
#   julia --startup-file=no --project=scripts scripts/velocity_knots.jl \
#       [--cases fig1_2,fig3_6,fig7_8,sweep_fig1_2,sweep_fig3_6,stop_state] \
#       [--knots uniform,quantile,tails2,tails8] [--seeds 1,2,…,20] [--fig7-8-final-time 5.0] \
#       [--runs-dir dir] [--results-dir dir]
#
# The knot vectors, each of `M` cubic basis functions, so of `M − 3` cells, on [−10, 10], each
# fixed for the whole run:
#
#   - `uniform`: `spline_distribution(M)` of `pd_lb_common.jl`, the basis of every driver;
#   - `quantile`: the breakpoints `−10`, the quantiles of the initial velocities at the levels
#     `k / (M − 3)` for `k = 1, …, M − 4`, and `10`. Each interior cell then holds the same share
#     of the initial sample;
#   - `tails2` and `tails8`: equal cells on the core between the quantiles of the initial
#     velocities at the levels `0.005` and `0.995` (`CORE_LEVEL`), and 2 or 8 cells on each side
#     whose widths grow geometrically from the core width to `±10` (`core_breakpoints`). The core
#     comes from the sample, so it follows a shifted or a double distribution, and the 0.5 % and
#     99.5 % quantiles leave about one particle in a hundred outside it on each side, the particles
#     in the sparse tails. At a fixed `M`, cells taken from the tails go to the core: `tails2`
#     moves most of them (at `M = 41`, 34 core cells), `tails8` fewer (22 core cells), which
#     brackets how much of the resolution moves from the tails to the core. Where 8 cells of the
#     core width already cover a tail, its cells are equal (`tail_widths`).
#
# All use the clamped `Free()` basis and the Gauß–Legendre quadrature of `SplineQuadrature`,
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
#   - `sweep_fig3_6`: both runs of `fig3_6` at each of `--seeds`;
#   - `stop_state`: the stopping steps of the 1000-particle run of `fig3_6` and of `fig7_8` on the
#     uniform knots, examined by `stop_state`: which evaluation of the right-hand side in the step
#     throws, and the same step solved by a copy of the right-hand side without the check
#     `f_s > 0`: `f_s` at the particles of its end state and last midpoint where it converges, of
#     its last midpoint inside the domain where it throws. Figure 1 has no step solve: its stop is
#     the one evaluation of `compute_coefficients` at the sample.
#
# A run of `ConservativeLenardBernstein` uses its implicit midpoint rule through `integrate!` of
# `pd_lb_common.jl`, as the drivers do. It stops at the first `DomainError`: for each run the
# script prints whether it reaches its final time and, where it stops, the step, the time, and
# the value and position of `f_s` that the error names. That value comes from the evaluation of
# the right-hand side that threw during that step: in the solve, at an iterate of the solver, or
# after it, at the end state, which the run then does not store; `stop_state` tells the two apart.
# For a run of `fig3_6` and `fig7_8` it also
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
# (`M = 25`) and 26.8 (`M = 41`). One run of the `tails2` and `tails8` cases, on the same day at
# a load average of 129 to 156: figure 1 at `M = 25` stops at 5 (`tails2`) and 0 (`tails8`) of
# the 20 seeds, figure 2 at 32 and 38 values of `N` in all, the 1000-particle runs of `fig3_6` at
# 10 and 3 seeds, the 200-particle runs at 6 and 5 seeds; at seed 1 all four runs of `fig3_6`
# reach `t = 1`, and `fig7_8` stops at step 347 on `tails2`, where 2 particles leave the domain,
# and reaches `t = 5` on `tails8`. The condition numbers are 103 to 344 and 24.9 to 147.
# `stop_state` gives: the stop of `fig7_8` at step 1768 is the evaluation at the converged end
# state, where `f_s = −1.585e-7` at one particle, and the stop of `fig3_6` at step 2 an iterate of
# the solve, which does not converge without the check either.

include(joinpath(@__DIR__, "pd_lb_common.jl"))

using LinearAlgebra: cond
using SimpleSplines: SplineQuadrature
using Statistics: quantile
using TOML

const OPT = parse_arguments(ARGS;
    cases = "fig1_2,fig3_6,fig7_8,sweep_fig1_2,sweep_fig3_6,stop_state",
    knots = "uniform,quantile,tails2,tails8", seeds = collect(1:20), fig7_8_final_time = 5.0)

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

"""
    core_breakpoints(v, nbasis, ntail)

The breakpoints of a cubic basis of `nbasis` functions on `VELOCITY_DOMAIN`, so of
`ncell = nbasis − 3` cells: `ncell − 2 ntail` equal cells on the core `[a, b]` between the
quantiles of `v` at the levels `CORE_LEVEL` and `1 − CORE_LEVEL`, and `ntail` cells on each side
whose widths grow geometrically from the core width to the ends of the domain (`tail_widths`).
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

const CORE_LEVEL = 0.005

const KNOTS = Dict("uniform" => (v, M) -> spline_distribution(M),
    "quantile" => (v, M) -> knot_distribution(quantile_breakpoints(v, M)),
    "tails2" => (v, M) -> knot_distribution(core_breakpoints(v, M, 2)),
    "tails8" => (v, M) -> knot_distribution(core_breakpoints(v, M, 8)))

# The smallest and the largest cell of the basis of `sdist`.
cell_widths(sdist) = extrema(diff(breakpoints(sdist.basis)))

const CASES = split(OPT.cases, ",")
const KNOT_NAMES = [String(k) for k in split(OPT.knots, ",")]
foreach(k -> choose(KNOTS, "--knots", k), KNOT_NAMES)
foreach(CASES) do case
    choose(
        Dict(c => c
        for c in ("fig1_2", "fig3_6", "fig7_8", "sweep_fig1_2", "sweep_fig3_6", "stop_state")),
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
    return (; stop, fmin, vmin = v[i], condition = mass_condition(sdist),
        cells = collect(cell_widths(sdist)), moments)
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
        condition, cells = collect(cell_widths(sdist)), wall, moments)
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
    @printf("  %-22s %-9s S_h %.6f at step %d, cond %.1f, cells %.3g to %.3g, %.1f s\n",
        "",
        "", r.entropy, r.steps, r.condition, r.cells[1], r.cells[2], r.wall)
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

## The state at which a run on the uniform knots stops (case `stop_state`)

"""
    coefficients_without_check(distribution, particle_dist, vp, values) -> (A1, A2)

`compute_coefficients` of `ConservativeLenardBernstein` without its check `f_s > 0`: the same
compensated sums in the same order, so on a state with `f_s > 0` at every particle it returns the
same coefficients. It also leaves out the check for a singular system, whose determinant depends
on the weights and the velocities only, not on `f_s`.
"""
function coefficients_without_check(distribution, particle_dist, vp::AbstractArray{VT},
        values) where {VT}
    w = particle_dist.particles.w
    fs = distribution.spline
    n = zero(VT)
    nu = zero(VT)
    neps = zero(VT)
    BT = promote_type(VT, eltype(values))
    B1 = zero(BT)
    B2 = zero(BT)
    εn = zero(VT)
    εnu = zero(VT)
    εneps = zero(VT)
    εB1 = zero(BT)
    εB2 = zero(BT)
    for α in eachindex(vp)
        wα = VT(w[1, α])
        vα = vp[α]
        fα = VlasovMethods.evaluate!(values, fs, vα)
        n, εn = VlasovMethods.compensated_summation(n, wα, εn)
        nu, εnu = VlasovMethods.compensated_summation(nu, wα * vα, εnu)
        neps, εneps = VlasovMethods.compensated_summation(neps, wα * vα^2, εneps)
        g = VlasovMethods.evaluate!(values, fs, vα, 1) / fα
        B1, εB1 = VlasovMethods.compensated_summation(B1, -(wα * g), εB1)
        B2, εB2 = VlasovMethods.compensated_summation(B2, -(wα * vα * g), εB2)
    end
    Δ = n * neps - nu^2
    return (neps * B1 - nu * B2) / Δ, -(nu * B1 - n * B2) / Δ
end

"""
    rhs_without_check!(v, t, q, params)

`CLB_rhs_GI!` of `ConservativeLenardBernstein` with `coefficients_without_check` in place of
`compute_coefficients`, so that it evaluates where `f_s ≤ 0` at a particle.
"""
function rhs_without_check!(v, t, q::AbstractArray{ST}, params) where {ST}
    (; sdist, rhs, values) = params.model.cache[ST]
    fs = VlasovMethods._projection!(rhs, values, q, params.idist, sdist)
    A1, A2 = coefficients_without_check(sdist, params.idist, q, values)
    for α in eachindex(v, q)
        qα = q[α]
        v[α] = -params.ν * (VlasovMethods.evaluate!(values, fs, qα, 1) /
                VlasovMethods.evaluate!(values, fs, qα) + (A1 + A2 * qα))
    end
    return v
end

# The value of a number of ForwardDiff's `Dual` type, which the Jacobian of the solver passes.
primal(x::Float64) = x
primal(x::Real) = primal(getfield(x, :value))

# Each evaluation of a logged right-hand side during the current step: whether it takes `Dual`
# numbers, its argument `q` as `Float64`, and whether it threw.
const RHS_CALLS = NamedTuple[]

function logged(rhs!)
    return function (v, t, q, params)
        push!(RHS_CALLS, (; dual = eltype(q) !== Float64, q = primal.(q), threw = false))
        try
            return rhs!(v, t, q, params)
        catch e
            e isa DomainError && (RHS_CALLS[end] = merge(RHS_CALLS[end], (; threw = true)))
            rethrow()
        end
    end
end

"""
    midpoint_integrator(model, rhs!, final_time, tstep) -> (problem, integrator, params)

The `ODEProblem`, the implicit midpoint integrator and the parameters that `GeometricIntegrator`
builds for `ConservativeLenardBernstein`, with the right-hand side `rhs!` in place of
`CLB_rhs_GI!`: the same parameters, the same `ImplicitMidpoint()` and its default `Newton()`
solver.
"""
function midpoint_integrator(model, rhs!, final_time, tstep)
    params = (ν = model.ν, idist = model.dist, fdist = model.ent.dist, model = model)
    problem = VlasovMethods.GeometricEquations.ODEProblem(rhs!, (0.0, final_time), tstep,
        copy(model.dist.particles.v[1, :]); parameters = params)
    integrator = GeometricIntegrators.Integrators.GeometricIntegrator(problem,
        GeometricIntegrators.Integrators.ImplicitMidpoint())
    return problem, integrator, params
end

"""
    step_to(integrator, problem, tstep, nmax) -> NamedTuple

Steps `integrator` as `integrate!` of `pd_lb_common.jl` does, up to the step `nmax` or the first
step that throws a `DomainError`. Returns that step `k`, the state `previous` before it, the state
`current` of the solution step after it, the evaluations `calls` of the right-hand side during it,
and whether it threw.
"""
function step_to(integrator, problem, tstep, nmax)
    step = GeometricIntegrators.GeometricIntegratorsBase.solutionstep(integrator,
        VlasovMethods.GeometricEquations.initialstate(problem))
    for k in 1:nmax
        previous = copy(step.q)
        empty!(RHS_CALLS)
        GeometricIntegrators.reset!(step, k * tstep)
        try
            GeometricIntegrators.integrate!(step, integrator)
        catch e
            e isa DomainError || rethrow()
            return (; k, previous, current = copy(step.q), calls = copy(RHS_CALLS),
                threw = true, message = first(e.msg, 120))
        end
        k == nmax && return (; k, previous, current = copy(step.q),
            calls = copy(RHS_CALLS), threw = false, message = "")
    end
end

# The values of the projection of the state `u` onto `sdist`, at the particles of `u`.
function values_at_particles(u, dist, sdist)
    projection(u, dist, sdist)
    return sdist.spline.(u)
end

function value_summary(f, u)
    fmin, i = findmin(f)
    return (; fmin, vmin = u[i], nonpositive = count(≤(0), f))
end

"""
    stop_state(example, npart, parameters, seed) -> NamedTuple

The step at which the run on the uniform knots stops, examined in three parts:

  - the run through a logging copy of the package's right-hand side `CLB_rhs_GI!`: the step that
    throws, the kind of each evaluation in that step (`R` a residual evaluation at a midpoint,
    `J` an evaluation in `Dual` numbers for the Jacobian, `E` the evaluation at the end state
    `q_{n+1}` after the solve), the evaluation that throws, and the residual norm
    `‖v(Q) − x‖₂` of each midpoint `Q = q_n + h x / 2`, with `v` of `rhs_without_check!`;
  - the same run through `rhs_without_check!`, which reaches the same state `q_n` and solves the
    same step with the same solver and the same initial guess: where the solve converges, `f_s`
    at the particles of its end state `q_{n+1}` and of its last midpoint `Q`; where it throws,
    `f_s` at its last midpoint with every particle inside the domain;
  - the control: on `q_n`, where `f_s > 0` at every particle, `rhs_without_check!` and
    `CLB_rhs_GI!` agree within `8 eps` of the largest velocity; the script throws where they do
    not, or where `f_s > 0` does not hold at `q_n`.
"""
function stop_state(example, npart, parameters, seed)
    function build(rhs!)
        dist = initial_distribution(example, npart; seed)
        sdist = spline_distribution(parameters.nbasis)
        model = ConservativeLenardBernstein(dist, CollisionEntropy(sdist); ν = parameters.nu)
        return dist,
        midpoint_integrator(model, logged(rhs!), parameters.final_time,
            parameters.tstep)...
    end
    h = parameters.tstep
    nmax = nsteps(parameters.final_time, h)
    dist, problem, integrator, params = build(VlasovMethods.CLB_rhs_GI!)
    stopped = step_to(integrator, problem, h, nmax)
    stopped.threw || error("the run on the uniform knots reaches its final time")
    k = stopped.k
    qₙ = stopped.previous

    # the control on the state before the stopping step
    sdist = spline_distribution(parameters.nbasis)
    all(>(0), values_at_particles(qₙ, dist, sdist)) ||
        error("f_s ≤ 0 at a particle of the state before the stopping step")
    v_package = VlasovMethods.CLB_rhs_GI!(similar(qₙ), (k - 1) * h, qₙ, params)
    v_copy = rhs_without_check!(similar(qₙ), (k - 1) * h, qₙ, params)
    control = maximum(abs.(v_package .- v_copy)) / maximum(abs.(v_package))
    control ≤ 8 * eps() || error("rhs_without_check! differs from CLB_rhs_GI! on q_n by " *
          "$(control) of the largest velocity")

    # The kind and the residual of each evaluation of the stopping step. A midpoint with a
    # particle outside the velocity domain has no projection, so its residual is `NaN` and
    # `outside` counts those particles.
    function classify(calls, previous, current)
        map(calls) do c
            outside = count(v -> !(first(VELOCITY_DOMAIN) ≤ v ≤ last(VELOCITY_DOMAIN)), c.q)
            c.dual && return (; kind = "J", residual = NaN, outside, threw = c.threw)
            c.q == current && current != previous &&
                return (; kind = "E", residual = NaN, outside, threw = c.threw)
            outside > 0 && return (; kind = "R", residual = NaN, outside, threw = c.threw)
            x = 2 .* (c.q .- previous) ./ h
            r = sqrt(sum(abs2, rhs_without_check!(similar(x), 0.0, c.q, params) .- x))
            return (; kind = "R", residual = r, outside, threw = c.threw)
        end
    end
    calls = classify(stopped.calls, qₙ, stopped.current)
    i = findfirst(c -> c.threw, calls)

    # The same step without the check. Where it converges, `f_s` at its end state and at the
    # midpoint of its last residual evaluation, that of `update!`; where it throws too, `f_s` at
    # its last midpoint with every particle inside the domain.
    dist₂, problem₂, integrator₂, _ = build(rhs_without_check!)
    solved = step_to(integrator₂, problem₂, h, k)
    same_state = maximum(abs.(solved.previous .- qₙ))
    calls₂ = classify(solved.calls, solved.previous, solved.current)
    last_inside = findlast(c -> c.kind == "R" && c.outside == 0, calls₂)
    Q = solved.calls[last_inside].q
    return (;
        step = k, time = k * h, sequence = join(c.kind for c in calls), throws_at = i,
        throws_kind = calls[i].kind, throws_residual = calls[i].residual,
        throws_outside = calls[i].outside,
        initial_residual = calls[findfirst(c -> c.kind == "R", calls)].residual,
        update_ran = stopped.current != qₙ, control, same_state,
        solved_threw = solved.threw, solved_message = solved.message,
        solved_sequence = join(c.kind for c in calls₂),
        solved_residuals = [c.residual for c in calls₂ if c.kind == "R"],
        solved_outside = maximum(c.outside for c in calls₂),
        end_state = solved.threw ? nothing :
                    value_summary(values_at_particles(solved.current, dist₂, sdist),
            solved.current),
        midpoint = value_summary(values_at_particles(Q, dist₂, sdist), Q),
        package_end_state = stopped.current != qₙ ?
                            value_summary(
            values_at_particles(stopped.current, dist, sdist),
            stopped.current) : nothing,
        end_state_difference = maximum(abs.(solved.current .- stopped.current)))
end

function print_stop_state(label, r)
    @printf("  %s: stops at step %d (t = %.4f)\n", label, r.step, r.time)
    @printf("    evaluations of the step: %s; evaluation %d (%s) throws\n", r.sequence,
        r.throws_at, r.throws_kind)
    @printf("    residual ‖v(Q) − x‖₂ of the first midpoint %.3e, of the throwing one %s\n",
        r.initial_residual,
        isnan(r.throws_residual) ? "—" : @sprintf("%.3e", r.throws_residual))
    @printf("    particles outside the domain at the throwing evaluation: %d\n",
        r.throws_outside)
    @printf("    the solver finished and the update ran: %s\n", r.update_ran)
    @printf("    control: max|Δv| / max|v| on q_n = %.2e; same q_n without the check: %.1e\n",
        r.control, r.same_state)
    @printf("    without the check: evaluations %s, residuals %s\n", r.solved_sequence,
        join((@sprintf("%.2e", x) for x in r.solved_residuals), " "))
    @printf("    without the check: throws %s %s; at most %d particles outside the domain\n",
        r.solved_threw, r.solved_message, r.solved_outside)
    r.end_state === nothing ||
        @printf("    %-24s min f_s %.4e at v = %.4f, %d particles with f_s ≤ 0\n",
            "end state q_{n+1}", r.end_state.fmin, r.end_state.vmin,
            r.end_state.nonpositive)
    @printf("    %-24s min f_s %.4e at v = %.4f, %d particles with f_s ≤ 0\n",
        r.solved_threw ? "last midpoint in domain" : "midpoint Q", r.midpoint.fmin,
        r.midpoint.vmin, r.midpoint.nonpositive)
    r.package_end_state === nothing && return nothing
    @printf("    package end state: min f_s %.4e at v = %.4f, %d with f_s ≤ 0\n",
        r.package_end_state.fmin, r.package_end_state.vmin, r.package_end_state.nonpositive)
    @printf("    max |difference| of the end states with and without the check: %.1e\n",
        r.end_state_difference)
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
            @printf("  %-22s %-9s %s; min f_s %.3e at v = %.4f\n",
                "M = $(FIG1.nbasis), seed 1", knots, stop_text(r.stop), r.fmin, r.vmin)
            @printf("  %-22s %-9s cond %.1f, cells %.3g to %.3g, moment errors k = 0…4: %s\n",
                "", "", r.condition, r.cells[1],
                r.cells[2],
                join((@sprintf("%.1e", e) for e in r.moments), " "))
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
    elseif case == "stop_state"
        for (label, example, npart, parameters) in (
            ("fig3_6, 1000 particles, seed 1", FIG3_6.example, 1000, FIG3_6),
            ("fig7_8, 1000 particles, seed 1", FIG7_8.example, FIG7_8.npart, FIG7_8))
            r = stop_state(example, npart, parameters, 1)
            print_stop_state(label, r)
            push!(rows, (; case = label, r...))
        end
    end
    write_case(case, rows)
end

report_time()
