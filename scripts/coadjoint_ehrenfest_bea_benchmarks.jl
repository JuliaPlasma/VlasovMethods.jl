# Benchmarks of the coadjoint-orbit solver past the Ehrenfest time and of the backward error of
# the parity methods, each a `@test` in one top-level `@testset`, so a failed check exits nonzero.
#
#  1. Post-Ehrenfest sweep. `CoadjointOrbitDistribution` on a `CoadjointFourierBasis` of
#     x ∈ [0, 4π) from the nonlinear Landau state f = (1 + 0.45 cos(x/2)) e^{-v²/2}/√(2π), with
#     ħ = `coadjoint_hbar(L, V, N)` = L V / (π N) and V = 6, so that the momentum lattice
#     v = ħ k spans [-V, V) and ħ falls as N grows. `CoadjointSplitting(4)` runs it to t = 16
#     with τ = 0.1 at N = 24, 48, 72, 96 and at the reference N = 128. Checks: the relative L²
#     error of the electric field over t ≤ 4, sampled at 32 points, falls strictly with N; the
#     relative error of the Wigner function at t = 16 on a 32 × 48 grid of [0, 4π) × [-6, 6] is
#     smaller at N = 96 than at N = 24; the mass (the trace of ρ) and the purity Casimir Tr ρ²
#     drift by at most 1e-10, relative, over every run.
#  2. Backward error of `ParitySplitting` on the 16 × 32 grid model of x ∈ [0, 4π),
#     v ∈ [-7.5, 7.5], from f = (1 + 0.2 cos(x/2)) e^{-v²/2}/√(2π), to t = 20 with the steps
#     τ, 2τ and 4τ, τ = 0.025. The method does not keep the L² norm hx hv Σ f²; the deviation
#     of the norm is of order τ² and stays bounded. Checks: both log₂ ratios of the maximal
#     relative deviation of the L² norm between successive steps lie in [1.8, 2.2]; the
#     deviation is bounded, its maximum over t > 10 at most 1.5 times its maximum over t ≤ 10,
#     which fails a linear drift of the finest run only once the drift reaches about 2.1 times
#     its maximal deviation at t = 20; the energy H and the mass drift by at most 100 times the
#     solve tolerance `tol` of the method, relative.
#  3. Reversibility of `ParityMidpoint` on the same grid, from the state of 2. plus the odd part
#     0.05 v sin(x/2) e^{-v²/2}/√(2π), so that f⁻ ≠ 0: a step of τ = 0.1, then a step of -τ,
#     written as the reflection R: f⁻ ↦ -f⁻, a step of +τ and R again, since the constructor
#     takes no backward time span, returns the initial state to 1e-10, relative.
#
# Negative controls, each a `@test` of this script: (a) the first-order Lie composition of the
# same two substeps of `ParitySplitting` gives log₂ ratios that are not both in [1.8, 2.2], and
# both in [0.8, 1.2]; (b) the field errors of the sweep measured against its coarsest run do not
# fall strictly; (c) two forward steps of `ParityMidpoint` miss the initial state by more than
# 1e-4 + 1e-10, relative; (d) the recorded L² deviations of the finest run plus a linear drift
# that reaches `DRIFT_MULTIPLE` times their maximum at the final time fail the boundedness check.
#
# The sweep and the backward-error runs are in Float64. The sweep at N = 24, the parity run at
# 4τ and the midpoint step pair run once more in Float32, which checks the element type of each
# state and of each invariant.
#
# The parity runs call the steps of `run!` (`_parity_step`, its two substeps, and
# `_grid_parity_midpoint_step`) on the constructed methods directly: `run!` writes every state to
# an HDF5 file, and neither the Lie composition nor the reflected step is a method of its own.
#
# Run from the repository root:
#
#   julia --startup-file=no --project=scripts scripts/coadjoint_ehrenfest_bea_benchmarks.jl \
#       [--results-dir dir]
#
# It writes no file unless it gets `--results-dir`; it then writes the measured numbers to
# `coadjoint_ehrenfest_bea_benchmarks.toml` in that directory. It takes no `--runs-dir`, because
# it keeps no run data beside that record.

using LinearAlgebra: dot, norm
using PoissonSolvers: FFTWBasis, Potential, solve
using Printf: @printf
using Test
using TOML
using VlasovMethods
using VlasovMethods: _grid_parity_midpoint_step, _parity_fminus_step, _parity_fplus_step,
                     _parity_step

# the sweep: domain length, velocity half-width, Landau amplitude and wavenumber, step, final
# time, the sizes, the reference size and the end of the pre-Ehrenfest window
const SWEEP = (L = 4π, V = 6.0, α = 0.45, k0 = 0.5, τ = 0.1, final_time = 16.0,
    Ns = [24, 48, 72, 96], N_ref = 128, pre_time = 4.0)
# the evaluation grids of the field and of the Wigner function
const XS = [(j - 1) * SWEEP.L / 32 for j in 1:32]
const VS = [-6 + (j - 1 / 2) * 12 / 48 for j in 1:48]
# the backward-error runs: final time and the finest step
const BEA = (final_time = 20.0, τ = 0.025)
# the reversibility check: the step and the odd amplitude β of the initial state
const MIDPOINT = (τ = 0.1, β = 0.05)

const INVARIANT_TOL = 1e-10
const ORDER_WINDOW = (1.8, 2.2)
const FIRST_ORDER_WINDOW = (0.8, 1.2)
const BOUND_FACTOR = 1.5
const DRIFT_MULTIPLE = 3
const SOLVE_FACTOR = 100
const REVERSIBILITY_TOL = 1e-10
const CONTROL_MARGIN = 1e-4

"The results directory of the command line `args`: `nothing`, or the value of `--results-dir`."
function results_dir(args)
    isempty(args) && return nothing
    length(args) == 2 && args[1] == "--results-dir" && !startswith(args[2], "--") ||
        throw(ArgumentError("this script takes no argument or `--results-dir dir`; got $args"))
    return args[2]
end

# ---------------------------------------------------------------------------------------------
# 1. The post-Ehrenfest sweep
# ---------------------------------------------------------------------------------------------

landau(T) = (x, v) -> (1 + T(SWEEP.α) * cos(T(SWEEP.k0) * x)) * exp(-v^2 / 2) / sqrt(T(2π))

# The Fourier coefficients of the electric field E = -∂ₓϕ of `d`, with -∂ₓ²ϕ = ρ - ρ̄ and
# ρ = Σₐ Λₐ |U_{ja}|² / hx, the density of `coadjoint_invariants`. The Nyquist mode is dropped:
# the derivative of its cosine vanishes at the nodes, so the grid does not determine it.
function field_coefficients(d::CoadjointOrbitDistribution{T}) where {T}
    b = d.basis
    ρ = vec(sum(d.Λ' .* abs2.(d.U); dims = 2)) ./ b.hx
    ρ_hat = [sum(ρ[j] * cis(-b.k[m] * (b.x[j] - b.domain[1])) for j in 1:(b.N))
             for m in 1:(b.N)]
    E_hat = (-im .* b.k .* b.G_hat .* ρ_hat) ./ b.N
    E_hat[b.N ÷ 2 + 1] = zero(Complex{T})
    return E_hat
end

# the trigonometric interpolant of the coefficients `c` on the basis `b` at the points `xs`
function field_at(c, b, xs)
    return [real(sum(c[m] * cis(b.k[m] * (x - b.domain[1])) for m in 1:(b.N))) for x in xs]
end

# The run of the sweep at size `N` in `T`: the final distribution, the sample times, the field
# at `XS` at each sample time (one column each, every fourth step), the maximal relative drifts
# of the mass and of the purity Casimir, and the invariants at the final time.
function sweep_run(T, N)
    L, V = T(SWEEP.L), T(SWEEP.V)
    basis = CoadjointFourierBasis(L, N; hbar = coadjoint_hbar(L, V, N))
    d = CoadjointOrbitDistribution(basis, landau(T))
    method = CoadjointSplitting(4)
    workspace = CoadjointWorkspace(d)
    nsteps = round(Int, SWEEP.final_time / SWEEP.τ)
    xs = T.(XS)
    times = T[]
    fields = Vector{T}[]
    inv0 = coadjoint_invariants(d)
    mass_drift = zero(T)
    casimir_drift = zero(T)
    invariants = inv0
    for n in 0:nsteps
        if n % 4 == 0
            push!(times, n * T(SWEEP.τ))
            push!(fields, field_at(field_coefficients(d), basis, xs))
        end
        n == nsteps && break
        coadjoint_step!(d, method, workspace, T(SWEEP.τ))
        invariants = coadjoint_invariants(d)
        mass_drift = max(mass_drift, abs(invariants.mass - inv0.mass) / inv0.mass)
        casimir_drift = max(casimir_drift,
            abs(invariants.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir)
    end
    return (;
        d, times, fields = reduce(hcat, fields), mass_drift, casimir_drift, invariants)
end

# the relative L² errors of the fields of `runs` against those of `ref` over the samples `cols`
function field_errors(runs, ref, cols)
    E_ref = ref.fields[:, cols]
    return [norm(r.fields[:, cols] .- E_ref) / norm(E_ref) for r in runs]
end

strictly_falling(e) = all(diff(e) .< 0)

# ---------------------------------------------------------------------------------------------
# 2. and 3. The parity methods on the grid model
# ---------------------------------------------------------------------------------------------

# The grid model on x ∈ [0, 4π) with 16 nodes and v ∈ [-7.5, 7.5] with 32 nodes, at
# f = (1 + 0.2 cos(x/2) + β v sin(x/2)) e^{-v²/2}/√(2π), whose odd part in v is the β term.
function grid_model(T; β = 0)
    xd = (zero(T), T(4π))
    dist = GridDistribution(zeros(T, 16, 32), xd, (-T(7.5), T(7.5)))
    dist.values .= (1 .+ T(0.2) .* cos.(dist.x ./ 2) .+
                    T(β) .* dist.v' .* sin.(dist.x ./ 2)) .*
                   exp.(-dist.v' .^ 2 ./ 2) ./ sqrt(T(2π))
    return VlasovPoisson(dist, Potential(FFTWBasis(xd, 16)))
end

# H = hx hv Σ f v²/2 + (hx/2) ρᵀϕ, with ϕ the backend's field for ρ = hv Σⱼ f
function energy(model, F)
    dist = model.distribution
    hx, hv = step(dist.x), step(dist.v)
    ρ = hv .* vec(sum(F; dims = 2))
    return hx * hv * sum(F .* (dist.v' .^ 2 ./ 2)) +
           (hx / 2) * dot(ρ, solve(model.potential.solver, ρ))
end

mass(model, F) = step(model.distribution.x) * step(model.distribution.v) * sum(F)
l2norm(model, F) = step(model.distribution.x) * step(model.distribution.v) * sum(abs2, F)

# the Strang step of `ParitySplitting`: half step of f⁻, midpoint step of f⁺, half step of f⁻
strang_step(m, kinetic, F0, fp, fm, τ) = _parity_step(m, kinetic, F0, fp, fm, τ)

# The Lie composition of the same substeps: a full step of f⁻, as `_parity_fminus_step`
# advances f⁻ by half its step argument, then the midpoint step of f⁺.
function lie_step(m, kinetic, F0, fp, fm, τ)
    fm = _parity_fminus_step(m, kinetic, F0, fp, fm, 2τ)
    fp = _parity_fplus_step(m, kinetic, F0, fp, fm, τ)
    return fp, fm
end

# The run of `ParitySplitting` with the step `τ` to `BEA.final_time` in `T`, advanced by
# `stepper`: the relative deviation of the L² norm at each of the n + 1 times, the maximal
# relative drifts of the energy and of the mass, the solve tolerance and the final state.
function parity_run(T, τ, stepper)
    model = grid_model(T)
    method = ParitySplitting(model, (zero(T), T(BEA.final_time)), T(τ))
    nx, nv = size(method.initial)
    kinetic = repeat(collect(model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(method.background; inner = nx)
    fp, fm = vec.(parity_split(method.initial, method.background))
    C0 = l2norm(model, method.initial)
    H0 = energy(model, method.initial)
    M0 = mass(model, method.initial)
    nsteps = round(Int, BEA.final_time / τ)
    deviation = zeros(T, nsteps + 1)
    energy_drift = zero(T)
    mass_drift = zero(T)
    F = method.initial
    for n in 1:nsteps
        fp, fm = stepper(method, kinetic, F0, fp, fm, T(τ))
        F = reshape(F0 .+ fp .+ fm, nx, nv)
        deviation[n + 1] = abs(l2norm(model, F) - C0) / C0
        energy_drift = max(energy_drift, abs(energy(model, F) - H0) / abs(H0))
        mass_drift = max(mass_drift, abs(mass(model, F) - M0) / M0)
    end
    return (; deviation, energy_drift, mass_drift, tol = method.tol, F)
end

# the log₂ ratios of the maximal deviations of runs with the steps τ, 2τ, 4τ
function orders(runs)
    [log2(maximum(runs[i + 1].deviation) / maximum(runs[i].deviation)) for i in 1:2]
end

in_window(p) = ORDER_WINDOW[1] ≤ p ≤ ORDER_WINDOW[2]

# the maxima of the deviation `dev` over the first half of the run, t ≤ t₁/2 for the final time
# t₁, and over the second, t > t₁/2
function halves(dev)
    k = (length(dev) - 1) ÷ 2 + 1
    return maximum(dev[1:k]), maximum(dev[(k + 1):end])
end

# whether the maximum of `dev` over the second half is at most `factor` times that over the first
function bounded(dev; factor = BOUND_FACTOR)
    first, second = halves(dev)
    return second ≤ factor * first
end

# `dev` plus the linear drift, zero at t = 0 and `DRIFT_MULTIPLE * maximum(dev)` at the end
function drifted(dev)
    n = length(dev) - 1
    return dev .+ (DRIFT_MULTIPLE * maximum(dev)) .* (0:n) ./ n
end

# The relative distance from the initial state of the grid model with the odd amplitude
# `MIDPOINT.β` of a step of `ParityMidpoint` with the step τ = `MIDPOINT.τ` followed by a second
# step: the step of -τ, as R ∘ step(+τ) ∘ R with R: (f⁺, f⁻) ↦ (f⁺, -f⁻), when `reversed`, and a
# second step of +τ otherwise.
function midpoint_roundtrip(T; reversed = true)
    τ = MIDPOINT.τ
    model = grid_model(T; MIDPOINT.β)
    method = ParityMidpoint(model, (zero(T), T(τ)), T(τ))
    nx = size(method.initial, 1)
    kinetic = repeat(collect(T, model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(permutedims(method.background), nx, 1)
    fp, fm = parity_split(method.initial, method.background)
    fp, fm = _grid_parity_midpoint_step(method, kinetic, F0, fp, fm, T(τ))
    if reversed
        fp, fm = _grid_parity_midpoint_step(method, kinetic, F0, fp, -fm, T(τ))
        fm = -fm
    else
        fp, fm = _grid_parity_midpoint_step(method, kinetic, F0, fp, fm, T(τ))
    end
    F = parity_merge(method.background, fp, fm)
    return (; error = norm(F .- method.initial) / norm(method.initial), F)
end

# ---------------------------------------------------------------------------------------------
# The checks
# ---------------------------------------------------------------------------------------------

function main(args)
    dir = results_dir(args)
    record = Dict{String, Any}()

    @testset "coadjoint post-Ehrenfest and parity backward-error benchmarks" begin
        @testset "the predicates of the checks" begin
            @test strictly_falling([3.0, 2.0, 1.0])
            @test !strictly_falling([3.0, 1.0, 2.0])
            @test !strictly_falling([2.0, 2.0, 1.0])
            @test in_window(2.0)
            @test !in_window(1.79) && !in_window(2.21)
            @test halves([0.0, 1.0, 2.0, 3.0, 4.0]) == (2.0, 4.0)
            @test bounded([0.0, 2.0, 1.0, 3.0, 1.0])
            @test !bounded([0.0, 2.0, 1.0, 3.1, 1.0])
            @test drifted([0.0, 2.0, 1.0]) ==
                  [0.0, 2.0 + DRIFT_MULTIPLE, 1.0 + 2 * DRIFT_MULTIPLE]
            @test results_dir(String[]) === nothing
            @test results_dir(["--results-dir", "out"]) == "out"
            @test_throws r"^ArgumentError: this script takes no argument" results_dir(["out"])
            @test_throws r"^ArgumentError: this script takes no argument" results_dir([
                "--results-dir", "--x"])
            @test_throws r"^ArgumentError: this script takes no argument" results_dir([
                "--runs-dir", "out"])
        end

        @testset "post-Ehrenfest sweep, Float64" begin
            ref = sweep_run(Float64, SWEEP.N_ref)
            runs = [sweep_run(Float64, N) for N in SWEEP.Ns]
            pre = findall(<=(SWEEP.pre_time), ref.times)
            errors = field_errors(runs, ref, pre)
            W_ref = wigner_distribution(ref.d, XS, VS)
            wigner_errors = [norm(wigner_distribution(r.d, XS, VS) .- W_ref) / norm(W_ref)
                             for r in runs]
            @test strictly_falling(errors)
            @test wigner_errors[end] < wigner_errors[1]
            for r in (runs..., ref)
                @test r.mass_drift ≤ INVARIANT_TOL
                @test r.casimir_drift ≤ INVARIANT_TOL
            end

            # control (b): the coarsest run as the reference
            coarse_errors = field_errors(runs, runs[1], pre)
            @test !strictly_falling(coarse_errors)

            for (N, r, e, w) in zip(SWEEP.Ns, runs, errors, wigner_errors)
                @printf("sweep N = %3d  ħ = %.4f  rank %3d  ", N, r.d.basis.hbar,
                    size(r.d.U, 2))
                @printf("field error t ≤ %.0f: %.3e  Wigner error t = %.0f: %.3e  ",
                    SWEEP.pre_time, e, SWEEP.final_time, w)
                @printf("mass drift %.1e  Casimir drift %.1e\n", r.mass_drift,
                    r.casimir_drift)
            end
            record["sweep"] = Dict("N" => SWEEP.Ns, "N_ref" => SWEEP.N_ref,
                "hbar" => [r.d.basis.hbar for r in runs],
                "rank" => [size(r.d.U, 2) for r in runs],
                "field_error_pre_ehrenfest" => errors,
                "wigner_error_final" => wigner_errors,
                "mass_drift" => [r.mass_drift for r in runs],
                "casimir_drift" => [r.casimir_drift for r in runs],
                "field_error_against_coarsest" => coarse_errors)
        end

        @testset "ParitySplitting backward error, Float64" begin
            steps = BEA.τ .* (1, 2, 4)
            runs = [parity_run(Float64, τ, strang_step) for τ in steps]
            p = orders(runs)
            @test all(in_window, p)
            for r in runs
                @test bounded(r.deviation)
                @test r.energy_drift ≤ SOLVE_FACTOR * r.tol
                @test r.mass_drift ≤ SOLVE_FACTOR * r.tol
            end

            # control (a): the Lie composition of the same substeps
            lie = [parity_run(Float64, τ, lie_step) for τ in steps]
            p_lie = orders(lie)
            @test !all(in_window, p_lie)
            @test all(p -> FIRST_ORDER_WINDOW[1] ≤ p ≤ FIRST_ORDER_WINDOW[2], p_lie)

            # control (d): the deviations of the finest run with a linear drift
            @test !bounded(drifted(runs[1].deviation))

            for (τ, r) in zip(steps, runs)
                first, second = halves(r.deviation)
                @printf("parity τ = %.3f  max L² deviation %.3e  ", τ, maximum(r.deviation))
                @printf("(first half %.3e, second half %.3e)  ", first, second)
                @printf("energy drift %.1e  mass drift %.1e\n", r.energy_drift,
                    r.mass_drift)
            end
            @printf("parity orders %.3f %.3f  Lie orders %.3f %.3f\n", p..., p_lie...)
            record["parity_splitting"] = Dict("tau" => collect(steps),
                "max_l2_deviation" => [maximum(r.deviation) for r in runs],
                "order" => p, "lie_order" => p_lie,
                "second_over_first_half" => [/(reverse(halves(r.deviation))...)
                 for r in runs],
                "drifted_second_over_first_half" =>
                    /(reverse(halves(drifted(runs[1].deviation)))...),
                "energy_drift" => [r.energy_drift for r in runs],
                "mass_drift" => [r.mass_drift for r in runs], "tol" => runs[1].tol)
        end

        @testset "ParityMidpoint reversibility, Float64" begin
            back = midpoint_roundtrip(Float64)
            @test back.error ≤ REVERSIBILITY_TOL
            # control (c): a second forward step in place of the reversed one
            forward = midpoint_roundtrip(Float64; reversed = false)
            @test forward.error > REVERSIBILITY_TOL + CONTROL_MARGIN
            @printf("midpoint τ = %.2f  β = %.2f  reversed %.2e  forward twice %.2e\n",
                MIDPOINT.τ, MIDPOINT.β, back.error, forward.error)
            record["parity_midpoint"] = Dict("tau" => MIDPOINT.τ, "beta" => MIDPOINT.β,
                "reversed_error" => back.error, "forward_twice_error" => forward.error)
        end

        @testset "element types, Float32" begin
            r = sweep_run(Float32, SWEEP.Ns[1])
            @test eltype(r.d.U) === ComplexF32
            @test eltype(r.d.Λ) === Float32
            @test eltype(r.fields) === Float32
            for value in values(r.invariants)
                @test value isa Float32
            end
            @test r.mass_drift isa Float32
            @test r.casimir_drift isa Float32
            @test wigner_distribution(r.d, XS, VS) isa Matrix{Float32}

            p = parity_run(Float32, 4 * BEA.τ, strang_step)
            @test eltype(p.F) === Float32
            @test eltype(p.deviation) === Float32
            @test p.energy_drift isa Float32
            @test p.mass_drift isa Float32
            @test p.tol isa Float32

            m = midpoint_roundtrip(Float32)
            @test eltype(m.F) === Float32
            @test m.error isa Float32
        end
    end

    if dir !== nothing
        mkpath(dir)
        open(joinpath(dir, "coadjoint_ehrenfest_bea_benchmarks.toml"), "w") do io
            TOML.print(io, record)
        end
    end
    return record
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
