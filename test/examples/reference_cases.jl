# The 2D reference cases of the Landau collision methods: the seeded bi-Maxwellian, double
# Maxwellian and BKW profile of `src/examples/`, the two closed forms that
# `scripts/reference_forms.jl` derives from the moment equations, and the isotropisation rate that
# the particle-pair scheme of `γ = 0` reproduces on a mesh of 16 × 16 quadratic cells.
#
# Every standard error is the Gaussian one — `σ/√N` for a mean, `σ²√(2/N)` for a variance
# and `σ₁σ₂/√N` for a covariance — and every bound on a sampled deviation is four of them; the
# fourth moment's bound is four of the standard error that the sample itself gives.
#
# The rate test draws its sample with `StableRNG` and not through `AnisotropicBiMaxwellian`, whose
# `seed` streams `MersenneTwister`: the rate of 1600 particles carries the anisotropy of its own
# sample, so the 5 % clamp on the rate below is a statement about this fixed sample. `StableRNGs` is
# a test-only dependency, so the package cannot draw this sample, and the type's own sample is
# checked by "the sample's moments" below.

using OffsetArrays: OffsetArray
using ParticleMethods: ParticleList
using Random: randn
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature,
                     TensorProductBasis, TensorProductQuadrature
using StableRNGs: StableRNG
using Test
using VlasovMethods

# The functions of the two derivations: `moment_rate` and the BKW profile, whose closed forms this
# file compares against its own.
include(joinpath(@__DIR__, "..", "..", "scripts", "reference_forms.jl"))

"The number of particles of a sampling test, at which a mean's standard error is `σ/316`."
const NPARTICLES = 100_000

"The seed of every sample this file draws."
const SEED = 20261107

# The first and second moments of the particles `v` (2 × N) with the weights `w`:
# `T_ij = Σ_α w_α (v_{i,α} - u_i)(v_{j,α} - u_j) / Σ_α w_α` and `u = Σ_α w_α v_α / Σ_α w_α`.
function moments(v::AbstractMatrix, w::AbstractVector)
    total = sum(w)
    mean = v * w ./ total
    centered = v .- mean
    return (mean = mean,
        T11 = sum(w .* centered[1, :] .^ 2) / total,
        T22 = sum(w .* centered[2, :] .^ 2) / total,
        T12 = sum(w .* centered[1, :] .* centered[2, :]) / total)
end

"The particles of a `ParticleDistribution` of `npart` particles and two velocity components."
function particles(npart)
    return ParticleDistribution(1, 2, npart)
end

function particles(::Type{T}, vdim::Int, npart::Int) where {T}
    vars = (x = 1:1, v = 2:(1 + vdim), z = 1:(1 + vdim), w = (2 + vdim):(2 + vdim))
    return ParticleDistribution(1, vdim, ParticleList(zeros(T, 2 + vdim, npart); variables = vars))
end

# The particle-pair model at the Maxwell molecules `γ = 0` of the particles `v` (2 × N) with the
# weights `w`, on quadratic splines of `ncell × ncell` cells of `[-L, L]²`.
function reference_model(v::AbstractMatrix, w::AbstractVector; ncell, L)
    npart = size(v, 2)
    variables = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    list = ParticleList(zeros(eltype(v), 4, npart); variables)
    dist = ParticleDistribution(1, 2, list)
    dist.particles.v .= v
    dist.particles.w[1, :] .= w
    axis = BSplineBasis(UniformMesh(ncell, -L .. L), 2, Free())
    basis = TensorProductBasis((axis, axis))
    splines = SplineDistribution(1, 2, basis, TensorProductQuadrature(basis),
        zeros(eltype(v), size(basis)...))
    return PairwiseLandau(dist, CollisionEntropy(splines); γ = 0, ν = 1.0)
end

# The rate `-d ln|T₁₁ - T₂₂|/dt` of the anisotropy gap of `model` over `nsteps` steps of `Δt`, as
# the slope of `ln|T₁₁ - T₂₂|` against `t`, with the drift of the trace over the same run.
function fitted_rate(model, Δt, nsteps; abstol = 1e-7)
    w = collect(vec(model.distribution.particles.w))
    first_moment = moments(model.distribution.particles.v, w)
    trace = first_moment.T11 + first_moment.T22
    ts = Float64[0.0]
    gaps = Float64[first_moment.T11 - first_moment.T22]
    for k in 1:nsteps
        discrete_gradient_step!(model, Δt; abstol)
        m = moments(model.distribution.particles.v, w)
        push!(ts, k * Δt)
        push!(gaps, m.T11 - m.T22)
    end
    last_moment = moments(model.distribution.particles.v, w)
    ordinates = log.(abs.(gaps))
    mean_t = sum(ts) / length(ts)
    mean_ln = sum(ordinates) / length(ordinates)
    slope = sum((ts .- mean_t) .* (ordinates .- mean_ln)) / sum((ts .- mean_t) .^ 2)
    return (rate = -slope, trace_drift = abs(last_moment.T11 + last_moment.T22 - trace))
end

# The sample of the rate test: 1600 centred particles of the two variances with equal weights, its
# velocities 2 × npart.
function rate_sample(npart; variance_one = 0.5, variance_two = 0.3, seed = SEED)
    rng = StableRNG(seed)
    v = zeros(2, npart)
    v[1, :] .= sqrt(variance_one) .* randn(rng, npart)
    v[2, :] .= sqrt(variance_two) .* randn(rng, npart)
    return v, fill(1 / npart, npart)
end

@testset "the sample's moments" begin
    variance_one, variance_two = 0.5, 0.3
    npart = NPARTICLES
    dist = particles(npart)
    @test sum(dist.particles.w) == 0
    initialize!(dist, AnisotropicBiMaxwellian(variance_one, variance_two; seed = SEED))
    w = collect(vec(dist.particles.w))
    m = moments(dist.particles.v, w)

    @test all(==(1 / npart), w)
    @test sum(w) ≈ 1
    @test abs(m.mean[1]) ≤ 4 * sqrt(variance_one) / √npart
    @test abs(m.mean[2]) ≤ 4 * sqrt(variance_two) / √npart
    @test abs(m.T11 - variance_one) ≤ 4 * variance_one * √(2 / npart)
    @test abs(m.T22 - variance_two) ≤ 4 * variance_two * √(2 / npart)
    @test abs(m.T12) ≤ 4 * sqrt(variance_one * variance_two) / √npart

    # the seeds `SEED`, 1, 2 and 3: no deviation of any exceeds four standard errors
    for seed in (SEED, 1, 2, 3)
        s = initialize!(particles(npart), AnisotropicBiMaxwellian(variance_one, variance_two; seed))
        ms = moments(s.particles.v, w)
        @test maximum(abs,
            (ms.mean[1] / (sqrt(variance_one) / √npart),
                ms.mean[2] / (sqrt(variance_two) / √npart),
                (ms.T11 - variance_one) / (variance_one * √(2 / npart)),
                (ms.T22 - variance_two) / (variance_two * √(2 / npart)),
                ms.T12 / (sqrt(variance_one * variance_two) / √npart))) ≤ 4
    end

    # the seed holds the sample, and another seed gives another one
    @test initialize!(particles(npart), AnisotropicBiMaxwellian(variance_one, variance_two;
        seed = SEED)).particles.v == dist.particles.v
    @test initialize!(particles(npart), AnisotropicBiMaxwellian(variance_one, variance_two;
        seed = SEED + 1)).particles.v != dist.particles.v

    # weights the distribution already holds are replaced by 1/N
    held = particles(10)
    held.particles.w[1, :] .= 0.1 .* (1:10)
    initialize!(held, AnisotropicBiMaxwellian(variance_one, variance_two; seed = SEED))
    @test all(==(1 / 10), held.particles.w)

    # the control: a sample of the variance 0.35 in place of 0.3 breaks the bound of the second
    # variance, which a sampler of the wrong variance cannot pass
    wrong = initialize!(particles(npart),
        AnisotropicBiMaxwellian(variance_one, 0.35; seed = SEED))
    @test abs(moments(wrong.particles.v, w).T22 - variance_two) >
          4 * variance_two * √(2 / npart)

    # the reference case is two-dimensional
    @test_throws DimensionMismatch initialize!(ParticleDistribution(1, 1, 10),
        AnisotropicBiMaxwellian(variance_one, variance_two))
    @test_throws DimensionMismatch initialize!(ParticleDistribution(1, 3, 10),
        AnisotropicBiMaxwellian(variance_one, variance_two))

    # a variance that is not positive and finite raises an `ArgumentError`: `-0.1`, `0.0`, `NaN`
    # and `Inf` as `σ2²` raise one each, and `NaN` as `σ1²` raises one whose message names `σ1²`
    # and says it must be positive and finite
    @test_throws ArgumentError AnisotropicBiMaxwellian(variance_one, -0.1)
    @test_throws ArgumentError AnisotropicBiMaxwellian(variance_one, 0.0)
    @test_throws ArgumentError AnisotropicBiMaxwellian(variance_one, NaN)
    @test_throws ArgumentError AnisotropicBiMaxwellian(variance_one, Inf)
    @test_throws r"^ArgumentError: σ1² must be positive and finite, got NaN$" AnisotropicBiMaxwellian(
        NaN, variance_two)

    # the two variances may be of different types, and the type parameter is their promotion:
    # `(Float64, Int)` and `(Int, Float64)` give `Float64`, `(Int, Int)` gives `Int`, and each value
    # is converted to that type
    @test AnisotropicBiMaxwellian(variance_one, 1) isa AnisotropicBiMaxwellian{Float64}
    @test AnisotropicBiMaxwellian(1, 2.5) isa AnisotropicBiMaxwellian{Float64}
    @test AnisotropicBiMaxwellian(1, 2) isa AnisotropicBiMaxwellian{Int}
    @test AnisotropicBiMaxwellian(variance_one, 1).variance_two == 1.0
    @test AnisotropicBiMaxwellian(1, 2.5).variance_two == 2.5
    @test AnisotropicBiMaxwellian(1, 2).variance_two == 2
end

@testset "the double Maxwellian's moments" begin
    npart = NPARTICLES
    weights = (0.6, 0.4)
    variances = ((0.5, 0.3), (0.3, 0.5))
    means = ((0.4, 0.0), (-0.4, 0.0))
    # the mixture's exact mean and variances, about that mean
    exact_mean = [sum(weights[c] * means[c][d] for c in 1:2) for d in 1:2]
    exact_variance = [sum(weights[c] * (variances[c][d] + (means[c][d] - exact_mean[d])^2)
                      for c in 1:2) for d in 1:2]

    @test exact_mean[1] ≈ 0.08
    @test exact_mean[2] == 0
    @test exact_variance[1] ≈ 0.5736
    @test exact_variance[2] ≈ 0.38

    dist = initialize!(particles(npart),
        DoubleMaxwellian2D(; weights, variances, means, seed = SEED))
    w = collect(vec(dist.particles.w))
    m = moments(dist.particles.v, w)

    @test sum(w) ≈ 1
    @test abs(m.mean[1] - exact_mean[1]) ≤ 4 * sqrt(exact_variance[1]) / √npart
    @test abs(m.mean[2] - exact_mean[2]) ≤ 4 * sqrt(exact_variance[2]) / √npart
    @test abs(m.T11 - exact_variance[1]) ≤ 4 * exact_variance[1] * √(2 / npart)
    @test abs(m.T22 - exact_variance[2]) ≤ 4 * exact_variance[2] * √(2 / npart)

    # the seeds `SEED`, 1, 2 and 3
    for seed in (SEED, 1, 2, 3)
        s = initialize!(particles(npart), DoubleMaxwellian2D(; weights, variances, means, seed))
        ms = moments(s.particles.v, w)
        @test maximum(abs,
            ((ms.mean[1] - exact_mean[1]) / (sqrt(exact_variance[1]) / √npart),
                (ms.mean[2] - exact_mean[2]) / (sqrt(exact_variance[2]) / √npart),
                (ms.T11 - exact_variance[1]) / (exact_variance[1] * √(2 / npart)),
                (ms.T22 - exact_variance[2]) / (exact_variance[2] * √(2 / npart)))) ≤ 4
    end

    # the seed holds the sample, and another seed gives another one
    @test initialize!(particles(npart),
        DoubleMaxwellian2D(; weights, variances, means,
            seed = SEED)).particles.v == dist.particles.v
    @test initialize!(particles(npart),
        DoubleMaxwellian2D(; weights, variances, means,
            seed = SEED + 1)).particles.v != dist.particles.v

    # the control: the two weights swapped, which moves the mean to -0.08 and breaks the bound of
    # the first component, which a sampler of the wrong weights cannot pass
    swapped = initialize!(particles(npart),
        DoubleMaxwellian2D(; weights = (0.4, 0.6), variances, means, seed = SEED))
    @test abs(moments(swapped.particles.v, w).mean[1] - exact_mean[1]) >
          4 * sqrt(exact_variance[1]) / √npart

    # the mixture is two components, each of one weight, one pair of variances and one pair of
    # means, with non-negative weights that sum to one: three weights, a variance pair of one
    # number, a mean pair of three numbers, a negative variance, a mean that is not finite, weights
    # of (0.6, 0.6) and a negative weight each raise an `ArgumentError`, the mean pair's message
    # gives the two pairs' lengths, and a zero weight is accepted
    @test_throws ArgumentError DoubleMaxwellian2D(; weights = (0.6, 0.6), variances, means)
    @test_throws ArgumentError DoubleMaxwellian2D(; weights = (1.5, -0.5), variances, means)
    @test_throws ArgumentError DoubleMaxwellian2D(; weights = (0.5, 0.3, 0.2), variances, means)
    @test_throws ArgumentError DoubleMaxwellian2D(; weights, variances = (
        (0.5, 0.3), (0.3,)))
    @test_throws r"^ArgumentError: the double Maxwellian is the sum of two components, each of one weight, one pair of variances and one pair of means, and this one has 2 weights, 2 variance pairs of lengths \(2, 2\) and 2 mean pairs of lengths \(3, 2\)$" DoubleMaxwellian2D(;
        weights, variances, means = ((0.4, 0.0, 0.0), (-0.4, 0.0)))
    @test_throws ArgumentError DoubleMaxwellian2D(; weights,
        variances = ((0.5, 0.3), (0.3, -0.5)), means)
    @test_throws ArgumentError DoubleMaxwellian2D(; weights, variances,
        means = ((0.4, 0.0), (NaN, 0.0)))
    @test DoubleMaxwellian2D(; weights = (0.0, 1.0), variances, means) isa
          DoubleMaxwellian2D
end

@testset "the derivation and the moment equations" begin
    npart = NPARTICLES
    # the rate of the parameter of the profile, at the kernel U = 16 A of this package: its central
    # difference in t solves the fourth moment's equation `16 (1 - K) dK/dt = 32 (1 - K)²`
    for t₀ in (0.1, 0.3, 0.6, 0.9)
        K, h = bkw_parameter(t₀), 1e-4
        dK = (bkw_parameter(t₀ + h) - bkw_parameter(t₀ - h)) / (2 * h)
        @test isapprox(16 * (1 - K) * dK, 32 * (1 - K)^2; rtol = 1e-6)
    end

    # the profile's mass, energy and fourth moment, and the equation of its fourth moment, against
    # the moment equations at the four times
    for t₀ in (0.1, 0.3, 0.6, 0.9)
        K = bkw_parameter(t₀)
        squared = v -> v[1]^2 + v[2]^2
        @test isapprox(bkw_moment(K, v -> 1.0), 1.0; rtol = 1e-10)
        @test isapprox(bkw_moment(K, squared), 2.0; rtol = 1e-10)
        @test isapprox(bkw_moment(K, v -> squared(v)^2), 8 * K * (2 - K); rtol = 1e-10)
        @test isapprox(
            moment_rate(v -> (4 * squared(v) * v[1], 4 * squared(v) * v[2]),
                bkw_log_gradient(K), bkw_weight(K), K, K),
            32 * (1 - K)^2;
            rtol = 1e-10)
    end

    # the control: the fourth moment's equation `16 (1 - K) dK/dt` with the paper's decay
    # `exp(-t₀/8)` in place of `dK/dt = exp(-2t₀)`, which the integral of the weak form refuses
    t₀, K = 0.3, bkw_parameter(0.3)
    squared = v -> v[1]^2 + v[2]^2
    fourth_rate = moment_rate(v -> (4 * squared(v) * v[1], 4 * squared(v) * v[2]),
        bkw_log_gradient(K), bkw_weight(K), K, K)
    @test abs(16 * (1 - K) * exp(-t₀ / 8) - fourth_rate) > 1e-3 * abs(fourth_rate)

    # the type's sample of the profile at two times: its two means and variances, and its fourth
    # moment, each within four standard errors
    for t₀ in (0.2, 0.6)
        K = bkw_parameter(t₀)
        dist = initialize!(particles(npart), BKWDistribution(t₀; seed = SEED))
        # the seed holds the sample, and another seed gives another one
        @test initialize!(particles(npart),
            BKWDistribution(t₀; seed = SEED)).particles.v == dist.particles.v
        @test initialize!(particles(npart),
            BKWDistribution(t₀; seed = SEED + 1)).particles.v != dist.particles.v
        w = collect(vec(dist.particles.w))
        m = moments(dist.particles.v, w)
        @test sum(w) ≈ 1
        @test abs(m.mean[1]) ≤ 4 / √npart
        @test abs(m.mean[2]) ≤ 4 / √npart
        @test abs(m.T11 - 1) ≤ 4 * √(2 / npart)
        @test abs(m.T22 - 1) ≤ 4 * √(2 / npart)

        # the fourth moment is the profile's, which the first two moments cannot tell from a
        # Gaussian's
        squared_radius = dist.particles.v[1, :] .^ 2 .+ dist.particles.v[2, :] .^ 2
        fourth = sum(w .* squared_radius .^ 2)
        fourth_error = sqrt(sum((w .* (squared_radius .^ 2 .- fourth)) .^ 2))
        @test abs(fourth - 8 * K * (2 - K)) ≤ 4 * fourth_error

        # the control at t₀ = 0.2, on this sample: a Gaussian of temperature one, whose first two
        # moments are the profile's and whose fourth moment is 8, breaks the bound of the fourth
        # moment
        if t₀ == 0.2
            gaussian = randn(StableRNG(SEED), 2, npart)
            gaussian_radius = gaussian[1, :] .^ 2 .+ gaussian[2, :] .^ 2
            @test abs(sum(w .* gaussian_radius .^ 2) - 8 * K * (2 - K)) > 4 * fourth_error
            @test abs(8 - 8 * K * (2 - K)) > 4 * fourth_error
        end
    end

    # the profile is no distribution at a negative time, where its quadratic factor changes sign,
    # and a time that is not finite is refused as such and not as a negative one
    @test_throws ArgumentError BKWDistribution(-0.1)
    @test_throws r"^ArgumentError: t₀ must be finite, got NaN$" BKWDistribution(NaN)

    # t₀ = 0 is a distribution, whose K is 1/2: the profile vanishes quadratically at the origin
    # and every particle takes the branch weighted by |v|²
    @test BKWDistribution(0.0).time == 0
    @test all(isfinite, initialize!(particles(10), BKWDistribution(0.0)).particles.v)

    # the script's check returns its table, which it does only when every row of the closed forms
    # is within its tolerance and each control row misses, and a flag that `options.jl` does not
    # know raises an `ArgumentError` in either mode
    @test check() isa String
    @test_throws ArgumentError main(["--check", "--bogus"])
    @test_throws ArgumentError main(["--bogus"])

    # the script's own sample of the profile at t₀ = 0.2: each deviation of its first two moments,
    # and of its fourth, within four standard errors
    @test all(r -> abs(r.value) ≤ 4, sample_rows(0.2))
end

@testset "the rate's derivation" begin
    for (T₁, T₂) in ((1.2, 1.0), (1.5, 1.0), (2.0, 1.0), (3.0, 1.0))
        r = rate_checks(T₁, T₂)
        @test isapprox(r.rate₁₁, 4 * (T₂ - T₁); rtol = 1e-10)
        @test isapprox(r.rate₂₂, 4 * (T₁ - T₂); rtol = 1e-10)
        @test isapprox(r.gap, -8 * (T₁ - T₂); rtol = 1e-10)

        # the control: the constant 4 in place of 8 misses by more than 1e-3 relative
        @test abs(-4 * (T₁ - T₂) - r.gap) > 1e-3 * abs(r.gap)
    end
end

@testset "the rate at 16 × 16 cells, and the 8 × 8 control" begin
    v, w = rate_sample(1600)

    # 16 × 16 cells of `[-3, 3]²`, at which the scheme reproduces the closed rate 8
    fine = fitted_rate(reference_model(v, w; ncell = 16, L = 3.0), 1e-5, 30)
    @test abs(fine.rate - 8) ≤ 0.05 * 8
    @test fine.trace_drift ≤ 1e-12

    # the control: 8 × 8 cells of the same domain at the same Δt, which change only the mesh, lose
    # the rate (10.25), outside the clamp of the fine mesh. The rate does not converge as the mesh
    # is refined: K91 of KNOWN_ISSUES.md
    coarse = fitted_rate(reference_model(v, w; ncell = 8, L = 3.0), 1e-5, 30)
    @test abs(coarse.rate - 8) > 0.05 * 8
end

@testset "shifted and rotated AnisotropicBiMaxwellian, $T" for T in (Float64, Float32)
    variance_one, variance_two = T(0.8), T(0.25)
    μ = (T(0.6), T(-0.35))
    θ = T(0.55)
    ex = AnisotropicBiMaxwellian(
        variance_one, variance_two; mean = μ, angle = θ, seed = SEED)
    @test ex isa AnisotropicBiMaxwellian{T}
    @test ex.mean == μ
    @test ex.angle == θ

    # Exact rotated covariance R(θ) diag(σ1², σ2²) R(θ)ᵀ
    s, c = sincos(θ)
    T11_ex = variance_one * c^2 + variance_two * s^2
    T22_ex = variance_one * s^2 + variance_two * c^2
    T12_ex = T(0.5) * (variance_one - variance_two) * sin(T(2) * θ)
    @test abs(T12_ex) > T(0.2)

    dist = initialize!(particles(T, 2, NPARTICLES), ex)
    m = velocity_moments(dist)
    @test m.mass isa T && m.T12 isa T
    @test abs(m.mean_velocity[1] - μ[1]) ≤ T(4) * sqrt(T11_ex / T(NPARTICLES))
    @test abs(m.mean_velocity[2] - μ[2]) ≤ T(4) * sqrt(T22_ex / T(NPARTICLES))
    @test abs(m.T11 - T11_ex) ≤ T(4) * T11_ex * sqrt(T(2) / T(NPARTICLES))
    @test abs(m.T22 - T22_ex) ≤ T(4) * T22_ex * sqrt(T(2) / T(NPARTICLES))
    @test abs(m.T12 - T12_ex) ≤ T(4) * sqrt((T11_ex * T22_ex + T12_ex^2) / T(NPARTICLES))
    # Control: an unrotated sample (T12 = 0) fails the off-diagonal covariance bound
    @test abs(zero(T) - T12_ex) > T(4) * sqrt((T11_ex * T22_ex + T12_ex^2) / T(NPARTICLES))

    # Analytical density matches exact rotated moments on 2D spline projection
    ax = BSplineBasis(UniformMesh(24, T(-6) .. T(6)), 3, Free())
    B = TensorProductBasis((ax, ax))
    sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    initialize!(sdist, ex)
    ms = velocity_moments(sdist)
    tol_rot = T === Float64 ? 1e-6 : 3e-4
    @test isapprox(ms.mass, one(T); rtol = tol_rot)
    @test isapprox(ms.mean_velocity[1], μ[1]; rtol = tol_rot)
    @test isapprox(ms.mean_velocity[2], μ[2]; rtol = tol_rot)
    @test isapprox(ms.T11, T11_ex; rtol = tol_rot)
    @test isapprox(ms.T22, T22_ex; rtol = tol_rot)
    @test isapprox(ms.T12, T12_ex; rtol = tol_rot)

    # OffsetArray mean and velocity work cleanly; non-Real mean/angle/velocity throw ArgumentError
    off_m = OffsetArray(T[μ[1], μ[2]], 0:1)
    ex_off = AnisotropicBiMaxwellian(variance_one, variance_two; mean = off_m, angle = θ)
    @test ex_off.mean == μ
    off_v = OffsetArray(T[0.3, -0.4], 0:1)
    @test isapprox(
        VlasovMethods.density(ex, off_v), VlasovMethods.density(ex, (T(0.3), T(-0.4)));
        rtol = 8 * eps(T))
    @test_throws r"^ArgumentError: density for AnisotropicBiMaxwellian requires a 2-component Tuple or AbstractVector" VlasovMethods.density(
        ex, "ab")

    # Extreme variances avoid sqrt(s1 * s2) overflow
    if T === Float32
        ex_huge = AnisotropicBiMaxwellian(1.0f20, 1.0f20)
        d_huge = VlasovMethods.density(ex_huge, (0.0f0, 0.0f0))
        @test d_huge isa Float32 && isfinite(d_huge) && d_huge > 0.0f0
        @test isapprox(d_huge, Float32(1 / (2π * 1e20)); rtol = 1.0f-5)

        dm_huge = DoubleMaxwellian2D(; weights = (0.5f0, 0.5f0),
            variances = ((1.0f20, 1.0f20), (1.0f20, 1.0f20)),
            means = ((0.0f0, 0.0f0), (0.0f0, 0.0f0)))
        d_dm = VlasovMethods.density(dm_huge, (0.0f0, 0.0f0))
        @test d_dm isa Float32 && isfinite(d_dm) && d_dm > 0.0f0
        @test isapprox(d_dm, Float32(1 / (2π * 1e20)); rtol = 1.0f-5)
    end

    # Scale-matrix and log-fallback probes across extreme variances (including non-power-of-2 factors)
    for sc in (
        nextfloat(zero(T)), T(3) * nextfloat(zero(T)),
        floatmin(T), T(3) * floatmin(T),
        T(3e-8), T(3), T(3e8),
        floatmax(T) / T(3), floatmax(T) / T(2))
        ex_sc = AnisotropicBiMaxwellian(sc, sc; angle = T(0.55))
        d_sc0 = VlasovMethods.density(ex_sc, (zero(T), zero(T)))
        bf_sc0 = inv(2 * big(π) * big(sc))
        @test d_sc0 isa T
        if isinf(T(bf_sc0))
            @test isinf(d_sc0) && d_sc0 > zero(T)
        elseif T(bf_sc0) < floatmin(T)
            @test abs(d_sc0 - T(bf_sc0)) ≤ T(4) * nextfloat(zero(T))
        else
            @test isapprox(d_sc0, T(bf_sc0); rtol = T === Float64 ? 1e-12 : 1.0f-5)
        end

        σ_sc = sqrt(sc)
        v_sc = (T(1.5) * σ_sc, T(0.5) * σ_sc)
        d_sc1 = VlasovMethods.density(ex_sc, v_sc)
        bf_sc1 = VlasovMethods.density(
            AnisotropicBiMaxwellian(big(sc), big(sc); angle = big(T(0.55))), big.(v_sc))
        @test d_sc1 isa T
        if isinf(T(bf_sc1))
            @test isinf(d_sc1) && d_sc1 > zero(T)
        elseif T(bf_sc1) < floatmin(T)
            @test abs(d_sc1 - T(bf_sc1)) ≤ T(4) * nextfloat(zero(T))
        else
            @test isapprox(d_sc1, T(bf_sc1); rtol = T === Float64 ? 1e-12 : 1.0f-5)
        end
    end

    # Normal-scale tail outputs where exp(-u^2/2) underflows below floatmin(T) or 1/(2π σ1 σ2) overflows
    if T === Float32
        ex_sub1 = AnisotropicBiMaxwellian(1.0f-38, 1.0f-38)
        v_sub1 = (1.43f-18, 0.0f0)
        bf_sub1 = VlasovMethods.density(
            AnisotropicBiMaxwellian(big(1.0f-38), big(1.0f-38)), big.(v_sub1))
        d_sub1 = VlasovMethods.density(ex_sub1, v_sub1)
        @test d_sub1 isa Float32 && d_sub1 > 0.0f0 &&
              isapprox(d_sub1, Float32(bf_sub1); rtol = 1.0f-5)

        s_min32 = nextfloat(0.0f0)
        ex_sub2 = AnisotropicBiMaxwellian(s_min32, s_min32)
        v_sub2 = (14.3f0 * sqrt(s_min32), 0.0f0)
        bf_sub2 = VlasovMethods.density(
            AnisotropicBiMaxwellian(big(s_min32), big(s_min32)), big.(v_sub2))
        d_sub2 = VlasovMethods.density(ex_sub2, v_sub2)
        @test d_sub2 isa Float32 && d_sub2 > 0.0f0 &&
              isapprox(d_sub2, Float32(bf_sub2); rtol = 1.0f-5)

        v_ovf32 = (6.8f0 * sqrt(s_min32), 0.0f0)
        bf_ovf32 = VlasovMethods.density(
            AnisotropicBiMaxwellian(big(s_min32), big(s_min32)), big.(v_ovf32))
        d_ovf32 = VlasovMethods.density(ex_sub2, v_ovf32)
        @test d_ovf32 isa Float32 && isfinite(d_ovf32) && d_ovf32 > 0.0f0 &&
              isapprox(d_ovf32, Float32(bf_ovf32); rtol = 1.0f-5)
    else
        ex_sub64 = AnisotropicBiMaxwellian(1.0e-308, 1.0e-308)
        v_sub64 = (3.865e-153, 0.0)
        bf_sub64 = VlasovMethods.density(
            AnisotropicBiMaxwellian(big(1.0e-308), big(1.0e-308)), big.(v_sub64))
        d_sub64 = VlasovMethods.density(ex_sub64, v_sub64)
        @test d_sub64 isa Float64 && d_sub64 > 0.0 &&
              isapprox(d_sub64, Float64(bf_sub64); rtol = 1e-12)

        s_min64 = nextfloat(0.0)
        ex_ovf64 = AnisotropicBiMaxwellian(s_min64, s_min64)
        v_ovf64 = (10.0 * sqrt(s_min64), 0.0)
        bf_ovf64 = VlasovMethods.density(
            AnisotropicBiMaxwellian(big(s_min64), big(s_min64)), big.(v_ovf64))
        d_ovf64 = VlasovMethods.density(ex_ovf64, v_ovf64)
        @test d_ovf64 isa Float64 && isfinite(d_ovf64) && d_ovf64 > 0.0 &&
              isapprox(d_ovf64, Float64(bf_ovf64); rtol = 1e-12)
    end

    # Overflowing v - mean returns exact zero without 0 * Inf = NaN in sincos rotation;
    # mixed Inf and NaN velocity components propagate NaN
    v_ext = T === Float64 ? 1.0e308 : 2.0f38
    ex_far = AnisotropicBiMaxwellian(one(T), one(T); mean = (-v_ext, zero(T)))
    @test isfinite(VlasovMethods.density(ex, (zero(T), zero(T))))
    @test VlasovMethods.density(ex_far, (v_ext, zero(T))) === zero(T)
    @test isnan(VlasovMethods.density(ex_far, (T(NaN), zero(T))))
    @test VlasovMethods.density(ex_far, (T(Inf), zero(T))) === zero(T)
    @test VlasovMethods.density(ex, (T(Inf), T(Inf))) === zero(T)
    @test VlasovMethods.density(ex, (T(Inf), -T(Inf))) === zero(T)
    @test isnan(VlasovMethods.density(ex_far, (T(Inf), T(NaN))))
    @test isnan(VlasovMethods.density(ex_far, (T(NaN), T(Inf))))

    # Invalid mean and angle refusals
    @test_throws r"^ArgumentError: mean must have 2 components" AnisotropicBiMaxwellian(
        variance_one, variance_two; mean = (zero(T),))
    @test_throws r"^ArgumentError: mean must be a 2-component Tuple or AbstractVector" AnisotropicBiMaxwellian(
        variance_one, variance_two; mean = "ab")
    @test_throws r"^ArgumentError: mean\[1\] must be finite" AnisotropicBiMaxwellian(
        variance_one, variance_two; mean = (T(NaN), zero(T)))
    @test_throws r"^ArgumentError: mean\[2\] must be finite" AnisotropicBiMaxwellian(
        variance_one, variance_two; mean = (zero(T), T(Inf)))
    @test_throws r"^ArgumentError: angle must be finite" AnisotropicBiMaxwellian(
        variance_one, variance_two; angle = T(NaN))
    @test_throws r"^ArgumentError: angle must be finite" AnisotropicBiMaxwellian(
        variance_one, variance_two; angle = -T(Inf))
    @test_throws r"^ArgumentError: angle must be finite" AnisotropicBiMaxwellian(
        variance_one, variance_two; angle = 1 + 0im)
end

@testset "SkewedBimodal, $T" for T in (Float64, Float32)
    ex = SkewedBimodal((T(0.7), T(0.3)), (T(-0.8), T(1.8)), (T(0.55), T(0.75)); seed = SEED)
    @test ex isa SkewedBimodal{2, T}
    # Default constructor builds the canonical Float64 benchmark
    if T === Float64
        ex_def = SkewedBimodal()
        @test ex_def.weights == (0.7, 0.3)
        @test ex_def.means == (-0.8, 1.8)
        @test ex_def.variances == (0.55, 0.75)
    end

    # Analytical moments of the Gaussian mixture
    w1, w2 = ex.weights
    μ1, μ2 = ex.means
    σ1², σ2² = ex.variances
    u_ex = w1 * μ1 + w2 * μ2
    T_ex = w1 * (σ1² + (μ1 - u_ex)^2) + w2 * (σ2² + (μ2 - u_ex)^2)
    κ3_ex = w1 * (T(3) * σ1² * (μ1 - u_ex) + (μ1 - u_ex)^3) +
            w2 * (T(3) * σ2² * (μ2 - u_ex) + (μ2 - u_ex)^3)
    M4_ex = w1 * (T(3) * σ1²^2 + T(6) * σ1² * (μ1 - u_ex)^2 + (μ1 - u_ex)^4) +
            w2 * (T(3) * σ2²^2 + T(6) * σ2² * (μ2 - u_ex)^2 + (μ2 - u_ex)^4)
    κ4_ex = M4_ex - T(3) * T_ex^2
    @test abs(κ3_ex) > T(0.5)
    @test abs(κ4_ex) > T(0.5)

    # Density integrates to 1 and matches exact moments and mehler_density at t = 0
    b = BSplineBasis(UniformMesh(48, T(-8) .. T(8)), 3, Free())
    s1 = SplineDistribution(1, 1, b, SplineQuadrature(b), zeros(T, nbasis(b)))
    initialize!(s1, ex)
    ms = velocity_moments(s1)
    tol = T === Float64 ? 1e-7 : 2e-4
    @test isapprox(ms.mass, one(T); rtol = tol)
    @test isapprox(ms.mean_velocity, u_ex; rtol = tol)
    @test isapprox(ms.temperature, T_ex; rtol = tol)
    @test isapprox(ms.kappa3, κ3_ex; rtol = tol)
    @test isapprox(ms.kappa4, κ4_ex; rtol = tol)
    @test isapprox(
        VlasovMethods.density(ex, T(0.35)), mehler_density(ex, T(0.35), zero(T));
        rtol = 8 * eps(T))

    # Particle sampling matches analytical moments within 4 standard errors and is reproducible
    pdist = particles(T, 1, NPARTICLES)
    initialize!(pdist, ex)
    mp = velocity_moments(pdist)
    @test mp.mass isa T && mp.kappa3 isa T
    @test isapprox(mp.mass, one(T); rtol = T === Float64 ? 1e-12 : 1e-5)
    @test abs(mp.mean_velocity - u_ex) ≤ T(4) * sqrt(T_ex / T(NPARTICLES))
    @test abs(mp.temperature - T_ex) ≤ T(4) * sqrt(M4_ex / T(NPARTICLES))
    @test abs(mp.kappa3 - κ3_ex) ≤ T(0.15)

    pdist2 = initialize!(particles(T, 1, 100), ex)
    @test pdist2.particles.v ==
          initialize!(particles(T, 1, 100), ex).particles.v
    @test pdist2.particles.v !=
          initialize!(particles(T, 1, 100),
        SkewedBimodal(ex.weights, ex.means, ex.variances; seed = SEED + 1)).particles.v

    # Positive weights normalize cleanly so integral is 1
    ex_unnorm = SkewedBimodal((T(7.0), T(3.0)), (T(-0.8), T(1.8)), (T(0.55), T(0.75)))
    @test isapprox(sum(ex_unnorm.weights), one(T); rtol = 16 * eps(T))

    # Extreme variance avoids 2 * π * sk2 overflow in density
    if T === Float32
        sb_big = SkewedBimodal((1.0f0,), (0.0f0,), (1.0f38,))
        d_big = VlasovMethods.density(sb_big, 0.0f0)
        @test d_big isa Float32 && isfinite(d_big) && d_big > 0.0f0
        @test isapprox(d_big, Float32(1 / (sqrt(2π) * 1e19)); rtol = 1.0f-5)
    end

    # Dimension and invalid-parameter guards
    @test_throws r"^DimensionMismatch: SkewedBimodal fills one velocity component" initialize!(
        ParticleDistribution(1, 2, 10), ex)
    @test_throws r"^ArgumentError: SkewedBimodal requires at least one Gaussian component$" SkewedBimodal(
        (), (), ())
    @test_throws r"^ArgumentError: SkewedBimodal requires equal tuple lengths" SkewedBimodal(
        (T(0.5), T(0.5)), (T(0.0),), (T(1.0), T(1.0)))
    @test_throws r"^ArgumentError: weights\[1\] must be positive and finite" SkewedBimodal(
        (T(0.0), T(1.0)), (T(-0.5), T(0.5)), (T(1.0), T(1.0)))
    @test_throws r"^ArgumentError: weights\[1\] must be positive and finite" SkewedBimodal(
        (T(-0.2), T(1.2)), (T(-0.5), T(0.5)), (T(1.0), T(1.0)))
    @test_throws r"^ArgumentError: weights\[1\] must be positive and finite" SkewedBimodal(
        (T(NaN), T(1.0)), (T(-0.5), T(0.5)), (T(1.0), T(1.0)))
    @test_throws r"^ArgumentError: means\[1\] must be finite" SkewedBimodal(
        (T(0.5), T(0.5)), (T(Inf), T(0.5)), (T(1.0), T(1.0)))
    @test_throws r"^ArgumentError: variances\[1\] must be positive and finite" SkewedBimodal(
        (T(0.5), T(0.5)), (T(-0.5), T(0.5)), (T(0.0), T(1.0)))
    @test_throws r"^ArgumentError: variances\[2\] must be positive and finite" SkewedBimodal(
        (T(0.5), T(0.5)), (T(-0.5), T(0.5)), (T(1.0), -T(0.5)))
end

@testset "RingDistribution, $T" for T in (Float64, Float32)
    for (r0, σ) in ((zero(T), T(0.6)), (T(0.15), T(0.4)), (T(1.5), T(0.35)))
        ex = RingDistribution(r0, σ; seed = SEED)
        @test ex isa RingDistribution{T}

        # Density integrates to 1 on 2D spline projection and is hollow when r0 > σ
        ax = BSplineBasis(UniformMesh(28, T(-5) .. T(5)), 3, Free())
        B = TensorProductBasis((ax, ax))
        s2 = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
        initialize!(s2, ex)
        ms = velocity_moments(s2)
        tol = T === Float64 ? 1e-5 : 5e-4
        @test isapprox(ms.mass, one(T); rtol = tol)
        @test abs(ms.mean_velocity[1]) ≤ tol
        @test abs(ms.mean_velocity[2]) ≤ tol
        @test isapprox(ms.T11, ms.T22; rtol = tol)
        @test abs(ms.T12) ≤ tol
        if r0 == zero(T)
            # r0 = 0 is the exact 2D isotropic Gaussian of variance σ²
            @test isapprox(ms.temperature, σ^2; rtol = tol)
        elseif r0 > T(3) * σ
            @test VlasovMethods.density(ex, (zero(T), zero(T))) <
                  T(1e-3) * VlasovMethods.density(ex, (r0, zero(T)))
        end

        # Particle sampling matches spline-integrated second moment within 4 standard errors
        pdist = initialize!(particles(T, 2, NPARTICLES), ex)
        mp = velocity_moments(pdist)
        @test mp.mass isa T && mp.temperature isa T
        @test isapprox(mp.mass, one(T); rtol = T === Float64 ? 1e-12 : 1e-5)
        @test abs(mp.mean_velocity[1]) ≤ T(4) * sqrt(ms.T11 / T(NPARTICLES))
        @test abs(mp.mean_velocity[2]) ≤ T(4) * sqrt(ms.T22 / T(NPARTICLES))
        @test abs(mp.temperature - ms.temperature) ≤
              T(4) * sqrt(ms.M4 / (T(4) * T(NPARTICLES)))
        @test abs(mp.T12) ≤ T(4) * ms.temperature / sqrt(T(NPARTICLES))
    end

    # Small-a Taylor branch (0 < r0 / σ < 1e-2): inner mass fraction on [0, r0] matches wminus / wtot
    r0_small, σ_small = T(9e-3), one(T)
    ex_small = RingDistribution(r0_small, σ_small; seed = 42)
    n_small = 1_000_000
    pd_small = initialize!(particles(T, 2, n_small), ex_small)
    r_small = hypot.(view(pd_small.particles.v, 1, :), view(pd_small.particles.v, 2, :))
    count_inner = count(<(r0_small), r_small)
    # Analytical mass fraction on [0, r0]: ~4.00e-5 => ~40 out of 1e6 draws
    # Catches both zeroed wminus (0 draws) and inflated wminus (~980_000 draws).
    @test 15 ≤ count_inner ≤ 80

    # OffsetArray velocity works, non-Real velocity throws ArgumentError, and _ring_normalization accepts Int
    ex0 = RingDistribution(T(1.5), T(0.35); seed = SEED)
    off_v = OffsetArray(T[1.0, 0.25], 0:1)
    @test isapprox(VlasovMethods.density(ex0, off_v),
        VlasovMethods.density(ex0, (T(1.0), T(0.25))); rtol = 8 * eps(T))
    @test_throws r"^ArgumentError: density for RingDistribution requires a 2-component Tuple or AbstractVector" VlasovMethods.density(
        ex0, "ab")
    @test VlasovMethods._ring_normalization(1, 2) isa Float64 &&
          VlasovMethods._ring_normalization(1, 2) > 0

    # Extreme large-aspect-ratio ring (r0 / σ near/above floatmax) stays finite and accurate,
    # and subnormal or zero unscaled numerator falls back to log-space accurately
    if T === Float32
        d_r1 = VlasovMethods.density(RingDistribution(2.0f19, 1.0f-19), (2.0f19, 0.0f0))
        @test d_r1 isa Float32 &&
              isapprox(d_r1, Float32(1 / (2π * sqrt(2π) * 2.0)); rtol = 1.0f-5)
        d_r2 = VlasovMethods.density(RingDistribution(1.0f38, 1.0f-30), (1.0f38, 0.0f0))
        @test d_r2 isa Float32 &&
              isapprox(d_r2, Float32(1 / (2π * sqrt(2π) * 1.0e8)); rtol = 1.0f-5)

        # Subnormal num (a >= 1 and a < 1) and num == 0 log-fallback (both a >= 1 and a < 1)
        for (r0_t, σ_t, v_t) in (
            (1.0f-20, 1.0f-20, (1.52f-19, 0.0f0)),
            (0.0f0, 1.0f-20, (1.425f-19, 0.0f0)),
            (1.0f-35, 1.0f-20, (1.45f-19, 0.0f0)),
            (1.0f-20, 1.0f-20, (1.58f-19, 0.0f0)))
            bf_t = VlasovMethods.density(RingDistribution(big(r0_t), big(σ_t)), big.(v_t))
            d_t = VlasovMethods.density(RingDistribution(r0_t, σ_t), v_t)
            @test d_t isa Float32 && isfinite(d_t) && d_t > 0.0f0 &&
                  isapprox(d_t, Float32(bf_t); rtol = 1.0f-5)
        end
    else
        d_r64 = VlasovMethods.density(RingDistribution(2.0e154, 1.0e-154), (2.0e154, 0.0))
        @test d_r64 isa Float64 && isapprox(d_r64, 1 / (2π * sqrt(2π) * 2.0); rtol = 1e-12)

        for (r0_t, σ_t, v_t) in (
            (1.0e-154, 1.0e-154, (3.951e-153, 0.0)),
            (1.0e-200, 1.0e-154, (3.86e-153, 0.0)))
            bf_t = VlasovMethods.density(RingDistribution(big(r0_t), big(σ_t)), big.(v_t))
            d_t = VlasovMethods.density(RingDistribution(r0_t, σ_t), v_t)
            @test d_t isa Float64 && isfinite(d_t) && d_t > 0.0 &&
                  isapprox(d_t, Float64(bf_t); rtol = 1e-12)
        end
    end
    # r0 == 0 reduces to finite isotropic Gaussian peak 1 / (2π σ²) without dividing by r0
    d_r0 = VlasovMethods.density(RingDistribution(zero(T), T(0.6)), (zero(T), zero(T)))
    @test d_r0 isa T && isfinite(d_r0) &&
          isapprox(d_r0, inv(T(2) * T(π) * T(0.6)^2); rtol = 16 * eps(T))
    @test isnan(VlasovMethods.density(ex0, (T(NaN), zero(T))))
    @test VlasovMethods.density(ex0, (T(Inf), zero(T))) === zero(T)
    @test isnan(VlasovMethods.density(ex0, (T(Inf), T(NaN))))
    @test isnan(VlasovMethods.density(ex0, (T(NaN), T(Inf))))

    # Reproducibility and guards
    @test initialize!(particles(T, 2, 100), ex0).particles.v ==
          initialize!(particles(T, 2, 100), ex0).particles.v
    @test initialize!(particles(T, 2, 100), ex0).particles.v !=
          initialize!(particles(T, 2, 100),
        RingDistribution(T(1.5), T(0.35); seed = SEED + 1)).particles.v

    @test_throws r"^DimensionMismatch: the 2D reference cases fill two velocity components" initialize!(
        ParticleDistribution(1, 1, 10), ex0)
    @test_throws r"^DimensionMismatch: the 2D reference cases fill two velocity components" initialize!(
        ParticleDistribution(1, 3, 10), ex0)
    @test_throws r"^ArgumentError: radius must be non-negative and finite" RingDistribution(-T(0.1), T(0.3))
    @test_throws r"^ArgumentError: radius must be non-negative and finite" RingDistribution(T(NaN), T(0.3))
    @test_throws r"^ArgumentError: width must be positive and finite" RingDistribution(T(1.0), zero(T))
    @test_throws r"^ArgumentError: width must be positive and finite" RingDistribution(T(1.0), -T(0.2))
    @test_throws r"^ArgumentError: width must be positive and finite" RingDistribution(T(1.0), T(Inf))
end

@testset "initialize!(::SplineDistribution, example) for all collision examples, $T" for T in (
    Float64, Float32)
    b1_coarse = BSplineBasis(UniformMesh(12, T(-8) .. T(8)), 3, Free())
    b1_fine = BSplineBasis(UniformMesh(24, T(-8) .. T(8)), 3, Free())
    s1_c = SplineDistribution(
        1, 1, b1_coarse, SplineQuadrature(b1_coarse), zeros(T, nbasis(b1_coarse)))
    s1_f = SplineDistribution(
        1, 1, b1_fine, SplineQuadrature(b1_fine), zeros(T, nbasis(b1_fine)))

    examples_1d = (
        NormalDistribution(),
        ShiftedNormalV((-5.0, 5.0), T(1.25)),
        DoubleMaxwellian(; shift = T(1.5)),
        SkewedBimodal((T(0.7), T(0.3)), (T(-0.8), T(1.8)), (T(0.55), T(0.75)))
    )
    for ex in examples_1d
        ret_c = initialize!(s1_c, ex)
        ret_f = initialize!(s1_f, ex)
        @test ret_c === s1_c && ret_f === s1_f
        ec = density_errors(s1_c, v -> VlasovMethods.density(ex, v))
        ef = density_errors(s1_f, v -> VlasovMethods.density(ex, v))
        @test ef.L2 < ec.L2 / T(8)  # cubic O(h^4) => ~16x reduction per halving
        @test isapprox(velocity_moments(s1_f).mass, one(T); rtol = T === Float64 ? 1e-6 :
                                                                   5e-4)
    end

    ax2_c = BSplineBasis(UniformMesh(16, T(-6) .. T(6)), 3, Free())
    ax2_f = BSplineBasis(UniformMesh(32, T(-6) .. T(6)), 3, Free())
    B2_c = TensorProductBasis((ax2_c, ax2_c))
    B2_f = TensorProductBasis((ax2_f, ax2_f))
    s2_c = SplineDistribution(
        1, 2, B2_c, TensorProductQuadrature(B2_c), zeros(T, size(B2_c)...))
    s2_f = SplineDistribution(
        1, 2, B2_f, TensorProductQuadrature(B2_f), zeros(T, size(B2_f)...))

    examples_2d = (
        NormalDistribution(),
        DoubleMaxwellian(; shift = T(1.2)),
        AnisotropicBiMaxwellian(T(0.8), T(0.4); mean = (T(0.3), T(-0.2)), angle = T(0.4)),
        DoubleMaxwellian2D(; weights = (T(0.6), T(0.4)),
            variances = ((T(0.5), T(0.35)), (T(0.4), T(0.6))),
            means = ((T(0.4), T(0.1)), (T(-0.4), T(-0.1)))),
        BKWDistribution(T(0.2)),
        RingDistribution(T(1.5), T(0.4))
    )
    for ex in examples_2d
        ret_c = initialize!(s2_c, ex)
        ret_f = initialize!(s2_f, ex)
        @test ret_c === s2_c && ret_f === s2_f
        ec = density_errors(s2_c, v -> VlasovMethods.density(ex, v))
        ef = density_errors(s2_f, v -> VlasovMethods.density(ex, v))
        @test ef.L2 < ec.L2 / T(8)
        @test isapprox(velocity_moments(s2_f).mass, one(T); rtol = T === Float64 ? 1e-5 :
                                                                   5e-4)
    end

    # OffsetArray velocity works and non-Real velocity throws ArgumentError for DoubleMaxwellian2D and BKWDistribution
    off_2d = OffsetArray(T[0.4, -0.3], 0:1)
    dm2 = DoubleMaxwellian2D()
    bkw2 = BKWDistribution(T(0.2))
    @test isapprox(VlasovMethods.density(dm2, off_2d),
        VlasovMethods.density(dm2, (T(0.4), T(-0.3))); rtol = 8 * eps(T))
    @test isapprox(VlasovMethods.density(bkw2, off_2d),
        VlasovMethods.density(bkw2, (T(0.4), T(-0.3))); rtol = 8 * eps(T))
    @test_throws r"^ArgumentError: density for DoubleMaxwellian2D requires a 2-component Tuple or AbstractVector" VlasovMethods.density(
        dm2, "ab")
    @test_throws r"^ArgumentError: bkw_density requires a 2-component Tuple or AbstractVector" VlasovMethods.density(
        bkw2, "ab")

    # Dimension-mismatch guards on SplineDistribution initialize!
    @test_throws r"^DimensionMismatch: SkewedBimodal requires a 1D SplineDistribution" initialize!(
        s2_c, SkewedBimodal())
    @test_throws r"^DimensionMismatch: ShiftedNormalV requires a 1D SplineDistribution" initialize!(
        s2_c, ShiftedNormalV())
    @test_throws r"^DimensionMismatch: AnisotropicBiMaxwellian requires a 2D SplineDistribution" initialize!(
        s1_c, AnisotropicBiMaxwellian(0.5, 0.3))
    @test_throws r"^DimensionMismatch: DoubleMaxwellian2D requires a 2D SplineDistribution" initialize!(
        s1_c, DoubleMaxwellian2D())
    @test_throws r"^DimensionMismatch: BKWDistribution requires a 2D SplineDistribution" initialize!(
        s1_c, BKWDistribution(0.2))
    @test_throws r"^DimensionMismatch: RingDistribution requires a 2D SplineDistribution" initialize!(
        s1_c, RingDistribution(1.5, 0.3))
end
