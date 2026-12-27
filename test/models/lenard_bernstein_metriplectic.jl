using ForwardDiff: ForwardDiff
using LinearAlgebra
using OffsetArrays: OffsetArray
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature, nbasis,
                     TensorProductBasis, TensorProductQuadrature
using StableRNGs
using Test
using VlasovMethods

const VM = VlasovMethods

include("../helpers/allocations.jl")

# The non-uniform weights `w_γ ∝ 1 + γ/N` of `N` particles, normalised so that `n = Σ w = 1.3`.
function fixture_weights(::Type{T}, N) where {T}
    a = 1 .+ (1:N) ./ N
    return T.(1.3 .* a ./ sum(a))
end

# Twelve particles of non-uniform weight at the velocities `v_γ = −2 + 4(γ − 1)/(N − 1) + 0.1 sin γ`,
# and an arbitrary entropy gradient `S_γ = cos(2γ) w_γ`.
function fixture(::Type{T}) where {T}
    N = 12
    γ = 1:N
    w = fixture_weights(T, N)
    v = T.(-2 .+ 4 .* (γ .- 1) ./ (N - 1) .+ 0.1 .* sin.(γ))
    dS = T.(cos.(2 .* γ)) .* w
    return w, v, dS
end

# Twelve 2D particles of non-uniform weight with non-zero mean velocity and anisotropic rotated
# velocity covariance (T₁₁ ≠ T₂₂ and T₁₂ ≠ 0), plus an arbitrary finite entropy gradient of size (2, N).
function fixture_2d(::Type{T}, N::Int = 12) where {T}
    w = fixture_weights(T, N)
    ϕ = π / 5
    cϕ, sϕ = cos(ϕ), sin(ϕ)
    v = Matrix{T}(undef, 2, N)
    dS = Matrix{T}(undef, 2, N)
    for γ in 1:N
        a = 1.4 * cos(2π * γ / N) + 0.15 * sin(3 * γ)
        b = 0.45 * sin(2π * γ / N) - 0.1 * cos(2 * γ)
        v[1, γ] = T(0.45 + cϕ * a - sϕ * b)
        v[2, γ] = T(-0.35 + sϕ * a + cϕ * b)
        dS[1, γ] = T(cos(2 * γ)) * w[γ]
        dS[2, γ] = T(sin(1.7 * γ + 0.3)) * w[γ]
    end
    return w, v, dS
end

# A 2D model of `length(w)` particles with the weights `w`.
function model_2d(::Type{T}, w; ncells = 4, domain_bound = 3, kwargs...) where {T}
    N = length(w)
    vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, N); variables = vars))
    pdist.particles.w[1, :] .= w
    axis = BSplineBasis(UniformMesh(ncells, T(-domain_bound) .. T(domain_bound)), 2, Free())
    B = TensorProductBasis((axis, axis))
    sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    return MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist); kwargs...)
end

# A model of `length(w)` particles with the weights `w`. The right-hand side reads the weights from
# the particle distribution and the velocities from its argument, so the particles' own velocities
# stay zero; the spline distribution is not read.
function model(::Type{T}, w; kwargs...) where {T}
    N = length(w)
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pdist = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, N); variables = vars))
    pdist.particles.w[1, :] .= w
    axis = BSplineBasis(UniformMesh(16, T(-3) .. T(3)), 3, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))
    return MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist); kwargs...)
end

function rhs(mlb, v, dS)
    v̇ = similar(v)
    VM.metriplectic_rhs!(v̇, v, dS, mlb)
    return v̇
end

# The moments `n`, `u` and `ε` of the weights `w` at the velocities `v`.
function moments(w, v)
    n = sum(w)
    u = sum(w .* v) / n
    ε = sum(w .* v .^ 2) / n
    return n, u, ε
end

# The matrix `𝕃` of `v̇ = 𝕃 dS` at the velocities `v`, column by column from the unit vectors.
function bracket_matrix(f, v::AbstractVector{T}) where {T}
    N = length(v)
    L = zeros(T, N, N)
    for β in 1:N
        e = zeros(T, N)
        e[β] = one(T)
        L[:, β] .= f(e)
    end
    return L
end

relerr_max(a, b) = maximum(abs, a .- b) / maximum(abs, b)

@testset "Lenard–Bernstein brackets" begin
    @test :LenardBernsteinBracket in names(VlasovMethods)
    @test :DoughertyBracket in names(VlasovMethods)
    @test :JeyakumarBracket in names(VlasovMethods)
    @test DoughertyBracket() isa LenardBernsteinBracket
    @test JeyakumarBracket() isa LenardBernsteinBracket
    @test Base.issingletontype(DoughertyBracket)
    @test Base.issingletontype(JeyakumarBracket)
    for name in (:LenardBernsteinBracket, :DoughertyBracket, :JeyakumarBracket)
        @test Base.Docs.hasdoc(VlasovMethods, name)
    end
end

@testset "Dougherty term by term ($T)" for T in (Float64, Float32)
    w, v, dS = fixture(T)
    ν = T(0.7)
    mlb = model(T, w; ν = ν, bracket = DoughertyBracket())

    # The three terms of `eq:semidiscrete_equations_of_motion`, each particle with its own weight.
    n, u, ε = moments(w, v)
    expected = ν .* (.-(ε - u^2) .* dS ./ w .+ (ε .- u .* v) .* sum(dS) ./ n .+
                (v .- u) .* sum(v .* dS) ./ n)

    @test relerr_max(rhs(mlb, v, dS), expected) ≤ 8 * eps(T)
end

@testset "Jeyakumar is the former right-hand side ($T)" for T in (Float64, Float32)
    w, v, dS = fixture(T)
    ν = T(0.7)
    mlb = model(T, w; ν = ν, bracket = JeyakumarBracket())

    # The Jeyakumar form written out, with the moments, sums and weights computed directly.
    pw = mlb.distribution.particles.w
    n = sum(pw)
    u = dot(pw, v) / n
    θ = sum(pw[1, α] * (v[α] - u)^2 for α in eachindex(v)) / n
    dS_sum = sum(dS)
    dS_c_sum = sum((v[α] - u) * dS[α] for α in eachindex(v))
    w = view(pw, 1, :)
    expected = ν .* (.-n ./ w .* dS .+ dS_sum .+ (v .- u) ./ θ .* dS_c_sum)

    @test relerr_max(rhs(mlb, v, dS), expected) ≤ 8 * Base.eps(T)
end

@testset "the factor between the forms ($T)" for T in (Float64, Float32)
    w, v, dS = fixture(T)
    ν = T(0.7)
    v̇_D = rhs(model(T, w; ν = ν, bracket = DoughertyBracket()), v, dS)
    v̇_J = rhs(model(T, w; ν = ν, bracket = JeyakumarBracket()), v, dS)

    n, u, ε = moments(w, v)
    @test norm(v̇_J .- n / (ε - u^2) .* v̇_D) ≤ 64 * eps(T) * norm(v̇_J)
end

@testset "the default bracket" begin
    # Particles that fill the spline domain, so that the projection stays positive.
    T = Float64
    N = 64
    w = fill(one(T) / N, N)
    v = collect(range(T(-2.9), T(2.9); length = N))
    mlb_default = model(T, w)
    mlb_dougherty = model(T, w; bracket = DoughertyBracket())
    mlb_jeyakumar = model(T, w; bracket = JeyakumarBracket())
    @test mlb_default.bracket isa DoughertyBracket

    vf(mlb) = (v̇ = similar(v); VM.collisional_vectorfield!(v̇, v, mlb); v̇)
    @test vf(mlb_default) == vf(mlb_dougherty)
    @test vf(mlb_default) != vf(mlb_jeyakumar)
end

@testset "the particle and entropy dimensions must match" begin
    T = Float64
    N = 5
    # A particle distribution of `XD` position and `VD` velocity dimensions.
    function particles(XD, VD)
        vars = (x = 1:XD, v = (XD + 1):(XD + VD),
            z = 1:(XD + VD), w = (XD + VD + 1):(XD + VD + 1))
        pdist = ParticleDistribution(XD, VD, ParticleList(zeros(T, XD + VD + 1, N); variables = vars))
        pdist.particles.w[1, :] .= one(T) / N
        return pdist
    end
    # A spline distribution of `XD` position and `VD` velocity dimensions.
    function spline(XD, VD)
        axis = BSplineBasis(UniformMesh(4, T(-3) .. T(3)), 2, Free())
        VD == 1 && return SplineDistribution(
            XD, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))
        B = TensorProductBasis(ntuple(_ -> axis, VD))
        return SplineDistribution(
            XD, VD, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    end
    dims = ((1, 1), (1, 2), (2, 1))
    @testset "particles $(pd), entropy $(sd)" for (pd, sd) in Iterators.product(dims, dims)
        pdist = particles(pd...)
        ent = CollisionEntropy(spline(sd...))
        if pd == sd
            @test MetriplecticLenardBernstein(pdist, ent) isa MetriplecticLenardBernstein
        else
            message = "^ArgumentError: MetriplecticLenardBernstein: the particle distribution has " *
                      "$(pd[1]) position and $(pd[2]) velocity dimensions, the distribution of " *
                      "the entropy $(sd[1]) and $(sd[2])\$"
            @test_throws Regex(message) MetriplecticLenardBernstein(pdist, ent)
        end
    end
end

@testset "the bracket matrix ($T)" for T in (Float64, Float32)
    w, v, _ = fixture(T)
    n, u, ε = moments(w, v)
    scale = max(sum(w), sum(w .* abs.(v)))

    @testset "$(nameof(typeof(bracket)))" for bracket in (DoughertyBracket(), JeyakumarBracket())
        mlb = model(T, w; ν = one(T), bracket = bracket)
        L = bracket_matrix(dS -> rhs(mlb, v, dS), v)
        Lmax = maximum(abs, L)
        tol = 16 * eps(T) * Lmax

        @test maximum(abs, L .- L') ≤ tol
        @test maximum(eigvals(Symmetric((L .+ L') ./ 2))) ≤ tol
        @test maximum(abs, w' * L) ≤ tol * scale
        @test maximum(abs, (w .* v)' * L) ≤ tol * scale
        # The bracket is not zero: its symmetric part has an eigenvalue below `−max|𝕃|/10`.
        @test minimum(eigvals(Symmetric((L .+ L') ./ 2))) < -Lmax / 10
    end

    # The control: the Dougherty right-hand side without its `(ε − u v_γ) Σ S / n` term, whose
    # matrix has no `w` in its left kernel, so that the check above can fail.
    control(dS) = .-(ε - u^2) .* dS ./ w .+ (v .- u) .* sum(v .* dS) ./ n
    L_c = bracket_matrix(control, v)
    @test maximum(abs, w' * L_c) ≥ 0.05 * maximum(abs, L_c)
end

@testset "a degenerate velocity set throws ($T)" for T in (Float64, Float32)
    @testset "$(nameof(typeof(bracket)))" for bracket in (DoughertyBracket(), JeyakumarBracket())
        for N in (1, 2, 3, 12, 50, 64, 128, 256)
            for w in (fill(one(T) / N, N), fixture_weights(T, N))
                mlb = model(T, w; bracket = bracket)
                dS = ones(T, N)
                thrown = count(range(T(-3), T(3); length = 61)) do v₀
                    v = fill(v₀, N)
                    try
                        rhs(mlb, v, dS)
                        false
                    catch e
                        e isa DomainError || rethrow()
                        occursin("spread", sprint(showerror, e))
                    end
                end
                @test thrown == 61
            end
        end

        # The velocities of the term-by-term fixture are spread, and do not throw.
        w, v, dS = fixture(T)
        @test all(isfinite, rhs(model(T, w; bracket = bracket), v, dS))

        # A `NaN` velocity is not refused: it propagates into the right-hand side.
        v_nan = copy(v)
        v_nan[1] = T(NaN)
        @test all(isnan, rhs(model(T, w; bracket = bracket), v_nan, dS))
    end
end

# `rhs(mlb, v, dS)`, or `nothing` where it throws the `DomainError` that names `spread`.
function rhs_or_nothing(mlb, v, dS)
    try
        return rhs(mlb, v, dS)
    catch e
        e isa DomainError && occursin("spread", sprint(showerror, e)) || rethrow()
        return nothing
    end
end

@testset "the threshold" begin
    # Two particles of weight 1/2 at `1 ± δ`, a dyadic `δ`, so that `u == 1` and the computed
    # `ε − u²` equals `σ² = δ²` exactly. Below `eps(T) ε` the variance clause alone throws.
    cases = (
        (Float64, 2.0^-26, true), (Float64, 2.0^-25, false), (Float32, 2.0f0^-11, false))
    @testset "$(nameof(typeof(bracket)))" for bracket in (DoughertyBracket(), JeyakumarBracket())
        for (T, δ, throws) in cases
            w = fill(one(T) / 2, 2)
            v = [one(T) - δ, one(T) + δ]
            _, u, ε = moments(w, v)
            @test u == 1
            @test ε - u^2 == δ^2
            v̇ = rhs_or_nothing(model(T, w; bracket = bracket), v, ones(T, 2))
            if throws
                @test v̇ === nothing
            else
                @test v̇ !== nothing && all(isfinite, v̇)
            end
        end
    end
end

@testset "two-pass centred variance avoids cancellation at large drift ($T)" for T in (
    Float64, Float32)
    # Twelve particles at `c ± δ`, alternating, with `θ = δ²` just above `eps(T) * ε`, where
    # one-pass `ε - u²` cancels to zero or negative while two-pass `θ` stays positive and accurate.
    N = 12
    w = fill(one(T) / N, N)
    dS = T.(cos.(1:N)) .* w
    @testset "$(nameof(typeof(bracket)))" for bracket in (DoughertyBracket(), JeyakumarBracket())
        mlb = model(T, w; bracket = bracket)
        cancelled_cases = 0
        for c in range(T(0.5), T(2.9); length = 25), f in (1.5, 2, 3, 4)

            δ = sqrt(T(f) * eps(T)) * c
            v = [c + (-1)^γ * δ for γ in 1:N]
            _, u, ε = moments(w, v)
            if ε - u^2 ≤ 0
                cancelled_cases += 1
            end
            v̇ = rhs(mlb, v, dS)
            @test eltype(v̇) === T
            @test all(isfinite, v̇)
            mom_scale = sum(abs.(w .* v̇))
            eng_scale = sum(abs.(w .* v .* v̇))
            @test abs(sum(w .* v̇)) ≤ 64 * eps(T) * mom_scale
            @test abs(sum(w .* v .* v̇)) ≤ 64 * eps(T) * eng_scale
        end
        @test cancelled_cases ≥ 1
    end
end

@testset "2D covariant Gram bracket: term by term, scaling, conservation, symmetry, PSD ($T)" for T in (
    Float64, Float32)
    w, v, dS = fixture_2d(T)
    N = length(w)
    ν = T(0.7)

    # Confirm the fixture has non-zero drift and anisotropic rotated covariance (T11 ≠ T22, T12 ≠ 0)
    n = sum(w)
    u = vec(v * w) ./ n
    c = v .- u
    T11 = sum(w[γ] * c[1, γ]^2 for γ in 1:N) / n
    T22 = sum(w[γ] * c[2, γ]^2 for γ in 1:N) / n
    T12 = sum(w[γ] * c[1, γ] * c[2, γ] for γ in 1:N) / n
    θ = (T11 + T22) / 2
    @test norm(u) > T(0.2)
    @test abs(T11 - T22) > T(0.1) * max(T11, T22)
    @test abs(T12) > T(0.05) * max(T11, T22)

    mlb_D = model_2d(T, w; ν = ν, bracket = DoughertyBracket())
    mlb_J = model_2d(T, w; ν = ν, bracket = JeyakumarBracket())
    v̇_D = rhs(mlb_D, v, dS)
    v̇_J = rhs(mlb_J, v, dS)
    @test eltype(v̇_D) === T
    @test eltype(v̇_J) === T

    # Term-by-term check of covariant Gram-determinant Dougherty and Jeyakumar formulas
    sumS = vec(sum(dS; dims = 2))
    sumcS = sum(c[1, β] * dS[1, β] + c[2, β] * dS[2, β] for β in 1:N)
    expected_D = Matrix{T}(undef, 2, N)
    for γ in 1:N, k in 1:2

        expected_D[k, γ] = ν * (-θ * dS[k, γ] / w[γ] + (θ / n) * sumS[k] +
                            (c[k, γ] / (2 * n)) * sumcS)
    end
    @test relerr_max(v̇_D, expected_D) ≤ 16 * eps(T)
    @test relerr_max(v̇_J, (n / θ) .* v̇_D) ≤ 64 * eps(T)

    # Momentum and kinetic energy conservation to 64 * eps(T) relative to term scale
    for v̇ in (v̇_D, v̇_J)
        mom_drift = [sum(w[γ] * v̇[k, γ] for γ in 1:N) for k in 1:2]
        mom_scale = sum(w[γ] * hypot(v̇[1, γ], v̇[2, γ]) for γ in 1:N)
        @test norm(mom_drift) ≤ 64 * eps(T) * mom_scale

        eng_drift = sum(w[γ] * (v[1, γ] * v̇[1, γ] + v[2, γ] * v̇[2, γ]) for γ in 1:N)
        eng_scale = sum(w[γ] * hypot(v[1, γ], v[2, γ]) * hypot(v̇[1, γ], v̇[2, γ])
        for γ in 1:N)
        @test abs(eng_drift) ≤ 64 * eps(T) * eng_scale

        # Dissipation S^T (-v̇ / ν) ≥ 0
        diss = sum(dS[k, γ] * (-v̇[k, γ] / ν) for k in 1:2, γ in 1:N)
        @test diss > zero(T)
    end

    # Failure control: naive 2D tensor kernel and dropping 1/d break energy conservation by O(1)
    v̇_no_d = Matrix{T}(undef, 2, N)
    for γ in 1:N, k in 1:2

        v̇_no_d[k, γ] = ν * (-θ * dS[k, γ] / w[γ] + (θ / n) * sumS[k] +
                        (c[k, γ] / n) * sumcS)
    end
    eng_drift_no_d = abs(sum(w[γ] * (v[1, γ] * v̇_no_d[1, γ] + v[2, γ] * v̇_no_d[2, γ])
    for γ in 1:N))
    eng_scale_no_d = sum(w[γ] * hypot(v[1, γ], v[2, γ]) * hypot(v̇_no_d[1, γ], v̇_no_d[2, γ])
    for γ in 1:N)
    @test eng_drift_no_d > T(0.05) * eng_scale_no_d

    # Bracket matrix symmetry, PSD (of L_D = -v̇/ν), and left nullspace
    for bracket in (DoughertyBracket(), JeyakumarBracket())
        mlb = model_2d(T, w; ν = one(T), bracket = bracket)
        L = zeros(T, 2N, 2N)
        e = zeros(T, 2, N)
        v̇ = similar(v)
        for col in 1:(2N)
            fill!(e, zero(T))
            e[col] = one(T)
            VM.metriplectic_rhs!(v̇, v, e, mlb)
            L[:, col] .= .-vec(v̇)
        end
        Lmax = maximum(abs, L)
        tol = 64 * eps(T) * Lmax
        @test maximum(abs, L .- transpose(L)) ≤ tol
        ev = eigvals(Symmetric((L .+ transpose(L)) ./ 2))
        @test minimum(ev) ≥ -tol
        @test maximum(ev) > Lmax / 10
        # Left nullspace: momentum in x, momentum in y, and kinetic energy
        p1 = zeros(T, 2N)
        p2 = zeros(T, 2N)
        en = zeros(T, 2N)
        for γ in 1:N
            p1[2γ - 1] = w[γ]
            p2[2γ] = w[γ]
            en[2γ - 1] = w[γ] * v[1, γ]
            en[2γ] = w[γ] * v[2, γ]
        end
        @test maximum(abs, transpose(p1) * L) ≤ tol * sum(w)
        @test maximum(abs, transpose(p2) * L) ≤ tol * sum(w)
        @test maximum(abs, transpose(en) * L) ≤
              tol * sum(w[γ] * hypot(v[1, γ], v[2, γ]) for γ in 1:N)
    end
end

@testset "2D degenerate velocity set throws ($T)" for T in (Float64, Float32)
    @testset "$(nameof(typeof(bracket)))" for bracket in (DoughertyBracket(), JeyakumarBracket())
        for N in (1, 2, 3, 12)
            for w in (fill(one(T) / N, N), fixture_weights(T, N))
                mlb = model_2d(T, w; bracket = bracket)
                dS = ones(T, 2, N)
                v = repeat(T[0.4, -0.7], 1, N)
                err = try
                    rhs(mlb, v, dS)
                    nothing
                catch e
                    e
                end
                @test err isa DomainError
                @test occursin("spread", sprint(showerror, err))
            end
        end
    end
end

@testset "extreme scales (1e-6 and 1e6) preserve conservation in 1D and 2D (Float64)" begin
    for s in (1e-6, 1e6)
        # 1D scaled and shifted
        w1, v1, dS1 = fixture(Float64)
        for v_test in (s .* v1, s .+ v1)
            for bracket in (DoughertyBracket(), JeyakumarBracket())
                mlb = model(Float64, w1; ν = 0.7, bracket = bracket)
                v̇ = rhs(mlb, v_test, dS1)
                @test all(isfinite, v̇)
                @test abs(sum(w1 .* v̇)) ≤ 128 * eps(Float64) * sum(abs.(w1 .* v̇))
                @test abs(sum(w1 .* v_test .* v̇)) ≤
                      128 * eps(Float64) * sum(abs.(w1 .* v_test .* v̇))
            end
        end

        # 2D scaled and shifted
        w2, v2, dS2 = fixture_2d(Float64)
        N2 = length(w2)
        for v_test in (s .* v2, s .+ v2)
            for bracket in (DoughertyBracket(), JeyakumarBracket())
                mlb = model_2d(Float64, w2; ν = 0.7, bracket = bracket)
                v̇ = rhs(mlb, v_test, dS2)
                @test all(isfinite, v̇)
                mom_drift = [sum(w2[γ] * v̇[k, γ] for γ in 1:N2) for k in 1:2]
                mom_scale = sum(w2[γ] * hypot(v̇[1, γ], v̇[2, γ]) for γ in 1:N2)
                @test norm(mom_drift) ≤ 128 * eps(Float64) * mom_scale
                eng_drift = sum(w2[γ] * (v_test[1, γ] * v̇[1, γ] + v_test[2, γ] * v̇[2, γ])
                for γ in 1:N2)
                eng_scale = sum(w2[γ] * hypot(v_test[1, γ], v_test[2, γ]) *
                                hypot(v̇[1, γ], v̇[2, γ]) for γ in 1:N2)
                @test abs(eng_drift) ≤ 128 * eps(Float64) * eng_scale
            end
        end
    end
end

@testset "edge cases: NaN, Inf, overflow, empty, mismatch, and Dual (1D and 2D)" begin
    # 1D and 2D NaN / Inf / finite overflow in metriplectic_rhs! and projection
    w1, v1, dS1 = fixture(Float64)
    mlb1 = model(Float64, w1; bracket = JeyakumarBracket())
    for bad in (NaN, Inf, -Inf)
        v_bad = copy(v1)
        v_bad[1] = bad
        @test all(isnan, rhs(mlb1, v_bad, dS1))
        @test_throws r"^DomainError with .*:\n1 of 12 particles left the velocity domain" VM.collisional_vectorfield!(
            similar(v_bad), v_bad, mlb1)
    end
    @test_throws r"^DomainError with .*:\nthe velocities have no spread" rhs(
        mlb1, 1e200 .* v1, dS1)

    w2, v2, dS2 = fixture_2d(Float64)
    mlb2 = model_2d(Float64, w2; bracket = JeyakumarBracket())
    for bad in (NaN, Inf, -Inf)
        v_bad = copy(v2)
        v_bad[1, 1] = bad
        @test all(isnan, rhs(mlb2, v_bad, dS2))
        @test_throws r"^DomainError with .*:\n1 of 12 particles left the velocity domain" VM.collisional_vectorfield!(
            similar(v_bad), v_bad, mlb2)
    end
    @test_throws r"^DomainError with .*:\nthe velocities have no spread" rhs(
        mlb2, 1e200 .* v2, dS2)

    # Empty velocity arrays throw DomainError before division by zero
    @test_throws r"^DomainError with .*:\nmetriplectic_rhs!: velocity array must not be empty$" VM.metriplectic_rhs!(
        Float64[], Float64[], Float64[], mlb1)
    @test_throws r"^DomainError with .*:\ncollisional_vectorfield!: velocity array must not be empty$" VM.collisional_vectorfield!(
        Float64[], Float64[], mlb1)
    @test_throws r"^DomainError with .*:\nmetriplectic_rhs!: velocity array must not be empty$" VM.metriplectic_rhs!(
        zeros(2, 0), zeros(2, 0), zeros(2, 0), mlb2)
    @test_throws r"^DomainError with .*:\ncollisional_vectorfield!: velocity array must not be empty$" VM.collisional_vectorfield!(
        zeros(2, 0), zeros(2, 0), mlb2)

    # Mismatched arrays throw DimensionMismatch before mutating v̇
    v̇1_short = fill(42.0, length(v1) - 1)
    @test_throws r"^DimensionMismatch: metriplectic_rhs!: v̇ has size" VM.metriplectic_rhs!(
        v̇1_short, v1, dS1, mlb1)
    @test all(==(42.0), v̇1_short)
    @test_throws r"^DimensionMismatch: collisional_vectorfield!: v̇ has size" VM.collisional_vectorfield!(
        v̇1_short, v1, mlb1)
    @test all(==(42.0), v̇1_short)
    v̇1_ok = fill(42.0, length(v1))
    @test_throws r"^DimensionMismatch: metriplectic_rhs!: dS has size" VM.metriplectic_rhs!(
        v̇1_ok, v1, dS1[1:(end - 1)], mlb1)
    @test all(==(42.0), v̇1_ok)

    v̇2_bad = fill(42.0, 2, size(v2, 2) - 1)
    @test_throws r"^DimensionMismatch: metriplectic_rhs!: v̇ has size" VM.metriplectic_rhs!(
        v̇2_bad, v2, dS2, mlb2)
    @test all(==(42.0), v̇2_bad)
    @test_throws r"^DimensionMismatch: collisional_vectorfield!: v̇ has size" VM.collisional_vectorfield!(
        v̇2_bad, v2, mlb2)
    @test all(==(42.0), v̇2_bad)
    v̇2_rows = fill(42.0, 3, size(v2, 2))
    @test_throws r"^DimensionMismatch: collisional_vectorfield!: v has size" VM.collisional_vectorfield!(
        v̇2_rows, zeros(3, size(v2, 2)), mlb2)
    @test all(==(42.0), v̇2_rows)
    # Matching v, v̇, dS of wrong particle count against model throws DimensionMismatch
    v2_wrongN = v2[:, 1:(end - 1)]
    v̇2_wrongN = fill(42.0, size(v2_wrongN))
    @test_throws r"^DimensionMismatch: metriplectic_rhs!: v has size" VM.metriplectic_rhs!(
        v̇2_wrongN, v2_wrongN, dS2[:, 1:(end - 1)], mlb2)
    @test all(==(42.0), v̇2_wrongN)
    v1_wrongN = v1[1:(end - 1)]
    v̇1_wrongN = fill(42.0, size(v1_wrongN))
    @test_throws r"^DimensionMismatch: metriplectic_rhs!: v has size" VM.metriplectic_rhs!(
        v̇1_wrongN, v1_wrongN, dS1[1:(end - 1)], mlb1)
    @test all(==(42.0), v̇1_wrongN)

    # Non-1-based OffsetArray inputs throw ArgumentError in 1D & 2D collisional_vectorfield! and metriplectic_rhs!
    N1 = length(v1)
    N2 = size(v2, 2)
    v̇1_off = OffsetArray(fill(42.0, N1), 0:(N1 - 1))
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
        v̇1_off, v1, mlb1)
    @test all(==(42.0), v̇1_off)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.metriplectic_rhs!(
        v̇1_off, v1, dS1, mlb1)
    @test all(==(42.0), v̇1_off)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
        v̇1_ok, OffsetArray(copy(v1), 0:(N1 - 1)), mlb1)
    @test all(==(42.0), v̇1_ok)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.metriplectic_rhs!(
        v̇1_ok, OffsetArray(copy(v1), 0:(N1 - 1)), dS1, mlb1)
    @test all(==(42.0), v̇1_ok)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.metriplectic_rhs!(
        v̇1_ok, v1, OffsetArray(copy(dS1), 0:(N1 - 1)), mlb1)
    @test all(==(42.0), v̇1_ok)

    v̇2_ok = fill(42.0, 2, N2)
    v̇2_off = OffsetArray(fill(42.0, 2, N2), 0:1, 0:(N2 - 1))
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
        v̇2_off, v2, mlb2)
    @test all(==(42.0), v̇2_off)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.metriplectic_rhs!(
        v̇2_off, v2, dS2, mlb2)
    @test all(==(42.0), v̇2_off)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
        v̇2_ok, OffsetArray(copy(v2), 0:1, 0:(N2 - 1)), mlb2)
    @test all(==(42.0), v̇2_ok)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.metriplectic_rhs!(
        v̇2_ok, OffsetArray(copy(v2), 0:1, 0:(N2 - 1)), dS2, mlb2)
    @test all(==(42.0), v̇2_ok)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.metriplectic_rhs!(
        v̇2_ok, v2, OffsetArray(copy(dS2), 0:1, 0:(N2 - 1)), mlb2)
    @test all(==(42.0), v̇2_ok)

    # Overlapping views throw ArgumentError without mutating either buffer (1D & 2D)
    buf1_v = vcat(copy(v1), 99.0)
    @test_throws r"^ArgumentError: collisional_vectorfield!: output `v̇` must not alias input `v`$" VM.collisional_vectorfield!(
        view(buf1_v, 2:(N1 + 1)), view(buf1_v, 1:N1), mlb1)
    @test buf1_v[1:N1] == v1 && buf1_v[N1 + 1] == 99.0
    @test_throws r"^ArgumentError: metriplectic_rhs!: output `v̇` must not alias input `v`$" VM.metriplectic_rhs!(
        view(buf1_v, 2:(N1 + 1)), view(buf1_v, 1:N1), dS1, mlb1)
    @test buf1_v[1:N1] == v1 && buf1_v[N1 + 1] == 99.0
    buf1_dS = vcat(copy(dS1), 99.0)
    @test_throws r"^ArgumentError: metriplectic_rhs!: output `v̇` must not alias input `dS`$" VM.metriplectic_rhs!(
        view(buf1_dS, 2:(N1 + 1)), v1, view(buf1_dS, 1:N1), mlb1)
    @test buf1_dS[1:N1] == dS1 && buf1_dS[N1 + 1] == 99.0

    buf2_v = hcat(copy(v2), fill(99.0, 2))
    @test_throws r"^ArgumentError: collisional_vectorfield!: output `v̇` must not alias input `v`$" VM.collisional_vectorfield!(
        view(buf2_v, :, 2:(N2 + 1)), view(buf2_v, :, 1:N2), mlb2)
    @test buf2_v[:, 1:N2] == v2 && buf2_v[:, N2 + 1] == [99.0, 99.0]
    @test_throws r"^ArgumentError: metriplectic_rhs!: output `v̇` must not alias input `v`$" VM.metriplectic_rhs!(
        view(buf2_v, :, 2:(N2 + 1)), view(buf2_v, :, 1:N2), dS2, mlb2)
    @test buf2_v[:, 1:N2] == v2 && buf2_v[:, N2 + 1] == [99.0, 99.0]
    buf2_dS = hcat(copy(dS2), fill(99.0, 2))
    @test_throws r"^ArgumentError: metriplectic_rhs!: output `v̇` must not alias input `dS`$" VM.metriplectic_rhs!(
        view(buf2_dS, :, 2:(N2 + 1)), v2, view(buf2_dS, :, 1:N2), mlb2)
    @test buf2_dS[:, 1:N2] == dS2 && buf2_dS[:, N2 + 1] == [99.0, 99.0]

    # compute_dS! full-shape, OffsetArray, and aliasing guards (1D & 2D) without mutating dS
    c1 = mlb1.cache[Float64]
    c2 = mlb2.cache[Float64]
    dS1_guard = fill(77.0, N1)
    @test_throws r"^DimensionMismatch: compute_dS!: J has size" VM.compute_dS!(
        dS1_guard, c1.values, ones(length(c1.J) - 1), v1, c1.sdist, mlb1.distribution)
    @test all(==(77.0), dS1_guard)
    dS1_long = fill(77.0, N1 + 1)
    @test_throws r"^DimensionMismatch: compute_dS!: dS has size" VM.compute_dS!(
        dS1_long, c1.values, c1.J, v1, c1.sdist, mlb1.distribution)
    @test all(==(77.0), dS1_long)
    @test_throws r"^DimensionMismatch: compute_dS!: v has size" VM.compute_dS!(
        dS1_guard, c1.values, c1.J, v1[1:(end - 1)], c1.sdist, mlb1.distribution)
    @test all(==(77.0), dS1_guard)
    @test_throws r"^DimensionMismatch: compute_dS!: buf has size" VM.compute_dS!(
        dS1_guard, zeros(length(c1.values) + 1), c1.J, v1, c1.sdist, mlb1.distribution)
    @test all(==(77.0), dS1_guard)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_dS!(
        OffsetArray(copy(dS1_guard), 0:(N1 - 1)), c1.values, c1.J, v1, c1.sdist, mlb1.distribution)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_dS!(
        dS1_guard, c1.values, OffsetArray(copy(c1.J), 0:(length(c1.J) - 1)),
        v1, c1.sdist, mlb1.distribution)
    @test all(==(77.0), dS1_guard)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_dS!(
        dS1_guard, c1.values, c1.J, OffsetArray(copy(v1), 0:(N1 - 1)), c1.sdist, mlb1.distribution)
    @test all(==(77.0), dS1_guard)
    @test_throws r"^ArgumentError: compute_dS!: output `dS` must not alias input `v`$" VM.compute_dS!(
        view(buf1_v, 2:(N1 + 1)), c1.values, c1.J, view(buf1_v, 1:N1), c1.sdist, mlb1.distribution)
    @test buf1_v[1:N1] == v1 && buf1_v[N1 + 1] == 99.0
    buf1_J = fill(77.0, max(N1, length(c1.J)))
    @test_throws r"^ArgumentError: compute_dS!: output `dS` must not alias input `J`$" VM.compute_dS!(
        view(buf1_J, 1:N1), c1.values, view(buf1_J, 1:length(c1.J)), v1, c1.sdist, mlb1.distribution)
    @test all(==(77.0), buf1_J)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_dS!(
        dS1_guard, OffsetArray(copy(c1.values), 0:(length(c1.values) - 1)),
        c1.J, v1, c1.sdist, mlb1.distribution)
    @test all(==(77.0), dS1_guard)

    dS2_guard = fill(77.0, 2, N2)
    @test_throws r"^DimensionMismatch: compute_dS!: dS has size" VM.compute_dS!(
        fill(77.0, 2, N2 + 1), c2.values, c2.ders, c2.J, v2, c2.sdist, mlb2.distribution)
    @test_throws r"^DimensionMismatch: compute_dS!: dS has size" VM.compute_dS!(
        fill(77.0, 3, N2), c2.values, c2.ders, c2.J, v2, c2.sdist, mlb2.distribution)
    @test_throws r"^DimensionMismatch: compute_dS!: dS has size" VM.compute_dS!(
        fill(77.0, 2, N2 - 1), c2.values, c2.ders, c2.J, v2, c2.sdist, mlb2.distribution)
    @test_throws r"^DimensionMismatch: compute_dS!: J has size" VM.compute_dS!(
        dS2_guard, c2.values, c2.ders, ones(length(c2.J) - 1), v2, c2.sdist, mlb2.distribution)
    @test all(==(77.0), dS2_guard)
    @test_throws r"^DimensionMismatch: compute_dS!: v has size" VM.compute_dS!(
        dS2_guard, c2.values, c2.ders, c2.J, v2[:, 1:(end - 1)], c2.sdist, mlb2.distribution)
    @test all(==(77.0), dS2_guard)
    @test_throws r"^DimensionMismatch: compute_dS!: vals has size" VM.compute_dS!(
        dS2_guard, (zeros(length(c2.values[1]) + 1), c2.values[2]),
        c2.ders, c2.J, v2, c2.sdist, mlb2.distribution)
    @test all(==(77.0), dS2_guard)
    @test_throws r"^DimensionMismatch: compute_dS!: ders has size" VM.compute_dS!(
        dS2_guard, c2.values, (c2.ders[1], zeros(length(c2.ders[2]) - 1)),
        c2.J, v2, c2.sdist, mlb2.distribution)
    @test all(==(77.0), dS2_guard)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_dS!(
        OffsetArray(copy(dS2_guard), 0:1, 0:(N2 - 1)), c2.values, c2.ders, c2.J, v2, c2.sdist, mlb2.distribution)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_dS!(
        dS2_guard, c2.values, c2.ders, OffsetArray(copy(c2.J), 0:(length(c2.J) - 1)),
        v2, c2.sdist, mlb2.distribution)
    @test all(==(77.0), dS2_guard)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_dS!(
        dS2_guard, c2.values, c2.ders, c2.J, OffsetArray(copy(v2), 0:1, 0:(N2 - 1)),
        c2.sdist, mlb2.distribution)
    @test all(==(77.0), dS2_guard)
    @test_throws r"^ArgumentError: compute_dS!: output `dS` must not alias input `v`$" VM.compute_dS!(
        view(buf2_v, :, 2:(N2 + 1)), c2.values, c2.ders, c2.J, view(buf2_v, :, 1:N2), c2.sdist, mlb2.distribution)
    @test buf2_v[:, 1:N2] == v2 && buf2_v[:, N2 + 1] == [99.0, 99.0]
    buf2_J = fill(77.0, max(2 * N2, length(c2.J)))
    @test_throws r"^ArgumentError: compute_dS!: output `dS` must not alias input `J`$" VM.compute_dS!(
        reshape(view(buf2_J, 1:(2 * N2)), 2, N2), c2.values, c2.ders,
        view(buf2_J, 1:length(c2.J)), v2, c2.sdist, mlb2.distribution)
    @test all(==(77.0), buf2_J)
    @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_dS!(
        dS2_guard, (
            OffsetArray(copy(c2.values[1]), 0:(length(c2.values[1]) - 1)), c2.values[2]),
        c2.ders, c2.J, v2, c2.sdist, mlb2.distribution)
    @test all(==(77.0), dS2_guard)

    # Evaluation buffers that alias `dS`, `v`, `J` or one another throw before compute_dS! writes
    lw1 = length(c1.values)
    shared1 = fill(77.0, N1)
    @test_throws r"^ArgumentError: compute_dS!: workspace `buf` must not alias `dS`$" VM.compute_dS!(
        shared1, view(shared1, 1:lw1), c1.J, v1, c1.sdist, mlb1.distribution)
    @test all(==(77.0), shared1)
    v1_shared = copy(v1)
    @test_throws r"^ArgumentError: compute_dS!: workspace `buf` must not alias `v`$" VM.compute_dS!(
        dS1_guard, view(v1_shared, 1:lw1), c1.J, v1_shared, c1.sdist, mlb1.distribution)
    @test v1_shared == v1 && all(==(77.0), dS1_guard)
    J1_shared = copy(c1.J)
    @test_throws r"^ArgumentError: compute_dS!: workspace `buf` must not alias `J`$" VM.compute_dS!(
        dS1_guard, view(J1_shared, 1:lw1), J1_shared, v1, c1.sdist, mlb1.distribution)
    @test J1_shared == c1.J && all(==(77.0), dS1_guard)

    lw2 = length(c2.values[1])
    shared2 = fill(77.0, 2 * N2)
    @test_throws r"^ArgumentError: compute_dS!: workspace `vals\[1\]` must not alias `dS`$" VM.compute_dS!(
        reshape(shared2, 2, N2), (view(shared2, 1:lw2), c2.values[2]), c2.ders, c2.J, v2,
        c2.sdist, mlb2.distribution)
    @test all(==(77.0), shared2)
    v2_shared = copy(v2)
    @test_throws r"^ArgumentError: compute_dS!: workspace `ders\[2\]` must not alias `v`$" VM.compute_dS!(
        dS2_guard, c2.values, (c2.ders[1], view(vec(v2_shared), 1:lw2)), c2.J, v2_shared,
        c2.sdist, mlb2.distribution)
    @test v2_shared == v2 && all(==(77.0), dS2_guard)
    J2_shared = copy(c2.J)
    @test_throws r"^ArgumentError: compute_dS!: workspace `vals\[2\]` must not alias `J`$" VM.compute_dS!(
        dS2_guard, (c2.values[1], view(J2_shared, 1:lw2)), c2.ders, J2_shared, v2,
        c2.sdist, mlb2.distribution)
    @test J2_shared == c2.J && all(==(77.0), dS2_guard)
    @test_throws r"^ArgumentError: compute_dS!: workspace `vals\[1\]` must not alias `ders\[1\]`$" VM.compute_dS!(
        dS2_guard, (c2.ders[1], c2.values[2]), c2.ders, c2.J, v2, c2.sdist, mlb2.distribution)
    @test_throws r"^ArgumentError: compute_dS!: workspace `vals\[2\]` must not alias `ders\[1\]`$" VM.compute_dS!(
        dS2_guard, (c2.values[1], c2.ders[1]), c2.ders, c2.J, v2, c2.sdist, mlb2.distribution)
    @test_throws r"^ArgumentError: compute_dS!: workspace `vals\[1\]` must not alias `vals\[2\]`$" VM.compute_dS!(
        dS2_guard, (c2.values[1], c2.values[1]), c2.ders, c2.J, v2, c2.sdist, mlb2.distribution)
    @test_throws r"^ArgumentError: compute_dS!: workspace `ders\[1\]` must not alias `ders\[2\]`$" VM.compute_dS!(
        dS2_guard, c2.values, (c2.ders[1], c2.ders[1]), c2.J, v2, c2.sdist, mlb2.distribution)
    @test all(==(77.0), dS2_guard)

    # Output or workspace aliasing the particle weights `w` throws before compute_dS! writes
    w1_before = copy(mlb1.distribution.particles.w)
    @test_throws r"^ArgumentError: compute_dS!: output `dS` must not alias input `w`$" VM.compute_dS!(
        view(mlb1.distribution.particles.w, 1, :), c1.values, c1.J, v1, c1.sdist,
        mlb1.distribution)
    @test_throws r"^ArgumentError: compute_dS!: workspace `buf` must not alias `w`$" VM.compute_dS!(
        dS1_guard, view(mlb1.distribution.particles.w, 1, 1:lw1), c1.J, v1, c1.sdist,
        mlb1.distribution)
    @test mlb1.distribution.particles.w == w1_before && all(==(77.0), dS1_guard)

    w2_before = copy(mlb2.distribution.particles.w)
    @test_throws r"^ArgumentError: compute_dS!: output `dS` must not alias input `w`$" VM.compute_dS!(
        view(parent(mlb2.distribution.particles.w), 3:4, :), c2.values, c2.ders, c2.J, v2,
        c2.sdist, mlb2.distribution)
    @test_throws r"^ArgumentError: compute_dS!: workspace `vals\[1\]` must not alias `w`$" VM.compute_dS!(
        dS2_guard, (view(mlb2.distribution.particles.w, 1, 1:lw2), c2.values[2]), c2.ders,
        c2.J, v2, c2.sdist, mlb2.distribution)
    @test_throws r"^ArgumentError: compute_dS!: workspace `ders\[2\]` must not alias `w`$" VM.compute_dS!(
        dS2_guard, c2.values, (c2.ders[1], view(mlb2.distribution.particles.w, 1, 1:lw2)),
        c2.J, v2, c2.sdist, mlb2.distribution)
    @test mlb2.distribution.particles.w == w2_before && all(==(77.0), dS2_guard)

    # An output or input that aliases the cache's buffers throws before mutating them
    fill!(c1.dS, 77.0)
    @test_throws r"^ArgumentError: collisional_vectorfield!: output `v̇` must not alias the entropy gradient `dS` of the cache$" VM.collisional_vectorfield!(
        c1.dS, v1, mlb1)
    @test all(==(77.0), c1.dS)
    c1.dS .= v1
    @test_throws r"^ArgumentError: collisional_vectorfield!: `v` must not alias cache buffer `dS`$" VM.collisional_vectorfield!(
        v̇1_ok, c1.dS, mlb1)
    @test c1.dS == v1 && all(==(42.0), v̇1_ok)
    for (name, buf) in (
        (:rhs, c1.rhs), (:J, c1.J), (:g, c1.g), (:Jc, c1.Jc),
        (:coefficients, c1.sdist.coefficients))
        fill!(buf, 77.0)
        @test_throws Regex("^ArgumentError: collisional_vectorfield!: `v̇` must not alias cache buffer `$(name)`\$") VM.collisional_vectorfield!(
            view(buf, 1:N1), v1, mlb1)
        @test all(==(77.0), buf)
        v1_alias = view(buf, 1:N1)
        v1_alias .= v1
        @test_throws Regex("^ArgumentError: collisional_vectorfield!: `v` must not alias cache buffer `$(name)`\$") VM.collisional_vectorfield!(
            v̇1_ok, v1_alias, mlb1)
        @test v1_alias == v1 && all(==(42.0), v̇1_ok)
    end
    mlb1_s = model(Float64, fixture_weights(Float64, 2))
    c1_s = mlb1_s.cache[Float64]
    v1_s = [-0.5, 0.5]
    v̇1_s = fill(42.0, 2)
    for (name, buf) in ((:values, c1_s.values), (:ders, c1_s.ders))
        fill!(buf, 77.0)
        @test_throws Regex("^ArgumentError: collisional_vectorfield!: `v̇` must not alias cache buffer `$(name)`\$") VM.collisional_vectorfield!(
            view(buf, 1:2), v1_s, mlb1_s)
        @test all(==(77.0), buf)
        v1_alias = view(buf, 1:2)
        v1_alias .= v1_s
        @test_throws Regex("^ArgumentError: collisional_vectorfield!: `v` must not alias cache buffer `$(name)`\$") VM.collisional_vectorfield!(
            v̇1_s, v1_alias, mlb1_s)
        @test v1_alias == v1_s && all(==(42.0), v̇1_s)
    end

    fill!(c2.dS, 77.0)
    @test_throws r"^ArgumentError: collisional_vectorfield!: output `v̇` must not alias the entropy gradient `dS` of the cache$" VM.collisional_vectorfield!(
        c2.dS, v2, mlb2)
    @test all(==(77.0), c2.dS)
    c2.dS .= v2
    @test_throws r"^ArgumentError: collisional_vectorfield!: `v` must not alias cache buffer `dS`$" VM.collisional_vectorfield!(
        v̇2_ok, c2.dS, mlb2)
    @test c2.dS == v2 && all(==(42.0), v̇2_ok)
    for (name, buf) in (
        (:rhs, c2.rhs), (:J, c2.J), (:g, c2.g), (:Jc, c2.Jc),
        (:coefficients, c2.sdist.coefficients))
        fill!(buf, 77.0)
        @test_throws Regex("^ArgumentError: collisional_vectorfield!: `v̇` must not alias cache buffer `$(name)`\$") VM.collisional_vectorfield!(
            reshape(view(vec(buf), 1:(2 * N2)), 2, N2), v2, mlb2)
        @test all(==(77.0), buf)
        v2_alias = reshape(view(vec(buf), 1:(2 * N2)), 2, N2)
        v2_alias .= v2
        @test_throws Regex("^ArgumentError: collisional_vectorfield!: `v` must not alias cache buffer `$(name)`\$") VM.collisional_vectorfield!(
            v̇2_ok, v2_alias, mlb2)
        @test v2_alias == v2 && all(==(42.0), v̇2_ok)
    end
    mlb2_s = model_2d(Float64, fixture_weights(Float64, 1))
    c2_s = mlb2_s.cache[Float64]
    v2_s = reshape([-0.5, 0.5], 2, 1)
    v̇2_s = fill(42.0, 2, 1)
    for (name, bufs) in ((:values, c2_s.values), (:ders, c2_s.ders)), buf in bufs

        fill!(buf, 77.0)
        @test_throws Regex("^ArgumentError: collisional_vectorfield!: `v̇` must not alias cache buffer `$(name)`\$") VM.collisional_vectorfield!(
            reshape(view(buf, 1:2), 2, 1), v2_s, mlb2_s)
        @test all(==(77.0), buf)
        v2_alias = reshape(view(buf, 1:2), 2, 1)
        v2_alias .= v2_s
        @test_throws Regex("^ArgumentError: collisional_vectorfield!: `v` must not alias cache buffer `$(name)`\$") VM.collisional_vectorfield!(
            v̇2_s, v2_alias, mlb2_s)
        @test v2_alias == v2_s && all(==(42.0), v̇2_s)
    end

    # min_allocated refuses non-positive sample counts
    @test_throws r"^ArgumentError: min_allocated requires n ≥ 1, got 0$" min_allocated(
        0, identity, 1)
    @test_throws r"^ArgumentError: min_allocated requires n ≥ 1, got -1$" min_allocated(
        -1, identity, 1)

    # ForwardDiff.Dual exact derivatives for metriplectic_rhs! and 2D collisional_vectorfield!
    for bracket in (DoughertyBracket(), JeyakumarBracket())
        mlb_d = model_2d(Float64, w2; ν = 0.7, bracket = bracket)
        f_bracket(x) = begin
            vx = reshape(x, 2, size(v2, 2))
            v̇x = similar(vx)
            VM.metriplectic_rhs!(v̇x, vx, dS2, mlb_d)
            return vec(v̇x)
        end
        J_ad = ForwardDiff.jacobian(f_bracket, vec(v2))
        h = 1e-7
        x0 = vec(v2)
        J_fd = similar(J_ad)
        for j in eachindex(x0)
            xp = copy(x0)
            xp[j] += h
            xm = copy(x0)
            xm[j] -= h
            J_fd[:, j] .= (f_bracket(xp) .- f_bracket(xm)) ./ (2h)
        end
        @test isapprox(J_ad, J_fd; rtol = 1e-6, atol = 1e-8)
    end
end

@testset "2D MetriplecticLenardBernstein full collisional_vectorfield! ($T, $(nameof(typeof(bracket))))" for T in (
        Float32, Float64),
    bracket in (DoughertyBracket(), JeyakumarBracket())

    rng = StableRNG(20261213)
    N = 144
    w = fixture_weights(T, N)
    mlb = model_2d(
        T, w; ncells = 4, domain_bound = 2, ν = T(0.8), bracket = bracket)
    v = T.(3.6 .* rand(rng, 2, N) .- 1.8)
    v̇ = similar(v)
    @test @inferred(VM.collisional_vectorfield!(v̇, v, mlb)) === v̇
    @test eltype(v̇) === T
    @test all(isfinite, v̇)

    # Momentum and energy conservation of full 2D vector field
    mom_drift = [sum(w[γ] * v̇[k, γ] for γ in 1:N) for k in 1:2]
    mom_scale = sum(w[γ] * hypot(v̇[1, γ], v̇[2, γ]) for γ in 1:N)
    @test norm(mom_drift) ≤ 64 * eps(T) * mom_scale
    eng_drift = sum(w[γ] * (v[1, γ] * v̇[1, γ] + v[2, γ] * v̇[2, γ]) for γ in 1:N)
    eng_scale = sum(w[γ] * hypot(v[1, γ], v[2, γ]) * hypot(v̇[1, γ], v̇[2, γ]) for γ in 1:N)
    @test abs(eng_drift) ≤ 64 * eps(T) * eng_scale

    # Zero allocations after warm-up
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(VM.collisional_vectorfield!, v̇, v, mlb) == 0
    end
    @test min_allocated((out, inp, m) -> VM.collisional_vectorfield!(out, copy(inp), m),
        v̇, v, mlb) > 0

    # ForwardDiff.Dual directional derivative of full 2D collisional_vectorfield! in both Float32 and Float64
    f_full(x) = begin
        vx = reshape(x, 2, N)
        v̇x = similar(vx)
        VM.collisional_vectorfield!(v̇x, vx, mlb)
        return vec(v̇x)
    end
    dir = T[sin(0.3 * i) for i in 1:(2N)]
    x0 = vec(v)
    xd = ForwardDiff.Dual{Nothing}.(x0, dir)
    yd = f_full(xd)
    @test isapprox(ForwardDiff.value.(yd), vec(v̇); rtol = 64 * eps(T))
    if T === Float64
        h = 1e-6
        fd_dir = (f_full(x0 .+ h .* dir) .- f_full(x0 .- h .* dir)) ./ (2h)
        @test isapprox(ForwardDiff.partials.(yd, 1), fd_dir; rtol = 1e-5, atol = 1e-7)
    else
        # Compare Float32 Dual directional derivative against the exact Float64 Dual reference
        mlb64 = model_2d(
            Float64, Float64.(w); ncells = 4, domain_bound = 2, ν = Float64(T(0.8)),
            bracket = bracket)
        xd64 = ForwardDiff.Dual{Nothing}.(Float64.(x0), Float64.(dir))
        v̇d64 = similar(reshape(xd64, 2, N))
        VM.collisional_vectorfield!(v̇d64, reshape(xd64, 2, N), mlb64)
        @test isapprox(ForwardDiff.partials.(yd, 1),
            Float32.(ForwardDiff.partials.(vec(v̇d64), 1)); rtol = 5e-3, atol = 1e-4)
    end

    # 2D compute_dS! matches central differences of CollisionEntropy (in Float64, once)
    if T === Float64 && bracket isa DoughertyBracket
        cache = mlb.cache[T]
        dS = copy(cache.dS)
        sdist = cache.sdist
        pdist = mlb.distribution
        h = 1e-6
        entropy_at(u) = (projection(u, pdist, sdist); CollisionEntropy(sdist)())
        for α in (1, 17, 73), c in 1:2

            vp, vm = copy(v), copy(v)
            vp[c, α] += h
            vm[c, α] -= h
            fd = (entropy_at(vp) - entropy_at(vm)) / (2h)
            @test abs(fd - dS[c, α]) ≤ 1e-5 * max(abs(dS[c, α]), 1e-3)
        end

        # 2D compute_dS! on a Dirichlet basis (where boundary cells reach past 1:size(B, k))
        ax_d = BSplineBasis(UniformMesh(4, -2.0 .. 2.0), 2, Dirichlet())
        B_d = TensorProductBasis((ax_d, ax_d))
        sd_d = SplineDistribution(
            1, 2, B_d, TensorProductQuadrature(B_d), zeros(size(B_d)...))
        pd_d = ParticleDistribution(1, 2,
            ParticleList(zeros(4, 4); variables = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)))
        pd_d.particles.w[1, :] .= [0.2, 0.3, 0.25, 0.25]
        v_d = [-1.9 1.9 -1.85 0.1; -1.9 1.85 1.9 -0.2]
        J_d = collect(range(0.5, 1.5; length = length(sd_d)))
        dS_d = zeros(2, 4)
        vals_d = VM._local_buffers(B_d, Float64)
        ders_d = VM._local_buffers(B_d, Float64)
        VM.compute_dS!(dS_d, vals_d, ders_d, J_d, v_d, sd_d, pd_d)
        # Compare against finite differences of Σ_k J_k φ_k(v) (weighted by w)
        J_mat = reshape(J_d, size(B_d))
        for α in 1:4, c in 1:2

            vp, vm = copy(v_d[:, α]), copy(v_d[:, α])
            vp[c] += h
            vm[c] -= h
            fp = evaluate(B_d, J_mat, (vp[1], vp[2]))
            fm = evaluate(B_d, J_mat, (vm[1], vm[2]))
            @test isapprox(dS_d[c, α], pd_d.particles.w[1, α] * (fp - fm) / (2h); rtol = 1e-6, atol = 1e-9)
        end
    end
end
