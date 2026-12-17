using OffsetArrays: OffsetArray
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, Free, GeneralMesh, SplineQuadrature,
                     TensorProductBasis, TensorProductQuadrature, UniformMesh,
                     l2_projection!, quadrature_nodes, quadratures
using StableRNGs: StableRNG
using StaticArrays: SVector
using Test
using VlasovMethods

function make_1d_spline(::Type{T}, ncells::Int, L::Real; p::Int = 3) where {T}
    b = BSplineBasis(UniformMesh(ncells, T(-L) .. T(L)), p, Free())
    q = SplineQuadrature(b)
    return SplineDistribution(1, 1, b, q, zeros(T, nbasis(b)))
end

function make_2d_spline(::Type{T}, ncells::Int, L::Real; p::Int = 3) where {T}
    ax = BSplineBasis(UniformMesh(ncells, T(-L) .. T(L)), p, Free())
    B = TensorProductBasis((ax, ax))
    q = TensorProductQuadrature(B)
    return SplineDistribution(1, 2, B, q, zeros(T, size(B)...))
end

function make_particles(::Type{T}, v::AbstractMatrix, w::AbstractVector) where {T}
    vdim, npart = size(v)
    vars = (x = 1:1, v = 2:(1 + vdim), z = 1:(1 + vdim), w = (2 + vdim):(2 + vdim))
    z = zeros(T, 2 + vdim, npart)
    list = ParticleList(z; variables = vars)
    dist = ParticleDistribution(1, vdim, list)
    dist.particles.v .= T.(v)
    dist.particles.w[1, :] .= T.(w)
    return dist
end

@testset "velocity_moments 1D raw arrays and ParticleDistribution, $T" for T in (Float64, Float32)
    # Asymmetric unequal-weight 1D cloud with non-unit mass and non-zero mean
    v = T[-2.25, -0.5, 0.75, 1.5, 3.0]
    w = T[0.2, 0.5, 0.3, 0.4, 0.1]
    m = velocity_moments(v, w)
    @test m.mass isa T && m.momentum isa T && m.mean_velocity isa T &&
          m.energy isa T && m.temperature isa T && m.M3 isa T && m.M4 isa T &&
          m.kappa3 isa T && m.kappa4 isa T

    vb, wb = big.(v), big.(w)
    M = sum(wb)
    P = sum(wb .* vb)
    u = P / M
    c = vb .- u
    E = sum(wb .* vb .^ 2) / 2
    temp = sum(wb .* c .^ 2) / M
    m3 = sum(wb .* c .^ 3) / M
    m4 = sum(wb .* c .^ 4) / M
    expected = (mass = M, momentum = P, mean_velocity = u, energy = E,
        temperature = temp, M3 = m3, M4 = m4, kappa3 = m3, kappa4 = m4 - 3 * temp^2)
    for key in keys(expected)
        @test isapprox(getproperty(m, key), T(expected[key]); rtol = 32 * eps(T))
    end
    @test m.kappa4 != m.M4

    # ParticleDistribution 1D overload matches array overload
    pdist = make_particles(T, reshape(v, 1, :), w)
    mp = velocity_moments(pdist)
    for key in keys(expected)
        @test isapprox(getproperty(mp, key), getproperty(m, key); rtol = 8 * eps(T))
    end

    # Integer inputs promote to Float64
    if T === Float64
        mi = velocity_moments([1, 2, 3], [1, 2, 1])
        @test mi.mass isa Float64 && mi.temperature isa Float64
        @test mi.mass == 4.0 && mi.mean_velocity == 2.0
    end

    # Extreme finite scales stay finite and invariant to uniform weight scaling
    if T === Float32
        v1_ref = Float32[-1.5, 0.5, 2.0]
        w1_ref = Float32[0.3, 0.5, 0.2]
        m1_vonly = velocity_moments(v1_ref .* 1.0f8, w1_ref)
        m1_both = velocity_moments(v1_ref .* 1.0f8, w1_ref .* 1.0f8)
        @test isfinite(m1_both.M4) && isfinite(m1_both.kappa4)
        @test isapprox(m1_both.M4, m1_vonly.M4; rtol = 1.0f-5)
        @test isapprox(m1_both.kappa4, m1_vonly.kappa4; rtol = 1.0f-5)

        m1_bigw = velocity_moments(Float32[-1.0f9, 1.0f9], Float32[1.0f30, 1.0f30])
        @test isfinite(m1_bigw.M4) && isapprox(m1_bigw.M4, 1.0f36; rtol = 1.0f-5)
        @test isfinite(m1_bigw.kappa4) && isapprox(m1_bigw.kappa4, -2.0f36; rtol = 1.0f-5)

        m1_tiny = velocity_moments(Float32[-1.0f-5, 1.0f-5], Float32[1.0f-30, 1.0f-30])
        @test isfinite(m1_tiny.M4) && isapprox(m1_tiny.M4, 1.0f-20; rtol = 1.0f-5)
        @test isfinite(m1_tiny.kappa4) && isapprox(m1_tiny.kappa4, -2.0f-20; rtol = 1.0f-5)

        # Zero-weight outliers must not underflow active moments
        m1_z12 = velocity_moments(Float32[-1.0f0, 1.0f0, 1.0f12], Float32[0.5f0, 0.5f0, 0.0f0])
        @test isapprox(m1_z12.M4, 1.0f0; rtol = 1.0f-5)
        @test isapprox(m1_z12.kappa4, -2.0f0; rtol = 1.0f-5)
        m1_z23 = velocity_moments(Float32[-1.0f0, 1.0f0, 1.0f23], Float32[0.5f0, 0.5f0, 0.0f0])
        @test isapprox(m1_z23.energy, 0.5f0; rtol = 1.0f-5)
        @test isapprox(m1_z23.temperature, 1.0f0; rtol = 1.0f-5)
        @test isapprox(m1_z23.M4, 1.0f0; rtol = 1.0f-5)

        # Zero-velocity particles with huge weights must not poison exponent maxima
        m1_zv = velocity_moments(
            Float32[-1.0f-25, 1.0f-25, 0.0f0], Float32[1.0f20, 1.0f20, 1.0f20])
        @test isapprox(m1_zv.energy, 1.0f-30; rtol = 1.0f-5)
        m1_zc = velocity_moments(
            Float32[0.0f0, 0.0f0, -1.0f-5, 1.0f-5], Float32[1.0f30, -1.0f30, 1.0f0, 1.0f0])
        @test isapprox(m1_zc.mass, 2.0f0; rtol = 1.0f-5)
        @test isapprox(m1_zc.temperature, 1.0f-10; rtol = 1.0f-5)
        @test isapprox(m1_zc.M4, 1.0f-20; rtol = 1.0f-5)
        @test isapprox(m1_zc.kappa4, -2.0f-20; rtol = 1.0f-5)

        # Near floatmax: finite energy despite mass * v_max overflow, and non-NaN on v - u overflow
        m1_mix = velocity_moments(Float32[0.0f0, 1.0f22], Float32[1.0f30, 1.0f-10])
        @test isapprox(m1_mix.energy, 0.5f34; rtol = 1.0f-5)
        @test isfinite(m1_mix.temperature) &&
              isapprox(m1_mix.temperature, 1.0f4; rtol = 1.0f-5)
        m1_asym = velocity_moments(Float32[-2.0f38, 2.0f38], Float32[0.9f0, 0.1f0])
        @test !isnan(m1_asym.temperature) && !isnan(m1_asym.M4) && !isnan(m1_asym.kappa4)
        m1_10 = velocity_moments(Float32[-1.0f10, 0.0f0, 1.0f10], Float32[0.25f0, 0.5f0, 0.25f0])
        @test isapprox(m1_10.temperature, 0.5f20; rtol = 1.0f-5)
        @test isinf(m1_10.M4) && m1_10.M4 > 0.0f0 && !isnan(m1_10.kappa4)
    else
        m1_big64 = velocity_moments(Float64[-1e50, 1e50], Float64[1e200, 1e200])
        @test isfinite(m1_big64.M4) && isapprox(m1_big64.M4, 1e200; rtol = 1e-12)
        @test isfinite(m1_big64.kappa4) && isapprox(m1_big64.kappa4, -2e200; rtol = 1e-12)

        m1_z82 = velocity_moments(Float64[-1.0, 1.0, 1.0e82], Float64[0.5, 0.5, 0.0])
        @test isapprox(m1_z82.M4, 1.0; rtol = 1e-12)
        @test isapprox(m1_z82.kappa4, -2.0; rtol = 1e-12)

        m1_zv64 = velocity_moments(
            Float64[-1.0e-180, 1.0e-180, 0.0], Float64[1.0e150, 1.0e150, 1.0e150])
        @test isapprox(m1_zv64.energy, 1.0e-210; rtol = 1e-12)

        m1_mix64 = velocity_moments(Float64[0.0, 1.0e140], Float64[1.0e200, 1.0e-100])
        @test isapprox(m1_mix64.energy, 0.5e180; rtol = 1e-12)
        @test isapprox(m1_mix64.temperature, 1.0e-20; rtol = 1e-12)
        @test isapprox(m1_mix64.M4, 1.0e260; rtol = 1e-12)

        m1_asym64 = velocity_moments(
            Float64[-floatmax(Float64) / 2, floatmax(Float64)], Float64[0.9, 0.1])
        @test !isnan(m1_asym64.temperature) && !isnan(m1_asym64.M4) &&
              !isnan(m1_asym64.kappa4)
    end

    # Non-power-of-2 scale family (factor 3 at 1e±8), floatmin, subnormals, -0.0, and 1-element
    m_lo = velocity_moments(T[-1, 1] .* T(3e-8), T[0.5, 0.5] .* T(3e-8))
    @test m_lo.mass == T(3e-8)
    @test isapprox(m_lo.energy, T(1.35e-23); rtol = 32 * eps(T))
    @test isapprox(m_lo.temperature, T(9e-16); rtol = 32 * eps(T))
    @test isapprox(m_lo.M4, T(8.1e-31); rtol = 32 * eps(T))
    @test isapprox(m_lo.kappa4, T(-1.62e-30); rtol = 32 * eps(T))

    m_hi = velocity_moments(T[-1, 1] .* T(3e8), T[0.5, 0.5] .* T(3e8))
    @test m_hi.mass == T(3e8)
    @test isapprox(m_hi.energy, T(1.35e25); rtol = 32 * eps(T))
    @test isapprox(m_hi.temperature, T(9e16); rtol = 32 * eps(T))
    @test isapprox(m_hi.M4, T(8.1e33); rtol = 32 * eps(T))
    @test isapprox(m_hi.kappa4, T(-1.62e34); rtol = 32 * eps(T))

    m_fmin = velocity_moments(T[-floatmin(T), floatmin(T)], T[floatmin(T), floatmin(T)])
    @test m_fmin.mass == T(2) * floatmin(T) && iszero(m_fmin.mean_velocity) &&
          isfinite(m_fmin.temperature)
    m_sub = velocity_moments(T[-nextfloat(zero(T)), nextfloat(zero(T))],
        T[nextfloat(zero(T)), nextfloat(zero(T))])
    @test m_sub.mass == T(2) * nextfloat(zero(T)) && iszero(m_sub.mean_velocity)
    m_one = velocity_moments(T[-zero(T)], T[one(T)])
    @test m_one.mass == one(T) && iszero(m_one.energy) && iszero(m_one.temperature) &&
          iszero(m_one.M4) && iszero(m_one.kappa4)

    # Error guards
    @test_throws r"^DimensionMismatch: velocity_moments: v has 5 particles, w has 4 weights$" velocity_moments(
        v, w[1:4])
    @test_throws r"^ArgumentError: velocity_moments requires at least one particle$" velocity_moments(
        T[], T[])
    @test_throws r"^ArgumentError: total weight must be positive and finite" velocity_moments(
        v, zeros(T, 5))
    @test_throws r"^ArgumentError: total weight must be positive and finite" velocity_moments(
        v, -w)
    @test_throws r"^ArgumentError: total weight must be positive and finite" velocity_moments(
        v, fill(T(NaN), 5))
    @test_throws r"^ArgumentError: velocity_moments requires finite velocities" velocity_moments(
        T[1.0, NaN], T[0.5, 0.5])
    @test_throws r"^ArgumentError: velocity_moments requires finite velocities" velocity_moments(
        T[1.0, Inf], T[0.5, 0.5])
end

@testset "velocity_moments 2D raw arrays and ParticleDistribution, $T" for T in (Float64, Float32)
    # Four symmetric particles at (±1, 0) and (0, ±2) shifted by mean (0.5, -0.25)
    v = T[1.5 -0.5 0.5 0.5;
          -0.25 -0.25 1.75 -2.25]
    w = fill(T(0.25), 4)
    m = velocity_moments(v, w)

    @test m.mass isa T && m.P1 isa T && m.P2 isa T &&
          m.momentum isa SVector{2, T} && m.mean_velocity isa SVector{2, T} &&
          m.energy isa T && m.temperature isa T &&
          m.T11 isa T && m.T22 isa T && m.T12 isa T && m.M4 isa T
    @test m.mass ≈ one(T)
    @test m.P1 ≈ T(0.5)
    @test m.P2 ≈ T(-0.25)
    @test m.momentum ≈ SVector{2, T}(T(0.5), T(-0.25))
    @test m.mean_velocity ≈ SVector{2, T}(T(0.5), T(-0.25))
    @test m.T11 ≈ T(0.5)
    @test m.T22 ≈ T(2.0)
    @test m.temperature ≈ T(1.25)
    @test abs(m.T12) ≤ 10 * eps(T)
    @test m.energy ≈ T(0.5) * (T(0.3125) + T(0.5) + T(2.0))
    @test m.M4 ≈ T(8.5)

    # Unequal weights of total mass 2 on an asymmetric set against BigFloat reference
    v2 = T[1.0 -2.0 0.5 3.0;
           0.5 1.0 -1.5 -0.25]
    w2 = T[0.2, 0.8, 0.4, 0.6]
    m2 = velocity_moments(v2, w2)
    vb, wb = big.(v2), big.(w2)
    M = sum(wb)
    P1 = sum(wb .* vb[1, :])
    P2 = sum(wb .* vb[2, :])
    c = vb .- [P1; P2] ./ M
    r2 = c[1, :] .^ 2 .+ c[2, :] .^ 2
    T11 = sum(wb .* c[1, :] .^ 2) / M
    T22 = sum(wb .* c[2, :] .^ 2) / M
    expected = (mass = M, P1 = P1, P2 = P2,
        energy = sum(wb .* (vb[1, :] .^ 2 .+ vb[2, :] .^ 2)) / 2,
        temperature = (T11 + T22) / 2,
        T11 = T11, T22 = T22,
        T12 = sum(wb .* c[1, :] .* c[2, :]) / M,
        M4 = sum(wb .* r2 .^ 2) / M)
    for key in keys(expected)
        @test isapprox(getproperty(m2, key), T(expected[key]); rtol = 32 * eps(T))
    end
    @test isapprox(m2.momentum, SVector{2, T}(T(P1), T(P2)); rtol = 32 * eps(T))
    @test isapprox(m2.mean_velocity, SVector{2, T}(T(P1 / M), T(P2 / M)); rtol = 32 *
                                                                                 eps(T))

    # ParticleDistribution 2D overload matches array overload
    pdist = make_particles(T, v2, w2)
    mp = velocity_moments(pdist)
    for key in keys(expected)
        @test isapprox(getproperty(mp, key), getproperty(m2, key); rtol = 8 * eps(T))
    end

    # Extreme finite scales in 2D: finite moments stay finite, true overflow gives +Inf not NaN
    if T === Float32
        v2_ref = Float32[-1.5 0.5 2.0; 1.0 -0.5 0.5]
        w2_ref = Float32[0.3, 0.5, 0.2]
        m2_vonly = velocity_moments(v2_ref .* 1.0f8, w2_ref)
        m2_both = velocity_moments(v2_ref .* 1.0f8, w2_ref .* 1.0f8)
        @test isfinite(m2_both.M4)
        @test isapprox(m2_both.M4, m2_vonly.M4; rtol = 1.0f-5)

        # 2D zero-weight outlier must not underflow active M4
        m2_z12 = velocity_moments(
            Float32[-1.0f0 1.0f0 1.0f12; 0.0f0 0.0f0 0.0f0], Float32[0.5f0, 0.5f0, 0.0f0])
        @test isapprox(m2_z12.M4, 1.0f0; rtol = 1.0f-5)

        # 2D overflow in v1 - u1 keeps T22 == 0 and avoids NaN in T11, temperature, M4
        m2_asym = velocity_moments(
            Float32[-2.0f38 2.0f38; 0.0f0 0.0f0], Float32[0.9f0, 0.1f0])
        @test m2_asym.T22 == 0.0f0
        @test m2_asym.T12 == 0.0f0
        @test !isnan(m2_asym.T11) && !isnan(m2_asym.temperature) && !isnan(m2_asym.M4)
    else
        m2_inf = velocity_moments(Float64[1e150 -1e150; 0.0 0.0], Float64[1e-150, 1e-150])
        @test !isnan(m2_inf.M4) && isinf(m2_inf.M4) && m2_inf.M4 > 0
        @test isfinite(m2_inf.T11) && isapprox(m2_inf.T11, 1e300; rtol = 1e-12)

        m2_asym64 = velocity_moments(
            Float64[-floatmax(Float64) / 2 floatmax(Float64); 0.0 0.0], Float64[0.9, 0.1])
        @test m2_asym64.T22 == 0.0 && m2_asym64.T12 == 0.0
        @test !isnan(m2_asym64.T11) && !isnan(m2_asym64.temperature) && !isnan(m2_asym64.M4)
    end

    # Error guards
    @test_throws r"^DimensionMismatch: velocity_moments for a velocity matrix requires 2 velocity rows" velocity_moments(
        zeros(T, 3, 4), w)
    @test_throws r"^DimensionMismatch: velocity_moments: v has 4 particles, w has 3 weights$" velocity_moments(
        v, ones(T, 3))
    @test_throws r"^ArgumentError: velocity_moments requires at least one particle$" velocity_moments(
        zeros(T, 2, 0), T[])
    @test_throws r"^ArgumentError: total weight must be positive and finite" velocity_moments(
        v, zeros(T, 4))
    @test_throws r"^ArgumentError: total weight must be positive and finite" velocity_moments(
        v, fill(T(NaN), 4))
    @test_throws r"^ArgumentError: velocity_moments requires finite velocities" velocity_moments(
        T[1.0 Inf; 0.0 0.0], T[0.5, 0.5])
    @test_throws r"^DimensionMismatch: velocity_moments supports 1D and 2D velocity spaces" velocity_moments(
        ParticleDistribution(1, 3, 4))
end

@testset "velocity_moments SplineDistribution and particle-spline agreement, $T" for T in (
    Float64, Float32)
    # 1D Gaussian: exact moments and vanishing excess cumulants kappa3 == kappa4 == 0
    s1 = make_1d_spline(T, 64, 10.0)
    n0, u0, T0 = T(1.5), T(0.35), T(1.25)
    g1(v) = n0 / sqrt(T(2) * T(π) * T0) * exp(-(v - u0)^2 / (T(2) * T0))
    l2_projection!(s1.coefficients, s1.quadrature, g1)
    m1 = velocity_moments(s1)
    @test m1.mass isa T && m1.kappa4 isa T
    tol_g = T === Float64 ? 1e-8 : 1e-4
    @test isapprox(m1.mass, n0; rtol = tol_g)
    @test isapprox(m1.momentum, n0 * u0; rtol = tol_g)
    @test isapprox(m1.mean_velocity, u0; rtol = tol_g)
    @test isapprox(m1.temperature, T0; rtol = tol_g)
    @test isapprox(m1.energy, n0 * (u0^2 + T0) / T(2); rtol = tol_g)
    @test isapprox(m1.M4, T(3) * T0^2; rtol = tol_g)
    @test abs(m1.kappa3) ≤ tol_g
    @test abs(m1.kappa4) ≤ tol_g

    # 1D particle-spline exact moment agreement on clamped p >= 2 basis to 64 * eps(T)
    rng = StableRNG(20261214)
    vp1 = T.(randn(rng, 256) .* 0.8 .+ 0.3)
    wp1 = T.(0.5 .+ rand(rng, 256))
    wp1 ./= sum(wp1)
    wp1 .*= T(1.3)
    pdist1 = make_particles(T, reshape(vp1, 1, :), wp1)
    s1_proj = make_1d_spline(T, 20, 6.0; p = 3)
    projection(vp1, pdist1, s1_proj)
    mp1 = velocity_moments(pdist1)
    ms1 = velocity_moments(s1_proj)
    @test isapprox(ms1.mass, mp1.mass; rtol = 64 * eps(T))
    @test isapprox(ms1.momentum, mp1.momentum; rtol = 64 * eps(T))
    @test isapprox(ms1.energy, mp1.energy; rtol = 64 * eps(T))

    # 2D Gaussian: exact moments
    s2 = make_2d_spline(T, 24, 7.0)
    u1, u2 = T(0.25), T(-0.3)
    σ1², σ2² = T(0.8), T(1.3)
    g2(v) = n0 / (T(2) * T(π) * sqrt(σ1² * σ2²)) *
            exp(-(v[1] - u1)^2 / (T(2) * σ1²) - (v[2] - u2)^2 / (T(2) * σ2²))
    l2_projection!(s2.coefficients, s2.quadrature, g2)
    m2 = velocity_moments(s2)
    @test m2.mass isa T && m2.momentum isa SVector{2, T} &&
          m2.mean_velocity isa SVector{2, T}
    tol_2d = T === Float64 ? 1e-6 : 2e-4
    @test isapprox(m2.mass, n0; rtol = tol_2d)
    @test isapprox(m2.P1, n0 * u1; rtol = tol_2d)
    @test isapprox(m2.P2, n0 * u2; rtol = tol_2d)
    @test isapprox(m2.T11, σ1²; rtol = tol_2d)
    @test isapprox(m2.T22, σ2²; rtol = tol_2d)
    @test isapprox(m2.temperature, (σ1² + σ2²) / T(2); rtol = tol_2d)
    @test abs(m2.T12) ≤ tol_2d
    @test isapprox(m2.energy, n0 * (u1^2 + u2^2 + σ1² + σ2²) / T(2); rtol = tol_2d)

    # 2D particle-spline exact moment agreement on clamped p >= 2 basis to 64 * eps(T)
    vp2 = T.(randn(rng, 2, 200) .* 0.7 .+ [0.2; -0.15])
    wp2 = T.(0.4 .+ rand(rng, 200))
    wp2 ./= sum(wp2)
    wp2 .*= T(1.2)
    pdist2 = make_particles(T, vp2, wp2)
    s2_proj = make_2d_spline(T, 12, 6.0; p = 2)
    projection(vp2, pdist2, s2_proj)
    mp2 = velocity_moments(pdist2)
    ms2 = velocity_moments(s2_proj)
    @test isapprox(ms2.mass, mp2.mass; rtol = 64 * eps(T))
    @test isapprox(ms2.P1, mp2.P1; rtol = 64 * eps(T))
    @test isapprox(ms2.P2, mp2.P2; rtol = 64 * eps(T))
    @test isapprox(ms2.energy, mp2.energy; rtol = 64 * eps(T))

    # Extreme-scale spline velocity_moments preserve scale-invariant central moments
    scale_sp = T === Float64 ? 1e160 : 1.0f25
    s1_scaled = deepcopy(s1)
    s1_scaled.coefficients .*= scale_sp
    m1_sc = velocity_moments(s1_scaled)
    @test isfinite(m1_sc.temperature) && isfinite(m1_sc.M4) && isfinite(m1_sc.kappa4)
    @test isapprox(m1_sc.temperature, m1.temperature; rtol = 64 * eps(T))
    @test isapprox(m1_sc.M4, m1.M4; rtol = 64 * eps(T))

    s2_scaled = deepcopy(s2)
    s2_scaled.coefficients .*= scale_sp
    m2_sc = velocity_moments(s2_scaled)
    @test isfinite(m2_sc.temperature) && isfinite(m2_sc.M4)
    @test isapprox(m2_sc.temperature, m2.temperature; rtol = 64 * eps(T))
    @test isapprox(m2_sc.M4, m2.M4; rtol = 64 * eps(T))

    # Zero-density spline nodes at extreme velocities must not poison active moments
    v_far = T === Float64 ? 1.0e160 : 1.0f23
    m_ext = GeneralMesh(T[-1, 0, 1, v_far])
    b_ext = BSplineBasis(m_ext, 2, Free())
    q_ext = SplineQuadrature(b_ext)
    sd_ext = SplineDistribution(1, 1, b_ext, q_ext, T[1, 1, 0, 0, 0])
    m_act = GeneralMesh(T[-1, 0, 1])
    b_act = BSplineBasis(m_act, 2, Free())
    q_act = SplineQuadrature(b_act)
    sd_act = SplineDistribution(1, 1, b_act, q_act, T[1, 1, 0, 0])
    me_ext = velocity_moments(sd_ext)
    me_act = velocity_moments(sd_act)
    @test isapprox(me_ext.energy, me_act.energy; rtol = 32 * eps(T))
    @test isapprox(me_ext.temperature, me_act.temperature; rtol = 32 * eps(T))
    @test isapprox(me_ext.M4, me_act.M4; rtol = 32 * eps(T))

    B2_ext = TensorProductBasis((b_ext, b_ext))
    c2_ext = zeros(T, size(B2_ext)...)
    c2_ext[1:2, 1:2] .= one(T)
    sd2_ext = SplineDistribution(1, 2, B2_ext, TensorProductQuadrature(B2_ext), c2_ext)
    B2_act = TensorProductBasis((b_act, b_act))
    c2_act = zeros(T, size(B2_act)...)
    c2_act[1:2, 1:2] .= one(T)
    sd2_act = SplineDistribution(1, 2, B2_act, TensorProductQuadrature(B2_act), c2_act)
    me2_ext = velocity_moments(sd2_ext)
    me2_act = velocity_moments(sd2_act)
    @test isapprox(me2_ext.energy, me2_act.energy; rtol = 32 * eps(T))
    @test isapprox(me2_ext.temperature, me2_act.temperature; rtol = 32 * eps(T))
    @test isapprox(me2_ext.M4, me2_act.M4; rtol = 32 * eps(T))

    # Error guards on SplineDistribution
    s_zero = make_1d_spline(T, 8, 4.0)
    @test_throws r"^ArgumentError: total mass must be positive and finite" velocity_moments(s_zero)
    s_neg = make_1d_spline(T, 8, 4.0)
    s_neg.coefficients .= -one(T)
    @test_throws r"^ArgumentError: total mass must be positive and finite" velocity_moments(s_neg)
    s_nan = make_1d_spline(T, 8, 4.0)
    s_nan.coefficients .= T(NaN)
    @test_throws r"^ArgumentError: velocity_moments requires finite spline values" velocity_moments(s_nan)

    ax3 = BSplineBasis(UniformMesh(4, T(-2) .. T(2)), 2, Free())
    B3 = TensorProductBasis((ax3, ax3, ax3))
    s3 = SplineDistribution(1, 3, B3, TensorProductQuadrature(B3), ones(T, size(B3)...))
    @test_throws r"^DimensionMismatch: velocity_moments supports 1D and 2D spline distributions" velocity_moments(s3)
end

@testset "relative_entropy, fisher_information, positivity_metrics, density_errors, $T" for T in (
    Float64, Float32)
    # 1D Gaussian (n != 1, u != 0, T != 1)
    s1 = make_1d_spline(T, 80, 9.0)
    n0, u0, T0 = T(1.6), T(0.4), T(1.2)
    g1(v) = n0 / sqrt(T(2) * T(π) * T0) * exp(-(v - u0)^2 / (T(2) * T0))
    l2_projection!(s1.coefficients, s1.quadrature, g1)

    H1 = relative_entropy(s1)
    @test H1 isa T
    @test abs(H1) ≤ (T === Float64 ? 1e-10 : 1e-4)
    # Control against raw S_h (relative entropy vanishes on a Maxwellian while S_h does not)
    @test abs(CollisionEntropy(s1)()) > T(0.5)

    # 2-arg relative_entropy against shifted/scaled Gaussian matches exact KL divergence
    u_ref, T_ref = T(-0.2), T(1.8)
    g_ref(v) = n0 / sqrt(T(2) * T(π) * T_ref) * exp(-(v - u_ref)^2 / (T(2) * T_ref))
    H_kl_exact = n0 * T(0.5) * (log(T_ref / T0) + (T0 + (u0 - u_ref)^2) / T_ref - one(T))
    H1_ref = relative_entropy(s1, g_ref)
    @test H1_ref isa T
    @test isapprox(H1_ref, H_kl_exact; rtol = T === Float64 ? 1e-7 : 1e-3)

    # 1D Fisher information I(M) = n * d / T = n / T
    I1 = fisher_information(s1)
    @test I1 isa T
    @test isapprox(I1, n0 / T0; rtol = T === Float64 ? 1e-6 : 1e-3)

    # Positivity on strictly positive resolved spline (no far-tail Gibbs undershoot)
    s_pos = make_1d_spline(T, 32, 4.0)
    l2_projection!(s_pos.coefficients, s_pos.quadrature, g1)
    pm1 = positivity_metrics(s_pos)
    @test pm1.min_value isa T && pm1.negative_mass_fraction isa T
    @test pm1.min_value > zero(T)
    @test pm1.negative_mass_fraction == zero(T)

    # Exact sign-changing spline: f(v) = v + 0.5 on [-1, 1] with knot at -0.5
    # M = ∫_{-1}^1 (v + 0.5) dv = 1, M_- = ∫_{-1}^{-0.5} -(v + 0.5) dv = 1/8 = 0.125
    s_sign = make_1d_spline(T, 4, 1.0; p = 2)
    l2_projection!(s_sign.coefficients, s_sign.quadrature, v -> v + T(0.5))
    pm_sign = positivity_metrics(s_sign)
    @test isapprox(pm_sign.negative_mass_fraction, T(0.125); rtol = 32 * eps(T))
    x_first = first(quadrature_nodes(s_sign.quadrature))
    @test isapprox(pm_sign.min_value, x_first + T(0.5); rtol = 32 * eps(T))

    # Density errors on exact spline and constant-shifted reference
    err_zero = density_errors(s1, v -> s1.spline(v))
    @test err_zero.L1 isa T && err_zero.L2 isa T && err_zero.Linf isa T
    @test err_zero.L1 ≤ 64 * eps(T) && err_zero.L2 ≤ 64 * eps(T) &&
          err_zero.Linf ≤ 64 * eps(T)
    shift = T(0.125)
    err_shift = density_errors(s1, v -> s1.spline(v) + shift)
    @test isapprox(err_shift.Linf, shift; rtol = 64 * eps(T))
    @test isapprox(err_shift.L1, shift * T(18); rtol = 64 * eps(T))
    @test isapprox(err_shift.L2, shift * sqrt(T(18)); rtol = 64 * eps(T))

    # 2D Gaussian (isotropic + anisotropic)
    s2 = make_2d_spline(T, 48, 7.0; p = 4)
    T2 = T(1.0)
    u2 = (T(0.15), T(-0.2))
    g2_iso(v) = n0 / (T(2) * T(π) * T2) *
                exp(-((v[1] - u2[1])^2 + (v[2] - u2[2])^2) / (T(2) * T2))
    l2_projection!(s2.coefficients, s2.quadrature, g2_iso)

    H2 = relative_entropy(s2)
    @test H2 isa T
    @test abs(H2) ≤ (T === Float64 ? 1e-10 : 1e-4)
    @test abs(CollisionEntropy(s2)()) > T(1.0)

    I2 = fisher_information(s2)
    @test I2 isa T
    @test isapprox(I2, T(2) * n0 / T2; rtol = T === Float64 ? 1e-6 : 1e-3)

    # 2D anisotropic Gaussian: exact H(f | M) = n * log((σ1² + σ2²) / (2 σ1 σ2)), I = n*(1/σ1² + 1/σ2²)
    σ1², σ2² = T(0.6), T(1.0)
    g2_aniso(v) = n0 / (T(2) * T(π) * sqrt(σ1² * σ2²)) *
                  exp(-v[1]^2 / (T(2) * σ1²) - v[2]^2 / (T(2) * σ2²))
    l2_projection!(s2.coefficients, s2.quadrature, g2_aniso)
    H2_exact = n0 * log((σ1² + σ2²) / (T(2) * sqrt(σ1² * σ2²)))
    @test isapprox(relative_entropy(s2), H2_exact; rtol = T === Float64 ? 1e-6 : 1e-3)
    @test isapprox(fisher_information(s2), n0 * (inv(σ1²) + inv(σ2²));
        rtol = T === Float64 ? 1e-6 : 1e-3)

    # 2D 2-arg relative_entropy against a distinct 2D Gaussian matches exact KL divergence
    σ1_ref, σ2_ref = T(1.2), T(1.4)
    u2_ref = (T(-0.2), T(0.25))
    g2_ref(v) = n0 / (T(2) * T(π) * sqrt(σ1_ref * σ2_ref)) *
                exp(-(v[1] - u2_ref[1])^2 / (T(2) * σ1_ref) -
                    (v[2] - u2_ref[2])^2 / (T(2) * σ2_ref))
    H2_kl_exact = n0 * T(0.5) *
                  (log(σ1_ref / σ1²) + (σ1² + u2_ref[1]^2) / σ1_ref - one(T) +
                   log(σ2_ref / σ2²) + (σ2² + u2_ref[2]^2) / σ2_ref - one(T))
    H2_ref = relative_entropy(s2, g2_ref)
    @test H2_ref isa T
    @test isapprox(H2_ref, H2_kl_exact; rtol = T === Float64 ? 1e-6 : 1e-3)
    @test abs(CollisionEntropy(s2)() - H2_kl_exact) > T(1.0)

    # 2D sign-changing positivity_metrics: f(v1, v2) = 0.5 * (v1 + 0.5) on [-1, 1]^2
    s2_sign = make_2d_spline(T, 4, 1.0; p = 2)
    l2_projection!(s2_sign.coefficients, s2_sign.quadrature, v -> T(0.5) * (v[1] + T(0.5)))
    pm2_sign = positivity_metrics(s2_sign)
    @test pm2_sign.min_value isa T && pm2_sign.negative_mass_fraction isa T
    @test isapprox(pm2_sign.negative_mass_fraction, T(0.125); rtol = 32 * eps(T))
    x1_first = first(quadrature_nodes(first(quadratures(s2_sign.quadrature))))
    @test isapprox(pm2_sign.min_value, T(0.5) * (x1_first + T(0.5)); rtol = 32 * eps(T))

    # 2D density_errors with constant shift on [-1, 1]^2 (area 4)
    e2_shift = density_errors(s2_sign, v -> s2_sign.spline(v) + shift)
    @test isapprox(e2_shift.Linf, shift; rtol = 64 * eps(T))
    @test isapprox(e2_shift.L1, shift * T(4); rtol = 64 * eps(T))
    @test isapprox(e2_shift.L2, shift * T(2); rtol = 64 * eps(T))

    # Single-evaluation and mixed-precision promotion for 2-arg relative_entropy and density_errors
    n_q1 = length(quadrature_nodes(s1.quadrature))
    calls_1d = Ref(0)
    relative_entropy(s1, v -> (calls_1d[] += 1; g_ref(v)))
    @test calls_1d[] == n_q1
    calls_1d[] = 0
    density_errors(s1, v -> (calls_1d[] += 1; g_ref(v)))
    @test calls_1d[] == n_q1

    q2_1, q2_2 = quadratures(s2_sign.quadrature)
    n_q2 = length(quadrature_nodes(q2_1)) * length(quadrature_nodes(q2_2))
    calls_2d = Ref(0)
    density_errors(s2_sign, v -> (calls_2d[] += 1; one(T)))
    @test calls_2d[] == n_q2
    calls_2d[] = 0
    relative_entropy(s2_sign, v -> (calls_2d[] += 1; one(T)))
    @test calls_2d[] == n_q2

    if T === Float32
        H_mixed = relative_entropy(s1, v -> v < -8.0f0 ? 1.0f0 : 1.0)
        @test H_mixed isa Float64
        de_mixed = density_errors(s1, v -> v < -8.0f0 ? 1.0f0 : 1.0)
        @test de_mixed.L1 isa Float64 && de_mixed.L2 isa Float64 &&
              de_mixed.Linf isa Float64
    end

    # Extreme finite scales for fisher_information, density_errors, and relative_entropy
    s_hi_val = T === Float64 ? 1e160 : 1.0f25
    s_lo_val = T === Float64 ? 1e-162 : 1.0f-25
    I2_aniso = fisher_information(s2)
    for sc in (s_hi_val, s_lo_val)
        s1_sc = deepcopy(s1)
        s1_sc.coefficients .*= sc
        I1_sc = fisher_information(s1_sc)
        @test I1_sc isa T && isfinite(I1_sc) && I1_sc > zero(T)
        @test isapprox(I1_sc, sc * I1; rtol = T === Float64 ? 1e-12 : 1e-5)
        de1_sc = density_errors(s1_sc, v -> sc * g1(v))
        @test isfinite(de1_sc.L1) && isfinite(de1_sc.L2) && isfinite(de1_sc.Linf)
        @test de1_sc.L2 > zero(T)
        H1_sc = relative_entropy(s1_sc)
        @test H1_sc isa T && isfinite(H1_sc)

        s2_sc = deepcopy(s2)
        s2_sc.coefficients .*= sc
        I2_sc = fisher_information(s2_sc)
        @test I2_sc isa T && isfinite(I2_sc) && I2_sc > zero(T)
        @test isapprox(I2_sc, sc * I2_aniso; rtol = T === Float64 ? 1e-12 : 1e-5)
        de2_sc = density_errors(s2_sc, v -> sc * g2_aniso(v))
        @test isfinite(de2_sc.L1) && isfinite(de2_sc.L2) && isfinite(de2_sc.Linf)
        @test de2_sc.L2 > zero(T)
        pm2_sc = positivity_metrics(s2_sc)
        @test isfinite(pm2_sc.min_value) && isfinite(pm2_sc.negative_mass_fraction)
    end

    # Non-power-of-2 1e±8 * 3 domain scales for relative_entropy and fisher_information
    for sc_dom in (T(3e-8), T(3e8))
        b_d = BSplineBasis(UniformMesh(40, (-T(6) * sc_dom) .. (T(6) * sc_dom)), 3, Free())
        s_d = SplineDistribution(1, 1, b_d, SplineQuadrature(b_d), zeros(T, nbasis(b_d)))
        l2_projection!(s_d.coefficients, s_d.quadrature,
            v -> exp(-(v / sc_dom)^2 / T(2)) / (sqrt(T(2) * T(π)) * sc_dom))
        @test isfinite(relative_entropy(s_d)) &&
              abs(relative_entropy(s_d)) ≤ (T === Float64 ? 1e-8 : 1e-3)
        @test isapprox(fisher_information(s_d), inv(sc_dom * sc_dom);
            rtol = T === Float64 ? 1e-5 : 1e-2)
    end

    # Extreme domain scales: relative_entropy on [-6e19, 6e19] / [-6e153, 6e153] and
    # fisher_information on [-6e-20, 6e-20] / [-6e-154, 6e-154]
    σ_hi = T === Float64 ? 1.0e153 : 1.0f19
    b_hi = BSplineBasis(UniformMesh(32, (-T(6) * σ_hi) .. (T(6) * σ_hi)), 3, Free())
    s_hi_dom = SplineDistribution(
        1, 1, b_hi, SplineQuadrature(b_hi), zeros(T, nbasis(b_hi)))
    l2_projection!(s_hi_dom.coefficients, s_hi_dom.quadrature,
        v -> exp(-(v / σ_hi)^2 / T(2)) / (sqrt(T(2) * T(π)) * σ_hi))
    H_hi_dom = relative_entropy(s_hi_dom)
    @test H_hi_dom isa T && isfinite(H_hi_dom) &&
          abs(H_hi_dom) ≤ (T === Float64 ? 1e-7 : 1e-3)
    pm_hi = positivity_metrics(s_hi_dom)
    @test isfinite(pm_hi.min_value) && isfinite(pm_hi.negative_mass_fraction)

    B2_hi = TensorProductBasis((b_hi, b_hi))
    s2_hi_dom = SplineDistribution(
        1, 2, B2_hi, TensorProductQuadrature(B2_hi), zeros(T, size(B2_hi)...))
    # Mass = σ_hi (so f ~ 1 / (2π σ_hi) stays normal in Float32/Float64 while W1 * W2 ~ σ_hi^2)
    l2_projection!(s2_hi_dom.coefficients, s2_hi_dom.quadrature,
        v -> exp(-((v[1] / σ_hi)^2 + (v[2] / σ_hi)^2) / T(2)) / (T(2) * T(π) * σ_hi))
    H2_hi_dom = relative_entropy(s2_hi_dom)
    @test H2_hi_dom isa T && isfinite(H2_hi_dom) &&
          abs(H2_hi_dom) ≤ (T === Float64 ? 1e-6 * σ_hi : 1e-2 * σ_hi)
    pm2_hi = positivity_metrics(s2_hi_dom)
    @test isfinite(pm2_hi.min_value) && isfinite(pm2_hi.negative_mass_fraction)
    de2_hi = density_errors(s2_hi_dom,
        v -> exp(-((v[1] / σ_hi)^2 + (v[2] / σ_hi)^2) / T(2)) / (T(2) * T(π) * σ_hi))
    @test isfinite(de2_hi.L1) && isfinite(de2_hi.L2) && isfinite(de2_hi.Linf)

    σ_lo = T === Float64 ? 1.0e-154 : 1.0f-20
    b_lo = BSplineBasis(UniformMesh(32, (-T(6) * σ_lo) .. (T(6) * σ_lo)), 3, Free())
    s_lo_dom = SplineDistribution(
        1, 1, b_lo, SplineQuadrature(b_lo), zeros(T, nbasis(b_lo)))
    # Mass = σ_lo, f ~ O(1), df ~ O(1/σ_lo), so df^2/|f| overflows while w * df^2/|f| is finite
    l2_projection!(s_lo_dom.coefficients, s_lo_dom.quadrature,
        v -> exp(-(v / σ_lo)^2 / T(2)) / sqrt(T(2) * T(π)))
    I_lo_dom = fisher_information(s_lo_dom)
    @test I_lo_dom isa T && isfinite(I_lo_dom) &&
          isapprox(I_lo_dom, inv(σ_lo); rtol = T === Float64 ? 1e-5 : 1e-2)

    # Narrow-core splines where z^2 / 2 overflows T while w * f * z^2 / 2 is finite (no 0*Inf = NaN)
    if T === Float32
        m_nc = GeneralMesh(Float32[-1.0f0, -1.0f-20, 0.0f0, 1.0f-20, 1.0f0])
        b_nc = BSplineBasis(m_nc, 1, Free())
        q_nc = SplineQuadrature(b_nc)
        c_nan = Float32[
            nextfloat(0.0f0), nextfloat(0.0f0), 1.0f20, nextfloat(0.0f0), nextfloat(0.0f0)]
        h_nc_nan = relative_entropy(SplineDistribution(1, 1, b_nc, q_nc, c_nan))
        @test h_nc_nan isa Float32 && isfinite(h_nc_nan)

        c_fin = Float32[1.0f-41, 1.0f-41, 1.0f20, 1.0f-41, 1.0f-41]
        h_nc_fin = relative_entropy(SplineDistribution(1, 1, b_nc, q_nc, c_fin))
        @test h_nc_fin isa Float32 && isfinite(h_nc_fin)

        B2_nc = TensorProductBasis((b_nc, b_nc))
        c2_nan = fill(nextfloat(0.0f0), size(B2_nc)...)
        c2_nan[3, 3] = 1.0f38
        h2_nc_nan = relative_entropy(
            SplineDistribution(1, 2, B2_nc, TensorProductQuadrature(B2_nc), c2_nan))
        @test h2_nc_nan isa Float32 && isfinite(h2_nc_nan)

        c2_fin = fill(1.0f-41, size(B2_nc)...)
        c2_fin[3, 3] = 1.0f38
        h2_nc_fin = relative_entropy(
            SplineDistribution(1, 2, B2_nc, TensorProductQuadrature(B2_nc), c2_fin))
        @test h2_nc_fin isa Float32 && isfinite(h2_nc_fin)
    else
        m_nc64 = GeneralMesh(Float64[-1.0, -1.0e-154, 0.0, 1.0e-154, 1.0])
        b_nc64 = BSplineBasis(m_nc64, 1, Free())
        q_nc64 = SplineQuadrature(b_nc64)
        c_nan64 = Float64[
            nextfloat(0.0), nextfloat(0.0), 1.0e154, nextfloat(0.0), nextfloat(0.0)]
        h_nc_nan64 = relative_entropy(SplineDistribution(1, 1, b_nc64, q_nc64, c_nan64))
        @test h_nc_nan64 isa Float64 && isfinite(h_nc_nan64)

        c_fin64 = Float64[1.0e-311, 1.0e-311, 1.0e154, 1.0e-311, 1.0e-311]
        h_nc_fin64 = relative_entropy(SplineDistribution(1, 1, b_nc64, q_nc64, c_fin64))
        @test h_nc_fin64 isa Float64 && isfinite(h_nc_fin64)

        B2_nc64 = TensorProductBasis((b_nc64, b_nc64))
        c2_nan64 = fill(nextfloat(0.0), size(B2_nc64)...)
        c2_nan64[3, 3] = 1.0e307
        h2_nc_nan64 = relative_entropy(
            SplineDistribution(1, 2, B2_nc64, TensorProductQuadrature(B2_nc64), c2_nan64))
        @test h2_nc_nan64 isa Float64 && isfinite(h2_nc_nan64)
    end

    # Edge refusals: zero/non-finite quadrature node, degenerate T <= 0, invalid ref
    s_zero = make_1d_spline(T, 8, 4.0)
    @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" relative_entropy(s_zero)
    @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" relative_entropy(
        s_zero, v -> one(T))
    @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" fisher_information(s_zero)

    s_nan = make_1d_spline(T, 8, 4.0)
    s_nan.coefficients .= T(NaN)
    @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" fisher_information(s_nan)
    @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" relative_entropy(
        s_nan, v -> one(T))
    @test_throws r"^ArgumentError: positivity_metrics requires finite spline values" positivity_metrics(s_nan)
    @test_throws r"^ArgumentError: density_errors requires finite spline and reference values" density_errors(
        s_nan, v -> one(T))
    @test_throws r"^ArgumentError: density_errors requires finite spline and reference values" density_errors(
        s1, v -> T(NaN))

    # Negative total mass with non-zero finite quadrature values (1D and 2D)
    s1_neg = make_1d_spline(T, 4, 1.0; p = 2)
    s1_neg.coefficients .= -one(T)
    @test_throws r"^DomainError with .*:\nrelative_entropy requires positive finite total mass$" relative_entropy(s1_neg)
    s2_neg = make_2d_spline(T, 4, 1.0; p = 2)
    s2_neg.coefficients .= -one(T)
    @test_throws r"^DomainError with .*:\nrelative_entropy requires positive finite total mass$" relative_entropy(s2_neg)

    # Degenerate T <= 0 with positive mass (1D and 2D)
    # 1D: f(v) = 1.5 - 3 * v^2 on [-1, 1] => M = 1, T = -0.2 < 0
    s_degT = make_1d_spline(T, 4, 1.0; p = 2)
    l2_projection!(s_degT.coefficients, s_degT.quadrature, v -> T(1.5) - T(3) * v^2)
    @test velocity_moments(s_degT).mass > zero(T)
    @test velocity_moments(s_degT).temperature < zero(T)
    @test_throws r"^DomainError with .*:\nrelative_entropy requires positive finite temperature$" relative_entropy(s_degT)

    # 2D: f(v1, v2) = (1.5 - 3 v1^2)(1.5 - 3 v2^2) on [-1, 1]^2 => M = 1, T11 = T22 = -0.2 < 0
    s2_degT = make_2d_spline(T, 4, 1.0; p = 2)
    l2_projection!(s2_degT.coefficients, s2_degT.quadrature,
        v -> (T(1.5) - T(3) * v[1]^2) * (T(1.5) - T(3) * v[2]^2))
    @test velocity_moments(s2_degT).mass > zero(T)
    @test velocity_moments(s2_degT).temperature < zero(T)
    @test_throws r"^DomainError with .*:\nrelative_entropy requires positive finite temperature$" relative_entropy(s2_degT)

    # Non-positive reference in relative_entropy(sdist, eq_func)
    @test_throws r"^DomainError with .*:\nreference density in relative_entropy must be positive and finite" relative_entropy(
        s1, v -> zero(T))
    @test_throws r"^DomainError with .*:\nreference density in relative_entropy must be positive and finite" relative_entropy(
        s1, v -> -one(T))
    @test_throws r"^DomainError with .*:\nreference density in relative_entropy must be positive and finite" relative_entropy(
        s1, v -> T(NaN))
end

@testset "discrete_h_residual, $T" for T in (Float64, Float32)
    S_dec = T[-1.0, -1.3, -1.5, -1.55]
    r = discrete_h_residual(S_dec)
    @test eltype(r.increments) === T && r.max_increase isa T && r.monotone isa Bool
    @test r.increments ≈ T[-0.3, -0.2, -0.05]
    @test r.max_increase == zero(T)
    @test r.monotone

    S_bad = T[-1.0, -1.5, -1.25, -1.75]
    rb = discrete_h_residual(S_bad)
    @test rb.increments ≈ T[-0.5, 0.25, -0.5]
    @test isapprox(rb.max_increase, T(0.25); rtol = 8 * eps(T))
    @test !rb.monotone
    @test discrete_h_residual(S_bad; atol = T(0.3)).monotone

    S_flat = fill(T(-2.0), 4)
    rf = discrete_h_residual(S_flat)
    @test all(iszero, rf.increments) && rf.max_increase == zero(T) && rf.monotone

    # Float64 atol is not silently narrowed to Float32 (rounding up to 1.0f0, underflow to 0, or overflow to Inf)
    if T === Float32
        @test !discrete_h_residual(Float32[0.0f0, 1.0f0]; atol = 1.0 - 1e-10).monotone
        @test !discrete_h_residual(Float32[0.0f0, 1.0f-44]; atol = 1e-50).monotone
        @test discrete_h_residual(Float32[0.0f0, 1.0f-44]; atol = 1e-43).monotone
        @test discrete_h_residual(Float32[0.0f0, 1.0f38]; atol = 1e40).monotone
        @test !discrete_h_residual(Float32[0.0f0, 1.0f38]; atol = 1e37).monotone
    end

    # Error guards
    @test_throws r"^ArgumentError: discrete_h_residual requires at least two entropy samples" discrete_h_residual(
        T[])
    @test_throws r"^ArgumentError: discrete_h_residual requires at least two entropy samples" discrete_h_residual(
        T[-1.0])
    @test_throws r"^ArgumentError: discrete_h_residual requires finite entropy values$" discrete_h_residual(
        T[-1.0, NaN])
    @test_throws r"^ArgumentError: atol must be non-negative and finite" discrete_h_residual(
        S_dec; atol = -T(1e-3))
end

@testset "decay_rate and anisotropy_decay_rate, $T" for T in (Float64, Float32)
    t = collect(range(zero(T), one(T); length = 51))
    λ_true = T(8)
    T_eq = T(0.4)
    Δ0 = T(0.1)
    T11 = T_eq .+ Δ0 .* exp.(-λ_true .* t)
    T22 = T_eq .- Δ0 .* exp.(-λ_true .* t)

    λ = anisotropy_decay_rate(t, T11, T22)
    @test λ isa T
    @test isapprox(λ, λ_true; rtol = T === Float64 ? 1e-12 : 1e-5)

    # decay_rate works for negative series (e.g. T12 < 0 or negative κ4) and arbitrary rates
    λ_neg = decay_rate(t, -T(0.3) .* exp.(-T(4.5) .* t))
    @test λ_neg isa T
    @test isapprox(λ_neg, T(4.5); rtol = T === Float64 ? 1e-12 : 1e-5)

    # Constant, single-point, and equal-timestamp inputs return NaN
    @test isnan(anisotropy_decay_rate(t, fill(T_eq, length(t)), fill(T_eq, length(t))))
    @test isnan(anisotropy_decay_rate(T[0], T[0.5], T[0.3]))
    @test isnan(anisotropy_decay_rate(fill(T(0.1), 3), T[0.5, 0.4, 0.3], T[0.1, 0.1, 0.1]))
    @test isnan(decay_rate(t, zeros(T, length(t))))
    @test isnan(decay_rate(T[0], T[0.5]))
    @test isnan(decay_rate(fill(T(0.1), 3), T[0.5, 0.4, 0.3]))

    # Threshold filtering drops round-off floor
    t_short = collect(range(zero(T), one(T); length = 11))
    gap = [k ≤ 6 ? T(0.2) * exp(-T(8) * t_short[k]) : T(1e-20) for k in eachindex(t_short)]
    @test isapprox(anisotropy_decay_rate(t_short, gap, zeros(T, length(t_short))), T(8);
        rtol = T === Float64 ? 1e-12 : 1e-5)
    @test isapprox(decay_rate(t_short, gap), T(8); rtol = T === Float64 ? 1e-12 : 1e-5)

    # Extreme time scales avoid dt*dt overflow and subnormal underflow
    if T === Float32
        r_hi = decay_rate(Float32[0.0, 1.0f20], Float32[1.0, 0.5])
        @test r_hi isa Float32 && isapprox(r_hi, Float32(log(2) / 1e20); rtol = 1.0f-5)
        r_lo1 = decay_rate(Float32[0.0, 1.0f-22], Float32[1.0, 0.5])
        @test r_lo1 isa Float32 && isapprox(r_lo1, Float32(log(2) / 1e-22); rtol = 1.0f-5)
        r_lo2 = decay_rate(Float32[0.0, 1.0f-23], Float32[1.0, 0.5])
        @test r_lo2 isa Float32 && !isnan(r_lo2) &&
              isapprox(r_lo2, Float32(log(2) / 1e-23); rtol = 1.0f-5)
        ra_hi = anisotropy_decay_rate(Float32[0.0f0, 1.0f20, 2.0f20],
            Float32[2.0f0, 1.0f0 + exp(-1.0f0), 1.0f0 + exp(-2.0f0)],
            Float32[1.0f0, 1.0f0, 1.0f0])
        @test ra_hi isa Float32 && isapprox(ra_hi, 1.0f-20; rtol = 1.0f-5)
    else
        r_hi64 = decay_rate(Float64[0.0, 1.0e160], Float64[1.0, 0.5])
        @test r_hi64 isa Float64 && isapprox(r_hi64, log(2.0) / 1.0e160; rtol = 1e-12)
        ra_hi64 = anisotropy_decay_rate(Float64[0.0, 1.0e160, 2.0e160],
            Float64[2.0, 1.0 + exp(-1.0), 1.0 + exp(-2.0)],
            Float64[1.0, 1.0, 1.0])
        @test ra_hi64 isa Float64 && isapprox(ra_hi64, 1.0e-160; rtol = 1e-12)
    end

    # Overflowing T11 - T22 stays finite and subnormal differences preserve precision
    v_ov = T === Float64 ? 1.0e308 : 2.0f38
    ra_ov = anisotropy_decay_rate(T[0, 1, 2], T[v_ov, v_ov / 2, v_ov / 4],
        T[-v_ov, -v_ov / 2, -v_ov / 4])
    @test ra_ov isa T && isapprox(ra_ov, log(T(2)); rtol = T === Float64 ? 1e-12 : 1e-5)

    sub = nextfloat(zero(T))
    ra_sub = anisotropy_decay_rate(T[0, 1], T[T(2) * sub, sub], T[0, 0])
    @test ra_sub isa T && isapprox(ra_sub, log(T(2)); rtol = T === Float64 ? 1e-12 : 1e-5)
    # threshold == 0 accepts tiny positive samples even when y_k / y_1 underflows T
    r_thr0 = decay_rate(T[0, 1], T[one(T), sub]; threshold = zero(T))
    @test r_thr0 isa T && isapprox(r_thr0, -log(sub); rtol = T === Float64 ? 1e-12 : 1e-5)

    # Non-power-of-2 1e±8 * 3 scale and NaN sample skipped cleanly
    for sc in (T(3e-8), T(3e8))
        ra_sc = anisotropy_decay_rate(T[0, 1, 2] .* sc,
            T[2, 1 + exp(-one(T)), 1 + exp(-T(2))] .* sc,
            T[1, 1, 1] .* sc)
        @test ra_sc isa T && isapprox(ra_sc, inv(sc); rtol = T === Float64 ? 1e-12 : 1e-5)
    end
    @test isapprox(decay_rate(T[0, 1, 2], T[1, NaN, 0.5]), log(T(2)) / T(2);
        rtol = T === Float64 ? 1e-12 : 1e-5)

    # Error guards
    @test_throws r"^DimensionMismatch: t, T11, and T22 must have equal lengths" anisotropy_decay_rate(
        t, T11[1:(end - 1)], T22)
    @test_throws r"^ArgumentError: anisotropy_decay_rate requires at least one time sample$" anisotropy_decay_rate(
        T[], T[], T[])
    @test_throws r"^ArgumentError: threshold must be non-negative and finite" anisotropy_decay_rate(
        t, T11, T22; threshold = -T(0.1))
    @test_throws r"^DimensionMismatch: t and series must have equal lengths" decay_rate(
        t, T11[1:(end - 1)])
    @test_throws r"^ArgumentError: decay_rate requires at least one time sample$" decay_rate(
        T[], T[])
    @test_throws r"^ArgumentError: threshold must be non-negative and finite" decay_rate(
        t, T11; threshold = T(NaN))
end

@testset "commensurate_bin_edges and weighted_histogram_2d, $T" for T in (Float64, Float32)
    edges = commensurate_bin_edges(T(2.0), T(2.25), 20)
    @test first(edges) ≈ -last(edges)
    @test last(edges) ≥ T(2.25)
    @test iseven(length(edges) - 1)

    axis = range(-T(2.0), T(2.0); length = 20)
    v = Matrix{T}(undef, 2, 400)
    for (k, (x, y)) in enumerate(Iterators.product(axis, axis))
        v[1, k] = x
        v[2, k] = y
    end
    w = fill(inv(T(400)), 400)
    H = weighted_histogram_2d(v, w, edges, edges)
    @test H isa Matrix{T}
    @test size(H) == (length(edges) - 1, length(edges) - 1)
    dv = step(edges)
    @test sum(H) * dv^2 ≈ one(T)
    nz = filter(>(zero(T)), vec(H))
    @test maximum(nz) ≈ minimum(nz)

    v_bad = hcat(v, T[100.0 NaN; 0.0 0.0])
    w_bad = vcat(w, T[0.5, 0.5])
    @test weighted_histogram_2d(v_bad, w_bad, edges, edges) ≈ H

    # Non-uniform axes and upper-edge inclusion
    edges1 = T[-1.0, 0.0, 1.0, 3.0]
    edges2 = T[-2.0, -1.5, 0.0]
    v_ax = T[0.5 2.0 3.0 -0.5;
             -1.75 -0.5 -1.0 0.0]
    w_ax = T[0.3, 0.7, 0.2, 0.1]
    expected_H = T[0.0 0.1/1.5;
                   0.3/0.5 0.0;
                   0.0 0.9/3.0]
    H_ax = weighted_histogram_2d(v_ax, w_ax, edges1, edges2)
    @test size(H_ax) == (3, 2)
    @test isapprox(H_ax, expected_H; rtol = 8 * eps(T))

    # Error guards
    @test_throws r"^ArgumentError: extent must be positive and finite" commensurate_bin_edges(
        T(0.0), T(2.0), 20)
    @test_throws r"^ArgumentError: domain must be positive and finite" commensurate_bin_edges(
        T(2.0), T(-1.0), 20)
    @test_throws r"^ArgumentError: lattice must be at least 2" commensurate_bin_edges(
        T(2.0), T(2.25), 1)
    @test_throws r"^DimensionMismatch: weighted_histogram_2d requires 2 velocity rows" weighted_histogram_2d(
        zeros(T, 3, 4), ones(T, 4), edges, edges)
    @test_throws r"^DimensionMismatch: v has 400 particles, w has 3 weights" weighted_histogram_2d(
        v, ones(T, 3), edges, edges)
    @test_throws r"^ArgumentError: each edge vector must hold at least two edges$" weighted_histogram_2d(
        v, w, T[0.0], edges)
    @test_throws r"^ArgumentError: all bin edges must be finite$" weighted_histogram_2d(
        v, w, T[0.0, Inf], edges)
    @test_throws r"^ArgumentError: bin edges must be strictly increasing$" weighted_histogram_2d(
        v, w, T[1.0, 0.0], edges)
end

@testset "scale-safe frexp helpers take an Int32 exponent, $T" for T in (Float64, BigFloat)
    # `frexp(::BigFloat)` returns a C `long`, which is `Int32` on Windows; the helpers take it
    # on every OS. Each expected value is exact: the operands are powers of two times 3/4 or 1/2.
    V = VlasovMethods
    E = Int32
    @test V._norm_frexp(T(6), E(3)) == (T(0.75), 6)                      # 6 * 2^3 = 48
    @test V._add_frexp(T(0.5), E(1), T(0.5), E(2)) == (T(0.75), 2)       # 1 + 2 = 3
    @test V._div_frexp(T(0.75), E(2), T(0.5), E(1)) == (T(0.75), 2)      # 3 / 1 = 3
    @test V._sumsq_frexp(T(0.75), E(2), T(0.5), E(3)) == (T(0.78125), 5) # 3^2 + 4^2 = 25
    @test V._hypot_frexp(T(0.75), E(2), T(0.5), E(3)) == (T(0.625), 3)   # hypot(3, 4) = 5
    @test V._sqrt_frexp(T(0.5), E(5)) == (T(0.5), 3)                     # sqrt(16) = 4
    @test V._sqrt_frexp(T(0.5), E(6)) == (sqrt(T(2)) / 2, 3)            # sqrt(32)

    # |y_k| = 2^-k at t_k = k decays at the rate log(2)
    pairs = [(T(0.5), E(1 - k)) for k in 0:4]
    rate = V._log_decay_rate(T, 0:4, pairs, T(0.5), E(1), 1e-12)
    @test isapprox(rate, log(T(2)); rtol = 8 * eps(T))
end

@testset "mehler_density conservation and exact cumulant decay, $T" for T in (Float64, Float32)
    # Non-unit total mass, asymmetric weights, distinct variances, non-unit ν
    weights = (T(1.05), T(0.45))
    means = (T(-0.8), T(1.8))
    variances = (T(0.55), T(0.75))
    ν = T(1.4)
    W = weights[1] + weights[2]
    u_ex = (weights[1] * means[1] + weights[2] * means[2]) / W
    θ_ex = (weights[1] * (variances[1] + (means[1] - u_ex)^2) +
            weights[2] * (variances[2] + (means[2] - u_ex)^2)) / W

    s1 = make_1d_spline(T, 96, 12.0)
    ts = T[0.0, 0.1, 0.25, 0.5, 0.9]
    κ3s = T[]
    κ4s = T[]
    tol_m = T === Float64 ? 1e-8 : 1e-4
    for t in ts
        val0 = mehler_density(T(0.25), t, weights, means, variances; ν)
        @test val0 isa T && isfinite(val0) && val0 > zero(T)
        l2_projection!(s1.coefficients, s1.quadrature,
            v -> mehler_density(v, t, weights, means, variances; ν))
        m = velocity_moments(s1)
        @test isapprox(m.mass, W; rtol = tol_m)
        @test isapprox(m.mean_velocity, u_ex; rtol = tol_m)
        @test isapprox(m.temperature, θ_ex; rtol = tol_m)
        push!(κ3s, m.kappa3)
        push!(κ4s, m.kappa4)
    end
    @test abs(κ3s[1]) > T(0.5)
    @test abs(κ4s[1]) > T(0.5)
    for (k, t) in enumerate(ts)
        @test isapprox(κ3s[k], κ3s[1] * exp(-T(3) * ν * t); rtol = T === Float64 ? 1e-7 :
                                                                   1e-3)
        @test isapprox(κ4s[k], κ4s[1] * exp(-T(4) * ν * t); rtol = T === Float64 ? 1e-7 :
                                                                   1e-3)
    end
    @test isapprox(decay_rate(ts, κ3s), T(3) * ν; rtol = T === Float64 ? 1e-6 : 1e-3)
    @test isapprox(decay_rate(ts, κ4s), T(4) * ν; rtol = T === Float64 ? 1e-6 : 1e-3)

    # Large t converges to moment-matched Maxwellian; ν = 0 freezes density
    f_inf = mehler_density(T(0.5), T(100.0), weights, means, variances; ν)
    M_inf = W / sqrt(T(2) * T(π) * θ_ex) * exp(-(T(0.5) - u_ex)^2 / (T(2) * θ_ex))
    @test isapprox(f_inf, M_inf; rtol = 32 * eps(T))
    @test isapprox(mehler_density(T(0.5), T(2.0), weights, means, variances; ν = zero(T)),
        mehler_density(T(0.5), zero(T), weights, means, variances; ν); rtol = 16 * eps(T))

    # SkewedBimodal method agrees with tuple method
    ex = SkewedBimodal((T(0.7), T(0.3)), means, variances)
    @test isapprox(mehler_density(ex, T(0.4), T(0.3); ν),
        mehler_density(T(0.4), T(0.3), ex.weights, ex.means, ex.variances; ν); rtol = 8 *
                                                                                      eps(T))

    # Hostile finite inputs stay finite, handle Any[...] arrays, preserve Float32 with Int t/v,
    # and stay accurate across extreme weight/mean/variance scales
    @test isfinite(mehler_density(-zero(T), zero(T), weights, means, variances; ν))
    @test isfinite(mehler_density(T(1e3), T(0.5), weights, means, variances; ν))
    @test isfinite(mehler_density(T(0.0), T(1e4), weights, means, variances; ν))
    val_any = mehler_density(
        T(0.25), T(0.1), Any[weights...], Any[means...], Any[variances...]; ν)
    @test val_any isa T
    @test isapprox(val_any, mehler_density(T(0.25), T(0.1), weights, means, variances; ν);
        rtol = 8 * eps(T))
    @test_throws r"^ArgumentError: mehler_density requires positive finite weights" mehler_density(
        zero(T), zero(T), Any["bad", T(1.0)], means, variances)
    if T === Float32
        @test mehler_density(ex, 0, 0) isa Float32
        @test mehler_density(0, 0, weights, means, variances) isa Float32

        ref_lo = mehler_density(
            0.0, 1.0, (1.0e-25, 1.0e-25), (0.0, 0.0), (1.0e-22, 1.0e-22))
        val_lo = mehler_density(
            0.0f0, 1.0f0, (1.0f-25, 1.0f-25), (0.0f0, 0.0f0), (1.0f-22, 1.0f-22))
        @test val_lo isa Float32 && isapprox(val_lo, Float32(ref_lo); rtol = 1.0f-5)

        ref_hi = mehler_density(0.0, 1.0, (1.0e25, 1.0e25), (0.0, 0.0), (1.0e20, 1.0e20))
        val_hi = mehler_density(
            0.0f0, 1.0f0, (1.0f25, 1.0f25), (0.0f0, 0.0f0), (1.0f20, 1.0f20))
        @test val_hi isa Float32 && isfinite(val_hi) && val_hi > 0.0f0 &&
              isapprox(val_hi, Float32(ref_hi); rtol = 1.0f-5)

        ref_mean = mehler_density(
            0.0, 1.0, (1.0e20, 1.0e20), (-1.0e20, 1.0e20), (1.0, 1.0); ν = 1.0)
        val_mean = mehler_density(
            0.0f0, 1.0f0, (1.0f20, 1.0f20), (-1.0f20, 1.0f20), (1.0f0, 1.0f0); ν = 1.0f0)
        @test val_mean isa Float32 && isfinite(val_mean) && val_mean > 0.0f0 &&
              isapprox(val_mean, Float32(ref_mean); rtol = 1.0f-4)

        # Overflowing μ - u and weights summing above floatmax(Float32) stay accurate
        bf_asym = mehler_density(big(0.0), big(1.0), (big(1.8f38), big(0.2f38)),
            (big(-2.0f38), big(2.0f38)), (big(1.0), big(1.0)))
        val_asym = mehler_density(
            0.0f0, 1.0f0, (1.8f38, 0.2f38), (-2.0f38, 2.0f38), (1.0f0, 1.0f0))
        @test val_asym isa Float32 && isfinite(val_asym) &&
              isapprox(val_asym, Float32(bf_asym); rtol = 1.0f-5)

        bf_t01 = mehler_density(big(2.0f38), big(0.01f0), (big(1.8f38), big(0.2f38)),
            (big(-2.0f38), big(2.0f38)), (big(1.0), big(1.0)))
        val_t01 = mehler_density(
            2.0f38, 0.01f0, (1.8f38, 0.2f38), (-2.0f38, 2.0f38), (1.0f0, 1.0f0))
        @test val_t01 isa Float32 && isfinite(val_t01) &&
              isapprox(val_t01, Float32(bf_t01); rtol = 1.0f-4)

        bf_wsum = mehler_density(big(0.0), big(1.0), (big(2.0f38), big(2.0f38)),
            (big(-2.0f38), big(2.0f38)), (big(1.0), big(1.0)))
        val_wsum = mehler_density(
            0.0f0, 1.0f0, (2.0f38, 2.0f38), (-2.0f38, 2.0f38), (1.0f0, 1.0f0))
        @test val_wsum isa Float32 && isfinite(val_wsum) &&
              isapprox(val_wsum, Float32(bf_wsum); rtol = 1.0f-5)

        # Log fallback when exp(-(z^2)/2) underflows to 0 or is a nonzero subnormal while α >> σ_t
        bf_tail = mehler_density(
            big(15.0f0), big(0.0f0), (big(1.0f30),), (big(0.0f0),), (big(1.0f0),))
        val_tail = mehler_density(15.0f0, 0.0f0, (1.0f30,), (0.0f0,), (1.0f0,))
        @test val_tail isa Float32 && isfinite(val_tail) && val_tail > 0.0f0 &&
              isapprox(val_tail, Float32(bf_tail); rtol = 1.0f-4)

        bf_sub_e = mehler_density(
            big(14.35f0), big(0.0f0), (big(1.0f30),), (big(0.0f0),), (big(1.0f0),))
        val_sub_e = mehler_density(14.35f0, 0.0f0, (1.0f30,), (0.0f0,), (1.0f0,))
        @test val_sub_e isa Float32 && isfinite(val_sub_e) &&
              isapprox(val_sub_e, Float32(bf_sub_e); rtol = 1.0f-5)
    else
        bf_asym64 = mehler_density(big(0.0), big(1.0), (big(9.0e307), big(1.0e307)),
            (big(-1.0e308), big(1.0e308)), (big(1.0), big(1.0)))
        val_asym64 = mehler_density(
            0.0, 1.0, (9.0e307, 1.0e307), (-1.0e308, 1.0e308), (1.0, 1.0))
        @test val_asym64 isa Float64 && isfinite(val_asym64) &&
              isapprox(val_asym64, Float64(bf_asym64); rtol = 1e-12)

        bf_wsum64 = mehler_density(big(0.0), big(1.0), (big(1.0e308), big(1.0e308)),
            (big(-1.0e308), big(1.0e308)), (big(1.0), big(1.0)))
        val_wsum64 = mehler_density(
            0.0, 1.0, (1.0e308, 1.0e308), (-1.0e308, 1.0e308), (1.0, 1.0))
        @test val_wsum64 isa Float64 && isfinite(val_wsum64) &&
              isapprox(val_wsum64, Float64(bf_wsum64); rtol = 1e-12)

        bf_sub_e64 = mehler_density(
            big(38.59), big(0.0), (big(1.0e200),), (big(0.0),), (big(1.0),))
        val_sub_e64 = mehler_density(38.59, 0.0, (1.0e200,), (0.0,), (1.0,))
        @test val_sub_e64 isa Float64 && isfinite(val_sub_e64) &&
              isapprox(val_sub_e64, Float64(bf_sub_e64); rtol = 1e-12)
    end

    # Non-power-of-2 1e±8 * 3 and subnormal inputs in both precisions
    for sc in (T(3e-8), T(3e8))
        bf_sc = mehler_density(big(sc * T(0.25)), big(one(T)), (big(sc), big(sc)),
            (big(-sc), big(sc)), (big(sc * sc), big(sc * sc)))
        val_sc = mehler_density(
            sc * T(0.25), one(T), (sc, sc), (-sc, sc), (sc * sc, sc * sc))
        @test val_sc isa T && isfinite(val_sc) &&
              isapprox(val_sc, T(bf_sc); rtol = T === Float64 ? 1e-12 : 1e-5)
    end
    sub_m = nextfloat(zero(T))
    bf_sub = mehler_density(big(zero(T)), big(one(T)), (big(sub_m), big(sub_m)),
        (big(zero(T)), big(zero(T))), (big(sub_m), big(sub_m)))
    val_sub = mehler_density(
        zero(T), one(T), (sub_m, sub_m), (zero(T), zero(T)), (sub_m, sub_m))
    @test val_sub isa T && isfinite(val_sub) && val_sub > zero(T) &&
          isapprox(val_sub, T(bf_sub); rtol = T === Float64 ? 1e-12 : 1e-5)

    # Error guards
    @test_throws r"^ArgumentError: mehler_density requires finite velocity" mehler_density(
        T(NaN), zero(T), weights, means, variances)
    @test_throws r"^ArgumentError: mehler_density requires finite non-negative time" mehler_density(
        zero(T), -T(0.1), weights, means, variances)
    @test_throws r"^ArgumentError: mehler_density requires finite non-negative collision frequency" mehler_density(
        zero(T), zero(T), weights, means, variances; ν = -one(T))
    @test_throws r"^DimensionMismatch: mehler_density requires equal lengths" mehler_density(
        zero(T), zero(T), weights, (T(0.0),), variances)
    @test_throws r"^ArgumentError: mehler_density requires at least one Gaussian component$" mehler_density(
        zero(T), zero(T), (), (), ())
    @test_throws r"^ArgumentError: mehler_density requires positive finite weights" mehler_density(
        zero(T), zero(T), (T(0.0), T(1.0)), means, variances)
    @test_throws r"^ArgumentError: mehler_density requires positive finite component variances" mehler_density(
        zero(T), zero(T), weights, means, (T(0.5), -T(0.1)))
    @test_throws r"^ArgumentError: mehler_density requires finite component means" mehler_density(
        zero(T), zero(T), weights, (T(Inf), T(0.0)), variances)
end

@testset "bkw_fourth_moment, bkw_density, and bkw_entropy, $T" for T in (Float64, Float32)
    # bkw_fourth_moment
    m_def = bkw_fourth_moment(zero(T))
    @test m_def isa T
    m0 = bkw_fourth_moment(zero(T); t0 = T(0.2), ν = one(T))
    @test m0 isa T && m_def ≈ m0
    K0 = T(VlasovMethods.bkw_parameter(T(0.2)))
    @test m0 ≈ T(8) * K0 * (T(2) - K0)
    @test bkw_fourth_moment(T(20.0); t0 = T(0.2), ν = one(T)) ≈ T(8)

    τ = log(T(2)) / 2
    @test isapprox(bkw_fourth_moment(zero(T); t0 = zero(T), ν = T(3)), T(6); rtol = 8 *
                                                                                    eps(T))
    @test isapprox(bkw_fourth_moment(zero(T); t0 = τ, ν = T(3)), T(7.5); rtol = 16 * eps(T))
    @test isapprox(bkw_fourth_moment(τ / 2; t0 = τ / 2, ν = one(T)), T(7.5); rtol = 16 *
                                                                                    eps(T))
    @test isapprox(bkw_fourth_moment(τ / 4; t0 = zero(T), ν = T(4)), T(7.5); rtol = 16 *
                                                                                    eps(T))
    @test isapprox(bkw_fourth_moment(T(5); t0 = τ, ν = zero(T)), T(7.5); rtol = 16 * eps(T))

    # bkw_density: mass 1, energy 1, fourth moment = bkw_fourth_moment, and vanishes at origin for τ = 0
    @test bkw_density((zero(T), zero(T)), zero(T); t0 = zero(T), ν = one(T)) == zero(T)
    s2 = make_2d_spline(T, 28, 7.0)
    tol_bkw = T === Float64 ? 1e-6 : 3e-4
    for (t, t0, ν) in ((zero(T), T(0.2), one(T)), (T(0.3), T(0.1), T(1.5)), (
        T(1.0), T(0.2), one(T)))
        fval = bkw_density((T(0.5), T(-0.25)), t; t0, ν)
        @test fval isa T && isfinite(fval) && fval > zero(T)
        l2_projection!(s2.coefficients, s2.quadrature, v -> bkw_density(v, t; t0, ν))
        mb = velocity_moments(s2)
        @test isapprox(mb.mass, one(T); rtol = tol_bkw)
        @test isapprox(mb.energy, one(T); rtol = tol_bkw)
        @test isapprox(mb.temperature, one(T); rtol = tol_bkw)
        @test isapprox(mb.M4, bkw_fourth_moment(t; t0, ν); rtol = tol_bkw)

        # bkw_entropy matches quadrature of projected BKW density
        Sb = bkw_entropy(t; t0, ν)
        @test Sb isa T && isfinite(Sb)
        @test isapprox(Sb, CollisionEntropy(s2)(); rtol = T === Float64 ? 1e-6 : 3e-4)
    end

    # bkw_entropy exact limits and monotone decrease across hostile time scales
    S_maxw = -(one(T) + log(T(2) * T(π)))
    S_zero = -(one(T) + log(T(π)) + T(MathConstants.eulergamma))
    @test isapprox(bkw_entropy(zero(T); t0 = zero(T), ν = one(T)), S_zero; rtol = 16 *
                                                                                  eps(T))
    @test isapprox(bkw_entropy(T(50.0); t0 = T(0.2), ν = one(T)), S_maxw; rtol = 16 *
                                                                                 eps(T))
    ts_ent = T[0.0, 1e-5, 1e-2, 0.1, 0.3, 0.8, 2.0, 10.0, 100.0]
    Ss = [bkw_entropy(t; t0 = zero(T), ν = one(T)) for t in ts_ent]
    @test all(isfinite, Ss)
    @test discrete_h_residual(Ss).monotone
    @test Ss[1] > Ss[end]

    # Large |v| underflows cleanly to zero without 0 * Inf = NaN
    v_huge = T === Float64 ? 1.0e160 : 1.0f20
    @test bkw_density((v_huge, zero(T)), zero(T)) === zero(T)
    @test bkw_density((v_huge, v_huge), zero(T)) === zero(T)
    @test bkw_density((floatmax(T) / T(2), zero(T)), zero(T)) === zero(T)

    # Integer time t preserves Float32 when Float32 velocity or keyword is supplied
    if T === Float32
        @test bkw_density((0.5f0, -0.25f0), 0) isa Float32
        @test bkw_density((0.5f0, -0.25f0), 0; t0 = 0.2f0) isa Float32
        @test bkw_fourth_moment(0; t0 = 0.2f0) isa Float32
        @test bkw_entropy(0; t0 = 0.2f0) isa Float32
        @test VlasovMethods.density(BKWDistribution(0), (0.5f0, -0.25f0)) isa Float32
    end

    # OffsetArray velocity works and non-Real velocity or shift throws ArgumentError
    off_v = OffsetArray(T[0.5, -0.25], 0:1)
    @test isapprox(bkw_density(off_v, T(0.1)), bkw_density((T(0.5), T(-0.25)), T(0.1));
        rtol = 8 * eps(T))
    @test_throws r"^ArgumentError: bkw_density requires a 2-component Tuple or AbstractVector" bkw_density(
        "ab", zero(T))
    @test_throws r"^ArgumentError: bkw_density requires a 2-component Tuple or AbstractVector" bkw_density(
        reshape(T[0.5, -0.25], 1, 2), zero(T))
    @test_throws r"^ArgumentError: density for ShiftedNormalV requires a Real shift" VlasovMethods.density(
        ShiftedNormalV((-5.0, 5.0), (1.0f0,)), zero(T))

    # Error guards for all three BKW functions
    @test_throws r"^ArgumentError: effective BKW time ν \* t \+ t0 must be non-negative" bkw_fourth_moment(
        T(-1.0); t0 = T(0.2), ν = one(T))
    @test_throws r"^ArgumentError: collision frequency ν must be non-negative" bkw_fourth_moment(
        T(0.5); t0 = T(0.2), ν = -one(T))
    @test_throws r"^ArgumentError: t, t0, and ν must be finite$" bkw_fourth_moment(T(NaN))

    @test_throws r"^DimensionMismatch: bkw_density requires a 2D velocity" bkw_density(
        (one(T),), zero(T))
    @test_throws r"^ArgumentError: bkw_density requires finite velocity components$" bkw_density(
        (T(NaN), zero(T)), zero(T))
    @test_throws r"^ArgumentError: effective BKW time ν \* t \+ t0 must be non-negative" bkw_density(
        (zero(T), zero(T)), T(-1.0); t0 = T(0.2), ν = one(T))
    @test_throws r"^ArgumentError: collision frequency ν must be non-negative" bkw_density(
        (zero(T), zero(T)), T(0.5); t0 = T(0.2), ν = -one(T))
    @test_throws r"^ArgumentError: t, t0, and ν must be finite$" bkw_density(
        (zero(T), zero(T)), T(Inf))

    @test_throws r"^ArgumentError: effective BKW time ν \* t \+ t0 must be non-negative" bkw_entropy(
        T(-1.0); t0 = T(0.2), ν = one(T))
    @test_throws r"^ArgumentError: collision frequency ν must be non-negative" bkw_entropy(
        T(0.5); t0 = T(0.2), ν = -one(T))
    @test_throws r"^ArgumentError: t, t0, and ν must be finite$" bkw_entropy(T(NaN))
end
