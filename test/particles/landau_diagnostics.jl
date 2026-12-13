using Test
using VlasovMethods

@testset "velocity_moments_2d, $T" for T in (Float64, Float32)
    # Four symmetric particles at (±1, 0) and (0, ±2) shifted by mean (0.5, -0.25)
    v = T[1.5 -0.5 0.5 0.5;
          -0.25 -0.25 1.75 -2.25]
    w = fill(T(0.25), 4)
    m = velocity_moments_2d(v, w)

    @test m.mass isa T && m.energy isa T && m.T11 isa T && m.T22 isa T && m.T12 isa T &&
          m.M4 isa T
    @test m.mass ≈ one(T)
    @test m.P1 ≈ T(0.5)
    @test m.P2 ≈ T(-0.25)
    # E = 0.5 * (u^2 + T11 + T22) with u^2 = 0.25 + 0.0625 = 0.3125, T11 = 0.5, T22 = 2.0
    @test m.T11 ≈ T(0.5)
    @test m.T22 ≈ T(2.0)
    @test abs(m.T12) ≤ 10 * eps(T)
    @test m.energy ≈ T(0.5) * (T(0.3125) + T(0.5) + T(2.0))
    # |c|^4 = 1^4 for two particles and 2^4 = 16 for two particles => average 8.5
    @test m.M4 ≈ T(8.5)

    # Error guards
    @test_throws r"^DimensionMismatch: velocity_moments_2d requires 2 velocity rows" velocity_moments_2d(
        zeros(T, 3, 4), w)
    @test_throws r"^DimensionMismatch: v has 4 particles, w has 3 weights" velocity_moments_2d(
        v, ones(T, 3))
    @test_throws r"^ArgumentError: velocity_moments_2d requires at least one particle$" velocity_moments_2d(
        zeros(T, 2, 0), T[])
    @test_throws r"^ArgumentError: total weight must be positive and finite" velocity_moments_2d(
        v, zeros(T, 4))
    @test_throws r"^ArgumentError: total weight must be positive and finite" velocity_moments_2d(
        v, fill(T(NaN), 4))
end

@testset "anisotropy_decay_rate, $T" for T in (Float64, Float32)
    t = collect(range(zero(T), one(T); length = 51))
    λ_true = T(8)
    T_eq = T(0.4)
    Δ0 = T(0.1)
    T11 = T_eq .+ Δ0 .* exp.(-λ_true .* t)
    T22 = T_eq .- Δ0 .* exp.(-λ_true .* t)

    λ = anisotropy_decay_rate(t, T11, T22)
    @test λ isa T
    @test isapprox(λ, λ_true; rtol = T == Float64 ? 1e-12 : 1e-5)

    # Constant isotropic temperatures return NaN
    @test isnan(anisotropy_decay_rate(t, fill(T_eq, length(t)), fill(T_eq, length(t))))
    # Single point returns NaN
    @test isnan(anisotropy_decay_rate(T[0], T[0.5], T[0.3]))
    # Equal timestamps return NaN even when mean(t) misses t by an ulp (e.g. 0.1 + 0.1 + 0.1)
    @test isnan(anisotropy_decay_rate(fill(T(0.1), 3), T[0.5, 0.4, 0.3], T[0.1, 0.1, 0.1]))

    # Error guards
    @test_throws r"^DimensionMismatch: t, T11, and T22 must have equal lengths" anisotropy_decay_rate(
        t, T11[1:(end - 1)], T22)
    @test_throws r"^ArgumentError: anisotropy_decay_rate requires at least one time sample$" anisotropy_decay_rate(
        T[], T[], T[])
    @test_throws r"^ArgumentError: threshold must be non-negative and finite" anisotropy_decay_rate(
        t, T11, T22; threshold = -T(0.1))
end

@testset "commensurate_bin_edges and weighted_histogram_2d, $T" for T in (Float64, Float32)
    edges = commensurate_bin_edges(T(2.0), T(2.25), 20)
    @test first(edges) ≈ -last(edges)
    @test last(edges) ≥ T(2.25)
    @test iseven(length(edges) - 1)

    # Uniform 20x20 lattice with unit total weight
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
    # Integrates to total weight 1
    @test sum(H) * dv^2 ≈ one(T)
    # Non-zero interior cells all hold identical density (no moiré)
    nz = filter(>(zero(T)), vec(H))
    @test maximum(nz) ≈ minimum(nz)

    # Out-of-range and non-finite particles are skipped cleanly
    v_bad = hcat(v, T[100.0 NaN; 0.0 0.0])
    w_bad = vcat(w, T[0.5, 0.5])
    @test weighted_histogram_2d(v_bad, w_bad, edges, edges) ≈ H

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
    @test_throws r"^ArgumentError: bin edges must be strictly increasing$" weighted_histogram_2d(
        v, w, T[1.0, 0.0], edges)
end

@testset "bkw_fourth_moment, $T" for T in (Float64, Float32)
    # Default keyword arguments preserve the element type of t
    m_def = bkw_fourth_moment(zero(T))
    @test m_def isa T
    m0 = bkw_fourth_moment(zero(T); t0 = T(0.2), ν = one(T))
    @test m0 isa T
    @test m_def ≈ m0
    K0 = T(VlasovMethods.bkw_parameter(T(0.2)))
    @test m0 ≈ T(8) * K0 * (T(2) - K0)
    # Approaches Maxwellian limit 8 as t -> ∞
    @test bkw_fourth_moment(T(20.0); t0 = T(0.2), ν = one(T)) ≈ T(8)

    # Error guards
    @test_throws r"^ArgumentError: effective BKW time ν \* t \+ t0 must be non-negative" bkw_fourth_moment(
        T(-1.0); t0 = T(0.2), ν = one(T))
    @test_throws r"^ArgumentError: collision frequency ν must be non-negative" bkw_fourth_moment(
        T(0.5); t0 = T(0.2), ν = -one(T))
    @test_throws r"^ArgumentError: t, t0, and ν must be finite$" bkw_fourth_moment(T(NaN))
end

@testset "velocity_moments_2d weights each particle, $T" for T in (Float64, Float32)
    # Unequal weights of total mass 2 on an asymmetric set; the reference is the matrix form of
    # the moments in BigFloat.
    v = T[1.0 -2.0 0.5 3.0;
          0.5 1.0 -1.5 -0.25]
    w = T[0.2, 0.8, 0.4, 0.6]
    m = velocity_moments_2d(v, w)

    vb, wb = big.(v), big.(w)
    M = sum(wb)
    c = vb .- (vb * wb) ./ M
    r2 = c[1, :] .^ 2 .+ c[2, :] .^ 2
    expected = (mass = M, P1 = sum(wb .* vb[1, :]), P2 = sum(wb .* vb[2, :]),
        energy = sum(wb .* (vb[1, :] .^ 2 .+ vb[2, :] .^ 2)) / 2,
        T11 = sum(wb .* c[1, :] .^ 2) / M, T22 = sum(wb .* c[2, :] .^ 2) / M,
        T12 = sum(wb .* c[1, :] .* c[2, :]) / M, M4 = sum(wb .* r2 .^ 2) / M)
    for key in keys(expected)
        @test isapprox(getproperty(m, key), T(expected[key]); rtol = 32 * eps(T))
    end
end

@testset "anisotropy_decay_rate drops the samples below the threshold, $T" for T in (Float64, Float32)
    # The gap follows 0.2 e^{−8t} for six samples and then sits at 1e-20, below
    # `threshold * g₀ = 2e-13`; a fit that kept those samples would not return 8.
    t = collect(range(zero(T), one(T); length = 11))
    gap = [k ≤ 6 ? T(0.2) * exp(-T(8) * t[k]) : T(1e-20) for k in eachindex(t)]
    λ = anisotropy_decay_rate(t, gap, zeros(T, length(t)))
    @test isapprox(λ, T(8); rtol = T == Float64 ? 1e-12 : 1e-5)
end

@testset "weighted_histogram_2d on two different axes, $T" for T in (Float64, Float32)
    # Cells of the widths 1, 1, 2 along v₁ and 0.5, 1.5 along v₂. The particle at v₁ = 3 lies on
    # the last edge of the first axis and the one at v₂ = 0 on the last edge of the second axis;
    # both belong to the last cell of that axis.
    edges1 = T[-1.0, 0.0, 1.0, 3.0]
    edges2 = T[-2.0, -1.5, 0.0]
    v = T[0.5 2.0 3.0 -0.5;
          -1.75 -0.5 -1.0 0.0]
    w = T[0.3, 0.7, 0.2, 0.1]
    expected = T[0.0 0.1/1.5;
                 0.3/0.5 0.0;
                 0.0 0.9/3.0]
    H = weighted_histogram_2d(v, w, edges1, edges2)
    @test size(H) == (3, 2)
    @test isapprox(H, expected; rtol = 8 * eps(T))
end

@testset "bkw_fourth_moment at the BKW time ν t + t0, $T" for T in (Float64, Float32)
    # K(τ) = 1 − e^{−2τ}/2 gives K = 1/2 and M₄ = 6 at τ = 0, and K = 3/4 and M₄ = 15/2 at
    # τ = log(2)/2, reached here through t0 alone, through t and t0, and through t and ν.
    @test isapprox(bkw_fourth_moment(zero(T); t0 = zero(T), ν = T(3)), T(6); rtol = 8 *
                                                                                    eps(T))
    τ = log(T(2)) / 2
    @test isapprox(bkw_fourth_moment(zero(T); t0 = τ, ν = T(3)), T(7.5); rtol = 16 * eps(T))
    @test isapprox(bkw_fourth_moment(τ / 2; t0 = τ / 2, ν = one(T)), T(7.5); rtol = 16 *
                                                                                    eps(T))
    @test isapprox(bkw_fourth_moment(τ / 4; t0 = zero(T), ν = T(4)), T(7.5); rtol = 16 *
                                                                                    eps(T))
    # ν = 0 freezes the moment at t0.
    @test isapprox(bkw_fourth_moment(T(5); t0 = τ, ν = zero(T)), T(7.5); rtol = 16 * eps(T))
end
