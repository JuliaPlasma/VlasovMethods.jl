using LinearAlgebra
using Random
using SparseArrays
using Test
using VlasovMethods
using VlasovMethods: AbstractCoadjointBasis, DistributionFunction

const COADJOINT_EXPORTS = (
    :CoadjointFourierBasis,
    :CoadjointSplineBasis,
    :CoadjointOrbitDistribution,
    :coadjoint_hbar,
    :coadjoint_invariants,
    :wigner_distribution,
    :husimi_distribution
)

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in COADJOINT_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
    @test !(:AbstractCoadjointBasis in exported)
end

@testset "coadjoint_hbar validation, $T" for T in (Float64, Float32)
    L = T(4π)
    V_eff = T(6.5)
    for rank in (1, 12)
        h = coadjoint_hbar(L, V_eff, rank)
        @test h isa T
        @test isapprox(h, (L * V_eff) / (T(π) * T(rank)); rtol = 8 * eps(T))
    end

    # Type promotion matches promote_type(typeof(float(L)), typeof(float(V_eff)))
    @test coadjoint_hbar(4, 6, 3) isa Float64
    @test coadjoint_hbar(T(4), 6.0, 3) isa Float64
    @test coadjoint_hbar(Float32(4), Float32(6), Int32(3)) isa Float32

    # Invalid scalar arguments (matched against each guard's own message)
    @test_throws r"L must be finite and positive" coadjoint_hbar(zero(T), V_eff, 4)
    @test_throws r"L must be finite and positive" coadjoint_hbar(-zero(T), V_eff, 4)
    @test_throws r"L must be finite and positive" coadjoint_hbar(-L, V_eff, 4)
    @test_throws r"L must be finite and positive" coadjoint_hbar(T(NaN), V_eff, 4)
    @test_throws r"L must be finite and positive" coadjoint_hbar(T(Inf), V_eff, 4)
    @test_throws r"L must be finite and positive" coadjoint_hbar(-T(Inf), V_eff, 4)

    @test_throws r"V_eff must be finite and positive" coadjoint_hbar(L, zero(T), 4)
    @test_throws r"V_eff must be finite and positive" coadjoint_hbar(L, -V_eff, 4)
    @test_throws r"V_eff must be finite and positive" coadjoint_hbar(L, T(NaN), 4)
    @test_throws r"V_eff must be finite and positive" coadjoint_hbar(L, T(Inf), 4)

    @test_throws r"rank must be ≥ 1" coadjoint_hbar(L, V_eff, 0)
    @test_throws r"rank must be ≥ 1" coadjoint_hbar(L, V_eff, -5)

    # Overflow / underflow of resulting hbar in T
    @test_throws r"resulting hbar" coadjoint_hbar(floatmax(T), T(10), 1)
    if T === Float32
        @test_throws r"resulting hbar" coadjoint_hbar(1.0f-30, 1.0f-30, 10)
    else
        @test_throws r"resulting hbar" coadjoint_hbar(1.0e-200, 1.0e-200, 10)
    end
end

@testset "Basis construction and validation, $T" for T in (Float64, Float32)
    rng = Xoshiro(2026)
    e = eps(T)
    L0 = T(4π)
    hbar0 = T(0.37)

    for (a, b_end) in ((zero(T), L0), (-L0 / T(2), L0 / T(2)), (T(1.3), T(1.3) + L0))
        L = b_end - a
        for N in (4, 16)
            fb = CoadjointFourierBasis((a, b_end), N; hbar = hbar0)
            @test fb isa AbstractCoadjointBasis{T}
            @test eltype(fb) === T
            @test length(fb) == N
            @test fb.N == N
            @test fb.domain == (a, b_end)
            @test isapprox(fb.L, L; rtol = 8 * e)
            @test fb.hbar === hbar0
            @test isapprox(fb.hx, L / T(N); rtol = 8 * e)
            @test isapprox(fb.hv, 2 * T(π) * hbar0 / L; rtol = 8 * e)
            @test length(fb.x) == N && eltype(fb.x) === T
            @test isapprox(fb.x[1], a; atol = 8 * e)
            @test fb.k[1] == zero(T)
            @test fb.G_hat[1] == zero(T)
            @test all(m -> isapprox(fb.G_hat[m], inv(fb.k[m]^2); rtol = 8 * e), 2:N)
            @test all(m -> isapprox(fb.T_kin[m], (fb.v[m]^2) / T(2); rtol = 8 * e), 1:N)
            @test all(f -> isconcretetype(fieldtype(typeof(fb), f)), fieldnames(typeof(fb)))

            # Explicit type constructor
            fb_t = CoadjointFourierBasis{T}((Float64(a), Float64(b_end)), N; hbar = Float64(hbar0))
            @test eltype(fb_t) === T
            @test fb_t.N == N

            # Spline basis (degree 3 when N > 3, degree 1 for N = 4 as well)
            for p in (N > 3 ? (1, 3) : (1,))
                sb = CoadjointSplineBasis((a, b_end), N, p; hbar = hbar0)
                @test sb isa AbstractCoadjointBasis{T}
                @test eltype(sb) === T
                @test length(sb) == N
                @test sb.N == N
                @test sb.domain == (a, b_end)
                @test isapprox(sb.L, L; rtol = 8 * e)
                @test sb.hbar === hbar0
                @test eltype(sb.M_eig) === T && all(>(zero(T)), sb.M_eig)
                @test eltype(sb.K_eig) === T
                @test eltype(sb.K_pinv_eig) === T && sb.K_pinv_eig[1] == zero(T)
                @test all(>(zero(T)), sb.K_pinv_eig[2:end])
                @test eltype(sb.T_eig) === T
                @test all(f -> isconcretetype(fieldtype(typeof(sb), f)), fieldnames(typeof(sb)))

                # Circulant eigenvalue agreement with sparse M and K (via DFT matrix to stay independent of FFTW)
                xvec = randn(rng, T, N)
                F_dft = Complex{T}[cis(-T(2) * T(π) * T((m - 1) * (j - 1)) / T(N))
                                   for m in 1:N, j in 1:N]
                M_circ = real.(F_dft' * (sb.M_eig .* (F_dft * xvec)) ./ T(N))
                K_circ = real.(F_dft' * (sb.K_eig .* (F_dft * xvec)) ./ T(N))
                @test norm(M_circ - sb.M * xvec) ≤ 64 * e * norm(sb.M * xvec)
                @test norm(K_circ - sb.K * xvec) ≤ 64 * e * norm(sb.K * xvec)
            end
        end
    end

    # Single-L constructors and default spline degree = 3
    fb_L = CoadjointFourierBasis(L0, 16; hbar = hbar0)
    @test eltype(fb_L) === T && fb_L.domain == (zero(T), L0)
    sb_L = CoadjointSplineBasis(L0, 16; hbar = hbar0)
    @test eltype(sb_L) === T && sb_L.domain == (zero(T), L0) && degree(sb_L.xbasis) == 3
    sb_dom_def = CoadjointSplineBasis((zero(T), L0), 16; hbar = hbar0)
    @test degree(sb_dom_def.xbasis) == 3
    xb_direct = PeriodicBSplineBasis(UniformMesh(16, zero(T) .. L0), 3)
    sb_xb = CoadjointSplineBasis(xb_direct; hbar = hbar0)
    @test sb_xb.xbasis === xb_direct && eltype(sb_xb) === T

    @testset "Basis argument validation (MU1)" begin
        # Odd N, N < 4, reversed / zero / non-finite domain, invalid hbar
        for ctor in (
            (dom, N, h) -> CoadjointFourierBasis(dom, N; hbar = h),
            (dom, N, h) -> CoadjointSplineBasis(dom, N, 3; hbar = h)
        )
            @test_throws r"requires an even N ≥ 4" ctor((zero(T), L0), 15, hbar0)
            @test_throws r"requires an even N ≥ 4" ctor((zero(T), L0), 2, hbar0)
            @test_throws r"requires an even N ≥ 4" ctor((zero(T), L0), 0, hbar0)
            @test_throws r"requires an even N ≥ 4" ctor((zero(T), L0), -4, hbar0)
            @test_throws r"requires a finite domain \(a, b\) with b > a" ctor(
                (T(2), T(1)), 16, hbar0)
            @test_throws r"requires a finite domain \(a, b\) with b > a" ctor(
                (T(1), T(1)), 16, hbar0)
            @test_throws r"requires a finite domain \(a, b\) with b > a" ctor(
                (zero(T), T(Inf)), 16, hbar0)
            @test_throws r"requires a finite domain \(a, b\) with b > a" ctor(
                (-T(Inf), one(T)), 16, hbar0)
            @test_throws r"requires a finite domain \(a, b\) with b > a" ctor(
                (T(NaN), one(T)), 16, hbar0)
            @test_throws r"requires finite hbar > 0" ctor((zero(T), L0), 16, zero(T))
            @test_throws r"requires finite hbar > 0" ctor((zero(T), L0), 16, -T(0.1))
            @test_throws r"requires finite hbar > 0" ctor((zero(T), L0), 16, T(NaN))
            @test_throws r"requires finite hbar > 0" ctor((zero(T), L0), 16, T(Inf))
            @test_throws r"requires finite hbar > 0" ctor((zero(T), L0), 16, -T(Inf))
            if T === Float32
                @test_throws r"requires finite hbar > 0" ctor((zero(T), L0), 16, 1.0e39)
                @test_throws r"requires finite hbar > 0" ctor((zero(T), L0), 16, 1.0e-50)
            end
        end
        # L <= 0 / non-finite on single-L constructors
        @test_throws r"requires a finite domain \(a, b\) with b > a" CoadjointFourierBasis(
            zero(T), 16; hbar = hbar0)
        @test_throws r"requires a finite domain \(a, b\) with b > a" CoadjointFourierBasis(
            -L0, 16; hbar = hbar0)
        @test_throws r"requires a finite domain \(a, b\) with b > a" CoadjointSplineBasis(
            zero(T), 16; hbar = hbar0)
        @test_throws r"requires a finite domain \(a, b\) with b > a" CoadjointSplineBasis(
            -L0, 16; hbar = hbar0)

        # Spline degree guards and direct PeriodicBSplineBasis guards
        @test_throws r"requires degree ≥ 1" CoadjointSplineBasis(
            (zero(T), L0), 16, 0; hbar = hbar0)
        @test_throws r"requires degree ≥ 1" CoadjointSplineBasis(
            (zero(T), L0), 16, -1; hbar = hbar0)
        @test_throws r"requires N > degree" CoadjointSplineBasis(
            (zero(T), L0), 4, 4; hbar = hbar0)
        @test_throws r"requires degree ≥ 1" CoadjointSplineBasis(
            PeriodicBSplineBasis(UniformMesh(16, zero(T) .. L0), 0); hbar = hbar0)
        @test_throws r"requires an even N ≥ 4" CoadjointSplineBasis(
            PeriodicBSplineBasis(UniformMesh(15, zero(T) .. L0), 3); hbar = hbar0)
        @test_throws r"requires an even N ≥ 4" CoadjointSplineBasis(
            PeriodicBSplineBasis(UniformMesh(2, zero(T) .. L0), 1); hbar = hbar0)
    end

    @testset "Non-uniform spline refusal (MU2)" begin
        gm = GradedMesh(16, zero(T) .. L0)
        xb_graded = PeriodicBSplineBasis(gm, 3)
        @test_throws r"on a UniformMesh" CoadjointSplineBasis(xb_graded; hbar = hbar0)
    end
end

@testset "CoadjointOrbitDistribution direct constructor and validation, $T" for T in (Float64, Float32)
    N = 16
    L = T(4π)
    hbar = T(0.35)
    bases = (
        CoadjointFourierBasis((zero(T), L), N; hbar),
        CoadjointSplineBasis((zero(T), L), N, 3; hbar)
    )

    for b in bases
        U_ok = zeros(Complex{T}, N, 2)
        U_ok[1, 1] = one(Complex{T})
        U_ok[2, 2] = one(Complex{T})
        Λ_ok = T[1.7, 0.5]

        d = CoadjointOrbitDistribution(b, U_ok, Λ_ok)
        @test d isa DistributionFunction{T, 1, 1}
        @test eltype(d) === T
        @test size(d) == (N, 2)
        @test d.U isa Matrix{Complex{T}}
        @test d.Λ isa Vector{T}

        # Non-aliasing: mutating caller buffers must not mutate d
        U_ok[1, 1] = Complex{T}(99, 0)
        Λ_ok[1] = T(99)
        @test d.U[1, 1] == one(Complex{T})
        @test d.Λ[1] == T(1.7)

        # Real matrix and zero weights accepted
        U_real = zeros(T, N, 1)
        U_real[1, 1] = one(T)
        d_zero = CoadjointOrbitDistribution(b, U_real, T[zero(T)])
        @test d_zero.Λ == T[zero(T)]

        # DimensionMismatch on row count or Λ length
        @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution: U has " CoadjointOrbitDistribution(
            b, zeros(Complex{T}, N - 1, 2), T[1, 1])
        @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution: U has " CoadjointOrbitDistribution(
            b, zeros(Complex{T}, N + 1, 2), T[1, 1])
        @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution: Λ has length " CoadjointOrbitDistribution(
            b, zeros(Complex{T}, N, 2), T[1])
        @test_throws r"^DimensionMismatch: CoadjointOrbitDistribution: Λ has length " CoadjointOrbitDistribution(
            b, zeros(Complex{T}, N, 2), T[1, 1, 1])

        # Rank bounds
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution: rank r = 0 must lie in " CoadjointOrbitDistribution(
            b, zeros(Complex{T}, N, 0), T[])
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution: rank r = .* must lie in " CoadjointOrbitDistribution(
            b, zeros(Complex{T}, N, N + 1), ones(T, N + 1))

        # Validation of converted U and Λ (MU5)
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution: Λ entries must be non-negative" CoadjointOrbitDistribution(
            b, zeros(Complex{T}, N, 2), T[1.0, -1.0e-5])
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution: Λ contains non-finite" CoadjointOrbitDistribution(
            b, zeros(Complex{T}, N, 1), T[T(NaN)])
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution: Λ contains non-finite" CoadjointOrbitDistribution(
            b, zeros(Complex{T}, N, 1), T[T(Inf)])
        U_nan = copy(d.U)
        U_nan[3, 1] = Complex{T}(T(NaN), zero(T))
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution: U contains non-finite" CoadjointOrbitDistribution(
            b, U_nan, T[1.0, 0.5])
        U_inf = copy(d.U)
        U_inf[3, 1] = Complex{T}(zero(T), T(Inf))
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution: U contains non-finite" CoadjointOrbitDistribution(
            b, U_inf, T[1.0, 0.5])

        if T === Float32
            # Float64 values finite in Float64 that overflow to Inf32 in Float32 (MU5)
            U_ovf = zeros(ComplexF64, N, 1)
            U_ovf[1, 1] = 1.0e300 + 0.0im
            @test_throws r"^ArgumentError: CoadjointOrbitDistribution: U contains non-finite" CoadjointOrbitDistribution(
                b, U_ovf, Float64[1.0])
            U_unit = zeros(ComplexF64, N, 1)
            U_unit[1, 1] = 1.0 + 0.0im
            @test_throws r"^ArgumentError: CoadjointOrbitDistribution: Λ contains non-finite" CoadjointOrbitDistribution(
                b, U_unit, Float64[1.0e300])
        end
    end
end

@testset "Positive factorisation, rank truncation, and edge cases, $T" for T in (Float64, Float32)
    e = eps(T)
    N = 24
    L = T(4π)
    V_eff = T(5.0)
    hbar = coadjoint_hbar(L, V_eff, 12)

    for dom in ((zero(T), L), (-L / T(2), L / T(2)))
        a = dom[1]
        # Asymmetric two-stream Maxwellian with non-unit amplitude so multiple ranks carry weight
        f0(x, v) = T(1.7) * (one(T) + T(0.25) * cos(T(0.5) * (x - a) + T(0.3))) *
                   (exp(-((v - T(1.4))^2) / T(2)) +
                    T(0.6) * exp(-((v + T(1.1))^2) / T(2))) / sqrt(T(2π))

        fb = CoadjointFourierBasis(dom, N; hbar)
        sb = CoadjointSplineBasis(dom, N, 3; hbar)

        for (kind, b) in ((:fourier, fb), (:spline, sb))
            d_def = CoadjointOrbitDistribution(b, f0)
            @test eltype(d_def) === T
            @test d_def.U isa Matrix{Complex{T}}
            @test d_def.Λ isa Vector{T}
            @test all(>=(zero(T)), d_def.Λ)
            @test 1 ≤ size(d_def, 2) ≤ N

            # Orthonormality (MU3 for spline)
            if kind === :fourier
                @test norm(d_def.U' * d_def.U - I) ≤ 64 * e * sqrt(T(N))
            else
                @test norm(d_def.U' * b.M * d_def.U - I) ≤ 128 * e * sqrt(T(N))
            end

            # Full-rank reference (rmax = N, rtol = 0), including a rank-deficient f0 whose
            # trailing singular values are exact zero
            d_full = CoadjointOrbitDistribution(
                b, f0; rmax = N, rtol = zero(T), rescale_mass = false)
            @test size(d_full, 2) == N
            total_mass = sum(d_full.Λ)
            @test total_mass > zero(T)

            f_rank1(x, v) = (x == a && v == zero(T)) ? one(T) : zero(T)
            if kind === :fourier
                d_r1_full = CoadjointOrbitDistribution(
                    b, f_rank1; rmax = N, rtol = zero(T), rescale_mass = false)
                @test size(d_r1_full, 2) == N
                @test d_r1_full.Λ[1] > zero(T)
                @test iszero(d_r1_full.Λ[end])
            end

            # Truncation to rmax = 1 and rmax = 4 with rescale_mass = true vs false
            d_r1 = CoadjointOrbitDistribution(
                b, f0; rmax = 1, rtol = zero(T), rescale_mass = true)
            @test size(d_r1, 2) == 1
            @test isapprox(sum(d_r1.Λ), total_mass; rtol = 64 * e)

            d_r4_res = CoadjointOrbitDistribution(
                b, f0; rmax = 4, rtol = zero(T), rescale_mass = true)
            d_r4_raw = CoadjointOrbitDistribution(
                b, f0; rmax = 4, rtol = zero(T), rescale_mass = false)
            @test size(d_r4_res, 2) == 4 && size(d_r4_raw, 2) == 4
            @test isapprox(sum(d_r4_res.Λ), total_mass; rtol = 64 * e)
            @test sum(d_r4_raw.Λ) < total_mass

            # Partially negative f0 clipped to 0
            f_neg(x, v) = cos(T(0.5) * (x - a)) * exp(-(v^2) / T(2))
            d_neg = CoadjointOrbitDistribution(b, f_neg)
            @test all(>=(zero(T)), d_neg.Λ)
            @test sum(d_neg.Λ) > zero(T)

            # Identically zero and everywhere negative f0 (MU4)
            for f_z in ((x, v) -> zero(T), (x, v) -> -one(T))
                d_z = CoadjointOrbitDistribution(b, f_z)
                @test size(d_z) == (N, 1)
                @test d_z.Λ == T[zero(T)]
                @test all(isfinite, d_z.U) && all(isfinite, d_z.Λ)
                if kind === :fourier
                    @test norm(d_z.U' * d_z.U - I) ≤ 64 * e
                else
                    @test norm(d_z.U' * b.M * d_z.U - I) ≤ 128 * e
                end
            end

            # Invalid keyword arguments and non-finite f0
            @test_throws r"rmax = 0 must lie in" CoadjointOrbitDistribution(b, f0; rmax = 0)
            @test_throws r"rmax = .* must lie in" CoadjointOrbitDistribution(
                b, f0; rmax = N + 1)
            @test_throws r"rtol must be finite and ≥ 0" CoadjointOrbitDistribution(
                b, f0; rtol = -T(1e-3))
            @test_throws r"rtol must be finite and ≥ 0" CoadjointOrbitDistribution(
                b, f0; rtol = T(NaN))
            @test_throws r"rtol must be finite and ≥ 0" CoadjointOrbitDistribution(
                b, f0; rtol = T(Inf))
            @test_throws r"f0 returned non-finite" CoadjointOrbitDistribution(
                b, (x, v) -> T(NaN))
            @test_throws r"f0 returned non-finite" CoadjointOrbitDistribution(
                b, (x, v) -> T(Inf))
            @test_throws r"f0 returned non-finite" CoadjointOrbitDistribution(
                b, (x, v) -> -T(Inf))
            if T === Float32
                @test_throws r"f0 returned non-finite" CoadjointOrbitDistribution(
                    b, (x, v) -> 1.0e300)
            end
        end
    end
end

# Helper: build an M-orthonormal spline coefficient vector for a smooth complex function ψ(x)
function _project_spline_orbital(sb::CoadjointSplineBasis{T}, ψ) where {T}
    vals = Complex{T}[ψ(x) for x in sb.xq]
    rhs = sb.B0 * (sb.wq .* vals)
    c = Matrix{Complex{T}}(undef, sb.N, 1)
    c[:, 1] .= Matrix(sb.M) \ rhs
    nrm = sqrt(real(dot(view(c, :, 1), sb.M * view(c, :, 1))))
    c ./= nrm
    return c
end

@testset "Exact operator invariants (coadjoint_invariants), $T" for T in (Float64, Float32)
    e = eps(T)
    N = 32
    L = T(4π)
    hbar = T(0.37)

    for dom in ((zero(T), L), (-L / T(2), L / T(2)))
        a = dom[1]
        fb = CoadjointFourierBasis(dom, N; hbar)
        sb = CoadjointSplineBasis(dom, N, 3; hbar)

        # (a) Single plane-wave mode k_m != 0 (both positive and negative k_m; MU6, MU7)
        λ = T(2.3)
        for m_idx in (3, N - 1)  # m=3 -> k = +2*(2π/L) > 0; m=N-1 -> k = -2*(2π/L) < 0
            km = fb.k[m_idx]
            @test !iszero(km)

            # Fourier plane wave
            Uf = reshape(Complex{T}[cis(km * (xj - a)) / sqrt(T(N)) for xj in fb.x], N, 1)
            df = CoadjointOrbitDistribution(fb, Uf, T[λ])
            invf = coadjoint_invariants(df)
            for v in values(invf)
                @test typeof(v) === T
            end
            @test invf.energy == invf.energy_kinetic + invf.energy_potential
            @test isapprox(invf.mass, λ; rtol = 128 * e)
            @test isapprox(invf.momentum, λ * hbar * km; rtol = 128 * e)
            @test isapprox(invf.energy_kinetic, T(0.5) * λ * (hbar * km)^2; rtol = 128 * e)
            @test abs(invf.energy_potential) ≤ 128 * e * λ
            @test isapprox(invf.purity_casimir, λ^2 / (T(4) * T(π) * hbar); rtol = 128 * e)

            # Spline plane wave
            Cs = _project_spline_orbital(sb, x -> cis(km * (x - a)) / sqrt(L))
            ds = CoadjointOrbitDistribution(sb, Cs, T[λ])
            invs = coadjoint_invariants(ds)
            for v in values(invs)
                @test typeof(v) === T
            end
            @test invs.energy == invs.energy_kinetic + invs.energy_potential
            @test isapprox(invs.mass, λ; rtol = 256 * e)
            @test isapprox(invs.purity_casimir, λ^2 / (T(4) * T(π) * hbar); rtol = 256 * e)
            @test isapprox(invs.momentum, λ * hbar * km; rtol = T(1e-3))
            @test isapprox(invs.energy_kinetic, T(0.5) * λ * (hbar * km)^2; rtol = T(1e-3))
            @test abs(invs.energy_potential) ≤ T(1e-5)
        end

        # (b) Two-mode superposition producing cosine density modulation (MU6)
        γ = T(0.4)
        k1 = fb.k[2]  # 2π / L
        λ_mod = T(1.9)
        ρ̄ = λ_mod / L
        α = (T(2) * γ) / (one(T) + γ^2)
        epot_exact = (L / T(4)) * (ρ̄ * α)^2 / (k1^2)

        Uf_mod = reshape(
            Complex{T}[(one(T) + γ * cis(k1 * (xj - a))) / sqrt(T(N) * (one(T) + γ^2))
                       for xj in fb.x],
            N, 1)
        invf_mod = coadjoint_invariants(CoadjointOrbitDistribution(fb, Uf_mod, T[λ_mod]))
        @test isapprox(invf_mod.energy_potential, epot_exact; rtol = 128 * e)
        @test isapprox(invf_mod.mass, λ_mod; rtol = 128 * e)

        Cs_mod = _project_spline_orbital(
            sb, x -> (one(T) + γ * cis(k1 * (x - a))) / sqrt(L * (one(T) + γ^2)))
        invs_mod = coadjoint_invariants(CoadjointOrbitDistribution(sb, Cs_mod, T[λ_mod]))
        @test isapprox(invs_mod.energy_potential, epot_exact; rtol = T(1e-3))
        @test isapprox(invs_mod.mass, λ_mod; rtol = 256 * e)

        # (c) Multi-rank non-equal-weight state and zero-weight state
        Λ_multi = T[1.7, 0.9, 0.3]
        Uf_m = hcat(
            Complex{T}[cis(fb.k[1] * (xj - a)) / sqrt(T(N)) for xj in fb.x],
            Complex{T}[cis(fb.k[2] * (xj - a)) / sqrt(T(N)) for xj in fb.x],
            Complex{T}[cis(fb.k[N] * (xj - a)) / sqrt(T(N)) for xj in fb.x]
        )
        invf_m = coadjoint_invariants(CoadjointOrbitDistribution(fb, Uf_m, Λ_multi))
        @test all(v -> typeof(v) === T, values(invf_m))
        @test invf_m.energy == invf_m.energy_kinetic + invf_m.energy_potential
        @test isapprox(invf_m.mass, sum(Λ_multi); rtol = 128 * e)
        @test isapprox(
            invf_m.purity_casimir, sum(Λ_multi .^ 2) / (T(4) * T(π) * hbar); rtol = 128 * e)
        @test isapprox(
            invf_m.momentum,
            Λ_multi[2] * fb.v[2] + Λ_multi[3] * fb.v[N];
            rtol = 128 * e
        )

        Cs_m = hcat(
            _project_spline_orbital(sb, x -> one(Complex{T}) / sqrt(L)),
            _project_spline_orbital(sb, x -> cis(k1 * (x - a)) / sqrt(L)),
            _project_spline_orbital(sb, x -> cis(-k1 * (x - a)) / sqrt(L))
        )
        # Re-orthonormalise Cs_m in M-metric via QR of M^{1/2} Cs_m
        d_s_multi = CoadjointOrbitDistribution(sb, Cs_m, Λ_multi)
        invs_m = coadjoint_invariants(d_s_multi)
        @test all(v -> typeof(v) === T, values(invs_m))
        @test invs_m.energy == invs_m.energy_kinetic + invs_m.energy_potential
        @test isapprox(invs_m.mass, sum(Λ_multi); rtol = 256 * e)

        # Zero-weight state
        for b in (fb, sb)
            dz = CoadjointOrbitDistribution(b, (x, v) -> zero(T))
            invz = coadjoint_invariants(dz)
            @test all(v -> typeof(v) === T && iszero(v), values(invz))
        end
    end
end

@testset "Wigner and Husimi readouts, $T" for T in (Float64, Float32)
    e = eps(T)
    N = 32
    L = T(4π)
    V_eff = T(5.0)
    hbar = coadjoint_hbar(L, V_eff, 16)

    @testset "Wigner moments, Nyquist split (MU9), off-grid x, and shifted domain (MU10)" begin
        for dom in ((zero(T), L), (-L / T(2), L / T(2)))
            a = dom[1]
            fb = CoadjointFourierBasis(dom, N; hbar)
            sb = CoadjointSplineBasis(dom, N, 3; hbar)

            # Spatially localised orbital centred at a + L/4 (breaks L/2 shift symmetry for MU10)
            x_peak = a + L / T(4)
            w_loc = T(0.8)
            ψ_loc(x) = begin
                d0 = mod(x - x_peak + L / T(2), L) - L / T(2)
                exp(-(d0^2) / (T(2) * w_loc^2)) * cis(fb.k[2] * (x - a))
            end

            # Fourier localised state
            uf_raw = Complex{T}[ψ_loc(xj) for xj in fb.x]
            uf_raw ./= norm(uf_raw)
            df = CoadjointOrbitDistribution(fb, reshape(uf_raw, N, 1), T[T(1.8)])
            invf = coadjoint_invariants(df)

            Wf = wigner_distribution(df, fb.x, fb.v)
            @test eltype(Wf) === T && size(Wf) == (N, N)
            @test isapprox(fb.hx * fb.hv * sum(Wf), invf.mass; rtol = 128 * e)

            # Spatial density marginal matches exact ρ(x_j) (and peaks at x_peak, catching MU10)
            ρ_f = T[inv(fb.hx) * df.Λ[1] * abs2(df.U[j, 1]) for j in 1:N]
            ρ_W_f = fb.hv .* vec(sum(Wf; dims = 2))
            @test norm(ρ_W_f - ρ_f) ≤ 128 * e * norm(ρ_f)
            @test argmax(ρ_W_f) == argmax(ρ_f)

            # Off-grid x_eval (near peak and mid-domain) and callable d(x, v) / evaluate(d, [x], [v])
            x_off = T[x_peak + T(0.37) * fb.hx, a + T(7.61) * fb.hx]
            Wf_off = wigner_distribution(df, x_off, fb.v)
            @test eltype(Wf_off) === T && size(Wf_off) == (2, N)
            @test isapprox(df(x_off[1], fb.v[3]), Wf_off[1, 3]; rtol = 32 * e, atol = 32 *
                                                                                      e)
            @test isapprox(
                evaluate(df, [x_off[2]], [fb.v[5]]), Wf_off[2, 5]; rtol = 32 * e, atol = 32 *
                                                                                         e)

            # Periodic wrap of x_eval by +3L (and large finite x_eval without Int overflow)
            Wf_wrap = wigner_distribution(df, fb.x .+ T(3) * L, fb.v)
            @test norm(Wf_wrap - Wf) ≤ 128 * e * norm(Wf)
            Wf_off_wrap = wigner_distribution(df, x_off .+ T(3) * L, fb.v)
            @test norm(Wf_off_wrap - Wf_off) ≤ 128 * e * max(one(T), norm(Wf_off))

            # Off-grid Fourier density marginal matches exact trigonometric interpolant
            Uf_k = Complex{T}[sum(df.U[j, 1] * cis(-T(2π) * T((m - 1) * (j - 1)) / T(N))
                              for j in 1:N) for m in 1:N]
            for (i, xi) in enumerate(x_off)
                ξ = xi - a
                ψ_exact = zero(Complex{T})
                for m in 1:N
                    if m == N ÷ 2 + 1
                        ψ_exact += Uf_k[m] * cos(abs(fb.k[m]) * ξ)
                    else
                        ψ_exact += Uf_k[m] * cis(fb.k[m] * ξ)
                    end
                end
                ψ_exact /= (T(N) * sqrt(fb.hx))
                ρ_exact = df.Λ[1] * abs2(ψ_exact)
                @test isapprox(fb.hv * sum(view(Wf_off, i, :)), ρ_exact;
                    rtol = 128 * e, atol = 128 * e * maximum(ρ_f))
            end

            # Spline localised state
            Cs = _project_spline_orbital(sb, ψ_loc)
            ds = CoadjointOrbitDistribution(sb, Cs, T[T(1.8)])
            invs = coadjoint_invariants(ds)
            x_s_grid = T[a + T(j - 1) * sb.hx for j in 1:N]
            Ws = wigner_distribution(ds, x_s_grid, sb.v)
            @test eltype(Ws) === T && size(Ws) == (N, N)
            @test isapprox(sb.hx * sb.hv * sum(Ws), invs.mass; rtol = T(1e-3))

            # Peak at x_peak (catches MU10 on spline)
            ρ_W_s = sb.hv .* vec(sum(Ws; dims = 2))
            @test argmax(ρ_W_s) == argmax(ρ_f)

            # Off-grid spline Wigner matches evaluate(ds, [x], [v]) and exact B-spline density marginal
            Ws_off = wigner_distribution(ds, x_off, sb.v)
            @test eltype(Ws_off) === T && size(Ws_off) == (2, N)
            @test isapprox(ds(x_off[1], sb.v[3]), Ws_off[1, 3]; rtol = 32 * e, atol = 32 *
                                                                                      e)
            buf = zeros(T, local_width(sb.xbasis))
            for (i, xi) in enumerate(x_off)
                j0 = evaluate_all!(buf, sb.xbasis, xi, 0)
                ψ_s = zero(Complex{T})
                for t in eachindex(buf)
                    ψ_s += buf[t] * ds.U[basis_index(sb.xbasis, j0 + t - 1), 1]
                end
                ρ_s_exact = ds.Λ[1] * abs2(ψ_s)
                @test isapprox(sb.hv * sum(view(Ws_off, i, :)), ρ_s_exact;
                    rtol = 128 * e, atol = 128 * e * maximum(ρ_W_s))
            end
        end

        # Active Nyquist mode on Fourier (MU9: split 0.5 factor and 2.0 scale factor)
        fb_nyq = CoadjointFourierBasis((zero(T), L), N; hbar)
        U_nyq = reshape(Complex{T}[T((-1)^(j - 1)) / sqrt(T(N)) for j in 1:N], N, 1)
        λ_nyq = T(1.5)
        d_nyq = CoadjointOrbitDistribution(fb_nyq, U_nyq, T[λ_nyq])
        x_2N = T[T(j - 1) * (fb_nyq.hx / T(2)) for j in 1:(2 * N)]
        W_nyq = wigner_distribution(d_nyq, x_2N, fb_nyq.v)
        ρ_2N = fb_nyq.hv .* vec(sum(W_nyq; dims = 2))
        # On the N-grid nodes (odd indices of 2N), cos(k_nyq * x)^2 = 1 -> ρ = λ / L
        @test all(j -> isapprox(ρ_2N[2 * j - 1], λ_nyq / L; rtol = 128 * e), 1:N)
        # On the half-grid nodes (even indices of 2N), cos(k_nyq * x) = 0 -> ρ = 0 (catches missing 0.5 split!)
        @test all(j -> abs(ρ_2N[2 * j]) ≤ 128 * e * (λ_nyq / L), 1:N)
        # Total mass on the N-grid matches λ_nyq (catches missing 2 factor!)
        @test isapprox(fb_nyq.hx * sum(ρ_2N[1:2:end]), λ_nyq; rtol = 128 * e)
    end

    @testset "Husimi positivity, off-lattice v_eval mass (MU8), and zero-point kinetic shift" begin
        # Two-peak cat state with support near the periodic boundary x = a == b (crucial for MU8)
        # AND strongly negative Wigner interference fringes
        for dom in ((zero(T), L), (-L / T(2), L / T(2)))
            a = dom[1]
            fb = CoadjointFourierBasis(dom, N; hbar)
            sb = CoadjointSplineBasis(dom, N, 3; hbar)

            # Two coherent bumps straddling the periodic boundary x = a (at a - 1.5 and a + 1.5)
            w_cat = T(0.6)
            ψ_cat(x) = begin
                d1 = mod(x - (a - T(1.5)) + L / T(2), L) - L / T(2)
                d2 = mod(x - (a + T(1.5)) + L / T(2), L) - L / T(2)
                exp(-(d1^2) / (T(2) * w_cat^2)) + exp(-(d2^2) / (T(2) * w_cat^2))
            end

            uf_cat = Complex{T}[ψ_cat(xj) for xj in fb.x]
            uf_cat ./= norm(uf_cat)
            df_cat = CoadjointOrbitDistribution(fb, reshape(uf_cat, N, 1), T[T(1.4)])

            Cs_cat = _project_spline_orbital(sb, ψ_cat)
            ds_cat = CoadjointOrbitDistribution(sb, Cs_cat, T[T(1.4)])

            # Off-lattice velocity grid (NOT multiples of hv = 2π hbar / L) covering one full
            # periodic velocity box [-N*hv/2, N*hv/2)
            nv_off = 96
            Vmax = T(0.5) * T(N) * fb.hv
            dv_off = T(2) * Vmax / T(nv_off)
            v_off = T[-Vmax + (T(j) - T(0.5) + T(0.13)) * dv_off for j in 1:nv_off]
            # Confirm v_off is genuinely off the discrete hv lattice
            @test any(vj -> abs(vj / fb.hv - round(vj / fb.hv)) > T(0.1), v_off)

            x_grid = T[a + T(j - 1) * fb.hx for j in 1:N]

            for (kind, d_cat, b) in ((:fourier, df_cat, fb), (:spline, ds_cat, sb))
                inv_cat = coadjoint_invariants(d_cat)
                W_cat = wigner_distribution(d_cat, x_grid, b.v)
                @test minimum(W_cat) < T(-1e-3)

                # Default sigma = sqrt(hbar)
                H_def = husimi_distribution(d_cat, x_grid, v_off)
                @test eltype(H_def) === T && size(H_def) == (N, nv_off)
                @test minimum(H_def) >= zero(T)

                # Explicit squeezed sigma != sqrt(hbar)
                σ_sq = T(1.35) * sqrt(b.hbar)
                H_sq = husimi_distribution(d_cat, x_grid, v_off; sigma = σ_sq)
                @test eltype(H_sq) === T && size(H_sq) == (N, nv_off)
                @test minimum(H_sq) >= zero(T)
                @test H_sq != H_def

                # Off-lattice integrated mass (MU8 catches raw x_l with O(1%) boundary phase error!)
                mass_H = b.hx * dv_off * sum(H_def)
                mass_tol = (kind === :fourier && T === Float64) ? 1.0e-10 : T(1e-3)
                @test isapprox(mass_H, inv_cat.mass; rtol = mass_tol)

                # Zero-point kinetic energy shift: Ekin_H == Ekin + (hbar^2 / (4 σ^2)) * mass
                for (H_cur, σ_cur) in ((H_def, sqrt(b.hbar)), (H_sq, σ_sq))
                    ekin_H = zero(T)
                    for j in 1:nv_off
                        vj2 = T(0.5) * v_off[j]^2
                        s_x = zero(T)
                        for i in 1:N
                            s_x += H_cur[i, j]
                        end
                        ekin_H += b.hx * dv_off * vj2 * s_x
                    end
                    ekin_expected = inv_cat.energy_kinetic +
                                    (b.hbar^2 / (T(4) * σ_cur^2)) * inv_cat.mass
                    ekin_tol = T === Float64 ? 1.0e-4 : T(1e-3)
                    @test isapprox(ekin_H, ekin_expected; rtol = ekin_tol)
                end
            end
        end

        # Shifted-domain Husimi spatial marginal peak check (MU10)
        dom_sh = (-L / T(2), L / T(2))
        a_sh = dom_sh[1]
        x_pk = a_sh + L / T(4)
        fb_sh = CoadjointFourierBasis(dom_sh, N; hbar)
        sb_sh = CoadjointSplineBasis(dom_sh, N, 3; hbar)
        ψ_pk(x) = exp(-(mod(x - x_pk + L / T(2), L) - L / T(2))^2 / T(0.8))
        u_pk = Complex{T}[ψ_pk(xj) for xj in fb_sh.x]
        u_pk ./= norm(u_pk)
        df_pk = CoadjointOrbitDistribution(fb_sh, reshape(u_pk, N, 1), T[one(T)])
        ds_pk = CoadjointOrbitDistribution(sb_sh, _project_spline_orbital(sb_sh, ψ_pk), T[one(T)])
        x_sh = T[a_sh + T(j - 1) * fb_sh.hx for j in 1:N]
        expected_peak_idx = argmin(abs.(x_sh .- x_pk))
        for d_pk in (df_pk, ds_pk)
            H_pk = husimi_distribution(d_pk, x_sh, fb_sh.v)
            @test argmax(vec(sum(H_pk; dims = 2))) == expected_peak_idx
        end
    end

    @testset "Readout empty inputs, extreme sigma, and validation" begin
        fb = CoadjointFourierBasis((zero(T), L), N; hbar)
        sb = CoadjointSplineBasis((zero(T), L), N, 3; hbar)
        for b in (fb, sb)
            d = CoadjointOrbitDistribution(b, (x, v) -> exp(-(v^2) / T(2)))

            # Empty vectors
            W_ex = wigner_distribution(d, T[], b.v)
            @test W_ex isa Matrix{T} && size(W_ex) == (0, N)
            W_ev = wigner_distribution(d, T[zero(T)], T[])
            @test W_ev isa Matrix{T} && size(W_ev) == (1, 0)
            H_ex = husimi_distribution(d, T[], b.v)
            @test H_ex isa Matrix{T} && size(H_ex) == (0, N)
            H_ev = husimi_distribution(d, T[zero(T)], T[])
            @test H_ev isa Matrix{T} && size(H_ev) == (1, 0)

            # Non-finite x_eval / v_eval
            for fn in (wigner_distribution, husimi_distribution)
                @test_throws r"^ArgumentError: .*: x_eval contains non-finite" fn(
                    d, T[T(NaN)], b.v)
                @test_throws r"^ArgumentError: .*: x_eval contains non-finite" fn(
                    d, T[T(Inf)], b.v)
                @test_throws r"^ArgumentError: .*: x_eval contains non-finite" fn(
                    d, T[-T(Inf)], b.v)
                @test_throws r"^ArgumentError: .*: v_eval contains non-finite" fn(
                    d, T[zero(T)], T[T(NaN)])
                @test_throws r"^ArgumentError: .*: v_eval contains non-finite" fn(
                    d, T[zero(T)], T[T(Inf)])
                if T === Float32
                    @test_throws r"^ArgumentError: .*: x_eval contains entries that overflow" fn(
                        d, Float64[1.0e300], b.v)
                    @test_throws r"^ArgumentError: .*: v_eval contains entries that overflow" fn(
                        d, T[zero(T)], Float64[1.0e300])
                end
            end

            # Invalid sigma
            @test_throws r"^ArgumentError: husimi_distribution: sigma must be finite and positive" husimi_distribution(
                d, T[zero(T)], b.v; sigma = zero(T))
            @test_throws r"^ArgumentError: husimi_distribution: sigma must be finite and positive" husimi_distribution(
                d, T[zero(T)], b.v; sigma = -one(T))
            @test_throws r"^ArgumentError: husimi_distribution: sigma must be finite and positive" husimi_distribution(
                d, T[zero(T)], b.v; sigma = T(NaN))
            @test_throws r"^ArgumentError: husimi_distribution: sigma must be finite and positive" husimi_distribution(
                d, T[zero(T)], b.v; sigma = T(Inf))
            @test_throws r"^ArgumentError: husimi_distribution: sigma must be finite and positive" husimi_distribution(
                d, T[zero(T)], b.v; sigma = -T(Inf))
            if T === Float32
                @test_throws r"^ArgumentError: husimi_distribution: sigma must be finite and positive" husimi_distribution(
                    d, T[zero(T)], b.v; sigma = 1.0e39)
                @test_throws r"^ArgumentError: husimi_distribution: sigma must be finite and positive" husimi_distribution(
                    d, T[zero(T)], b.v; sigma = 1.0e-50)
            end

            # Hostile but valid extreme sigma (tiny and huge) produce finite non-negative output
            H_tiny = husimi_distribution(
                d, T[T(0.37) * b.hx], T[zero(T)]; sigma = T(1e-3) * b.hx)
            @test all(isfinite, H_tiny) && minimum(H_tiny) >= zero(T)
            H_huge = husimi_distribution(d, T[zero(T)], T[zero(T)]; sigma = T(100) * L)
            @test all(isfinite, H_huge) && minimum(H_huge) >= zero(T)
            H_giant = husimi_distribution(d, T[zero(T)], T[zero(T)]; sigma = floatmax(T) /
                                                                             T(2))
            @test all(isfinite, H_giant) && minimum(H_giant) >= zero(T)
        end
    end
end
