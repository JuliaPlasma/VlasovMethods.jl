using LinearAlgebra
using Random
using SparseArrays
using Test
using VlasovMethods
using VlasovMethods: AbstractCoadjointBasis, DistributionFunction

include("../helpers/losses.jl")

struct _ZeroBasedVector{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::_ZeroBasedVector) = size(v.data)
Base.axes(v::_ZeroBasedVector) = (0:(length(v.data) - 1),)
Base.getindex(v::_ZeroBasedVector, i::Int) = v.data[i + 1]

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
        # Plain arithmetic: an intermediate L * V_eff beyond floatmax(T) throws the guard's error
        @test_throws r"resulting hbar" coadjoint_hbar(1.0f20, 1.0f20, 10_000)
    else
        @test_throws r"resulting hbar" coadjoint_hbar(1.0e-200, 1.0e-200, 10)
        @test_throws r"resulting hbar" coadjoint_hbar(1.0e155, 1.0e155, 10_000)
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
                @test sb.T_eig[1] == zero(T)
                @test all(>(zero(T)), sb.T_eig[2:end])
                @test norm(sb.T_eig) > zero(T)
                @test norm(sb.T_eig - (T(0.5) * hbar0) .* (sb.K_eig ./ sb.M_eig)) ≤
                      64 * e * norm(sb.T_eig)
                @test all(f -> isconcretetype(fieldtype(typeof(sb), f)), fieldnames(typeof(sb)))

                # Circulant eigenvalue agreement with sparse M, K, and kinetic operator (hbar/2) M⁻¹ K
                xvec = randn(rng, T, N)
                F_dft = Complex{T}[cis(-T(2) * T(π) * T((m - 1) * (j - 1)) / T(N))
                                   for m in 1:N, j in 1:N]
                M_circ = real.(F_dft' * (sb.M_eig .* (F_dft * xvec)) ./ T(N))
                K_circ = real.(F_dft' * (sb.K_eig .* (F_dft * xvec)) ./ T(N))
                T_circ = real.(F_dft' * (sb.T_eig .* (F_dft * xvec)) ./ T(N))
                T_exact = (T(0.5) * hbar0) .* (Matrix(sb.M) \ (sb.K * xvec))
                @test norm(M_circ - sb.M * xvec) ≤ 64 * e * norm(sb.M * xvec)
                @test norm(K_circ - sb.K * xvec) ≤ 64 * e * norm(sb.K * xvec)
                @test norm(T_circ - T_exact) ≤ 128 * e * norm(T_exact)
                if N == 16 && p == 3
                    # Plane-wave kinetic eigenvalue matches (hbar / 2) * k_1^2 to cubic-spline accuracy
                    @test isapprox(sb.T_eig[2], T(0.5) * hbar0 * sb.k[2]^2; rtol = T(1e-3))
                end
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

    @testset "Basis argument validation" begin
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
            # Subnormal hbar or hv, and nodes a + j * hx that collapse in T
            @test_throws r"requires hbar ≥ floatmin" ctor((zero(T), L0), 16, nextfloat(zero(T)))
            @test_throws r"require finite hx > 0 and hv ≥ floatmin" ctor(
                (zero(T), T(100)), 16, floatmin(T))
            @test_throws r"grid nodes a \+ j \* hx collapse" ctor(
                (T(2) / eps(T), T(2) / eps(T) + T(2)), 4, one(T))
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

        # Spectral operator overflow guards at extreme (L, hbar) scales
        @test_throws r"spectral operators overflowed" CoadjointFourierBasis(
            (zero(T), floatmin(T)), 4; hbar = floatmin(T))
        if T === Float32
            @test_throws r"spectral operators overflowed" CoadjointFourierBasis(
                (0.0f0, 1.0f24), 16; hbar = 1.0f0)
            @test_throws r"spectral operators overflowed" CoadjointFourierBasis(
                (0.0f0, 1.0f0), 16; hbar = 1.0f37)
            @test_throws r"spectral operators overflowed" CoadjointFourierBasis(
                (0.0f0, Float32(4π)), 8; hbar = 1.0f20)
            @test_throws r"spectral operators overflowed" CoadjointSplineBasis(
                (0.0f0, 1.0f0), 16, 3; hbar = 1.0f37)
            # k² and v² overflow, while 1 / k² and v² / 2 are representable. G_hat[2] is
            # subnormal, with a spacing of 2^-149 ≈ 5.5e-6 of its value.
            fb_g = CoadjointFourierBasis((0.0f0, 1.0f-19), 4; hbar = 1.0f-19)
            @test isapprox(fb_g.G_hat[2], Float32((Float64(1.0f-19) / 2π)^2); rtol = 1.0f-4)
            fb_kin = CoadjointFourierBasis((0.0f0, Float32(4π)), 4; hbar = 2.0f19)
            @test isapprox(fb_kin.T_kin[3], Float32(Float64(fb_kin.v[3])^2 / 2);
                rtol = 8 * eps(Float32))
            # Valid extreme small (L, hbar) scale: T_eig stays finite without K_eig/M_eig overflow
            sb_tiny = CoadjointSplineBasis((0.0f0, 1.0f-30), 16, 3; hbar = 1.0f-30)
            @test all(isfinite, sb_tiny.T_eig) && sb_tiny.T_eig[1] == 0.0f0
            d_sb_tiny = CoadjointOrbitDistribution(sb_tiny, (x, v) -> exp(-v^2))
            @test all(isfinite, values(coadjoint_invariants(d_sb_tiny)))
        else
            @test_throws r"spectral operators overflowed" CoadjointFourierBasis(
                (0.0, 1.0e160), 16; hbar = 1.0)
            @test_throws r"spectral operators overflowed" CoadjointFourierBasis(
                (0.0, 1.0), 16; hbar = 1.0e160)
            @test_throws r"spectral operators overflowed" CoadjointSplineBasis(
                (0.0, 1.0), 16, 3; hbar = 1.0e307)
            # G_hat[2] is subnormal, with a spacing of 2^-1074 ≈ 2e-12 of its value.
            fb_g = CoadjointFourierBasis((0.0, 1.0e-155), 4; hbar = 1.0e-155)
            @test isapprox(fb_g.G_hat[2], Float64((big(1.0e-155) / (2 * big(π)))^2);
                rtol = 1.0e-10)
            fb_kin = CoadjointFourierBasis((0.0, 4π), 4; hbar = 1.5e154)
            @test isapprox(fb_kin.T_kin[3], Float64(big(fb_kin.v[3])^2 / 2);
                rtol = 8 * eps(Float64))
            sb_tiny = CoadjointSplineBasis((0.0, 1.0e-160), 16, 3; hbar = 1.0e-160)
            @test all(isfinite, sb_tiny.T_eig) && sb_tiny.T_eig[1] == 0.0
            d_sb_tiny = CoadjointOrbitDistribution(sb_tiny, (x, v) -> exp(-v^2))
            @test all(isfinite, values(coadjoint_invariants(d_sb_tiny)))
        end
    end

    @testset "Non-uniform spline refusal" begin
        gm = GradedMesh(16, zero(T) .. L0)
        xb_graded = PeriodicBSplineBasis(gm, 3)
        @test_throws r"on a UniformMesh" CoadjointSplineBasis(xb_graded; hbar = hbar0)
    end
end

@testset "Basis element types outside Float32 and Float64, $U" for U in (Float16, BigFloat)
    # LAPACK factorises no such T, so every constructor route rejects it at the basis.
    @test_throws r"^ArgumentError: CoadjointFourierBasis requires T = Float32 or Float64" CoadjointFourierBasis(
        (zero(U), U(4π)), 16; hbar = U(0.5))
    @test_throws r"^ArgumentError: CoadjointFourierBasis requires T = Float32 or Float64" CoadjointFourierBasis{U}(
        (0.0, 4π), 16; hbar = 0.5)
    @test_throws r"^ArgumentError: CoadjointSplineBasis requires T = Float32 or Float64" CoadjointSplineBasis(
        (zero(U), U(4π)), 16, 3; hbar = U(0.5))
    @test_throws r"^ArgumentError: CoadjointSplineBasis requires T = Float32 or Float64" CoadjointSplineBasis(
        PeriodicBSplineBasis(UniformMesh(16, zero(U) .. U(4π)), 3); hbar = U(0.5))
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

        # The basis is const; U and Λ can be rebound, as a rank-changing step does
        @test_throws r"^setfield!: const field \.basis of type" (d.basis = d.basis)
        U_new, Λ_new = copy(d.U), copy(d.Λ)
        d.U = U_new
        d.Λ = Λ_new
        @test d.U === U_new && d.Λ === Λ_new
        @test d.U[1, 1] == one(Complex{T}) && d.Λ == T[1.7, 0.5]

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

        # Validation of converted U and Λ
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
            # Float64 values finite in Float64 that overflow to Inf32 in Float32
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

        d_def_by_kind = Dict{Symbol, Any}()
        for (kind, b) in ((:fourier, fb), (:spline, sb))
            d_def = CoadjointOrbitDistribution(b, f0)
            d_def_by_kind[kind] = d_def
            @test eltype(d_def) === T
            @test d_def.U isa Matrix{Complex{T}}
            @test d_def.Λ isa Vector{T}
            @test all(>=(zero(T)), d_def.Λ)
            # Smooth f0 has exponentially decaying spectrum so default rtol truncates strictly below N
            @test 1 ≤ size(d_def, 2) < N

            # Orthonormality (M-orthonormality on the spline basis)
            if kind === :fourier
                @test norm(d_def.U' * d_def.U - I) ≤ 64 * e * sqrt(T(N))
            else
                @test norm(d_def.U' * b.M * d_def.U - I) ≤ 128 * e * sqrt(T(N))
            end

            # Full-rank reference (rmax = N, rtol = 0) checked against independent quadrature mass
            d_full = CoadjointOrbitDistribution(
                b, f0; rmax = N, rtol = zero(T), rescale_mass = false)
            @test size(d_full, 2) == N
            total_mass = sum(d_full.Λ)
            @test total_mass > zero(T)
            if kind === :fourier
                mass_quad = b.hx * b.hv *
                            sum(
                                max(zero(T), f0(xj, vm)) for xj in b.x, vm in b.v)
                @test isapprox(total_mass, mass_quad; rtol = 64 * e)
            else
                mass_quad = b.hv * sum(
                    b.wq[q] * max(zero(T), f0(b.xq[q], vm))
                for q in eachindex(b.xq), vm in b.v)
                @test isapprox(total_mass, mass_quad; rtol = T(1e-3))
            end

            # Explicit non-default positive rtol (catches an ignored rtol)
            rtol_hi = T(1e-2)
            expected_r = max(1, count(>=(rtol_hi * d_full.Λ[1]), d_full.Λ))
            @test 1 ≤ expected_r < N
            d_rtol_raw = CoadjointOrbitDistribution(
                b, f0; rmax = N, rtol = rtol_hi, rescale_mass = false)
            @test size(d_rtol_raw, 2) == expected_r
            @test d_rtol_raw.Λ[end] ≥ rtol_hi * d_rtol_raw.Λ[1] * (one(T) - 64 * e)
            @test d_full.Λ[expected_r + 1] < rtol_hi * d_full.Λ[1]
            d_rtol_res = CoadjointOrbitDistribution(
                b, f0; rmax = N, rtol = rtol_hi, rescale_mass = true)
            @test size(d_rtol_res, 2) == expected_r
            @test isapprox(sum(d_rtol_res.Λ), total_mass; rtol = 64 * e)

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

            # Identically zero and everywhere negative f0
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

        # Cross-check spline vs Fourier positive-factorisation weights and invariants
        inv_f_def = coadjoint_invariants(d_def_by_kind[:fourier])
        inv_s_def = coadjoint_invariants(d_def_by_kind[:spline])
        @test isapprox(inv_s_def.mass, inv_f_def.mass; rtol = T(1e-3))
        @test isapprox(inv_s_def.momentum, inv_f_def.momentum; rtol = T(1e-2))
        @test isapprox(inv_s_def.energy_kinetic, inv_f_def.energy_kinetic; rtol = T(1e-2))
        @test isapprox(inv_s_def.purity_casimir, inv_f_def.purity_casimir; rtol = T(1e-2))
        @test isapprox(d_def_by_kind[:spline].Λ[1], d_def_by_kind[:fourier].Λ[1]; rtol = T(1e-2))
    end

    # Avoid premature hv * fv overflow in _build_positive_factor (hv * 1f37 = 6.28f38 overflows Float32,
    # while the true phase-space mass ~6f37 is finite)
    if T === Float32
        sb_big_hv = CoadjointSplineBasis((0.0f0, 1.0f0), 16, 3; hbar = 10.0f0)
        d_big_fv = CoadjointOrbitDistribution(
            sb_big_hv, (x, v) -> (abs(v) < 1.0f0 && x < 0.1f0) ? 1.0f37 : 0.0f0)
        @test all(isfinite, d_big_fv.U) && all(isfinite, d_big_fv.Λ) &&
              sum(d_big_fv.Λ) > 0.0f0

        fb_big_hv = CoadjointFourierBasis((0.0f0, 1.0f0), 16; hbar = 10.0f0)
        d_big_fv_f = CoadjointOrbitDistribution(
            fb_big_hv, (x, v) -> (abs(v) < 1.0f0 && x < 0.1f0) ? 1.0f37 : 0.0f0)
        @test all(isfinite, d_big_fv_f.U) && all(isfinite, d_big_fv_f.Λ) &&
              sum(d_big_fv_f.Λ) > 0.0f0

        # Avoid a subnormal hx * hv before sqrt in Fourier _build_positive_factor
        fb_tiny_h = CoadjointFourierBasis((0.0f0, 1.0f-19), 16; hbar = floatmin(Float32))
        d_tiny_h = CoadjointOrbitDistribution(
            fb_tiny_h, (x, v) -> iszero(v) ? 1.0f36 : 0.0f0)
        @test all(isfinite, d_tiny_h.U) && all(isfinite, d_tiny_h.Λ) &&
              sum(d_tiny_h.Λ) > 0.0f0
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

        # (a) Single plane-wave mode k_m != 0 (both positive and negative k_m)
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

        # (b) Two-mode superposition producing cosine density modulation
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
        # Projected Fourier modes are mutually M-orthonormal on a uniform periodic spline basis
        @test norm(Cs_m' * sb.M * Cs_m - I) ≤ 128 * e
        d_s_multi = CoadjointOrbitDistribution(sb, Cs_m, Λ_multi)
        invs_m = coadjoint_invariants(d_s_multi)
        @test all(v -> typeof(v) === T, values(invs_m))
        @test invs_m.energy == invs_m.energy_kinetic + invs_m.energy_potential
        @test isapprox(invs_m.mass, sum(Λ_multi); rtol = 256 * e)
        @test isapprox(
            invs_m.purity_casimir, sum(Λ_multi .^ 2) / (T(4) * T(π) * hbar); rtol = 256 * e)
        @test isapprox(
            invs_m.momentum, (Λ_multi[2] - Λ_multi[3]) * hbar * k1; rtol = T(1e-3))
        @test isapprox(
            invs_m.energy_kinetic,
            T(0.5) * (Λ_multi[2] + Λ_multi[3]) * (hbar * k1)^2;
            rtol = T(1e-3)
        )

        # Zero-weight state
        for b in (fb, sb)
            dz = CoadjointOrbitDistribution(b, (x, v) -> zero(T))
            invz = coadjoint_invariants(dz)
            @test all(v -> typeof(v) === T && iszero(v), values(invz))
        end
    end

    # Scaled purity_casimir avoids premature Λ^2 overflow and Inf - Inf = NaN
    if T === Float32
        fb_sc = CoadjointFourierBasis((0.0f0, Float32(4π)), 16; hbar = 1.0f16)
        d_lam_f = CoadjointOrbitDistribution(
            fb_sc, ones(ComplexF32, 16, 1) ./ 4.0f0, Float32[1.0f20])
        pur_f = coadjoint_invariants(d_lam_f).purity_casimir
        @test isfinite(pur_f) &&
              isapprox(pur_f, Float32(1.0e40 / (4 * π * 1.0e16)); rtol = 128 * e)

        sb_sc = CoadjointSplineBasis((0.0f0, Float32(4π)), 16, 3; hbar = 1.0f20)
        c_unif = fill(ComplexF32(1 / sqrt(Float32(4π))), 16, 1)
        d_lam_s = CoadjointOrbitDistribution(sb_sc, c_unif, Float32[1.0f20])
        pur_s = coadjoint_invariants(d_lam_s).purity_casimir
        @test isfinite(pur_s) &&
              isapprox(pur_s, Float32(1.0e40 / (4 * π * 1.0e20)); rtol = 256 * e)

        # Even when true purity genuinely overflows Float32, it returns +Inf32, never NaN32
        fb_ovf = CoadjointFourierBasis((0.0f0, Float32(4π)), 16; hbar = 0.37f0)
        d_ovf = CoadjointOrbitDistribution(fb_ovf, (x, v) -> 1.0f35 * exp(-v^2))
        pur_ovf = coadjoint_invariants(d_ovf).purity_casimir
        @test !isnan(pur_ovf) && pur_ovf > 0.0f0
    end
end

@testset "Fields of coadjoint_invariants, $T" for T in (Float64, Float32)
    N, L, hbar = 32, T(4π), T(0.5)
    f0(x, v) = (1 + T(0.3) * cos(x / 2)) * exp(-(v - T(0.5))^2 / 2) / sqrt(T(2π))
    # the start of the second domain is no multiple of hx, so a lattice from 0 misses its nodes
    for a in (zero(T), T(0.3)),
        b in (CoadjointFourierBasis((a, a + L), N; hbar),
            CoadjointSplineBasis((a, a + L), N, 3; hbar))

        d = CoadjointOrbitDistribution(b, f0; rmax = 12)
        i = coadjoint_invariants(d)
        @test keys(i) === (:mass, :momentum, :energy, :evolved_energy, :l2, :minimum,
            :energy_kinetic, :energy_potential, :purity_casimir)
        @test all(x -> x isa T, values(i))
        @test i.evolved_energy == i.energy

        # the norm and the least value of the Wigner function on the lattice of the basis
        W = wigner_distribution(d, T[a + (j - 1) * b.hx for j in 1:N], b.v)
        @test i.l2 ≈ sqrt(2 * i.purity_casimir) rtol = 8 * eps(T)
        @test i.l2 ≈ sqrt(b.hx * b.hv) * norm(W) rtol = 2e-2
        @test minimum(W) < -1e-3
        @test i.minimum ≈ minimum(W) atol = 64 * eps(T) * maximum(abs, W)
    end

    # l2 scales without squaring Λ, so representable norms stay finite near floatmax and
    # positive below sqrt(floatmin), and vanish on zero states.
    N_s = 16
    hbar_1 = one(T)
    Λ_hi = T === Float32 ? T(6.0f19) : T(6.0e154)
    Λ_lo = T === Float32 ? T(1.0f-30) : T(1.0e-200)
    for b in (CoadjointFourierBasis((zero(T), one(T)), N_s; hbar = hbar_1),
        CoadjointSplineBasis((zero(T), one(T)), N_s, 3; hbar = hbar_1))
        U1 = fill(Complex{T}(one(T)), N_s, 1)
        g1 = b isa CoadjointFourierBasis ? real(dot(U1, U1)) : real(dot(U1, b.M * U1))
        U1 ./= sqrt(g1)

        i_zero = coadjoint_invariants(CoadjointOrbitDistribution(b, U1, T[zero(T)]))
        @test i_zero.l2 === zero(T)
        @test i_zero.purity_casimir === zero(T)

        i_hi = coadjoint_invariants(CoadjointOrbitDistribution(b, U1, T[Λ_hi]))
        @test isfinite(i_hi.l2)
        @test i_hi.l2 ≈ Λ_hi / sqrt(T(2) * T(π) * hbar_1) rtol = 16 * eps(T)

        i_lo = coadjoint_invariants(CoadjointOrbitDistribution(b, U1, T[Λ_lo]))
        @test i_lo.l2 > zero(T)
        @test i_lo.l2 ≈ Λ_lo / sqrt(T(2) * T(π) * hbar_1) rtol = 16 * eps(T)

        # Multi-rank non-orthogonal orbitals: scaled l2 matches sqrt(2 * purity_casimir).
        U2 = Matrix{Complex{T}}(undef, N_s, 2)
        for j in 1:N_s
            U2[j, 1] = Complex{T}(one(T))
            U2[j, 2] = Complex{T}(cos(T(2π) * (j - 1) / N_s), sin(T(2π) * (j - 1) / N_s)) +
                       T(0.5) * one(Complex{T})
        end
        d2 = CoadjointOrbitDistribution(b, U2, T[1.3, 0.7])
        i2 = coadjoint_invariants(d2)
        @test i2.l2 ≈ sqrt(2 * i2.purity_casimir) rtol = 16 * eps(T)
        i2_lo = coadjoint_invariants(CoadjointOrbitDistribution(b, U2, Λ_lo .* T[1.3, 0.7]))
        @test i2_lo.l2 ≈ Λ_lo * i2.l2 rtol = 16 * eps(T)

        # Dead zero-column orbital with huge weight must not underflow a live mode's l2.
        Λ_dead = T === Float32 ? T(1.0f30) : T(1.0e250)
        Λ_live = T === Float32 ? T(1.0f-18) : T(1.0e-150)
        U_dead = hcat(zeros(Complex{T}, N_s), U1)
        i_dead = coadjoint_invariants(CoadjointOrbitDistribution(b, U_dead, T[Λ_dead, Λ_live]))
        i_live = coadjoint_invariants(CoadjointOrbitDistribution(b, U1, T[Λ_live]))
        @test i_dead.l2 > zero(T)
        @test i_dead.l2 ≈ i_live.l2 rtol = 16 * eps(T)

        # Live modes whose weight ratio underflows still preserve the dominant scaled term.
        s_tiny = T === Float32 ? T(1.0f-18) : T(1.0e-130)
        s_big = T === Float32 ? T(1.0f10) : T(1.0e80)
        U_mix = hcat(s_tiny .* U1, s_big .* U1)
        i_mix = coadjoint_invariants(CoadjointOrbitDistribution(b, U_mix, T[Λ_dead, Λ_live]))
        expected_mix = (Λ_dead * s_tiny^2 + Λ_live * s_big^2) / sqrt(T(2) * T(π) * hbar_1)
        @test isfinite(i_mix.l2)
        @test i_mix.l2 ≈ expected_mix rtol = 16 * eps(T)
    end
end

@testset "Wigner and Husimi readouts, $T" for T in (Float64, Float32)
    e = eps(T)
    N = 32
    L = T(4π)
    V_eff = T(5.0)
    hbar = coadjoint_hbar(L, V_eff, 16)

    @testset "Wigner moments, Nyquist split, off-grid x, and shifted domain" begin
        for dom in ((zero(T), L), (-L / T(2), L / T(2)))
            a = dom[1]
            fb = CoadjointFourierBasis(dom, N; hbar)
            sb = CoadjointSplineBasis(dom, N, 3; hbar)

            # Spatially localised orbital centred at a + L/4 (breaks L/2 shift symmetry on the shifted domain)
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

            # Spatial density marginal matches exact ρ(x_j) (and peaks at x_peak on the shifted domain)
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

            # Peak at x_peak (catches a shifted-domain error on spline)
            ρ_W_s = sb.hv .* vec(sum(Ws; dims = 2))
            @test argmax(ρ_W_s) == argmax(ρ_f)

            # Off-grid spline Wigner matches evaluate(ds, [x], [v]), exact B-spline density marginal,
            # Fourier off-grid Wigner, and off-grid velocity moment (catches wrong shift step h2 -> hx)
            Ws_off = wigner_distribution(ds, x_off, sb.v)
            @test eltype(Ws_off) === T && size(Ws_off) == (2, N)
            @test isapprox(ds(x_off[1], sb.v[3]), Ws_off[1, 3]; rtol = 32 * e, atol = 32 *
                                                                                      e)
            @test norm(Ws_off - Wf_off) ≤ T(1e-2) * norm(Wf_off)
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

            # Off-grid spline Wigner on a nonzero-momentum plane wave recovers local momentum density
            k_pw = sb.k[3]
            λ_pw = T(1.5)
            Cs_pw = _project_spline_orbital(sb, x -> cis(k_pw * (x - a)) / sqrt(L))
            ds_pw = CoadjointOrbitDistribution(sb, Cs_pw, T[λ_pw])
            Uf_pw = reshape(Complex{T}[cis(k_pw * (xj - a)) / sqrt(T(N)) for xj in fb.x], N, 1)
            df_pw = CoadjointOrbitDistribution(fb, Uf_pw, T[λ_pw])
            Ws_pw_off = wigner_distribution(ds_pw, x_off, sb.v)
            Wf_pw_off = wigner_distribution(df_pw, x_off, fb.v)
            @test norm(Ws_pw_off - Wf_pw_off) ≤ T(1e-2) * norm(Wf_pw_off)
            J_exact = (λ_pw / L) * hbar * k_pw
            for i in eachindex(x_off)
                J_off = sb.hv * sum(sb.v[jv] * Ws_pw_off[i, jv] for jv in 1:N)
                @test isapprox(J_off, J_exact; rtol = T(1e-2))
            end
        end

        # Shifted Float32 domain (2000f0, 2001f0) must not falsely snap off-grid x_eval to 2N grid
        if T === Float32
            a_sh = 2000.0f0
            L_sh = 1.0f0
            N_sh = 64
            k8 = Float32(8 * 2π / L_sh)
            fb_sh = CoadjointFourierBasis((a_sh, a_sh + L_sh), N_sh; hbar = 0.25f0)
            fb_0 = CoadjointFourierBasis((0.0f0, L_sh), N_sh; hbar = 0.25f0)
            df_sh = CoadjointOrbitDistribution(
                fb_sh, (x, v) -> (1.0f0 + 0.8f0 * cos(k8 * (x - a_sh))) * exp(-v^2))
            df_0 = CoadjointOrbitDistribution(
                fb_0, (x, v) -> (1.0f0 + 0.8f0 * cos(k8 * x)) * exp(-v^2))
            x_qtr = Float32[a_sh + 0.25f0 * fb_sh.hx]
            ρ_sh_off = fb_sh.hv * sum(wigner_distribution(df_sh, x_qtr, fb_sh.v))
            ρ_sh_a = fb_sh.hv * sum(wigner_distribution(df_sh, Float32[a_sh], fb_sh.v))
            ρ_0_off = fb_0.hv *
                      sum(wigner_distribution(df_0, Float32[0.25f0 * fb_0.hx], fb_0.v))
            @test isapprox(ρ_sh_off, ρ_0_off; rtol = 1.0f-3)
            @test abs(ρ_sh_off - ρ_sh_a) > 0.02f0
        end

        # Overflow-safe periodic wrapping for huge domain offset and x_eval = floatmax(T)
        let a_huge = -floatmax(T) / T(64)
            # On CoadjointSplineBasis((-floatmax/64, 0)), all operators are finite while x_eval - a overflows T
            sb_huge = CoadjointSplineBasis((a_huge, zero(T)), 16, 3; hbar = one(T))
            c_unif_h = fill(Complex{T}(one(T) / sqrt(sb_huge.L)), 16, 1)
            ds_huge = CoadjointOrbitDistribution(sb_huge, c_unif_h, T[one(T)])
            W_huge = wigner_distribution(ds_huge, T[floatmax(T)], T[zero(T)])
            H_huge = husimi_distribution(ds_huge, T[floatmax(T)], T[zero(T)])
            W_zero = wigner_distribution(ds_huge, T[zero(T)], T[zero(T)])
            H_zero = husimi_distribution(ds_huge, T[zero(T)], T[zero(T)])
            @test all(isfinite, W_huge) &&
                  isapprox(W_huge[1, 1], W_zero[1, 1]; rtol = 64 * e)
            @test all(isfinite, H_huge) &&
                  isapprox(H_huge[1, 1], H_zero[1, 1]; rtol = 64 * e)

            # Fourier and Spline at x_eval = floatmax(T) on a standard domain (wrapping avoids xi ± shift overflow)
            fb_wrap = CoadjointFourierBasis((zero(T), T(4π)), 16; hbar = one(T))
            df_wrap = CoadjointOrbitDistribution(fb_wrap, (x, v) -> exp(-(v^2)))
            W_f_max = wigner_distribution(df_wrap, T[floatmax(T)], T[zero(T)])
            W_f_mod = wigner_distribution(df_wrap, T[mod(floatmax(T), T(4π))], T[zero(T)])
            H_f_max = husimi_distribution(df_wrap, T[floatmax(T)], T[zero(T)])
            @test all(isfinite, W_f_max) &&
                  isapprox(W_f_max[1, 1], W_f_mod[1, 1]; rtol = 128 * e)
            @test isapprox(W_f_max[1, 1], one(T); rtol = T(1e-3))
            @test all(isfinite, H_f_max) && H_f_max[1, 1] > zero(T)

            sb_wrap = CoadjointSplineBasis((zero(T), T(4π)), 16, 3; hbar = one(T))
            ds_wrap = CoadjointOrbitDistribution(sb_wrap, (x, v) -> exp(-(v^2)))
            W_s_max = wigner_distribution(ds_wrap, T[floatmax(T)], T[zero(T)])
            @test all(isfinite, W_s_max) && isapprox(W_s_max[1, 1], one(T); rtol = T(1e-3))
        end

        # Active Nyquist mode on Fourier (split 0.5 factor and 2.0 scale factor)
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

        # A point hx / 16 off the half-grid of a domain far from 0 is not snapped to a node:
        # alone it gives the off-grid value, and the Nyquist density there differs from x = a.
        let fb_far = CoadjointFourierBasis((T(2000), T(2001)), 64; hbar = T(1 / 64))
            U_far = reshape(Complex{T}[T((-1)^(j - 1)) / sqrt(T(64)) for j in 1:64], 64, 1)
            d_far = CoadjointOrbitDistribution(fb_far, U_far, T[one(T)])
            x_off = T(2000) + fb_far.hx / T(16)
            W_alone = wigner_distribution(d_far, T[x_off], T[zero(T)])
            W_offgrid = wigner_distribution(
                d_far, T[x_off, T(2000) + T(0.3) * fb_far.hx], T[zero(T)])
            W_a = wigner_distribution(d_far, T[T(2000)], T[zero(T)])
            @test isapprox(W_alone[1, 1], W_offgrid[1, 1]; rtol = 8 * e)
            @test !isapprox(W_alone[1, 1], W_a[1, 1]; rtol = T(1e-2))
        end
    end

    @testset "Husimi positivity, off-lattice v_eval mass, and zero-point kinetic shift" begin
        # Two-peak cat state with support near the periodic boundary x = a == b (crucial for the off-lattice mass)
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

                # Off-lattice integrated mass (catches raw x_l with O(1%) boundary phase error!)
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

        # Shifted-domain Husimi spatial marginal peak check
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

        # Wide sigma = 0.5 * L: periodic Gaussian images are O(1) (catches mmax = 0)
        # Independent reference via Poisson-summation theta dual series:
        #   ∑_{m∈Z} exp(-((d + mL)/σ)²/2) = (√(2π) σ / L) ∑_{n∈Z} exp(-2π² n² (σ/L)²) cos(2π n d / L)
        let σ_wide = T(0.5) * L,
            fb_w = CoadjointFourierBasis((zero(T), L), 16; hbar = T(0.5)),
            sb_w = CoadjointSplineBasis((zero(T), L), 16, 3; hbar = T(0.5))

            dual_gauss(d) = begin
                s = one(T)
                for n in 1:6
                    s += T(2) * exp(-T(2) * T(π)^2 * T(n^2) * (σ_wide / L)^2) *
                         cos(T(2) * T(π) * T(n) * d / L)
                end
                s
            end

            # Fourier delta at x = 0: check value at x = 0 and antipode x = L/2 against dual sum
            U_del = zeros(Complex{T}, 16, 1)
            U_del[1, 1] = one(Complex{T})
            df_del = CoadjointOrbitDistribution(fb_w, U_del, T[one(T)])
            g_dual_0 = T[dual_gauss(xj) for xj in fb_w.x]
            H_dual_0 = inv(T(2) * T(π) * fb_w.hbar) * (g_dual_0[1]^2 / sum(abs2, g_dual_0))
            g_dual_anti = T[dual_gauss(xj - L / T(2)) for xj in fb_w.x]
            H_dual_anti = inv(T(2) * T(π) * fb_w.hbar) *
                          (g_dual_anti[1]^2 / sum(abs2, g_dual_anti))
            H_f_w = husimi_distribution(
                df_del, T[zero(T), L / T(2), L / T(2) - T(1e-3), L / T(2) + T(1e-3)],
                T[zero(T)]; sigma = σ_wide)
            # The image sum stops below eps(T), so both sides agree to rounding (≤ 4.1 ulp
            # measured). mmax = 0 gives a 22% error, a cutoff at 6σ an error of exp(-24.5) ≈ 2.3e-11
            dual_tol = 64 * e
            @test isapprox(H_f_w[1, 1], H_dual_0; rtol = dual_tol)
            @test isapprox(H_f_w[2, 1], H_dual_anti; rtol = dual_tol)
            # Periodic antipodal symmetry around x = L/2
            @test isapprox(H_f_w[3, 1], H_f_w[4, 1]; rtol = 128 * e)

            # Spline localised orbital at x = 0 with wide sigma = 0.5 * L
            ψ_s0(x) = exp(-(mod(x + L / T(2), L) - L / T(2))^2 / T(2))
            ds_w = CoadjointOrbitDistribution(sb_w, _project_spline_orbital(sb_w, ψ_s0), T[one(T)])
            Ψ_q_w = sb_w.B0T * ds_w.U
            g_s_dual = T[dual_gauss(xq) for xq in sb_w.xq]
            nrm_s_dual = sqrt(sum(sb_w.wq[q] * g_s_dual[q]^2 for q in eachindex(sb_w.xq)))
            ov_s_dual = sum(sb_w.wq[q] * (g_s_dual[q] / nrm_s_dual) * Ψ_q_w[q, 1]
            for q in eachindex(sb_w.xq))
            H_s_dual_0 = inv(T(2) * T(π) * sb_w.hbar) * abs2(ov_s_dual)
            H_s_w = husimi_distribution(
                ds_w, T[zero(T), L / T(2) - T(1e-3), L / T(2) + T(1e-3)],
                T[zero(T)]; sigma = σ_wide)
            @test isapprox(H_s_w[1, 1], H_s_dual_0; rtol = dual_tol)
            @test isapprox(H_s_w[2, 1], H_s_w[3, 1]; rtol = 256 * e)

            # Integrated mass at wide sigma = 0.5 * L on both Fourier and Spline
            x_w = T[T(j - 1) * fb_w.hx for j in 1:16]
            H_f_mass = fb_w.hx * fb_w.hv *
                       sum(husimi_distribution(df_del, x_w, fb_w.v; sigma = σ_wide))
            H_s_mass = sb_w.hx * sb_w.hv *
                       sum(husimi_distribution(ds_w, x_w, sb_w.v; sigma = σ_wide))
            @test isapprox(H_f_mass, one(T); rtol = T(1e-3))
            @test isapprox(H_s_mass, one(T); rtol = T(1e-3))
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

            # Non-1-based indexing refused by Base.require_one_based_indexing
            x_zb = _ZeroBasedVector(T[zero(T)])
            v_zb = _ZeroBasedVector(T[zero(T)])
            for fn in (wigner_distribution, husimi_distribution)
                @test_throws r"^ArgumentError: offset arrays are not supported" fn(d, x_zb, b.v)
                @test_throws r"^ArgumentError: offset arrays are not supported" fn(
                    d, T[zero(T)], v_zb)
            end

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

            # A rebound U or a resized Λ that no longer fits the basis
            U0, Λ0 = d.U, d.Λ
            r = size(U0, 2)
            for fn in (wigner_distribution, husimi_distribution)
                for rows in (N - 1, N + 1), x in (T[zero(T)], T[])

                    d.U = zeros(Complex{T}, rows, r)
                    @test_throws Regex("^DimensionMismatch: $fn: d\\.U has $rows rows, expected $N\$") fn(
                        d, x, b.v)
                end
                d.U = U0
                for len in (r - 1, r + 1), x in (T[zero(T)], T[])

                    d.Λ = ones(T, len)
                    @test_throws Regex("^DimensionMismatch: $fn: d\\.Λ has length $len, expected $r\$") fn(
                        d, x, b.v)
                end
                d.Λ = Λ0
            end
            for rows in (N - 1, N + 1)
                d.U = zeros(Complex{T}, rows, r)
                @test_throws Regex("^DimensionMismatch: coadjoint_invariants: d\\.U has $rows rows, expected $N\$") coadjoint_invariants(d)
            end
            d.U = U0
            for len in (r - 1, r + 1)
                d.Λ = ones(T, len)
                @test_throws Regex("^DimensionMismatch: coadjoint_invariants: d\\.Λ has length $len, expected $r\$") coadjoint_invariants(d)
            end
            d.Λ = Λ0
            # A rebound pair of matching shape reads out as a fresh distribution of it.
            U1 = U0[:, 1:1]
            Λ1 = T[T(0.7)]
            d.U, d.Λ = U1, Λ1
            d1 = CoadjointOrbitDistribution(b, U1, Λ1)
            x1 = T[T(0.3) * L, T(0.71) * L]
            @test wigner_distribution(d, x1, b.v) ≈ wigner_distribution(d1, x1, b.v)
            @test husimi_distribution(d, x1, b.v) ≈ husimi_distribution(d1, x1, b.v)
            @test all(map(≈, values(coadjoint_invariants(d)), values(coadjoint_invariants(d1))))
            d.U, d.Λ = U0, Λ0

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

@testset "losses, $T" for T in (Float64, Float32)
    L = T(4π)
    name = "CoadjointOrbitDistribution"
    maxwellian(v) = exp(-v^2 / 2) / sqrt(T(2π))
    f(x, v) = (1 + T(0.4) * cos(x / 2)) * maxwellian(v - T(0.3))
    signed(x, v) = maxwellian(v) * (1 + T(0.2) * cos(x / 2) - v^2 / 4)
    fourier(ħ) = CoadjointFourierBasis((zero(T), L), 32; hbar = T(ħ))
    b = fourier(0.75)
    build(b, f; kw...) = with_warnings(() -> CoadjointOrbitDistribution(b, f; kw...))

    @testset "against sums over the lattice" begin
        spline = CoadjointSplineBasis((zero(T), L), 32, 3; hbar = T(0.25))
        weights = Dict(zip(spline.xq, spline.wq))
        for (b, f, rmax, warns) in ((b, f, 32, 0), (b, f, 8, 1), (b, signed, 32, 1),
            (fourier(0.25), f, 32, 1), (spline, f, 32, 1), (spline, signed, 6, 1))
            x, weight = b === spline ? (b.xq, x -> weights[x]) : (b.x, x -> b.hx)
            reference = reference_losses(f, (x,), (b.v,); weight)
            raw, _ = build(b, f; rmax, rescale_mass = false)
            state, messages = build(b, f; rmax)
            # On splines the projection drops a part of f that the trace of all modes excludes too
            all_modes = build(b, f; rtol = 0)[1]
            rank = 1 - sum(Float64, raw.Λ) / sum(Float64, all_modes.Λ)
            @test holds_losses(state, rank, reference.clipped, reference.outside)
            b === spline ||
                @test isapprox(sum(all_modes.Λ), reference.mass * b.hv; rtol = 512 * eps(T))
            @test raw.losses === state.losses
            @test length(messages) == warns
            @test all(startswith("$name: "), messages)
            warns == 0 || @test all(values(state.losses)) do loss
                occursin(string(round(loss; sigdigits = 2)), only(messages))
            end
        end
        # Controls: each case has the loss that it is built for
        @test build(b, f; rmax = 8)[1].losses.rank > 0.1
        @test build(b, signed)[1].losses.clipped > 0.02
        @test build(fourier(0.25), f)[1].losses.outside > 0.04
        @test build(b, f; rtol = 0)[1].losses.rank === zero(T)
    end

    @testset "given factors" begin
        d = CoadjointOrbitDistribution(b, f; rmax = 8)
        copied, messages = with_warnings(
            () -> CoadjointOrbitDistribution(b, d.U, d.Λ))
        @test copied.losses === map(T, NO_LOSSES) && isempty(messages)
        @test CoadjointOrbitDistribution(b, d.U, d.Λ; losses = d.losses).losses ===
              d.losses
        reordered = (; clipped = d.losses.clipped, outside = d.losses.outside,
            rank = d.losses.rank)
        @test CoadjointOrbitDistribution(b, d.U, d.Λ; losses = reordered).losses ===
              d.losses
        nan_out = (; rank = zero(T), clipped = zero(T), outside = T(NaN))
        @test isnan(CoadjointOrbitDistribution(b, d.U, d.Λ; losses = nan_out).losses.outside)
        for bad in ((; rank = 0.0, clipped = 0.0),
            (; rank = 0.0, clipped = 0.0, outside = 0.0, extra = 0.0))
            @test_throws r"^ArgumentError: CoadjointOrbitDistribution: losses must have keys" CoadjointOrbitDistribution(
                b, d.U, d.Λ; losses = bad)
        end
        for bad in ((; rank = false, clipped = 0.0, outside = 0.0),
            (; rank = "0", clipped = 0.0, outside = 0.0))
            @test_throws r"^ArgumentError: CoadjointOrbitDistribution: losses\.rank must be a real number" CoadjointOrbitDistribution(
                b, d.U, d.Λ; losses = bad)
        end
        for bad in ((; rank = -0.1, clipped = 0.0, outside = 0.0),
            (; rank = 0.0, clipped = 1.1, outside = 0.0),
            (; rank = 0.0, clipped = 0.0, outside = Inf),
            (; rank = 0.0, clipped = 0.0, outside = -Inf))
            @test_throws r"^ArgumentError: CoadjointOrbitDistribution: losses\.\w+ must lie in \[0, 1\] or be NaN" CoadjointOrbitDistribution(
                b, d.U, d.Λ; losses = bad)
        end
        @test isconst(typeof(d), :losses) && isconcretetype(fieldtype(typeof(d), :losses))
        @test_throws r"const field .losses" d.losses = copied.losses
    end

    @testset "zero, non-finite and extreme profiles" begin
        edge = maximum(abs, b.v) + b.hv / 2
        zero_state, messages = build(b, (x, v) -> zero(T))
        @test zero_state.losses === map(T, NO_LOSSES) && isempty(messages)
        # A state with no mass on the lattice reports what it does not hold
        for (g, loss) in (((x, v) -> -maxwellian(v), :clipped),
            ((x, v) -> abs(v) > edge ? one(T) : zero(T), :outside))
            state, messages = build(b, g)
            @test state.Λ == [zero(T)] && length(messages) == 1
            @test state.losses === merge(map(T, NO_LOSSES), NamedTuple{(loss,)}((one(T),)))
        end
        plain = CoadjointOrbitDistribution(b, f)
        for bad in (T(NaN), T(Inf))
            state, messages = build(b, (x, v) -> abs(v) > edge ? bad : f(x, v))
            @test isnan(state.losses.outside) && length(messages) == 1
            @test state.losses.rank === plain.losses.rank
            @test state.losses.clipped === zero(T)
            @test state.U == plain.U && state.Λ == plain.Λ
            @test_throws r"^ArgumentError: CoadjointOrbitDistribution: f0 returned non-finite" CoadjointOrbitDistribution(
                b, (x, v) -> bad)
        end
        @test_throws r"^DomainError.*beyond the table"s CoadjointOrbitDistribution(
            b, (x, v) -> abs(v) > edge ? throw(DomainError(v, "beyond the table")) :
                         f(x, v))
        reference = CoadjointOrbitDistribution(b, signed; rmax = 8).losses
        for scale in (3e8, 3e-8)
            scaled = CoadjointOrbitDistribution(b, (x, v) -> T(scale) * signed(x, v); rmax = 8)
            @test holds_losses(scaled, values(reference)...)
        end
        # The mass is finite, and the plain sums of f0 or of its product with the weights are not
        huge = floatmax(T) / 1000
        flat = CoadjointOrbitDistribution(b, (x, v) -> one(T)).losses
        @test isapprox(flat.outside, 2 / 3; rtol = 512 * eps(T))
        spline = CoadjointSplineBasis((zero(T), T(400)), 32, 3; hbar = T(1e-4))
        for (b, g, losses, warns) in ((b, (x, v) -> huge, flat, 1),
            (spline, (x, v) -> floatmax(T) / 2, flat, 1),
            (b, (x, v) -> huge * signed(x, v), build(b, signed)[1].losses, 1),
            (b, (x, v) -> huge * f(x, v), plain.losses, 0))
            state, messages = build(b, g)
            @test isfinite(sum(state.Λ)) && length(messages) == warns
            @test holds_losses(state, values(losses)...)
        end
        # Beyond the lattice too, a sum overflows where its values do not
        rim, _ = build(b, (x, v) -> abs(v) > edge ? floatmax(T) : f(x, v))
        @test rim.losses.outside === one(T)
    end

    @testset "sums with a value that is not finite" begin
        lost(values) = VlasovMethods._lattice_losses(
            T, (i, v) -> T(values[i]), eachindex(values), (), ())
        for bad in (Inf, -Inf, NaN)
            @test isnan(lost((1, bad)).clipped)
        end
        @test isnan(lost((1, Inf)).outside) && isnan(lost((1, NaN)).outside)
        @test lost((1, -Inf)).outside === zero(T)
        # As many values of floatmax as the scale of the sums has to allow for
        @test lost(fill(floatmax(T), 1000)).clipped === zero(T)
        @test lost([fill(floatmax(T), 500); fill(-floatmax(T), 500)]).clipped ≈ T(0.5)
        v = T[-1, 0, 1]
        flat = VlasovMethods._lattice_losses(
            T, (i, v) -> floatmax(T), 1:5, (v, v), (T(3), T(3)))
        @test flat.outside ≈ T(8 / 9)
    end

    @testset "thresholds" begin
        # One loss at a time, on both sides of its bound
        report(kept, clipped, outside) = with_warnings() do
            VlasovMethods._report_losses(
                T, "caller",
                kept,
                one(T),
                (; clipped = T(clipped), outside = T(outside),
                    no_clipped = false, no_outside = false))
        end
        @test isempty(report(T(0.9951), 4.9e-3, 9.9e-4)[2])
        @test isempty(report(one(T), 5e-3, 1e-3)[2])
        for losses in ((T(0.9949), 0, 0), (one(T), 5.1e-3, 0), (one(T), 0, 1.1e-3))
            @test length(report(losses...)[2]) == 1
        end
        @test report(1 + eps(T), 0, 0)[1] === map(T, NO_LOSSES)
    end
end
