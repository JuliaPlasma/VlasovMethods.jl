using LinearAlgebra
using OffsetArrays
using Test
using VlasovMethods

const TUCKER_2D_EXPORTS = (
    :CoadjointTuckerDistribution2D,
    :CoadjointTuckerSplitting,
    :reconstruct_orbitals
)

function _tucker_oblique_f0(::Type{T}, Lx::T, Ly::T;
        alpha::T = T(0.25)) where {T <: AbstractFloat}
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    inv_2pi = inv(T(2) * T(π))
    return (x, y, vx, vy) -> begin
        xT = T(x)
        yT = T(y)
        vxT = T(vx)
        vyT = T(vy)
        (one(T) + alpha * cos(kx0 * xT + ky0 * yT)) *
        exp(-T(0.5) * (vxT * vxT + vyT * vyT)) * inv_2pi
    end
end

function _tucker_twostream_f0(::Type{T}, Lx::T, Ly::T) where {T <: AbstractFloat}
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    s_vx = T(0.6)
    s_vy = T(0.8)
    v_beam = T(1.4)
    c_x = inv(sqrt(T(2) * T(π)) * s_vx)
    c_y = inv(sqrt(T(2) * T(π)) * s_vy)
    return (x, y, vx, vy) -> begin
        xT = T(x)
        yT = T(y)
        vxT = T(vx)
        vyT = T(vy)
        gxy = one(T) + T(0.15) * cos(kx0 * xT) + T(0.12) * sin(ky0 * yT) +
              T(0.18) * cos(kx0 * xT + ky0 * yT) + T(0.10) * cos(T(2) * kx0 * xT - ky0 * yT)
        fvx = T(0.5) * c_x *
              (exp(-T(0.5) * ((vxT - v_beam) / s_vx)^2) +
               exp(-T(0.5) * ((vxT + v_beam) / s_vx)^2))
        fvy = c_y * exp(-T(0.5) * (vyT / s_vy)^2)
        gxy * fvx * fvy
    end
end

function _pad_orthonormal_columns(
        U_sub::Matrix{Complex{T}}, m_target::Int) where {T <: AbstractFloat}
    N, r = size(U_sub)
    @assert r <= m_target <= N
    if r == m_target
        return copy(U_sub)
    end
    F = qr(U_sub)
    Q_full = F.Q * Matrix{Complex{T}}(I, N, m_target)
    # Keep the exact input columns in 1:r and orthogonal complement in (r+1):m_target
    out = Matrix{Complex{T}}(undef, N, m_target)
    out[:, 1:r] .= U_sub
    col = r
    for k in 1:m_target
        col == m_target && break
        v = copy(Q_full[:, k])
        for p in 1:col
            v .-= dot(@view(out[:, p]), v) .* @view(out[:, p])
        end
        nv = norm(v)
        if nv > T(1e-3)
            col += 1
            out[:, col] .= v ./ nv
        end
    end
    @assert col == m_target
    return out
end

function _copy_tucker(d::CoadjointTuckerDistribution2D{T}) where {T}
    return CoadjointTuckerDistribution2D(d.basis, d.Phi, d.Xi, d.C, d.Λ; q = d.q)
end

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in TUCKER_2D_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
end

@testset "CoadjointTuckerDistribution2D HOSVD, reconstruction, invariants parity, and aliasing, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    Nx, Ny = 8, 6
    hbar = T(0.85)
    q = -T(1.5)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    f0 = _tucker_oblique_f0(T, Lx, Ly; alpha = T(0.3))
    d_exact = CoadjointOrbitDistribution2D(basis, f0; q, rmax = 12, rtol = T(1e-8))
    R = size(d_exact, 3)

    # Full-rank HOSVD projection (mx = Nx, my = Ny)
    tk_full = CoadjointTuckerDistribution2D(d_exact, Nx, Ny)
    @test tk_full isa CoadjointTuckerDistribution2D{T}
    @test isconcretetype(typeof(tk_full))
    @test all(f -> isconcretetype(fieldtype(typeof(tk_full), f)), fieldnames(typeof(tk_full)))
    @test eltype(tk_full) === T
    @test size(tk_full) == (Nx, Ny, R)
    @test size(tk_full, 1) == Nx
    @test size(tk_full, 2) == Ny
    @test size(tk_full, 3) == R
    @test size(tk_full, 4) == 1
    @test_throws BoundsError((Nx, Ny, R), 0) size(tk_full, 0)
    @test tk_full.q === q
    @test size(tk_full.Phi) == (Nx, Nx)
    @test size(tk_full.Xi) == (Ny, Ny)
    @test size(tk_full.C) == (Nx, Ny, R)
    @test length(tk_full.Λ) == R

    U_rec = @inferred reconstruct_orbitals(tk_full)
    @test U_rec isa Array{Complex{T}, 3}
    @test size(U_rec) == size(d_exact.U)
    tol_rec = T === Float64 ? 1e-13 : 1e-5
    @test norm(U_rec - d_exact.U) / norm(d_exact.U) < tol_rec

    # Invariants parity across all shared fields at full rank
    inv_ex = coadjoint_invariants(d_exact)
    inv_tk = @inferred coadjoint_invariants(tk_full)
    expected_keys = (
        :mass, :energy_kinetic, :energy_potential, :energy,
        :momentum_x, :momentum_y, :purity_casimir, :cubic_casimir,
        :gauss_error, :orth_Phi, :orth_Xi, :orth_C, :max_orthonormality_error
    )
    @test keys(inv_tk) == expected_keys
    for k in expected_keys
        @test getfield(inv_tk, k) isa T
    end
    @test inv_tk.energy === inv_tk.energy_kinetic + inv_tk.energy_potential

    tol_inv = T === Float64 ? 1e-12 : 1e-4
    tol_abs = T === Float64 ? 1e-12 : 1e-5
    for k in (:mass, :energy_kinetic, :energy_potential, :energy,
        :purity_casimir, :cubic_casimir)
        @test isapprox(getfield(inv_tk, k), getfield(inv_ex, k); rtol = tol_inv)
    end
    @test isapprox(inv_tk.momentum_x, inv_ex.momentum_x; atol = tol_abs, rtol = tol_inv)
    @test isapprox(inv_tk.momentum_y, inv_ex.momentum_y; atol = tol_abs, rtol = tol_inv)
    @test inv_tk.gauss_error < tol_abs
    @test inv_tk.orth_Phi < tol_abs
    @test inv_tk.orth_Xi < tol_abs
    @test inv_tk.orth_C < tol_abs
    @test inv_tk.max_orthonormality_error < tol_abs

    # Reduced-rank HOSVD projection: polar re-orthonormalisation keeps orth_C near zero and purity exact
    mx_r, my_r = 4, 4
    tk_red = CoadjointTuckerDistribution2D(d_exact, mx_r, my_r)
    @test tk_red isa CoadjointTuckerDistribution2D{T}
    @test size(tk_red) == (Nx, Ny, R)
    @test size(tk_red.Phi) == (Nx, mx_r)
    @test size(tk_red.Xi) == (Ny, my_r)
    @test size(tk_red.C) == (mx_r, my_r, R)
    inv_red = coadjoint_invariants(tk_red)
    @test inv_red.orth_Phi < tol_abs
    @test inv_red.orth_Xi < tol_abs
    @test inv_red.orth_C < tol_abs
    @test inv_red.max_orthonormality_error < tol_abs
    # Because polar re-orthonormalisation enforces U_rec' * U_rec == I_R, spectral Casimirs match d_exact!
    @test isapprox(inv_red.purity_casimir, inv_ex.purity_casimir; rtol = tol_inv)
    @test isapprox(inv_red.cubic_casimir, inv_ex.cubic_casimir; rtol = tol_inv)
    # And fast invariants match invariants of reconstructed CoadjointOrbitDistribution2D at reduced rank
    d_red_rec = CoadjointOrbitDistribution2D(basis, reconstruct_orbitals(tk_red), tk_red.Λ; q)
    inv_red_rec = coadjoint_invariants(d_red_rec)
    for k in (:mass, :energy_kinetic, :energy_potential, :energy,
        :purity_casimir, :cubic_casimir)
        @test isapprox(getfield(inv_red, k), getfield(inv_red_rec, k); rtol = tol_inv)
    end
    @test isapprox(inv_red.momentum_x, inv_red_rec.momentum_x; atol = tol_abs, rtol = tol_inv)
    @test isapprox(inv_red.momentum_y, inv_red_rec.momentum_y; atol = tol_abs, rtol = tol_inv)

    # Weighted HOSVD prioritises the heavy orbital over a weakly weighted orthogonal orbital
    b_w = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(4π)), 4, 4; hbar = one(T))
    Q4 = Matrix{Complex{T}}(qr(Complex{T}[1 1 1 0; 1 -1 0 1; 1 1 -1 0; 1 -1 0 -1]).Q)
    U_w = zeros(Complex{T}, 4, 4, 2)
    U_w[:, :, 1] .= sqrt(T(0.6)) .* (Q4[:, 1] * transpose(Q4[:, 1])) .+
                    sqrt(T(0.4)) .* (Q4[:, 2] * transpose(Q4[:, 2]))
    U_w[:, :, 2] .= Q4[:, 3] * transpose(Q4[:, 3])
    d_w = CoadjointOrbitDistribution2D(b_w, U_w, T[one(T), T(1e-6)])
    tk_w = CoadjointTuckerDistribution2D(d_w, 2, 2)
    @test tk_w isa CoadjointTuckerDistribution2D{T}
    iw_ex = coadjoint_invariants(d_w)
    iw_tk = coadjoint_invariants(tk_w)
    @test iw_tk.energy_kinetic isa T
    @test abs(iw_tk.energy_kinetic - iw_ex.energy_kinetic) / abs(iw_ex.energy_kinetic) <
          (T === Float64 ? 1e-4 : 1e-3)
    U_w_rec = reconstruct_orbitals(tk_w)
    @test eltype(U_w_rec) === Complex{T}
    @test norm(U_w_rec[:, :, 1] - U_w[:, :, 1]) / norm(U_w[:, :, 1]) < tol_rec

    # Non-orthonormal direct state: fast invariants still match reconstructed orbitals exactly
    Phi_no = copy(tk_red.Phi)
    Phi_no[:, 1] .*= T(1.3)
    Phi_no[:, 2] .+= Complex{T}(T(0.2), T(0.15)) .* Phi_no[:, 1]
    Xi_no = copy(tk_red.Xi)
    Xi_no[:, 1] .*= T(0.8)
    Xi_no[:, 2] .+= Complex{T}(T(-0.1), T(0.25)) .* Xi_no[:, 1]
    tk_no = CoadjointTuckerDistribution2D(basis, Phi_no, Xi_no, tk_red.C, tk_red.Λ; q)
    d_no_rec = CoadjointOrbitDistribution2D(basis, reconstruct_orbitals(tk_no), tk_no.Λ; q)
    inv_no = coadjoint_invariants(tk_no)
    inv_no_rec = coadjoint_invariants(d_no_rec)
    @test inv_no.orth_Phi > T(0.2)
    @test inv_no.orth_Xi > T(0.2)
    for k in (:mass, :energy_kinetic, :energy_potential, :energy,
        :purity_casimir, :cubic_casimir, :max_orthonormality_error)
        @test isapprox(getfield(inv_no, k), getfield(inv_no_rec, k); rtol = tol_inv)
    end
    @test isapprox(inv_no.momentum_x, inv_no_rec.momentum_x; atol = tol_abs, rtol = tol_inv)
    @test isapprox(inv_no.momentum_y, inv_no_rec.momentum_y; atol = tol_abs, rtol = tol_inv)

    # Full-rank HOSVD with R = 1 (Ny * R < Nx edge case) and all-zero Λ edge case
    U_r1 = d_exact.U[:, :, 1:1]
    d_r1 = CoadjointOrbitDistribution2D(basis, U_r1, T[zero(T)]; q)
    tk_r1 = CoadjointTuckerDistribution2D(d_r1, Nx, Ny)
    @test size(tk_r1) == (Nx, Ny, 1)
    @test norm(reconstruct_orbitals(tk_r1) - U_r1) / norm(U_r1) < tol_rec
    inv_r1 = coadjoint_invariants(tk_r1)
    @test inv_r1.mass === zero(T)
    @test inv_r1.purity_casimir === zero(T)
    @test inv_r1.cubic_casimir === zero(T)
    @test inv_r1.orth_Phi < tol_abs
    @test inv_r1.orth_Xi < tol_abs
    @test inv_r1.orth_C < tol_abs

    # No aliasing on direct constructor or HOSVD constructor
    Phi_in = copy(tk_red.Phi)
    Xi_in = copy(tk_red.Xi)
    C_in = copy(tk_red.C)
    Λ_in = copy(tk_red.Λ)
    tk_dir = CoadjointTuckerDistribution2D(basis, Phi_in, Xi_in, C_in, Λ_in; q)
    Phi_snap = copy(tk_dir.Phi)
    Xi_snap = copy(tk_dir.Xi)
    C_snap = copy(tk_dir.C)
    Λ_snap = copy(tk_dir.Λ)
    Phi_in[1, 1] += Complex{T}(T(10), T(5))
    Xi_in[1, 1] += Complex{T}(T(10), T(5))
    C_in[1, 1, 1] += Complex{T}(T(10), T(5))
    Λ_in[1] += T(10)
    @test tk_dir.Phi == Phi_snap
    @test tk_dir.Xi == Xi_snap
    @test tk_dir.C == C_snap
    @test tk_dir.Λ == Λ_snap

    d_ex_copy = CoadjointOrbitDistribution2D(basis, d_exact.U, d_exact.Λ; q)
    tk_from_ex = CoadjointTuckerDistribution2D(d_ex_copy, mx_r, my_r)
    Λ_ex_snap = copy(tk_from_ex.Λ)
    d_ex_copy.Λ[1] += T(100)
    @test tk_from_ex.Λ == Λ_ex_snap

    # Default q == -one(T), views, and Int32 ranks
    tk_defq = CoadjointTuckerDistribution2D(
        basis, @view(tk_red.Phi[:, :]), @view(tk_red.Xi[:, :]),
        @view(tk_red.C[:, :, :]), @view(tk_red.Λ[:]))
    @test tk_defq.q === -one(T)
    tk_i32 = CoadjointTuckerDistribution2D(d_exact, Int32(mx_r), Int32(my_r))
    @test size(tk_i32) == (Nx, Ny, R)
end

@testset "CoadjointTuckerDistribution2D validation guards, $T" for T in (Float64, Float32)
    basis = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(3π)), 6, 4; hbar = one(T))
    Phi = Matrix{Complex{T}}(I, 6, 3)
    Xi = Matrix{Complex{T}}(I, 4, 2)
    C = zeros(Complex{T}, 3, 2, 2)
    C[1, 1, 1] = one(Complex{T})
    C[2, 2, 2] = one(Complex{T})
    Λ = T[one(T), T(0.5)]

    # Shape mismatches -> DimensionMismatch
    @test_throws r"^DimensionMismatch: CoadjointTuckerDistribution2D: Phi has 5 rows, expected Nx = 6" CoadjointTuckerDistribution2D(
        basis, zeros(Complex{T}, 5, 3), Xi, C, Λ)
    @test_throws r"^DimensionMismatch: CoadjointTuckerDistribution2D: Xi has 3 rows, expected Ny = 4" CoadjointTuckerDistribution2D(
        basis, Phi, zeros(Complex{T}, 3, 2), C, Λ)
    @test_throws r"^DimensionMismatch: CoadjointTuckerDistribution2D: C has core size \(2, 2\), expected \(3, 2\)" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, zeros(Complex{T}, 2, 2, 2), Λ)
    @test_throws r"^DimensionMismatch: CoadjointTuckerDistribution2D: C has core size \(3, 3\), expected \(3, 2\)" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, zeros(Complex{T}, 3, 3, 2), Λ)
    @test_throws r"^DimensionMismatch: CoadjointTuckerDistribution2D: Λ has length 3, expected 2" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, ones(T, 3))

    # Rank bounds -> ArgumentError
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: mx = 0 must lie in 1:6" CoadjointTuckerDistribution2D(
        basis, zeros(Complex{T}, 6, 0), Xi, zeros(Complex{T}, 0, 2, 1), ones(T, 1))
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: mx = 7 must lie in 1:6" CoadjointTuckerDistribution2D(
        basis, zeros(Complex{T}, 6, 7), Xi, zeros(Complex{T}, 7, 2, 1), ones(T, 1))
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: my = 0 must lie in 1:4" CoadjointTuckerDistribution2D(
        basis, Phi, zeros(Complex{T}, 4, 0), zeros(Complex{T}, 3, 0, 1), ones(T, 1))
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: my = 5 must lie in 1:4" CoadjointTuckerDistribution2D(
        basis, Phi, zeros(Complex{T}, 4, 5), zeros(Complex{T}, 3, 5, 1), ones(T, 1))
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: rank R = 0 must lie in 1:6" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, zeros(Complex{T}, 3, 2, 0), T[])
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: rank R = 7 must lie in 1:6" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, zeros(Complex{T}, 3, 2, 7), ones(T, 7))

    # 0-based OffsetArrays -> ArgumentError
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointTuckerDistribution2D(
        basis, OffsetArray(Phi, 0:5, 1:3), Xi, C, Λ)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointTuckerDistribution2D(
        basis, Phi, OffsetArray(Xi, 0:3, 1:2), C, Λ)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, OffsetArray(C, 0:2, 1:2, 1:2), Λ)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, OffsetArray(Λ, 0:1))

    # Charge q validation
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: q must be finite and nonzero" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, Λ; q = zero(T))
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: q must be finite and nonzero" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, Λ; q = T(Inf))
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: q must be finite and nonzero" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, Λ; q = T(NaN))
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: q must be a real number, got Bool" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, Λ; q = true)

    # Non-finite and negative entries
    Phi_nan = copy(Phi)
    Phi_nan[1, 1] = Complex{T}(T(NaN), zero(T))
    Xi_inf = copy(Xi)
    Xi_inf[1, 1] = Complex{T}(T(Inf), zero(T))
    C_nan = copy(C)
    C_nan[1, 1, 1] = Complex{T}(zero(T), T(NaN))
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Phi contains non-finite" CoadjointTuckerDistribution2D(
        basis, Phi_nan, Xi, C, Λ)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Xi contains non-finite" CoadjointTuckerDistribution2D(
        basis, Phi, Xi_inf, C, Λ)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: C contains non-finite" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C_nan, Λ)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Λ contains non-finite" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, T[T(Inf), one(T)])
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Λ contains non-finite" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, T[T(NaN), one(T)])
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Λ entries must be non-negative" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, T[one(T), -T(0.1)])

    # Bool rejection: Bool, Complex{Bool}, and Complex{Real} holding Bool
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Phi entries must be numeric, not Bool" CoadjointTuckerDistribution2D(
        basis, trues(6, 3), Xi, C, Λ)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Phi entries must be numeric, not Bool" CoadjointTuckerDistribution2D(
        basis, fill(Complex{Bool}(true, false), 6, 3), Xi, C, Λ)
    Phi_cr = Matrix{Complex{Real}}(Phi)
    Phi_cr[1, 1] = Complex{Real}(true, 0)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Phi entries must be numeric, not Bool" CoadjointTuckerDistribution2D(
        basis, Phi_cr, Xi, C, Λ)
    Xi_cr = Matrix{Complex{Real}}(Xi)
    Xi_cr[1, 1] = Complex{Real}(0, true)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Xi entries must be numeric, not Bool" CoadjointTuckerDistribution2D(
        basis, Phi, Xi_cr, C, Λ)
    C_cr = Array{Complex{Real}, 3}(C)
    C_cr[1, 1, 1] = Complex{Real}(true, 0)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: C entries must be numeric, not Bool" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C_cr, Λ)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Λ entries must be real numbers, not Bool" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, Bool[true, false])
    Λ_real = Real[one(T), true]
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: Λ entries must be real numbers, not Bool" CoadjointTuckerDistribution2D(
        basis, Phi, Xi, C, Λ_real)

    # HOSVD constructor validation
    f0 = _tucker_oblique_f0(T, T(4π), T(3π))
    d_ex = CoadjointOrbitDistribution2D(basis, f0; rmax = 6)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: mx = 0 must be an integer in 1:6" CoadjointTuckerDistribution2D(
        d_ex, 0, 4)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: mx = 7 must be an integer in 1:6" CoadjointTuckerDistribution2D(
        d_ex, 7, 4)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: mx = true must be an integer in 1:6" CoadjointTuckerDistribution2D(
        d_ex, true, 4)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: my = 0 must be an integer in 1:4" CoadjointTuckerDistribution2D(
        d_ex, 4, 0)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: my = 5 must be an integer in 1:4" CoadjointTuckerDistribution2D(
        d_ex, 4, 5)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: my = true must be an integer in 1:4" CoadjointTuckerDistribution2D(
        d_ex, 4, true)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: rank R = 6 exceeds mx \* my = 4" CoadjointTuckerDistribution2D(
        d_ex, 2, 2)
    d_ex_nan = CoadjointOrbitDistribution2D(basis, d_ex.U, d_ex.Λ)
    d_ex_nan.U[1, 1, 1] = Complex{T}(T(NaN), zero(T))
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: d\.U contains non-finite" CoadjointTuckerDistribution2D(
        d_ex_nan, 4, 4)
    d_ex_neg = CoadjointOrbitDistribution2D(basis, d_ex.U, d_ex.Λ)
    d_ex_neg.Λ[1] = -one(T)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: d\.Λ entries must be non-negative" CoadjointTuckerDistribution2D(
        d_ex_neg, 4, 4)
    d_ex_lnan = CoadjointOrbitDistribution2D(basis, d_ex.U, d_ex.Λ)
    d_ex_lnan.Λ[1] = T(NaN)
    @test_throws r"^ArgumentError: CoadjointTuckerDistribution2D: d\.Λ contains non-finite" CoadjointTuckerDistribution2D(
        d_ex_lnan, 4, 4)

    # Rebound-shape guards on reconstruct_orbitals and coadjoint_invariants
    tk = CoadjointTuckerDistribution2D(basis, Phi, Xi, C, Λ)
    tk_bad = _copy_tucker(tk)
    tk_bad.Phi = zeros(Complex{T}, 5, 3)
    @test_throws r"^DimensionMismatch: reconstruct_orbitals: d\.Phi has 5 rows" reconstruct_orbitals(tk_bad)
    @test_throws r"^DimensionMismatch: coadjoint_invariants: d\.Phi has 5 rows" coadjoint_invariants(tk_bad)
    tk_bad_xi = _copy_tucker(tk)
    tk_bad_xi.Xi = zeros(Complex{T}, 3, 2)
    @test_throws r"^DimensionMismatch: coadjoint_invariants: d\.Xi has 3 rows" coadjoint_invariants(tk_bad_xi)
    tk_bad_c = _copy_tucker(tk)
    tk_bad_c.C = zeros(Complex{T}, 2, 2, 2)
    @test_throws r"^DimensionMismatch: coadjoint_invariants: d\.C has core size" coadjoint_invariants(tk_bad_c)
    tk_bad2 = _copy_tucker(tk)
    tk_bad2.Λ = ones(T, 5)
    @test_throws r"^DimensionMismatch: coadjoint_invariants: d\.Λ has length 5, expected 2" coadjoint_invariants(tk_bad2)
    tk_bad_mx = _copy_tucker(tk)
    tk_bad_mx.Phi = zeros(Complex{T}, 6, 7)
    tk_bad_mx.C = zeros(Complex{T}, 7, 2, 2)
    @test_throws r"^ArgumentError: coadjoint_invariants: mx = 7 must lie in 1:6" coadjoint_invariants(tk_bad_mx)
    tk_bad_my = _copy_tucker(tk)
    tk_bad_my.Xi = zeros(Complex{T}, 4, 5)
    tk_bad_my.C = zeros(Complex{T}, 3, 5, 2)
    @test_throws r"^ArgumentError: coadjoint_invariants: my = 5 must lie in 1:4" coadjoint_invariants(tk_bad_my)
    tk_bad_r = _copy_tucker(tk)
    tk_bad_r.C = zeros(Complex{T}, 3, 2, 7)
    tk_bad_r.Λ = ones(T, 7)
    @test_throws r"^ArgumentError: coadjoint_invariants: rank R = 7 must lie in 1:6" coadjoint_invariants(tk_bad_r)
end

@testset "CoadjointTuckerSplitting defaults and validation" begin
    m_def = CoadjointTuckerSplitting()
    @test m_def isa CoadjointTuckerSplitting{Float64}
    @test m_def.variant === :df
    @test m_def.order === 2
    @test m_def.self_consistent === true
    @test m_def.n_iter === 4
    @test m_def.reg_eps === 1e-4
    @test m_def.svd_rtol === 1e-13
    @test m_def.adapt_spf === true

    m32 = CoadjointTuckerSplitting(; variant = :ksl, order = 4, self_consistent = false,
        n_iter = 2, reg_eps = 1.0f-6, svd_rtol = 1.0f-6, adapt_spf = false)
    @test m32 isa CoadjointTuckerSplitting{Float32}
    @test m32.variant === :ksl
    @test m32.order === 4
    @test m32.self_consistent === false
    @test m32.n_iter === 2
    @test m32.reg_eps === 1.0f-6
    @test m32.svd_rtol === 1.0f-6
    @test m32.adapt_spf === false

    # Boundary valid values (0 tolerances, Int tolerances)
    m0 = CoadjointTuckerSplitting(; reg_eps = 0, svd_rtol = 0, n_iter = 1)
    @test m0 isa CoadjointTuckerSplitting{Float64}
    @test m0.reg_eps === 0.0
    @test m0.svd_rtol === 0.0

    # Validation guards
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: variant must be :df or :ksl" CoadjointTuckerSplitting(;
        variant = :bogus)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: order must be 2 or 4" CoadjointTuckerSplitting(;
        order = 3)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: order must be 2 or 4" CoadjointTuckerSplitting(;
        order = true)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: n_iter must lie in 1:" CoadjointTuckerSplitting(;
        n_iter = 0)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: n_iter must lie in 1:" CoadjointTuckerSplitting(;
        n_iter = Int64(typemax(Int32)) + 1)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: n_iter must lie in 1:" CoadjointTuckerSplitting(;
        n_iter = true)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: reg_eps must be finite and ≥ 0" CoadjointTuckerSplitting(;
        reg_eps = -1e-10)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: reg_eps must be finite and ≥ 0" CoadjointTuckerSplitting(;
        reg_eps = Inf)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: reg_eps must be finite and ≥ 0" CoadjointTuckerSplitting(;
        reg_eps = NaN)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: reg_eps must be a real number, got Bool" CoadjointTuckerSplitting(;
        reg_eps = true)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: svd_rtol must be finite and ≥ 0" CoadjointTuckerSplitting(;
        svd_rtol = -1e-13)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: svd_rtol must be finite and ≥ 0" CoadjointTuckerSplitting(;
        svd_rtol = Inf)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: svd_rtol must be finite and ≥ 0" CoadjointTuckerSplitting(;
        svd_rtol = NaN)
    @test_throws r"^ArgumentError: CoadjointTuckerSplitting: svd_rtol must be a real number, got Bool" CoadjointTuckerSplitting(;
        svd_rtol = false)
end

@testset "CoadjointTuckerSplitting full-rank exactness vs CoadjointOrbitDistribution2D, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    Nx, Ny = 8, 6
    hbar = T(0.85)
    q = -T(1.5)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    f0 = _tucker_oblique_f0(T, Lx, Ly; alpha = T(0.35))
    d_ex0 = CoadjointOrbitDistribution2D(basis, f0; q, rmax = 10, rtol = T(1e-8))
    tk0 = CoadjointTuckerDistribution2D(d_ex0, Nx, Ny)
    dt = T(0.08)
    nsteps = 8

    tol_ep = T === Float64 ? 1e-12 : 1e-4

    for ord in (2, 4)
        # At full rank the potential step keeps the density, so a step followed by its reverse is
        # the identity up to round-off, which accumulates linearly over the 2 * nsteps Strang
        # substeps (3 per Yoshida step). Each substep's largest source is the eigendecomposition
        # of the (Nx * Ny)-dimensional core Hamiltonian, with a backward error of order
        # Nx * Ny * eps(T). Measured: 2 to 18 eps(T) per substep in Float64 and Float32.
        tol_rev = (Nx * Ny) * (2 * nsteps * (ord == 2 ? 1 : 3)) * eps(T)
        d_ex = CoadjointOrbitDistribution2D(basis, d_ex0.U, d_ex0.Λ; q)
        ws_ex = CoadjointWorkspace(d_ex)
        m_ex = CoadjointSplitting(ord)
        for _ in 1:nsteps
            coadjoint_step!(d_ex, m_ex, ws_ex, dt)
        end
        inv_ex = coadjoint_invariants(d_ex)

        for variant in (:df, :ksl)
            tk = _copy_tucker(tk0)
            m_tk = CoadjointTuckerSplitting(; variant, order = ord)
            for _ in 1:nsteps
                ret = @inferred coadjoint_step!(tk, m_tk, dt)
                @test ret === tk
            end
            inv_tk = coadjoint_invariants(tk)
            @test inv_tk.energy_potential isa T
            @test norm(reconstruct_orbitals(tk) - d_ex0.U) > T(1e-2)  # state actually evolved
            @test isapprox(inv_tk.energy_potential, inv_ex.energy_potential; rtol = tol_ep)
            @test isapprox(inv_tk.energy_kinetic, inv_ex.energy_kinetic; rtol = tol_ep)
            @test isapprox(inv_tk.mass, inv_ex.mass; rtol = tol_ep)
            @test isapprox(inv_tk.purity_casimir, inv_ex.purity_casimir; rtol = tol_ep)
            @test isapprox(inv_tk.cubic_casimir, inv_ex.cubic_casimir; rtol = tol_ep)
            @test inv_tk.gauss_error < (T === Float64 ? 1e-13 : 1e-5)

            # Time reversibility: stepping backward recovers initial orbitals
            for _ in 1:nsteps
                coadjoint_step!(tk, m_tk, -dt)
            end
            @test norm(reconstruct_orbitals(tk) - reconstruct_orbitals(tk0)) /
                  norm(reconstruct_orbitals(tk0)) < tol_rev
        end
    end

    # τ == 0 and -0.0 are exact no-ops
    for variant in (:df, :ksl), τ0 in (zero(T), -zero(T))

        tk_z = _copy_tucker(tk0)
        Phi_s, Xi_s, C_s = copy(tk_z.Phi), copy(tk_z.Xi), copy(tk_z.C)
        ret = coadjoint_step!(tk_z, CoadjointTuckerSplitting(; variant), τ0)
        @test ret === tk_z
        @test tk_z.Phi == Phi_s
        @test tk_z.Xi == Xi_s
        @test tk_z.C == C_s
    end

    # Temporal convergence orders in Float64: order 2 (~2.0) and order 4 (~4.0) for :df and :ksl
    if T === Float64
        T_end = 0.4
        d_ref = CoadjointOrbitDistribution2D(basis, d_ex0.U, d_ex0.Λ; q)
        ws_ref = CoadjointWorkspace(d_ref)
        for _ in 1:40
            coadjoint_step!(d_ref, CoadjointSplitting(4), ws_ref, T_end / 40)
        end
        U_ref = d_ref.U

        for variant in (:df, :ksl)
            function tucker_err(ord::Int, nst::Int)
                tk_t = _copy_tucker(tk0)
                m = CoadjointTuckerSplitting(; variant, order = ord)
                h = T_end / nst
                for _ in 1:nst
                    coadjoint_step!(tk_t, m, h)
                end
                return norm(reconstruct_orbitals(tk_t) - U_ref) / norm(U_ref)
            end

            e2a, e2b = tucker_err(2, 2), tucker_err(2, 4)
            @test 1.85 <= log2(e2a / e2b) <= 2.15
            e4a, e4b = tucker_err(4, 1), tucker_err(4, 2)
            @test 3.75 <= log2(e4a / e4b) <= 4.25
        end
    end
end

@testset "CoadjointTuckerSplitting :df Casimir conservation, adaptive SPF gain, and self-consistent midpoint, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(4π)
    Nx, Ny = 12, 12
    hbar = T(0.9)
    q = -one(T)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    f0 = _tucker_twostream_f0(T, Lx, Ly)
    d_ex0 = CoadjointOrbitDistribution2D(basis, f0; q, rmax = 16, rtol = T(1e-8))
    mx, my = 6, 6
    tk0 = CoadjointTuckerDistribution2D(d_ex0, mx, my)

    d_ex = CoadjointOrbitDistribution2D(basis, d_ex0.U, d_ex0.Λ; q)
    ws_ex = CoadjointWorkspace(d_ex)
    m_ex = CoadjointSplitting(2)

    tk_df = _copy_tucker(tk0)
    tk_stat = _copy_tucker(tk0)
    m_df = CoadjointTuckerSplitting(; variant = :df, order = 2, self_consistent = true,
        n_iter = 4, reg_eps = T(1e-10), adapt_spf = true)
    m_stat = CoadjointTuckerSplitting(; variant = :df, order = 2, self_consistent = true,
        n_iter = 4, reg_eps = T(1e-10), adapt_spf = false)

    tk_ksl = _copy_tucker(tk0)
    m_ksl = CoadjointTuckerSplitting(; variant = :ksl, order = 2)

    inv0 = coadjoint_invariants(tk_df)
    dt = T(0.1)
    nsteps = 30
    ep_ex = Vector{T}(undef, nsteps + 1)
    ep_df = Vector{T}(undef, nsteps + 1)
    ep_stat = Vector{T}(undef, nsteps + 1)
    # Largest relative drift of mass and Casimirs, and largest orthonormality and Gauss errors
    drift_keys = (:mass, :purity_casimir, :cubic_casimir, :max_orthonormality_error,
        :orth_Phi, :orth_Xi, :orth_C, :gauss_error)
    drift = Dict(v => zeros(T, length(drift_keys)) for v in (:df, :ksl))
    function track_drift!(acc, inv)
        for (k, key) in enumerate(drift_keys)
            val = getfield(inv, key)
            @test val isa T
            if key in (:mass, :purity_casimir, :cubic_casimir)
                val = abs(val - getfield(inv0, key)) / getfield(inv0, key)
            end
            acc[k] = max(acc[k], val)
        end
        return acc
    end

    for s in 0:nsteps
        iex = coadjoint_invariants(d_ex)
        idf = coadjoint_invariants(tk_df)
        ist = coadjoint_invariants(tk_stat)
        ep_ex[s + 1] = iex.energy_potential
        ep_df[s + 1] = idf.energy_potential
        ep_stat[s + 1] = ist.energy_potential
        track_drift!(drift[:df], idf)
        track_drift!(drift[:ksl], coadjoint_invariants(tk_ksl))
        if s < nsteps
            coadjoint_step!(d_ex, m_ex, ws_ex, dt)
            coadjoint_step!(tk_df, m_df, dt)
            coadjoint_step!(tk_stat, m_stat, dt)
            coadjoint_step!(tk_ksl, m_ksl, dt)
        end
    end

    # Exact Casimir, orthonormality, and Gauss preservation: :df by its unitary core and Stiefel
    # geodesics, :ksl by the polar re-orthonormalisation of the core after each step
    tol_cas = T === Float64 ? 1e-12 : 5e-4
    tol_gauss = T === Float64 ? 1e-13 : 1e-5
    @test norm(reconstruct_orbitals(tk_ksl) - reconstruct_orbitals(tk0)) > T(1e-2)
    for variant in (:df, :ksl), (k, key) in enumerate(drift_keys)

        @test drift[variant][k] < (key === :gauss_error ? tol_gauss : tol_cas)
    end

    # Adaptive SPF strictly beats static SPF (adapt_spf = false) on genuinely 2D coupled field
    err_df = norm(ep_df - ep_ex) / norm(ep_ex)
    err_stat = norm(ep_stat - ep_ex) / norm(ep_ex)
    @test err_df < err_stat
    # Verify adapt_spf = false actually kept SPFs on the kinetic-only trajectory (different from adaptive)
    @test norm(tk_df.Phi - tk_stat.Phi) > T(1e-2)

    # Self-consistent midpoint vs frozen potential on a strong nonlinear oblique wave
    Lx_sc, Ly_sc = T(2π) / T(0.3), T(2π) / T(0.4)
    b_sc = CoadjointFourierBasis2D(
        (zero(T), Lx_sc), (zero(T), Ly_sc), 12, 12; hbar = T(0.9))
    f_sc = _tucker_oblique_f0(T, Lx_sc, Ly_sc; alpha = T(0.5))
    d_sc_ex = CoadjointOrbitDistribution2D(
        b_sc, f_sc; q = -one(T), rmax = 16, rtol = T(1e-8))
    tk_sc = CoadjointTuckerDistribution2D(d_sc_ex, 6, 6)
    tk_fr = _copy_tucker(tk_sc)
    m_sc = CoadjointTuckerSplitting(; variant = :df, order = 2, self_consistent = true,
        n_iter = 4, reg_eps = T(1e-10))
    m_fr = CoadjointTuckerSplitting(; variant = :df, order = 2, self_consistent = false,
        n_iter = 4, reg_eps = T(1e-10))
    H0 = coadjoint_invariants(tk_sc).energy
    dH_sc = zero(T)
    dH_fr = zero(T)
    for _ in 1:60
        coadjoint_step!(tk_sc, m_sc, dt)
        coadjoint_step!(tk_fr, m_fr, dt)
        dH_sc = max(dH_sc, abs(coadjoint_invariants(tk_sc).energy - H0) / abs(H0))
        dH_fr = max(dH_fr, abs(coadjoint_invariants(tk_fr).energy - H0) / abs(H0))
    end
    @test dH_sc < T(0.5) * dH_fr
    @test dH_sc < T(1e-3)

    # Keyword effect checks: n_iter = 1 vs n_iter = 4, svd_rtol = 2.0 (truncates V to 0), reg_eps = 0 vs 1e-1
    tk_n1 = CoadjointTuckerDistribution2D(d_ex0, 4, 4)
    tk_n4 = _copy_tucker(tk_n1)
    coadjoint_step!(tk_n1, CoadjointTuckerSplitting(; variant = :df, n_iter = 1), dt)
    coadjoint_step!(tk_n4, CoadjointTuckerSplitting(; variant = :df, n_iter = 4), dt)
    @test norm(reconstruct_orbitals(tk_n1) - reconstruct_orbitals(tk_n4)) > T(1e-6)

    tk_v0 = _copy_tucker(tk0)
    coadjoint_step!(tk_v0, CoadjointTuckerSplitting(; variant = :df, svd_rtol = T(2.0)), dt)
    @test isapprox(coadjoint_invariants(tk_v0).energy_kinetic,
        coadjoint_invariants(tk0).energy_kinetic; rtol = tol_cas)

    tk_r0 = CoadjointTuckerDistribution2D(d_ex0, 4, 4)
    tk_r1 = _copy_tucker(tk_r0)
    coadjoint_step!(tk_r0, CoadjointTuckerSplitting(; variant = :df, reg_eps = zero(T)), dt)
    coadjoint_step!(tk_r1, CoadjointTuckerSplitting(; variant = :df, reg_eps = T(1.0)), dt)
    @test norm(reconstruct_orbitals(tk_r0) - reconstruct_orbitals(tk_r1)) > T(1e-4)

    # :df V-step scale invariance under (Λ, τ) -> (s * Λ, τ / s) when λmax < 1
    b_si = CoadjointFourierBasis2D((zero(T), T(2π)), (zero(T), T(2π)), 6, 6; hbar = one(T))
    Phi_si = Matrix{Complex{T}}(qr(Complex{T}.(reshape(
        sin.(1:18) .+ 0.2im .* cos.(1:18), 6, 3))).Q)
    Xi_si = Matrix{Complex{T}}(qr(Complex{T}.(reshape(
        cos.(1:18) .- 0.3im .* sin.(1:18), 6, 3))).Q)
    C_si = reshape(
        Matrix{Complex{T}}(qr(Complex{T}.(reshape(exp.(im .* (1:18)), 9, 2))).Q), 3, 3, 2)
    s_si = T(1e-8)
    m_si = CoadjointTuckerSplitting(; variant = :df)
    tk_si1 = CoadjointTuckerDistribution2D(b_si, Phi_si, Xi_si, C_si, T[T(0.6), T(0.4)])
    tk_si2 = CoadjointTuckerDistribution2D(
        b_si, Phi_si, Xi_si, C_si, T[T(0.6), T(0.4)] .* s_si)
    VlasovMethods._tucker_step_V_df!(
        tk_si1, m_si, T(0.2), convert(T, m_si.reg_eps), convert(T, m_si.svd_rtol))
    VlasovMethods._tucker_step_V_df!(
        tk_si2, m_si, T(0.2) / s_si, convert(T, m_si.reg_eps), convert(T, m_si.svd_rtol))
    @test norm(reconstruct_orbitals(tk_si1) - reconstruct_orbitals(tk_si2)) /
          norm(reconstruct_orbitals(tk_si1)) < (T === Float64 ? 1e-11 : 1e-4)
    G_sc = Complex{T}[one(T) zero(T); zero(T) T(0.1)]
    R_sc1 = VlasovMethods._tucker_reg_inv(G_sc, T(1e-2))
    R_sc2 = VlasovMethods._tucker_reg_inv(s_si .* G_sc, T(1e-2))
    @test eltype(R_sc2) === Complex{T}
    @test isapprox(s_si .* R_sc2, R_sc1; rtol = T === Float64 ? 1e-12 : 1e-5)

    # _tucker_reg_inv throws ErrorException instead of returning NaN on subnormal positive eigenvalues with reg_eps = 0
    v_sub = T === Float64 ? 1e-320 : 1.0f-44
    G_sub = Complex{T}[one(T) zero(T); zero(T) v_sub]
    @test_throws r"^coadjoint_step!: Dirac-Frenkel Gram inverse overflowed" VlasovMethods._tucker_reg_inv(
        G_sub, zero(T))

    # adapt_spf = false in :df skips SPF generator / G inversion entirely (zero Z_Phi, Z_Xi even on subnormal G)
    b_na = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(3π)), 4, 4; hbar = one(T))
    Phi_na = Matrix{Complex{T}}(I, 4, 2)
    Xi_na = Matrix{Complex{T}}(I, 4, 2)
    C_na = zeros(Complex{T}, 2, 2, 2)
    C_na[1, 1, 1] = one(Complex{T})
    C_na[2, 2, 2] = one(Complex{T})
    tk_na = CoadjointTuckerDistribution2D(b_na, Phi_na, Xi_na, C_na, T[one(T), v_sub])
    V_na = VlasovMethods._tucker_potential_2d(b_na, tk_na.q, Phi_na, Xi_na, C_na, tk_na.Λ)
    _, _, _, Z_Phi_na, Z_Xi_na = VlasovMethods._tucker_df_generators(
        b_na, Phi_na, Xi_na, C_na, tk_na.Λ, V_na, zero(T), convert(T, 1e-13), false)
    @test eltype(Z_Phi_na) === Complex{T}
    @test eltype(Z_Xi_na) === Complex{T}
    @test iszero(Z_Phi_na) && iszero(Z_Xi_na)
    coadjoint_step!(
        tk_na, CoadjointTuckerSplitting(; variant = :df, reg_eps = zero(T), adapt_spf = false),
        T(0.1))
    @test all(isfinite, tk_na.C)
end

@testset "CoadjointTuckerSplitting :df with the default reg_eps on a core of deficient multilinear rank, $T" for T in (
    Float64, Float32)
    # A core of multilinear rank (2, 2) at SPF ranks (3, 3), so G^(1) and G^(2) are singular. The
    # factors are built in Float64; the Float32 state is their rounding
    Phi_d = Matrix{ComplexF64}(qr(ComplexF64.(reshape(
        sin.(1:18) .+ 0.7im .* cos.(1:18), 6, 3))).Q)
    Xi_d = Matrix{ComplexF64}(qr(ComplexF64.(reshape(
        cos.(1:18) .- 0.9im .* sin.(1:18), 6, 3))).Q)
    C_d = zeros(ComplexF64, 3, 3, 2)
    C_d[1:2, 1:2, :] .= reshape(
        Matrix{ComplexF64}(qr(reshape(exp.(im .* (1:8)), 4, 2)).Q), 2, 2, 2)
    function tk_deficient(::Type{S}) where {S}
        b_d = CoadjointFourierBasis2D(
            (zero(S), S(4π)), (zero(S), S(3π)), 6, 6; hbar = one(S))
        return CoadjointTuckerDistribution2D(b_d, Phi_d, Xi_d, C_d, [0.6, 0.4]; q = -S(2))
    end
    function df_evolve(::Type{S}, nst::Int; kw...) where {S}
        tk = tk_deficient(S)
        m = CoadjointTuckerSplitting(; variant = :df, kw...)
        for _ in 1:nst
            coadjoint_step!(tk, m, one(S) / nst)
        end
        return tk
    end

    tk0 = tk_deficient(T)
    G1 = sum(tk0.Λ[a] .* (tk0.C[:, :, a] * adjoint(tk0.C[:, :, a])) for a in 1:2)
    G2 = sum(tk0.Λ[a] .* (transpose(tk0.C[:, :, a]) * conj(tk0.C[:, :, a])) for a in 1:2)
    @test minimum(eigvals(Hermitian(G1))) < eps(T)
    @test minimum(eigvals(Hermitian(G2))) < eps(T)

    # Up to t = 1 in 10 steps. At the default reg_eps the midpoint iteration converges, so Float32
    # follows the Float64 run from the same rounded state up to the round-off of each step, whose
    # largest source is the eigendecomposition of the (mx * my)-dimensional core Hamiltonian, and
    # in Float32 n_iter = 4 agrees with n_iter = 40 to the same bound. Measured in Float32: 1.3
    # eps(T) per step at reg_eps = 1e-4; 1500 per step at reg_eps = 1e-10, where the iteration
    # does not converge.
    nst = 10
    tk_T = df_evolve(T, nst)
    U_T = reconstruct_orbitals(tk_T)
    @test eltype(U_T) === Complex{T}
    @test norm(U_T - reconstruct_orbitals(tk0)) > T(1e-3)
    inv_T = coadjoint_invariants(tk_T)
    @test inv_T.orth_C isa T
    tol_orth = T === Float64 ? 1e-12 : 5e-4
    @test inv_T.orth_Phi < tol_orth
    @test inv_T.orth_Xi < tol_orth
    @test inv_T.orth_C < tol_orth
    tol_round = (3 * 3) * nst * eps(T)
    U_64 = reconstruct_orbitals(df_evolve(Float64, nst))
    @test norm(U_T - U_64) / norm(U_64) < tol_round
    U_T40 = reconstruct_orbitals(df_evolve(T, nst; n_iter = 40))
    T === Float32 && @test norm(U_T - U_T40) / norm(U_T40) < tol_round

    # Order in Float64 against 640 steps of the same method: 2.00 at the default reg_eps, 1.14 at
    # reg_eps = 1e-10. The reference error, (20 / 640)^2 of the error at 20 steps, moves the
    # observed order by less than 0.01, so the band is ±0.1. An iteration error below 1e-3 of
    # the time error at 10 steps moves it by less than 0.003; measured: 8e-9 of it at the
    # default, 0.9 of it at reg_eps = 1e-10
    if T === Float64
        U_ref = reconstruct_orbitals(df_evolve(T, 640))
        e10 = norm(U_T - U_ref)
        e20 = norm(reconstruct_orbitals(df_evolve(T, 20)) - U_ref)
        @test 1.9 <= log2(e10 / e20) <= 2.1
        @test norm(U_T - U_T40) < 1e-3 * e10
    end
end

@testset "CoadjointTuckerSplitting :ksl rank-deficient singular-G state, rectangular rank, and zero-weight slice, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    Nx, Ny = 10, 8
    hbar = T(0.8)
    q = -T(1.2)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    gx(x) = one(T) + T(0.35) * cos(kx0 * T(x))
    gy(y) = one(T) + T(0.35) * cos(ky0 * T(y))
    gauss(v) = exp(-T(0.5) * T(v)^2) / sqrt(T(2) * T(π))

    # Build separable exact state with rx = 3, ry = 3 (R = 9), then pad SPFs to mx = 6, my = 5
    # so G^(1) has 3 exact zero eigenvalues and G^(2) has 2 exact zero eigenvalues!
    rx, ry = 3, 3
    mx, my = 6, 5
    d_sep = CoadjointOrbitDistribution2D(basis, gx, gy, gauss, gauss;
        q, rx, ry, rtol = zero(T), rescale_mass = false)
    tk_tight = CoadjointTuckerDistribution2D(d_sep, rx, ry)
    Phi_pad = _pad_orthonormal_columns(tk_tight.Phi, mx)
    Xi_pad = _pad_orthonormal_columns(tk_tight.Xi, my)
    R = size(tk_tight.C, 3)
    C_pad = zeros(Complex{T}, mx, my, R)
    C_pad[1:rx, 1:ry, :] .= tk_tight.C
    tk_ksl = CoadjointTuckerDistribution2D(basis, Phi_pad, Xi_pad, C_pad, tk_tight.Λ; q)

    # Confirm initial G^(1) and G^(2) are genuinely singular
    G1 = zeros(Complex{T}, mx, mx)
    G2 = zeros(Complex{T}, my, my)
    for a in 1:R
        Ca = @view tk_ksl.C[:, :, a]
        G1 .+= tk_ksl.Λ[a] .* (Ca * adjoint(Ca))
        G2 .+= tk_ksl.Λ[a] .* (transpose(Ca) * conj(Ca))
    end
    @test minimum(eigvals(Hermitian(G1))) < T(1e-12)
    @test minimum(eigvals(Hermitian(G2))) < T(1e-12)

    d_ex = CoadjointOrbitDistribution2D(basis, reconstruct_orbitals(tk_ksl), tk_ksl.Λ; q)
    ws_ex = CoadjointWorkspace(d_ex)
    m_ex = CoadjointSplitting(2)
    m_ksl = CoadjointTuckerSplitting(; variant = :ksl, order = 2)
    dt = T(0.1)
    nsteps = 20
    ep_ex = Vector{T}(undef, nsteps + 1)
    ep_ksl = Vector{T}(undef, nsteps + 1)
    for s in 0:nsteps
        ep_ex[s + 1] = coadjoint_invariants(d_ex).energy_potential
        ep_ksl[s + 1] = coadjoint_invariants(tk_ksl).energy_potential
        if s < nsteps
            coadjoint_step!(d_ex, m_ex, ws_ex, dt)
            coadjoint_step!(tk_ksl, m_ksl, dt)
        end
    end

    @test all(isfinite, tk_ksl.Phi) && all(isfinite, tk_ksl.Xi) && all(isfinite, tk_ksl.C)
    inv_end = coadjoint_invariants(tk_ksl)
    tol_orth = T === Float64 ? 1e-12 : 1e-4
    @test inv_end.orth_Phi < tol_orth
    @test inv_end.orth_Xi < tol_orth
    @test inv_end.orth_C < tol_orth
    @test inv_end.max_orthonormality_error < tol_orth
    @test inv_end.gauss_error < (T === Float64 ? 1e-13 : 1e-5)
    @test norm(ep_ksl - ep_ex) / norm(ep_ex) < T(0.1)

    # KSL never inverts G^(1)/G^(2): result is identical for reg_eps = 0 and reg_eps = 1,
    # and distinct from :df on the same singular-G state
    tk_ksl_r0 = CoadjointTuckerDistribution2D(basis, Phi_pad, Xi_pad, C_pad, tk_tight.Λ; q)
    tk_ksl_r1 = _copy_tucker(tk_ksl_r0)
    tk_df_cmp = _copy_tucker(tk_ksl_r0)
    coadjoint_step!(tk_ksl_r0, CoadjointTuckerSplitting(; variant = :ksl, reg_eps = zero(T)), dt)
    coadjoint_step!(tk_ksl_r1, CoadjointTuckerSplitting(; variant = :ksl, reg_eps = one(T)), dt)
    coadjoint_step!(tk_df_cmp, CoadjointTuckerSplitting(; variant = :df, reg_eps = one(T)), dt)
    @test tk_ksl_r0.Phi == tk_ksl_r1.Phi
    @test tk_ksl_r0.Xi == tk_ksl_r1.Xi
    @test tk_ksl_r0.C == tk_ksl_r1.C
    @test norm(reconstruct_orbitals(tk_ksl_r1) - reconstruct_orbitals(tk_df_cmp)) > T(1e-5)

    # KSL with adapt_spf = false keeps SPFs on kinetic-only evolution (core-only potential)
    tk_ksl_stat = CoadjointTuckerDistribution2D(
        basis, Phi_pad, Xi_pad, C_pad, tk_tight.Λ; q)
    coadjoint_step!(tk_ksl_stat, CoadjointTuckerSplitting(; variant = :ksl, adapt_spf = false), dt)
    @test all(isfinite, tk_ksl_stat.C)
    @test coadjoint_invariants(tk_ksl_stat).orth_C < tol_orth
    # KSL with svd_rtol = 2.0 truncates V to 0 (pure kinetic step)
    tk_ksl_v0 = CoadjointTuckerDistribution2D(basis, Phi_pad, Xi_pad, C_pad, tk_tight.Λ; q)
    coadjoint_step!(tk_ksl_v0, CoadjointTuckerSplitting(; variant = :ksl, svd_rtol = T(2.0)), dt)
    @test isapprox(coadjoint_invariants(tk_ksl_v0).energy_kinetic,
        coadjoint_invariants(tk_ksl_stat).energy_kinetic; rtol = T === Float64 ? 1e-2 :
                                                                 1e-1)
    # The core moves only by its polar re-orthonormalisation: for A = U Σ Vᴴ,
    # ‖A - U Vᴴ‖ = ‖Σ - I‖ ≤ ‖Σ² - I‖ = ‖AᴴA - I‖, plus the round-off of the SVD
    C_pad_mat = reshape(C_pad, mx * my, R)
    @test norm(tk_ksl_v0.C - C_pad) <=
          norm(adjoint(C_pad_mat) * C_pad_mat - I) + (mx * my) * eps(T) * norm(C_pad)

    # Rectangular edge case: my * R < mx (mx = 6, my = 2, R = 1) and mx * R < my (mx = 2, my = 6, R = 1),
    # plus full-rank rectangular grids (Nx = 8, Ny = 4, R = 1) and (Nx = 4, Ny = 8, R = 1) where
    # KSL must match exact CoadjointOrbitDistribution2D to machine precision without double-counting
    # the orthogonal complement in the mode-1 / mode-2 S-step.
    for (mx_e, my_e) in ((6, 2), (2, 6))
        Phi_e = Matrix{Complex{T}}(I, Nx, mx_e)
        Xi_e = Matrix{Complex{T}}(I, Ny, my_e)
        C_e = zeros(Complex{T}, mx_e, my_e, 1)
        C_e[1, 1, 1] = Complex{T}(T(0.6), zero(T))
        C_e[2, 2, 1] = Complex{T}(T(0.8), zero(T))
        tk_e = CoadjointTuckerDistribution2D(basis, Phi_e, Xi_e, C_e, T[one(T)]; q)
        coadjoint_step!(tk_e, m_ksl, dt)
        @test all(isfinite, tk_e.Phi) && all(isfinite, tk_e.Xi) && all(isfinite, tk_e.C)
        inv_e = coadjoint_invariants(tk_e)
        @test inv_e.orth_Phi < tol_orth
        @test inv_e.orth_Xi < tol_orth
    end

    for (Nx_r, Ny_r) in ((8, 4), (4, 8))
        b_r = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx_r, Ny_r; hbar)
        f_r = _tucker_oblique_f0(T, Lx, Ly; alpha = T(0.3))
        d_r_ex = CoadjointOrbitDistribution2D(b_r, f_r; q, rmax = 1)
        tk_r = CoadjointTuckerDistribution2D(d_r_ex, Nx_r, Ny_r)
        ws_r = CoadjointWorkspace(d_r_ex)
        coadjoint_step!(d_r_ex, CoadjointSplitting(2), ws_r, T(0.2))
        coadjoint_step!(tk_r, m_ksl, T(0.2))
        @test norm(reconstruct_orbitals(tk_r) - d_r_ex.U) / norm(d_r_ex.U) <
              (T === Float64 ? 1e-12 : 1e-4)
    end

    # Reduced-rank symmetric :ksl with genuinely complex SPFs (imag(Ux_s) != 0, imag(Uy_s) != 0):
    # checks fixed-potential time reversibility, tight parity with :df, and order-2 convergence
    b_cx = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(3π)), 4, 4; hbar = one(T))
    Phi_cx = Matrix{Complex{T}}(qr(Complex{T}.(reshape(
        sin.(1:8) .+ 0.7im .* cos.(1:8), 4, 2))).Q)
    Xi_cx = Matrix{Complex{T}}(qr(Complex{T}.(reshape(
        cos.(1:8) .- 0.9im .* sin.(1:8), 4, 2))).Q)
    C_cx = reshape(
        Matrix{Complex{T}}(qr(Complex{T}.(reshape(exp.(im .* (1:8)), 4, 2))).Q), 2, 2, 2)
    Λ_cx = T[T(0.6), T(0.4)]
    tk_cx_ksl = CoadjointTuckerDistribution2D(b_cx, Phi_cx, Xi_cx, C_cx, Λ_cx)
    tk_cx_df = CoadjointTuckerDistribution2D(b_cx, Phi_cx, Xi_cx, C_cx, Λ_cx)
    coadjoint_step!(tk_cx_ksl, CoadjointTuckerSplitting(; variant = :ksl, order = 2), T(0.2))
    coadjoint_step!(tk_cx_df, CoadjointTuckerSplitting(; variant = :df, order = 2), T(0.2))
    U_cx_ksl = reconstruct_orbitals(tk_cx_ksl)
    @test eltype(U_cx_ksl) === Complex{T}
    @test norm(U_cx_ksl - reconstruct_orbitals(tk_cx_df)) < (T === Float64 ? 1e-7 : 1e-5)

    # Symmetric (false, true) vs asymmetric (false, false) V-step parity against frozen-V :df at
    # reduced rank; both variants freeze the potential (self_consistent = false)
    q_sym = -T(3.0)
    tk_vk = CoadjointTuckerDistribution2D(b_cx, Phi_cx, Xi_cx, C_cx, Λ_cx; q = q_sym)
    tk_vd = CoadjointTuckerDistribution2D(b_cx, Phi_cx, Xi_cx, C_cx, Λ_cx; q = q_sym)
    VlasovMethods._tucker_step_V_ksl!(
        tk_vk, CoadjointTuckerSplitting(; variant = :ksl, self_consistent = false), T(0.2),
        convert(T, 1e-13))
    VlasovMethods._tucker_step_V_df!(tk_vd,
        CoadjointTuckerSplitting(; variant = :df, self_consistent = false, n_iter = 8,
            reg_eps = zero(T)), T(0.2), zero(T), convert(T, 1e-13))
    @test norm(reconstruct_orbitals(tk_vk) - reconstruct_orbitals(tk_vd)) /
          norm(reconstruct_orbitals(tk_vd)) < T(4e-6)
    if T === Float64
        tk_vk_s = CoadjointTuckerDistribution2D(b_cx, Phi_cx, Xi_cx, C_cx, Λ_cx; q = q_sym)
        tk_vd_s = CoadjointTuckerDistribution2D(b_cx, Phi_cx, Xi_cx, C_cx, Λ_cx; q = q_sym)
        VlasovMethods._tucker_step_V_ksl!(
            tk_vk_s, CoadjointTuckerSplitting(; variant = :ksl, self_consistent = false), 0.05,
            1e-13)
        VlasovMethods._tucker_step_V_df!(tk_vd_s,
            CoadjointTuckerSplitting(; variant = :df, self_consistent = false, n_iter = 8,
                reg_eps = 0.0), 0.05, 0.0, 1e-13)
        @test norm(reconstruct_orbitals(tk_vk_s) - reconstruct_orbitals(tk_vd_s)) /
              norm(reconstruct_orbitals(tk_vd_s)) < 1e-7
    end

    V_cx = VlasovMethods._tucker_potential_2d(b_cx, tk_cx_ksl.q, Phi_cx, Xi_cx, C_cx, Λ_cx)
    σ_cx, Uv_cx, Vv_cx = VlasovMethods._tucker_svd_potential(V_cx, convert(T, 1e-13))
    W_cx0 = similar(C_cx)
    for k in 1:2
        W_cx0[:, :, k] .= sqrt(Λ_cx[k] / maximum(Λ_cx)) .* C_cx[:, :, k]
    end
    P_cx = copy(Phi_cx)
    X_cx = copy(Xi_cx)
    W_cx = copy(W_cx0)
    VlasovMethods._tucker_ksl_sweep!(
        P_cx, X_cx, W_cx, T(0.15), one(T), σ_cx, Uv_cx, Vv_cx, false)
    VlasovMethods._tucker_ksl_sweep!(
        P_cx, X_cx, W_cx, T(0.15), one(T), σ_cx, Uv_cx, Vv_cx, true)
    VlasovMethods._tucker_ksl_sweep!(
        P_cx, X_cx, W_cx, -T(0.15), one(T), σ_cx, Uv_cx, Vv_cx, false)
    VlasovMethods._tucker_ksl_sweep!(
        P_cx, X_cx, W_cx, -T(0.15), one(T), σ_cx, Uv_cx, Vv_cx, true)
    U_cx_orig = [Phi_cx * W_cx0[:, :, a] * transpose(Xi_cx) for a in 1:2]
    U_cx_back = [P_cx * W_cx[:, :, a] * transpose(X_cx) for a in 1:2]
    @test norm(U_cx_back .- U_cx_orig) < (T === Float64 ? 1e-13 : 1e-5)

    # Reduced-rank :ksl orders at q = -2 up to t = 0.4, against the same method with 1024 (Strang)
    # or 512 (Yoshida) steps. The step pairs (32, 64) and (8, 16) lie in the asymptotic range: the
    # observed orders of the neighbouring pairs differ from 2 and 4 by at most 0.05. The
    # reference error, (64 / 1024)^2 and (16 / 512)^4 of the errors at 64 and 16 steps, moves an
    # observed order by less than 0.01, so the bands are ±0.1. A potential frozen at the start of
    # the potential step (self_consistent = false) is first order here: 1.22 (Strang) and 1.02
    # (Yoshida), and 1.05 with adapt_spf = false.
    if T === Float64
        function _rr_ksl_evolve(ord::Int, nst::Int; kw...)
            tk_o = CoadjointTuckerDistribution2D(b_cx, Phi_cx, Xi_cx, C_cx, Λ_cx; q = -2.0)
            m_o = CoadjointTuckerSplitting(; variant = :ksl, order = ord, kw...)
            h_o = 0.4 / nst
            for _ in 1:nst
                coadjoint_step!(tk_o, m_o, h_o)
            end
            return reconstruct_orbitals(tk_o)
        end
        function _rr_ksl_order(ord::Int, n_ref::Int, n::Int; kw...)
            U_ref = _rr_ksl_evolve(ord, n_ref; kw...)
            e_n = norm(_rr_ksl_evolve(ord, n; kw...) - U_ref)
            e_2n = norm(_rr_ksl_evolve(ord, 2n; kw...) - U_ref)
            return log2(e_n / e_2n)
        end
        @test 1.9 <= _rr_ksl_order(2, 1024, 32) <= 2.1
        @test 3.9 <= _rr_ksl_order(4, 512, 8) <= 4.1
        @test 1.9 <= _rr_ksl_order(2, 1024, 32; adapt_spf = false) <= 2.1
        @test _rr_ksl_order(2, 1024, 32; self_consistent = false) < 1.5
        @test _rr_ksl_order(2, 1024, 32; adapt_spf = false, self_consistent = false) < 1.5
        # n_iter = 1 evaluates no midpoint potential, as self_consistent = false
        for adapt_spf in (true, false)
            @test isapprox(_rr_ksl_evolve(2, 4; adapt_spf, n_iter = 1),
                _rr_ksl_evolve(2, 4; adapt_spf, self_consistent = false); rtol = 8 * eps(T))
            @test !isapprox(_rr_ksl_evolve(2, 4; adapt_spf, n_iter = 2),
                _rr_ksl_evolve(2, 4; adapt_spf, self_consistent = false); rtol = 1e-8)
        end
    end

    # Weak-potential / small-charge / small-Λ full-rank :ksl parity and core unitarity (GL4 scale invariance)
    gl4_cases = T === Float64 ?
                ((-1e-4, 1.0, 1.0, 2.0e7), (-1.0, 1e-12, 1e-2, 2.0e13)) :
                ((-1.0f-2, 1.0f0, 5.0f-2, 40000.0f0), (-1.0f0, 1.0f-4, 2.0f-2, 100000.0f0))
    b_gl4 = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(4π)), 4, 4; hbar = one(T))
    Phi_gl4 = Matrix{Complex{T}}(qr(Complex{T}.(reshape(
        sin.(1:16) .+ 0.3im .* cos.(1:16), 4, 4))).Q)
    Xi_gl4 = Matrix{Complex{T}}(qr(Complex{T}.(reshape(
        cos.(1:16) .- 0.4im .* sin.(1:16), 4, 4))).Q)
    for (q_g, s_g, ce_g, τ_g) in gl4_cases
        U_base_g = Matrix{Complex{T}}(I, 16, 2)
        C_gl4 = reshape(
            Matrix{Complex{T}}(qr(U_base_g .+
                                  Complex{T}(ce_g) .* reshape(exp.(im .* (1:32)), 16, 2)).Q),
            4, 4, 2)
        Λ_gl4 = T[T(0.6), T(0.4)] .* s_g
        tk_gl4 = CoadjointTuckerDistribution2D(
            b_gl4, Phi_gl4, Xi_gl4, C_gl4, Λ_gl4; q = q_g)
        d_gl4 = CoadjointOrbitDistribution2D(
            b_gl4, reconstruct_orbitals(tk_gl4), Λ_gl4; q = q_g)
        coadjoint_step!(tk_gl4, CoadjointTuckerSplitting(; variant = :ksl, order = 2), τ_g)
        coadjoint_step!(d_gl4, CoadjointSplitting(2), τ_g)
        ik_g = coadjoint_invariants(tk_gl4)
        ir_g = coadjoint_invariants(d_gl4)
        @test ik_g.energy_potential isa T
        @test ik_g.orth_C isa T
        @test abs(ik_g.energy_potential - ir_g.energy_potential) /
              max(abs(ir_g.energy_potential), eps(T)) < tol_orth
        @test ik_g.orth_C < tol_orth
    end

    # Mixed zero/tiny and positive weights: full-rank parity on ALL orbitals and reduced-rank orth_C
    b_zw = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(3π)), 4, 4; hbar = one(T))
    Phi_zw = Matrix{Complex{T}}(qr(Complex{T}[cos(T(i * p)) + im * sin(T(i + p))
                                              for i in 1:4, p in 1:4]).Q)
    Xi_zw = Matrix{Complex{T}}(qr(Complex{T}[sin(T(j * q_i)) + im * cos(T(j - q_i))
                                             for j in 1:4, q_i in 1:4]).Q)
    C_zw = reshape(
        Matrix{Complex{T}}(qr(reshape(
            Complex{T}[(p + q_i * a) + im * (p - a) for p in 1:4, q_i in 1:4, a in 1:2],
            16, 2)).Q),
        4, 4, 2)
    for l_passive in (zero(T), T(1e-20))
        Λ_zw = T[one(T), l_passive]
        tk_zw = CoadjointTuckerDistribution2D(b_zw, Phi_zw, Xi_zw, C_zw, Λ_zw)
        d_zw = CoadjointOrbitDistribution2D(b_zw, reconstruct_orbitals(tk_zw), Λ_zw)
        ws_zw = CoadjointWorkspace(d_zw)
        coadjoint_step!(d_zw, CoadjointSplitting(2), ws_zw, T(0.2))
        coadjoint_step!(tk_zw, CoadjointTuckerSplitting(; variant = :ksl), T(0.2))
        U_zw = reconstruct_orbitals(tk_zw)
        @test eltype(U_zw) === Complex{T}
        @test norm(U_zw[:, :, 1] - d_zw.U[:, :, 1]) / norm(d_zw.U[:, :, 1]) < tol_orth
        @test norm(U_zw[:, :, 2] - d_zw.U[:, :, 2]) / norm(d_zw.U[:, :, 2]) < tol_orth
        @test coadjoint_invariants(tk_zw).orth_C < tol_orth
    end

    Phi_z = Matrix{Complex{T}}(I, Nx, 4)
    Xi_z = Matrix{Complex{T}}(I, Ny, 4)
    C_z = zeros(Complex{T}, 4, 4, 2)
    C_z[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    C_z[2, 2, 1] = Complex{T}(T(0.8), zero(T))
    C_z[3, 3, 2] = one(Complex{T})
    for l_passive in (zero(T), T(1e-20)), variant in (:df, :ksl)

        tk_z = CoadjointTuckerDistribution2D(
            basis, Phi_z, Xi_z, C_z, T[one(T), l_passive]; q)
        coadjoint_step!(tk_z, CoadjointTuckerSplitting(; variant), dt)
        @test all(isfinite, tk_z.Phi) && all(isfinite, tk_z.Xi) && all(isfinite, tk_z.C)
        inv_z = coadjoint_invariants(tk_z)
        @test isapprox(inv_z.mass, one(T) + l_passive; rtol = tol_orth)
        @test inv_z.orth_C < tol_orth
        @test norm(tk_z.C[:, :, 2] - C_z[:, :, 2]) > T(1e-4)
    end
    # Reduced-rank singular-G with tiny passive weight Λ = [1, 1e-20] and [1, 0]
    b_sw = CoadjointFourierBasis2D((zero(T), T(2π)), (zero(T), T(2π)), 4, 4; hbar = one(T))
    Phi_sw = Matrix{Complex{T}}(I, 4, 3)
    Xi_sw = Matrix{Complex{T}}(I, 4, 3)
    C_sw = zeros(Complex{T}, 3, 3, 2)
    C_sw[1, 1, 1] = one(Complex{T})
    C_sw[2, 2, 2] = one(Complex{T})
    for l_passive in (zero(T), T(1e-20))
        tk_sw = CoadjointTuckerDistribution2D(
            b_sw, Phi_sw, Xi_sw, C_sw, T[one(T), l_passive])
        coadjoint_step!(tk_sw, CoadjointTuckerSplitting(; variant = :ksl, order = 2), T(0.1))
        @test all(isfinite, tk_sw.C)
        @test coadjoint_invariants(tk_sw).orth_C < tol_orth
    end
end

@testset "coadjoint_step! guards and overflow rollback, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    Nx, Ny = 6, 6
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar = one(T))
    f0 = _tucker_twostream_f0(T, Lx, Ly)
    d_ex = CoadjointOrbitDistribution2D(basis, f0; rmax = 6)
    tk = CoadjointTuckerDistribution2D(d_ex, 4, 4)
    m_df = CoadjointTuckerSplitting(; variant = :df)

    # Validation guards leave state untouched
    Phi_s, Xi_s, C_s = copy(tk.Phi), copy(tk.Xi), copy(tk.C)
    @test_throws r"^ArgumentError: coadjoint_step!: step τ must be a real number, got Bool" coadjoint_step!(
        tk, m_df, true)
    @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_step!(tk, m_df, T(Inf))
    @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_step!(tk, m_df, T(NaN))
    if T === Float32
        @test_throws r"^ArgumentError: coadjoint_step!: reg_eps must convert to a finite" coadjoint_step!(
            tk, CoadjointTuckerSplitting(; reg_eps = 1e100), T(0.1))
        @test_throws r"^ArgumentError: coadjoint_step!: svd_rtol must convert to a finite" coadjoint_step!(
            tk, CoadjointTuckerSplitting(; svd_rtol = 1e100), T(0.1))
    end
    @test tk.Phi == Phi_s && tk.Xi == Xi_s && tk.C == C_s

    tk_nan = _copy_tucker(tk)
    tk_nan.Phi[1, 1] = Complex{T}(T(NaN), zero(T))
    @test_throws r"^ArgumentError: coadjoint_step!: d\.Phi contains non-finite" coadjoint_step!(
        tk_nan, m_df, T(0.1))
    tk_nan = _copy_tucker(tk)
    tk_nan.Xi[1, 1] = Complex{T}(T(Inf), zero(T))
    @test_throws r"^ArgumentError: coadjoint_step!: d\.Xi contains non-finite" coadjoint_step!(
        tk_nan, m_df, T(0.1))
    tk_nan = _copy_tucker(tk)
    tk_nan.C[1, 1, 1] = Complex{T}(zero(T), T(NaN))
    @test_throws r"^ArgumentError: coadjoint_step!: d\.C contains non-finite" coadjoint_step!(
        tk_nan, m_df, T(0.1))
    tk_nan = _copy_tucker(tk)
    tk_nan.Λ[1] = T(NaN)
    @test_throws r"^ArgumentError: coadjoint_step!: d\.Λ contains non-finite" coadjoint_step!(
        tk_nan, m_df, T(0.1))
    tk_neg = _copy_tucker(tk)
    tk_neg.Λ[1] = -one(T)
    @test_throws r"^ArgumentError: coadjoint_step!: d\.Λ entries must be non-negative" coadjoint_step!(
        tk_neg, m_df, T(0.1))

    Phi_ko = Matrix{Complex{T}}(I, 4, 2)
    Xi_ko = Matrix{Complex{T}}(I, 4, 2)
    C_ko = zeros(Complex{T}, 2, 2, 1)
    C_ko[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    C_ko[2, 2, 1] = Complex{T}(T(0.8), zero(T))

    # Overflow rollback for Phi, Xi, and C:
    # Case 1: Kinetic phase overflow (τ = floatmax(T)) in both :df and :ksl
    b_ov = CoadjointFourierBasis2D(
        (zero(T), T(2.0)), (zero(T), T(2.0)), 4, 4; hbar = one(T))
    tk_kov = CoadjointTuckerDistribution2D(
        b_ov, Phi_ko, Xi_ko, C_ko, T[one(T)]; q = -one(T))
    Phi_ks, Xi_ks, C_ks = copy(tk_kov.Phi), copy(tk_kov.Xi), copy(tk_kov.C)
    for variant in (:df, :ksl), ord in (2, 4)

        @test_throws r"^coadjoint_step!: (2D Tucker kinetic phase|Tucker substep) overflowed" coadjoint_step!(
            tk_kov, CoadjointTuckerSplitting(; variant, order = ord), floatmax(T))
        @test tk_kov.Phi == Phi_ks
        @test tk_kov.Xi == Xi_ks
        @test tk_kov.C == C_ks
    end

    # Case 2: Potential overflow after the initial kinetic substep mutates Phi and Xi
    b_pov = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(3π)), 6, 6; hbar = one(T))
    d_pov_ex = CoadjointOrbitDistribution2D(b_pov, f0; rmax = 6)
    tk_pov_base = CoadjointTuckerDistribution2D(d_pov_ex, 4, 4)
    q_huge = T === Float32 ? T(1.0f20) : T(1.0e160)
    τ_pov = T === Float32 ? T(1.0f20) : T(1.0e160)
    tk_pov = CoadjointTuckerDistribution2D(
        b_pov, tk_pov_base.Phi, tk_pov_base.Xi, tk_pov_base.C, tk_pov_base.Λ; q = q_huge)
    Phi_ps, Xi_ps, C_ps = copy(tk_pov.Phi), copy(tk_pov.Xi), copy(tk_pov.C)
    for variant in (:df, :ksl), ord in (2, 4)

        @test_throws r"^coadjoint_step!: 2D Tucker potential overflowed" coadjoint_step!(
            tk_pov, CoadjointTuckerSplitting(; variant, order = ord), τ_pov)
        @test tk_pov.Phi == Phi_ps
        @test tk_pov.Xi == Xi_ps
        @test tk_pov.C == C_ps
    end

    # Case 3: Overflow in Yoshida substep 2 (|w0| > w1) after substep 1 mutates Phi, Xi, and C
    max_T_pov = max(maximum(b_pov.Tx), maximum(b_pov.Ty))
    w1_T = inv(T(2) - cbrt(T(2)))
    τ_y = (T(0.88) * floatmax(T)) / (T(0.5) * w1_T * max_T_pov)
    # Scale Λ so substep 1 has an O(1) potential phase while substep 2 overflows w0 * τ_y
    Λ_y = (T(1.0) / τ_y) .* (tk_pov_base.Λ ./ maximum(tk_pov_base.Λ))
    tk_y = CoadjointTuckerDistribution2D(
        b_pov, tk_pov_base.Phi, tk_pov_base.Xi, tk_pov_base.C, Λ_y; q = -one(T))
    Phi_ys, Xi_ys, C_ys = copy(tk_y.Phi), copy(tk_y.Xi), copy(tk_y.C)
    # Confirm substep 1 alone mutates Phi, Xi, and C
    tk_y_probe = _copy_tucker(tk_y)
    coadjoint_step!(tk_y_probe, CoadjointTuckerSplitting(; variant = :df, order = 2), w1_T *
                                                                                      τ_y)
    @test tk_y_probe.Phi != Phi_ys
    @test tk_y_probe.Xi != Xi_ys
    @test tk_y_probe.C != C_ys
    # Order-4 step fails in substep 2 and restores Phi, Xi, and C bit-exact
    for variant in (:df, :ksl)
        @test_throws r"^coadjoint_step!: Tucker substep overflowed" coadjoint_step!(
            tk_y, CoadjointTuckerSplitting(; variant, order = 4), τ_y)
        @test tk_y.Phi == Phi_ys
        @test tk_y.Xi == Xi_ys
        @test tk_y.C == C_ys
    end
end
