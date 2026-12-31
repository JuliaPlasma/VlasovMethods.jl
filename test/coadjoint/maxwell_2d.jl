using LinearAlgebra
using OffsetArrays
using Random
using Test
using VlasovMethods

include("../helpers/allocations.jl")
include("../helpers/losses.jl")

const MAXWELL_2D_EXPORTS = (
    :CoadjointMaxwellState2D,
    :coadjoint_maxwell_fields,
    :coadjoint_maxwell_invariants,
    :CoadjointMaxwellWorkspace,
    :coadjoint_maxwell_step!
)

function _oblique_em_f0(::Type{T}, Lx::T, Ly::T;
        ax0::T = zero(T), ay0::T = zero(T),
        alpha::T = T(0.15), sx::T = T(0.6), sy::T = T(0.8)) where {T <: AbstractFloat}
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    inv_norm = inv(T(2) * T(π) * sx * sy)
    return (x, y, vx, vy) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        vxT = T(vx)
        vyT = T(vy)
        (one(T) + alpha * cos(kx0 * dx + ky0 * dy)) *
        exp(-T(0.5) * ((vxT / sx)^2 + (vyT / sy)^2)) * inv_norm
    end
end

function _make_maxwell_2d_state(basis::CoadjointFourierBasis2D{T};
        q::T = T(-1.3), rmax::Int = min(8, length(basis)),
        rtol::T = T(1e-10), project_coulomb::Bool = true,
        add_longitudinal::Bool = false) where {T <: Union{Float32, Float64}}
    kx0 = T(2) * T(π) / basis.Lx
    ky0 = T(2) * T(π) / basis.Ly
    ax0 = first(basis.x_domain)
    ay0 = first(basis.y_domain)
    # Divergence-free (Ax, Ay) from stream function ψ = c1*cos(kx0*x + ky0*y) + c2*sin(kx0*x)
    # Ax = ∂_y ψ, Ay = -∂_x ψ
    Ax_fn = (x, y) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        sol = -T(0.08) * ky0 * sin(kx0 * dx + ky0 * dy) + T(0.04) * cos(ky0 * dy)
        add_longitudinal ? sol + T(0.35) * cos(kx0 * dx) : sol
    end
    Ay_fn = (x, y) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        sol = T(0.08) * kx0 * sin(kx0 * dx + ky0 * dy) - T(0.06) * kx0 * cos(kx0 * dx)
        add_longitudinal ? sol + T(0.25) * sin(ky0 * dy) : sol
    end
    Ex_fn = (x, y) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        sol = T(0.05) * sin(ky0 * dy) + T(0.03) * ky0 * cos(kx0 * dx - ky0 * dy)
        add_longitudinal ? sol + T(0.30) * sin(kx0 * dx) : sol
    end
    Ey_fn = (x, y) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        sol = -T(0.04) * cos(kx0 * dx) + T(0.03) * kx0 * cos(kx0 * dx - ky0 * dy)
        add_longitudinal ? sol - T(0.28) * cos(ky0 * dy) : sol
    end
    f0 = _oblique_em_f0(T, basis.Lx, basis.Ly; ax0, ay0)
    return CoadjointMaxwellState2D(basis, f0, Ax_fn, Ay_fn, Ex_fn, Ey_fn;
        q, rmax, rtol, project_coulomb)
end

function _copy_maxwell_2d(st::CoadjointMaxwellState2D{T}) where {T}
    return CoadjointMaxwellState2D(
        st.basis, st.U, st.Λ, st.Ax, st.Ay, st.Ex_perp, st.Ey_perp; q = st.q)
end

function _snapshot_maxwell_2d(st::CoadjointMaxwellState2D)
    return (U = copy(st.U), Λ = copy(st.Λ), Ax = copy(st.Ax), Ay = copy(st.Ay),
        Ex_perp = copy(st.Ex_perp), Ey_perp = copy(st.Ey_perp))
end

function _matches_snapshot_2d(st::CoadjointMaxwellState2D, snap)
    return st.U == snap.U && st.Λ == snap.Λ && st.Ax == snap.Ax && st.Ay == snap.Ay &&
           st.Ex_perp == snap.Ex_perp && st.Ey_perp == snap.Ey_perp
end

function _fit_growth_rate(t::Vector{Float64}, E_B::Vector{Float64}, t1::Float64, t2::Float64)
    idx = findall(i -> t1 <= t[i] <= t2 && E_B[i] > 0.0, eachindex(t))
    ts = t[idx]
    ys = 0.5 .* log.(E_B[idx])
    tm = sum(ts) / length(ts)
    ym = sum(ys) / length(ys)
    return sum((ts .- tm) .* (ys .- ym)) / sum((ts .- tm) .^ 2)
end

function _dft2(A::AbstractMatrix{T}) where {T <: AbstractFloat}
    Nx, Ny = size(A)
    Fx = Complex{T}[cispi(-T(2 * mod((m - 1) * (i - 1), Nx)) / T(Nx))
                    for m in 1:Nx, i in 1:Nx]
    Fy = Complex{T}[cispi(-T(2 * mod((n - 1) * (j - 1), Ny)) / T(Ny))
                    for n in 1:Ny, j in 1:Ny]
    return Fx * Complex{T}.(A) * transpose(Fy)
end

# Bound on |S(s) / S(0) - 1| for the lattice sum S(s) = Σ_m g(m Δ + s) over the window
# m = -N/2 … N/2 - 1 of a Fourier momentum lattice. By Poisson summation the sum over all m changes
# with s only through aliasing, at most (4 / Δ) Σ_{n ≥ 1} |ĝ(2π n / Δ)|, so the window sum changes
# by at most that plus its two tails outside the window, at s and at 0. Evaluated in Float64.
function _lattice_shift_bound(g, ĝ, N::Int, Δ::Float64, s::Float64)
    win = (-(N ÷ 2)):(N ÷ 2 - 1)
    S0 = sum(g(m * Δ) for m in win)
    tail(σ) = sum(g(m * Δ + σ) for m in (first(win) - 64):(last(win) + 64) if !(m in win))
    alias = (4 / Δ) * sum(abs(ĝ(n * 2π / Δ)) for n in 1:8)
    return (alias + tail(s) + tail(0.0)) / S0
end

function _idft2(Ah::AbstractMatrix{Complex{T}}) where {T <: AbstractFloat}
    Nx, Ny = size(Ah)
    Fx = Complex{T}[cispi(T(2 * mod((i - 1) * (m - 1), Nx)) / T(Nx))
                    for i in 1:Nx, m in 1:Nx]
    Fy = Complex{T}[cispi(T(2 * mod((j - 1) * (n - 1), Ny)) / T(Ny))
                    for j in 1:Ny, n in 1:Ny]
    return (Fx * Ah * transpose(Fy)) ./ T(Nx * Ny)
end

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in MAXWELL_2D_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
    @test occursin("CoadjointMaxwellWorkspace(basis::CoadjointFourierBasis2D{T}",
        string(@doc CoadjointMaxwellWorkspace))
end

@testset "CoadjointMaxwellState2D construction, Leray projection, fields, invariants, and isolation, $T" for T in (
    Float64, Float32)
    ax, bx = T(-1.3), T(3.2)
    ay, by = T(0.4), T(3.9)
    Lx, Ly = bx - ax, by - ay
    Nx, Ny = 8, 6
    hbar = T(0.75)
    q = T(-1.4)
    basis = CoadjointFourierBasis2D((ax, bx), (ay, by), Nx, Ny; hbar)
    tol_div = T === Float64 ? 1e-13 : 1.0f-5
    tol_exact = T === Float64 ? 1e-12 : 1.0f-5

    # 1. Kinetic constructor with non-solenoidal fields + project_coulomb = true
    st_proj = _make_maxwell_2d_state(
        basis; q, rmax = 10, project_coulomb = true, add_longitudinal = true)
    @test st_proj isa CoadjointMaxwellState2D{T}
    @test isconcretetype(typeof(st_proj))
    @test all(f -> isconcretetype(fieldtype(typeof(st_proj), f)), fieldnames(typeof(st_proj)))
    @test eltype(st_proj) === T
    @test eltype(typeof(st_proj)) === T
    @test eltype(CoadjointMaxwellState2D{T}) === T
    R = size(st_proj.U, 3)
    @test size(st_proj) == (Nx, Ny, R)
    @test size(st_proj, 1) == Nx
    @test size(st_proj, 2) == Ny
    @test size(st_proj, 3) == R
    @test size(st_proj, 4) == 1
    @test_throws BoundsError((Nx, Ny, R), 0) size(st_proj, 0)
    @test st_proj.q === q
    @test st_proj.basis === basis

    inv_proj = @inferred coadjoint_maxwell_invariants(st_proj)
    for k in (:mass, :energy_kinetic_x, :energy_kinetic_y, :energy_E_long, :energy_E_perp,
        :energy_B, :energy, :purity_casimir, :cubic_casimir, :div_A_error,
        :div_E_perp_error, :max_orthonormality_error)
        @test getfield(inv_proj, k) isa T
    end
    @test inv_proj.div_A_error < tol_div
    @test inv_proj.div_E_perp_error < tol_div
    @test inv_proj.max_orthonormality_error < tol_exact
    @test inv_proj.energy ===
          inv_proj.energy_kinetic_x + inv_proj.energy_kinetic_y +
          inv_proj.energy_E_long + inv_proj.energy_E_perp + inv_proj.energy_B

    # Verify independent Leray projection on A alone and E_perp alone
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    Ax_long = T[T(0.4) * cos(kx0 * (x - ax)) for x in basis.x, y in basis.y]
    Ay_zero = zeros(T, Nx, Ny)
    Ex_long = T[T(0.3) * sin(kx0 * (x - ax)) for x in basis.x, y in basis.y]
    Ey_zero = zeros(T, Nx, Ny)
    f0 = _oblique_em_f0(T, Lx, Ly)

    st_proj_A = CoadjointMaxwellState2D(basis, f0, Ax_long, Ay_zero, Ay_zero, Ey_zero;
        q, rmax = 4, project_coulomb = true)
    @test coadjoint_maxwell_invariants(st_proj_A).div_A_error < tol_div
    st_noproj_A = CoadjointMaxwellState2D(basis, f0, Ax_long, Ay_zero, Ay_zero, Ey_zero;
        q, rmax = 4, project_coulomb = false)
    @test coadjoint_maxwell_invariants(st_noproj_A).div_A_error > T(0.1)

    st_proj_E = CoadjointMaxwellState2D(basis, f0, Ay_zero, Ay_zero, Ex_long, Ey_zero;
        q, rmax = 4, project_coulomb = true)
    @test coadjoint_maxwell_invariants(st_proj_E).div_E_perp_error < tol_div
    st_noproj_E = CoadjointMaxwellState2D(basis, f0, Ay_zero, Ay_zero, Ex_long, Ey_zero;
        q, rmax = 4, project_coulomb = false)
    @test coadjoint_maxwell_invariants(st_noproj_E).div_E_perp_error > T(0.1)

    # The Leray projection removes the x-Nyquist mode of Ax and Ex_perp and the y-Nyquist mode of
    # Ay and Ey_perp, which the Nyquist-zeroed first derivative cannot see, and the step keeps
    # them at zero: a Nyquist mode of amplitude 0.17 to 0.3 enters each field below
    sgn_x = T[isodd(i) ? one(T) : -one(T) for i in 1:Nx]
    sgn_y = T[isodd(j) ? one(T) : -one(T) for j in 1:Ny]
    nyq_x(F) = maximum(abs(sum(sgn_x[i] * F[i, j] for i in 1:Nx)) / Nx for j in 1:Ny)
    nyq_y(F) = maximum(abs(sum(sgn_y[j] * F[i, j] for j in 1:Ny)) / Ny for i in 1:Nx)
    Ax_n = T[T(0.05) * cos(ky0 * (y - ay)) + T(0.3) * sgn_x[i] * cos(ky0 * (y - ay))
             for (i, x) in enumerate(basis.x), y in basis.y]
    Ay_n = T[-T(0.06) * sin(kx0 * (x - ax)) + T(0.25) * sgn_y[j] * cos(kx0 * (x - ax))
             for x in basis.x, (j, y) in enumerate(basis.y)]
    Ex_n = T[T(0.04) * sin(ky0 * (y - ay)) + T(0.2) * sgn_x[i] * sin(ky0 * (y - ay))
             for (i, x) in enumerate(basis.x), y in basis.y]
    Ey_n = T[T(0.03) * cos(kx0 * (x - ax)) - T(0.22) * sgn_y[j] * sin(kx0 * (x - ax))
             for x in basis.x, (j, y) in enumerate(basis.y)]
    @test nyq_x(Ax_n) > T(0.29) && nyq_x(Ex_n) > T(0.17)
    @test nyq_y(Ay_n) > T(0.24) && nyq_y(Ey_n) > T(0.21)
    # FFT round-off of the fields, whose largest entry is below 0.4
    tol_nyq = 64 * eps(T)
    for order in (2, 4), diamagnetic in (true, false)

        st_n = CoadjointMaxwellState2D(basis, f0, Ax_n, Ay_n, Ex_n, Ey_n;
            q, rmax = 6, project_coulomb = true)
        @test eltype(st_n) === T && st_n.Ax isa Matrix{T} && st_n.Ey_perp isa Matrix{T}
        @test nyq_x(st_n.Ax) < tol_nyq
        @test nyq_x(st_n.Ex_perp) < tol_nyq
        @test nyq_y(st_n.Ay) < tol_nyq
        @test nyq_y(st_n.Ey_perp) < tol_nyq
        # The other modes stay: the y-mode of Ax and the x-mode of Ay
        @test maximum(abs, st_n.Ax) > T(0.04) && maximum(abs, st_n.Ay) > T(0.05)
        ws_n = CoadjointMaxwellWorkspace(st_n)
        method_n = CoadjointMaxwellSplitting(order; diamagnetic)
        for _ in 1:3
            coadjoint_maxwell_step!(st_n, method_n, ws_n, T(0.1))
        end
        @test nyq_x(st_n.Ax) < tol_nyq
        @test nyq_x(st_n.Ex_perp) < tol_nyq
        @test nyq_y(st_n.Ay) < tol_nyq
        @test nyq_y(st_n.Ey_perp) < tol_nyq
    end
    # The current of each axis substep goes through the same projection: a current along the
    # axis that holds a Nyquist mode of that axis leaves no Nyquist mode in E_perp
    Z_cur = zeros(T, Nx, Ny)
    st_cur = CoadjointMaxwellState2D(
        basis, st_proj.U, st_proj.Λ, Z_cur, Z_cur, Z_cur, Z_cur; q)
    ws_cur = CoadjointMaxwellWorkspace(st_cur)
    for (axis, cur, fld) in ((1, Ax_n, :Ex_perp), (2, Ay_n, :Ey_perp))
        fill!(st_cur.Ex_perp, zero(T))
        fill!(st_cur.Ey_perp, zero(T))
        fill!(VlasovMethods._axis_current(ws_cur.data, Val(1)), zero(T))
        fill!(VlasovMethods._axis_current(ws_cur.data, Val(2)), zero(T))
        VlasovMethods._axis_current(ws_cur.data, Val(axis)) .= cur
        VlasovMethods._maxwell_apply_leray!(st_cur, ws_cur.data)
        @test st_cur.Ex_perp isa Matrix{T} && st_cur.Ey_perp isa Matrix{T}
        @test nyq_x(st_cur.Ex_perp) < tol_nyq && nyq_y(st_cur.Ey_perp) < tol_nyq
        @test maximum(abs, getfield(st_cur, fld)) > T(0.03)
    end

    # Extreme aspect ratio, small-k, and large-k oblique modes in 2D on-the-fly Leray projection
    Lx_ext = T === Float32 ? 1.0f20 : 1.0e154
    amp_ext = T === Float32 ? 1.0f18 : 1.0e156
    b_ext = CoadjointFourierBasis2D(
        (zero(T), Lx_ext), (zero(T), one(T)), 4, 4; hbar = one(T))
    Ax_ext = T[amp_ext * sin(T(2) * T(π) * x / Lx_ext) for x in b_ext.x, y in b_ext.y]
    Ay_ext = T[amp_ext * cos(T(2) * T(π) * y) for x in b_ext.x, y in b_ext.y]
    Z_ext = zeros(T, 4, 4)
    U_ext = fill(Complex{T}(inv(T(4))), 4, 4, 1)
    st_lext = CoadjointMaxwellState2D(
        b_ext, U_ext, T[one(T)], Z_ext, Z_ext, Z_ext, Z_ext; q = -one(T))
    ws_lext = CoadjointMaxwellWorkspace(st_lext)
    VlasovMethods._axis_current(ws_lext.data, Val(1)) .= Ax_ext
    VlasovMethods._axis_current(ws_lext.data, Val(2)) .= Ay_ext
    VlasovMethods._maxwell_apply_leray!(st_lext, ws_lext.data)
    @test eltype(st_lext.Ex_perp) === T && eltype(st_lext.Ey_perp) === T
    @test all(isfinite, st_lext.Ex_perp) && all(isfinite, st_lext.Ey_perp)
    @test maximum(abs, st_lext.Ex_perp) / amp_ext < tol_div
    @test maximum(abs, st_lext.Ey_perp) / amp_ext < tol_div

    for L_scale in (T === Float32 ? (1.0f18, 1.0f-17) : (1.0e152, 1.0e-152))
        b_ob = CoadjointFourierBasis2D(
            (zero(T), L_scale), (zero(T), T(1.5) * L_scale), 4, 4; hbar = one(T))
        kxo, kyo = T(2) * T(π) / L_scale, T(2) * T(π) / (T(1.5) * L_scale)
        kno = hypot(kxo, kyo)
        uxo, uyo = kxo / kno, kyo / kno
        Jx_t = T[amp_ext * uyo * cos(kxo * x + kyo * y) for x in b_ob.x, y in b_ob.y]
        Jy_t = T[-amp_ext * uxo * cos(kxo * x + kyo * y) for x in b_ob.x, y in b_ob.y]
        Jx_l = T[amp_ext * uxo * sin(kxo * x + kyo * y) for x in b_ob.x, y in b_ob.y]
        Jy_l = T[amp_ext * uyo * sin(kxo * x + kyo * y) for x in b_ob.x, y in b_ob.y]
        st_ob = CoadjointMaxwellState2D(
            b_ob, U_ext, T[one(T)], Z_ext, Z_ext, Z_ext, Z_ext; q = -one(T))
        ws_ob = CoadjointMaxwellWorkspace(st_ob)
        VlasovMethods._axis_current(ws_ob.data, Val(1)) .= Jx_t .+ Jx_l
        VlasovMethods._axis_current(ws_ob.data, Val(2)) .= Jy_t .+ Jy_l
        VlasovMethods._maxwell_apply_leray!(st_ob, ws_ob.data)
        @test eltype(st_ob.Ex_perp) === T && eltype(st_ob.Ey_perp) === T
        @test all(isfinite, st_ob.Ex_perp) && all(isfinite, st_ob.Ey_perp)
        @test maximum(abs, st_ob.Ex_perp .+ Jx_t) / amp_ext < tol_div
        @test maximum(abs, st_ob.Ey_perp .+ Jy_t) / amp_ext < tol_div
    end

    # Subnormal kd2 regime in 2D _leray_kn: valid basis where kx^2 + ky^2 < floatmin(T), plus
    # deeply subnormal and underflowing k tuples where sqrt(kd2) loses precision vs hypot
    L_sub = T === Float32 ? 1.15f20 : 8.4e154
    b_sub = CoadjointFourierBasis2D(
        (zero(T), L_sub), (zero(T), L_sub), 4, 4; hbar = L_sub)
    kx_sub, ky_sub = b_sub.kx_d1[2], b_sub.ky_d1[2]
    @test zero(T) < kx_sub * kx_sub + ky_sub * ky_sub < floatmin(T)
    kn_sub = hypot(kx_sub, ky_sub)
    ux_sub, uy_sub = kx_sub / kn_sub, ky_sub / kn_sub
    Jx_sub_t = T[uy_sub * cos(kx_sub * x + ky_sub * y) for x in b_sub.x, y in b_sub.y]
    Jy_sub_t = T[-ux_sub * cos(kx_sub * x + ky_sub * y) for x in b_sub.x, y in b_sub.y]
    Jx_sub_l = T[ux_sub * sin(kx_sub * x + ky_sub * y) for x in b_sub.x, y in b_sub.y]
    Jy_sub_l = T[uy_sub * sin(kx_sub * x + ky_sub * y) for x in b_sub.x, y in b_sub.y]
    st_sub = CoadjointMaxwellState2D(
        b_sub, U_ext, T[one(T)], Z_ext, Z_ext, Z_ext, Z_ext; q = -one(T))
    ws_sub = CoadjointMaxwellWorkspace(st_sub)
    VlasovMethods._axis_current(ws_sub.data, Val(1)) .= Jx_sub_t .+ Jx_sub_l
    VlasovMethods._axis_current(ws_sub.data, Val(2)) .= Jy_sub_t .+ Jy_sub_l
    VlasovMethods._maxwell_apply_leray!(st_sub, ws_sub.data)
    @test eltype(st_sub.Ex_perp) === T && eltype(st_sub.Ey_perp) === T
    @test maximum(abs, st_sub.Ex_perp .+ Jx_sub_t) < 8 * eps(T)
    @test maximum(abs, st_sub.Ey_perp .+ Jy_sub_t) < 8 * eps(T)
    for k_sub in (
        T === Float32 ? (1.0f-22, 2.0f-22) : (1.0e-160, 2.0e-160),
        T === Float32 ? (1.0f-25, 2.0f-25) : (1.0e-170, 2.0e-170))
        kn_got = VlasovMethods._leray_kn(b_sub, CartesianIndex(2, 2), k_sub)
        @test kn_got isa T
        @test isapprox(kn_got, hypot(k_sub[1], k_sub[2]); rtol = 8 * eps(T))
    end
    @test VlasovMethods._leray_kn(b_sub, CartesianIndex(1, 1), (zero(T), zero(T))) ===
          zero(T)

    # Matrix vs callable agreement & view/mixed-type acceptance
    Ax_m = T[T(0.05) * cos(ky0 * (y - ay)) for x in basis.x, y in basis.y]
    Ay_m = T[-T(0.06) * sin(kx0 * (x - ax)) for x in basis.x, y in basis.y]
    Ex_m = T[T(0.04) * sin(ky0 * (y - ay)) for x in basis.x, y in basis.y]
    Ey_m = T[T(0.03) * cos(kx0 * (x - ax)) for x in basis.x, y in basis.y]
    st_mat = CoadjointMaxwellState2D(basis, f0, view(Ax_m, :, :), Float64.(Ay_m),
        Ex_m, Ey_m; q, rmax = 6, project_coulomb = true)
    st_cal = CoadjointMaxwellState2D(basis, f0,
        (x, y) -> T(0.05) * cos(ky0 * (T(y) - ay)),
        (x, y) -> -T(0.06) * sin(kx0 * (T(x) - ax)),
        (x, y) -> T(0.04) * sin(ky0 * (T(y) - ay)),
        (x, y) -> T(0.03) * cos(kx0 * (T(x) - ax));
        q, rmax = 6, project_coulomb = true)
    @test isapprox(st_mat.Ax, st_cal.Ax; rtol = 8 * eps(T), atol = 8 * eps(T))
    @test isapprox(st_mat.Ay, st_cal.Ay; rtol = 8 * eps(T), atol = 8 * eps(T))
    @test isapprox(st_mat.Ex_perp, st_cal.Ex_perp; rtol = 8 * eps(T), atol = 8 * eps(T))
    @test isapprox(st_mat.Ey_perp, st_cal.Ey_perp; rtol = 8 * eps(T), atol = 8 * eps(T))
    @test isapprox(st_mat.Λ, st_cal.Λ; rtol = 64 * eps(T))

    # 2. Fields readout, copy isolation, and exact derivatives
    fields = @inferred coadjoint_maxwell_fields(st_mat)
    for k in (:n, :ϕ, :Ex, :Ey, :Bz, :Ax, :Ay, :Ex_perp, :Ey_perp)
        arr = getfield(fields, k)
        @test arr isa Matrix{T}
        @test size(arr) == (Nx, Ny)
    end
    Bz_exact = T[-T(0.06) * kx0 * cos(kx0 * (x - ax)) +
                 T(0.05) * ky0 * sin(ky0 * (y - ay)) for x in basis.x, y in basis.y]
    @test isapprox(fields.Bz, Bz_exact; rtol = tol_exact, atol = tol_exact)
    # Exact independent checks for n, ϕ (Poisson -Δϕ = q(n - n_bar)), and E = -∇ϕ + E_perp
    inv_hxhy = inv(basis.hx * basis.hy)
    n_exact = T[inv_hxhy *
                sum(st_mat.Λ[a] * abs2(st_mat.U[i, j, a]) for a in 1:size(st_mat, 3))
                for i in 1:Nx, j in 1:Ny]
    n_bar_ind = sum(n_exact) / T(Nx * Ny)
    @test maximum(abs, n_exact) > zero(T)
    @test maximum(abs, n_exact .- n_bar_ind) > T(1e-3)
    @test isapprox(fields.n, n_exact; rtol = tol_exact, atol = tol_exact)

    ϕ_hat_ind = _dft2(fields.ϕ)
    @test abs(sum(fields.ϕ)) < tol_exact * max(one(T), maximum(abs, fields.ϕ))
    @test maximum(abs, fields.ϕ) > T(1e-3)
    neg_lap_ϕ = real.(_idft2(basis.k2 .* ϕ_hat_ind))
    # The Poisson solve gives the Nyquist modes of the charge no potential
    n_hat_ind = _dft2(fields.n .- n_bar_ind)
    n_hat_ind[Nx ÷ 2 + 1, :] .= 0
    n_hat_ind[:, Ny ÷ 2 + 1] .= 0
    @test isapprox(neg_lap_ϕ, q .* real.(_idft2(n_hat_ind)); rtol = tol_exact, atol = tol_exact)

    Ex_long_ind = real.(_idft2((-im .* basis.kx_d1) .* ϕ_hat_ind))
    Ey_long_ind = real.(_idft2((-im .* transpose(basis.ky_d1)) .* ϕ_hat_ind))
    @test maximum(abs, Ex_long_ind) > T(1e-3)
    @test maximum(abs, Ey_long_ind) > T(1e-3)
    @test maximum(abs, fields.Ex_perp) > T(1e-3)
    @test maximum(abs, fields.Ey_perp) > T(1e-3)
    @test isapprox(fields.Ex, Ex_long_ind .+ fields.Ex_perp; rtol = tol_exact, atol = tol_exact)
    @test isapprox(fields.Ey, Ey_long_ind .+ fields.Ey_perp; rtol = tol_exact, atol = tol_exact)
    # Mutating returned fields does not alias st_mat
    Ax_orig = copy(st_mat.Ax)
    Ay_orig = copy(st_mat.Ay)
    Ex_orig = copy(st_mat.Ex_perp)
    Ey_orig = copy(st_mat.Ey_perp)
    fields.Ax .= T(99)
    fields.Ay .= T(99)
    fields.Ex_perp .= T(99)
    fields.Ey_perp .= T(99)
    @test st_mat.Ax == Ax_orig
    @test st_mat.Ay == Ay_orig
    @test st_mat.Ex_perp == Ex_orig
    @test st_mat.Ey_perp == Ey_orig

    # Direct constructor copy isolation
    U_in = copy(st_mat.U)
    Λ_in = copy(st_mat.Λ)
    Ax_in = copy(st_mat.Ax)
    Ay_in = copy(st_mat.Ay)
    Ex_in = copy(st_mat.Ex_perp)
    Ey_in = copy(st_mat.Ey_perp)
    st_dir = CoadjointMaxwellState2D(basis, U_in, Λ_in, Ax_in, Ay_in, Ex_in, Ey_in; q)
    U_in .= zero(Complex{T})
    Λ_in .= zero(T)
    Ax_in .= T(7)
    Ay_in .= T(8)
    Ex_in .= T(9)
    Ey_in .= T(10)
    @test st_dir.U == st_mat.U
    @test st_dir.Λ == st_mat.Λ
    @test st_dir.Ax == st_mat.Ax
    @test st_dir.Ay == st_mat.Ay
    @test st_dir.Ex_perp == st_mat.Ex_perp
    @test st_dir.Ey_perp == st_mat.Ey_perp

    # 3. Exact 48π^4 ħ^4 cubic Casimir and 8π^2 ħ^2 purity Casimir vs BigFloat + Float32 scaling
    U_mat = reshape(st_mat.U, Nx * Ny, size(st_mat.U, 3))
    G_big = Matrix{Complex{BigFloat}}(U_mat)' * Matrix{Complex{BigFloat}}(U_mat)
    M_big = G_big * Diagonal(BigFloat.(st_mat.Λ))
    hb_big = BigFloat(hbar)
    c2_ref = T(real(tr(M_big * M_big)) / (8 * big(π)^2 * hb_big^2))
    c3_ref = T(real(tr(M_big * M_big * M_big)) / (48 * big(π)^4 * hb_big^4))
    inv_mat = coadjoint_maxwell_invariants(st_mat)
    @test isapprox(inv_mat.purity_casimir, c2_ref; rtol = tol_exact)
    @test isapprox(inv_mat.cubic_casimir, c3_ref; rtol = tol_exact)

    # 4. Nyquist-mode energy_B uses full basis.k2 even when Bz == 0
    nx_nyq = Nx ÷ 2 + 1
    ny_nyq = Ny ÷ 2 + 1
    Ax_nyq = T[T(0.5) * (isodd(i) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny]
    Ay_nyq = T[T(0.3) * (isodd(j) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny]
    U_unit = zeros(Complex{T}, Nx, Ny, 1)
    U_unit[1, 1, 1] = one(Complex{T})
    st_nyq = CoadjointMaxwellState2D(basis, U_unit, T[zero(T)], Ax_nyq, Ay_nyq,
        zeros(T, Nx, Ny), zeros(T, Nx, Ny); q)
    f_nyq = coadjoint_maxwell_fields(st_nyq)
    @test maximum(abs, f_nyq.Bz) < tol_exact
    inv_nyq = coadjoint_maxwell_invariants(st_nyq)
    expected_EB = T(0.5) * Lx * Ly *
                  (basis.k2[nx_nyq, 1] * T(0.5)^2 + basis.k2[1, ny_nyq] * T(0.3)^2)
    @test isapprox(inv_nyq.energy_B, expected_EB; rtol = tol_exact)

    # 5. Translated-grid invariance (index-based cispi phases)
    shift_x, shift_y = T(100.0), T(-75.0)
    b_unshifted = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    b_shifted = CoadjointFourierBasis2D(
        (shift_x, shift_x + Lx), (shift_y, shift_y + Ly), Nx, Ny; hbar)
    st_u = _make_maxwell_2d_state(b_unshifted; q, rmax = 6)
    st_s = _make_maxwell_2d_state(b_shifted; q, rmax = 6)
    inv_u = coadjoint_maxwell_invariants(st_u)
    inv_s = coadjoint_maxwell_invariants(st_s)
    @test isapprox(inv_u.mass, inv_s.mass; rtol = tol_exact)
    @test isapprox(inv_u.energy_kinetic_x, inv_s.energy_kinetic_x; rtol = tol_exact)
    @test isapprox(inv_u.energy_kinetic_y, inv_s.energy_kinetic_y; rtol = tol_exact)
    @test isapprox(inv_u.energy_E_long, inv_s.energy_E_long; rtol = tol_exact)
    @test isapprox(inv_u.energy_B, inv_s.energy_B; rtol = tol_exact)
    @test isapprox(inv_u.purity_casimir, inv_s.purity_casimir; rtol = tol_exact)
    @test isapprox(inv_u.cubic_casimir, inv_s.cubic_casimir; rtol = tol_exact)

    # 6. Consistency with CoadjointOrbitDistribution2D at A = E_perp = 0
    d_vp = CoadjointOrbitDistribution2D(basis, f0; q, rmax = 8, rtol = T(1e-10))
    st_vp = CoadjointMaxwellState2D(basis, f0, zeros(T, Nx, Ny), zeros(T, Nx, Ny),
        zeros(T, Nx, Ny), zeros(T, Nx, Ny); q, rmax = 8, rtol = T(1e-10))
    inv_vp = coadjoint_invariants(d_vp)
    inv_vm0 = coadjoint_maxwell_invariants(st_vp)
    @test isapprox(inv_vm0.mass, inv_vp.mass; rtol = tol_exact)
    @test isapprox(inv_vm0.energy_kinetic_x + inv_vm0.energy_kinetic_y,
        inv_vp.energy_kinetic; rtol = tol_exact)
    @test isapprox(inv_vm0.energy_E_long, inv_vp.energy_potential; rtol = tol_exact)
    @test isapprox(inv_vm0.purity_casimir, inv_vp.purity_casimir; rtol = tol_exact)
    @test isapprox(inv_vm0.cubic_casimir, inv_vp.cubic_casimir; rtol = tol_exact)

    # 7. Canonical shift (vx = px - q Ax, vy = py - q Ay) & truncation / rescale_mass / zero f0
    st_zero = CoadjointMaxwellState2D(basis, (x, y, vx, vy) -> -one(T),
        zeros(T, Nx, Ny), zeros(T, Nx, Ny), zeros(T, Nx, Ny), zeros(T, Nx, Ny); q)
    @test size(st_zero) == (Nx, Ny, 1)
    @test st_zero.Λ == T[zero(T)]
    @test coadjoint_maxwell_invariants(st_zero).max_orthonormality_error == zero(T)

    st_full = CoadjointMaxwellState2D(basis, f0, zeros(T, Nx, Ny), zeros(T, Nx, Ny),
        zeros(T, Nx, Ny), zeros(T, Nx, Ny); q, rmax = Nx * Ny, rtol = zero(T))
    st_tr_rescaled = CoadjointMaxwellState2D(basis, f0, zeros(T, Nx, Ny), zeros(T, Nx, Ny),
        zeros(T, Nx, Ny), zeros(T, Nx, Ny); q, rmax = 2, rtol = zero(T), rescale_mass = true)
    st_tr_unscaled = CoadjointMaxwellState2D(basis, f0, zeros(T, Nx, Ny), zeros(T, Nx, Ny),
        zeros(T, Nx, Ny), zeros(T, Nx, Ny); q, rmax = 2, rtol = zero(T), rescale_mass = false)
    @test size(st_tr_rescaled, 3) == 2
    @test isapprox(coadjoint_maxwell_invariants(st_tr_rescaled).mass,
        coadjoint_maxwell_invariants(st_full).mass; rtol = tol_exact)
    @test coadjoint_maxwell_invariants(st_tr_unscaled).mass <
          coadjoint_maxwell_invariants(st_full).mass

    # Constant shift A = (Ax0, Ay0) shifts canonical momentum by q * A so kinetic energy matches A = 0
    Ax_const = fill(T(0.25), Nx, Ny)
    Ay_const = fill(T(-0.3), Nx, Ny)
    f_unif = (x, y, vx, vy) -> exp(-T(0.5) * (T(vx)^2 + T(vy)^2)) / (T(2) * T(π))
    st_a0 = CoadjointMaxwellState2D(basis, f_unif, zeros(T, Nx, Ny), zeros(T, Nx, Ny),
        zeros(T, Nx, Ny), zeros(T, Nx, Ny); q, rmax = Nx * Ny, rtol = zero(T))
    st_ac = CoadjointMaxwellState2D(basis, f_unif, Ax_const, Ay_const,
        zeros(T, Nx, Ny), zeros(T, Nx, Ny); q, rmax = Nx * Ny, rtol = zero(T))
    inv_ac = coadjoint_maxwell_invariants(st_ac)
    inv_a0 = coadjoint_maxwell_invariants(st_a0)
    @test inv_ac.energy_kinetic_x isa T && inv_ac.energy_kinetic_y isa T
    # Tolerance from the truncation error of the shift. The constructor samples f_unif at
    # v = p - q A on the window p = m Δ, m = -N/2 … N/2 - 1, Δ = 2π ħ / L, and energy_kinetic_x
    # is the product of the x window sum of vx² f and the y window sum of f (energy_kinetic_y
    # likewise). The constant A shifts v by s = -q A, which changes each window sum by its
    # truncation: the two tails outside the window plus the aliasing of the infinite sum
    # (_lattice_shift_bound). With a for the v² factor and b for the other one,
    # |E(A) / E(0) - 1| ≤ a + b + a b, plus 64 eps(T) of round-off. On this fixture the bounds are
    # 2.5e-3 (x) and 1.4e-2 (y), where the measured changes are 1.4e-4 and 6.5e-3, both equal to
    # the window sums to round-off; an energy that dropped the shift would change by 0.12.
    g0(v) = exp(-v^2 / 2)
    g2(v) = v^2 * g0(v)
    ĝ0(ω) = sqrt(2π) * exp(-ω^2 / 2)
    ĝ2(ω) = (1 - ω^2) * ĝ0(ω)
    Δx = 2π * Float64(hbar) / Float64(Lx)
    Δy = 2π * Float64(hbar) / Float64(Ly)
    sx = -Float64(q) * Float64(Ax_const[1, 1])
    sy = -Float64(q) * Float64(Ay_const[1, 1])
    a2 = _lattice_shift_bound(g2, ĝ2, Nx, Δx, sx)
    a0 = _lattice_shift_bound(g0, ĝ0, Nx, Δx, sx)
    b2 = _lattice_shift_bound(g2, ĝ2, Ny, Δy, sy)
    b0 = _lattice_shift_bound(g0, ĝ0, Ny, Δy, sy)
    rtol_x = T(a2 + b0 + a2 * b0) + 64 * eps(T)
    rtol_y = T(a0 + b2 + a0 * b2) + 64 * eps(T)
    @test isapprox(inv_ac.energy_kinetic_x, inv_a0.energy_kinetic_x; rtol = rtol_x)
    @test isapprox(inv_ac.energy_kinetic_y, inv_a0.energy_kinetic_y; rtol = rtol_y)
end

@testset "CoadjointMaxwellState2D input validation and guards, $T" for T in (Float64, Float32)
    Nx, Ny = 6, 4
    basis = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(3π)), Nx, Ny; hbar = one(T))
    U = zeros(Complex{T}, Nx, Ny, 2)
    U[1, 1, 1] = one(Complex{T})
    U[2, 1, 2] = one(Complex{T})
    Λ = T[T(1.0), T(0.5)]
    Z = zeros(T, Nx, Ny)
    f0 = _oblique_em_f0(T, basis.Lx, basis.Ly)

    # 1-based indexing checks
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState2D(
        basis, OffsetArray(U, 0:(Nx - 1), 1:Ny, 1:2), Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState2D(
        basis, U, OffsetArray(Λ, 0:1), Z, Z, Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState2D(
        basis, U, Λ, OffsetArray(Z, 0:(Nx - 1), 1:Ny), Z, Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState2D(
        basis, U, Λ, Z, OffsetArray(Z, 0:(Nx - 1), 1:Ny), Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState2D(
        basis, U, Λ, Z, Z, OffsetArray(Z, 0:(Nx - 1), 1:Ny), Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState2D(
        basis, U, Λ, Z, Z, Z, OffsetArray(Z, 0:(Nx - 1), 1:Ny))

    # Shape checks -> DimensionMismatch
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState2D: U has spatial size" CoadjointMaxwellState2D(
        basis, zeros(Complex{T}, Nx + 1, Ny, 2), Λ, Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState2D: U has spatial size" CoadjointMaxwellState2D(
        basis, zeros(Complex{T}, Nx, Ny + 1, 2), Λ, Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState2D: Λ has length" CoadjointMaxwellState2D(
        basis, U, T[T(1.0)], Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState2D: Ax has size" CoadjointMaxwellState2D(
        basis, U, Λ, zeros(T, Nx + 1, Ny), Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState2D: Ay has size" CoadjointMaxwellState2D(
        basis, U, Λ, Z, zeros(T, Nx, Ny + 1), Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState2D: Ex_perp has size" CoadjointMaxwellState2D(
        basis, U, Λ, Z, Z, zeros(T, Nx + 1, Ny), Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState2D: Ey_perp has size" CoadjointMaxwellState2D(
        basis, U, Λ, Z, Z, Z, zeros(T, Nx, Ny + 1))

    # Rank bounds
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: rank R = 0" CoadjointMaxwellState2D(
        basis, zeros(Complex{T}, Nx, Ny, 0), T[], Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: rank R =" CoadjointMaxwellState2D(
        basis, zeros(Complex{T}, Nx, Ny, Nx * Ny + 1), ones(T, Nx * Ny + 1), Z, Z, Z, Z)

    # Invalid q
    for bad_q in (zero(T), -zero(T), T(NaN), T(Inf), -T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointMaxwellState2D: q must be" CoadjointMaxwellState2D(
            basis, U, Λ, Z, Z, Z, Z; q = bad_q)
    end

    # Concrete Bool / Complex{Bool} array rejection
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: U entries must be numeric, not Bool" CoadjointMaxwellState2D(
        basis, fill(true, Nx, Ny, 2), Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: U entries must be numeric, not Bool" CoadjointMaxwellState2D(
        basis, fill(Complex{Bool}(true, false), Nx, Ny, 2), Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Λ entries must be real numbers, not Bool" CoadjointMaxwellState2D(
        basis, U, Bool[true, false], Z, Z, Z, Z)
    Z_bool = fill(false, Nx, Ny)
    for (Ax_, Ay_, Ex_, Ey_, pat) in (
        (Z_bool,
        Z,
        Z,
        Z,
        r"^ArgumentError: CoadjointMaxwellState2D: Ax entries must be real numbers, not Bool"),
        (Z,
        Z_bool,
        Z,
        Z,
        r"^ArgumentError: CoadjointMaxwellState2D: Ay entries must be real numbers, not Bool"),
        (Z,
        Z,
        Z_bool,
        Z,
        r"^ArgumentError: CoadjointMaxwellState2D: Ex_perp entries must be real numbers, not Bool"),
        (Z,
        Z,
        Z,
        Z_bool,
        r"^ArgumentError: CoadjointMaxwellState2D: Ey_perp entries must be real numbers, not Bool"))
        @test_throws pat CoadjointMaxwellState2D(basis, U, Λ, Ax_, Ay_, Ex_, Ey_)
    end

    # Non-finite and negative entries
    U_nan = copy(U)
    U_nan[1, 1, 1] = Complex{T}(T(NaN), zero(T))
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: U contains non-finite" CoadjointMaxwellState2D(
        basis, U_nan, Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Λ contains non-finite" CoadjointMaxwellState2D(
        basis, U, T[T(Inf), one(T)], Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Λ entries must be non-negative" CoadjointMaxwellState2D(
        basis, U, T[T(-0.1), one(T)], Z, Z, Z, Z)
    Z_inf = copy(Z)
    Z_inf[1, 1] = T(Inf)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ax contains non-finite" CoadjointMaxwellState2D(
        basis, U, Λ, Z_inf, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ay contains non-finite" CoadjointMaxwellState2D(
        basis, U, Λ, Z, Z_inf, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ex_perp contains non-finite" CoadjointMaxwellState2D(
        basis, U, Λ, Z, Z, Z_inf, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ey_perp contains non-finite" CoadjointMaxwellState2D(
        basis, U, Λ, Z, Z, Z, Z_inf)

    # Kinetic constructor guards
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: rmax" CoadjointMaxwellState2D(
        basis, f0, Z, Z, Z, Z; rmax = 0)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: rmax" CoadjointMaxwellState2D(
        basis, f0, Z, Z, Z, Z; rmax = Nx * Ny + 1)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: rmax" CoadjointMaxwellState2D(
        basis, f0, Z, Z, Z, Z; rmax = true)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: rtol" CoadjointMaxwellState2D(
        basis, f0, Z, Z, Z, Z; rtol = -T(1e-3))
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: rtol" CoadjointMaxwellState2D(
        basis, f0, Z, Z, Z, Z; rtol = T(NaN))
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: rtol" CoadjointMaxwellState2D(
        basis, f0, Z, Z, Z, Z; rtol = true)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState2D: Ax_init must be a 2D matrix" CoadjointMaxwellState2D(
        basis, f0, zeros(T, Nx), Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ax_init must have real entries" CoadjointMaxwellState2D(
        basis, f0, zeros(Complex{T}, Nx, Ny), Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState2D: Ay_init has size" CoadjointMaxwellState2D(
        basis, f0, Z, zeros(T, Nx + 1, Ny), Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ex_perp_init must be an AbstractMatrix" CoadjointMaxwellState2D(
        basis, f0, Z, Z, "not_callable", Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ey_perp_init returned non-finite" CoadjointMaxwellState2D(
        basis, f0, Z, Z, Z, (x, y) -> T(NaN))
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState2D(
        basis, f0, OffsetArray(Z, 0:(Nx - 1), 1:Ny), Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ax_init contains non-finite" CoadjointMaxwellState2D(
        basis, f0, Z_inf, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ax_init entries must be real numbers, not Bool" CoadjointMaxwellState2D(
        basis, f0, Z_bool, Z, Z, Z)
    Z_real_bool = Real[zero(T) for _ in 1:Nx, _ in 1:Ny]
    Z_real_bool[Nx, Ny] = true
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ax_init entries must be real numbers, not Bool" CoadjointMaxwellState2D(
        basis, f0, Z_real_bool, Z, Z, Z)
    Z_real_ok = Real[zero(T) for _ in 1:Nx, _ in 1:Ny]
    @test CoadjointMaxwellState2D(basis, f0, Z_real_ok, Z, Z, Z; rmax = 2) isa
          CoadjointMaxwellState2D{T}
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ax_init returned non-real value" CoadjointMaxwellState2D(
        basis, f0, (x, y) -> true, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ax_init returned non-real value" CoadjointMaxwellState2D(
        basis, f0, (x, y) -> false, Z, Z, Z)

    # coadjoint_landau_maxwell_state reports its own caller name on invalid field inputs
    g2_ok(x, y) = one(T)
    F2_ok(E) = exp(-E)
    for (fields_bad, name) in (
        (("not_callable", Z, Z, Z), "Ax_init"),
        ((Z, "not_callable", Z, Z), "Ay_init"),
        ((Z, Z, "not_callable", Z), "Ex_perp_init"),
        ((Z, Z, Z, "not_callable"), "Ey_perp_init"),
        ((Z_real_bool, Z, Z, Z), "Ax_init"),
        (((x, y) -> true, Z, Z, Z), "Ax_init"))
        @test_throws Regex("^ArgumentError: coadjoint_landau_maxwell_state: $name ") coadjoint_landau_maxwell_state(
            basis, g2_ok, F2_ok, fields_bad...)
    end
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: f0 returned non-finite" CoadjointMaxwellState2D(
        basis, (x, y, vx, vy) -> T(Inf), Z, Z, Z, Z)
    if T === Float32
        @test_throws r"^ArgumentError: CoadjointMaxwellState2D: kinetic velocity" CoadjointMaxwellState2D(
            basis, f0, fill(Float32(1e30), Nx, Ny), Z, Z, Z;
            q = Float32(-1e20), project_coulomb = false)
        @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Coulomb-gauge Leray projection produced non-finite" CoadjointMaxwellState2D(
            basis, f0, fill(Float32(1e38), Nx, Ny), Z, Z, Z;
            q = -one(T), project_coulomb = true)
    end
    # Non-Bool non-real callable returns in f0 and field callables
    st_cx_zero = CoadjointMaxwellState2D(basis,
        (x, y, vx, vy) -> Complex{T}(f0(x, y, vx, vy), zero(T)),
        (x, y) -> Complex{T}(zero(T), zero(T)), Z, Z, Z; rmax = 2)
    @test st_cx_zero isa CoadjointMaxwellState2D{T}
    @test_throws r"^InexactError: " CoadjointMaxwellState2D(
        basis, (x, y, vx, vy) -> Complex{T}(one(T), one(T)), Z, Z, Z, Z)
    @test_throws r"^InexactError: " CoadjointMaxwellState2D(
        basis, f0, (x, y) -> Complex{T}(one(T), one(T)), Z, Z, Z)
    @test_throws r"^MethodError: Cannot `convert` an object of type Missing" CoadjointMaxwellState2D(
        basis, (x, y, vx, vy) -> missing, Z, Z, Z, Z)
    @test_throws r"^MethodError: Cannot `convert` an object of type Nothing" CoadjointMaxwellState2D(
        basis, (x, y, vx, vy) -> nothing, Z, Z, Z, Z)
    @test_throws r"^MethodError: Cannot `convert` an object of type Missing" CoadjointMaxwellState2D(
        basis, f0, (x, y) -> missing, Z, Z, Z)
    @test_throws r"^MethodError: Cannot `convert` an object of type Nothing" CoadjointMaxwellState2D(
        basis, f0, (x, y) -> nothing, Z, Z, Z)

    # The array fields are const: rebinding throws, in-place writes work
    st_ok = CoadjointMaxwellState2D(basis, U, Λ, Z, Z, Z, Z)
    st_c = _copy_maxwell_2d(st_ok)
    @test_throws r"^setfield!: const field \.U of type" (st_c.U = copy(st_c.U))
    @test_throws r"^setfield!: const field \.Λ of type" (st_c.Λ = copy(st_c.Λ))
    @test_throws r"^setfield!: const field \.Ax of type" (st_c.Ax = copy(st_c.Ax))
    @test_throws r"^setfield!: const field \.Ay of type" (st_c.Ay = copy(st_c.Ay))
    @test_throws r"^setfield!: const field \.Ex_perp of type" (st_c.Ex_perp = copy(st_c.Ex_perp))
    @test_throws r"^setfield!: const field \.Ey_perp of type" (st_c.Ey_perp = copy(st_c.Ey_perp))
    st_c.U .= st_c.U
    st_c.Λ .= st_c.Λ
    st_c.Ax .= st_c.Ax
    @test st_c.U == st_ok.U && st_c.Λ == st_ok.Λ && st_c.Ax == st_ok.Ax

    # A resized st.Λ throws on fields / invariants / workspace
    st_bad = _copy_maxwell_2d(st_ok)
    push!(st_bad.Λ, zero(T))
    pat = r"^DimensionMismatch: .*: st\.Λ has length"
    @test_throws pat coadjoint_maxwell_fields(st_bad)
    @test_throws pat coadjoint_maxwell_invariants(st_bad)
    @test_throws pat CoadjointMaxwellWorkspace(st_bad)
end

@testset "CoadjointMaxwellWorkspace compatibility, step guards, and zero allocations, $T" for T in (
    Float64, Float32)
    Nx, Ny = 8, 6
    basis = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(3π)), Nx, Ny; hbar = T(0.8))
    st = _make_maxwell_2d_state(basis; q = T(-1.2), rmax = 4)
    ws = CoadjointMaxwellWorkspace(st)
    method = CoadjointMaxwellSplitting(2)

    @test ws isa CoadjointMaxwellWorkspace{T, CoadjointFourierBasis2D{T}}
    @test isconcretetype(typeof(ws))
    @test all(f -> isconcretetype(fieldtype(typeof(ws), f)), fieldnames(typeof(ws)))
    @test ws.basis === st.basis
    @test ws.q === st.q
    @test ws.n_cols == size(st, 3)
    @test isempty(ws.p2_nodes)
    @test isempty(ws.p2_weights)
    @test isempty(ws.slice_ranges)

    # The basis parameter is bounded: the data-carrying constructor takes only a 2D or 3D basis
    @test_throws MethodError CoadjointMaxwellWorkspace([one(T), T(2)], -one(T), 5, nothing)
    @test_throws MethodError CoadjointMaxwellWorkspace(
        CoadjointFourierBasis((zero(T), T(4π)), 8; hbar = T(0.8)), -one(T), 5, nothing)

    # Basis + rank constructor (default and custom q, B0) and validation
    ws_def = CoadjointMaxwellWorkspace(basis, size(st, 3))
    @test ws_def isa CoadjointMaxwellWorkspace{T, CoadjointFourierBasis2D{T}}
    @test isconcretetype(typeof(ws_def))
    @test ws_def.basis === basis
    @test ws_def.q === -one(T)
    @test ws_def.n_cols == size(st, 3)
    @test ws_def.data.B0 === zero(T)

    ws_by_rank = CoadjointMaxwellWorkspace(basis, size(st, 3); q = st.q)
    @test ws_by_rank.q === st.q && ws_by_rank.n_cols == size(st, 3)
    st_a = _copy_maxwell_2d(st)
    st_b = _copy_maxwell_2d(st)
    coadjoint_maxwell_step!(st_a, method, ws, T(0.05))
    coadjoint_maxwell_step!(st_b, method, ws_by_rank, T(0.05))
    @test _matches_snapshot_2d(st_a, _snapshot_maxwell_2d(st_b))

    B0_ws = T(0.8)
    hbar_mag = coadjoint_magnetic_hbar(basis.Lx, basis.Ly, B0_ws, T(4), Nx * Ny; q = st.q)
    basis_mag = CoadjointFourierBasis2D(
        basis.x_domain, basis.y_domain, Nx, Ny; hbar = hbar_mag)
    ws_mag = CoadjointMaxwellWorkspace(basis_mag, 2; q = st.q, B0 = B0_ws)
    @test ws_mag isa CoadjointMaxwellWorkspace{T, CoadjointFourierBasis2D{T}}
    @test ws_mag.data.B0 === B0_ws && ws_mag.q === st.q && ws_mag.n_cols == 2

    for bad_r in (0, -1, Nx * Ny + 1, true, false)
        @test_throws r"^ArgumentError: CoadjointMaxwellWorkspace: rank must lie in " CoadjointMaxwellWorkspace(
            basis, bad_r)
    end
    for bad_q in (zero(T), T(NaN), T(Inf), true)
        @test_throws r"^ArgumentError: CoadjointMaxwellWorkspace: q" CoadjointMaxwellWorkspace(
            basis, 2; q = bad_q)
    end
    for bad_B0 in (T(NaN), T(Inf), true)
        @test_throws r"^ArgumentError: CoadjointMaxwellWorkspace: B0 must be " CoadjointMaxwellWorkspace(
            basis, 2; B0 = bad_B0)
    end
    @test_throws r"^ArgumentError: CoadjointMaxwellWorkspace: external magnetic field B0 = " CoadjointMaxwellWorkspace(
        basis, 2; B0 = T(0.123456))

    snap = _snapshot_maxwell_2d(st)

    # Cross-check 1D vs 2D workspace rejection in BOTH directions
    fb1 = CoadjointFourierBasis((zero(T), T(4π)), 8; hbar = T(0.8))
    sb1 = CoadjointSplineBasis((zero(T), T(4π)), 8, 3; hbar = T(0.8))
    f1d(x, v1, v2) = exp(-T(0.5) * (T(v1)^2 + T(v2)^2)) / (T(2) * T(π))
    st1f = CoadjointMaxwellState(
        fb1, f1d, (T(-2), T(2)), 2, x -> zero(T), x -> zero(T); rmax = 2)
    st1s = CoadjointMaxwellState(
        sb1, f1d, (T(-2), T(2)), 2, x -> zero(T), x -> zero(T); rmax = 2)
    ws1f = CoadjointMaxwellWorkspace(st1f)
    ws1s = CoadjointMaxwellWorkspace(st1s)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace basis kind" coadjoint_maxwell_step!(
        st, method, ws1f, T(0.1))
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace basis kind" coadjoint_maxwell_step!(
        st, method, ws1s, T(0.1))
    @test _matches_snapshot_2d(st, snap)

    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace basis kind" coadjoint_maxwell_step!(
        st1f, method, ws, T(0.1))
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace basis kind" coadjoint_maxwell_step!(
        st1s, method, ws, T(0.1))

    # Every 2D workspace mismatch check
    other_T = T === Float64 ? Float32 : Float64
    b_other_T = CoadjointFourierBasis2D(
        (zero(other_T), other_T(4π)), (zero(other_T), other_T(3π)), Nx, Ny; hbar = other_T(0.8))
    ws_other_T = CoadjointMaxwellWorkspace(
        _make_maxwell_2d_state(b_other_T; q = other_T(-1.2), rmax = 4))
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace element type" coadjoint_maxwell_step!(
        st, method, ws_other_T, T(0.1))

    # Wrong workspace data type (forged or cross-precision ws.data)
    ws_bad_data = CoadjointMaxwellWorkspace(basis, st.q, size(st, 3), nothing)
    ws_cross_data = CoadjointMaxwellWorkspace(basis, st.q, size(st, 3), ws_other_T.data)
    for (ws_bad, expected_label) in (
        (ws_bad_data, "(Nothing)"),
        (ws_cross_data, "(_MaxwellFourierNDWorkspaceData{2, $other_T})"))
        err = try
            coadjoint_maxwell_step!(st, method, ws_bad, T(0.1))
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test startswith(err.msg,
            "coadjoint_maxwell_step!: workspace data type $expected_label is incompatible")
        @test length(err.msg) < 200
    end

    b_other_N = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(3π)), Nx + 2, Ny; hbar = T(0.8))
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace grid size" coadjoint_maxwell_step!(
        st, method,
        CoadjointMaxwellWorkspace(_make_maxwell_2d_state(b_other_N; q = T(-1.2), rmax = 4)),
        T(0.1))

    b_other_x = CoadjointFourierBasis2D(
        (T(0.5), T(4π) + T(0.5)), (zero(T), T(3π)), Nx, Ny; hbar = T(0.8))
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace x_domain" coadjoint_maxwell_step!(
        st, method,
        CoadjointMaxwellWorkspace(_make_maxwell_2d_state(b_other_x; q = T(-1.2), rmax = 4)),
        T(0.1))

    b_other_y = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (T(0.5), T(3π) + T(0.5)), Nx, Ny; hbar = T(0.8))
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace y_domain" coadjoint_maxwell_step!(
        st, method,
        CoadjointMaxwellWorkspace(_make_maxwell_2d_state(b_other_y; q = T(-1.2), rmax = 4)),
        T(0.1))

    b_other_h = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(3π)), Nx, Ny; hbar = T(0.9))
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace hbar" coadjoint_maxwell_step!(
        st, method,
        CoadjointMaxwellWorkspace(_make_maxwell_2d_state(b_other_h; q = T(-1.2), rmax = 4)),
        T(0.1))

    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace charge q" coadjoint_maxwell_step!(
        st, method,
        CoadjointMaxwellWorkspace(_make_maxwell_2d_state(basis; q = T(-1.5), rmax = 4)),
        T(0.1))

    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace rank" coadjoint_maxwell_step!(
        st, method,
        CoadjointMaxwellWorkspace(_make_maxwell_2d_state(basis; q = T(-1.2), rmax = 2)),
        T(0.1))
    @test _matches_snapshot_2d(st, snap)

    # Invalid step τ and tol
    for bad_τ in (T(NaN), T(Inf), -T(Inf))
        @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_maxwell_step!(
            st, method, ws, bad_τ)
    end
    for bad_bool in (true, false)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: step τ must be a real number, got Bool" coadjoint_maxwell_step!(
            st, method, ws, bad_bool)
    end
    if T === Float32
        @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_maxwell_step!(
            st, method, ws, 1.0e300)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: tol must convert to a finite" coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(2; tol = 1.0e39), ws, T(0.1))
    end
    @test _matches_snapshot_2d(st, snap)

    # Non-finite state entries and negative Λ
    for (fld, idx, val, pat) in (
        (:U, (1, 1, 1), Complex{T}(T(NaN), zero(T)),
        r"^ArgumentError: coadjoint_maxwell_step!: st\.U contains non-finite"),
        (:Λ, (1,), T(Inf),
        r"^ArgumentError: coadjoint_maxwell_step!: st\.Λ contains non-finite"),
        (:Λ, (1,), -T(0.1),
        r"^ArgumentError: coadjoint_maxwell_step!: st\.Λ entries must be non-negative"),
        (:Ax, (1, 1), T(Inf),
        r"^ArgumentError: coadjoint_maxwell_step!: st\.Ax contains non-finite"),
        (:Ay, (1, 1), T(NaN),
        r"^ArgumentError: coadjoint_maxwell_step!: st\.Ay contains non-finite"),
        (:Ex_perp, (1, 1), -T(Inf),
        r"^ArgumentError: coadjoint_maxwell_step!: st\.Ex_perp contains non-finite"),
        (:Ey_perp, (1, 1), T(NaN),
        r"^ArgumentError: coadjoint_maxwell_step!: st\.Ey_perp contains non-finite"))
        st_b = _copy_maxwell_2d(st)
        getfield(st_b, fld)[idx...] = val
        @test_throws pat coadjoint_maxwell_step!(st_b, method, ws, T(0.1))
    end

    # Zero step returns st unchanged
    for (ord, dia) in Iterators.product((2, 4), (true, false)), z in (zero(T), -zero(T))

        ret = coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(ord; diamagnetic = dia), ws, z)
        @test ret === st
        @test _matches_snapshot_2d(st, snap)
    end

    # Hostile tiny steps stay finite and orthonormal
    for tiny_τ in (nextfloat(zero(T)), floatmin(T), eps(T))
        st_tiny = _copy_maxwell_2d(st)
        coadjoint_maxwell_step!(st_tiny, method, ws, tiny_τ)
        @test all(isfinite, st_tiny.U) && all(isfinite, st_tiny.Ax) &&
              all(isfinite, st_tiny.Ay) && all(isfinite, st_tiny.Ex_perp) &&
              all(isfinite, st_tiny.Ey_perp)
        @test coadjoint_maxwell_invariants(st_tiny).max_orthonormality_error <
              (T === Float64 ? 1e-12 : 1.0f-4)
    end

    # 3-argument convenience matches 4-argument form
    st_3 = _copy_maxwell_2d(st)
    st_4 = _copy_maxwell_2d(st)
    ret3 = coadjoint_maxwell_step!(st_3, CoadjointMaxwellSplitting(4), T(0.05))
    ret4 = coadjoint_maxwell_step!(st_4, CoadjointMaxwellSplitting(4), ws, T(0.05))
    @test ret3 === st_3
    @test ret4 === st_4
    @test isapprox(st_3.U, st_4.U; rtol = 8 * eps(T))
    @test isapprox(st_3.Ax, st_4.Ax; rtol = 8 * eps(T))
    @test isapprox(st_3.Ay, st_4.Ay; rtol = 8 * eps(T))
    @test isapprox(st_3.Ex_perp, st_4.Ex_perp; rtol = 8 * eps(T))
    @test isapprox(st_3.Ey_perp, st_4.Ey_perp; rtol = 8 * eps(T))

    # Zero-allocation warm step check at two grid sizes (skipped where a run forces --check-bounds=yes)
    if Base.JLOptions().check_bounds != 1
        @test min_allocated(collect, st.Λ) > 0
        for (ord, dia) in Iterators.product((2, 4), (true, false))
            m_a = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
            st_a = _copy_maxwell_2d(st)
            @test min_allocated(coadjoint_maxwell_step!, st_a, m_a, ws, T(0.05)) == 0
        end
        b_big = CoadjointFourierBasis2D(
            (zero(T), T(4π)), (zero(T), T(3π)), 16, 12; hbar = T(0.8))
        st_big = _make_maxwell_2d_state(b_big; q = T(-1.2), rmax = 4)
        ws_big = CoadjointMaxwellWorkspace(st_big)
        for (ord, dia) in Iterators.product((2, 4), (true, false))
            m_a = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
            st_a = _copy_maxwell_2d(st_big)
            @test min_allocated(coadjoint_maxwell_step!, st_a, m_a, ws_big, T(0.05)) == 0
        end
    end
end

@testset "Temporal convergence order (Float64)" begin
    Lx, Ly = 4π, 3π
    basis = CoadjointFourierBasis2D((0.0, Lx), (0.0, Ly), 8, 6; hbar = 0.85)
    st0 = _make_maxwell_2d_state(basis; q = -1.3, rmax = 8)
    ws = CoadjointMaxwellWorkspace(st0)
    H0 = coadjoint_maxwell_invariants(st0).energy
    U0 = copy(st0.U)
    T_final = 0.8

    # Cross-check diamagnetic = true and false converge to the same state
    st_dia = _copy_maxwell_2d(st0)
    st_nodia = _copy_maxwell_2d(st0)
    m4_d = CoadjointMaxwellSplitting(4; diamagnetic = true)
    m4_n = CoadjointMaxwellSplitting(4; diamagnetic = false)
    for _ in 1:32
        coadjoint_maxwell_step!(st_dia, m4_d, ws, T_final / 32)
        coadjoint_maxwell_step!(st_nodia, m4_n, ws, T_final / 32)
    end
    @test norm(st_dia.U - st_nodia.U) / norm(st_dia.U) < 1e-6
    @test norm(st_dia.Ax - st_nodia.Ax) / norm(st_dia.Ax) < 1e-6
    @test norm(st_dia.Ay - st_nodia.Ay) / norm(st_dia.Ay) < 1e-6
    @test norm(st_dia.Ex_perp - st_nodia.Ex_perp) / norm(st_dia.Ex_perp) < 1e-6
    @test norm(st_dia.Ey_perp - st_nodia.Ey_perp) / norm(st_dia.Ey_perp) < 1e-6

    for dia in (true, false)
        m2 = CoadjointMaxwellSplitting(2; diamagnetic = dia)
        dH2 = Float64[]
        for ns in (8, 16, 32)
            st = _copy_maxwell_2d(st0)
            dt = T_final / ns
            mx_dH = 0.0
            for _ in 1:ns
                coadjoint_maxwell_step!(st, m2, ws, dt)
                mx_dH = max(mx_dH, abs(coadjoint_maxwell_invariants(st).energy - H0) /
                                   abs(H0))
            end
            @test norm(st.U - U0) > 1e-2
            push!(dH2, mx_dH)
        end
        p2_a = log2(dH2[1] / dH2[2])
        p2_b = log2(dH2[2] / dH2[3])
        @test 1.85 <= p2_a <= 2.15
        @test 1.85 <= p2_b <= 2.15

        m4 = CoadjointMaxwellSplitting(4; diamagnetic = dia)
        dH4 = Float64[]
        for ns in (4, 8, 16)
            st = _copy_maxwell_2d(st0)
            dt = T_final / ns
            mx_dH = 0.0
            for _ in 1:ns
                coadjoint_maxwell_step!(st, m4, ws, dt)
                mx_dH = max(mx_dH, abs(coadjoint_maxwell_invariants(st).energy - H0) /
                                   abs(H0))
            end
            @test norm(st.U - U0) > 1e-2
            push!(dH4, mx_dH)
        end
        p4_a = log2(dH4[1] / dH4[2])
        p4_b = log2(dH4[2] / dH4[3])
        @test 3.75 <= p4_a <= 4.25
        @test 3.75 <= p4_b <= 4.25
    end
end

@testset "Conservation, reversibility, Nyquist H_EM, dynamic ωp2, and CFL-free stability, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    Nx, Ny = 8, 6
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar = T(0.9))
    st0 = _make_maxwell_2d_state(basis; q = T(-1.3), rmax = 6)
    ws = CoadjointMaxwellWorkspace(st0)
    inv0 = coadjoint_maxwell_invariants(st0)
    tol_rev = T === Float64 ? 1e-12 : 1.0f-4
    tol_cons = T === Float64 ? 1e-12 : 1.0f-4

    # 1. Exact time-reversibility and multi-step conservation across all (order, diamagnetic)
    for (ord, dia) in Iterators.product((2, 4), (true, false))
        method = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
        st = _copy_maxwell_2d(st0)
        dt = T(0.15)
        coadjoint_maxwell_step!(st, method, ws, dt)
        # Ensure all fields actually moved
        @test norm(st.U - st0.U) > T(1e-3)
        @test norm(st.Ax - st0.Ax) > T(1e-4)
        @test norm(st.Ay - st0.Ay) > T(1e-4)
        @test norm(st.Ex_perp - st0.Ex_perp) > T(1e-4)
        @test norm(st.Ey_perp - st0.Ey_perp) > T(1e-4)

        # Check multi-step conservation (including div_E_perp_error)
        for _ in 1:4
            coadjoint_maxwell_step!(st, method, ws, dt)
        end
        inv_m = coadjoint_maxwell_invariants(st)
        e_scale = max(maximum(abs, st.Ex_perp), maximum(abs, st.Ey_perp), one(T))
        a_scale = max(maximum(abs, st.Ax), maximum(abs, st.Ay), one(T))
        @test abs(inv_m.mass - inv0.mass) / inv0.mass < tol_cons
        @test abs(inv_m.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir <
              tol_cons
        @test abs(inv_m.cubic_casimir - inv0.cubic_casimir) / inv0.cubic_casimir < tol_cons
        @test inv_m.div_A_error / a_scale < tol_cons
        @test inv_m.div_E_perp_error / e_scale < tol_cons
        @test inv_m.max_orthonormality_error < tol_cons

        # Time-reversibility: +dt then -dt
        st_rev = _copy_maxwell_2d(st0)
        coadjoint_maxwell_step!(st_rev, method, ws, dt)
        coadjoint_maxwell_step!(st_rev, method, ws, -dt)
        @test norm(st_rev.U - st0.U) / norm(st0.U) < tol_rev
        @test norm(st_rev.Ax - st0.Ax) / max(norm(st0.Ax), one(T)) < tol_rev
        @test norm(st_rev.Ay - st0.Ay) / max(norm(st0.Ay), one(T)) < tol_rev
        @test norm(st_rev.Ex_perp - st0.Ex_perp) / max(norm(st0.Ex_perp), one(T)) < tol_rev
        @test norm(st_rev.Ey_perp - st0.Ey_perp) / max(norm(st0.Ey_perp), one(T)) < tol_rev
    end

    # 2. Nyquist-mode H_EM rotation and energy conservation
    nx_nyq = Nx ÷ 2 + 1
    ny_nyq = Ny ÷ 2 + 1
    Ax_nyq = T[T(0.4) * (isodd(i) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny]
    Ay_nyq = T[T(0.3) * (isodd(j) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny]
    Ex_nyq = T[T(0.2) * (isodd(i) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny]
    Ey_nyq = T[-T(0.15) * (isodd(j) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny]
    U_unit = zeros(Complex{T}, Nx, Ny, 1)
    U_unit[1, 1, 1] = one(Complex{T})
    st_nyq = CoadjointMaxwellState2D(
        basis, U_unit, T[zero(T)], Ax_nyq, Ay_nyq, Ex_nyq, Ey_nyq; q = -one(T))
    ws_nyq = CoadjointMaxwellWorkspace(st_nyq)
    inv_nyq0 = coadjoint_maxwell_invariants(st_nyq)
    dt_nyq = T(0.35)
    coadjoint_maxwell_step!(st_nyq, CoadjointMaxwellSplitting(2; diamagnetic = false), ws_nyq, dt_nyq)
    inv_nyq1 = coadjoint_maxwell_invariants(st_nyq)
    @test abs(inv_nyq1.energy - inv_nyq0.energy) / inv_nyq0.energy < tol_cons
    # Verify exact trigonometric rotation at ω_x = sqrt(k2[nx_nyq, 1]), ω_y = sqrt(k2[1, ny_nyq])
    ωx = sqrt(basis.k2[nx_nyq, 1])
    ωy = sqrt(basis.k2[1, ny_nyq])
    sx, cx = sincos(ωx * dt_nyq)
    sy, cy = sincos(ωy * dt_nyq)
    @test isapprox(st_nyq.Ax, cx .* Ax_nyq .- (sx / ωx) .* Ex_nyq; rtol = tol_cons)
    @test isapprox(st_nyq.Ex_perp, cx .* Ex_nyq .+ (ωx * sx) .* Ax_nyq; rtol = tol_cons)
    @test isapprox(st_nyq.Ay, cy .* Ay_nyq .- (sy / ωy) .* Ey_nyq; rtol = tol_cons)
    @test isapprox(st_nyq.Ey_perp, cy .* Ey_nyq .+ (ωy * sy) .* Ay_nyq; rtol = tol_cons)

    # 2b. Uniform k=(0,0) vacuum EM linear drift (diamagnetic = false, exercises iszero(ω2))
    # and analytical 2D non-Nyquist vacuum EM wave
    st_dc = CoadjointMaxwellState2D(basis, U_unit, T[zero(T)],
        fill(T(0.5), Nx, Ny), fill(T(-0.3), Nx, Ny),
        fill(T(0.2), Nx, Ny), fill(T(-0.4), Nx, Ny); q = -one(T))
    coadjoint_maxwell_step!(st_dc, CoadjointMaxwellSplitting(2; diamagnetic = false), T(0.3))
    @test isapprox(st_dc.Ax, fill(T(0.5) - T(0.3) * T(0.2), Nx, Ny); rtol = tol_cons)
    @test isapprox(st_dc.Ay, fill(T(-0.3) - T(0.3) * T(-0.4), Nx, Ny); rtol = tol_cons)
    @test isapprox(st_dc.Ex_perp, fill(T(0.2), Nx, Ny); rtol = tol_cons)
    @test isapprox(st_dc.Ey_perp, fill(T(-0.4), Nx, Ny); rtol = tol_cons)

    kx1 = T(2) * T(π) / Lx
    ky1 = T(2) * T(π) / Ly
    ω11 = hypot(kx1, ky1)
    Ax_w0 = T[-ky1 * T(0.1) * sin(kx1 * x + ky1 * y) for x in basis.x, y in basis.y]
    Ay_w0 = T[kx1 * T(0.1) * sin(kx1 * x + ky1 * y) for x in basis.x, y in basis.y]
    st_wave = CoadjointMaxwellState2D(basis, U_unit, T[zero(T)],
        Ax_w0, Ay_w0, zeros(T, Nx, Ny), zeros(T, Nx, Ny); q = -one(T))
    dt_w = T(0.4)
    coadjoint_maxwell_step!(st_wave, CoadjointMaxwellSplitting(2; diamagnetic = false), dt_w)
    @test isapprox(st_wave.Ax, cos(ω11 * dt_w) .* Ax_w0; rtol = tol_cons, atol = tol_cons)
    @test isapprox(st_wave.Ay, cos(ω11 * dt_w) .* Ay_w0; rtol = tol_cons, atol = tol_cons)
    @test isapprox(st_wave.Ex_perp, (ω11 * sin(ω11 * dt_w)) .* Ax_w0; rtol = tol_cons, atol = tol_cons)
    @test isapprox(st_wave.Ey_perp, (ω11 * sin(ω11 * dt_w)) .* Ay_w0; rtol = tol_cons, atol = tol_cons)

    # 3. Dynamic ωp2 recomputation on every step after mutating st.Λ
    U_unif = fill(Complex{T}(inv(sqrt(T(Nx * Ny)))), Nx, Ny, 1)
    q_dyn = T(-1.5)
    Λ_init = T[Lx * Ly]  # ωp0 = |q_dyn| = 1.5
    Ax_unif = fill(T(0.4), Nx, Ny)
    st_dyn = CoadjointMaxwellState2D(basis, U_unif, Λ_init, Ax_unif, zeros(T, Nx, Ny),
        zeros(T, Nx, Ny), zeros(T, Nx, Ny); q = q_dyn)
    ws_dyn = CoadjointMaxwellWorkspace(st_dyn)
    # Quadruple Λ after workspace creation -> ωp doubles to 2 * |q_dyn| = 3.0
    st_dyn.Λ .= T[T(4) * Lx * Ly]
    ωp_new = abs(q_dyn) * T(2)
    dt_dyn = T(0.25)
    coadjoint_maxwell_step!(st_dyn, CoadjointMaxwellSplitting(2; diamagnetic = true), ws_dyn, dt_dyn)
    @test isapprox(st_dyn.Ax[1, 1], T(0.4) * cos(ωp_new * dt_dyn); rtol = tol_cons)
    @test isapprox(st_dyn.Ex_perp[1, 1], T(0.4) * ωp_new * sin(ωp_new * dt_dyn); rtol = tol_cons)

    # 4. Light-speed CFL-free and uniform-plasma-frequency-free stability
    dt_cfl = T(10) * basis.hx
    st_cfl = _copy_maxwell_2d(st0)
    for _ in 1:12
        coadjoint_maxwell_step!(st_cfl, CoadjointMaxwellSplitting(2; diamagnetic = true), ws, dt_cfl)
    end
    inv_cfl = coadjoint_maxwell_invariants(st_cfl)
    @test isfinite(inv_cfl.energy)
    @test abs(inv_cfl.mass - inv0.mass) / inv0.mass < tol_cons
    @test abs(inv_cfl.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir < tol_cons
    @test abs(inv_cfl.cubic_casimir - inv0.cubic_casimir) / inv0.cubic_casimir < tol_cons
    @test inv_cfl.div_A_error /
          max(maximum(abs, st_cfl.Ax), maximum(abs, st_cfl.Ay), one(T)) <
          tol_cons
    @test inv_cfl.div_E_perp_error /
          max(maximum(abs, st_cfl.Ex_perp), maximum(abs, st_cfl.Ey_perp), one(T)) < tol_cons
    @test inv_cfl.max_orthonormality_error < tol_cons

    # Uniform plasma oscillation at ωp * dt = 5.0
    st_wp = CoadjointMaxwellState2D(basis, U_unif, T[Lx * Ly], fill(T(0.3), Nx, Ny),
        zeros(T, Nx, Ny), zeros(T, Nx, Ny), zeros(T, Nx, Ny); q = T(-2.0))
    ws_wp = CoadjointMaxwellWorkspace(st_wp)
    inv_wp0 = coadjoint_maxwell_invariants(st_wp)
    dt_wp = T(2.5)  # ωp * dt = 5.0
    for _ in 1:20
        coadjoint_maxwell_step!(st_wp, CoadjointMaxwellSplitting(2; diamagnetic = true), ws_wp, dt_wp)
    end
    inv_wp1 = coadjoint_maxwell_invariants(st_wp)
    @test abs(inv_wp1.energy - inv_wp0.energy) / inv_wp0.energy < tol_cons
    @test isapprox(st_wp.Ax[1, 1], T(0.3) * cos(T(2.0) * T(20) * dt_wp);
        rtol = tol_cons, atol = tol_cons)
end

@testset "Exact physical reductions: 2D2V -> 1D1V VP ($T)" for T in (Float64, Float32)
    Lx = T(4π)
    Ly = T(4π) / T(1.5)
    Nx, Ny = 24, 12
    hbar = one(T)
    σ = T(0.65)
    b2 = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    b1 = CoadjointFourierBasis((zero(T), Lx), Nx; hbar)
    vx_nyq = b2.vx[Nx ÷ 2 + 1]
    vy_nyq = b2.vy[Ny ÷ 2 + 1]
    vy_norm = sum(
        vy -> abs(vy - vy_nyq) < T(1e-6) ? zero(T) :
              exp(-T(0.5) * (vy / σ)^2), b2.vy) * b2.hvy
    f1d(x, vx) = abs(T(vx) - vx_nyq) < T(1e-6) ? zero(T) :
                 (one(T) + T(0.25) * cos(T(0.5) * T(x))) *
                 exp(-T(0.5) * (T(vx) / σ)^2) / (sqrt(T(2) * T(π)) * σ)
    f2d(x, y, vx, vy) = abs(T(vy) - vy_nyq) < T(1e-6) ? zero(T) :
                        f1d(x, vx) * exp(-T(0.5) * (T(vy) / σ)^2) / vy_norm

    Z = zeros(T, Nx, Ny)
    st2 = CoadjointMaxwellState2D(
        b2, f2d, Z, Z, Z, Z; q = -one(T), rmax = Nx * Ny, rtol = T(1e-12))
    d1 = CoadjointOrbitDistribution(b1, f1d; rmax = Nx, rtol = T(1e-12))
    ws2 = CoadjointMaxwellWorkspace(st2)
    ws1 = CoadjointWorkspace(d1)
    m2 = CoadjointMaxwellSplitting(4)
    m1 = CoadjointSplitting(4)
    dt = T(0.1)
    tol_zero = T === Float64 ? 1e-13 : 1.0f-5
    max_Bz = zero(T)
    max_Ep = zero(T)
    for _ in 1:15
        coadjoint_maxwell_step!(st2, m2, ws2, dt)
        coadjoint_step!(d1, m1, ws1, dt)
        flds = coadjoint_maxwell_fields(st2)
        max_Bz = max(max_Bz, maximum(abs, flds.Bz))
        max_Ep = max(max_Ep, maximum(abs, st2.Ex_perp), maximum(abs, st2.Ey_perp))
    end
    inv2 = coadjoint_maxwell_invariants(st2)
    inv1 = coadjoint_invariants(d1)
    @test max_Bz < tol_zero
    @test max_Ep < tol_zero
    @test abs(inv2.energy_E_long / Ly - inv1.energy_potential) /
          max(inv1.energy_potential, T(1e-12)) < (T === Float64 ? 1e-10 : 5.0f-4)
end

@testset "2D2V -> 1D2V Weibel instability reduction ($T, x and y)" for T in (
    Float64, Float32)
    σ1 = T(0.02 / sqrt(2.0))
    σ2 = T(sqrt(12.0)) * σ1
    kw = T(1.25)
    Lw = T(2π) / kw
    βw = T(-1e-4)
    Nx_w, Ny_w = 16, 16
    hbar_w = coadjoint_hbar(Lw, T(6.0) * σ1, Nx_w)
    Vy_w = T(6.0) * σ2 + T(0.05)
    Ly_w = T(π) * hbar_w * Ny_w / Vy_w

    b1 = CoadjointFourierBasis((zero(T), Lw), Nx_w; hbar = hbar_w)
    f1_w(x, v1, v2) = exp(-T(0.5) * (T(v1)^2 / σ1^2 + T(v2)^2 / σ2^2)) / (T(2π) * σ1 * σ2)
    st1 = CoadjointMaxwellState(b1, f1_w, (-Vy_w, Vy_w), Ny_w,
        T[(βw / kw) * sin(kw * x) for x in b1.x], zeros(T, Nx_w);
        q = -one(T), rmax = Nx_w, rtol = T(1e-12))
    ws1 = CoadjointMaxwellWorkspace(st1)
    m2 = CoadjointMaxwellSplitting(2)

    dt = T(0.5)
    nsteps = 440  # t = 220
    ts = Float64[0.0]
    EB1 = Float64[Float64(coadjoint_maxwell_invariants(st1).energy_B3)]
    for s in 1:nsteps
        coadjoint_maxwell_step!(st1, m2, ws1, dt)
        if s % 4 == 0
            push!(ts, s * Float64(dt))
            push!(EB1, Float64(coadjoint_maxwell_invariants(st1).energy_B3))
        end
    end
    γ_1d = _fit_growth_rate(ts, EB1, 60.0, 220.0)
    # 440 Strang steps (= 3080 FFT/iFFT pairs) accumulate ~O(nsteps * eps(T)) rounding drift in Float32.
    tol_cons = T === Float64 ? 1e-12 : 5.0f-4

    for axis in (:x, :y)
        if axis === :x
            b2 = CoadjointFourierBasis2D(
                (zero(T), Lw), (zero(T), Ly_w), Nx_w, Ny_w; hbar = hbar_w)
            f0_w = (x, y, vx, vy) -> exp(-T(0.5) * (T(vx)^2 / σ1^2 + T(vy)^2 / σ2^2)) /
                                     (T(2π) * σ1 * σ2)
            Ax0 = zeros(T, Nx_w, Ny_w)
            Ay0 = T[(βw / kw) * sin(kw * x) for x in b2.x, y in b2.y]
        else
            b2 = CoadjointFourierBasis2D(
                (zero(T), Ly_w), (zero(T), Lw), Ny_w, Nx_w; hbar = hbar_w)
            f0_w = (x, y, vx, vy) -> exp(-T(0.5) * (T(vx)^2 / σ2^2 + T(vy)^2 / σ1^2)) /
                                     (T(2π) * σ1 * σ2)
            Ax0 = T[-(βw / kw) * sin(kw * y) for x in b2.x, y in b2.y]
            Ay0 = zeros(T, Ny_w, Nx_w)
        end
        Z0 = zeros(T, size(Ax0))
        st2 = CoadjointMaxwellState2D(b2, f0_w, Ax0, Ay0, Z0, Z0;
            q = -one(T), rmax = Nx_w * Ny_w, rtol = T(1e-12))
        ws2 = CoadjointMaxwellWorkspace(st2)
        inv2_0 = coadjoint_maxwell_invariants(st2)
        @test inv2_0.energy_B isa T

        EB2 = Float64[Float64(inv2_0.energy_B)]
        for s in 1:nsteps
            coadjoint_maxwell_step!(st2, m2, ws2, dt)
            if s % 4 == 0
                push!(EB2, Float64(coadjoint_maxwell_invariants(st2).energy_B))
            end
        end
        γ_2d = _fit_growth_rate(ts, EB2, 60.0, 220.0)
        @test abs(γ_2d - γ_1d) < 5e-4
        @test abs(γ_2d - 0.027837) < 2e-3

        inv2_end = coadjoint_maxwell_invariants(st2)
        @test abs(inv2_end.mass - inv2_0.mass) / inv2_0.mass < tol_cons
        @test abs(inv2_end.purity_casimir - inv2_0.purity_casimir) /
              inv2_0.purity_casimir < tol_cons
        @test abs(inv2_end.cubic_casimir - inv2_0.cubic_casimir) /
              inv2_0.cubic_casimir < tol_cons
        @test inv2_end.div_A_error < tol_cons
        @test inv2_end.div_E_perp_error < tol_cons
        @test inv2_end.max_orthonormality_error < tol_cons
    end
end

@testset "2D O(1) substep and plasma frequency overflow guards, $T" for T in (Float64, Float32)
    b_sq = CoadjointFourierBasis2D((zero(T), T(2π)), (zero(T), T(2π)), 4, 4; hbar = T(2.0))
    st_rb = _make_maxwell_2d_state(b_sq; q = T(-1.3), rmax = 4)

    # Order-4 substep overflow when w1 * τ is finite but w0 * τ overflows to -Inf
    Z_ov = zeros(T, 4, 4)
    U_ov = fill(Complex{T}(inv(T(4))), 4, 4, 1)
    st_sub_ov = CoadjointMaxwellState2D(b_sq, U_ov, T[zero(T)], Z_ov, Z_ov, Z_ov, Z_ov)
    snap_sub_ov = _snapshot_maxwell_2d(st_sub_ov)
    τ_w0_ov = floatmax(T) / T(1.5)
    @test_throws Regex("^coadjoint_maxwell_step!: 2D substep overflowed in $T\$") coadjoint_maxwell_step!(
        st_sub_ov, CoadjointMaxwellSplitting(4; diamagnetic = false), τ_w0_ov)
    @test _matches_snapshot_2d(st_sub_ov, snap_sub_ov)

    # Plasma frequency overflow before any substep leaves state untouched (Float32)
    if T === Float32
        st_wp_ovf = CoadjointMaxwellState2D(b_sq, st_rb.U, fill(1.0f10, size(st_rb, 3)),
            st_rb.Ax, st_rb.Ay, st_rb.Ex_perp, st_rb.Ey_perp; q = -1.0f20)
        snap_wp = _snapshot_maxwell_2d(st_wp_ovf)
        err_wp = try
            coadjoint_maxwell_step!(
                st_wp_ovf, CoadjointMaxwellSplitting(2; diamagnetic = true), 0.1f0)
            nothing
        catch e
            e
        end
        @test err_wp isa ErrorException
        @test startswith(err_wp.msg, "coadjoint_maxwell_step!:")
        @test _matches_snapshot_2d(st_wp_ovf, snap_wp)
    end
end

@testset "Φ_EM hypot frequency when k2 + ωp2 overflows, $T" for T in (Float64, Float32)
    Z4 = zeros(T, 4, 4)
    U_unif = fill(Complex{T}(T(0.25)), 4, 4, 1)

    # _maxwell_step_EM! hypot fallback when k2 + ωp2 overflows T while ω = hypot(√k2, ωp) is finite
    L_em = T === Float32 ? 1.0f-18 : 1.5e-153
    q_em = T(-10.0)
    Λ_em = T === Float32 ? 1.0f0 : 2.25
    dt_em = T === Float32 ? 5.0f-20 : 5.0e-155
    b_em = CoadjointFourierBasis2D((zero(T), L_em), (zero(T), L_em), 4, 4; hbar = L_em)
    ωp2_em = (q_em * q_em) * Λ_em / (b_em.Lx * b_em.Ly)
    @test isfinite(ωp2_em)
    @test isinf(b_em.k2[3, 3] + ωp2_em)
    # Corner Nyquist mode (3, 3) hits k2[3, 3] + ωp2 == Inf while staying divergence-free (kx_d1[3]=ky_d1[3]=0)
    Ax_em = T[T(0.25) * (isodd(i) ? one(T) : -one(T)) * (isodd(j) ? one(T) : -one(T))
              for i in 1:4, j in 1:4]
    st_em = CoadjointMaxwellState2D(b_em, U_unif, T[Λ_em], Ax_em, Z4, Z4, Z4; q = q_em)
    coadjoint_maxwell_step!(st_em, CoadjointMaxwellSplitting(2; diamagnetic = true), dt_em)
    @test all(isfinite, st_em.U) && all(isfinite, st_em.Ax) && all(isfinite, st_em.Ex_perp)
    @test norm(st_em.Ax - Ax_em) > T(1e-2)
    ω_em_ref = hypot(sqrt(b_em.k2[3, 3]), sqrt(ωp2_em))
    @test isfinite(ω_em_ref)
    if T === Float32
        # Cross-check Float32 hypot-path step against Float64 on the same parameters
        b_em64 = CoadjointFourierBasis2D(
            (0.0, Float64(L_em)), (0.0, Float64(L_em)), 4, 4; hbar = Float64(L_em))
        st_em64 = CoadjointMaxwellState2D(b_em64, ComplexF64.(U_unif), [Float64(Λ_em)],
            Float64.(Ax_em), zeros(4, 4), zeros(4, 4), zeros(4, 4); q = Float64(q_em))
        coadjoint_maxwell_step!(
            st_em64, CoadjointMaxwellSplitting(2; diamagnetic = true), Float64(dt_em))
        @test isapprox(st_em.Ax, Float32.(st_em64.Ax); rtol = 1.0f-4)
        @test isapprox(st_em.Ex_perp, Float32.(st_em64.Ex_perp); rtol = 1.0f-4)
    end
end

@testset "A charge at a Nyquist index has no potential, field, or energy, $T" for T in (
    Float64, Float32)
    Nx, Ny = 8, 6
    basis = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(3π)), Nx, Ny; hbar = T(0.8))
    ky0 = T(2) * T(π) / basis.Ly
    # A density with an x-Nyquist mode, a y-Nyquist mode, a mixed (x-Nyquist, ky0) mode, and an
    # ordinary mode, carried by one orbital
    dens = T[one(T) + T(0.3) * (-one(T))^(i - 1) + T(0.2) * (-one(T))^(j - 1) +
             T(0.25) * (-one(T))^(i - 1) * cos(ky0 * y) + T(0.15) * sin(ky0 * y)
             for (i, x) in enumerate(basis.x), (j, y) in enumerate(basis.y)]
    u = sqrt.(dens)
    U = reshape(Complex{T}.(u ./ norm(u)), Nx, Ny, 1)
    Z = zeros(T, Nx, Ny)
    st = CoadjointMaxwellState2D(basis, U, T[T(2.5)], Z, Z, Z, Z; q = T(-1.3))
    flds = coadjoint_maxwell_fields(st)
    invs = coadjoint_maxwell_invariants(st)

    # The Nyquist modes of the potential are zero: the alternating sums vanish
    sgn_x = T[isodd(i) ? one(T) : -one(T) for i in 1:Nx]
    sgn_y = T[isodd(j) ? one(T) : -one(T) for j in 1:Ny]
    ϕ_scale = maximum(abs, flds.ϕ)
    @test ϕ_scale > T(1e-3)
    for j in 1:Ny
        @test abs(sum(sgn_x[i] * flds.ϕ[i, j] for i in 1:Nx)) < 64 * eps(T) * Nx * ϕ_scale
    end
    for i in 1:Nx
        @test abs(sum(sgn_y[j] * flds.ϕ[i, j] for j in 1:Ny)) < 64 * eps(T) * Ny * ϕ_scale
    end

    # With E_perp = 0, the field energy of the returned Ex, Ey is the electrostatic energy. A
    # Poisson symbol that kept the Nyquist modes would put 60 % of energy_E_long into those modes,
    # which the Nyquist-zeroed first derivative drops from Ex and Ey
    e_field = T(0.5) * basis.hx * basis.hy * (sum(abs2, flds.Ex) + sum(abs2, flds.Ey))
    @test invs.energy_E_long > zero(T)
    @test isapprox(e_field, invs.energy_E_long; rtol = 64 * eps(T))
end

@testset "2D electrostatic energy subtracts uniform background, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    kx0 = T(2π) / Lx
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), 4, 4; hbar = one(T))
    bg = T === Float32 ? 1.0f4 : 1.0e8
    dens = T[bg + T(0.1) * cos(kx0 * x) for x in basis.x, _ in basis.y]
    u = sqrt.(dens)
    U = reshape(Complex{T}.(u ./ norm(u)), 4, 4, 1)
    Z = zeros(T, 4, 4)
    st = CoadjointMaxwellState2D(
        basis, U, T[basis.hx * basis.hy * sum(dens)], Z, Z, Z, Z; q = T(-1.3))
    flds = coadjoint_maxwell_fields(st)
    invs = coadjoint_maxwell_invariants(st)
    e_field = T(0.5) * basis.hx * basis.hy * (sum(abs2, flds.Ex) + sum(abs2, flds.Ey))
    @test invs.energy_E_long isa T
    @test invs.energy_E_long > zero(T)
    @test isapprox(invs.energy_E_long, e_field; rtol = 64 * eps(T))
end

# The x and the y kinetic substeps deposit the time-integrated current ΔQ along their axis,
# solved from the change of the density across the substep, ∂ ΔQ + q (n1 - n0) = 0, with the
# Nyquist-zeroed first derivative. The relation holds on every mode off the Nyquist plane of the
# axis; on that plane the first derivative is zero, ΔQ is zero, and `G_hat` is zero, so the charge
# there has no field. The k = 0 plane along the axis holds no current divergence: there the
# relation says that the substep conserves the charge of each line along the axis.
function _continuity_residual_2d(st::CoadjointMaxwellState2D{T}, axis::Int, τ::T;
        current_factor::T = one(T)) where {T}
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    ws = CoadjointMaxwellWorkspace(st)
    n0 = coadjoint_maxwell_fields(st).n
    VlasovMethods._maxwell_prepare_peierls!(st, ws.data, Val(axis))
    fill!(VlasovMethods._axis_current(ws.data, Val(axis)), zero(T))
    VlasovMethods._maxwell_step_axis!(st, ws.data, τ, zero(T), false, Val(axis))
    n1 = coadjoint_maxwell_fields(st).n
    # With diamagnetic = false, the axis step accumulates ΔQ into its workspace current buffer
    ΔQ = current_factor .* VlasovMethods._axis_current(ws.data, Val(axis))
    dn_hat = _dft2(n1 .- n0)
    dQ_hat = _dft2(ΔQ)
    k_d1 = axis == 1 ? basis.kx_d1 : basis.ky_d1
    nyq = (axis == 1 ? Nx : Ny) ÷ 2 + 1
    r_hat = zeros(Complex{T}, Nx, Ny)
    for j in 1:Ny, i in 1:Nx

        l = axis == 1 ? i : j
        l == nyq && continue
        r_hat[i, j] = st.q * dn_hat[i, j] + im * k_d1[l] * dQ_hat[i, j]
    end
    nyq_plane = axis == 1 ? basis.G_hat[nyq, :] : basis.G_hat[:, nyq]
    r = real.(_idft2(r_hat))
    scale = abs(st.q) * max(maximum(abs, n0), maximum(abs, n1))
    return (; residual = maximum(abs, r), scale, dn = maximum(abs, n1 .- n0),
        nyq_plane_G = maximum(abs, nyq_plane))
end

@testset "Discrete charge continuity across a kinetic substep, $T" for T in (Float64, Float32)
    rng = Xoshiro(208)
    Nx, Ny, R = 8, 6, 3
    basis = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(3π)), Nx, Ny; hbar = T(0.8))
    Q = Matrix(qr(randn(rng, ComplexF64, Nx * Ny, R)).Q)
    U = reshape(Complex{T}.(Q), Nx, Ny, R)
    Λ = T[T(0.5) + rand(rng) for _ in 1:R] .* T(basis.Lx * basis.Ly)
    fld() = T[randn(rng) for _ in 1:Nx, _ in 1:Ny]
    st0 = CoadjointMaxwellState2D(basis, U, Λ, fld(), fld(), fld(), fld(); q = T(-1.3))

    # The residual is the rounding of the density sums over R orbitals, of the 1D transforms of
    # the substep and of the 2D transforms of n0, n1 and ΔQ, each a few eps(T) times log2 of the
    # grid size relative to q max|n|: 64 eps(T) covers it. A wrong current is O(|q Δn|).
    for axis in (1, 2), τ in (T(0.37), T(-0.9))

        res = _continuity_residual_2d(_copy_maxwell_2d(st0), axis, τ)
        @test res.dn > T(1e-2) * res.scale / abs(st0.q)
        @test res.residual < 64 * eps(T) * res.scale
        @test res.nyq_plane_G == zero(T)
        # A current off by 1 % breaks the relation
        res_bad = _continuity_residual_2d(_copy_maxwell_2d(st0), axis, τ;
            current_factor = T(0.99))
        @test res_bad.residual > 64 * eps(T) * res.scale
    end
end

@testset "2D order-4 Yoshida composition and workspace reuse, $T" for T in (Float64, Float32)
    basis = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(3π)), 8, 6; hbar = one(T))
    st0 = _make_maxwell_2d_state(basis; rmax = 4)
    τ = T(0.08)
    c = cbrt(T(2))
    w1 = inv(T(2) - c)
    w0 = -c * w1

    for dia in (true, false)
        st4 = _copy_maxwell_2d(st0)
        st2 = _copy_maxwell_2d(st0)
        ws4 = CoadjointMaxwellWorkspace(st4)
        ws2 = CoadjointMaxwellWorkspace(st2)
        coadjoint_maxwell_step!(st4, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws4, τ)
        m2 = CoadjointMaxwellSplitting(2; diamagnetic = dia)
        coadjoint_maxwell_step!(st2, m2, ws2, w1 * τ)
        coadjoint_maxwell_step!(st2, m2, ws2, w0 * τ)
        coadjoint_maxwell_step!(st2, m2, ws2, w1 * τ)
        @test eltype(st4.U) === Complex{T}
        @test eltype(st4.Ax) === T && eltype(st4.Ay) === T
        @test eltype(st4.Ex_perp) === T && eltype(st4.Ey_perp) === T
        @test st4.U != st0.U && st4.Ax != st0.Ax
        for (a, b) in ((st4.U, st2.U), (st4.Ax, st2.Ax), (st4.Ay, st2.Ay),
            (st4.Ex_perp, st2.Ex_perp), (st4.Ey_perp, st2.Ey_perp))
            @test norm(a - b) / norm(b) <= 256 * eps(T)
        end

        # Order-4 time-reversibility: forward τ then backward -τ recovers st0.
        coadjoint_maxwell_step!(st4, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws4, -τ)
        for (a, b) in ((st4.U, st0.U), (st4.Ax, st0.Ax), (st4.Ay, st0.Ay),
            (st4.Ex_perp, st0.Ex_perp), (st4.Ey_perp, st0.Ey_perp))
            @test norm(a - b) / norm(b) <= 256 * eps(T)
        end
    end

    # No cross-call potential carry: two order-4 steps with st.U changed between them.
    st_reused = _copy_maxwell_2d(st0)
    ws_reused = CoadjointMaxwellWorkspace(st_reused)
    m4 = CoadjointMaxwellSplitting(4; diamagnetic = true)
    coadjoint_maxwell_step!(st_reused, m4, ws_reused, τ)
    slice1 = copy(st_reused.U[1, :, :])
    st_reused.U[1, :, :] .= st_reused.U[4, :, :]
    st_reused.U[4, :, :] .= slice1
    st_fresh = _copy_maxwell_2d(st_reused)
    ws_fresh = CoadjointMaxwellWorkspace(st_fresh)
    coadjoint_maxwell_step!(st_reused, m4, ws_reused, τ)
    coadjoint_maxwell_step!(st_fresh, m4, ws_fresh, τ)
    @test _matches_snapshot_2d(st_reused, _snapshot_maxwell_2d(st_fresh))

    # Direct check that reuse_potential = true reads workspace.data.ϕ without recomputing it.
    st_a = _copy_maxwell_2d(st0)
    st_b = _copy_maxwell_2d(st0)
    ws_a = CoadjointMaxwellWorkspace(st_a)
    ws_b = CoadjointMaxwellWorkspace(st_b)
    fill!(ws_a.data.ϕ, T(2.5))
    VlasovMethods._maxwell_step_phi!(st_a, ws_a.data, τ, true)
    VlasovMethods._maxwell_step_phi!(st_b, ws_b.data, τ, false)
    @test norm(st_a.U - st_b.U) / norm(st_b.U) > T(1e-2)
end

@testset "2D order-2 self-convergence with A varying in x and y, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    kx0, ky0 = T(2π) / Lx, T(2π) / Ly
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), 8, 6; hbar = one(T))
    # Divergence-free A = (∂_y ψ, -∂_x ψ) with ψ varying obliquely so both Ax(x, y) and Ay(x, y)
    # have nonzero Peierls potentials λ_x ≠ λ_y.
    Ax_fn(x, y) = T(0.25) * ky0 * cos(kx0 * x + ky0 * y) +
                  T(0.15) * ky0 * sin(kx0 * x - ky0 * y)
    Ay_fn(x, y) = -T(0.25) * kx0 * cos(kx0 * x + ky0 * y) +
                  T(0.15) * kx0 * sin(kx0 * x - ky0 * y)
    Ex_fn(x, y) = T(0.05) * sin(ky0 * y) + T(0.03) * ky0 * cos(kx0 * x - ky0 * y)
    Ey_fn(x, y) = -T(0.04) * cos(kx0 * x) + T(0.03) * kx0 * cos(kx0 * x - ky0 * y)
    f0 = _oblique_em_f0(T, Lx, Ly)
    st0 = CoadjointMaxwellState2D(basis, f0, Ax_fn, Ay_fn, Ex_fn, Ey_fn;
        q = T(-1.3), rmax = 4, project_coulomb = true)
    m2 = CoadjointMaxwellSplitting(2; diamagnetic = true)
    T_end = T(0.2)
    function evolve_n(nsteps::Int)
        st = _copy_maxwell_2d(st0)
        ws = CoadjointMaxwellWorkspace(st)
        dt = T_end / nsteps
        for _ in 1:nsteps
            coadjoint_maxwell_step!(st, m2, ws, dt)
        end
        return st
    end
    st_ref = evolve_n(16)   # step τ/8
    st_1 = evolve_n(2)      # step τ
    st_2 = evolve_n(4)      # step τ/2
    err(a, b) = norm(a.U - b.U) + norm(a.Ax - b.Ax) + norm(a.Ay - b.Ay) +
                norm(a.Ex_perp - b.Ex_perp) + norm(a.Ey_perp - b.Ey_perp)
    e1 = err(st_1, st_ref)
    e2 = err(st_2, st_ref)
    e_0 = coadjoint_maxwell_invariants(st0).energy
    e_ref = coadjoint_maxwell_invariants(st_ref).energy
    @test eltype(st_1.U) === Complex{T} && eltype(st_1.Ax) === T && eltype(st_1.Ay) === T &&
          eltype(st_1.Ex_perp) === T && eltype(st_1.Ey_perp) === T && e_ref isa T
    @test e2 > zero(T)
    @test T(3.5) <= e1 / e2 <= T(4.5)
    @test abs(e_ref - e_0) / abs(e_0) < T(1e-3)
end

@testset "2D per-axis Peierls buffers stay disjoint from phi phase, $T" for T in (
    Float64, Float32)
    basis = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(3π)), 8, 6; hbar = one(T))
    st = _make_maxwell_2d_state(basis; rmax = 4)
    ws = CoadjointMaxwellWorkspace(st)
    @test all(iszero, VlasovMethods._axis_peierls_phase(ws.data, Val(1))) &&
          all(iszero, VlasovMethods._axis_peierls_phase(ws.data, Val(2)))
    VlasovMethods._maxwell_prepare_peierls!(st, ws.data, Val(1))
    VlasovMethods._maxwell_prepare_peierls!(st, ws.data, Val(2))
    gx0 = copy(VlasovMethods._axis_peierls_phase(ws.data, Val(1)))
    gy0 = copy(VlasovMethods._axis_peierls_phase(ws.data, Val(2)))
    @test gx0 != gy0
    VlasovMethods._maxwell_step_phi!(st, ws.data, T(0.1), false)
    @test VlasovMethods._axis_peierls_phase(ws.data, Val(1)) == gx0
    @test VlasovMethods._axis_peierls_phase(ws.data, Val(2)) == gy0
end

@testset "losses, $T" for T in (Float64, Float32)
    b = CoadjointFourierBasis2D(T(4π), T(3π), 8, 6; hbar = T(1.2))
    q = T(1.3)
    maxwellian(v) = exp(-v^2 / 2) / sqrt(T(2π))
    f(x, y, vx, vy) = (T(0.6) + cos(x / 2) * sin(2 * y / 3)) * maxwellian(vx - T(0.4)) *
                      maxwellian(T(0.8) * vy)
    none(x, y) = zero(T)
    build(f0; kw...) = CoadjointMaxwellState2D(b, f0, (x, y) -> T(0.6) * cos(2 * y / 3),
        (x, y) -> T(-0.5) * sin(x / 2), none, none; q, kw...)
    raw = build(f; rmax = 9, rescale_mass = false)
    state, messages = with_warnings(() -> build(f; rmax = 9))
    kinetic(i, j, px, py) = f(
        b.x[i], b.y[j], px - q * state.Ax[i, j], py - q * state.Ay[i, j])
    reference = reference_losses(kinetic, (1:8, 1:6), (b.vx, b.vy))
    rank = 1 - sum(Float64, raw.Λ) / (reference.mass * b.hx * b.hy * b.hvx * b.hvy)
    @test min(rank, reference.clipped, reference.outside) > 5e-3
    @test holds_losses(state, rank, reference.clipped, reference.outside)
    @test raw.losses === state.losses
    @test startswith(only(messages), "CoadjointMaxwellState2D: ")
    # Control: the profile at the canonical momentum has another loss
    canonical = CoadjointOrbitDistribution2D(b, f; rmax = 9).losses
    @test abs(canonical.outside - state.losses.outside) > 1e-4

    given(; kw...) = CoadjointMaxwellState2D(
        b, state.U, state.Λ, state.Ax, state.Ay, state.Ex_perp, state.Ey_perp; q, kw...)
    @test given().losses === map(T, NO_LOSSES)
    @test given(; state.losses).losses === state.losses
    @test given(;
        losses = (; clipped = state.losses.clipped, outside = state.losses.outside,
        rank = state.losses.rank)).losses === state.losses
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: losses\.outside must lie in \[0, 1\] or be NaN" given(;
        losses = (; rank = 0.0, clipped = 0.0, outside = Inf))
    zero_state, messages = with_warnings(() -> build((x, y, vx, vy) -> zero(T)))
    @test zero_state.losses === map(T, NO_LOSSES) && isempty(messages)
    negative_state, messages = with_warnings(() -> build((x, y, vx, vy) -> -one(T)))
    @test negative_state.losses.clipped === one(T) && length(messages) == 1
end

@testset "Three-argument 2D coadjoint_maxwell_step! infers state type, $T" for T in (
    Float64, Float32)
    basis = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(3π)), 8, 6; hbar = one(T))
    st = _make_maxwell_2d_state(basis; rmax = 4)
    for dia in (true, false), ord in (2, 4)

        ret = @inferred coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(ord; diamagnetic = dia), T(0.02))
        @test ret === st && eltype(ret.U) === Complex{T}
    end
end
