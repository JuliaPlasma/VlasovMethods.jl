using LinearAlgebra
using OffsetArrays
using Random
using Test
using VlasovMethods

include("../helpers/allocations.jl")
include("../helpers/losses.jl")

const MAXWELL_3D_EXPORTS = (
    :CoadjointMaxwellState3D,
    :coadjoint_maxwell_fields,
    :coadjoint_maxwell_invariants,
    :CoadjointMaxwellWorkspace,
    :coadjoint_maxwell_step!
)

struct _CustomTestBasis3D{T <: AbstractFloat} <: VlasovMethods.AbstractCoadjointBasis3D{T} end

function _separable_axis_vm3d(::Type{T}, L::T;
        a0::T = zero(T), alpha::T = zero(T), v_drift::T = zero(T),
        use_sin::Bool = false) where {T <: AbstractFloat}
    k0 = T(2) * T(π) / L
    inv_sqrt_2pi = inv(sqrt(T(2) * T(π)))
    return (coord, vel) -> begin
        dc = T(coord) - a0
        dv = T(vel) - v_drift
        mod_s = use_sin ? (one(T) + alpha * sin(k0 * dc)) :
                (one(T) + alpha * cos(k0 * dc))
        mod_s * exp(-T(0.5) * (dv * dv)) * inv_sqrt_2pi
    end
end

function _make_maxwell_3d_state(basis::CoadjointFourierBasis3D{T};
        q::T = T(-1.3), rmax::Int = min(6, length(basis)),
        rtol::T = T(1e-10), project_coulomb::Bool = true,
        add_longitudinal::Bool = false) where {T <: Union{Float32, Float64}}
    kx0 = T(2) * T(π) / basis.Lx
    ky0 = T(2) * T(π) / basis.Ly
    kz0 = T(2) * T(π) / basis.Lz
    ax0 = first(basis.x_domain)
    ay0 = first(basis.y_domain)
    az0 = first(basis.z_domain)

    fx = _separable_axis_vm3d(T, basis.Lx; a0 = ax0, alpha = T(0.18), v_drift = T(0.15))
    fy = _separable_axis_vm3d(
        T, basis.Ly; a0 = ay0, alpha = T(0.14), v_drift = -T(0.12), use_sin = true)
    fz = _separable_axis_vm3d(T, basis.Lz; a0 = az0, alpha = T(0.16), v_drift = T(0.10))

    # Genuinely 3D divergence-free vector fields: each component depends only on the other two axes
    Ax_fn = (x, y, z) -> begin
        dx, dy, dz = T(x) - ax0, T(y) - ay0, T(z) - az0
        sol = T(0.14) * sin(ky0 * dy) * cos(kz0 * dz) + T(0.05) * cos(kz0 * dz)
        add_longitudinal ? sol + T(0.35) * cos(kx0 * dx) : sol
    end
    Ay_fn = (x, y, z) -> begin
        dx, dy, dz = T(x) - ax0, T(y) - ay0, T(z) - az0
        sol = T(0.12) * cos(kx0 * dx) * sin(kz0 * dz) - T(0.04) * sin(kx0 * dx)
        add_longitudinal ? sol + T(0.28) * sin(ky0 * dy) : sol
    end
    Az_fn = (x, y, z) -> begin
        dx, dy, dz = T(x) - ax0, T(y) - ay0, T(z) - az0
        sol = T(0.11) * sin(kx0 * dx + ky0 * dy) + T(0.06) * cos(ky0 * dy)
        add_longitudinal ? sol + T(0.32) * cos(kz0 * dz) : sol
    end
    Ex_fn = (x, y, z) -> begin
        dx, dy, dz = T(x) - ax0, T(y) - ay0, T(z) - az0
        sol = T(0.08) * cos(kz0 * dz) + T(0.04) * sin(ky0 * dy)
        add_longitudinal ? sol + T(0.30) * sin(kx0 * dx) : sol
    end
    Ey_fn = (x, y, z) -> begin
        dx, dy, dz = T(x) - ax0, T(y) - ay0, T(z) - az0
        sol = T(0.07) * sin(kx0 * dx) - T(0.05) * cos(kz0 * dz)
        add_longitudinal ? sol - T(0.26) * cos(ky0 * dy) : sol
    end
    Ez_fn = (x, y, z) -> begin
        dx, dy, dz = T(x) - ax0, T(y) - ay0, T(z) - az0
        sol = T(0.06) * cos(ky0 * dy) + T(0.03) * sin(kx0 * dx)
        add_longitudinal ? sol + T(0.24) * sin(kz0 * dz) : sol
    end

    return CoadjointMaxwellState3D(
        basis, fx, fy, fz, Ax_fn, Ay_fn, Az_fn, Ex_fn, Ey_fn, Ez_fn;
        q, rmax, rtol, project_coulomb)
end

function _copy_maxwell_3d(st::CoadjointMaxwellState3D)
    return CoadjointMaxwellState3D(
        st.basis, st.U, st.Λ, st.Ax, st.Ay, st.Az,
        st.Ex_perp, st.Ey_perp, st.Ez_perp; q = st.q)
end

function _snapshot_maxwell_3d(st::CoadjointMaxwellState3D)
    return (U = copy(st.U), Λ = copy(st.Λ),
        Ax = copy(st.Ax), Ay = copy(st.Ay), Az = copy(st.Az),
        Ex_perp = copy(st.Ex_perp), Ey_perp = copy(st.Ey_perp), Ez_perp = copy(st.Ez_perp))
end

function _matches_snapshot_3d_exact(st::CoadjointMaxwellState3D, snap)
    return all(((a, b),) -> a === b, zip(st.U, snap.U)) &&
           all(((a, b),) -> a === b, zip(st.Λ, snap.Λ)) &&
           all(((a, b),) -> a === b, zip(st.Ax, snap.Ax)) &&
           all(((a, b),) -> a === b, zip(st.Ay, snap.Ay)) &&
           all(((a, b),) -> a === b, zip(st.Az, snap.Az)) &&
           all(((a, b),) -> a === b, zip(st.Ex_perp, snap.Ex_perp)) &&
           all(((a, b),) -> a === b, zip(st.Ey_perp, snap.Ey_perp)) &&
           all(((a, b),) -> a === b, zip(st.Ez_perp, snap.Ez_perp))
end

function _dft3(A::AbstractArray{T, 3}) where {T <: AbstractFloat}
    Nx, Ny, Nz = size(A)
    Fx = Complex{T}[cispi(-T(2 * mod((m - 1) * (i - 1), Nx)) / T(Nx))
                    for m in 1:Nx, i in 1:Nx]
    Fy = Complex{T}[cispi(-T(2 * mod((n - 1) * (j - 1), Ny)) / T(Ny))
                    for n in 1:Ny, j in 1:Ny]
    Fz = Complex{T}[cispi(-T(2 * mod((p - 1) * (l - 1), Nz)) / T(Nz))
                    for p in 1:Nz, l in 1:Nz]
    t1 = reshape(Fx * reshape(Complex{T}.(A), Nx, Ny * Nz), Nx, Ny, Nz)
    t2 = permutedims(
        reshape(Fy * reshape(permutedims(t1, (2, 1, 3)), Ny, Nx * Nz), Ny, Nx, Nz),
        (2, 1, 3))
    return permutedims(
        reshape(Fz * reshape(permutedims(t2, (3, 1, 2)), Nz, Nx * Ny), Nz, Nx, Ny),
        (2, 3, 1))
end

function _idft3(Ah::AbstractArray{Complex{T}, 3}) where {T <: AbstractFloat}
    Nx, Ny, Nz = size(Ah)
    Fx = Complex{T}[cispi(T(2 * mod((i - 1) * (m - 1), Nx)) / T(Nx))
                    for i in 1:Nx, m in 1:Nx]
    Fy = Complex{T}[cispi(T(2 * mod((j - 1) * (n - 1), Ny)) / T(Ny))
                    for j in 1:Ny, n in 1:Ny]
    Fz = Complex{T}[cispi(T(2 * mod((l - 1) * (p - 1), Nz)) / T(Nz))
                    for l in 1:Nz, p in 1:Nz]
    t1 = reshape(Fx * reshape(Ah, Nx, Ny * Nz), Nx, Ny, Nz)
    t2 = permutedims(
        reshape(Fy * reshape(permutedims(t1, (2, 1, 3)), Ny, Nx * Nz), Ny, Nx, Nz),
        (2, 1, 3))
    out = permutedims(
        reshape(Fz * reshape(permutedims(t2, (3, 1, 2)), Nz, Nx * Ny), Nz, Nx, Ny),
        (2, 3, 1))
    return out ./ T(Nx * Ny * Nz)
end

# Round-off bound of the FFT-based quantities, with one factor for Float32 and Float64:
# each of `s` FFT-based stages on an `n`-point grid rounds once per butterfly level, and the
# stages accumulate linearly, so a relative error stays below s * log2(n) * eps(T).
function _roundoff_tol(::Type{T}, s::Int, n::Int) where {T <: AbstractFloat}
    T(s * log2(n)) * eps(T)
end

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in MAXWELL_3D_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
    @test !(CoadjointMaxwellState3D <: VlasovMethods.DistributionFunction)
    doc_str = string(@doc CoadjointMaxwellState3D)
    @test occursin("DistributionFunction", doc_str)
end

@testset "CoadjointMaxwellState3D construction, Leray projection, fields, 3D curl, Weyl currents, and isolation, $T" for T in (
    Float64, Float32)
    ax, bx = T(-1.1), T(3.4)
    ay, by = T(0.3), T(3.8)
    az, bz = T(-0.5), T(2.9)
    Lx, Ly, Lz = bx - ax, by - ay, bz - az
    Nx, Ny, Nz = 6, 4, 4
    hbar = T(0.85)
    q = T(-1.35)
    basis = CoadjointFourierBasis3D((ax, bx), (ay, by), (az, bz), Nx, Ny, Nz; hbar)
    # s = 4: a transform pair for the projection and one for the divergence it is checked by;
    # s = 8: the field chain (A, E_perp, curl, Poisson solve), a transform pair each.
    # Observed maxima over both precisions: 2.75 eps and 9.0 eps, against 26.3 eps and 52.7 eps.
    tol_div = _roundoff_tol(T, 4, Nx * Ny * Nz)
    tol_exact = _roundoff_tol(T, 8, Nx * Ny * Nz)

    # 1. Separable constructor with non-solenoidal fields + project_coulomb = true
    st_proj = _make_maxwell_3d_state(
        basis; q, rmax = 8, project_coulomb = true, add_longitudinal = true)
    @test st_proj isa CoadjointMaxwellState3D{T}
    @test !(st_proj isa VlasovMethods.DistributionFunction)
    @test isconcretetype(typeof(st_proj))
    @test all(f -> isconcretetype(fieldtype(typeof(st_proj), f)), fieldnames(typeof(st_proj)))
    @test eltype(st_proj) === T
    @test eltype(typeof(st_proj)) === T
    @test eltype(CoadjointMaxwellState3D{T}) === T
    R = size(st_proj.U, 4)
    @test size(st_proj) == (Nx, Ny, Nz, R)
    @test size(st_proj, 1) == Nx
    @test size(st_proj, 2) == Ny
    @test size(st_proj, 3) == Nz
    @test size(st_proj, 4) == R
    @test size(st_proj, 5) == 1
    @test_throws BoundsError((Nx, Ny, Nz, R), 0) size(st_proj, 0)
    @test st_proj.q === q
    @test st_proj.basis === basis

    inv_proj = @inferred coadjoint_maxwell_invariants(st_proj)
    @test all(v -> typeof(v) === T, values(inv_proj))
    @test inv_proj.div_A_error < tol_div
    @test inv_proj.div_E_perp_error < tol_div
    # div_B_error is the round-off of an algebraic zero for every state; this checks only that
    # the residual stays at round-off, not ∇ · B = 0
    @test inv_proj.div_B_error < tol_div
    @test inv_proj.max_orthonormality_error < tol_exact

    # 2. Direct constructor default q = -one(T), project_coulomb = false vs true
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    kz0 = T(2) * T(π) / Lz
    Ax_long = T[T(0.4) * cos(kx0 * (x - ax)) for x in basis.x, y in basis.y, z in basis.z]
    Ay_long = T[T(0.3) * sin(ky0 * (y - ay)) for x in basis.x, y in basis.y, z in basis.z]
    Az_long = T[T(0.25) * cos(kz0 * (z - az)) for x in basis.x, y in basis.y, z in basis.z]
    Z = zeros(T, Nx, Ny, Nz)
    st_dir_noproj = CoadjointMaxwellState3D(
        basis, st_proj.U, st_proj.Λ, Ax_long, Ay_long, Az_long, Ax_long, Ay_long, Az_long)
    @test st_dir_noproj.q === -one(T)
    @test coadjoint_maxwell_invariants(st_dir_noproj).div_A_error > T(0.1)
    @test coadjoint_maxwell_invariants(st_dir_noproj).div_E_perp_error > T(0.1)

    st_dir_proj = CoadjointMaxwellState3D(
        basis, st_proj.U, st_proj.Λ, Ax_long, Ay_long, Az_long, Ax_long, Ay_long, Az_long;
        q, project_coulomb = true)
    @test coadjoint_maxwell_invariants(st_dir_proj).div_A_error < tol_div
    @test coadjoint_maxwell_invariants(st_dir_proj).div_E_perp_error < tol_div

    # Extreme-scale unit-vector Leray projection avoids premature dot_k / kd2 overflow
    Lx_ext = T === Float32 ? 1.0f20 : 1.0e154
    amp_ext = T === Float32 ? 1.0f18 : 1.0e156
    b_ext = CoadjointFourierBasis3D(
        (zero(T), Lx_ext), (zero(T), one(T)), (zero(T), one(T)), 4, 4, 4; hbar = one(T))
    Ax_ext = T[amp_ext * sin(T(2) * T(π) * x / Lx_ext)
               for x in b_ext.x, y in b_ext.y, z in b_ext.z]
    Ay_ext = T[amp_ext * cos(T(2) * T(π) * y)
               for x in b_ext.x, y in b_ext.y, z in b_ext.z]
    Az_ext = T[amp_ext * cos(T(2) * T(π) * y)
               for x in b_ext.x, y in b_ext.y, z in b_ext.z]
    Z_ext = zeros(T, 4, 4, 4)
    U_ext = fill(Complex{T}(inv(T(8))), 4, 4, 4, 1)
    st_ext = CoadjointMaxwellState3D(
        b_ext, U_ext, T[one(T)], Ax_ext, Ay_ext, Az_ext, Z_ext, Z_ext, Z_ext;
        q = -one(T), project_coulomb = true)
    @test eltype(st_ext.Ax) === T && eltype(st_ext.Az) === T
    @test all(isfinite, st_ext.Ax) && all(isfinite, st_ext.Ay) && all(isfinite, st_ext.Az)
    @test maximum(abs, st_ext.Ax) / amp_ext < tol_div
    @test maximum(abs, st_ext.Ay) / amp_ext < tol_div
    @test maximum(abs, st_ext.Az .- Az_ext) / amp_ext < tol_div

    st_lext = CoadjointMaxwellState3D(
        b_ext, U_ext, T[one(T)], Z_ext, Z_ext, Z_ext, Z_ext, Z_ext, Z_ext;
        q = -one(T), project_coulomb = false)
    ws_lext = CoadjointMaxwellWorkspace(st_lext)
    fill!(VlasovMethods._axis_current(ws_lext.data, Val(1)), zero(T))
    fill!(VlasovMethods._axis_current(ws_lext.data, Val(2)), zero(T))
    fill!(VlasovMethods._axis_current(ws_lext.data, Val(3)), zero(T))
    VlasovMethods._axis_current(ws_lext.data, Val(1)) .= Ax_ext
    VlasovMethods._maxwell_apply_leray!(st_lext, ws_lext.data)
    @test all(isfinite, st_lext.Ex_perp) && all(isfinite, st_lext.Ey_perp) &&
          all(isfinite, st_lext.Ez_perp)
    @test maximum(abs, st_lext.Ex_perp) / amp_ext < tol_div
    fill!(VlasovMethods._axis_current(ws_lext.data, Val(1)), zero(T))
    VlasovMethods._axis_current(ws_lext.data, Val(2)) .= Ay_ext
    VlasovMethods._maxwell_apply_leray!(st_lext, ws_lext.data)
    @test all(isfinite, st_lext.Ey_perp) &&
          maximum(abs, st_lext.Ey_perp) / amp_ext < tol_div
    fill!(VlasovMethods._axis_current(ws_lext.data, Val(2)), zero(T))
    VlasovMethods._axis_current(ws_lext.data, Val(3)) .= Az_ext
    VlasovMethods._maxwell_apply_leray!(st_lext, ws_lext.data)
    @test all(isfinite, st_lext.Ez_perp)
    @test maximum(abs, st_lext.Ez_perp .+ Az_ext) / amp_ext < tol_div

    # Independent Leray projection on A alone and E_perp alone via separable constructor
    fx0 = _separable_axis_vm3d(T, Lx; a0 = ax, alpha = T(0.15))
    fy0 = _separable_axis_vm3d(T, Ly; a0 = ay, alpha = T(0.12))
    fz0 = _separable_axis_vm3d(T, Lz; a0 = az, alpha = T(0.10))
    st_sep_noproj = CoadjointMaxwellState3D(
        basis, fx0, fy0, fz0, Ax_long, Z, Z, Z, Z, Az_long;
        q, rmax = 4, project_coulomb = false)
    @test coadjoint_maxwell_invariants(st_sep_noproj).div_A_error > T(0.1)
    @test coadjoint_maxwell_invariants(st_sep_noproj).div_E_perp_error > T(0.1)
    st_sep_proj = CoadjointMaxwellState3D(
        basis, fx0, fy0, fz0, Ax_long, Z, Z, Z, Z, Az_long;
        q, rmax = 4, project_coulomb = true)
    @test coadjoint_maxwell_invariants(st_sep_proj).div_A_error < tol_div
    @test coadjoint_maxwell_invariants(st_sep_proj).div_E_perp_error < tol_div

    # The Leray projection removes the x-Nyquist mode of Ax and Ex_perp, the y-Nyquist mode of
    # Ay and Ey_perp, and the z-Nyquist mode of Az and Ez_perp, which the Nyquist-zeroed first
    # derivative cannot see, and the step keeps them at zero: a Nyquist mode of sampled amplitude
    # 0.17 to 0.3 enters each field below
    sgn_x = T[isodd(i) ? one(T) : -one(T) for i in 1:Nx]
    sgn_y = T[isodd(j) ? one(T) : -one(T) for j in 1:Ny]
    sgn_z = T[isodd(l) ? one(T) : -one(T) for l in 1:Nz]
    nyq_x(F) = maximum(abs(sum(sgn_x[i] * F[i, j, l] for i in 1:Nx)) / Nx
    for j in 1:Ny, l in 1:Nz)
    nyq_y(F) = maximum(abs(sum(sgn_y[j] * F[i, j, l] for j in 1:Ny)) / Ny
    for i in 1:Nx, l in 1:Nz)
    nyq_z(F) = maximum(abs(sum(sgn_z[l] * F[i, j, l] for l in 1:Nz)) / Nz
    for i in 1:Nx, j in 1:Ny)
    Ax_n = T[T(0.05) * cos(kz0 * (z - az)) + T(0.3) * sgn_x[i] * cos(ky0 * (y - ay))
             for (i, x) in enumerate(basis.x), y in basis.y, z in basis.z]
    Ay_n = T[-T(0.04) * sin(kx0 * (x - ax)) + T(0.25) * sgn_y[j] * cos(kz0 * (z - az))
             for x in basis.x, (j, y) in enumerate(basis.y), z in basis.z]
    Az_n = T[T(0.06) * cos(ky0 * (y - ay)) + T(0.2) * sgn_z[l] * sin(kx0 * (x - ax))
             for x in basis.x, y in basis.y, (l, z) in enumerate(basis.z)]
    Ex_n = T[T(0.08) * cos(kz0 * (z - az)) + T(0.2) * sgn_x[i] * sin(kz0 * (z - az))
             for (i, x) in enumerate(basis.x), y in basis.y, z in basis.z]
    Ey_n = T[T(0.07) * sin(kx0 * (x - ax)) - T(0.22) * sgn_y[j] * sin(kx0 * (x - ax))
             for x in basis.x, (j, y) in enumerate(basis.y), z in basis.z]
    Ez_n = T[T(0.06) * cos(ky0 * (y - ay)) + T(0.17) * sgn_z[l] * cos(ky0 * (y - ay))
             for x in basis.x, y in basis.y, (l, z) in enumerate(basis.z)]
    @test nyq_x(Ax_n) > T(0.29) && nyq_x(Ex_n) > T(0.19)
    @test nyq_y(Ay_n) > T(0.24) && nyq_y(Ey_n) > T(0.18)
    @test nyq_z(Az_n) > T(0.17) && nyq_z(Ez_n) > T(0.16)
    # FFT round-off of the fields, whose largest entry is below 0.5
    tol_nyq = 64 * eps(T)
    for order in (2, 4), diamagnetic in (true, false)

        st_n = CoadjointMaxwellState3D(
            basis, fx0, fy0, fz0, Ax_n, Ay_n, Az_n, Ex_n, Ey_n, Ez_n;
            q, rmax = 4, project_coulomb = true)
        @test eltype(st_n) === T && st_n.Ax isa Array{T, 3} && st_n.Ez_perp isa Array{T, 3}
        @test nyq_x(st_n.Ax) < tol_nyq
        @test nyq_x(st_n.Ex_perp) < tol_nyq
        @test nyq_y(st_n.Ay) < tol_nyq
        @test nyq_y(st_n.Ey_perp) < tol_nyq
        @test nyq_z(st_n.Az) < tol_nyq
        @test nyq_z(st_n.Ez_perp) < tol_nyq
        # The other modes stay
        @test maximum(abs, st_n.Ax) > T(0.04) && maximum(abs, st_n.Ay) > T(0.03) &&
              maximum(abs, st_n.Az) > T(0.05)
        ws_n = CoadjointMaxwellWorkspace(st_n)
        method_n = CoadjointMaxwellSplitting(order; diamagnetic)
        for _ in 1:3
            coadjoint_maxwell_step!(st_n, method_n, ws_n, T(0.1))
        end
        @test nyq_x(st_n.Ax) < tol_nyq
        @test nyq_x(st_n.Ex_perp) < tol_nyq
        @test nyq_y(st_n.Ay) < tol_nyq
        @test nyq_y(st_n.Ey_perp) < tol_nyq
        @test nyq_z(st_n.Az) < tol_nyq
        @test nyq_z(st_n.Ez_perp) < tol_nyq
    end
    # The current of each axis substep goes through the same projection: a current along the
    # axis that holds a Nyquist mode of that axis leaves no Nyquist mode in E_perp
    st_cur = CoadjointMaxwellState3D(basis, st_proj.U, st_proj.Λ, Z, Z, Z, Z, Z, Z; q)
    ws_cur = CoadjointMaxwellWorkspace(st_cur)
    for (axis, cur, nyq, fld) in ((1, Ax_n, nyq_x, :Ex_perp), (2, Ay_n, nyq_y, :Ey_perp),
        (3, Az_n, nyq_z, :Ez_perp))
        fill!(VlasovMethods._axis_current(ws_cur.data, Val(1)), zero(T))
        fill!(VlasovMethods._axis_current(ws_cur.data, Val(2)), zero(T))
        fill!(VlasovMethods._axis_current(ws_cur.data, Val(3)), zero(T))
        VlasovMethods._axis_current(ws_cur.data, Val(axis)) .= cur
        VlasovMethods._maxwell_apply_leray!(st_cur, ws_cur.data)
        @test getfield(st_cur, fld) isa Array{T, 3}
        @test nyq(getfield(st_cur, fld)) < tol_nyq
        # The other modes of the current pass
        @test maximum(abs, getfield(st_cur, fld)) > T(0.03)
    end

    # 3. Array vs callable agreement, view & mixed-precision acceptance, exact 3D curl B = ∇ × A
    Ax_m = T[T(0.14) * sin(ky0 * (y - ay)) * cos(kz0 * (z - az))
             for x in basis.x, y in basis.y, z in basis.z]
    Ay_m = T[T(0.12) * cos(kx0 * (x - ax)) * sin(kz0 * (z - az))
             for x in basis.x, y in basis.y, z in basis.z]
    Az_m = T[T(0.11) * sin(kx0 * (x - ax) + ky0 * (y - ay))
             for x in basis.x, y in basis.y, z in basis.z]
    Ex_m = T[T(0.08) * cos(kz0 * (z - az)) for x in basis.x, y in basis.y, z in basis.z]
    Ey_m = T[T(0.07) * sin(kx0 * (x - ax)) for x in basis.x, y in basis.y, z in basis.z]
    Ez_m = T[T(0.06) * cos(ky0 * (y - ay)) for x in basis.x, y in basis.y, z in basis.z]

    st_arr = CoadjointMaxwellState3D(basis, fx0, fy0, fz0,
        view(Ax_m, :, :, :), Float64.(Ay_m), Az_m, Ex_m, Ey_m, Ez_m;
        q, rmax = 6, project_coulomb = true)
    st_cal = CoadjointMaxwellState3D(basis, fx0, fy0, fz0,
        (x, y, z) -> T(0.14) * sin(ky0 * (T(y) - ay)) * cos(kz0 * (T(z) - az)),
        (x, y, z) -> T(0.12) * cos(kx0 * (T(x) - ax)) * sin(kz0 * (T(z) - az)),
        (x, y, z) -> T(0.11) * sin(kx0 * (T(x) - ax) + ky0 * (T(y) - ay)),
        (x, y, z) -> T(0.08) * cos(kz0 * (T(z) - az)),
        (x, y, z) -> T(0.07) * sin(kx0 * (T(x) - ax)),
        (x, y, z) -> T(0.06) * cos(ky0 * (T(y) - ay));
        q, rmax = 6, project_coulomb = true)
    for fld in (:Ax, :Ay, :Az, :Ex_perp, :Ey_perp, :Ez_perp)
        @test isapprox(getfield(st_arr, fld), getfield(st_cal, fld);
            rtol = 8 * eps(T), atol = 8 * eps(T))
    end
    @test isapprox(st_arr.Λ, st_cal.Λ; rtol = 64 * eps(T))

    # 4. Fields readout, exact 3D curl, Poisson/E_long/E, and copy isolation
    fields = @inferred coadjoint_maxwell_fields(st_arr)
    expected_fkeys = (
        :n, :ϕ, :Ex_long, :Ey_long, :Ez_long, :Ex, :Ey, :Ez,
        :Bx, :By, :Bz, :Ax, :Ay, :Az, :Ex_perp, :Ey_perp, :Ez_perp, :Jx, :Jy, :Jz)
    @test keys(fields) == expected_fkeys
    for k in expected_fkeys
        arr = getfield(fields, k)
        @test arr isa Array{T, 3}
        @test size(arr) == (Nx, Ny, Nz)
    end

    # Exact analytic 3D curl B = ∇ × A:
    # Bx = ∂_y Az - ∂_z Ay, By = ∂_z Ax - ∂_x Az, Bz = ∂_x Ay - ∂_y Ax
    Bx_exact = T[T(0.11) * ky0 * cos(kx0 * (x - ax) + ky0 * (y - ay)) -
                 T(0.12) * kz0 * cos(kx0 * (x - ax)) * cos(kz0 * (z - az))
                 for x in basis.x, y in basis.y, z in basis.z]
    By_exact = T[-T(0.14) * kz0 * sin(ky0 * (y - ay)) * sin(kz0 * (z - az)) -
                 T(0.11) * kx0 * cos(kx0 * (x - ax) + ky0 * (y - ay))
                 for x in basis.x, y in basis.y, z in basis.z]
    Bz_exact = T[-T(0.12) * kx0 * sin(kx0 * (x - ax)) * sin(kz0 * (z - az)) -
                 T(0.14) * ky0 * cos(ky0 * (y - ay)) * cos(kz0 * (z - az))
                 for x in basis.x, y in basis.y, z in basis.z]
    @test maximum(abs, Bx_exact) > T(1e-2)
    @test maximum(abs, By_exact) > T(1e-2)
    @test maximum(abs, Bz_exact) > T(1e-2)
    @test isapprox(fields.Bx, Bx_exact; rtol = tol_exact, atol = tol_exact)
    @test isapprox(fields.By, By_exact; rtol = tol_exact, atol = tol_exact)
    @test isapprox(fields.Bz, Bz_exact; rtol = tol_exact, atol = tol_exact)

    # Independent 3D DFT check for n, ϕ, E_long = -∇ϕ, E = E_long + E_perp
    inv_dV = inv(basis.dV)
    n_ind = T[inv_dV *
              sum(st_arr.Λ[a] * abs2(st_arr.U[i, j, l, a]) for a in 1:size(st_arr, 4))
              for i in 1:Nx, j in 1:Ny, l in 1:Nz]
    n_bar_ind = sum(n_ind) / T(Nx * Ny * Nz)
    @test isapprox(fields.n, n_ind; rtol = tol_exact, atol = tol_exact)
    ϕ_hat_ind = _dft3(fields.ϕ)
    @test abs(sum(fields.ϕ)) < tol_exact * max(one(T), maximum(abs, fields.ϕ))
    neg_lap_ϕ = real.(_idft3(basis.k2 .* ϕ_hat_ind))
    # The Poisson solve gives the Nyquist modes of the charge no potential
    n_hat_ind = _dft3(fields.n .- n_bar_ind)
    n_hat_ind[Nx ÷ 2 + 1, :, :] .= 0
    n_hat_ind[:, Ny ÷ 2 + 1, :] .= 0
    n_hat_ind[:, :, Nz ÷ 2 + 1] .= 0
    @test isapprox(neg_lap_ϕ, q .* real.(_idft3(n_hat_ind)); rtol = tol_exact, atol = tol_exact)

    Ex_l_ind = real.(_idft3(Complex{T}[(-im * basis.kx_d1[i]) * ϕ_hat_ind[i, j, l]
                                       for i in 1:Nx, j in 1:Ny, l in 1:Nz]))
    Ey_l_ind = real.(_idft3(Complex{T}[(-im * basis.ky_d1[j]) * ϕ_hat_ind[i, j, l]
                                       for i in 1:Nx, j in 1:Ny, l in 1:Nz]))
    Ez_l_ind = real.(_idft3(Complex{T}[(-im * basis.kz_d1[l]) * ϕ_hat_ind[i, j, l]
                                       for i in 1:Nx, j in 1:Ny, l in 1:Nz]))
    @test isapprox(fields.Ex_long, Ex_l_ind; rtol = tol_exact, atol = tol_exact)
    @test isapprox(fields.Ey_long, Ey_l_ind; rtol = tol_exact, atol = tol_exact)
    @test isapprox(fields.Ez_long, Ez_l_ind; rtol = tol_exact, atol = tol_exact)
    @test isapprox(fields.Ex, fields.Ex_long .+ fields.Ex_perp; rtol = tol_exact, atol = tol_exact)
    @test isapprox(fields.Ey, fields.Ey_long .+ fields.Ey_perp; rtol = tol_exact, atol = tol_exact)
    @test isapprox(fields.Ez, fields.Ez_long .+ fields.Ez_perp; rtol = tol_exact, atol = tol_exact)

    # Exact Weyl minimal-coupling currents J_d = q (v_d - q A_d) n on a 3D plane wave
    inv_sqrtN = inv(sqrt(T(Nx * Ny * Nz)))
    U_pw = Array{Complex{T}, 4}(undef, Nx, Ny, Nz, 1)
    for l in 1:Nz, j in 1:Ny, i in 1:Nx
        U_pw[i, j, l, 1] = inv_sqrtN *
                           cis(basis.kx[2] * basis.x[i] + basis.ky[2] * basis.y[j] +
                               basis.kz[2] * basis.z[l])
    end
    mass_pw = T(2.4)
    Ax_c = fill(T(0.17), Nx, Ny, Nz)
    Ay_c = fill(T(-0.23), Nx, Ny, Nz)
    Az_c = fill(T(0.31), Nx, Ny, Nz)
    st_pw = CoadjointMaxwellState3D(basis, U_pw, T[mass_pw], Ax_c, Ay_c, Az_c, Z, Z, Z; q)
    f_pw = coadjoint_maxwell_fields(st_pw)
    n_pw = mass_pw / (Lx * Ly * Lz)
    @test isapprox(f_pw.Jx, fill(q * (basis.vx[2] - q * T(0.17)) * n_pw, Nx, Ny, Nz);
        rtol = tol_exact, atol = tol_exact)
    @test isapprox(f_pw.Jy, fill(q * (basis.vy[2] - q * T(-0.23)) * n_pw, Nx, Ny, Nz);
        rtol = tol_exact, atol = tol_exact)
    @test isapprox(f_pw.Jz, fill(q * (basis.vz[2] - q * T(0.31)) * n_pw, Nx, Ny, Nz);
        rtol = tol_exact, atol = tol_exact)

    # Copy isolation on fields return and direct constructor inputs
    orig = _snapshot_maxwell_3d(st_arr)
    for fld in (:Ax, :Ay, :Az, :Ex_perp, :Ey_perp, :Ez_perp)
        getfield(fields, fld) .= T(99)
    end
    @test _matches_snapshot_3d_exact(st_arr, orig)

    U_in = copy(st_arr.U)
    Λ_in = copy(st_arr.Λ)
    Ax_in = copy(st_arr.Ax)
    Ay_in = copy(st_arr.Ay)
    Az_in = copy(st_arr.Az)
    Ex_in = copy(st_arr.Ex_perp)
    Ey_in = copy(st_arr.Ey_perp)
    Ez_in = copy(st_arr.Ez_perp)
    st_dir = CoadjointMaxwellState3D(
        basis, U_in, Λ_in, Ax_in, Ay_in, Az_in, Ex_in, Ey_in, Ez_in; q)
    U_in .= zero(Complex{T})
    Λ_in .= zero(T)
    Ax_in .= T(7)
    Ay_in .= T(8)
    Az_in .= T(9)
    Ex_in .= T(10)
    Ey_in .= T(11)
    Ez_in .= T(12)
    @test _matches_snapshot_3d_exact(st_dir, orig)

    # 5. Translated-grid invariance
    sx, sy, sz = T(50.0), T(-40.0), T(30.0)
    b_u = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar)
    b_s = CoadjointFourierBasis3D(
        (sx, sx + Lx), (sy, sy + Ly), (sz, sz + Lz), Nx, Ny, Nz; hbar)
    # The states keep all N = Nx Ny Nz orbitals. A cut between two close weights mixes the
    # orbitals on its two sides by the rounding error over their gap, and so moves the kinetic
    # energies; with no cut, no gap enters. A backward-stable SVD moves each singular value of
    # the factor B, U Λ U' = B B', by at most p(N) eps(T) σ₁, with p(N) = N taken here. The
    # invariants have degree at most 6 in B, the degree of the cubic Casimir.
    N_shift = Nx * Ny * Nz
    tol_shift = T(6 * N_shift) * eps(T)
    # A non-uniform A takes the dense factor, a uniform A the separable one
    dense_state(b) = _make_maxwell_3d_state(b; q, rmax = N_shift, rtol = zero(T))
    function separable_state(b)
        gx = _separable_axis_vm3d(
            T, b.Lx; a0 = first(b.x_domain), alpha = T(0.18), v_drift = T(0.15))
        gy = _separable_axis_vm3d(T, b.Ly; a0 = first(b.y_domain), alpha = T(0.14),
            v_drift = -T(0.12), use_sin = true)
        gz = _separable_axis_vm3d(
            T, b.Lz; a0 = first(b.z_domain), alpha = T(0.16), v_drift = T(0.10))
        return CoadjointMaxwellState3D(
            b, gx, gy, gz, Ax_c, Ay_c, Az_c, Z, Z, Z; q, rmax = N_shift, rtol = zero(T))
    end
    for make_state in (dense_state, separable_state)
        inv_u = coadjoint_maxwell_invariants(make_state(b_u))
        inv_s = coadjoint_maxwell_invariants(make_state(b_s))
        for k in (:mass, :energy_kinetic_x, :energy_kinetic_y, :energy_kinetic_z,
            :energy_E_long, :energy_E_perp, :energy_B, :purity_casimir, :cubic_casimir)
            @test isapprox(getfield(inv_u, k), getfield(inv_s, k); rtol = tol_shift)
        end
    end

    # 6. Zero/negative clipping, truncation, and rescale_mass
    st_zero = CoadjointMaxwellState3D(
        basis, (x, v) -> -one(T), fy0, fz0, Z, Z, Z, Z, Z, Z; q)
    @test size(st_zero) == (Nx, Ny, Nz, 1)
    @test st_zero.Λ == T[zero(T)]
    @test coadjoint_maxwell_invariants(st_zero).max_orthonormality_error == zero(T)

    st_full = CoadjointMaxwellState3D(
        basis, fx0, fy0, fz0, Z, Z, Z, Z, Z, Z; q, rmax = Nx * Ny * Nz, rtol = zero(T))
    st_res = CoadjointMaxwellState3D(
        basis, fx0, fy0, fz0, Z, Z, Z, Z, Z, Z;
        q, rmax = 2, rtol = zero(T), rescale_mass = true)
    st_unres = CoadjointMaxwellState3D(
        basis, fx0, fy0, fz0, Z, Z, Z, Z, Z, Z;
        q, rmax = 2, rtol = zero(T), rescale_mass = false)
    @test size(st_res, 4) == 2
    @test isapprox(coadjoint_maxwell_invariants(st_res).mass,
        coadjoint_maxwell_invariants(st_full).mass; rtol = tol_exact)
    @test coadjoint_maxwell_invariants(st_unres).mass <
          coadjoint_maxwell_invariants(st_full).mass
end

@testset "CoadjointMaxwellState3D invariants, Nyquist energy_B, 3D kinetic energy, and Casimirs, $T" for T in (
    Float64, Float32)
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    Nx, Ny, Nz = 6, 4, 4
    hbar = T(0.9)
    q = T(-1.4)
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar)
    # The stage counts of the construction testset above: s = 8 for the field chain, s = 4 for
    # a divergence.
    tol_exact = _roundoff_tol(T, 8, Nx * Ny * Nz)
    tol_div = _roundoff_tol(T, 4, Nx * Ny * Nz)

    st = _make_maxwell_3d_state(basis; q, rmax = 6)
    invs = @inferred coadjoint_maxwell_invariants(st)
    expected_ikeys = (
        :mass, :energy_kinetic_x, :energy_kinetic_y, :energy_kinetic_z, :energy_kinetic,
        :energy_E_long, :energy_E_perp, :energy_B, :energy,
        :purity_casimir, :cubic_casimir,
        :div_B_error, :div_A_error, :div_E_perp_error, :max_orthonormality_error)
    @test keys(invs) == expected_ikeys
    for k in expected_ikeys
        @test typeof(getfield(invs, k)) === T
        @test isfinite(getfield(invs, k))
    end
    @test invs.energy_kinetic ===
          (invs.energy_kinetic_x + invs.energy_kinetic_y) + invs.energy_kinetic_z
    @test invs.energy ===
          ((invs.energy_kinetic + invs.energy_E_long) + invs.energy_E_perp) + invs.energy_B

    # Analytic 3D magnetic energy matches 0.5 * ∫ |B|^2 dV for divergence-free non-Nyquist A
    flds = coadjoint_maxwell_fields(st)
    eb_from_B = T(0.5) * basis.dV *
                (sum(abs2, flds.Bx) + sum(abs2, flds.By) + sum(abs2, flds.Bz))
    @test isapprox(invs.energy_B, eb_from_B; rtol = tol_exact)
    # A round-off check only: div_B_error is round-off for every A
    @test invs.div_B_error < tol_div

    # Analytic 3D Peierls kinetic energy across all three axes (including energy_kinetic_z)
    inv_sqrtN = inv(sqrt(T(Nx * Ny * Nz)))
    kx1, ky1, kz1 = basis.kx[2], basis.ky[2], basis.kz[2]
    ax_bar0, ay_bar0, az_bar0 = T(0.21), T(-0.17), T(0.29)
    # Add pure-gradient gauge terms ∂_d Λ_d(x_d) to test Peierls gauge covariance along all 3 axes
    lam_x(x) = T(0.15) * sin(kx1 * x)
    lam_y(y) = T(-0.12) * cos(ky1 * y)
    lam_z(z) = T(0.18) * sin(kz1 * z)
    Ax_g = T[ax_bar0 + T(0.15) * kx1 * cos(kx1 * x)
             for x in basis.x, y in basis.y, z in basis.z]
    Ay_g = T[ay_bar0 + T(0.12) * ky1 * sin(ky1 * y)
             for x in basis.x, y in basis.y, z in basis.z]
    Az_g = T[az_bar0 + T(0.18) * kz1 * cos(kz1 * z)
             for x in basis.x, y in basis.y, z in basis.z]
    U_g = Array{Complex{T}, 4}(undef, Nx, Ny, Nz, 1)
    for l in 1:Nz, j in 1:Ny, i in 1:Nx
        phase_g = q * (lam_x(basis.x[i]) + lam_y(basis.y[j]) + lam_z(basis.z[l])) / hbar
        U_g[i, j, l, 1] = inv_sqrtN *
                          cis(kx1 * basis.x[i] + ky1 * basis.y[j] + kz1 * basis.z[l] +
                              phase_g)
    end
    mass_g = T(2.5)
    Z = zeros(T, Nx, Ny, Nz)
    st_g = CoadjointMaxwellState3D(basis, U_g, T[mass_g], Ax_g, Ay_g, Az_g, Z, Z, Z; q)
    inv_g = coadjoint_maxwell_invariants(st_g)
    ekx_ref = T(0.5) * mass_g * (basis.vx[2] - q * ax_bar0)^2
    eky_ref = T(0.5) * mass_g * (basis.vy[2] - q * ay_bar0)^2
    ekz_ref = T(0.5) * mass_g * (basis.vz[2] - q * az_bar0)^2
    @test ekx_ref > T(0.1) && eky_ref > T(0.1) && ekz_ref > T(0.1)
    @test isapprox(inv_g.energy_kinetic_x, ekx_ref; rtol = tol_exact)
    @test isapprox(inv_g.energy_kinetic_y, eky_ref; rtol = tol_exact)
    @test isapprox(inv_g.energy_kinetic_z, ekz_ref; rtol = tol_exact)
    @test isapprox(inv_g.energy_kinetic, ekx_ref + eky_ref + ekz_ref; rtol = tol_exact)

    # Nyquist-mode energy_B uses full basis.k2 even when B == 0
    nx_nyq = Nx ÷ 2 + 1
    ny_nyq = Ny ÷ 2 + 1
    nz_nyq = Nz ÷ 2 + 1
    Ax_nyq = T[T(0.5) * (isodd(i) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny, l in 1:Nz]
    Ay_nyq = T[T(0.35) * (isodd(j) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny, l in 1:Nz]
    Az_nyq = T[T(0.25) * (isodd(l) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny, l in 1:Nz]
    U_unit = zeros(Complex{T}, Nx, Ny, Nz, 1)
    U_unit[1, 1, 1, 1] = one(Complex{T})
    st_nyq = CoadjointMaxwellState3D(
        basis, U_unit, T[zero(T)], Ax_nyq, Ay_nyq, Az_nyq, Z, Z, Z; q)
    f_nyq = coadjoint_maxwell_fields(st_nyq)
    @test maximum(abs, f_nyq.Bx) < tol_exact
    @test maximum(abs, f_nyq.By) < tol_exact
    @test maximum(abs, f_nyq.Bz) < tol_exact
    inv_nyq = coadjoint_maxwell_invariants(st_nyq)
    expected_EB = T(0.5) * (Lx * Ly * Lz) *
                  (basis.k2[nx_nyq, 1, 1] * T(0.5)^2 +
                   basis.k2[1, ny_nyq, 1] * T(0.35)^2 +
                   basis.k2[1, 1, nz_nyq] * T(0.25)^2)
    @test expected_EB > one(T)
    @test isapprox(inv_nyq.energy_B, expected_EB; rtol = tol_exact)

    # Exact 3D Casimirs (16π^3 ħ^3 and 192π^6 ħ^6) vs BigFloat
    U_mat = reshape(st.U, Nx * Ny * Nz, size(st.U, 4))
    G_big = Matrix{Complex{BigFloat}}(U_mat)' * Matrix{Complex{BigFloat}}(U_mat)
    M_big = G_big * Diagonal(BigFloat.(st.Λ))
    hb_big = BigFloat(hbar)
    c2_ref = T(real(tr(M_big * M_big)) / (16 * big(π)^3 * hb_big^3))
    c3_ref = T(real(tr(M_big * M_big * M_big)) / (192 * big(π)^6 * hb_big^6))
    @test isapprox(invs.purity_casimir, c2_ref; rtol = tol_exact)
    @test isapprox(invs.cubic_casimir, c3_ref; rtol = tol_exact)
end

@testset "CoadjointMaxwellState3D input validation and workspace guards, $T" for T in (
    Float64, Float32)
    Nx, Ny, Nz = 4, 4, 4
    basis = CoadjointFourierBasis3D(
        (zero(T), T(4π)), (zero(T), T(3π)), (zero(T), T(2.5π)), Nx, Ny, Nz; hbar = one(T))
    U = zeros(Complex{T}, Nx, Ny, Nz, 2)
    U[1, 1, 1, 1] = one(Complex{T})
    U[2, 1, 1, 2] = one(Complex{T})
    Λ = T[T(1.0), T(0.5)]
    Z = zeros(T, Nx, Ny, Nz)
    fx = _separable_axis_vm3d(T, basis.Lx; alpha = T(0.1))
    fy = _separable_axis_vm3d(T, basis.Ly; alpha = T(0.1))
    fz = _separable_axis_vm3d(T, basis.Lz; alpha = T(0.1))

    # 1-based indexing checks on all 8 direct arguments + separable field arguments
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState3D(
        basis, OffsetArray(U, 0:(Nx - 1), 1:Ny, 1:Nz, 1:2), Λ, Z, Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState3D(
        basis, U, OffsetArray(Λ, 0:1), Z, Z, Z, Z, Z, Z)
    Z_off = OffsetArray(Z, 0:(Nx - 1), 1:Ny, 1:Nz)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState3D(
        basis, U, Λ, Z_off, Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z_off, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z_off, Z, Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z_off, Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z, Z_off, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z, Z, Z_off)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState3D(
        basis, fx, fy, fz, Z_off, Z, Z, Z, Z, Z)

    # Shape checks -> DimensionMismatch
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState3D: U has spatial size" CoadjointMaxwellState3D(
        basis, zeros(Complex{T}, Nx + 1, Ny, Nz, 2), Λ, Z, Z, Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState3D: Λ has length" CoadjointMaxwellState3D(
        basis, U, T[one(T)], Z, Z, Z, Z, Z, Z)
    Z_bad = zeros(T, Nx + 1, Ny, Nz)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState3D: Ax has size" CoadjointMaxwellState3D(
        basis, U, Λ, Z_bad, Z, Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState3D: Ay has size" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z_bad, Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState3D: Az has size" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z_bad, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState3D: Ex_perp has size" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z_bad, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState3D: Ey_perp has size" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z, Z_bad, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState3D: Ez_perp has size" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z, Z, Z_bad)

    # Out-of-range rank -> ArgumentError
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: rank R = 0 must lie in 1:" CoadjointMaxwellState3D(
        basis, zeros(Complex{T}, Nx, Ny, Nz, 0), T[], Z, Z, Z, Z, Z, Z)
    N_tot = length(basis)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: rank R =" CoadjointMaxwellState3D(
        basis, zeros(Complex{T}, Nx, Ny, Nz, N_tot + 1), zeros(T, N_tot + 1),
        Z, Z, Z, Z, Z, Z)

    # Charge q validation
    for bad_q in (zero(T), -zero(T), T(NaN), T(Inf), -T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: q" CoadjointMaxwellState3D(
            basis, U, Λ, Z, Z, Z, Z, Z, Z; q = bad_q)
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: q" CoadjointMaxwellState3D(
            basis, fx, fy, fz, Z, Z, Z, Z, Z, Z; q = bad_q)
    end

    # Concrete Bool / Complex{Bool} array rejection on U, Λ, and all 6 fields
    U_bool = fill(true, Nx, Ny, Nz, 2)
    U_cbool = fill(Complex(true, false), Nx, Ny, Nz, 2)
    for bad_U in (U_bool, U_cbool)
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: U entries must be numeric, not Bool" CoadjointMaxwellState3D(
            basis, bad_U, Λ, Z, Z, Z, Z, Z, Z)
    end

    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Λ entries must be real numbers, not Bool" CoadjointMaxwellState3D(
        basis, U, Bool[true, false], Z, Z, Z, Z, Z, Z)

    Z_bool = fill(false, Nx, Ny, Nz)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax entries must be real numbers, not Bool" CoadjointMaxwellState3D(
        basis, U, Λ, Z_bool, Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ay entries must be real numbers, not Bool" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z_bool, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Az entries must be real numbers, not Bool" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z_bool, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ex_perp entries must be real numbers, not Bool" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z_bool, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ey_perp entries must be real numbers, not Bool" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z, Z_bool, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ez_perp entries must be real numbers, not Bool" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z, Z, Z_bool)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax_init entries must be real numbers, not Bool" CoadjointMaxwellState3D(
        basis, fx, fy, fz, Z_bool, Z, Z, Z, Z, Z)
    Z_real_bool = Real[zero(T) for _ in 1:Nx, _ in 1:Ny, _ in 1:Nz]
    Z_real_bool[Nx, Ny, Nz] = true
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax_init entries must be real numbers, not Bool" CoadjointMaxwellState3D(
        basis, fx, fy, fz, Z_real_bool, Z, Z, Z, Z, Z)
    Z_real_ok = Real[zero(T) for _ in 1:Nx, _ in 1:Ny, _ in 1:Nz]
    @test CoadjointMaxwellState3D(basis, fx, fy, fz, Z_real_ok, Z, Z, Z, Z, Z; rmax = 2) isa
          CoadjointMaxwellState3D{T}

    # Non-finite entries and negative Λ
    U_nan = copy(U)
    U_nan[1, 1, 1, 1] = Complex{T}(T(NaN), zero(T))
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: U contains non-finite" CoadjointMaxwellState3D(
        basis, U_nan, Λ, Z, Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Λ contains non-finite" CoadjointMaxwellState3D(
        basis, U, T[T(Inf), T(0.5)], Z, Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Λ entries must be non-negative" CoadjointMaxwellState3D(
        basis, U, T[T(1.0), -T(0.1)], Z, Z, Z, Z, Z, Z)
    Z_inf = copy(Z)
    Z_inf[1, 1, 1] = T(Inf)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax contains non-finite" CoadjointMaxwellState3D(
        basis, U, Λ, Z_inf, Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ay contains non-finite" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z_inf, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Az contains non-finite" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z_inf, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ex_perp contains non-finite" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z_inf, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ey_perp contains non-finite" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z, Z_inf, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ez_perp contains non-finite" CoadjointMaxwellState3D(
        basis, U, Λ, Z, Z, Z, Z, Z, Z_inf)

    # Separable constructor guards (rmax, rtol, non-real/non-finite f & field callables)
    for bad_rmax in (0, -1, N_tot + 1, true, false)
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: rmax" CoadjointMaxwellState3D(
            basis, fx, fy, fz, Z, Z, Z, Z, Z, Z; rmax = bad_rmax)
    end
    for bad_rtol in (-T(1e-3), T(NaN), T(Inf), true, false)
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: rtol" CoadjointMaxwellState3D(
            basis, fx, fy, fz, Z, Z, Z, Z, Z, Z; rtol = bad_rtol)
    end
    for bad_f in ((x, v) -> 1.0 + 2.0im, (x, v) -> "bad")
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: fx must return a real number" CoadjointMaxwellState3D(
            basis, bad_f, fy, fz, Z, Z, Z, Z, Z, Z)
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: fy must return a real number" CoadjointMaxwellState3D(
            basis, fx, bad_f, fz, Z, Z, Z, Z, Z, Z)
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: fz must return a real number" CoadjointMaxwellState3D(
            basis, fx, fy, bad_f, Z, Z, Z, Z, Z, Z)
    end
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: fx returned non-finite" CoadjointMaxwellState3D(
        basis, (x, v) -> T(NaN), fy, fz, Z, Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax_init must be" CoadjointMaxwellState3D(
        basis, fx, fy, fz, 123, Z, Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellState3D: Ax_init must be a 3D array" CoadjointMaxwellState3D(
        basis, fx, fy, fz, zeros(T, Nx, Ny), Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax_init must have real entries" CoadjointMaxwellState3D(
        basis, fx, fy, fz, zeros(Complex{T}, Nx, Ny, Nz), Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax_init returned non-real value" CoadjointMaxwellState3D(
        basis, fx, fy, fz, (x, y, z) -> 1.0 + 1.0im, Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax_init returned non-real value" CoadjointMaxwellState3D(
        basis, fx, fy, fz, (x, y, z) -> true, Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax_init returned non-real value" CoadjointMaxwellState3D(
        basis, fx, fy, fz, (x, y, z) -> false, Z, Z, Z, Z, Z)

    # coadjoint_landau_maxwell_state reports its own caller name on invalid field inputs
    g3_ok(x, y, z) = one(T)
    F3_ok(E) = exp(-E)
    Fvz_ok(v) = exp(-T(0.5) * v^2)
    for (fields_bad, name) in (
        ((123, Z, Z, Z, Z, Z), "Ax_init"),
        ((Z, 123, Z, Z, Z, Z), "Ay_init"),
        ((Z, Z, 123, Z, Z, Z), "Az_init"),
        ((Z, Z, Z, 123, Z, Z), "Ex_perp_init"),
        ((Z, Z, Z, Z, 123, Z), "Ey_perp_init"),
        ((Z, Z, Z, Z, Z, 123), "Ez_perp_init"),
        ((Z_real_bool, Z, Z, Z, Z, Z), "Ax_init"),
        (((x, y, z) -> true, Z, Z, Z, Z, Z), "Ax_init"))
        @test_throws Regex("^ArgumentError: coadjoint_landau_maxwell_state: $name ") coadjoint_landau_maxwell_state(
            basis, g3_ok, F3_ok, Fvz_ok, fields_bad...)
    end
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax_init returned non-finite" CoadjointMaxwellState3D(
        basis, fx, fy, fz, (x, y, z) -> T(Inf), Z, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState3D: Ax_init contains non-finite" CoadjointMaxwellState3D(
        basis, fx, fy, fz, fill(T(Inf), Nx, Ny, Nz), Z, Z, Z, Z, Z)

    # Workspace constructor and compatibility guards
    st = _make_maxwell_3d_state(basis; q = T(-1.2), rmax = 4)
    ws = CoadjointMaxwellWorkspace(st)
    ws_b = CoadjointMaxwellWorkspace(basis, size(st, 4); q = st.q)
    @test typeof(ws) === typeof(ws_b)
    @test isconcretetype(typeof(ws))
    @test all(f -> isconcretetype(fieldtype(typeof(ws), f)), fieldnames(typeof(ws)))

    # Custom AbstractCoadjointBasis3D subtype accepted; non-basis and 1D basis rejected
    ws_custom = CoadjointMaxwellWorkspace(_CustomTestBasis3D{T}(), -one(T), 5, nothing)
    @test ws_custom isa CoadjointMaxwellWorkspace{T, _CustomTestBasis3D{T}, Nothing}
    @test ws_custom.basis isa VlasovMethods.AbstractCoadjointBasis3D{T}
    @test ws_custom.q === -one(T)
    @test ws_custom.n_cols == 5
    @test_throws r"^MethodError: no method matching (?:VlasovMethods\.)?CoadjointMaxwellWorkspace\(" CoadjointMaxwellWorkspace(
        [one(T)], -one(T), 5, nothing)
    @test_throws r"^MethodError: no method matching (?:VlasovMethods\.)?CoadjointMaxwellWorkspace\(" CoadjointMaxwellWorkspace(
        CoadjointFourierBasis((zero(T), T(4π)), 4; hbar = one(T)), -one(T), 5, nothing)

    for bad_r in (0, -1, N_tot + 1, true, false)
        @test_throws r"^ArgumentError: CoadjointMaxwellWorkspace:" CoadjointMaxwellWorkspace(
            basis, bad_r)
    end
    for bad_q in (zero(T), T(NaN), true)
        @test_throws r"^ArgumentError: CoadjointMaxwellWorkspace: q" CoadjointMaxwellWorkspace(
            basis, 2; q = bad_q)
    end

    snap = _snapshot_maxwell_3d(st)
    method = CoadjointMaxwellSplitting(2)

    # Wrong basis kind (1D and 2D workspaces)
    b1 = CoadjointFourierBasis((zero(T), T(4π)), 4; hbar = one(T))
    U1 = zeros(Complex{T}, 4, 2)
    U1[1, 1] = one(Complex{T})
    U1[2, 2] = one(Complex{T})
    st1 = CoadjointMaxwellState(b1, U1, T[one(T), one(T)], T[-one(T), one(T)],
        T[one(T), one(T)], [1:1, 2:2], zeros(T, 4), zeros(T, 4); q = st.q)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace basis kind" coadjoint_maxwell_step!(
        st, method, CoadjointMaxwellWorkspace(st1), T(0.1))
    b2 = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(3π)), 4, 4; hbar = one(T))
    st2 = CoadjointMaxwellState2D(b2, zeros(Complex{T}, 4, 4, 1), T[one(T)],
        zeros(T, 4, 4), zeros(T, 4, 4), zeros(T, 4, 4), zeros(T, 4, 4); q = st.q)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace basis kind" coadjoint_maxwell_step!(
        st, method, CoadjointMaxwellWorkspace(st2), T(0.1))

    # Wrong workspace data type (forged or cross-precision ws.data)
    ws_bad_data = CoadjointMaxwellWorkspace(basis, st.q, size(st, 4), nothing)
    T_other = T === Float64 ? Float32 : Float64
    b_other = CoadjointFourierBasis3D(
        (zero(T_other), T_other(4π)), (zero(T_other), T_other(3π)),
        (zero(T_other), T_other(2.5π)), Nx, Ny, Nz; hbar = one(T_other))
    ws_other_prec = CoadjointMaxwellWorkspace(b_other, size(st, 4); q = T_other(st.q))
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace element type" coadjoint_maxwell_step!(
        st, method, ws_other_prec, T(0.1))
    ws_cross_data = CoadjointMaxwellWorkspace(basis, st.q, size(st, 4), ws_other_prec.data)
    for (ws_bad, expected_label) in (
        (ws_bad_data, "(Nothing)"),
        (ws_cross_data, "(_MaxwellFourierNDWorkspaceData{3, $T_other})"))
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

    # Wrong grid size, domains, hbar, charge, rank
    for (nx2, ny2, nz2) in ((Nx + 2, Ny, Nz), (Nx, Ny + 2, Nz), (Nx, Ny, Nz + 2))
        ws_sz = CoadjointMaxwellWorkspace(
            CoadjointFourierBasis3D(
                basis.x_domain, basis.y_domain, basis.z_domain, nx2, ny2, nz2;
                hbar = basis.hbar),
            size(st, 4); q = st.q)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace grid size" coadjoint_maxwell_step!(
            st, method, ws_sz, T(0.1))
    end
    ws_xd = CoadjointMaxwellWorkspace(
        CoadjointFourierBasis3D(
            (-basis.Lx / T(2), basis.Lx / T(2)), basis.y_domain, basis.z_domain,
            Nx, Ny, Nz; hbar = basis.hbar),
        size(st, 4); q = st.q)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace x_domain" coadjoint_maxwell_step!(
        st, method, ws_xd, T(0.1))
    ws_yd = CoadjointMaxwellWorkspace(
        CoadjointFourierBasis3D(
            basis.x_domain, (zero(T), T(2) * basis.Ly), basis.z_domain,
            Nx, Ny, Nz; hbar = basis.hbar),
        size(st, 4); q = st.q)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace y_domain" coadjoint_maxwell_step!(
        st, method, ws_yd, T(0.1))
    ws_zd = CoadjointMaxwellWorkspace(
        CoadjointFourierBasis3D(
            basis.x_domain, basis.y_domain, (zero(T), T(2) * basis.Lz),
            Nx, Ny, Nz; hbar = basis.hbar),
        size(st, 4); q = st.q)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace z_domain" coadjoint_maxwell_step!(
        st, method, ws_zd, T(0.1))
    ws_hb = CoadjointMaxwellWorkspace(
        CoadjointFourierBasis3D(
            basis.x_domain, basis.y_domain, basis.z_domain,
            Nx, Ny, Nz; hbar = T(1.5) * basis.hbar),
        size(st, 4); q = st.q)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace hbar" coadjoint_maxwell_step!(
        st, method, ws_hb, T(0.1))
    ws_q = CoadjointMaxwellWorkspace(basis, size(st, 4); q = -st.q)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace charge q" coadjoint_maxwell_step!(
        st, method, ws_q, T(0.1))
    ws_rk = CoadjointMaxwellWorkspace(basis, size(st, 4) == 1 ? 2 : size(st, 4) - 1; q = st.q)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: workspace rank" coadjoint_maxwell_step!(
        st, method, ws_rk, T(0.1))

    # Non-finite / Bool τ and Float32 overflow of τ / tol
    for bad_τ in (T(NaN), T(Inf), -T(Inf))
        @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_maxwell_step!(
            st, method, ws, bad_τ)
    end
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: step τ must be a real number, got Bool" coadjoint_maxwell_step!(
        st, method, ws, true)
    if T === Float32
        @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_maxwell_step!(
            st, method, ws, 1.0e40)
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: tol must convert to a finite non-negative" coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(2; tol = 1.0e40), ws, T(0.1))
    end
    @test _matches_snapshot_3d_exact(st, snap)

    # Zero step is a no-op returning st
    for zτ in (zero(T), -zero(T))
        ret = coadjoint_maxwell_step!(st, method, ws, zτ)
        @test ret === st
        @test _matches_snapshot_3d_exact(st, snap)
    end

    # Non-finite fields or negative Λ at step time leave state unchanged
    for (fld, pat) in (
        (:U, r"^ArgumentError: coadjoint_maxwell_step!: st\.U contains non-finite"),
        (:Λ, r"^ArgumentError: coadjoint_maxwell_step!: st\.Λ contains non-finite"),
        (:Ax, r"^ArgumentError: coadjoint_maxwell_step!: st\.Ax contains non-finite"),
        (:Ay, r"^ArgumentError: coadjoint_maxwell_step!: st\.Ay contains non-finite"),
        (:Az, r"^ArgumentError: coadjoint_maxwell_step!: st\.Az contains non-finite"),
        (:Ex_perp,
        r"^ArgumentError: coadjoint_maxwell_step!: st\.Ex_perp contains non-finite"),
        (:Ey_perp,
        r"^ArgumentError: coadjoint_maxwell_step!: st\.Ey_perp contains non-finite"),
        (:Ez_perp,
        r"^ArgumentError: coadjoint_maxwell_step!: st\.Ez_perp contains non-finite")
    )
        st_b = _copy_maxwell_3d(st)
        arr = getfield(st_b, fld)
        arr[1] = fld === :U ? Complex{T}(T(NaN), zero(T)) : T(Inf)
        @test_throws pat coadjoint_maxwell_step!(st_b, method, ws, T(0.1))
    end
    st_neg = _copy_maxwell_3d(st)
    st_neg.Λ[1] = -T(0.01)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: st\.Λ entries must be non-negative" coadjoint_maxwell_step!(
        st_neg, method, ws, T(0.1))

    # The array fields are const: rebinding throws, in-place writes work
    st_c = _copy_maxwell_3d(st)
    @test_throws r"^setfield!: const field \.U of type" (st_c.U = copy(st_c.U))
    @test_throws r"^setfield!: const field \.Λ of type" (st_c.Λ = copy(st_c.Λ))
    @test_throws r"^setfield!: const field \.Ax of type" (st_c.Ax = copy(st_c.Ax))
    @test_throws r"^setfield!: const field \.Ay of type" (st_c.Ay = copy(st_c.Ay))
    @test_throws r"^setfield!: const field \.Az of type" (st_c.Az = copy(st_c.Az))
    @test_throws r"^setfield!: const field \.Ex_perp of type" (st_c.Ex_perp = copy(st_c.Ex_perp))
    @test_throws r"^setfield!: const field \.Ey_perp of type" (st_c.Ey_perp = copy(st_c.Ey_perp))
    @test_throws r"^setfield!: const field \.Ez_perp of type" (st_c.Ez_perp = copy(st_c.Ez_perp))
    st_c.U .= st_c.U
    st_c.Λ .= st_c.Λ
    st_c.Az .= st_c.Az
    @test st_c.U == st.U && st_c.Λ == st.Λ && st_c.Az == st.Az

    # A resized st.Λ throws on fields / invariants / workspace / step
    st_reb = _copy_maxwell_3d(st)
    push!(st_reb.Λ, zero(T))
    @test_throws r"^DimensionMismatch: coadjoint_maxwell_fields: st\.Λ has length" coadjoint_maxwell_fields(st_reb)
    @test_throws r"^DimensionMismatch: coadjoint_maxwell_invariants: st\.Λ has length" coadjoint_maxwell_invariants(st_reb)
    @test_throws r"^DimensionMismatch: CoadjointMaxwellWorkspace: st\.Λ has length" CoadjointMaxwellWorkspace(st_reb)
    @test_throws r"^DimensionMismatch: coadjoint_maxwell_step!: st\.Λ has length" coadjoint_maxwell_step!(
        st_reb, method, ws, T(0.1))
end

@testset "5-piece Peierls-Coulomb step: Strang-2 & Yoshida-4 orders, diamagnetic parity, conservation, and reversibility, $T" for T in (
    Float64, Float32)
    Lx, Ly, Lz = T(4π), T(3.5π), T(3π)
    Nx, Ny, Nz = 6, 4, 4
    hbar = T(1.1)
    q = T(-1.3)
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar)
    st0 = _make_maxwell_3d_state(basis; q, rmax = 4)
    ws = CoadjointMaxwellWorkspace(st0)
    inv0 = coadjoint_maxwell_invariants(st0)
    @test typeof(inv0.energy) === T

    # A Yoshida-4 step is 3 Strang steps of 9 substeps, each substep a forward and an inverse
    # transform of the field and of the potential (4 stages): 108 stages per step.
    # tol_cons: the longest run is 5 Yoshida steps (s = 540); tol_rev: +dt then -dt (s = 216).
    # Observed maxima over both precisions: 64.0 eps and 56.9 eps, against 3556 eps and 1422 eps.
    tol_cons = _roundoff_tol(T, 5 * 108, Nx * Ny * Nz)
    tol_rev = _roundoff_tol(T, 2 * 108, Nx * Ny * Nz)

    # 1. Strang-2 (p ∈ [1.9, 2.1]) and Yoshida-4 (p ∈ [3.8, 4.2], [3.8, 4.3] for the first
    #    Float32 field pair) in BOTH Float64 and Float32 across BOTH diamagnetic ∈ (true, false)
    T_final = T(0.24)
    n_ref = T === Float64 ? 32 : 16
    st_ref = _copy_maxwell_3d(st0)
    m4_ref = CoadjointMaxwellSplitting(4; diamagnetic = true)
    dt_ref = T_final / T(n_ref)
    for _ in 1:n_ref
        coadjoint_maxwell_step!(st_ref, m4_ref, ws, dt_ref)
    end
    f_ref = coadjoint_maxwell_fields(st_ref)
    B_ref_norm = sqrt(sum(abs2, f_ref.Bx) + sum(abs2, f_ref.By) + sum(abs2, f_ref.Bz))
    U_ref_norm = norm(st_ref.U)
    @test typeof(B_ref_norm) === T && B_ref_norm > T(1e-2)

    function _state_err(
            ord::Int, dia::Bool, nsteps::Int, T_end, st_target, f_target, Bn, Un)
        st = _copy_maxwell_3d(st0)
        m = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
        dt = T_end / T(nsteps)
        for _ in 1:nsteps
            coadjoint_maxwell_step!(st, m, ws, dt)
        end
        f = coadjoint_maxwell_fields(st)
        err_B = sqrt(sum(abs2, f.Bx .- f_target.Bx) + sum(abs2, f.By .- f_target.By) +
                     sum(abs2, f.Bz .- f_target.Bz)) / Bn
        err_U = norm(st.U .- st_target.U) / Un
        return err_B, err_U
    end

    # Use T_final_4 = 0.8 in Float32 so 4th-order errors stay cleanly above Float32 roundoff
    T_final_4 = T === Float64 ? T_final : T(0.8)
    st_ref_4 = if T === Float64
        st_ref
    else
        st_r4 = _copy_maxwell_3d(st0)
        dt_r4 = T_final_4 / T(32)
        for _ in 1:32
            coadjoint_maxwell_step!(st_r4, m4_ref, ws, dt_r4)
        end
        st_r4
    end
    f_ref_4 = T === Float64 ? f_ref : coadjoint_maxwell_fields(st_ref_4)
    B_ref_norm_4 = sqrt(
        sum(abs2, f_ref_4.Bx) + sum(abs2, f_ref_4.By) + sum(abs2, f_ref_4.Bz))
    U_ref_norm_4 = norm(st_ref_4.U)

    for dia in (true, false)
        e2a_B, e2a_U = _state_err(2, dia, 2, T_final, st_ref, f_ref, B_ref_norm, U_ref_norm)
        e2b_B, e2b_U = _state_err(2, dia, 4, T_final, st_ref, f_ref, B_ref_norm, U_ref_norm)
        e2c_B, e2c_U = _state_err(2, dia, 8, T_final, st_ref, f_ref, B_ref_norm, U_ref_norm)
        @test typeof(e2a_B) === T && typeof(e2a_U) === T
        @test 1.9 <= log2(e2a_B / e2b_B) <= 2.1
        @test 1.9 <= log2(e2b_B / e2c_B) <= 2.1
        @test 1.9 <= log2(e2a_U / e2b_U) <= 2.1
        @test 1.9 <= log2(e2b_U / e2c_U) <= 2.1

        e4a_B, e4a_U = _state_err(
            4, dia, 2, T_final_4, st_ref_4, f_ref_4, B_ref_norm_4, U_ref_norm_4)
        e4b_B, e4b_U = _state_err(
            4, dia, 4, T_final_4, st_ref_4, f_ref_4, B_ref_norm_4, U_ref_norm_4)
        e4c_B, e4c_U = _state_err(
            4, dia, 8, T_final_4, st_ref_4, f_ref_4, B_ref_norm_4, U_ref_norm_4)
        @test typeof(e4a_B) === T && typeof(e4a_U) === T
        # With T_final_4 = 0.8, the pair of 2 and 4 steps (τ = 0.4, 0.2) is not yet asymptotic:
        # a Float64 run of the same steps gives 4.22 for the field without diamagnetism, so the
        # excess over 4 is truncation, not round-off, and the upper bound of this pair is 4.3
        @test 3.8 <= log2(e4a_B / e4b_B) <= (T === Float64 ? 4.2 : 4.3)
        @test 3.8 <= log2(e4b_B / e4c_B) <= 4.2
        @test 3.8 <= log2(e4a_U / e4b_U) <= 4.2
        @test 3.8 <= log2(e4b_U / e4c_U) <= 4.2
    end

    # 2. Diamagnetic vs non-diamagnetic O(τ^2) agreement (checks diamagnetic sign)
    #
    # Truncation bound, a priori, from the linear cold-plasma model of one transverse mode k in
    # the coordinates (ωA, E), ω² = k² + ωp². The diamagnetic step rotates the mode exactly at ω;
    # the non-diamagnetic Strang step is R(τ/2) K(τ) R(τ/2), the vacuum rotation R at k and the
    # plasma kick E += τ ωp² A. With δ = max_k ‖E row of (RKR)^n - exact rotation by ω T_final‖
    # and ωp² = q² max(n), the largest local plasma frequency, the relative field difference is
    # d_E ≤ δ sqrt(ω_max² ‖A0‖² + ‖E0‖²) / ‖E_f‖. Observed in both precisions at n = 2 and 4:
    # 1.42e-3 and 3.53e-4, against bounds 1.55e-2 and 3.82e-3.
    ωp2_dia = Float64(q)^2 * Float64(maximum(coadjoint_maxwell_fields(st0).n))
    ks_dia = sqrt.(unique(Float64.(basis.k2)))
    ω2max_dia = maximum(ks_dia)^2 + ωp2_dia
    A0_dia = sqrt(sum(abs2, st0.Ax) + sum(abs2, st0.Ay) + sum(abs2, st0.Az))
    E0_dia = sqrt(sum(abs2, st0.Ex_perp) + sum(abs2, st0.Ey_perp) + sum(abs2, st0.Ez_perp))
    function _strang_em_error(k, h, n)
        ω = sqrt(k^2 + ωp2_dia)
        c, s = cos(k * h / 2), sin(k * h / 2)
        R = iszero(k) ? [1.0 -h/2; 0.0 1.0] : [c -s/k; k*s c]
        D = [ω 0.0; 0.0 1.0]
        S = D * (R * [1.0 0.0; h*ωp2_dia 1.0] * R) / D
        X = [cos(ω * n * h) -sin(ω * n * h); sin(ω * n * h) cos(ω * n * h)]
        return norm((S ^ n - X)[2, :])
    end
    diffs_dia = T[]
    bounds_dia = T[]
    for nsteps in (2, 4)
        dt = T_final / T(nsteps)
        st_t = _copy_maxwell_3d(st0)
        st_f = _copy_maxwell_3d(st0)
        m_t = CoadjointMaxwellSplitting(2; diamagnetic = true)
        m_f = CoadjointMaxwellSplitting(2; diamagnetic = false)
        for _ in 1:nsteps
            coadjoint_maxwell_step!(st_t, m_t, ws, dt)
            coadjoint_maxwell_step!(st_f, m_f, ws, dt)
        end
        d_E = sqrt(sum(abs2, st_t.Ex_perp .- st_f.Ex_perp) +
                   sum(abs2, st_t.Ey_perp .- st_f.Ey_perp) +
                   sum(abs2, st_t.Ez_perp .- st_f.Ez_perp)) /
              sqrt(sum(abs2, st_f.Ex_perp) + sum(abs2, st_f.Ey_perp) +
                   sum(abs2, st_f.Ez_perp))
        push!(diffs_dia, d_E)
        δ = maximum(k -> _strang_em_error(k, Float64(dt), nsteps), ks_dia)
        E_f = sqrt(sum(abs2, st_f.Ex_perp) + sum(abs2, st_f.Ey_perp) +
                   sum(abs2, st_f.Ez_perp))
        push!(bounds_dia, T(δ * sqrt(ω2max_dia * A0_dia^2 + E0_dia^2) / E_f))
    end
    @test eltype(diffs_dia) === T
    @test diffs_dia[1] < bounds_dia[1]
    @test diffs_dia[2] < bounds_dia[2]
    @test 1.85 <= log2(diffs_dia[1] / diffs_dia[2]) <= 2.15

    # 3. Multi-step conservation (including 3D Leray projection) and time-reversibility
    for (ord, dia) in Iterators.product((2, 4), (true, false))
        method = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
        st = _copy_maxwell_3d(st0)
        dt = T(0.12)
        coadjoint_maxwell_step!(st, method, ws, dt)
        @test norm(st.U - st0.U) > T(1e-3)
        @test norm(st.Ax - st0.Ax) > T(1e-4)
        @test norm(st.Ay - st0.Ay) > T(1e-4)
        @test norm(st.Az - st0.Az) > T(1e-4)
        @test norm(st.Ex_perp - st0.Ex_perp) > T(1e-4)
        @test norm(st.Ey_perp - st0.Ey_perp) > T(1e-4)
        @test norm(st.Ez_perp - st0.Ez_perp) > T(1e-4)

        for _ in 1:4
            coadjoint_maxwell_step!(st, method, ws, dt)
        end
        inv_m = coadjoint_maxwell_invariants(st)
        a_scale = max(maximum(abs, st.Ax), maximum(abs, st.Ay), maximum(abs, st.Az), one(T))
        e_scale = max(
            maximum(abs, st.Ex_perp), maximum(abs, st.Ey_perp), maximum(abs, st.Ez_perp),
            one(T))
        @test abs(inv_m.mass - inv0.mass) / inv0.mass < tol_cons
        @test abs(inv_m.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir <
              tol_cons
        @test abs(inv_m.cubic_casimir - inv0.cubic_casimir) / inv0.cubic_casimir < tol_cons
        # div_B_error is round-off for every state and says nothing about the step; the
        # discrete continuity of the step has its own testset
        @test inv_m.div_B_error / a_scale < tol_cons
        @test inv_m.div_A_error / a_scale < tol_cons
        @test inv_m.div_E_perp_error / e_scale < tol_cons
        @test inv_m.max_orthonormality_error < tol_cons

        # Time-reversibility: +dt then -dt
        st_rev = _copy_maxwell_3d(st0)
        coadjoint_maxwell_step!(st_rev, method, ws, dt)
        coadjoint_maxwell_step!(st_rev, method, ws, -dt)
        @test norm(st_rev.U - st0.U) / norm(st0.U) < tol_rev
        for fld in (:Ax, :Ay, :Az, :Ex_perp, :Ey_perp, :Ez_perp)
            a0 = getfield(st0, fld)
            a1 = getfield(st_rev, fld)
            @test norm(a1 - a0) / max(norm(a0), one(T)) < tol_rev
        end
    end

    # 4. 3-argument convenience form matches 4-argument form
    st_3a = _copy_maxwell_3d(st0)
    st_4a = _copy_maxwell_3d(st0)
    m2 = CoadjointMaxwellSplitting(2)
    coadjoint_maxwell_step!(st_3a, m2, T(0.1))
    coadjoint_maxwell_step!(st_4a, m2, ws, T(0.1))
    @test isapprox(st_3a.U, st_4a.U; rtol = tol_cons)
    @test isapprox(st_3a.Az, st_4a.Az; rtol = tol_cons)
    @test isapprox(st_3a.Ez_perp, st_4a.Ez_perp; rtol = tol_cons)

    # 5. Dynamic ωp² recomputation, ωp-free uniform plasma oscillation, vacuum DC drift,
    #    and Nyquist H_EM trigonometric rotation
    U_unif = fill(Complex{T}(inv(sqrt(T(Nx * Ny * Nz)))), Nx, Ny, Nz, 1)
    Z = zeros(T, Nx, Ny, Nz)
    vol = Lx * Ly * Lz
    q_dyn = T(-1.5)
    st_dyn = CoadjointMaxwellState3D(
        basis, U_unif, T[vol], fill(T(0.4), Nx, Ny, Nz), Z, fill(T(-0.3), Nx, Ny, Nz),
        Z, Z, Z; q = q_dyn)
    ws_dyn = CoadjointMaxwellWorkspace(st_dyn)
    # Quadruple Λ after workspace creation -> ωp doubles from 1.5 to 3.0
    st_dyn.Λ .= T[T(4) * vol]
    ωp_new = abs(q_dyn) * T(2)
    dt_wp = T(1.7)  # ωp * dt = 5.1 > 2
    for _ in 1:6
        coadjoint_maxwell_step!(
            st_dyn, CoadjointMaxwellSplitting(2; diamagnetic = true), ws_dyn, dt_wp)
    end
    @test isapprox(st_dyn.Ax[1, 1, 1], T(0.4) * cos(ωp_new * T(6) * dt_wp);
        rtol = tol_cons, atol = tol_cons)
    @test isapprox(st_dyn.Ex_perp[1, 1, 1], T(0.4) * ωp_new * sin(ωp_new * T(6) * dt_wp);
        rtol = tol_cons, atol = tol_cons)
    @test isapprox(st_dyn.Az[1, 1, 1], T(-0.3) * cos(ωp_new * T(6) * dt_wp);
        rtol = tol_cons, atol = tol_cons)
    @test isapprox(st_dyn.Ez_perp[1, 1, 1], T(-0.3) * ωp_new * sin(ωp_new * T(6) * dt_wp);
        rtol = tol_cons, atol = tol_cons)

    # Vacuum DC linear drift (iszero(ω2) branch)
    st_dc = CoadjointMaxwellState3D(basis, U_unif, T[zero(T)],
        fill(T(0.5), Nx, Ny, Nz), fill(T(-0.3), Nx, Ny, Nz), fill(T(0.2), Nx, Ny, Nz),
        fill(T(0.1), Nx, Ny, Nz), fill(T(-0.2), Nx, Ny, Nz), fill(T(0.4), Nx, Ny, Nz);
        q = -one(T))
    coadjoint_maxwell_step!(
        st_dc, CoadjointMaxwellSplitting(2; diamagnetic = false), T(0.25))
    @test isapprox(st_dc.Ax, fill(T(0.5) - T(0.25) * T(0.1), Nx, Ny, Nz); rtol = tol_cons)
    @test isapprox(st_dc.Ay, fill(T(-0.3) - T(0.25) * T(-0.2), Nx, Ny, Nz); rtol = tol_cons)
    @test isapprox(st_dc.Az, fill(T(0.2) - T(0.25) * T(0.4), Nx, Ny, Nz); rtol = tol_cons)
    @test isapprox(st_dc.Ez_perp, fill(T(0.4), Nx, Ny, Nz); rtol = tol_cons)

    # Nyquist-mode H_EM rotation and energy conservation (including x and z Nyquist)
    nx_nyq, nz_nyq = Nx ÷ 2 + 1, Nz ÷ 2 + 1
    Ax_nyq = T[T(0.4) * (isodd(i) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny, l in 1:Nz]
    Az_nyq = T[T(0.3) * (isodd(l) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny, l in 1:Nz]
    Ex_nyq = T[T(0.2) * (isodd(i) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny, l in 1:Nz]
    Ez_nyq = T[-T(0.15) * (isodd(l) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny, l in 1:Nz]
    st_nyq = CoadjointMaxwellState3D(
        basis, U_unif, T[zero(T)], Ax_nyq, Z, Az_nyq, Ex_nyq, Z, Ez_nyq; q = -one(T))
    inv_nyq0 = coadjoint_maxwell_invariants(st_nyq)
    dt_nyq = T(0.31)
    coadjoint_maxwell_step!(
        st_nyq, CoadjointMaxwellSplitting(2; diamagnetic = false), dt_nyq)
    inv_nyq1 = coadjoint_maxwell_invariants(st_nyq)
    @test abs(inv_nyq1.energy - inv_nyq0.energy) / inv_nyq0.energy < tol_cons
    ωx = sqrt(basis.k2[nx_nyq, 1, 1])
    sx, cx = sincos(ωx * dt_nyq)
    @test isapprox(st_nyq.Ax, cx .* Ax_nyq .- (sx / ωx) .* Ex_nyq; rtol = tol_cons)
    @test isapprox(st_nyq.Ex_perp, cx .* Ex_nyq .+ (ωx * sx) .* Ax_nyq; rtol = tol_cons)
    ωz = sqrt(basis.k2[1, 1, nz_nyq])
    sz, cz = sincos(ωz * dt_nyq)
    @test isapprox(st_nyq.Az, cz .* Az_nyq .- (sz / ωz) .* Ez_nyq; rtol = tol_cons)
    @test isapprox(st_nyq.Ez_perp, cz .* Ez_nyq .+ (ωz * sz) .* Az_nyq; rtol = tol_cons)

    # CFL-free stability (c * dt / hx = 10)
    st_cfl = _copy_maxwell_3d(st0)
    dt_cfl = T(10) * basis.hx
    for _ in 1:5
        coadjoint_maxwell_step!(
            st_cfl, CoadjointMaxwellSplitting(2; diamagnetic = true), ws, dt_cfl)
    end
    inv_cfl = coadjoint_maxwell_invariants(st_cfl)
    a_cfl_scale = max(
        maximum(abs, st_cfl.Ax), maximum(abs, st_cfl.Ay), maximum(abs, st_cfl.Az), one(T))
    e_cfl_scale = max(maximum(abs, st_cfl.Ex_perp), maximum(abs, st_cfl.Ey_perp),
        maximum(abs, st_cfl.Ez_perp), one(T))
    @test isfinite(inv_cfl.energy)
    @test abs(inv_cfl.mass - inv0.mass) / inv0.mass < tol_cons
    # A round-off check only: div_B_error is round-off for every A
    @test inv_cfl.div_B_error / a_cfl_scale < tol_cons
    @test inv_cfl.div_A_error / a_cfl_scale < tol_cons
    @test inv_cfl.div_E_perp_error / e_cfl_scale < tol_cons
    @test inv_cfl.max_orthonormality_error < tol_cons

    # 6. Coupled 3D evolution with genuine ∂_x Ax != 0, ∂_y Ay != 0, ∂_z Az != 0:
    #    exercises all three Peierls gauge phases (x, y, z) under Strang-2 energy conservation
    Lxc, Lyc, Lzc = T(2π), T(2.5π), T(3π)
    b_c = CoadjointFourierBasis3D(
        (zero(T), Lxc), (zero(T), Lyc), (zero(T), Lzc), 4, 4, 4; hbar = T(1.5))
    kxc = T(2) * T(π) / Lxc
    kyc = T(2) * T(π) / Lyc
    kzc = T(2) * T(π) / Lzc
    fx_c = _separable_axis_vm3d(T, Lxc; alpha = T(0.20), v_drift = T(0.15))
    fy_c = _separable_axis_vm3d(T, Lyc; alpha = T(0.15), v_drift = -T(0.10), use_sin = true)
    fz_c = _separable_axis_vm3d(T, Lzc; alpha = T(0.25), v_drift = T(0.20))
    cx_c, cy_c, cz_c = T(0.18) / kxc, T(0.14) / kyc, T(0.32) / kzc
    Ax_c(x, y, z) = cx_c * cos(kxc * T(x) + kyc * T(y) - kzc * T(z)) +
                    T(0.12) * sin(kyc * T(y)) * cos(kzc * T(z))
    Ay_c(x, y, z) = cy_c * cos(kxc * T(x) + kyc * T(y) - kzc * T(z)) +
                    T(0.10) * cos(kxc * T(x)) * sin(kzc * T(z))
    Az_c(x, y, z) = cz_c * cos(kxc * T(x) + kyc * T(y) - kzc * T(z)) +
                    T(0.08) * sin(kxc * T(x) + kyc * T(y))
    Ex_c(x, y, z) = T(0.08) * cos(kzc * T(z))
    Ey_c(x, y, z) = T(0.07) * sin(kxc * T(x))
    Ez_c(x, y, z) = T(0.06) * cos(kyc * T(y))
    st_c0 = CoadjointMaxwellState3D(
        b_c, fx_c, fy_c, fz_c, Ax_c, Ay_c, Az_c, Ex_c, Ey_c, Ez_c;
        q = T(-1.3), project_coulomb = true, rmax = 4)
    dxAx_c = maximum(abs, diff(st_c0.Ax; dims = 1))
    dyAy_c = maximum(abs, diff(st_c0.Ay; dims = 2))
    dzAz_c = maximum(abs, diff(st_c0.Az; dims = 3))
    @test typeof(dxAx_c) === T && dxAx_c > T(0.1)
    @test typeof(dyAy_c) === T && dyAy_c > T(0.1)
    @test typeof(dzAz_c) === T && dzAz_c > T(0.1)
    E0_c = coadjoint_maxwell_invariants(st_c0).energy
    @test typeof(E0_c) === T
    ws_c = CoadjointMaxwellWorkspace(st_c0)
    for dia in (true, false)
        dEs_c = T[]
        # Use T_end_c = 0.6 in Float32 so 2nd-order energy errors stay cleanly above Float32 round-off
        T_end_c = T === Float64 ? T(0.4) : T(0.6)
        m_c = CoadjointMaxwellSplitting(2; diamagnetic = dia)
        for nsteps in (4, 8, 16)
            st_c = _copy_maxwell_3d(st_c0)
            dt_c = T_end_c / T(nsteps)
            for _ in 1:nsteps
                coadjoint_maxwell_step!(st_c, m_c, ws_c, dt_c)
            end
            inv_c = coadjoint_maxwell_invariants(st_c)
            @test typeof(inv_c.energy) === T
            push!(dEs_c, abs(inv_c.energy - E0_c))
        end
        @test eltype(dEs_c) === T
        @test dEs_c[3] < dEs_c[2] < dEs_c[1]
        @test T(1.85) <= log2(dEs_c[1] / dEs_c[2]) <= T(2.15)
        @test T(1.85) <= log2(dEs_c[2] / dEs_c[3]) <= T(2.15)
    end
end

@testset "Exact physical reductions: 3D3V-VM -> 3D3V-VP and 3D3V-VM -> 2D2V-VM, $T" for T in (
    Float64, Float32)
    # The longest run of this testset is the Yoshida-4 run of section 1: 6 steps of 108 stages
    # on 12 x 4 x 4 points. tol_zero is the same bound in absolute form, for O(1) data.
    # Observed maxima over both precisions: 19.7 eps and 89.3 eps, against 4915 eps.
    tol_match = _roundoff_tol(T, 6 * 108, 12 * 4 * 4)
    tol_zero = tol_match

    # 1. 3D3V-VM -> 3D3V-VP electrostatic reduction (planar x-modulation, zero Nyquist v,
    #    velocity-resolved σx = 0.3 so Brillouin-zone wrap is negligible, A = E_perp = 0)
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    Nx, Ny, Nz = 12, 4, 4
    hbar = T(1.5)
    σx = T(0.3)
    q = T(-1.4)
    b3 = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar)
    vx_nyq = b3.vx[Nx ÷ 2 + 1]
    vy_nyq = b3.vy[Ny ÷ 2 + 1]
    vz_nyq = b3.vz[Nz ÷ 2 + 1]
    kx0 = T(2) * T(π) / Lx
    inv_s2p = inv(sqrt(T(2) * T(π)) * σx)
    fx_es(x, vx) = abs(T(vx) - vx_nyq) < T(1e-5) ? zero(T) :
                   (one(T) + T(0.2) * cos(kx0 * T(x))) * exp(-T(0.5) * (T(vx) / σx)^2) *
                   inv_s2p
    vy_norm = b3.hvy * sum(
        vy -> abs(vy - vy_nyq) < T(1e-5) ? zero(T) : exp(-T(0.5) * vy^2), b3.vy)
    vz_norm = b3.hvz * sum(
        vz -> abs(vz - vz_nyq) < T(1e-5) ? zero(T) : exp(-T(0.5) * vz^2), b3.vz)
    fy_unif(y, vy) = abs(T(vy) - vy_nyq) < T(1e-5) ? zero(T) :
                     exp(-T(0.5) * T(vy)^2) / vy_norm
    fz_unif(z, vz) = abs(T(vz) - vz_nyq) < T(1e-5) ? zero(T) :
                     exp(-T(0.5) * T(vz)^2) / vz_norm

    Z = zeros(T, Nx, Ny, Nz)
    function _vp_vm_run(dt_vp, nsteps)
        d_vp = CoadjointOrbitDistribution3D(
            b3, fx_es, fy_unif, fz_unif; q, rmax = length(b3), rtol = T(1e-12))
        st_vp = CoadjointMaxwellState3D(b3, d_vp.U, d_vp.Λ, Z, Z, Z, Z, Z, Z; q)
        ws_vp = CoadjointWorkspace(d_vp)
        ws_vm = CoadjointMaxwellWorkspace(st_vp)
        max_B = zero(T)
        max_Ep = zero(T)
        for _ in 1:nsteps
            coadjoint_step!(d_vp, CoadjointSplitting(4), ws_vp, dt_vp)
            coadjoint_maxwell_step!(st_vp, CoadjointMaxwellSplitting(4), ws_vm, dt_vp)
            flds = coadjoint_maxwell_fields(st_vp)
            max_B = max(
                max_B, maximum(abs, flds.Bx), maximum(abs, flds.By), maximum(abs, flds.Bz))
            max_Ep = max(max_Ep, maximum(abs, st_vp.Ex_perp), maximum(abs, st_vp.Ey_perp),
                maximum(abs, st_vp.Ez_perp))
        end
        inv_vp = coadjoint_invariants(d_vp)
        inv_vm = coadjoint_maxwell_invariants(st_vp)
        diffs = (abs(inv_vm.energy_E_long / inv_vp.energy_potential - 1),
            abs(inv_vm.energy_kinetic / inv_vp.energy_kinetic - 1),
            norm(st_vp.U - d_vp.U) / norm(d_vp.U))
        return (; inv_vp, inv_vm, max_B, max_Ep, diffs)
    end
    run_1 = _vp_vm_run(T(0.04), 6)
    @test typeof(run_1.max_B) === T
    @test run_1.max_B < tol_zero
    @test run_1.max_Ep < tol_zero
    @test typeof(run_1.inv_vm.energy_E_long) === T
    @test isapprox(run_1.inv_vm.mass, run_1.inv_vp.mass; rtol = tol_match)
    # Truncation bound, a posteriori: VP runs T-V-T (CoadjointSplitting(4)) and VM runs V-T-V
    # (CoadjointMaxwellSplitting(4)), two order-4 splittings of the same flow, so the relative
    # differences of the field energy, the kinetic energy and U at t = 0.24 are
    # d(τ) = C τ^4 + O(τ^5), and d(τ) ≤ d(2τ) / 2^3 leaves a factor 2 for the remainder; the
    # round-off of the run adds tol_match. The a priori oscillator model with the Bohm-Gross
    # frequency gives no bound here: it predicts 0, 2.9e-8 and 3.3e-8, below what is observed.
    # Observed in Float64, τ = 0.04: 3.96e-9, 2.64e-8 and 1.59e-7, against d(2τ) / 8 =
    # 7.80e-9, 5.32e-8 and 3.21e-7 (log2 d(2τ)/d(τ) = 3.98, 4.01, 4.01). In Float32 the
    # differences are round-off: 15 eps, 75 eps and 12 eps.
    run_2 = _vp_vm_run(T(0.08), 3)
    @test eltype(run_1.diffs) === T
    for (d_1, d_2) in zip(run_1.diffs, run_2.diffs)
        @test d_1 < d_2 / 8 + tol_match
    end
    dt = T(0.08)

    # 2. 3D3V-VM -> 2D2V-VM uniform-z reduction matches CoadjointMaxwellState2D
    Nx2, Ny2, Nz2 = 6, 6, 4
    Lx2, Ly2, Lz2 = T(4π), T(3π), T(2π)
    b2 = CoadjointFourierBasis2D((zero(T), Lx2), (zero(T), Ly2), Nx2, Ny2; hbar)
    b3_2d = CoadjointFourierBasis3D(
        (zero(T), Lx2), (zero(T), Ly2), (zero(T), Lz2), Nx2, Ny2, Nz2; hbar)
    kx2 = T(2) * T(π) / Lx2
    ky2 = T(2) * T(π) / Ly2
    Ax2d = T[T(0.14) * sin(ky2 * y) for x in b2.x, y in b2.y]
    Ay2d = T[T(0.12) * cos(kx2 * x) for x in b2.x, y in b2.y]
    Ex2d = T[T(0.06) * cos(ky2 * y) for x in b2.x, y in b2.y]
    Ey2d = T[-T(0.05) * sin(kx2 * x) for x in b2.x, y in b2.y]

    # Build identical initial orbitals in 2D and uniform-in-z 3D, so the two runs agree to round-off
    f2d(x, y, vx, vy) = (one(T) + T(0.15) * cos(kx2 * T(x) + ky2 * T(y))) *
                        exp(-T(0.5) * (T(vx)^2 + T(vy)^2)) / (T(2) * T(π))
    st2 = CoadjointMaxwellState2D(b2, f2d, Ax2d, Ay2d, Ex2d, Ey2d; q, rmax = 6)
    R2 = size(st2, 3)
    inv_sqrtNz = inv(sqrt(T(Nz2)))
    U3 = Array{Complex{T}, 4}(undef, Nx2, Ny2, Nz2, R2)
    @inbounds for a in 1:R2, l in 1:Nz2, j in 1:Ny2, i in 1:Nx2
        U3[i, j, l, a] = st2.U[i, j, a] * inv_sqrtNz
    end
    Λ3 = st2.Λ .* Lz2
    Ax3 = [st2.Ax[i, j] for i in 1:Nx2, j in 1:Ny2, l in 1:Nz2]
    Ay3 = [st2.Ay[i, j] for i in 1:Nx2, j in 1:Ny2, l in 1:Nz2]
    Ex3 = [st2.Ex_perp[i, j] for i in 1:Nx2, j in 1:Ny2, l in 1:Nz2]
    Ey3 = [st2.Ey_perp[i, j] for i in 1:Nx2, j in 1:Ny2, l in 1:Nz2]
    Z3 = zeros(T, Nx2, Ny2, Nz2)
    st3 = CoadjointMaxwellState3D(b3_2d, U3, Λ3, Ax3, Ay3, Z3, Ex3, Ey3, Z3; q)

    ws2 = CoadjointMaxwellWorkspace(st2)
    ws3 = CoadjointMaxwellWorkspace(st3)
    m_red = CoadjointMaxwellSplitting(2; diamagnetic = true)
    for _ in 1:6
        coadjoint_maxwell_step!(st2, m_red, ws2, dt)
        coadjoint_maxwell_step!(st3, m_red, ws3, dt)
    end
    f2 = coadjoint_maxwell_fields(st2)
    f3 = coadjoint_maxwell_fields(st3)
    @test typeof(f3.Bx) === Array{T, 3}
    @test max(maximum(abs, f3.Bx), maximum(abs, f3.By)) < tol_zero
    @test max(maximum(abs, st3.Az), maximum(abs, st3.Ez_perp)) < tol_zero
    @test maximum(abs, f3.Bz .- f3.Bz[:, :, 1:1]) < tol_zero
    @test isapprox(f3.Bz[:, :, 1], f2.Bz; rtol = tol_match, atol = tol_zero)
    @test isapprox(f3.Ex[:, :, 1], f2.Ex; rtol = tol_match, atol = tol_zero)
    @test isapprox(f3.Ey[:, :, 1], f2.Ey; rtol = tol_match, atol = tol_zero)
    inv2 = coadjoint_maxwell_invariants(st2)
    inv3 = coadjoint_maxwell_invariants(st3)
    @test isapprox(inv3.energy_B / Lz2, inv2.energy_B; rtol = tol_match)
    @test isapprox(inv3.energy_E_long / Lz2, inv2.energy_E_long; rtol = tol_match)
    @test isapprox(inv3.energy_E_perp / Lz2, inv2.energy_E_perp; rtol = tol_match)
    @test isapprox(inv3.energy_kinetic_x / Lz2, inv2.energy_kinetic_x; rtol = tol_match)
    @test isapprox(inv3.energy_kinetic_y / Lz2, inv2.energy_kinetic_y; rtol = tol_match)
    @test inv3.energy_kinetic_z < tol_zero

    # 3. Axis-permuted 3D3V-VM -> 2D2V-VM reduction (uniform in x, with ∂_y Ay != 0 and
    #    ∂_z Az != 0) matches CoadjointMaxwellState2D to machine precision. Ny != Nz and the
    #    z-mean of Az, 0.2 cos(ky y), make a y/z mix-up of the grid sizes in the z code fail
    Nxp, Nyp, Nzp = 4, 4, 6
    Lxp, Lyp, Lzp = T(2π), T(3π), T(2.5π)
    hbar_p = T(1.2)
    q_p = T(-1.3)
    b2p = CoadjointFourierBasis2D((zero(T), Lyp), (zero(T), Lzp), Nyp, Nzp; hbar = hbar_p)
    b3p = CoadjointFourierBasis3D(
        (zero(T), Lxp), (zero(T), Lyp), (zero(T), Lzp), Nxp, Nyp, Nzp; hbar = hbar_p)
    kyp = T(2) * T(π) / Lyp
    kzp = T(2) * T(π) / Lzp
    # Divergence-free stream-function fields on (y, z) with genuine ∂_y Ay != 0 and ∂_z Az != 0
    Ax2p = T[T(0.16) * kzp * cos(kyp * y + kzp * z) for y in b2p.x, z in b2p.y]
    Ay2p = T[-T(0.16) * kyp * cos(kyp * y + kzp * z) + T(0.2) * cos(kyp * y)
             for y in b2p.x, z in b2p.y]
    Ex2p = T[T(0.07) * kzp * sin(kyp * y + kzp * z) for y in b2p.x, z in b2p.y]
    Ey2p = T[-T(0.07) * kyp * sin(kyp * y + kzp * z) for y in b2p.x, z in b2p.y]
    f2p_fn(y, z, vy, vz) = (one(T) + T(0.18) * cos(kyp * T(y) - kzp * T(z))) *
                           exp(-T(0.5) * ((T(vy) - T(0.12))^2 + (T(vz) + T(0.15))^2)) /
                           (T(2) * T(π))
    st2p = CoadjointMaxwellState2D(b2p, f2p_fn, Ax2p, Ay2p, Ex2p, Ey2p; q = q_p, rmax = 4)
    R2p = size(st2p, 3)
    inv_sqrtNxp = inv(sqrt(T(Nxp)))
    U3p = Array{Complex{T}, 4}(undef, Nxp, Nyp, Nzp, R2p)
    @inbounds for a in 1:R2p, l in 1:Nzp, j in 1:Nyp, i in 1:Nxp
        U3p[i, j, l, a] = st2p.U[j, l, a] * inv_sqrtNxp
    end
    Λ3p = st2p.Λ .* Lxp
    Z3p = zeros(T, Nxp, Nyp, Nzp)
    Ay3p = T[st2p.Ax[j, l] for i in 1:Nxp, j in 1:Nyp, l in 1:Nzp]
    Az3p = T[st2p.Ay[j, l] for i in 1:Nxp, j in 1:Nyp, l in 1:Nzp]
    Ey3p = T[st2p.Ex_perp[j, l] for i in 1:Nxp, j in 1:Nyp, l in 1:Nzp]
    Ez3p = T[st2p.Ey_perp[j, l] for i in 1:Nxp, j in 1:Nyp, l in 1:Nzp]
    st3p = CoadjointMaxwellState3D(b3p, U3p, Λ3p, Z3p, Ay3p, Az3p, Z3p, Ey3p, Ez3p; q = q_p)
    dyAy_p = maximum(abs, diff(st3p.Ay; dims = 2))
    dzAz_p = maximum(abs, diff(st3p.Az; dims = 3))
    @test typeof(dyAy_p) === T && dyAy_p > T(0.05)
    @test typeof(dzAz_p) === T && dzAz_p > T(0.05)

    ws2p = CoadjointMaxwellWorkspace(st2p)
    ws3p = CoadjointMaxwellWorkspace(st3p)
    for _ in 1:5
        coadjoint_maxwell_step!(st2p, m_red, ws2p, dt)
        coadjoint_maxwell_step!(st3p, m_red, ws3p, dt)
    end
    f2p = coadjoint_maxwell_fields(st2p)
    f3p = coadjoint_maxwell_fields(st3p)
    @test typeof(f3p.Bx) === Array{T, 3}
    @test max(maximum(abs, f3p.By), maximum(abs, f3p.Bz)) < tol_zero
    @test max(maximum(abs, st3p.Ax), maximum(abs, st3p.Ex_perp)) < tol_zero
    @test maximum(abs, f3p.Bx .- f3p.Bx[1:1, :, :]) < tol_zero
    @test isapprox(f3p.Bx[1, :, :], f2p.Bz; rtol = tol_match, atol = tol_zero)
    @test isapprox(f3p.Ey[1, :, :], f2p.Ex; rtol = tol_match, atol = tol_zero)
    @test isapprox(f3p.Ez[1, :, :], f2p.Ey; rtol = tol_match, atol = tol_zero)
    inv2p = coadjoint_maxwell_invariants(st2p)
    inv3p = coadjoint_maxwell_invariants(st3p)
    @test typeof(inv3p.energy_kinetic_z) === T
    @test isapprox(inv3p.energy_B / Lxp, inv2p.energy_B; rtol = tol_match)
    @test isapprox(inv3p.energy_E_long / Lxp, inv2p.energy_E_long; rtol = tol_match)
    @test isapprox(inv3p.energy_E_perp / Lxp, inv2p.energy_E_perp; rtol = tol_match)
    @test isapprox(inv3p.energy_kinetic_y / Lxp, inv2p.energy_kinetic_x; rtol = tol_match)
    @test isapprox(inv3p.energy_kinetic_z / Lxp, inv2p.energy_kinetic_y; rtol = tol_match)
    @test inv3p.energy_kinetic_x < tol_zero
end

@testset "0 B warm allocation, O(1) overflow guards, and hypot fallback, $T" for T in (
    Float64, Float32)
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    Nx, Ny, Nz = 4, 4, 4
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), Nx, Ny, Nz; hbar = one(T))
    st = _make_maxwell_3d_state(basis; q = T(-1.3), rmax = 4)
    ws = CoadjointMaxwellWorkspace(st)

    # Control verifies allocation helper sees allocations
    @test min_allocated(collect, st.Λ) > 0
    # skipped where a run forces --check-bounds=yes
    if Base.JLOptions().check_bounds != 1
        for (ord, dia) in Iterators.product((2, 4), (true, false))
            @test min_allocated(coadjoint_maxwell_step!,
                st, CoadjointMaxwellSplitting(ord; diamagnetic = dia), ws, T(0.05)) == 0
        end
    end

    # Order-4 substep overflow when w1 * τ is finite but w0 * τ overflows to -Inf
    b_sq = CoadjointFourierBasis3D(
        (zero(T), T(2π)), (zero(T), T(2π)), (zero(T), T(2π)), 4, 4, 4; hbar = T(2.0))
    st_rb = _make_maxwell_3d_state(b_sq; q = T(-1.3), rmax = 4)
    Z_ov3 = zeros(T, 4, 4, 4)
    U_ov3 = fill(Complex{T}(inv(T(8))), 4, 4, 4, 1)
    st_sub_ov3 = CoadjointMaxwellState3D(
        b_sq, U_ov3, T[zero(T)], Z_ov3, Z_ov3, Z_ov3, Z_ov3, Z_ov3, Z_ov3)
    snap_sub_ov3 = _snapshot_maxwell_3d(st_sub_ov3)
    τ_w0_ov3 = floatmax(T) / T(1.5)
    @test_throws Regex("^coadjoint_maxwell_step!: 3D substep overflowed in $T\$") coadjoint_maxwell_step!(
        st_sub_ov3, CoadjointMaxwellSplitting(4; diamagnetic = false), τ_w0_ov3)
    @test _matches_snapshot_3d_exact(st_sub_ov3, snap_sub_ov3)

    # Plasma frequency overflow before any substep leaves state untouched (Float32)
    if T === Float32
        st_wp_ovf = CoadjointMaxwellState3D(b_sq, st_rb.U, fill(1.0f10, size(st_rb, 4)),
            st_rb.Ax, st_rb.Ay, st_rb.Az,
            st_rb.Ex_perp, st_rb.Ey_perp, st_rb.Ez_perp; q = -1.0f20)
        snap_wp = _snapshot_maxwell_3d(st_wp_ovf)
        err_wp = try
            coadjoint_maxwell_step!(
                st_wp_ovf, CoadjointMaxwellSplitting(2; diamagnetic = true), 0.1f0)
            nothing
        catch e
            e
        end
        @test err_wp isa ErrorException
        @test startswith(err_wp.msg, "coadjoint_maxwell_step!:")
        @test _matches_snapshot_3d_exact(st_wp_ovf, snap_wp)
    end

    # Φ_EM hypot fallback when k2 + ωp2 overflows while ω = hypot(√k2, ωp) is finite
    L_em = T === Float32 ? 1.0f-18 : 1.5e-153
    q_em = T(-10.0)
    Λ_em = T === Float32 ? 2.0f18 : 2.0e153
    dt_em = T === Float32 ? 5.0f-20 : 5.0e-155
    b_em = CoadjointFourierBasis3D(
        (zero(T), L_em), (zero(T), one(T)), (zero(T), one(T)), 4, 4, 4; hbar = L_em)
    ωp2_em = ((q_em * q_em) * Λ_em) / ((b_em.Lx * b_em.Ly) * b_em.Lz)
    @test isfinite(ωp2_em)
    @test isinf(b_em.k2[3, 1, 1] + ωp2_em)
    U_em = fill(Complex{T}(inv(T(8))), 4, 4, 4, 1)
    Z4 = zeros(T, 4, 4, 4)
    Ax_em = T[T(0.25) * (isodd(i) ? one(T) : -one(T))
              for i in 1:4, j in 1:4, l in 1:4]
    st_em = CoadjointMaxwellState3D(
        b_em, U_em, T[Λ_em], Ax_em, Z4, Z4, Z4, Z4, Z4; q = q_em)
    coadjoint_maxwell_step!(st_em, CoadjointMaxwellSplitting(2; diamagnetic = true), dt_em)
    @test all(isfinite, st_em.U) && all(isfinite, st_em.Ax) && all(isfinite, st_em.Ex_perp)
    @test norm(st_em.Ax - Ax_em) > T(1e-2)
end

@testset "A charge at a Nyquist index has no potential, field, or energy, $T" for T in (
    Float64, Float32)
    Nx, Ny, Nz = 6, 4, 4
    basis = CoadjointFourierBasis3D((zero(T), T(4π)), (zero(T), T(3π)), (zero(T), T(2.5π)),
        Nx, Ny, Nz; hbar = T(0.8))
    ky0 = T(2) * T(π) / basis.Ly
    alt(i) = isodd(i) ? one(T) : -one(T)
    # A density with an x-, a y- and a z-Nyquist mode, a mixed (x-Nyquist, ky0) mode, and an
    # ordinary mode, carried by one orbital
    dens = T[one(T) + T(0.3) * alt(i) + T(0.2) * alt(j) + T(0.15) * alt(l) +
             T(0.25) * alt(i) * cos(ky0 * y) + T(0.15) * sin(ky0 * y)
             for (i, x) in enumerate(basis.x), (j, y) in enumerate(basis.y),
    (l, z) in enumerate(basis.z)]
    u = sqrt.(dens)
    U = reshape(Complex{T}.(u ./ norm(u)), Nx, Ny, Nz, 1)
    Z = zeros(T, Nx, Ny, Nz)
    st = CoadjointMaxwellState3D(basis, U, T[T(2.5)], Z, Z, Z, Z, Z, Z; q = T(-1.3))
    flds = coadjoint_maxwell_fields(st)
    invs = coadjoint_maxwell_invariants(st)

    # The Nyquist modes of the potential are zero
    ϕ_hat = _dft3(flds.ϕ)
    ϕ_scale = maximum(abs, ϕ_hat)
    @test ϕ_scale > T(1e-3)
    @test maximum(abs, ϕ_hat[Nx ÷ 2 + 1, :, :]) < 64 * eps(T) * ϕ_scale
    @test maximum(abs, ϕ_hat[:, Ny ÷ 2 + 1, :]) < 64 * eps(T) * ϕ_scale
    @test maximum(abs, ϕ_hat[:, :, Nz ÷ 2 + 1]) < 64 * eps(T) * ϕ_scale

    # With E_perp = 0, the field energy of the returned Ex, Ey, Ez is the electrostatic energy
    e_field = T(0.5) * basis.dV *
              (sum(abs2, flds.Ex) + sum(abs2, flds.Ey) + sum(abs2, flds.Ez))
    @test invs.energy_E_long > zero(T)
    @test isapprox(e_field, invs.energy_E_long; rtol = 64 * eps(T))
end

# Each kinetic substep deposits the time-integrated current ΔQ along its axis, solved from the
# change of the density across the substep, ∂ ΔQ + q (n1 - n0) = 0, with the Nyquist-zeroed first
# derivative. The relation holds on every mode off the Nyquist plane of the axis; on that plane the
# first derivative is zero, ΔQ is zero, and `G_hat` is zero, so the charge there has no field. On
# the k = 0 plane along the axis, the relation says that the substep conserves the charge of each
# line along the axis.
function _continuity_residual_3d(st::CoadjointMaxwellState3D{T}, axis::Int, τ::T;
        current_factor::T = one(T)) where {T}
    basis = st.basis
    N = (basis.Nx, basis.Ny, basis.Nz)
    ws = CoadjointMaxwellWorkspace(st)
    n0 = coadjoint_maxwell_fields(st).n
    VlasovMethods._maxwell_prepare_peierls!(st, ws.data, Val(axis))
    fill!(VlasovMethods._axis_current(ws.data, Val(axis)), zero(T))
    VlasovMethods._maxwell_step_axis!(st, ws.data, τ, zero(T), false, Val(axis))
    n1 = coadjoint_maxwell_fields(st).n
    # With diamagnetic = false, the axis step accumulates ΔQ into its workspace current buffer
    ΔQ = current_factor .* VlasovMethods._axis_current(ws.data, Val(axis))
    dn_hat = _dft3(n1 .- n0)
    dQ_hat = _dft3(ΔQ)
    k_d1 = (basis.kx_d1, basis.ky_d1, basis.kz_d1)[axis]
    nyq = N[axis] ÷ 2 + 1
    r_hat = zeros(Complex{T}, N)
    for I in CartesianIndices(r_hat)
        m = I[axis]
        m == nyq && continue
        r_hat[I] = st.q * dn_hat[I] + im * k_d1[m] * dQ_hat[I]
    end
    nyq_plane = selectdim(basis.G_hat, axis, nyq)
    r = real.(_idft3(r_hat))
    scale = abs(st.q) * max(maximum(abs, n0), maximum(abs, n1))
    return (; residual = maximum(abs, r), scale, dn = maximum(abs, n1 .- n0),
        nyq_plane_G = maximum(abs, nyq_plane))
end

@testset "Discrete charge continuity across a kinetic substep, $T" for T in (Float64, Float32)
    rng = Xoshiro(205)
    Nx, Ny, Nz, R = 6, 4, 4, 3
    basis = CoadjointFourierBasis3D((zero(T), T(4π)), (zero(T), T(3π)), (zero(T), T(2.5π)),
        Nx, Ny, Nz; hbar = T(0.8))
    Q = Matrix(qr(randn(rng, ComplexF64, Nx * Ny * Nz, R)).Q)
    U = reshape(Complex{T}.(Q), Nx, Ny, Nz, R)
    Λ = T[T(0.5) + rand(rng) for _ in 1:R] .* T(basis.Lx * basis.Ly * basis.Lz)
    fld() = T[randn(rng) for _ in 1:Nx, _ in 1:Ny, _ in 1:Nz]
    st0 = CoadjointMaxwellState3D(basis, U, Λ, fld(), fld(), fld(), fld(), fld(), fld();
        q = T(-1.2))

    # The residual is the rounding of the density sums over R orbitals, of the 1D transforms of
    # the substep and of the 3D transforms of n0, n1 and ΔQ, each a few eps(T) times log2 of the
    # grid size relative to q max|n|: 64 eps(T) covers it. A wrong current is O(|q Δn|).
    for axis in (1, 2, 3), τ in (T(0.37), T(-0.9))

        res = _continuity_residual_3d(_copy_maxwell_3d(st0), axis, τ)
        @test res.dn > T(1e-2) * res.scale / abs(st0.q)
        @test res.residual < 64 * eps(T) * res.scale
        @test res.nyq_plane_G == zero(T)
        # A current off by 1 % breaks the relation
        res_bad = _continuity_residual_3d(_copy_maxwell_3d(st0), axis, τ;
            current_factor = T(0.99))
        @test res_bad.residual > 64 * eps(T) * res.scale
    end
end

@testset "3D order-4 Yoshida composition and workspace reuse, $T" for T in (Float64, Float32)
    basis = CoadjointFourierBasis3D(
        (zero(T), T(4π)), (zero(T), T(3π)), (zero(T), T(2.5π)), 6, 4, 4; hbar = one(T))
    st0 = _make_maxwell_3d_state(basis; rmax = 4)
    τ = T(0.08)
    c = cbrt(T(2))
    w1 = inv(T(2) - c)
    w0 = -c * w1

    for dia in (true, false)
        st4 = _copy_maxwell_3d(st0)
        st2 = _copy_maxwell_3d(st0)
        ws4 = CoadjointMaxwellWorkspace(st4)
        ws2 = CoadjointMaxwellWorkspace(st2)
        coadjoint_maxwell_step!(st4, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws4, τ)
        m2 = CoadjointMaxwellSplitting(2; diamagnetic = dia)
        coadjoint_maxwell_step!(st2, m2, ws2, w1 * τ)
        coadjoint_maxwell_step!(st2, m2, ws2, w0 * τ)
        coadjoint_maxwell_step!(st2, m2, ws2, w1 * τ)
        @test eltype(st4.U) === Complex{T}
        @test eltype(st4.Ax) === T && eltype(st4.Ay) === T && eltype(st4.Az) === T
        @test eltype(st4.Ex_perp) === T && eltype(st4.Ey_perp) === T &&
              eltype(st4.Ez_perp) === T
        @test st4.U != st0.U && st4.Ax != st0.Ax
        for (a, b) in ((st4.U, st2.U), (st4.Ax, st2.Ax), (st4.Ay, st2.Ay), (st4.Az, st2.Az),
            (st4.Ex_perp, st2.Ex_perp), (st4.Ey_perp, st2.Ey_perp),
            (st4.Ez_perp, st2.Ez_perp))
            @test norm(a - b) / norm(b) <= 256 * eps(T)
        end

        # Order-4 time-reversibility: forward τ then backward -τ recovers st0.
        coadjoint_maxwell_step!(st4, CoadjointMaxwellSplitting(4; diamagnetic = dia), ws4, -τ)
        for (a, b) in ((st4.U, st0.U), (st4.Ax, st0.Ax), (st4.Ay, st0.Ay), (st4.Az, st0.Az),
            (st4.Ex_perp, st0.Ex_perp), (st4.Ey_perp, st0.Ey_perp),
            (st4.Ez_perp, st0.Ez_perp))
            @test norm(a - b) / norm(b) <= 256 * eps(T)
        end
    end

    # No cross-call potential carry: two order-4 steps with st.U changed between them.
    st_reused = _copy_maxwell_3d(st0)
    ws_reused = CoadjointMaxwellWorkspace(st_reused)
    m4 = CoadjointMaxwellSplitting(4; diamagnetic = true)
    coadjoint_maxwell_step!(st_reused, m4, ws_reused, τ)
    slice1 = copy(st_reused.U[1, :, :, :])
    st_reused.U[1, :, :, :] .= st_reused.U[3, :, :, :]
    st_reused.U[3, :, :, :] .= slice1
    st_fresh = _copy_maxwell_3d(st_reused)
    ws_fresh = CoadjointMaxwellWorkspace(st_fresh)
    coadjoint_maxwell_step!(st_reused, m4, ws_reused, τ)
    coadjoint_maxwell_step!(st_fresh, m4, ws_fresh, τ)
    @test _matches_snapshot_3d_exact(st_reused, _snapshot_maxwell_3d(st_fresh))

    # Direct check that reuse_potential = true reads workspace.data.ϕ without recomputing it.
    st_a = _copy_maxwell_3d(st0)
    st_b = _copy_maxwell_3d(st0)
    ws_a = CoadjointMaxwellWorkspace(st_a)
    ws_b = CoadjointMaxwellWorkspace(st_b)
    fill!(ws_a.data.ϕ, T(2.5))
    VlasovMethods._maxwell_step_phi!(st_a, ws_a.data, τ, true)
    VlasovMethods._maxwell_step_phi!(st_b, ws_b.data, τ, false)
    @test norm(st_a.U - st_b.U) / norm(st_b.U) > T(1e-2)
end

@testset "3D per-axis Peierls buffers stay disjoint from phi phase, $T" for T in (
    Float64, Float32)
    basis = CoadjointFourierBasis3D(
        (zero(T), T(4π)), (zero(T), T(3π)), (zero(T), T(2.5π)), 6, 4, 4; hbar = one(T))
    # Divergence-free A varying along all three axes via curl of a 3D vector potential.
    kx0, ky0, kz0 = T(2π) / basis.Lx, T(2π) / basis.Ly, T(2π) / basis.Lz
    Ax_f(x, y, z) = T(0.18) * ky0 * cos(kx0 * x + ky0 * y) +
                    T(0.10) * kz0 * sin(kx0 * x - kz0 * z)
    Ay_f(x, y, z) = -T(0.18) * kx0 * cos(kx0 * x + ky0 * y) +
                    T(0.12) * kz0 * cos(ky0 * y + kz0 * z)
    Az_f(x, y, z) = T(0.10) * kx0 * sin(kx0 * x - kz0 * z) -
                    T(0.12) * ky0 * cos(ky0 * y + kz0 * z)
    fx = _separable_axis_vm3d(T, basis.Lx; alpha = T(0.15))
    fy = _separable_axis_vm3d(T, basis.Ly; alpha = T(0.12), use_sin = true)
    fz = _separable_axis_vm3d(T, basis.Lz; alpha = T(0.10))
    Z = zeros(T, 6, 4, 4)
    st = CoadjointMaxwellState3D(
        basis, fx, fy, fz, Ax_f, Ay_f, Az_f, Z, Z, Z; q = T(-1.3), rmax = 4)
    ws = CoadjointMaxwellWorkspace(st)
    @test all(iszero, VlasovMethods._axis_peierls_phase(ws.data, Val(1))) &&
          all(iszero, VlasovMethods._axis_peierls_phase(ws.data, Val(2))) &&
          all(iszero, VlasovMethods._axis_peierls_phase(ws.data, Val(3)))
    for d in (1, 2, 3)
        VlasovMethods._maxwell_prepare_peierls!(st, ws.data, Val(d))
    end
    gx0 = copy(VlasovMethods._axis_peierls_phase(ws.data, Val(1)))
    gy0 = copy(VlasovMethods._axis_peierls_phase(ws.data, Val(2)))
    gz0 = copy(VlasovMethods._axis_peierls_phase(ws.data, Val(3)))
    @test gx0 != gy0 && gy0 != gz0 && gx0 != gz0
    VlasovMethods._maxwell_step_phi!(st, ws.data, T(0.1), false)
    @test VlasovMethods._axis_peierls_phase(ws.data, Val(1)) == gx0 &&
          VlasovMethods._axis_peierls_phase(ws.data, Val(2)) == gy0 &&
          VlasovMethods._axis_peierls_phase(ws.data, Val(3)) == gz0
end

@testset "f0 takes the kinetic velocity, $T" for T in (Float64, Float32)
    L = T(4π)
    zero3(x, y, z) = zero(T)
    one3(x, y, z) = one(T)
    maxwellian(v) = exp(-v^2 / 2) / sqrt(T(2π))
    perp(E) = exp(-E) / T(2π)
    # fx, fy and fz have temperatures of their own, so an exchange of two axes shows
    profile(θ) = (x, v) -> maxwellian(v / sqrt(T(θ)))
    landau(b, A...; g = one3, F = perp, Fz = maxwellian,
        kw...) = coadjoint_landau_maxwell_state(
        b, g, F, Fz, A..., zero3, zero3, zero3; kw...)
    separable(
        b, A...; f = (
            profile(1), profile(0.8), profile(1.2)), kw...) = CoadjointMaxwellState3D(
        b, f..., A..., zero3, zero3, zero3; kw...)
    function energies(st)
        i = coadjoint_maxwell_invariants(st)
        return [i.energy_kinetic_x, i.energy_kinetic_y, i.energy_kinetic_z] ./ i.mass
    end
    density(st) = (U = reshape(st.U, :, size(st, 4)); U * Diagonal(st.Λ) * U')

    @testset "energies" begin
        basis = CoadjointFourierBasis3D(L, L, L, 8, 6, 4; hbar = T(2))
        amplitudes = ((x, y, z) -> cos(y / 2) / 2, (x, y, z) -> sin(z / 2) / 2,
            (x, y, z) -> cos(x / 2) / 2)
        for state in (landau, separable)
            st0 = state(basis, zero3, zero3, zero3)
            e0 = energies(st0)
            # A uniform A = 1 is one node of the velocity lattice, along each axis in turn
            for d in 1:3
                A = ntuple(k -> k == d ? one3 : zero3, 3)
                @test maximum(abs, energies(state(basis, A...)) - e0) < 5e-3
            end
            st = state(basis, amplitudes...)
            @test abs(sum(energies(st) - e0)) < 0.08
            # Control: the factors of A = 0 with the same A, the profile of the canonical momentum
            control = CoadjointMaxwellState3D(basis, st0.U, st0.Λ, st.Ax, st.Ay, st.Az,
                st.Ex_perp, st.Ey_perp, st.Ez_perp)
            @test sum(energies(control) - e0) > 0.18
        end
    end

    # The dense factor of a non-uniform A tends to the state of a uniform A
    δ = sqrt(eps(T))
    basis = CoadjointFourierBasis3D(
        (T(-1), T(-1) + L), (T(2), T(2) + T(3π)), (zero(T), T(2.5π)), 6, 4, 4;
        hbar = coadjoint_magnetic_hbar(L, T(3π), one(T), T(4), 24))
    ripple(a) = (x, y, z) -> T(a) + δ * cos(x / 2 + T(0.4)) * cos(T(0.8) * z)
    uniform(a) = (x, y, z) -> T(a)
    @testset "limit of a uniform potential" begin
        a = (0.3, -0.2, 0.4)
        f = (
            (x, v) -> (1 + T(0.2) * cos(x / 2)) * maxwellian(v), profile(0.8), profile(1.2))
        near = density(separable(
            basis, ripple.(a)...; f, rtol = 0, project_coulomb = false))
        far = density(separable(
            basis, uniform.(a)...; f, rtol = 0, project_coulomb = false))
        @test norm(near - far) < 100 * δ * norm(far)
        # A uniform A keeps the Kronecker orbitals of the separable factors, bit for bit
        q = T(1.3)
        shifted = ntuple(d -> (x, v) -> f[d](x, v - q * T(a[d])), 3)
        d = CoadjointOrbitDistribution3D(basis, shifted...; q, rmax = 20)
        st = separable(basis, uniform.(a)...; f, q, rmax = 20, project_coulomb = false)
        @test st.U == d.U && st.Λ == d.Λ
        g(x, y, z) = 1 + T(0.2) * cos(x / 2) * sin(T(0.8) * z)
        # With B0 ≠ 0 a velocity at the edge of the Brillouin zone jumps from -Vmax to Vmax under a
        # small shift, which leaves (v - drift)² continuous for a zero drift only
        for (B0, drift) in ((zero(T), (T(0.3), T(-0.2))), (one(T), (zero(T), zero(T)))),
            rmax in (length(basis), 20)

            kw = (; g, B0, rtol = 0, rmax, drift, project_coulomb = false)
            near = landau(basis, ripple.((0, 0, 0))...; kw...)
            far = landau(basis, zero3, zero3, zero3; kw...)
            @test size(near) == size(far)
            @test isapprox(sum(near.Λ), sum(far.Λ); rtol = 100 * δ)
            rmax == 20 ||
                @test norm(density(near) - density(far)) < 100 * δ * norm(density(far))
        end
        st = separable(basis, ripple.(a)...; rmax = 20, project_coulomb = false)
        full = separable(basis, ripple.(a)...; rtol = 0, project_coulomb = false)
        @test size(st, 4) == 20 && isapprox(sum(st.Λ), sum(full.Λ); rtol = 256 * eps(T))
        cut = separable(
            basis, ripple.(a)...; rmax = 20, rescale_mass = false, project_coulomb = false)
        @test sum(cut.Λ) < 0.99 * sum(full.Λ)
        @test size(separable(basis, ripple.(a)...; rtol = 0.5, project_coulomb = false), 4) <
              20
    end

    @testset "A = 0 gives the factors of the distribution, bit for bit" begin
        g(x, y, z) = 1 + T(0.2) * cos(x / 2)
        for profile in (one3, g), B0 in (zero(T), one(T))

            d = coadjoint_landau_distribution(
                basis, profile, perp, maxwellian; B0, rmax = 20)
            st = landau(basis, zero3, zero3, zero3; g = profile, B0, rmax = 20)
            @test st.U == d.U && st.Λ == d.Λ
        end
    end

    @testset "Landau factor against its parts" begin
        tol = 256 * eps(T)
        ky = 2 * T(π) / T(3π)
        # A in the plane that does not depend on z: the 2D Landau state times the z modes
        Ax(x, y) = T(0.7) * cos(x / 2) + T(0.5) * sin(ky * y)
        Ay(x, y) = T(0.6) * cos(x / 2) + T(0.4) * cos(ky * y)
        basis2 = CoadjointFourierBasis2D(
            basis.x_domain, basis.y_domain, 6, 4; hbar = basis.hbar)
        zero2(x, y) = zero(T)
        kw = (; B0 = one(T), rtol = 0, project_coulomb = false)
        st3 = landau(basis, (x, y, z) -> Ax(x, y), (x, y, z) -> Ay(x, y), zero3; kw...)
        st2 = coadjoint_landau_maxwell_state(
            basis2, (x, y) -> one(T), perp, Ax, Ay, zero2, zero2; kw...)
        wz = basis.Lz * basis.hvz .* maxwellian.(basis.vz)
        Λ = sort(vec(st2.Λ * wz'); rev = true)
        @test maximum(abs, st3.Λ - Λ) < tol * Λ[1]

        # F_perp constant: the weight of an orbital is F_vz of its own kinetic energy along z,
        # with a longitudinal part of A_z that the gauge factor carries
        Az(x, y, z) = T(0.5) * cos(x / 2) + T(0.4) * sin(ky * y) + T(0.6) * cos(T(0.8) * z)
        st = landau(basis, zero3, zero3, Az; F = E -> one(T), kw...)
        worst = maximum(1:size(st, 4)) do c
            orbital = CoadjointMaxwellState3D(
                basis, st.U[:, :, :, c:c], T[1], st.Ax, st.Ay,
                st.Az, st.Ex_perp, st.Ey_perp, st.Ez_perp; B0 = st.B0)
            i = coadjoint_maxwell_invariants(orbital)
            w = (2 * T(π) * basis.hbar)^2 * (basis.Lz * basis.hvz) *
                exp(-i.energy_kinetic_z / i.mass) / sqrt(T(2π))
            abs(st.Λ[c] - w)
        end
        @test worst < tol * st.Λ[1]
    end

    @testset "the profiles take the projected potential" begin
        # Transverse, longitudinal and uniform parts: the projection removes the longitudinal one
        # and leaves a non-uniform A, which takes the dense factor
        ky, kz = 2 * T(π) / T(3π), T(0.8)
        mixed = (
            (x, y, z) -> T(0.5) * cos(ky * y) + T(0.4) * cos(x / 2) + T(0.1),
            (x, y, z) -> T(0.3) * sin(kz * z) + T(0.2) * cos(ky * y),
            (x, y, z) -> T(0.4) * cos(x / 2) - T(0.3) * sin(kz * z))
        for state in (landau, separable)
            st = state(basis, mixed...; rtol = 0)
            @test !VlasovMethods._is_uniform_potential_3d(
                basis, st.q, st.Ax, st.Ay, st.Az)
            ρ = density(st)
            stored = state(basis, st.Ax, st.Ay, st.Az; rtol = 0, project_coulomb = false)
            @test norm(ρ - density(stored)) < 256 * eps(T) * norm(ρ)
            # Control: the potential before the projection gives another state
            raw = state(basis, mixed...; rtol = 0, project_coulomb = false)
            @test norm(ρ - density(raw)) > 0.05 * norm(ρ)
        end
    end

    @testset "uniform potential after the projection" begin
        # On 26 modes the projection leaves a uniform potential uniform to round-off only
        b = CoadjointFourierBasis3D(L, L, L, 22, 26, 4; hbar = T(2))
        A = [fill(T(a), 22, 26, 4) for a in (1.1, -0.7, 0)]
        VlasovMethods._leray_project_nd_pair!(b, Tuple(A), map(copy, Tuple(A)))
        @test VlasovMethods._is_uniform_potential_3d(b, -one(T), A...)
        for d in 1:3
            B = map(copy, A)
            B[d][3, 2, 1] += T(1e-4)
            @test !VlasovMethods._is_uniform_potential_3d(b, -one(T), B...)
            Z = [zeros(T, 22, 26, 4) for _ in 1:3]
            @test VlasovMethods._is_zero_potential_3d(b, -one(T), Z...)
            Z[d][3, 2, 1] = T(1e-4)
            @test !VlasovMethods._is_zero_potential_3d(b, -one(T), Z...)
            # The bound of 16 eps(T) holds for q A and not for A
            Z[d][3, 2, 1] = 8 * eps(T) * maximum(abs, (b.vx, b.vy, b.vz)[d])
            for uniform in (VlasovMethods._is_uniform_potential_3d,
                VlasovMethods._is_zero_potential_3d)
                @test uniform(b, -T(1.5), Z...) && !uniform(b, -T(3), Z...)
            end
        end
        # A large component must not mask an O(1) transverse or non-uniform field in another
        # component (both with and without Coulomb projection)
        b_small = CoadjointFourierBasis3D(L, L, L, 6, 4, 4; hbar = T(2))
        big = T === Float32 ? 1.0f6 : 1.0e15
        Ax_uni(x, y, z) = big
        Ax_long(x, y, z) = big * cos(x / 2)
        Ay_tr(x, y, z) = T(0.5) * cos(x / 2)
        f_flat = ((x, v) -> one(T), profile(1), profile(1))
        e_ref_sep = energies(separable(b_small, zero3, Ay_tr, zero3; f = f_flat))[2]
        for pc in (true, false)
            st_sep = separable(
                b_small, Ax_uni, Ay_tr, zero3; f = f_flat, project_coulomb = pc)
            @test isapprox(energies(st_sep)[2], e_ref_sep; rtol = 64 * eps(T))
        end
        # The projection removes the large longitudinal component and keeps the transverse one
        st_sep = separable(b_small, Ax_long, Ay_tr, zero3; f = f_flat)
        @test maximum(abs, st_sep.Ay) > 0.4
        @test isapprox(energies(st_sep)[2], e_ref_sep; rtol = 64 * eps(T))
        e_no_A = energies(separable(b_small, zero3, zero3, zero3; f = f_flat))[2]
        @test abs(e_no_A - e_ref_sep) > 1e-3
        st_lan = landau(b_small, Ax_long, Ay_tr, zero3; project_coulomb = true)
        e_ref_lan = energies(landau(b_small, zero3, Ay_tr, zero3; project_coulomb = true))[2]
        @test abs(energies(st_lan)[2] - e_ref_lan) < T(1e-3)
        # In the factor, F_vz depends on (i, j, m) only, not on z node l
        fz_calls = Ref(0)
        fz_counted(v) = (fz_calls[] += 1; maxwellian(v))
        no_A = zeros(T, size(b_small))
        qAz = T[-Ay_tr(x, y, z) for x in b_small.x, y in b_small.y, z in b_small.z]
        VlasovMethods._build_landau_factor_3d(b_small, one3, perp, fz_counted, no_A, no_A,
            qAz, -one(T), zero(T), zero(T), zero(T), "test")
        @test fz_calls[] == length(b_small)
        # A longitudinal potential, of which the projection leaves rounding error only, takes the
        # factors of A = 0: the N × N factor would give other orbitals. The drifts leave no two
        # orbitals of one weight, so that the rounding error does not mix them.
        drifting(u) = (x, v) -> maxwellian(v - T(u))
        f = (drifting(0.3), drifting(-0.2), drifting(0.15))
        ky, kz = 2 * T(π) / T(3π), T(0.8)
        longitudinal = ((x, y, z) -> cos(x / 2) * cos(ky * y) - sin(x / 2 + kz * z),
            (x, y, z) -> -2 * ky * sin(x / 2) * sin(ky * y),
            (x, y, z) -> -2 * kz * sin(x / 2 + kz * z))
        for state in (landau, (b, A...) -> separable(b, A...; f))
            st, st0 = state(basis, longitudinal...), state(basis, zero3, zero3, zero3)
            @test 0 < maximum(abs, st.Ax) < 32 * eps(T)
            @test size(st) == size(st0) && isapprox(st.U, st0.U; rtol = sqrt(eps(T)))
        end
    end

    @testset "refusals, clipping and the zero state" begin
        for A in (one3, (x, y, z) -> cos(T(0.8) * z))
            scaled(a) = (x, y, z) -> a * A(x, y, z)
            build_l(; a = one(T), kw...) = landau(basis, scaled(a), zero3, scaled(a); kw...)
            build_s(; a = one(T), kw...) = separable(
                basis, scaled(a), zero3, scaled(a); kw...)
            for d in 1:3
                fields = ntuple(k -> k == d ? scaled(4 * sqrt(floatmax(T))) : zero3, 3)
                kw = (; q = sqrt(floatmax(T)), project_coulomb = false)
                @test_throws r"^ArgumentError: coadjoint_landau_maxwell_state: kinetic energy .* overflowed in" landau(
                    basis, fields...; kw...)
                @test_throws r"^ArgumentError: CoadjointMaxwellState3D: kinetic velocity .* overflowed in" separable(
                    basis, fields...; kw...)
            end
            for rmax in (0, length(basis) + 1, true)
                @test_throws r"^ArgumentError: coadjoint_landau_maxwell_state: rmax = " build_l(;
                    rmax)
            end

            for (name, bad) in (("g_xyz", (; g = (x, y, z) -> T(NaN))), (
                "F_perp", (; F = E -> T(NaN))),
                ("F_vz", (; Fz = v -> T(NaN))))
                @test_throws Regex("^ArgumentError: coadjoint_landau_maxwell_state: $name returned non-finite") build_l(;
                    bad...)
            end
            for (name, bad) in (("F_perp", (; F = E -> one(T) * im)),
                ("F_vz", (; Fz = v -> one(T) * im)),
                ("g_xyz", (; g = (x, y, z) -> one(T) * im)))
                @test_throws Regex("^ArgumentError: coadjoint_landau_maxwell_state: $name must return a real number") build_l(;
                    bad...)
            end
            for (d, name) in enumerate(("fx", "fy", "fz")),
                (value, text) in (
                    (T(NaN), "returned non-finite"),
                    (one(T) * im, "must return a real number"))

                f = ntuple(k -> k == d ? (x, v) -> value : profile(1), 3)
                @test_throws Regex("^ArgumentError: CoadjointMaxwellState3D: $name $text") build_s(;
                    f)
            end
            @test_throws r"^ArgumentError: CoadjointMaxwellState3D: fy must be callable" build_s(;
                f = (profile(1), 1, profile(1)))

            half(value) = v -> v > 0 ? maxwellian(v) : value
            pairs = ((build_l(; Fz = half(-one(T))), build_l(; Fz = half(zero(T)))),
                (build_l(; F = E -> E < 1 ? perp(E) : -one(T)),
                    build_l(; F = E -> E < 1 ? perp(E) : zero(T))),
                (build_l(; g = (x, y, z) -> cos(x / 2)),
                    build_l(; g = (x, y, z) -> max(cos(x / 2), zero(T)))),
                (build_s(; f = (profile(1), (y, v) -> half(-one(T))(v), profile(1))),
                    build_s(; f = (profile(1), (y, v) -> half(zero(T))(v), profile(1)))))
            for (clipped, reference) in pairs
                @test clipped.U == reference.U && clipped.Λ == reference.Λ
                @test sum(clipped.Λ) > 0
            end
            for empty in (build_l(; F = E -> zero(T)), build_l(; Fz = v -> zero(T)),
                build_l(; g = zero3), build_s(;
                f = (profile(1), profile(1), (z, v) -> zero(T))))
                @test size(empty) == (6, 4, 4, 1) && empty.Λ == [zero(T)]
            end
        end
    end
end

@testset "losses, $T" for T in (Float64, Float32)
    b = CoadjointFourierBasis3D(T(4π), T(3π), T(2.5π), 6, 4, 4; hbar = T(1.5))
    q = T(1.3)
    maxwellian(v) = exp(-v^2 / 2) / sqrt(T(2π))
    fx(x, v) = (T(0.9) + cos(x / 2)) * maxwellian(v - T(0.4))
    fy(y, v) = (T(0.8) + sin(2 * y / 3)) * maxwellian(T(0.8) * v)
    fz(z, v) = (1 + T(0.3) * cos(T(0.8) * z)) * maxwellian(v) * (1 - v^2 / 20)
    none(x, y, z) = zero(T)
    uniform = ((x, y, z) -> T(0.5), (x, y, z) -> T(-0.3), (x, y, z) -> T(0.2))
    varying = ((x, y, z) -> T(0.6) * cos(2 * y / 3), (x, y, z) -> T(-0.5) * sin(x / 2),
        (x, y, z) -> T(0.4) * cos(x / 2 + 2 * y / 3))
    # Each factor is clipped on its own, so the product of two negative values is clipped too
    clipped_product(a, b, c) = min(a, b, c) < 0 ? -abs(a * b * c) : a * b * c
    for A in (uniform, varying)
        build(fs...; kw...) = CoadjointMaxwellState3D(
            b, fs..., A..., none, none, none; q, kw...)
        raw = build(fx, fy, fz; rmax = 20, rescale_mass = false)
        state, messages = with_warnings(() -> build(fx, fy, fz; rmax = 20))
        kinetic(i, j, l, px, py, pz) = clipped_product(
            fx(b.x[i], px - q * state.Ax[i, j, l]),
            fy(b.y[j], py - q * state.Ay[i, j, l]), fz(b.z[l], pz - q * state.Az[i, j, l]))
        reference = reference_losses(kinetic, (1:6, 1:4, 1:4), (b.vx, b.vy, b.vz))
        mass = reference.mass * (b.hx * b.hvx) * (b.hy * b.hvy) * (b.hz * b.hvz)
        rank = 1 - sum(Float64, raw.Λ) / mass
        @test min(rank, reference.clipped, reference.outside) > 5e-3
        @test holds_losses(state, rank, reference.clipped, reference.outside)
        @test raw.losses === state.losses
        @test startswith(only(messages), "CoadjointMaxwellState3D: ")

        given(; kw...) = CoadjointMaxwellState3D(b, state.U, state.Λ, state.Ax, state.Ay,
            state.Az, state.Ex_perp, state.Ey_perp, state.Ez_perp; q, kw...)
        @test given().losses === map(T, NO_LOSSES)
        @test given(; state.losses).losses === state.losses
        @test given(;
            losses = (; outside = state.losses.outside, clipped = state.losses.clipped,
            rank = state.losses.rank)).losses === state.losses
        @test_throws r"^ArgumentError: CoadjointMaxwellState3D: losses\.rank must lie in \[0, 1\] or be NaN" given(;
            losses = (; rank = -1.0, clipped = 0.0, outside = 0.0))
        zero_axis(x, v) = zero(T)
        for fs in ((zero_axis, zero_axis, zero_axis), (fx, zero_axis, fz))
            zero_state, messages = with_warnings(() -> build(fs...))
            @test zero_state.losses === map(T, NO_LOSSES) && isempty(messages)
        end
        # A factor that is clipped as a whole, and factors whose product underflows
        clipped_state, _ = with_warnings(() -> build(fx, (y, v) -> -one(T), fz))
        @test clipped_state.Λ == [zero(T)] && clipped_state.losses.clipped === one(T)
        # Infinite outside values behave identically on uniform (separable) and varying A paths
        edge_y = maximum(abs, b.vy) + abs(q) * maximum(abs, state.Ay) + b.hvy / 2
        edge_z = maximum(abs, b.vz) + abs(q) * maximum(abs, state.Az) + b.hvz / 2
        fy_neginf(y, v) = abs(v) > edge_y ? T(-Inf) : one(T)
        fy_posinf(y, v) = abs(v) > edge_y ? T(Inf) : one(T)
        fz_posinf(z, v) = abs(v) > edge_z ? T(Inf) : one(T)
        z_neginf, z_msgs = with_warnings(
            () -> build(zero_axis, fy_neginf, (z, v) -> one(T)))
        @test z_neginf.losses === map(T, NO_LOSSES) && isempty(z_msgs)
        neg_posinf, np_msgs = with_warnings(
            () -> build((x, v) -> -one(T), fy_posinf, (z, v) -> one(T)))
        @test isnan(neg_posinf.losses.outside) && length(np_msgs) == 1
        both_inf, bi_msgs = with_warnings(
            () -> build((x, v) -> one(T), fy_neginf, fz_posinf))
        @test isnan(both_inf.losses.outside) && length(bi_msgs) == 1
    end
    # The sums for the losses call the profiles without run-time dispatch, which would allocate
    # hundreds of times the N × N factor
    factor = sizeof(Complex{T}) * length(b)^2
    @test min_allocated(3, CoadjointMaxwellState3D, b, fx, fy, fz, varying..., none, none,
        none; rmax = 20) < 20 * factor
    @test min_allocated(3, coadjoint_landau_maxwell_state, b, (x, y, z) -> one(T),
        E -> exp(-E), maxwellian, varying..., none, none, none; rmax = 20) < 20 * factor
    tiny = T === Float64 ? 1e-110 : 1.0f-16
    small = ntuple(_ -> (x, v) -> tiny * maxwellian(v), 3)
    state, _ = with_warnings(() -> CoadjointMaxwellState3D(
        b, small..., none, none, none, none, none, none; q))
    @test state.Λ == [zero(T)] && state.losses.outside > 0.01
end

@testset "3D order-2 self-convergence on non-square grid with oblique A, $T" for T in (
    Float64, Float32)
    Lx, Ly, Lz = T(4π), T(3π), T(2.5π)
    kx0, ky0, kz0 = T(2π) / Lx, T(2π) / Ly, T(2π) / Lz
    basis = CoadjointFourierBasis3D(
        (zero(T), Lx), (zero(T), Ly), (zero(T), Lz), 8, 6, 4; hbar = one(T))
    # Divergence-free A varying obliquely along all three axes so all three Peierls potentials
    # λ_x, λ_y, λ_z are distinct and nonzero.
    Ax_fn(x, y, z) = T(0.18) * ky0 * cos(kx0 * x + ky0 * y) +
                     T(0.10) * kz0 * sin(kx0 * x - kz0 * z)
    Ay_fn(x, y, z) = -T(0.18) * kx0 * cos(kx0 * x + ky0 * y) +
                     T(0.12) * kz0 * cos(ky0 * y + kz0 * z)
    Az_fn(x, y, z) = T(0.10) * kx0 * sin(kx0 * x - kz0 * z) -
                     T(0.12) * ky0 * cos(ky0 * y + kz0 * z)
    Ex_fn(x, y, z) = T(0.05) * sin(kz0 * z) + T(0.03) * cos(ky0 * y)
    Ey_fn(x, y, z) = -T(0.04) * cos(kx0 * x) + T(0.03) * sin(kz0 * z)
    Ez_fn(x, y, z) = T(0.04) * cos(ky0 * y) - T(0.02) * sin(kx0 * x)
    fx = _separable_axis_vm3d(T, Lx; alpha = T(0.15))
    fy = _separable_axis_vm3d(T, Ly; alpha = T(0.12), use_sin = true)
    fz = _separable_axis_vm3d(T, Lz; alpha = T(0.10))
    st0 = CoadjointMaxwellState3D(
        basis, fx, fy, fz, Ax_fn, Ay_fn, Az_fn, Ex_fn, Ey_fn, Ez_fn;
        q = T(-1.3), rmax = 4, project_coulomb = true)
    m2 = CoadjointMaxwellSplitting(2; diamagnetic = true)
    T_end = T(0.2)
    function evolve_n(nsteps::Int)
        st = _copy_maxwell_3d(st0)
        ws = CoadjointMaxwellWorkspace(st)
        dt = T_end / nsteps
        for _ in 1:nsteps
            coadjoint_maxwell_step!(st, m2, ws, dt)
        end
        return st
    end
    st_ref = evolve_n(16)
    st_1 = evolve_n(2)
    st_2 = evolve_n(4)
    err(a, b) = norm(a.U - b.U) + norm(a.Ax - b.Ax) + norm(a.Ay - b.Ay) +
                norm(a.Az - b.Az) +
                norm(a.Ex_perp - b.Ex_perp) + norm(a.Ey_perp - b.Ey_perp) +
                norm(a.Ez_perp - b.Ez_perp)
    e1 = err(st_1, st_ref)
    e2 = err(st_2, st_ref)
    e_0 = coadjoint_maxwell_invariants(st0).energy
    e_ref = coadjoint_maxwell_invariants(st_ref).energy
    @test eltype(st_1.U) === Complex{T} && eltype(st_1.Ax) === T &&
          eltype(st_1.Ay) === T && eltype(st_1.Az) === T &&
          eltype(st_1.Ex_perp) === T && eltype(st_1.Ey_perp) === T &&
          eltype(st_1.Ez_perp) === T && e_ref isa T
    @test e2 > zero(T)
    @test T(3.5) <= e1 / e2 <= T(4.5)
    @test abs(e_ref - e_0) / abs(e_0) < T(1e-3)
end

@testset "Three-argument 3D coadjoint_maxwell_step! infers state type, $T" for T in (
    Float64, Float32)
    basis = CoadjointFourierBasis3D(
        (zero(T), T(4π)), (zero(T), T(3π)), (zero(T), T(2.5π)), 6, 4, 4; hbar = one(T))
    st = _make_maxwell_3d_state(basis; rmax = 4)
    for dia in (true, false), ord in (2, 4)

        ret = @inferred coadjoint_maxwell_step!(
            st, CoadjointMaxwellSplitting(ord; diamagnetic = dia), T(0.02))
        @test ret === st && eltype(ret.U) === Complex{T}
    end
end
