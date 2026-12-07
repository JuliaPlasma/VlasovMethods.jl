using LinearAlgebra
using OffsetArrays
using Test
using VlasovMethods

const TUCKER_VM_2D_EXPORTS = (
    :CoadjointTuckerMaxwellState2D,
    :CoadjointTuckerSplitting,
    :reconstruct_orbitals,
    :coadjoint_maxwell_fields,
    :coadjoint_maxwell_invariants,
    :coadjoint_maxwell_step!
)

function _tvm_oblique_f0(::Type{T}, Lx::T, Ly::T;
        ax0::T = zero(T), ay0::T = zero(T),
        alpha::T = T(0.18), sx::T = T(0.65), sy::T = T(0.8)) where {T <: AbstractFloat}
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    inv_norm = inv(T(2) * T(π) * sx * sy)
    return (x, y, vx, vy) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        vxT = T(vx)
        vyT = T(vy)
        (one(T) + alpha * cos(kx0 * dx + ky0 * dy) + T(0.08) * sin(kx0 * dx)) *
        exp(-T(0.5) * ((vxT / sx)^2 + (vyT / sy)^2)) * inv_norm
    end
end

function _tvm_filamentation_f0(::Type{T}, Lx::T, Ly::T) where {T <: AbstractFloat}
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    sx = T(0.55)
    sy = T(0.5)
    vbx = T(1.15)
    vby = T(0.95)
    cx = inv(sqrt(T(2) * T(π)) * sx)
    cy = inv(sqrt(T(2) * T(π)) * sy)
    return (x, y, vx, vy) -> begin
        xT = T(x)
        yT = T(y)
        vxT = T(vx)
        vyT = T(vy)
        gxy = one(T) + T(0.08) * cos(kx0 * xT) + T(0.06) * sin(ky0 * yT) +
              T(0.10) * cos(kx0 * xT + ky0 * yT) + T(0.05) * sin(T(2) * kx0 * xT - ky0 * yT)
        fvx = T(0.5) * cx *
              (exp(-T(0.5) * ((vxT - vbx) / sx)^2) + exp(-T(0.5) * ((vxT + vbx) / sx)^2))
        fvy = T(0.5) * cy *
              (exp(-T(0.5) * ((vyT - vby) / sy)^2) + exp(-T(0.5) * ((vyT + vby) / sy)^2))
        gxy * fvx * fvy
    end
end

function _tvm_make_exact_state(basis::CoadjointFourierBasis2D{T};
        q::T = T(-1.35), rmax::Int = min(10, length(basis)),
        rtol::T = T(1e-9), f0 = nothing) where {T <: Union{Float32, Float64}}
    kx0 = T(2) * T(π) / basis.Lx
    ky0 = T(2) * T(π) / basis.Ly
    ax0 = first(basis.x_domain)
    ay0 = first(basis.y_domain)
    Ax_fn = (x, y) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        -T(0.09) * ky0 * sin(kx0 * dx + ky0 * dy) + T(0.05) * cos(ky0 * dy)
    end
    Ay_fn = (x, y) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        T(0.09) * kx0 * sin(kx0 * dx + ky0 * dy) - T(0.07) * kx0 * cos(kx0 * dx)
    end
    Ex_fn = (x, y) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        T(0.06) * sin(ky0 * dy) + T(0.04) * ky0 * cos(kx0 * dx - ky0 * dy)
    end
    Ey_fn = (x, y) -> begin
        dx = T(x) - ax0
        dy = T(y) - ay0
        -T(0.05) * cos(kx0 * dx) + T(0.04) * kx0 * cos(kx0 * dx - ky0 * dy)
    end
    f_use = f0 === nothing ? _tvm_oblique_f0(T, basis.Lx, basis.Ly; ax0, ay0) : f0
    return CoadjointMaxwellState2D(
        basis, f_use, Ax_fn, Ay_fn, Ex_fn, Ey_fn; q, rmax, rtol, project_coulomb = true)
end

function _tvm_copy(st::CoadjointTuckerMaxwellState2D{T}) where {T}
    return CoadjointTuckerMaxwellState2D(st.basis, st.Phi, st.Xi, st.C, st.Λ,
        st.Ax, st.Ay, st.Ex_perp, st.Ey_perp; q = st.q)
end

function _tvm_snapshot(st::CoadjointTuckerMaxwellState2D)
    return (Phi = copy(st.Phi), Xi = copy(st.Xi), C = copy(st.C), Λ = copy(st.Λ),
        Ax = copy(st.Ax), Ay = copy(st.Ay),
        Ex_perp = copy(st.Ex_perp), Ey_perp = copy(st.Ey_perp))
end

function _tvm_matches_snapshot(st::CoadjointTuckerMaxwellState2D, snap)
    return st.Phi == snap.Phi && st.Xi == snap.Xi && st.C == snap.C && st.Λ == snap.Λ &&
           st.Ax == snap.Ax && st.Ay == snap.Ay &&
           st.Ex_perp == snap.Ex_perp && st.Ey_perp == snap.Ey_perp
end

function _tvm_dft_matrix(::Type{T}, N::Int) where {T <: AbstractFloat}
    return Complex{T}[cispi(-T(2 * mod((m - 1) * (i - 1), N)) / T(N))
                      for m in 1:N, i in 1:N]
end

function _tvm_idft_matrix(::Type{T}, N::Int) where {T <: AbstractFloat}
    return Complex{T}[cispi(T(2 * mod((i - 1) * (m - 1), N)) / T(N)) / T(N)
                      for i in 1:N, m in 1:N]
end

function _tvm_reference_weyl_current_and_kinetic(basis::CoadjointFourierBasis2D{T},
        U::Array{Complex{T}, 3}, Λ::Vector{T}, q::T,
        Ax::Matrix{T}, Ay::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny, R = size(U)
    Fx = _tvm_dft_matrix(T, Nx)
    iFx = _tvm_idft_matrix(T, Nx)
    Fy = _tvm_dft_matrix(T, Ny)
    iFy = _tvm_idft_matrix(T, Ny)
    Px_op = iFx * (basis.vx .* Fx)
    Py_op = iFy * (basis.vy .* Fy)
    Py_opT = transpose(Py_op)
    inv_h = inv(basis.hx * basis.hy)
    n = zeros(T, Nx, Ny)
    Jx = zeros(T, Nx, Ny)
    Jy = zeros(T, Nx, Ny)
    E_kin = zero(T)
    for a in 1:R
        la = Λ[a]
        Ua = @view U[:, :, a]
        pxU = Px_op * Ua
        pyU = Ua * Py_opT
        vxU = pxU .- (q .* Ax) .* Ua
        vyU = pyU .- (q .* Ay) .* Ua
        E_kin += T(0.5) * la * (sum(abs2, vxU) + sum(abs2, vyU))
        @inbounds for j in 1:Ny, i in 1:Nx

            u = Ua[i, j]
            n[i, j] += la * abs2(u) * inv_h
            Jx[i, j] += (q * la * inv_h) * real(conj(u) * pxU[i, j])
            Jy[i, j] += (q * la * inv_h) * real(conj(u) * pyU[i, j])
        end
    end
    Jx .-= (q * q) .* Ax .* n
    Jy .-= (q * q) .* Ay .* n
    return n, Jx, Jy, E_kin
end

function _tvm_pad_orthonormal(
        U_sub::Matrix{Complex{T}}, m_target::Int) where {T <: AbstractFloat}
    N, r = size(U_sub)
    @assert r <= m_target <= N
    r == m_target && return copy(U_sub)
    F = qr(U_sub)
    Q_full = F.Q * Matrix{Complex{T}}(I, N, m_target)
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

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in TUCKER_VM_2D_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
end

@testset "CoadjointTuckerMaxwellState2D HOSVD, fast Weyl fields/invariants, and aliasing, $T" for T in (
    Float64, Float32)
    ax, bx = T(-1.1), T(3.3)
    ay, by = T(0.3), T(3.6)
    Lx, Ly = bx - ax, by - ay
    Nx, Ny = 8, 6
    hbar = T(0.8)
    q = T(-1.4)
    basis = CoadjointFourierBasis2D((ax, bx), (ay, by), Nx, Ny; hbar)
    st_exact = _tvm_make_exact_state(basis; q, rmax = 10, rtol = T(1e-8))
    R = size(st_exact, 3)

    tol_rec = T === Float64 ? 1e-13 : 1.0f-5
    tol_fld = T === Float64 ? 1e-12 : 1.0f-4
    tol_div = T === Float64 ? 1e-13 : 1.0f-5

    # Full-rank HOSVD projection (mx = Nx, my = Ny)
    tk_full = CoadjointTuckerMaxwellState2D(st_exact, Nx, Ny)
    @test tk_full isa CoadjointTuckerMaxwellState2D{T}
    @test isconcretetype(typeof(tk_full))
    @test all(f -> isconcretetype(fieldtype(typeof(tk_full), f)), fieldnames(typeof(tk_full)))
    @test eltype(tk_full) === T
    @test eltype(typeof(tk_full)) === T
    @test eltype(CoadjointTuckerMaxwellState2D{T}) === T
    @test size(tk_full) == (Nx, Ny, R)
    @test size(tk_full, 1) == Nx
    @test size(tk_full, 2) == Ny
    @test size(tk_full, 3) == R
    @test size(tk_full, 4) == 1
    @test_throws BoundsError((Nx, Ny, R), 0) size(tk_full, 0)
    @test tk_full.q === q

    U_rec = @inferred reconstruct_orbitals(tk_full)
    @test U_rec isa Array{Complex{T}, 3}
    @test size(U_rec) == size(st_exact.U)
    @test norm(U_rec - st_exact.U) / norm(st_exact.U) < tol_rec

    # Fast fields parity vs CoadjointMaxwellState2D and explicit reconstructed-U Weyl current
    flds_ex = coadjoint_maxwell_fields(st_exact)
    flds_tk = @inferred coadjoint_maxwell_fields(tk_full)
    expected_fld_keys = (
        :n, :ϕ, :Ex, :Ey, :Bz, :Ax, :Ay, :Ex_perp, :Ey_perp, :Jx, :Jy
    )
    @test keys(flds_tk) == expected_fld_keys
    for k in expected_fld_keys
        arr = getfield(flds_tk, k)
        @test arr isa Matrix{T}
        @test size(arr) == (Nx, Ny)
    end
    for k in (:n, :ϕ, :Ex, :Ey, :Bz, :Ax, :Ay, :Ex_perp, :Ey_perp)
        @test isapprox(getfield(flds_tk, k), getfield(flds_ex, k);
            rtol = tol_fld, atol = tol_fld)
    end
    # Returned fields do not alias state arrays
    flds_tk.Ax[1, 1] += one(T)
    flds_tk.Ay[1, 1] += one(T)
    flds_tk.Ex_perp[1, 1] += one(T)
    flds_tk.Ey_perp[1, 1] += one(T)
    @test flds_tk.Ax != tk_full.Ax
    @test flds_tk.Ay != tk_full.Ay
    @test flds_tk.Ex_perp != tk_full.Ex_perp
    @test flds_tk.Ey_perp != tk_full.Ey_perp

    n_ref, Jx_ref, Jy_ref, Ekin_ref = _tvm_reference_weyl_current_and_kinetic(
        basis, U_rec, tk_full.Λ, tk_full.q, tk_full.Ax, tk_full.Ay)
    @test isapprox(flds_tk.n, n_ref; rtol = tol_fld, atol = tol_fld)
    @test maximum(abs, tk_full.Ax) > T(1e-2) && maximum(abs, tk_full.Ay) > T(1e-2)
    @test isapprox(flds_tk.Jx, Jx_ref; rtol = tol_fld, atol = tol_fld)
    @test isapprox(flds_tk.Jy, Jy_ref; rtol = tol_fld, atol = tol_fld)
    # Confirm diamagnetic term is substantial relative to the comparison tolerance
    dia_x = maximum(abs, (q * q) .* tk_full.Ax .* n_ref)
    dia_y = maximum(abs, (q * q) .* tk_full.Ay .* n_ref)
    @test dia_x > T(1e-3) && dia_y > T(1e-3)

    # Invariants parity vs CoadjointMaxwellState2D and explicit Weyl kinetic energy
    inv_ex = coadjoint_maxwell_invariants(st_exact)
    inv_tk = @inferred coadjoint_maxwell_invariants(tk_full)
    expected_inv_keys = (
        :mass, :energy_kinetic, :energy_E_long, :energy_E_perp, :energy_B, :energy,
        :purity_casimir, :cubic_casimir, :gauss_error, :div_A_error, :div_E_perp_error,
        :orth_Phi, :orth_Xi, :orth_C, :max_orthonormality_error
    )
    @test keys(inv_tk) == expected_inv_keys
    for k in expected_inv_keys
        @test getfield(inv_tk, k) isa T
    end
    @test inv_tk.energy ===
          inv_tk.energy_kinetic + inv_tk.energy_E_long + inv_tk.energy_E_perp +
          inv_tk.energy_B
    for k in (:mass, :energy_E_long, :energy_E_perp, :energy_B,
        :purity_casimir, :cubic_casimir)
        @test isapprox(getfield(inv_tk, k), getfield(inv_ex, k); rtol = tol_fld)
    end
    @test isapprox(inv_tk.energy_kinetic, Ekin_ref; rtol = tol_fld)
    @test inv_tk.gauss_error < tol_div
    @test inv_tk.div_A_error < tol_div
    @test inv_tk.div_E_perp_error < tol_div
    @test inv_tk.orth_Phi < tol_fld
    @test inv_tk.orth_Xi < tol_fld
    @test inv_tk.orth_C < tol_fld
    @test inv_tk.max_orthonormality_error < tol_fld

    # Exact cubic Casimir normalisation Tr(ρ^3) / (48π^4 ħ^4) and purity Casimir Tr(ρ^2) / (8π^2 ħ^2)
    c2_exact = sum(abs2, tk_full.Λ) / (T(8) * T(π)^2 * hbar^2)
    c3_exact = sum(l -> l^3, tk_full.Λ) / (T(48) * T(π)^4 * hbar^4)
    @test isapprox(inv_tk.purity_casimir, c2_exact; rtol = tol_fld)
    @test isapprox(inv_tk.cubic_casimir, c3_exact; rtol = tol_fld)

    # Reduced-rank HOSVD for both contraction branches (Nx * my^2 <= Ny * mx^2 and >)
    for (mx_r, my_r) in ((4, 4), (5, 3), (3, 5))
        tk_r = CoadjointTuckerMaxwellState2D(st_exact, mx_r, my_r)
        @test size(tk_r) == (Nx, Ny, R)
        @test size(tk_r.Phi) == (Nx, mx_r)
        @test size(tk_r.Xi) == (Ny, my_r)
        @test size(tk_r.C) == (mx_r, my_r, R)
        f_r = coadjoint_maxwell_fields(tk_r)
        i_r = coadjoint_maxwell_invariants(tk_r)
        U_r = reconstruct_orbitals(tk_r)
        n_r, Jx_r, Jy_r, Ekin_r = _tvm_reference_weyl_current_and_kinetic(
            basis, U_r, tk_r.Λ, q, tk_r.Ax, tk_r.Ay)
        @test isapprox(f_r.n, n_r; rtol = tol_fld, atol = tol_fld)
        @test isapprox(f_r.Jx, Jx_r; rtol = tol_fld, atol = tol_fld)
        @test isapprox(f_r.Jy, Jy_r; rtol = tol_fld, atol = tol_fld)
        @test isapprox(i_r.energy_kinetic, Ekin_r; rtol = tol_fld)
        @test isapprox(i_r.purity_casimir, inv_ex.purity_casimir; rtol = tol_fld)
        @test isapprox(i_r.cubic_casimir, inv_ex.cubic_casimir; rtol = tol_fld)
        @test i_r.orth_Phi < tol_fld && i_r.orth_Xi < tol_fld &&
              i_r.orth_C < tol_fld && i_r.max_orthonormality_error < tol_fld
        @test i_r.gauss_error < tol_div && i_r.div_A_error < tol_div &&
              i_r.div_E_perp_error < tol_div
    end

    # Weighted HOSVD prioritises high-weight orbitals over equal-norm low-weight orbitals
    b_w = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(3π)), 4, 4; hbar = T(0.8))
    Fx_w = Complex{T}[cispi(-T(2 * mod((m - 1) * (i - 1), 4)) / T(4)) / T(2)
                      for i in 1:4, m in 1:4]
    Fy_w = Complex{T}[cispi(-T(2 * mod((m - 1) * (j - 1), 4)) / T(4)) / T(2)
                      for j in 1:4, m in 1:4]
    # Orbital 1 (Λ = 1) has mode singular values (0.8, 0.6) on modes (1, 2);
    # orbital 2 (Λ = 1e-6) has (0.71, ~0.704) on orthogonal modes (3, 4).
    # Unweighted HOSVD drops mode 2 (0.6 < 0.704) and introduces O(0.6) error on orbital 1.
    U1_w = T(0.8) .* (Fx_w[:, 1] * transpose(Fy_w[:, 1])) .+
           T(0.6) .* (Fx_w[:, 2] * transpose(Fy_w[:, 2]))
    s2a_w = T(0.71)
    s2b_w = sqrt(one(T) - s2a_w^2)
    U2_w = s2a_w .* (Fx_w[:, 3] * transpose(Fy_w[:, 3])) .+
           s2b_w .* (Fx_w[:, 4] * transpose(Fy_w[:, 4]))
    U_w = Array{Complex{T}, 3}(undef, 4, 4, 2)
    U_w[:, :, 1] .= U1_w
    U_w[:, :, 2] .= U2_w
    Z4_w = zeros(T, 4, 4)
    st_w = CoadjointMaxwellState2D(b_w, U_w, T[one(T), T(1e-6)], Z4_w, Z4_w, Z4_w, Z4_w;
        q = T(-1.2))
    tk_w = CoadjointTuckerMaxwellState2D(st_w, 2, 2)
    U_w_rec = reconstruct_orbitals(tk_w)
    @test norm(U_w_rec[:, :, 1] - U1_w) < (T === Float64 ? 1e-12 : 1.0f-5)
    inv_w_st = coadjoint_maxwell_invariants(st_w)
    inv_w_tk = coadjoint_maxwell_invariants(tk_w)
    ekin_w_st = inv_w_st.energy_kinetic_x + inv_w_st.energy_kinetic_y
    @test abs(inv_w_tk.energy_kinetic - ekin_w_st) / ekin_w_st < T(1e-4)
    f_w_st = coadjoint_maxwell_fields(st_w)
    f_w_tk = coadjoint_maxwell_fields(tk_w)
    @test norm(f_w_tk.n - f_w_st.n) / norm(f_w_st.n) < T(1e-4)

    # Non-orthonormal direct state: fast fields and fast invariants match explicit reconstructed U
    tk_red = CoadjointTuckerMaxwellState2D(st_exact, 4, 4)
    Phi_no = copy(tk_red.Phi)
    Phi_no[:, 1] .*= T(1.25)
    Phi_no[:, 2] .+= Complex{T}(T(0.18), T(-0.12)) .* Phi_no[:, 1]
    Xi_no = copy(tk_red.Xi)
    Xi_no[:, 1] .*= T(0.85)
    Xi_no[:, 2] .+= Complex{T}(T(-0.15), T(0.22)) .* Xi_no[:, 1]
    tk_no = CoadjointTuckerMaxwellState2D(basis, Phi_no, Xi_no, tk_red.C, tk_red.Λ,
        tk_red.Ax, tk_red.Ay, tk_red.Ex_perp, tk_red.Ey_perp; q)
    U_no = reconstruct_orbitals(tk_no)
    st_no_ex = CoadjointMaxwellState2D(basis, U_no, tk_no.Λ,
        tk_no.Ax, tk_no.Ay, tk_no.Ex_perp, tk_no.Ey_perp; q)
    f_no = coadjoint_maxwell_fields(tk_no)
    i_no = coadjoint_maxwell_invariants(tk_no)
    i_no_ex = coadjoint_maxwell_invariants(st_no_ex)
    n_no, Jx_no, Jy_no, Ekin_no = _tvm_reference_weyl_current_and_kinetic(
        basis, U_no, tk_no.Λ, q, tk_no.Ax, tk_no.Ay)
    @test i_no.orth_Phi > T(0.15) && i_no.orth_Xi > T(0.15)
    @test isapprox(f_no.n, n_no; rtol = tol_fld, atol = tol_fld)
    @test isapprox(f_no.Jx, Jx_no; rtol = tol_fld, atol = tol_fld)
    @test isapprox(f_no.Jy, Jy_no; rtol = tol_fld, atol = tol_fld)
    @test isapprox(i_no.energy_kinetic, Ekin_no; rtol = tol_fld)
    for k in (:mass, :energy_E_long, :energy_E_perp, :energy_B,
        :purity_casimir, :cubic_casimir, :max_orthonormality_error)
        @test isapprox(getfield(i_no, k), getfield(i_no_ex, k); rtol = tol_fld)
    end

    # Nyquist-consistent energy_B check: pure Nyquist Ax mode has positive energy_B and is rotated by H_EM
    Ax_nyq = Matrix{T}([T(0.2) * (isodd(i) ? one(T) : -one(T)) for i in 1:Nx, j in 1:Ny])
    Z_xy = zeros(T, Nx, Ny)
    Phi_u = Matrix{Complex{T}}(I, Nx, 2)
    Xi_u = Matrix{Complex{T}}(I, Ny, 2)
    C_u = zeros(Complex{T}, 2, 2, 1)
    C_u[1, 1, 1] = one(Complex{T})
    tk_nyq = CoadjointTuckerMaxwellState2D(
        basis, Phi_u, Xi_u, C_u, T[zero(T)], Ax_nyq, Z_xy, Z_xy, Z_xy; q)
    i_nyq0 = coadjoint_maxwell_invariants(tk_nyq)
    k2_nyq = basis.k2[Nx ÷ 2 + 1, 1]
    e_nyq_exact = T(0.5) * Lx * Ly * k2_nyq * T(0.2)^2
    @test isapprox(i_nyq0.energy_B, e_nyq_exact; rtol = tol_fld)
    coadjoint_maxwell_step!(
        tk_nyq, CoadjointTuckerSplitting(; variant = :df, order = 2), T(0.15))
    i_nyq1 = coadjoint_maxwell_invariants(tk_nyq)
    @test i_nyq1.energy_E_perp > T(1e-4)
    @test isapprox(i_nyq1.energy_B + i_nyq1.energy_E_perp, i_nyq0.energy_B; rtol = tol_fld)

    # Edge cases: R = 1 (Ny * R < Nx) and all-zero Λ
    st_r1 = CoadjointMaxwellState2D(basis, st_exact.U[:, :, 1:1], T[zero(T)],
        st_exact.Ax, st_exact.Ay, st_exact.Ex_perp, st_exact.Ey_perp; q)
    tk_r1 = CoadjointTuckerMaxwellState2D(st_r1, Nx, Ny)
    @test size(tk_r1) == (Nx, Ny, 1)
    @test norm(reconstruct_orbitals(tk_r1) - st_r1.U) / norm(st_r1.U) < tol_rec
    i_r1 = coadjoint_maxwell_invariants(tk_r1)
    @test i_r1.mass === zero(T) && i_r1.purity_casimir === zero(T) &&
          i_r1.cubic_casimir === zero(T)
    @test i_r1.orth_Phi < tol_fld && i_r1.orth_Xi < tol_fld && i_r1.orth_C < tol_fld

    # No aliasing on direct constructor or HOSVD constructor
    Phi_in = copy(tk_red.Phi)
    Xi_in = copy(tk_red.Xi)
    C_in = copy(tk_red.C)
    Λ_in = copy(tk_red.Λ)
    Ax_in = copy(tk_red.Ax)
    Ay_in = copy(tk_red.Ay)
    Ex_in = copy(tk_red.Ex_perp)
    Ey_in = copy(tk_red.Ey_perp)
    tk_dir = CoadjointTuckerMaxwellState2D(
        basis, Phi_in, Xi_in, C_in, Λ_in, Ax_in, Ay_in, Ex_in, Ey_in; q)
    snap_dir = _tvm_snapshot(tk_dir)
    Phi_in[1, 1] += Complex{T}(T(5), T(3))
    Xi_in[1, 1] += Complex{T}(T(5), T(3))
    C_in[1, 1, 1] += Complex{T}(T(5), T(3))
    Λ_in[1] += T(5)
    Ax_in[1, 1] += T(5)
    Ay_in[1, 1] += T(5)
    Ex_in[1, 1] += T(5)
    Ey_in[1, 1] += T(5)
    @test _tvm_matches_snapshot(tk_dir, snap_dir)

    st_exact_mut = CoadjointMaxwellState2D(basis, st_exact.U, st_exact.Λ,
        st_exact.Ax, st_exact.Ay, st_exact.Ex_perp, st_exact.Ey_perp; q)
    tk_from_mut = CoadjointTuckerMaxwellState2D(st_exact_mut, 4, 4)
    snap_fm = _tvm_snapshot(tk_from_mut)
    st_exact_mut.Ax[1, 1] += T(9)
    st_exact_mut.Ay[1, 1] += T(9)
    st_exact_mut.Ex_perp[1, 1] += T(9)
    st_exact_mut.Ey_perp[1, 1] += T(9)
    st_exact_mut.Λ[1] += T(9)
    @test _tvm_matches_snapshot(tk_from_mut, snap_fm)
end

@testset "CoadjointTuckerMaxwellState2D validation guards, $T" for T in (Float64, Float32)
    basis = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(3π)), 6, 4; hbar = one(T))
    Phi = Matrix{Complex{T}}(I, 6, 3)
    Xi = Matrix{Complex{T}}(I, 4, 2)
    C = zeros(Complex{T}, 3, 2, 2)
    C[1, 1, 1] = one(Complex{T})
    C[2, 2, 2] = one(Complex{T})
    Λ = T[T(0.6), T(0.4)]
    Z = zeros(T, 6, 4)

    # Shape mismatches
    @test_throws r"^DimensionMismatch: CoadjointTuckerMaxwellState2D: Phi has" CoadjointTuckerMaxwellState2D(
        basis, Matrix{Complex{T}}(I, 5, 3), Xi, C, Λ, Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointTuckerMaxwellState2D: Xi has" CoadjointTuckerMaxwellState2D(
        basis, Phi, Matrix{Complex{T}}(I, 5, 2), C, Λ, Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointTuckerMaxwellState2D: C has core size" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, zeros(Complex{T}, 2, 2, 2), Λ, Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointTuckerMaxwellState2D: Λ has length" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, T[one(T)], Z, Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointTuckerMaxwellState2D: Ax has size" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, zeros(T, 5, 4), Z, Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointTuckerMaxwellState2D: Ay has size" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, zeros(T, 6, 3), Z, Z)
    @test_throws r"^DimensionMismatch: CoadjointTuckerMaxwellState2D: Ex_perp has size" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, Z, zeros(T, 4, 6), Z)
    @test_throws r"^DimensionMismatch: CoadjointTuckerMaxwellState2D: Ey_perp has size" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, Z, Z, zeros(T, 6, 5))

    # Non-1-based arrays
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointTuckerMaxwellState2D(
        basis, OffsetArray(Phi, 0:5, 1:3), Xi, C, Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, OffsetArray(Z, 0:5, 1:4), Z, Z, Z)

    # Invalid ranks
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: mx =" CoadjointTuckerMaxwellState2D(
        basis, zeros(Complex{T}, 6, 7), Xi, zeros(Complex{T}, 7, 2, 2), Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: my =" CoadjointTuckerMaxwellState2D(
        basis, Phi, zeros(Complex{T}, 4, 5), zeros(Complex{T}, 3, 5, 2), Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: rank R =" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, zeros(Complex{T}, 3, 2, 7), ones(T, 7), Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: rank R =" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, zeros(Complex{T}, 3, 2, 0), T[], Z, Z, Z, Z)

    # Invalid q
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: q must be" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, Z, Z, Z; q = zero(T))
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: q must be" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, Z, Z, Z; q = T(NaN))
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: q must be" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, Z, Z, Z; q = T(Inf))
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: q must be a real number, got Bool" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, Z, Z, Z; q = true)

    # Bool entries (including Complex{Bool}, Complex{Real} holding Bool, and Vector{Real} holding Bool)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Phi entries must be numeric, not Bool" CoadjointTuckerMaxwellState2D(
        basis, trues(6, 3), Xi, C, Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Phi entries must be numeric, not Bool" CoadjointTuckerMaxwellState2D(
        basis, fill(Complex(true, false), 6, 3), Xi, C, Λ, Z, Z, Z, Z)
    Phi_cr = Matrix{Complex{Real}}(Phi)
    Phi_cr[1, 1] = Complex{Real}(true, zero(T))
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Phi entries must be numeric, not Bool" CoadjointTuckerMaxwellState2D(
        basis, Phi_cr, Xi, C, Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Xi entries must be numeric, not Bool" CoadjointTuckerMaxwellState2D(
        basis, Phi, fill(Complex(true, false), 4, 2), C, Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: C entries must be numeric, not Bool" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, fill(Complex(true, false), 3, 2, 2), Λ, Z, Z, Z, Z)
    Λ_rb = Real[true, T(0.4)]
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Λ entries must be real numbers, not Bool" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ_rb, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Ax entries must be real numbers, not Bool" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, falses(6, 4), Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Ay entries must be real numbers, not Bool" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, falses(6, 4), Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Ex_perp entries must be real numbers, not Bool" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, Z, falses(6, 4), Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Ey_perp entries must be real numbers, not Bool" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, Λ, Z, Z, Z, falses(6, 4))

    # Non-finite and negative entries
    Phi_bad = copy(Phi)
    Phi_bad[1, 1] = Complex{T}(T(NaN), zero(T))
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Phi contains non-finite" CoadjointTuckerMaxwellState2D(
        basis, Phi_bad, Xi, C, Λ, Z, Z, Z, Z)
    Xi_bad = copy(Xi)
    Xi_bad[1, 1] = Complex{T}(T(Inf), zero(T))
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Xi contains non-finite" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi_bad, C, Λ, Z, Z, Z, Z)
    C_bad = copy(C)
    C_bad[1, 1, 1] = Complex{T}(zero(T), T(NaN))
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: C contains non-finite" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C_bad, Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Λ contains non-finite" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, T[T(Inf), T(0.4)], Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: Λ entries must be non-negative" CoadjointTuckerMaxwellState2D(
        basis, Phi, Xi, C, T[-T(0.1), T(0.4)], Z, Z, Z, Z)
    for (idx, lbl) in ((1, "Ax"), (2, "Ay"), (3, "Ex_perp"), (4, "Ey_perp"))
        arrs = [copy(Z), copy(Z), copy(Z), copy(Z)]
        arrs[idx][1, 1] = T(NaN)
        @test_throws Regex("^ArgumentError: CoadjointTuckerMaxwellState2D: $(lbl) contains non-finite") CoadjointTuckerMaxwellState2D(
            basis, Phi, Xi, C, Λ, arrs[1], arrs[2], arrs[3], arrs[4])
    end

    # HOSVD constructor guards
    st_ex = _tvm_make_exact_state(basis; rmax = 6)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: mx =" CoadjointTuckerMaxwellState2D(
        st_ex, 0, 2)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: mx =" CoadjointTuckerMaxwellState2D(
        st_ex, 7, 2)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: mx =" CoadjointTuckerMaxwellState2D(
        st_ex, true, 2)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: my =" CoadjointTuckerMaxwellState2D(
        st_ex, 2, 0)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: my =" CoadjointTuckerMaxwellState2D(
        st_ex, 2, 5)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: my =" CoadjointTuckerMaxwellState2D(
        st_ex, 2, true)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: rank R = .* exceeds mx \* my" CoadjointTuckerMaxwellState2D(
        st_ex, 2, 2)
    st_bad = CoadjointMaxwellState2D(basis, st_ex.U, st_ex.Λ,
        st_ex.Ax, st_ex.Ay, st_ex.Ex_perp, st_ex.Ey_perp; q = st_ex.q)
    st_bad.U[1, 1, 1] = Complex{T}(T(NaN), zero(T))
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: st\.U contains non-finite" CoadjointTuckerMaxwellState2D(
        st_bad, 3, 2)
    st_bad2 = CoadjointMaxwellState2D(basis, st_ex.U, st_ex.Λ,
        st_ex.Ax, st_ex.Ay, st_ex.Ex_perp, st_ex.Ey_perp; q = st_ex.q)
    st_bad2.Ax[1, 1] = T(Inf)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: st\.Ax contains non-finite" CoadjointTuckerMaxwellState2D(
        st_bad2, 3, 2)
    st_bad3 = CoadjointMaxwellState2D(basis, st_ex.U, st_ex.Λ,
        st_ex.Ax, st_ex.Ay, st_ex.Ex_perp, st_ex.Ey_perp; q = st_ex.q)
    st_bad3.Λ[1] = -one(T)
    @test_throws r"^ArgumentError: CoadjointTuckerMaxwellState2D: st\.Λ entries must be non-negative" CoadjointTuckerMaxwellState2D(
        st_bad3, 3, 2)

    # Rebound field shape guards on reconstruct_orbitals, fields, invariants, step!
    tk_rb = CoadjointTuckerMaxwellState2D(basis, Phi, Xi, C, Λ, Z, Z, Z, Z)
    tk_rb.Ax = zeros(T, 4, 4)
    @test_throws r"^DimensionMismatch: reconstruct_orbitals: st\.Ax has size" reconstruct_orbitals(tk_rb)
    @test_throws r"^DimensionMismatch: coadjoint_maxwell_fields: st\.Ax has size" coadjoint_maxwell_fields(tk_rb)
    @test_throws r"^DimensionMismatch: coadjoint_maxwell_invariants: st\.Ax has size" coadjoint_maxwell_invariants(tk_rb)
    @test_throws r"^DimensionMismatch: coadjoint_maxwell_step!: st\.Ax has size" coadjoint_maxwell_step!(
        tk_rb, CoadjointTuckerSplitting(), T(0.1))
end

@testset "Rank convergence to CoadjointMaxwellState2D, momentum coupling, order, and reversibility, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3.4π)
    Nx, Ny = 12, 12
    hbar = T(0.85)
    q = T(-1.3)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    st_exact0 = _tvm_make_exact_state(basis; q, rmax = 12, rtol = T(1e-8))
    dt = T(0.05)
    nsteps = T === Float64 ? 8 : 6

    # Reference CoadjointMaxwellState2D trajectory
    st_ex = CoadjointMaxwellState2D(basis, st_exact0.U, st_exact0.Λ,
        st_exact0.Ax, st_exact0.Ay, st_exact0.Ex_perp, st_exact0.Ey_perp; q)
    ws_ex = CoadjointMaxwellWorkspace(st_ex)
    m_ex = CoadjointMaxwellSplitting(2; diamagnetic = true)
    EB_ex = Vector{T}(undef, nsteps + 1)
    EE_ex = Vector{T}(undef, nsteps + 1)
    for s in 0:nsteps
        ie = coadjoint_maxwell_invariants(st_ex)
        EB_ex[s + 1] = ie.energy_B
        EE_ex[s + 1] = ie.energy_E_long + ie.energy_E_perp
        s < nsteps && coadjoint_maxwell_step!(st_ex, m_ex, ws_ex, dt)
    end
    @test maximum(abs, diff(EB_ex)) > T(1e-4)

    # Monotonic convergence in m ∈ (4, 6, 8, 12) for both :df and :ksl
    m_vals = (4, 6, 8, 12)
    eb_err_df = Vector{T}(undef, length(m_vals))
    ee_err_df = Vector{T}(undef, length(m_vals))
    eb_err_ksl = Vector{T}(undef, length(m_vals))
    ee_err_ksl = Vector{T}(undef, length(m_vals))
    m_df = CoadjointTuckerSplitting(; variant = :df, order = 2, n_iter = 4)
    m_ksl = CoadjointTuckerSplitting(; variant = :ksl, order = 2)

    for (idx, mv) in enumerate(m_vals)
        tk0 = CoadjointTuckerMaxwellState2D(st_exact0, mv, mv)
        sdf = _tvm_copy(tk0)
        sksl = _tvm_copy(tk0)
        EB_d = Vector{T}(undef, nsteps + 1)
        EE_d = Vector{T}(undef, nsteps + 1)
        EB_k = Vector{T}(undef, nsteps + 1)
        EE_k = Vector{T}(undef, nsteps + 1)
        for s in 0:nsteps
            id = coadjoint_maxwell_invariants(sdf)
            ik = coadjoint_maxwell_invariants(sksl)
            EB_d[s + 1] = id.energy_B
            EE_d[s + 1] = id.energy_E_long + id.energy_E_perp
            EB_k[s + 1] = ik.energy_B
            EE_k[s + 1] = ik.energy_E_long + ik.energy_E_perp
            if s < nsteps
                coadjoint_maxwell_step!(sdf, m_df, dt)
                coadjoint_maxwell_step!(sksl, m_ksl, dt)
            end
        end
        eb_err_df[idx] = norm(EB_d - EB_ex) / norm(EB_ex)
        ee_err_df[idx] = norm(EE_d - EE_ex) / norm(EE_ex)
        eb_err_ksl[idx] = norm(EB_k - EB_ex) / norm(EB_ex)
        ee_err_ksl[idx] = norm(EE_k - EE_ex) / norm(EE_ex)
    end

    for k in 1:(length(m_vals) - 1)
        @test eb_err_df[k + 1] < eb_err_df[k]
        @test ee_err_df[k + 1] < ee_err_df[k]
        @test eb_err_ksl[k + 1] < eb_err_ksl[k]
        @test ee_err_ksl[k + 1] < ee_err_ksl[k]
    end
    # At full rank m = 12, both :df and :ksl closely match CoadjointMaxwellState2D
    @test eb_err_df[end] < T(1e-2)
    @test ee_err_df[end] < T(1e-2)
    @test eb_err_ksl[end] < T(1e-2)
    @test ee_err_ksl[end] < T(1e-2)

    # Time reversibility, τ == 0 no-op, order = 2 vs 4, diamagnetic = true vs false, self_consistent
    b_s = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(3π)), 8, 6; hbar = T(0.8))
    st_s0 = _tvm_make_exact_state(b_s; q = T(-1.2), rmax = 6, rtol = T(1e-8))
    tk_s0 = CoadjointTuckerMaxwellState2D(st_s0, 4, 4)

    # τ == 0 is a no-op; verify @inferred on coadjoint_maxwell_step! for :df and :ksl
    tk_z0 = _tvm_copy(tk_s0)
    snap_z0 = _tvm_snapshot(tk_z0)
    ret = @inferred coadjoint_maxwell_step!(tk_z0, m_df, zero(T))
    @test ret === tk_z0
    @test _tvm_matches_snapshot(tk_z0, snap_z0)
    for var in (:df, :ksl)
        tk_inf = _tvm_copy(tk_s0)
        m_inf = CoadjointTuckerSplitting(; variant = var, order = 2)
        ret_inf = @inferred coadjoint_maxwell_step!(tk_inf, m_inf, T(0.05))
        @test ret_inf === tk_inf
    end

    # Reversibility for :df (exact midpoint symmetry to machine/fixed-point precision)
    tol_rev = T === Float64 ? 1e-12 : 5.0f-4
    for ord in (2, 4), dia in (true, false)

        meth = CoadjointTuckerSplitting(;
            variant = :df, order = ord, n_iter = T === Float64 ? 14 : 8)
        tk_r = _tvm_copy(tk_s0)
        U0 = reconstruct_orbitals(tk_r)
        Ax0, Ay0 = copy(tk_r.Ax), copy(tk_r.Ay)
        Ex0, Ey0 = copy(tk_r.Ex_perp), copy(tk_r.Ey_perp)
        coadjoint_maxwell_step!(tk_r, meth, T(0.05); diamagnetic = dia)
        @test norm(reconstruct_orbitals(tk_r) - U0) > T(1e-4)
        @test norm(tk_r.Ax - Ax0) > T(1e-5)
        coadjoint_maxwell_step!(tk_r, meth, -T(0.05); diamagnetic = dia)
        U1 = reconstruct_orbitals(tk_r)
        U0m = reshape(U0, 48, size(U0, 3))
        U1m = reshape(U1, 48, size(U1, 3))
        rho0 = U0m * (tk_r.Λ .* adjoint(U0m))
        rho1 = U1m * (tk_r.Λ .* adjoint(U1m))
        @test norm(rho1 - rho0) / norm(rho0) < tol_rev
        @test norm(tk_r.Ax - Ax0) / norm(Ax0) < tol_rev
        @test norm(tk_r.Ay - Ay0) / norm(Ay0) < tol_rev
        @test norm(tk_r.Ex_perp - Ex0) / norm(Ex0) < tol_rev
        @test norm(tk_r.Ey_perp - Ey0) / norm(Ey0) < tol_rev
    end

    # Fixed-SOP symmetric KSL sweep reversibility and full nonlinear KSL ρ/field reversibility
    ϕ_k0, _, _ = VlasovMethods._tucker_maxwell_eval_phi_J(
        tk_s0, tk_s0.Phi, tk_s0.Xi, tk_s0.C)
    sop_k0 = VlasovMethods._tucker_vm_build_sop(
        b_s, tk_s0.q, ϕ_k0, tk_s0.Ax, tk_s0.Ay, convert(T, 1e-13))
    P_k = copy(tk_s0.Phi)
    X_k = copy(tk_s0.Xi)
    W_k = copy(tk_s0.C)
    U_k0 = reconstruct_orbitals(tk_s0)
    VlasovMethods._tucker_vm_ksl_sweep!(b_s, P_k, X_k, W_k, T(0.05), sop_k0, false)
    VlasovMethods._tucker_vm_ksl_sweep!(b_s, P_k, X_k, W_k, T(0.05), sop_k0, true)
    VlasovMethods._tucker_vm_ksl_sweep!(b_s, P_k, X_k, W_k, -T(0.05), sop_k0, false)
    VlasovMethods._tucker_vm_ksl_sweep!(b_s, P_k, X_k, W_k, -T(0.05), sop_k0, true)
    U_k1 = reconstruct_orbitals(CoadjointTuckerMaxwellState2D(
        b_s, P_k, X_k, W_k, tk_s0.Λ, tk_s0.Ax, tk_s0.Ay, tk_s0.Ex_perp, tk_s0.Ey_perp;
        q = tk_s0.q))
    @test norm(U_k1 - U_k0) / norm(U_k0) < (T === Float64 ? 1e-12 : 5.0f-4)
    tol_rev_ksl = T === Float64 ? 1e-8 : 5.0f-4
    for (ord, dia, adapt) in (
        (2, true, true), (4, true, true), (4, false, true), (2, true, false), (
        4, true, false)
    )
        meth = CoadjointTuckerSplitting(; variant = :ksl, order = ord, adapt_spf = adapt)
        tk_r = _tvm_copy(tk_s0)
        U0 = reconstruct_orbitals(tk_r)
        Ax0, Ay0 = copy(tk_r.Ax), copy(tk_r.Ay)
        Ex0, Ey0 = copy(tk_r.Ex_perp), copy(tk_r.Ey_perp)
        coadjoint_maxwell_step!(tk_r, meth, T(0.05); diamagnetic = dia)
        @test norm(tk_r.Ax - Ax0) > T(1e-5)
        coadjoint_maxwell_step!(tk_r, meth, -T(0.05); diamagnetic = dia)
        U1 = reconstruct_orbitals(tk_r)
        U0m = reshape(U0, 48, size(U0, 3))
        U1m = reshape(U1, 48, size(U1, 3))
        rho0 = U0m * (tk_r.Λ .* adjoint(U0m))
        rho1 = U1m * (tk_r.Λ .* adjoint(U1m))
        @test norm(rho1 - rho0) / norm(rho0) < tol_rev_ksl
        @test norm(tk_r.Ax - Ax0) / norm(Ax0) < tol_rev_ksl
        @test norm(tk_r.Ay - Ay0) / norm(Ay0) < tol_rev_ksl
        @test norm(tk_r.Ex_perp - Ex0) / norm(Ex0) < tol_rev_ksl
        @test norm(tk_r.Ey_perp - Ey0) / norm(Ey0) < tol_rev_ksl
    end

    # Temporal convergence order (Float64): order = 2 (~2) and order = 4 (~4) for :df and :ksl
    if T === Float64
        function _rho_mat_tvm(tk)
            U = reconstruct_orbitals(tk)
            Um = reshape(U, size(U, 1) * size(U, 2), size(U, 3))
            return Um * (tk.Λ .* adjoint(Um))
        end
        function _run_tk_vm(tk_init, meth::CoadjointTuckerSplitting, nst::Int)
            tk_o = _tvm_copy(tk_init)
            h_o = 0.2 / nst
            for _ in 1:nst
                coadjoint_maxwell_step!(tk_o, meth, h_o)
            end
            return tk_o
        end
        m_df2 = CoadjointTuckerSplitting(; variant = :df, order = 2, n_iter = 10)
        m_df4 = CoadjointTuckerSplitting(; variant = :df, order = 4, n_iter = 10)
        tk_ref = _run_tk_vm(tk_s0, m_df4, 24)
        tk_2a = _run_tk_vm(tk_s0, m_df2, 2)
        tk_2b = _run_tk_vm(tk_s0, m_df2, 4)
        e2a = norm(tk_2a.Ax - tk_ref.Ax) + norm(tk_2a.Ex_perp - tk_ref.Ex_perp)
        e2b = norm(tk_2b.Ax - tk_ref.Ax) + norm(tk_2b.Ex_perp - tk_ref.Ex_perp)
        @test 1.85 <= log2(e2a / e2b) <= 2.2

        tk_4a = _run_tk_vm(tk_s0, m_df4, 2)
        tk_4b = _run_tk_vm(tk_s0, m_df4, 4)
        e4a = norm(tk_4a.Ax - tk_ref.Ax) + norm(tk_4a.Ex_perp - tk_ref.Ex_perp)
        e4b = norm(tk_4b.Ax - tk_ref.Ax) + norm(tk_4b.Ex_perp - tk_ref.Ex_perp)
        @test 3.7 <= log2(e4a / e4b) <= 4.3

        # :ksl order = 2 and order = 4 for both adapt_spf = true and adapt_spf = false
        for adapt in (true, false)
            mk2 = CoadjointTuckerSplitting(; variant = :ksl, order = 2, adapt_spf = adapt)
            mk4 = CoadjointTuckerSplitting(; variant = :ksl, order = 4, adapt_spf = adapt)
            tk_kref = _run_tk_vm(tk_s0, mk4, 16)
            rho_kref = _rho_mat_tvm(tk_kref)
            tk_k2a = _run_tk_vm(tk_s0, mk2, 4)
            tk_k2b = _run_tk_vm(tk_s0, mk2, 8)
            ek2a_f = norm(tk_k2a.Ax - tk_kref.Ax) + norm(tk_k2a.Ex_perp - tk_kref.Ex_perp)
            ek2b_f = norm(tk_k2b.Ax - tk_kref.Ax) + norm(tk_k2b.Ex_perp - tk_kref.Ex_perp)
            ek2a_r = norm(_rho_mat_tvm(tk_k2a) - rho_kref)
            ek2b_r = norm(_rho_mat_tvm(tk_k2b) - rho_kref)
            @test 1.85 <= log2(ek2a_f / ek2b_f) <= 2.2
            @test 1.85 <= log2(ek2a_r / ek2b_r) <= 2.2

            tk_k4a = _run_tk_vm(tk_s0, mk4, 2)
            tk_k4b = _run_tk_vm(tk_s0, mk4, 4)
            ek4a_f = norm(tk_k4a.Ax - tk_kref.Ax) + norm(tk_k4a.Ex_perp - tk_kref.Ex_perp)
            ek4b_f = norm(tk_k4b.Ax - tk_kref.Ax) + norm(tk_k4b.Ex_perp - tk_kref.Ex_perp)
            ek4a_r = norm(_rho_mat_tvm(tk_k4a) - rho_kref)
            ek4b_r = norm(_rho_mat_tvm(tk_k4b) - rho_kref)
            @test 3.7 <= log2(ek4a_f / ek4b_f) <= 4.3
            @test 3.7 <= log2(ek4a_r / ek4b_r) <= 4.3
        end
    end

    # self_consistent = false vs true produces distinct midpoint trajectories and remains finite
    # (including n_iter = 1 for :df, where final midpoint current refresh distinguishes self_consistent)
    for variant in (:df, :ksl)
        tk_sc = _tvm_copy(tk_s0)
        tk_fr = _tvm_copy(tk_s0)
        for _ in 1:5
            coadjoint_maxwell_step!(
                tk_sc, CoadjointTuckerSplitting(; variant, self_consistent = true), T(0.1))
            coadjoint_maxwell_step!(
                tk_fr, CoadjointTuckerSplitting(; variant, self_consistent = false), T(0.1))
        end
        @test all(isfinite, tk_fr.Phi) && all(isfinite, tk_fr.Ex_perp)
        @test norm(tk_sc.Ex_perp - tk_fr.Ex_perp) > zero(T)
    end
    tk_sc1 = _tvm_copy(tk_s0)
    tk_fr1 = _tvm_copy(tk_s0)
    coadjoint_maxwell_step!(
        tk_sc1, CoadjointTuckerSplitting(; variant = :df, n_iter = 1, self_consistent = true),
        T(0.1))
    coadjoint_maxwell_step!(
        tk_fr1, CoadjointTuckerSplitting(; variant = :df, n_iter = 1, self_consistent = false),
        T(0.1))
    @test norm(tk_sc1.Ex_perp - tk_fr1.Ex_perp) > zero(T)
    # _tucker_vm_df_generators short-circuits SPF tangents to zero when adapt_spf = false
    _, _, Zp_no, Zx_no = VlasovMethods._tucker_vm_df_generators(
        b_s, tk_s0.Phi, tk_s0.Xi, tk_s0.C, tk_s0.Λ, sop_k0, convert(T, 1e-10), false)
    @test iszero(Zp_no) && iszero(Zx_no)

    # diamagnetic = true vs false on uniform plasma oscillation (ωp * dt > 1)
    b_unif = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(4π)), 4, 4; hbar = one(T))
    Phi_u = fill(Complex{T}(inv(sqrt(T(4)))), 4, 1)
    Xi_u = fill(Complex{T}(inv(sqrt(T(4)))), 4, 1)
    C_u = ones(Complex{T}, 1, 1, 1)
    Λ_u = T[T(4) * (T(4π)) ^ 2]  # n = 4, q = -1 -> ωp = 2
    Ax_u = fill(T(0.1), 4, 4)
    Z4 = zeros(T, 4, 4)
    tk_dia = CoadjointTuckerMaxwellState2D(b_unif, Phi_u, Xi_u, C_u, Λ_u, Ax_u, Z4, Z4, Z4)
    tk_nodia = _tvm_copy(tk_dia)
    dt_u = T(0.8)  # ωp * dt = 1.6
    for _ in 1:8
        coadjoint_maxwell_step!(
            tk_dia, CoadjointTuckerSplitting(; variant = :df), dt_u; diamagnetic = true)
        coadjoint_maxwell_step!(
            tk_nodia, CoadjointTuckerSplitting(; variant = :df), dt_u; diamagnetic = false)
    end
    # Exact analytical uniform oscillation: Ax(t) = 0.1 * cos(2 * t)
    ax_exact = T(0.1) * cos(T(2) * T(8) * dt_u)
    @test isapprox(tk_dia.Ax[1, 1], ax_exact; rtol = T === Float64 ? 1e-11 : 1.0f-4,
        atol = T === Float64 ? 1e-12 : 1.0f-4)
    @test abs(tk_nodia.Ax[1, 1] - ax_exact) > T(1e-2)

    # Uniform drifting beam with ϕ = 0, A = 0 (empty SOP H_int): E_perp STILL updates via Jx, Jy!
    Phi_dr = reshape(
        Complex{T}[cis(b_unif.kx[2] * x) / sqrt(T(4)) for x in b_unif.x], 4, 1)
    Xi_dr = reshape(
        Complex{T}[cis(b_unif.ky[2] * y) / sqrt(T(4)) for y in b_unif.y], 4, 1)
    for variant in (:df, :ksl), adapt in (true, false)

        tk_dr = CoadjointTuckerMaxwellState2D(
            b_unif, Phi_dr, Xi_dr, C_u, T[one(T)], Z4, Z4, Z4, Z4; q = T(-1.5))
        f_dr0 = coadjoint_maxwell_fields(tk_dr)
        @test maximum(abs, f_dr0.ϕ) < (T === Float64 ? 1e-14 : 1.0f-6)
        @test maximum(abs, f_dr0.Jx) > T(1e-3) && maximum(abs, f_dr0.Jy) > T(1e-3)
        coadjoint_maxwell_step!(tk_dr,
            CoadjointTuckerSplitting(; variant, adapt_spf = adapt), T(0.2);
            diamagnetic = false)
        @test isapprox(tk_dr.Ex_perp, -T(0.2) .* f_dr0.Jx;
            rtol = T === Float64 ? 1e-12 : 1.0f-4)
        @test isapprox(tk_dr.Ey_perp, -T(0.2) .* f_dr0.Jy;
            rtol = T === Float64 ? 1e-12 : 1.0f-4)
    end
end

@testset "2D electromagnetic filamentation: :df conservation, adapt_spf vs static, and Leray projection, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(4π)
    Nx, Ny = 12, 12
    hbar = T(0.9)
    q = T(-1.0)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)
    f0_fil = _tvm_filamentation_f0(T, Lx, Ly)
    st_fil0 = _tvm_make_exact_state(basis; q, rmax = 16, rtol = T(1e-8), f0 = f0_fil)
    tk_fil0 = CoadjointTuckerMaxwellState2D(st_fil0, 6, 6)

    s_ex = CoadjointMaxwellState2D(basis, st_fil0.U, st_fil0.Λ,
        st_fil0.Ax, st_fil0.Ay, st_fil0.Ex_perp, st_fil0.Ey_perp; q)
    ws_ex = CoadjointMaxwellWorkspace(s_ex)
    s_df = _tvm_copy(tk_fil0)
    s_stat = _tvm_copy(tk_fil0)
    s_ksl = _tvm_copy(tk_fil0)

    i_df0 = coadjoint_maxwell_invariants(s_df)

    dt = T(0.08)
    nsteps = 15
    EB_ex = Vector{T}(undef, nsteps + 1)
    EE_ex = Vector{T}(undef, nsteps + 1)
    EB_df = Vector{T}(undef, nsteps + 1)
    EE_df = Vector{T}(undef, nsteps + 1)
    EB_st = Vector{T}(undef, nsteps + 1)
    EE_st = Vector{T}(undef, nsteps + 1)
    EB_k = Vector{T}(undef, nsteps + 1)
    EE_k = Vector{T}(undef, nsteps + 1)

    max_dM_df = zero(T)
    max_dC2_df = zero(T)
    max_dC3_df = zero(T)
    max_orth_df = zero(T)
    max_gauss_df = zero(T)
    max_divA_df = zero(T)
    max_divEp_df = zero(T)
    max_gauss_k = zero(T)
    max_divA_k = zero(T)
    max_divEp_k = zero(T)

    m_ex = CoadjointMaxwellSplitting(2; diamagnetic = true)
    m_df = CoadjointTuckerSplitting(; variant = :df, order = 2, n_iter = 4, adapt_spf = true)
    m_st = CoadjointTuckerSplitting(; variant = :df, order = 2, n_iter = 4, adapt_spf = false)
    m_ksl = CoadjointTuckerSplitting(; variant = :ksl, order = 2, adapt_spf = true)

    for s in 0:nsteps
        ie = coadjoint_maxwell_invariants(s_ex)
        id = coadjoint_maxwell_invariants(s_df)
        is_ = coadjoint_maxwell_invariants(s_stat)
        ik = coadjoint_maxwell_invariants(s_ksl)

        EB_ex[s + 1] = ie.energy_B
        EE_ex[s + 1] = ie.energy_E_long + ie.energy_E_perp
        EB_df[s + 1] = id.energy_B
        EE_df[s + 1] = id.energy_E_long + id.energy_E_perp
        EB_st[s + 1] = is_.energy_B
        EE_st[s + 1] = is_.energy_E_long + is_.energy_E_perp
        EB_k[s + 1] = ik.energy_B
        EE_k[s + 1] = ik.energy_E_long + ik.energy_E_perp

        max_dM_df = max(max_dM_df, abs(id.mass - i_df0.mass) / i_df0.mass)
        max_dC2_df = max(max_dC2_df, abs(id.purity_casimir - i_df0.purity_casimir) /
                                     i_df0.purity_casimir)
        max_dC3_df = max(max_dC3_df, abs(id.cubic_casimir - i_df0.cubic_casimir) /
                                     i_df0.cubic_casimir)
        max_orth_df = max(max_orth_df, id.orth_Phi, id.orth_Xi, id.orth_C,
            id.max_orthonormality_error)
        max_gauss_df = max(max_gauss_df, id.gauss_error)
        max_divA_df = max(max_divA_df, id.div_A_error)
        max_divEp_df = max(max_divEp_df, id.div_E_perp_error)

        max_gauss_k = max(max_gauss_k, ik.gauss_error)
        max_divA_k = max(max_divA_k, ik.div_A_error)
        max_divEp_k = max(max_divEp_k, ik.div_E_perp_error)

        if s < nsteps
            coadjoint_maxwell_step!(s_ex, m_ex, ws_ex, dt)
            coadjoint_maxwell_step!(s_df, m_df, dt)
            coadjoint_maxwell_step!(s_stat, m_st, dt)
            coadjoint_maxwell_step!(s_ksl, m_ksl, dt)
        end
    end

    tol_cons = T === Float64 ? 1e-12 : 5.0f-4
    tol_div = T === Float64 ? 1e-13 : 5.0f-4
    @test max_dM_df < tol_cons
    @test max_dC2_df < tol_cons
    @test max_dC3_df < tol_cons
    @test max_orth_df < tol_cons
    @test max_gauss_df < tol_div
    @test max_divA_df < tol_div
    @test max_divEp_df < tol_div
    @test max_gauss_k < tol_div
    @test max_divA_k < tol_div
    @test max_divEp_k < tol_div

    # Adaptive :df strictly outperforms static-SPF (adapt_spf = false)
    rel_EB_df = norm(EB_df - EB_ex) / norm(EB_ex)
    rel_EE_df = norm(EE_df - EE_ex) / norm(EE_ex)
    rel_EB_st = norm(EB_st - EB_ex) / norm(EB_ex)
    rel_EE_st = norm(EE_st - EE_ex) / norm(EE_ex)
    rel_EB_k = norm(EB_k - EB_ex) / norm(EB_ex)
    rel_EE_k = norm(EE_k - EE_ex) / norm(EE_ex)
    @test rel_EB_df < rel_EB_st
    @test rel_EE_df < rel_EE_st
    @test rel_EB_k < rel_EB_st
    @test rel_EE_k < rel_EE_st
end

@testset "Singular-G electromagnetic KSL, r_m < m_self, passive weights, and GL4 scaling, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3.2π)
    Nx, Ny = 8, 8
    hbar = T(0.85)
    q = T(-1.2)
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar)

    # Build a rank-deficient separable electromagnetic state: rx = ry = 3 padded to mx = my = 6
    # directly from 1D orthonormal modes so G^(1) and G^(2) have 3 exact zero eigenvalues.
    kx0 = T(2) * T(π) / Lx
    ky0 = T(2) * T(π) / Ly
    Phi3 = Matrix{Complex{T}}(qr(Complex{T}[(one(T) + T(0.28) * cos(kx0 * basis.x[i])) *
                                            cis(basis.kx[m] * basis.x[i])
                                            for i in 1:Nx, m in 1:3]).Q)
    Xi3 = Matrix{Complex{T}}(qr(Complex{T}[(one(T) + T(0.24) * sin(ky0 * basis.y[j])) *
                                           cis(basis.ky[m] * basis.y[j])
                                           for j in 1:Ny, m in 1:3]).Q)
    Phi_pad = _tvm_pad_orthonormal(Phi3, 6)
    Xi_pad = _tvm_pad_orthonormal(Xi3, 6)
    R_sep = 9
    C_pad = zeros(Complex{T}, 6, 6, R_sep)
    Λ_sep = Vector{T}(undef, R_sep)
    lx_w = T[T(0.55), T(0.30), T(0.15)]
    ly_w = T[T(0.50), T(0.32), T(0.18)]
    idx_sep = 0
    for q_i in 1:3, p_i in 1:3

        idx_sep += 1
        C_pad[p_i, q_i, idx_sep] = one(Complex{T})
        Λ_sep[idx_sep] = lx_w[p_i] * ly_w[q_i] * Lx * Ly
    end

    Ax_rd = Matrix{T}([-T(0.06) * ky0 * sin(kx0 * x + ky0 * y) + T(0.03) * cos(ky0 * y)
                       for x in basis.x, y in basis.y])
    Ay_rd = Matrix{T}([T(0.06) * kx0 * sin(kx0 * x + ky0 * y) -
                       T(0.04) * kx0 * cos(kx0 * x)
                       for x in basis.x, y in basis.y])
    Ex_rd = Matrix{T}([T(0.03) * sin(ky0 * y) for x in basis.x, y in basis.y])
    Ey_rd = Matrix{T}([-T(0.03) * cos(kx0 * x) for x in basis.x, y in basis.y])

    tk_rd0 = CoadjointTuckerMaxwellState2D(
        basis, Phi_pad, Xi_pad, C_pad, Λ_sep, Ax_rd, Ay_rd, Ex_rd, Ey_rd; q)
    # Confirm G^(1) and G^(2) are strictly singular at t = 0
    G1_0 = sum(tk_rd0.Λ[a] .* (tk_rd0.C[:, :, a] * adjoint(tk_rd0.C[:, :, a]))
    for a in 1:R_sep)
    @test minimum(abs, eigvals(Hermitian(G1_0))) < T(1e-12)

    s_ksl = _tvm_copy(tk_rd0)
    s_df = _tvm_copy(tk_rd0)
    s_ex = CoadjointMaxwellState2D(basis, reconstruct_orbitals(tk_rd0), tk_rd0.Λ,
        tk_rd0.Ax, tk_rd0.Ay, tk_rd0.Ex_perp, tk_rd0.Ey_perp; q)
    ws_ex = CoadjointMaxwellWorkspace(s_ex)

    m_ksl = CoadjointTuckerSplitting(; variant = :ksl, order = 2)
    m_df = CoadjointTuckerSplitting(; variant = :df, order = 2, reg_eps = T(1e-8))
    m_ex = CoadjointMaxwellSplitting(2; diamagnetic = true)
    dt = T(0.08)
    for _ in 1:(T === Float64 ? 8 : 6)
        coadjoint_maxwell_step!(s_ksl, m_ksl, dt)
        coadjoint_maxwell_step!(s_df, m_df, dt)
        coadjoint_maxwell_step!(s_ex, m_ex, ws_ex, dt)
    end
    tol_cons = T === Float64 ? 1e-12 : 5.0f-4
    ik = coadjoint_maxwell_invariants(s_ksl)
    id = coadjoint_maxwell_invariants(s_df)
    ie = coadjoint_maxwell_invariants(s_ex)
    @test all(isfinite, s_ksl.Phi) && all(isfinite, s_ksl.Xi) && all(isfinite, s_ksl.C)
    @test all(isfinite, s_ksl.Ax) && all(isfinite, s_ksl.Ay) &&
          all(isfinite, s_ksl.Ex_perp) && all(isfinite, s_ksl.Ey_perp)
    @test isfinite(ik.energy) && isfinite(id.energy)
    @test ik.orth_Phi < tol_cons && ik.orth_Xi < tol_cons
    @test ik.gauss_error < tol_cons && ik.div_A_error < tol_cons &&
          ik.div_E_perp_error < tol_cons
    @test id.orth_Phi < tol_cons && id.orth_Xi < tol_cons && id.orth_C < tol_cons
    @test isapprox(ik.energy_B, ie.energy_B; rtol = T(5e-2))

    # r_m < m_self case in :ksl (R = 1, mx = 6, my = 4 -> my * R = 4 < mx = 6) + accuracy vs exact
    Phi_rm = Matrix{Complex{T}}(I, Nx, 6)
    Xi_rm = Matrix{Complex{T}}(I, Ny, 4)
    C_rm = zeros(Complex{T}, 6, 4, 1)
    C_rm[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    C_rm[2, 2, 1] = Complex{T}(T(0.8), zero(T))
    tk_rm = CoadjointTuckerMaxwellState2D(
        basis, Phi_rm, Xi_rm, C_rm, T[one(T)], Ax_rd, Ay_rd, Ex_rd, Ey_rd; q)
    ex_rm = CoadjointMaxwellState2D(basis, reconstruct_orbitals(tk_rm), tk_rm.Λ,
        Ax_rd, Ay_rd, Ex_rd, Ey_rd; q)
    ws_rm = CoadjointMaxwellWorkspace(ex_rm)
    for _ in 1:3
        coadjoint_maxwell_step!(tk_rm, m_ksl, T(0.05))
        coadjoint_maxwell_step!(ex_rm, m_ex, ws_rm, T(0.05))
    end
    irm = coadjoint_maxwell_invariants(tk_rm)
    iex_rm = coadjoint_maxwell_invariants(ex_rm)
    f_rm = coadjoint_maxwell_fields(tk_rm)
    f_ex_rm = coadjoint_maxwell_fields(ex_rm)
    @test all(isfinite, tk_rm.Phi) && all(isfinite, tk_rm.Xi) && all(isfinite, tk_rm.C)
    @test irm.orth_Phi < tol_cons && irm.orth_Xi < tol_cons && irm.orth_C < tol_cons
    @test norm(tk_rm.Ax - ex_rm.Ax) / norm(ex_rm.Ax) < T(1e-2)
    @test abs(irm.energy_B - iex_rm.energy_B) / iex_rm.energy_B < T(1e-3)
    @test norm(f_rm.n - f_ex_rm.n) / norm(f_ex_rm.n) < T(5e-3)

    # Mixed zero and tiny passive weights (sa <= sqrt(eps(T))) in :ksl and :df
    Phi_p = Matrix{Complex{T}}(I, Nx, 4)
    Xi_p = Matrix{Complex{T}}(I, Ny, 4)
    C_p = zeros(Complex{T}, 4, 4, 2)
    C_p[1, 1, 1] = Complex{T}(T(0.6), zero(T))
    C_p[2, 2, 1] = Complex{T}(T(0.8), zero(T))
    C_p[3, 3, 2] = one(Complex{T})
    for l_passive in (zero(T), T(1e-20)), variant in (:ksl, :df)

        tk_p = CoadjointTuckerMaxwellState2D(basis, Phi_p, Xi_p, C_p,
            T[one(T), l_passive], Ax_rd, Ay_rd, Ex_rd, Ey_rd; q)
        coadjoint_maxwell_step!(tk_p, CoadjointTuckerSplitting(; variant), dt)
        ip = coadjoint_maxwell_invariants(tk_p)
        @test all(isfinite, tk_p.Phi) && all(isfinite, tk_p.Xi) && all(isfinite, tk_p.C)
        @test ip.orth_Phi < tol_cons && ip.orth_Xi < tol_cons && ip.orth_C < tol_cons
        @test ip.max_orthonormality_error < tol_cons
        @test isapprox(ip.mass, one(T) + l_passive; rtol = tol_cons)
        # Passive orbital actually evolves rather than staying frozen
        @test norm(tk_p.C[:, :, 2] - C_p[:, :, 2]) > T(1e-4)
    end

    # All-zero Λ with nonzero A: orbitals still evolve under H_int (A^2 and {p, A})
    for variant in (:df, :ksl)
        tk_zlam = CoadjointTuckerMaxwellState2D(
            basis, Phi_p, Xi_p, C_p[:, :, 1:1], T[zero(T)], Ax_rd, Ay_rd, Ex_rd, Ey_rd; q)
        C_z0 = copy(tk_zlam.C)
        coadjoint_maxwell_step!(tk_zlam, CoadjointTuckerSplitting(; variant), dt)
        @test all(isfinite, tk_zlam.C)
        @test norm(tk_zlam.C - C_z0) > T(1e-4)
        @test coadjoint_maxwell_invariants(tk_zlam).orth_C < tol_cons
    end

    # Weak-field GL4 scale invariance in :ksl (no 1.0 floor in GL4 stopping test)
    b_gl = CoadjointFourierBasis2D((zero(T), T(4π)), (zero(T), T(4π)), 4, 4; hbar = one(T))
    Phi_gl = Matrix{Complex{T}}(qr(Complex{T}.(reshape(
        sin.(1:16) .+ 0.3im .* cos.(1:16), 4, 4))).Q)
    Xi_gl = Matrix{Complex{T}}(qr(Complex{T}.(reshape(
        cos.(1:16) .- 0.4im .* sin.(1:16), 4, 4))).Q)
    U_base_gl = Matrix{Complex{T}}(I, 16, 2)
    C_gl = reshape(
        Matrix{Complex{T}}(qr(U_base_gl .+
                              Complex{T}(T(0.05)) .*
                              reshape(exp.(im .* (1:32)), 16, 2)).Q),
        4,
        4,
        2)
    q_gl = T === Float64 ? -1e-4 : -1.0f-2
    τ_gl = T === Float64 ? 1.0e5 : 5.0f2
    Z4 = zeros(T, 4, 4)
    tk_gl = CoadjointTuckerMaxwellState2D(
        b_gl, Phi_gl, Xi_gl, C_gl, T[T(0.6), T(0.4)], Z4, Z4, Z4, Z4; q = q_gl)
    coadjoint_maxwell_step!(
        tk_gl, CoadjointTuckerSplitting(; variant = :ksl, order = 2), τ_gl;
        diamagnetic = false)
    igl = coadjoint_maxwell_invariants(tk_gl)
    @test isfinite(igl.energy) && igl.orth_C < (T === Float64 ? 1e-12 : 1.0f-4)
end

@testset "Step guards, scaled arithmetic paths, and 7-field rollback, $T" for T in (
    Float64, Float32)
    Lx, Ly = T(4π), T(3π)
    Nx, Ny = 6, 6
    basis = CoadjointFourierBasis2D((zero(T), Lx), (zero(T), Ly), Nx, Ny; hbar = one(T))
    st_ex = _tvm_make_exact_state(basis; q = T(-1.3), rmax = 6, rtol = T(1e-8))
    tk = CoadjointTuckerMaxwellState2D(st_ex, 4, 4)
    m_df = CoadjointTuckerSplitting(; variant = :df)
    tol_sc = T === Float64 ? 1e-12 : 1.0f-4

    # 1. Input validation guards leave all 7 mutable arrays untouched
    snap = _tvm_snapshot(tk)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: step τ must be a real number, got Bool" coadjoint_maxwell_step!(
        tk, m_df, true)
    @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_maxwell_step!(
        tk, m_df, T(Inf))
    @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_maxwell_step!(
        tk, m_df, T(NaN))
    if T === Float32
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: reg_eps must convert to a finite" coadjoint_maxwell_step!(
            tk, CoadjointTuckerSplitting(; reg_eps = 1e100), T(0.1))
        @test_throws r"^ArgumentError: coadjoint_maxwell_step!: svd_rtol must convert to a finite" coadjoint_maxwell_step!(
            tk, CoadjointTuckerSplitting(; svd_rtol = 1e100), T(0.1))
    end
    @test _tvm_matches_snapshot(tk, snap)

    for (fld, bad_val) in (
        (:Phi, Complex{T}(T(NaN), zero(T))),
        (:Xi, Complex{T}(T(Inf), zero(T))),
        (:C, Complex{T}(zero(T), T(NaN))),
        (:Λ, T(NaN)),
        (:Ax, T(Inf)),
        (:Ay, T(NaN)),
        (:Ex_perp, T(Inf)),
        (:Ey_perp, T(NaN))
    )
        tk_b = _tvm_copy(tk)
        getfield(tk_b, fld)[1] = bad_val
        @test_throws Regex("^ArgumentError: coadjoint_maxwell_step!: st\\.$(fld) contains non-finite") coadjoint_maxwell_step!(
            tk_b, m_df, T(0.1))
    end
    tk_neg = _tvm_copy(tk)
    tk_neg.Λ[1] = -one(T)
    @test_throws r"^ArgumentError: coadjoint_maxwell_step!: st\.Λ entries must be non-negative" coadjoint_maxwell_step!(
        tk_neg, m_df, T(0.1))

    # 2. Scaled Casimirs (tiny and huge Λ / hbar where plain Λ^2, Λ^3 underflow/overflow)
    Phi4 = Matrix{Complex{T}}(I, 4, 2)
    Xi4 = Matrix{Complex{T}}(I, 4, 2)
    C4 = zeros(Complex{T}, 2, 2, 1)
    C4[1, 1, 1] = sqrt(T(0.75))
    C4[2, 1, 1] = sqrt(T(0.25))
    Z4 = zeros(T, 4, 4)

    hbar_tiny = T === Float32 ? T(1.0f-16) : T(1.0e-120)
    Λ_tiny = T === Float32 ? T[T(1.0f-16)] : T[T(1.0e-120)]
    b_tiny = CoadjointFourierBasis2D(
        (zero(T), T(4π)), (zero(T), T(4π)), 4, 4; hbar = hbar_tiny)
    tk_tiny = CoadjointTuckerMaxwellState2D(b_tiny, Phi4, Xi4, C4, Λ_tiny, Z4, Z4, Z4, Z4)
    @test iszero(Λ_tiny[1]^3)
    i_tiny = coadjoint_maxwell_invariants(tk_tiny)
    @test isfinite(i_tiny.purity_casimir) && i_tiny.purity_casimir > zero(T)
    @test isfinite(i_tiny.cubic_casimir) && i_tiny.cubic_casimir > zero(T)
    @test isapprox(i_tiny.purity_casimir, inv(T(8) * T(π)^2); rtol = tol_sc)
    c3_tiny_ref = T(BigFloat(Λ_tiny[1])^3 /
                    (BigFloat(48) * BigFloat(π)^4 * BigFloat(hbar_tiny)^4))
    @test isapprox(i_tiny.cubic_casimir, c3_tiny_ref; rtol = tol_sc)

    # 3. Scaled ωp² when q^2 overflows while ωp² = q^2 * sum(Λ) / (Lx * Ly) is finite
    q_wp = T === Float32 ? T(-1.0f22) : T(-1.0e160)
    Λ_wp = T === Float32 ? T[T(1.0f-36)] : T[T(1.0e-290)]
    L_wp = T === Float32 ? T(1.0f4) : T(1.0e15)
    b_wp = CoadjointFourierBasis2D((zero(T), L_wp), (zero(T), L_wp), 4, 4; hbar = L_wp)
    @test isinf(q_wp * q_wp)
    tk_wp = CoadjointTuckerMaxwellState2D(
        b_wp, Phi4, Xi4, C4, Λ_wp, Z4, Z4, Z4, Z4; q = q_wp)
    ωp2_val = VlasovMethods._tucker_maxwell_plasma_freq2(tk_wp)
    ωp2_ref = T((BigFloat(q_wp)^2 * BigFloat(Λ_wp[1])) / (BigFloat(L_wp)^2))
    @test ωp2_val isa T && isfinite(ωp2_val) && ωp2_val > zero(T)
    @test isapprox(ωp2_val, ωp2_ref; rtol = tol_sc)

    # Vacuum (Λ == 0) with nonzero A and overflowing q^2 must not produce Inf * 0 = NaN in J or E_kin
    Ax_vac = fill(T(0.1), 4, 4)
    tk_vac = CoadjointTuckerMaxwellState2D(
        b_wp, Phi4, Xi4, C4, T[zero(T)], Ax_vac, Ax_vac, Z4, Z4; q = q_wp)
    f_vac = coadjoint_maxwell_fields(tk_vac)
    i_vac = coadjoint_maxwell_invariants(tk_vac)
    @test all(iszero, f_vac.Jx) && all(iszero, f_vac.Jy)
    @test i_vac.energy_kinetic === zero(T) && isfinite(i_vac.energy)

    # 4. Scaled Poisson (_scaled_mul_complex) and energy_E_long (_exact_half_mul3) underflow/subnormal guards
    L_sub_lo = T(4.0)
    Λ_sub_lo = T === Float32 ? T(1.0f30) : T(1.0e180)
    q_min = nextfloat(zero(T))
    b_sub_lo = CoadjointFourierBasis2D(
        (zero(T), L_sub_lo), (zero(T), L_sub_lo), 4, 4; hbar = L_sub_lo)
    tk_sub_lo = CoadjointTuckerMaxwellState2D(
        b_sub_lo, Phi4, Xi4, C4, T[Λ_sub_lo], Z4, Z4, Z4, Z4; q = q_min)
    @test iszero(T(0.5) * (q_min * (b_sub_lo.hx * b_sub_lo.hy)))
    f_sub_lo = coadjoint_maxwell_fields(tk_sub_lo)
    i_sub_lo = coadjoint_maxwell_invariants(tk_sub_lo)
    e_sub_ref = T(BigFloat(0.5) * BigFloat(q_min) *
                  BigFloat(b_sub_lo.hx * b_sub_lo.hy) *
                  BigFloat(dot(f_sub_lo.n, f_sub_lo.ϕ)))
    @test i_sub_lo.energy_E_long isa T && isfinite(i_sub_lo.energy_E_long) &&
          i_sub_lo.energy_E_long > zero(T)
    @test isapprox(i_sub_lo.energy_E_long, e_sub_ref; rtol = tol_sc)

    # _scaled_mul_complex underflow guard (abs(q * G_hat) < floatmin(T))
    L_u_qg = T === Float32 ? T(1.0f-12) : T(1.0e-100)
    Λ_u_qg = T === Float32 ? T(1.0f13) : T(1.0e80)
    q_u_qg = T === Float32 ? T(-1.0f-20) : T(-1.0e-120)
    b_u_qg = CoadjointFourierBasis2D(
        (zero(T), L_u_qg), (zero(T), L_u_qg), 4, 4; hbar = L_u_qg)
    @test abs(q_u_qg * b_u_qg.G_hat[2, 1]) < floatmin(T)
    tk_u_qg = CoadjointTuckerMaxwellState2D(
        b_u_qg, Phi4, Xi4, C4, T[Λ_u_qg], Z4, Z4, Z4, Z4; q = q_u_qg)
    f_u_qg = coadjoint_maxwell_fields(tk_u_qg)
    q_u_ref = T === Float32 ? T(-1.0f-10) : T(-1.0e-40)
    tk_u_ref = CoadjointTuckerMaxwellState2D(
        b_u_qg, Phi4, Xi4, C4, T[Λ_u_qg], Z4, Z4, Z4, Z4; q = q_u_ref)
    f_u_ref = coadjoint_maxwell_fields(tk_u_ref)
    ϕ_u_ref = T.(BigFloat.(f_u_ref.ϕ) .* (BigFloat(q_u_qg) / BigFloat(q_u_ref)))
    @test eltype(f_u_qg.ϕ) === T && all(isfinite, f_u_qg.ϕ) &&
          maximum(abs, f_u_qg.ϕ) > zero(T)
    @test isapprox(f_u_qg.ϕ, ϕ_u_ref; rtol = tol_sc)

    # 5. Scaled kinetic phase when τ / hbar overflows or underflows while τ * Tx / hbar is O(1)
    hbar_ko = T === Float32 ? T(1.0f-21) : T(1.0e-160)
    L_ko = T === Float32 ? T(0.02f0) : T(1.0e-6)
    τ_ko = T === Float32 ? T(2.0f18) : T(2.0e149)
    b_ko = CoadjointFourierBasis2D((zero(T), L_ko), (zero(T), L_ko), 4, 4; hbar = hbar_ko)
    tk_ko = CoadjointTuckerMaxwellState2D(b_ko, Phi4, Xi4, C4, T[zero(T)], Z4, Z4, Z4, Z4)
    @test isinf((T(0.5) * τ_ko) / hbar_ko)
    coadjoint_maxwell_step!(tk_ko, m_df, τ_ko; diamagnetic = false)
    @test all(isfinite, tk_ko.Phi) && all(isfinite, tk_ko.Xi) &&
          norm(tk_ko.Phi - Phi4) > T(0.1)

    L_ku = T(2) * T(π) / T(3.9)
    hbar_ku = T === Float32 ? T(1.0f18) : T(1.0e152)
    τ_ku = T === Float32 ? T(1.0f-27) : T(4.0e-172)
    b_ku = CoadjointFourierBasis2D((zero(T), L_ku), (zero(T), L_ku), 4, 4; hbar = hbar_ku)
    @test iszero((T(0.5) * τ_ku) / hbar_ku)
    tk_ku = CoadjointTuckerMaxwellState2D(b_ku, Phi4, Xi4, C4, T[zero(T)], Z4, Z4, Z4, Z4)
    coadjoint_maxwell_step!(tk_ku, m_df, τ_ku; diamagnetic = false)
    @test all(isfinite, tk_ku.Phi) && norm(imag.(tk_ku.Phi)) > zero(T)

    # 6. 7-field rollback on overflow for all mutable state arrays (Phi, Xi, C, Ax, Ay, Ex_perp, Ey_perp)
    # Case 6a: Order-2 H_int overflow AFTER H_EM(τ/2) and H_T0(τ/2) have mutated Ax, Ay, Ex_perp, Ey_perp, Phi, Xi
    q_ov = T === Float32 ? T(-1.0f20) : T(-1.0e160)
    tk_ov2 = CoadjointTuckerMaxwellState2D(basis, tk.Phi, tk.Xi, tk.C, tk.Λ,
        tk.Ax, tk.Ay, tk.Ex_perp, tk.Ey_perp; q = q_ov)
    snap_ov2 = _tvm_snapshot(tk_ov2)
    for variant in (:df, :ksl), ord in (2, 4)

        @test_throws r"^coadjoint_maxwell_step!: 2D Tucker (density or current|effective potential) overflowed" coadjoint_maxwell_step!(
            tk_ov2, CoadjointTuckerSplitting(; variant, order = ord), T(0.1);
            diamagnetic = false)
        @test _tvm_matches_snapshot(tk_ov2, snap_ov2)
    end

    # Case 6b: Yoshida order-4 overflow in substep 2 (|w0| > w1) AFTER substep 1 mutates ALL 7 fields!
    max_T_ov = max(maximum(basis.Tx), maximum(basis.Ty))
    max_ω_ov = sqrt(maximum(basis.k2))
    w1_T = inv(T(2) - cbrt(T(2)))
    # Choose τ_y so w1 * (0.5 * τ_y) * max_T_ov is finite (< 0.85 * floatmax), while |w0| * (0.5 * τ_y) * max_T_ov overflows!
    τ_y = (T(0.85) * floatmax(T)) / (T(0.5) * w1_T * max(max_T_ov, max_ω_ov))
    # Scale Λ and A so substep 1 stays finite and mutates all 7 arrays cleanly
    inv_τy = inv(τ_y)
    Λ_y = (T(0.5) * inv_τy) .* (tk.Λ ./ maximum(tk.Λ))
    # Choose A small enough that τ_y * {p, A} is O(1) while A itself is nonzero and rotated by H_EM
    scale_A = T(0.2) * inv_τy
    tk_y = CoadjointTuckerMaxwellState2D(basis, tk.Phi, tk.Xi, tk.C, Λ_y,
        scale_A .* tk.Ax, scale_A .* tk.Ay, scale_A .* tk.Ex_perp, scale_A .* tk.Ey_perp;
        q = -one(T))
    snap_y = _tvm_snapshot(tk_y)

    # Probe substep 1 alone to PROVE that all 7 mutable arrays actually changed before substep 2 fails!
    tk_y_probe = _tvm_copy(tk_y)
    coadjoint_maxwell_step!(
        tk_y_probe, CoadjointTuckerSplitting(; variant = :df, order = 2), w1_T * τ_y;
        diamagnetic = false)
    @test tk_y_probe.Phi != snap_y.Phi
    @test tk_y_probe.Xi != snap_y.Xi
    @test tk_y_probe.C != snap_y.C
    @test tk_y_probe.Ax != snap_y.Ax
    @test tk_y_probe.Ay != snap_y.Ay
    @test tk_y_probe.Ex_perp != snap_y.Ex_perp
    @test tk_y_probe.Ey_perp != snap_y.Ey_perp

    # Order-4 fails in substep 2 and restores all 7 mutable arrays bit-exact
    for variant in (:df, :ksl)
        @test_throws r"^(coadjoint_maxwell_step!: 2D Tucker (Vlasov–Maxwell substep|EM phase)|coadjoint_step!: 2D Tucker kinetic phase) overflowed" coadjoint_maxwell_step!(
            tk_y, CoadjointTuckerSplitting(; variant, order = 4), τ_y;
            diamagnetic = false)
        @test tk_y.Phi == snap_y.Phi
        @test tk_y.Xi == snap_y.Xi
        @test tk_y.C == snap_y.C
        @test tk_y.Ax == snap_y.Ax
        @test tk_y.Ay == snap_y.Ay
        @test tk_y.Ex_perp == snap_y.Ex_perp
        @test tk_y.Ey_perp == snap_y.Ey_perp
    end
end
