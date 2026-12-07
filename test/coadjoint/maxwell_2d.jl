using LinearAlgebra
using OffsetArrays
using Test
using VlasovMethods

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

function _alloc_maxwell_2d_step(st::S, method::M, ws::W, τ::T) where {S, M, W, T}
    coadjoint_maxwell_step!(st, method, ws, τ)
    return @allocated coadjoint_maxwell_step!(st, method, ws, τ)
end

function _alloc_control_2d(a::A) where {A}
    collect(a)
    return @allocated collect(a)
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
        :energy_B, :energy, :purity_casimir, :cubic_casimir, :gauss_error, :div_A_error,
        :div_E_perp_error, :max_orthonormality_error)
        @test getfield(inv_proj, k) isa T
    end
    @test inv_proj.div_A_error < tol_div
    @test inv_proj.div_E_perp_error < tol_div
    @test inv_proj.gauss_error < tol_div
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
    @test isapprox(neg_lap_ϕ, q .* (fields.n .- n_bar_ind); rtol = tol_exact, atol = tol_exact)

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
    if T === Float32
        st_huge = CoadjointMaxwellState2D(basis, st_mat.U, fill(1.0f13, size(st_mat.U, 3)),
            zeros(T, Nx, Ny), zeros(T, Nx, Ny), zeros(T, Nx, Ny), zeros(T, Nx, Ny); q)
        inv_huge = coadjoint_maxwell_invariants(st_huge)
        @test isfinite(inv_huge.purity_casimir) && inv_huge.purity_casimir > zero(T)
        @test isfinite(inv_huge.cubic_casimir) && inv_huge.cubic_casimir > zero(T)
    end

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
    @test isapprox(coadjoint_maxwell_invariants(st_ac).energy_kinetic_x,
        coadjoint_maxwell_invariants(st_a0).energy_kinetic_x; rtol = T(1e-2))
    @test isapprox(coadjoint_maxwell_invariants(st_ac).energy_kinetic_y,
        coadjoint_maxwell_invariants(st_a0).energy_kinetic_y; rtol = T(1e-2))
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

    # Bool / Complex{Bool} / Complex{Real}(true, 0) rejection
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: U entries must be numeric, not Bool" CoadjointMaxwellState2D(
        basis, fill(true, Nx, Ny, 2), Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: U entries must be numeric, not Bool" CoadjointMaxwellState2D(
        basis, fill(Complex{Bool}(true, false), Nx, Ny, 2), Λ, Z, Z, Z, Z)
    U_creal = Array{Complex{Real}, 3}(U)
    U_creal[1, 1, 1] = Complex{Real}(true, zero(T))
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: U entries must be numeric, not Bool" CoadjointMaxwellState2D(
        basis, U_creal, Λ, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Λ entries must be real numbers, not Bool" CoadjointMaxwellState2D(
        basis, U, Bool[true, false], Z, Z, Z, Z)
    Λ_real = Real[true, one(T)]
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Λ entries must be real numbers, not Bool" CoadjointMaxwellState2D(
        basis, U, Λ_real, Z, Z, Z, Z)
    Z_bool = fill(false, Nx, Ny)
    Z_real_bool = Matrix{Real}(Z)
    Z_real_bool[1, 1] = true
    for (Ax_, Ay_, Ex_, Ey_, pat) in (
        (Z_bool,
        Z,
        Z,
        Z,
        r"^ArgumentError: CoadjointMaxwellState2D: Ax entries must be real numbers, not Bool"),
        (Z_real_bool,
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
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ey_perp_init returned Bool" CoadjointMaxwellState2D(
        basis, f0, Z, Z, Z, (x, y) -> true)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ey_perp_init returned non-finite" CoadjointMaxwellState2D(
        basis, f0, Z, Z, Z, (x, y) -> T(NaN))
    @test_throws r"^ArgumentError: offset arrays are not supported" CoadjointMaxwellState2D(
        basis, f0, OffsetArray(Z, 0:(Nx - 1), 1:Ny), Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ax_init contains non-finite" CoadjointMaxwellState2D(
        basis, f0, Z_inf, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: Ax_init entries must be real numbers, not Bool" CoadjointMaxwellState2D(
        basis, f0, Z_bool, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: f0 must return a real number, got Bool" CoadjointMaxwellState2D(
        basis, (x, y, vx, vy) -> true, Z, Z, Z, Z)
    @test_throws r"^ArgumentError: CoadjointMaxwellState2D: f0 returned non-finite" CoadjointMaxwellState2D(
        basis, (x, y, vx, vy) -> T(Inf), Z, Z, Z, Z)
    if T === Float32
        @test_throws r"^ArgumentError: CoadjointMaxwellState2D: canonical velocity" CoadjointMaxwellState2D(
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

    # Rebound field shape guards on fields / invariants / workspace / step!
    st_ok = CoadjointMaxwellState2D(basis, U, Λ, Z, Z, Z, Z)
    for (fld, bad_val, pat) in (
        (:U, zeros(Complex{T}, Nx + 1, Ny, 2),
        r"^DimensionMismatch: .*: st\.U has spatial size"),
        (:Λ, zeros(T, 3), r"^DimensionMismatch: .*: st\.Λ has length"),
        (:Ax, zeros(T, Nx + 1, Ny), r"^DimensionMismatch: .*: st\.Ax has size"),
        (:Ay, zeros(T, Nx, Ny + 1), r"^DimensionMismatch: .*: st\.Ay has size"),
        (:Ex_perp, zeros(T, Nx + 1, Ny), r"^DimensionMismatch: .*: st\.Ex_perp has size"),
        (:Ey_perp, zeros(T, Nx, Ny + 1), r"^DimensionMismatch: .*: st\.Ey_perp has size"))
        st_bad = _copy_maxwell_2d(st_ok)
        setfield!(st_bad, fld, bad_val)
        @test_throws pat coadjoint_maxwell_fields(st_bad)
        @test_throws pat coadjoint_maxwell_invariants(st_bad)
        @test_throws pat CoadjointMaxwellWorkspace(st_bad)
    end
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
        @test _alloc_control_2d(st.Λ) > 0
        for (ord, dia) in Iterators.product((2, 4), (true, false))
            m_a = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
            st_a = _copy_maxwell_2d(st)
            @test _alloc_maxwell_2d_step(st_a, m_a, ws, T(0.05)) == 0
        end
        b_big = CoadjointFourierBasis2D(
            (zero(T), T(4π)), (zero(T), T(3π)), 16, 12; hbar = T(0.8))
        st_big = _make_maxwell_2d_state(b_big; q = T(-1.2), rmax = 4)
        ws_big = CoadjointMaxwellWorkspace(st_big)
        for (ord, dia) in Iterators.product((2, 4), (true, false))
            m_a = CoadjointMaxwellSplitting(ord; diamagnetic = dia)
            st_a = _copy_maxwell_2d(st_big)
            @test _alloc_maxwell_2d_step(st_a, m_a, ws_big, T(0.05)) == 0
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
        @test inv_m.gauss_error < tol_cons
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
    @test inv_cfl.gauss_error < tol_cons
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
        @test inv2_end.gauss_error < tol_cons
        @test inv2_end.div_A_error < tol_cons
        @test inv2_end.div_E_perp_error < tol_cons
        @test inv2_end.max_orthonormality_error < tol_cons
    end
end

@testset "Five-field overflow rollback, $T" for T in (Float64, Float32)
    # Choose τ so step_EM(τ/2) and step_phi(τ/2) mutate all five fields before a later substep overflows.
    b_sq = CoadjointFourierBasis2D((zero(T), T(2π)), (zero(T), T(2π)), 4, 4; hbar = T(2.0))
    st_rb = _make_maxwell_2d_state(b_sq; q = T(-1.3), rmax = 4)
    ws_rb = CoadjointMaxwellWorkspace(st_rb)
    snap_rb = _snapshot_maxwell_2d(st_rb)
    t_scale = maximum(b_sq.Tx) / b_sq.hbar
    τ_ovf = (floatmax(T) / t_scale) * T(1.5)
    @test isfinite(T(0.5) * τ_ovf * t_scale)
    @test !isfinite(τ_ovf * t_scale)

    # Confirm the state is non-stationary on all five mutable fields
    st_chk = _copy_maxwell_2d(st_rb)
    coadjoint_maxwell_step!(st_chk, CoadjointMaxwellSplitting(2; diamagnetic = false), ws_rb, T(0.1))
    @test st_chk.U != snap_rb.U
    @test st_chk.Ax != snap_rb.Ax
    @test st_chk.Ay != snap_rb.Ay
    @test st_chk.Ex_perp != snap_rb.Ex_perp
    @test st_chk.Ey_perp != snap_rb.Ey_perp

    # Trigger overflow in step_x/step_y after step_EM and step_phi mutate all five fields
    for dia in (true, false)
        st_test = _copy_maxwell_2d(st_rb)
        err = try
            coadjoint_maxwell_step!(
                st_test, CoadjointMaxwellSplitting(2; diamagnetic = dia), ws_rb, τ_ovf)
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test startswith(err.msg, "coadjoint_maxwell_step!:")
        @test _matches_snapshot_2d(st_test, snap_rb)
    end

    # Also test Yoshida-4 overflow rollback
    st_y4 = _copy_maxwell_2d(st_rb)
    err4 = try
        coadjoint_maxwell_step!(
            st_y4, CoadjointMaxwellSplitting(4; diamagnetic = true), ws_rb, τ_ovf)
        nothing
    catch e
        e
    end
    @test err4 isa ErrorException
    @test startswith(err4.msg, "coadjoint_maxwell_step!:")
    @test _matches_snapshot_2d(st_y4, snap_rb)

    # Also test plasma frequency overflow rollback and extreme-scale orbital overflow rollback
    if T === Float32
        st_wp_ovf = CoadjointMaxwellState2D(b_sq, st_rb.U, fill(1.0f10, size(st_rb, 3)),
            st_rb.Ax, st_rb.Ay, st_rb.Ex_perp, st_rb.Ey_perp; q = -1.0f20)
        snap_wp = _snapshot_maxwell_2d(st_wp_ovf)
        err_wp = try
            coadjoint_maxwell_step!(st_wp_ovf, CoadjointMaxwellSplitting(2; diamagnetic = true), 0.1f0)
            nothing
        catch e
            e
        end
        @test err_wp isa ErrorException
        @test startswith(err_wp.msg, "coadjoint_maxwell_step!:")
        @test _matches_snapshot_2d(st_wp_ovf, snap_wp)

        U_big = fill(ComplexF32(2.0f19), 4, 4, 1)
        st_u_ovf = CoadjointMaxwellState2D(b_sq, U_big, Float32[1.0f-38],
            st_rb.Ax, st_rb.Ay, st_rb.Ex_perp, st_rb.Ey_perp; q = -1.0f0)
        snap_u_ovf = _snapshot_maxwell_2d(st_u_ovf)
        err_u = try
            coadjoint_maxwell_step!(st_u_ovf, CoadjointMaxwellSplitting(2), 0.1f0)
            nothing
        catch e
            e
        end
        @test err_u isa ErrorException
        @test startswith(err_u.msg, "coadjoint_maxwell_step!:")
        @test _matches_snapshot_2d(st_u_ovf, snap_u_ovf)
    end
end

@testset "Explicitly scaled extreme-scale paths, tiny Casimirs, and Inf*0 guards, $T" for T in (
    Float64, Float32)
    Z4 = zeros(T, 4, 4)
    U_unif = fill(Complex{T}(T(0.25)), 4, 4, 1)
    U_unit = zeros(Complex{T}, 4, 4, 1)
    U_unit[1, 1, 1] = one(Complex{T})
    tol_sc = T === Float64 ? 1e-11 : 1.0f-4

    # 1. Tiny-scale Casimirs (Λ^3 and hbar^4 individually underflow T, yet Casimir ratio is O(1))
    hbar_tiny = T === Float32 ? 1.0f-15 : 1.0e-120
    Λ_tiny = T === Float32 ? 1.0f-20 : 1.0e-160
    @test iszero(Λ_tiny^3)
    @test iszero(hbar_tiny^4)
    b_tiny = CoadjointFourierBasis2D(
        (zero(T), T(4.0)), (zero(T), T(4.0)), 4, 4; hbar = hbar_tiny)
    st_tiny_c = CoadjointMaxwellState2D(
        b_tiny, U_unit, T[Λ_tiny], Z4, Z4, Z4, Z4; q = -one(T))
    inv_tiny_c = coadjoint_maxwell_invariants(st_tiny_c)
    c2_tiny_ref = T(BigFloat(Λ_tiny)^2 / (8 * big(π)^2 * BigFloat(hbar_tiny)^2))
    c3_tiny_ref = T(BigFloat(Λ_tiny)^3 / (48 * big(π)^4 * BigFloat(hbar_tiny)^4))
    @test isfinite(inv_tiny_c.purity_casimir) && inv_tiny_c.purity_casimir > zero(T)
    @test isfinite(inv_tiny_c.cubic_casimir) && inv_tiny_c.cubic_casimir > zero(T)
    @test isapprox(inv_tiny_c.purity_casimir, c2_tiny_ref; rtol = 16 * eps(T))
    @test isapprox(inv_tiny_c.cubic_casimir, c3_tiny_ref; rtol = 16 * eps(T))

    # 2. _maxwell_2d_plasma_freq2: q^2 overflows T while ωp^2 = q^2 * sum(Λ) / (Lx * Ly) = 4 is finite
    q_wp = T === Float32 ? -1.0f20 : -1.0e160
    L_wp = T === Float32 ? 1.0f18 : 1.0e150
    Λ_wp = T === Float32 ? 4.0f-4 : 4.0e-20
    Ax_wp_val = T === Float32 ? 1.0f-20 : 1.0e-160
    @test isinf(q_wp * q_wp)
    b_wp = CoadjointFourierBasis2D((zero(T), L_wp), (zero(T), L_wp), 4, 4; hbar = L_wp)
    st_wp = CoadjointMaxwellState2D(
        b_wp, U_unif, T[Λ_wp], fill(Ax_wp_val, 4, 4), Z4, Z4, Z4; q = q_wp)
    dt_wp = T(0.25)
    coadjoint_maxwell_step!(st_wp, CoadjointMaxwellSplitting(2; diamagnetic = true), dt_wp)
    ωp_ref = T(2.0)
    @test all(isfinite, st_wp.U) && all(isfinite, st_wp.Ax) && all(isfinite, st_wp.Ex_perp)
    @test isapprox(st_wp.Ax[1, 1], Ax_wp_val * cos(ωp_ref * dt_wp); rtol = tol_sc)
    @test isapprox(st_wp.Ex_perp[1, 1], Ax_wp_val * ωp_ref * sin(ωp_ref * dt_wp);
        rtol = tol_sc)

    # 3. _peierls_gauge_phase_2d fallback when q / hbar overflows T with O(1) phase
    q_pg = T === Float32 ? -2.0f20 : -2.0e160
    hbar_pg = T === Float32 ? 5.0f-19 : 5.0e-149
    L_pg = T === Float32 ? 1.0f-17 : 1.0e-147
    A0_pg = T === Float32 ? 1.25f-20 : 1.25e-160
    @test isinf(q_pg / hbar_pg)
    b_pg = CoadjointFourierBasis2D((zero(T), L_pg), (zero(T), L_pg), 4, 4; hbar = hbar_pg)
    kx1_pg = b_pg.kx_d1[2]
    # Pure x-mode Ax(x) = A0 * cos(kx1 * x) has λx = (A0 / kx1) * sin(kx1 * x);
    # choosing U = Gx * cis(kx1 * x) / 4 makes conj(Gx) * U a pure vx = +hbar_pg * kx1 plane wave,
    # and dt = 2 * L_pg makes kx1 * (dt / 2) = 2π so Φ_EM(dt / 2) is an exact identity.
    Ax_pg = T[A0_pg * cos(kx1_pg * x) for x in b_pg.x, y in b_pg.y]
    λx_exact = [BigFloat(A0_pg) / BigFloat(kx1_pg) * sin(BigFloat(kx1_pg) * BigFloat(x))
                for x in b_pg.x, y in b_pg.y]
    θg_exact = [T((BigFloat(q_pg) * λx_exact[i, j]) / BigFloat(hbar_pg))
                for i in 1:4, j in 1:4]
    @test maximum(abs, θg_exact) > T(1.0)
    U_pg = Array{Complex{T}, 3}(undef, 4, 4, 1)
    for j in 1:4, i in 1:4

        U_pg[i, j, 1] = cis(kx1_pg * b_pg.x[i] + θg_exact[i, j]) * T(0.25)
    end
    st_pg = CoadjointMaxwellState2D(b_pg, U_pg, T[one(T)], Ax_pg, Z4, Z4, Z4; q = q_pg)
    inv_pg = coadjoint_maxwell_invariants(st_pg)
    vx1_pg = hbar_pg * kx1_pg
    ekx_ref = T(0.5) * vx1_pg * vx1_pg
    @test isfinite(inv_pg.energy_kinetic_x)
    @test isapprox(inv_pg.energy_kinetic_x, ekx_ref; rtol = tol_sc)
    dt_pg = T(2.0) * L_pg
    st_pg_step = CoadjointMaxwellState2D(
        b_pg, U_pg, T[zero(T)], Ax_pg, Z4, Z4, Z4; q = q_pg)
    coadjoint_maxwell_step!(st_pg_step, CoadjointMaxwellSplitting(2; diamagnetic = false), dt_pg)
    θ_step_pg = T(-(BigFloat(dt_pg) * BigFloat(ekx_ref)) / BigFloat(hbar_pg))
    @test all(isfinite, st_pg_step.U)
    @test isapprox(st_pg_step.U, U_pg .* cis(θ_step_pg); rtol = tol_sc)

    # 4. _maxwell_2d_step_phi! fallback _exact_potential_phase_2d when τ * q underflows < floatmin(T)
    hbar_ph = T === Float32 ? 1.0f-37 : 1.0e-305
    q_ph = T === Float32 ? -1.0f-20 : -1.0e-160
    τ_ph = T === Float32 ? 2.0f-19 : 2.0e-150
    Λ_ph = T === Float32 ? 1.0f22 : 1.0e165
    @test abs((T(0.5) * τ_ph) * q_ph) < floatmin(T)
    b_ph = CoadjointFourierBasis2D(
        (zero(T), T(4.0)), (zero(T), T(4.0)), 4, 4; hbar = hbar_ph)
    U_ph = zeros(Complex{T}, 4, 4, 1)
    U_ph[1, 1, 1] = sqrt(T(0.75))
    U_ph[2, 1, 1] = sqrt(T(0.25))
    st_ph = CoadjointMaxwellState2D(b_ph, U_ph, T[Λ_ph], Z4, Z4, Z4, Z4; q = q_ph)
    ϕ_ph = coadjoint_maxwell_fields(st_ph).ϕ
    @test maximum(abs, ϕ_ph) > T(1.0)
    # Kinetic energies underflow to 0 here, so step! applies exact pure potential kick cis(-τ q ϕ / hbar).
    coadjoint_maxwell_step!(st_ph, CoadjointMaxwellSplitting(2; diamagnetic = false), τ_ph)
    U_ph_ref = similar(U_ph)
    for j in 1:4, i in 1:4

        θ_ij = T(-(BigFloat(τ_ph) * BigFloat(q_ph) * BigFloat(ϕ_ph[i, j])) /
                 BigFloat(hbar_ph))
        U_ph_ref[i, j, 1] = cis(θ_ij) * U_ph[i, j, 1]
    end
    @test all(isfinite, st_ph.U)
    @test norm(U_ph_ref - U_ph) > T(0.1)
    @test isapprox(st_ph.U, U_ph_ref; rtol = tol_sc, atol = tol_sc)

    # 5. _maxwell_2d_step_x! and _maxwell_2d_step_y! fallback _exact_phase_2d when τ / hbar overflows T
    hbar_k = T === Float32 ? 2.0f-19 : 2.0e-154
    τ_k = T === Float32 ? 1.5f20 : 1.5e155
    @test isinf((T(0.5) * τ_k) / hbar_k)
    b_k = CoadjointFourierBasis2D(
        (zero(T), T(2π)), (zero(T), T(2π)), 4, 4; hbar = hbar_k)
    kx1_k = b_k.kx_d1[2]
    ky1_k = b_k.ky_d1[2]
    t1_k = (b_k.vx[2] * T(0.5)) * b_k.vx[2]
    t2_k = (b_k.vy[2] * T(0.5)) * b_k.vy[2]
    @test t1_k > zero(T) && t2_k > zero(T)
    θx_ref = T(-(BigFloat(τ_k) * BigFloat(t1_k)) / BigFloat(hbar_k))
    θy_ref = T(-(BigFloat(τ_k) * BigFloat(t2_k)) / BigFloat(hbar_k))
    # Pure x-superposition (k_x = 0 and k_x = kx1, k_y = 0) tests _maxwell_2d_step_x! fallback sign
    U_kx = Array{Complex{T}, 3}(undef, 4, 4, 1)
    U_kx_ref = similar(U_kx)
    inv_norm_k = inv(sqrt(T(32.0)))
    for j in 1:4, i in 1:4

        U_kx[i, j, 1] = (one(Complex{T}) + cis(kx1_k * b_k.x[i])) * inv_norm_k
        U_kx_ref[i, j, 1] = (one(Complex{T}) + cis(kx1_k * b_k.x[i] + θx_ref)) * inv_norm_k
    end
    st_kx = CoadjointMaxwellState2D(b_k, U_kx, T[zero(T)], Z4, Z4, Z4, Z4; q = -one(T))
    coadjoint_maxwell_step!(st_kx, CoadjointMaxwellSplitting(2; diamagnetic = false), τ_k)
    @test all(isfinite, st_kx.U)
    @test norm(U_kx_ref - U_kx) > T(0.1)
    @test isapprox(st_kx.U, U_kx_ref; rtol = tol_sc, atol = tol_sc)
    # Pure y-superposition (k_y = 0 and k_y = ky1, k_x = 0) tests _maxwell_2d_step_y! fallback sign
    U_ky = Array{Complex{T}, 3}(undef, 4, 4, 1)
    U_ky_ref = similar(U_ky)
    for j in 1:4, i in 1:4

        U_ky[i, j, 1] = (one(Complex{T}) + cis(ky1_k * b_k.y[j])) * inv_norm_k
        U_ky_ref[i, j, 1] = (one(Complex{T}) + cis(ky1_k * b_k.y[j] + θy_ref)) * inv_norm_k
    end
    st_ky = CoadjointMaxwellState2D(b_k, U_ky, T[zero(T)], Z4, Z4, Z4, Z4; q = -one(T))
    coadjoint_maxwell_step!(st_ky, CoadjointMaxwellSplitting(2; diamagnetic = false), τ_k)
    @test all(isfinite, st_ky.U)
    @test norm(U_ky_ref - U_ky) > T(0.1)
    @test isapprox(st_ky.U, U_ky_ref; rtol = tol_sc, atol = tol_sc)

    # 6. _maxwell_2d_step_EM! hypot fallback when k2 + ωp2 overflows T while ω = hypot(√k2, ωp) is finite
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

    # 7. Premature Inf * 0 = NaN regressions and scaled intermediate products/quotients in Float32
    if T === Float32
        # Case 1: (q * G_hat) * 0 at L = 1f18, q = -1f18
        b_c1 = CoadjointFourierBasis2D(
            (0.0f0, 1.0f18), (0.0f0, 1.0f18), 4, 4; hbar = 1.0f18)
        st_c1 = CoadjointMaxwellState2D(
            b_c1, U_unif, Float32[1.0f0], fill(0.4f0, 4, 4), Z4, Z4, Z4; q = -1.0f18)
        inv_c1 = coadjoint_maxwell_invariants(st_c1)
        @test isfinite(inv_c1.energy) && inv_c1.gauss_error < 1.0f-20
        coadjoint_maxwell_step!(st_c1, CoadjointMaxwellSplitting(2; diamagnetic = true), 0.25f0)
        @test all(isfinite, st_c1.U) && all(isfinite, st_c1.Ax) &&
              all(isfinite, st_c1.Ex_perp)

        # Case 2: (q / (Lx * hy)) * 0 at L = 1f-18, q = -1.5f19, Λ = [1f-36]
        b_c2 = CoadjointFourierBasis2D(
            (0.0f0, 1.0f-18), (0.0f0, 1.0f-18), 4, 4; hbar = 1.0f-18)
        st_c2 = CoadjointMaxwellState2D(
            b_c2, U_unif, Float32[1.0f-36], Z4, Z4, Z4, Z4; q = -1.5f19)
        coadjoint_maxwell_step!(st_c2, CoadjointMaxwellSplitting(2; diamagnetic = true), 1.0f-20)
        @test all(isfinite, st_c2.U) && all(isfinite, st_c2.Ex_perp) &&
              all(isfinite, st_c2.Ey_perp)

        # Nonzero modulation where q * G_hat and q / k overflow Float32 while physical ϕ and ΔQ stay finite
        b_nz = CoadjointFourierBasis2D(
            (0.0f0, 1.0f18), (0.0f0, 1.0f18), 4, 4; hbar = 1.0f18)
        U_nz = zeros(ComplexF32, 4, 4, 1)
        U_nz[1, 1, 1] = sqrt(0.75f0)
        U_nz[2, 2, 1] = sqrt(0.25f0)
        # With Λ = 1f-2 and L = 1f18, n ~ 1e-37 and G_hat ~ 2.5e34 stay normal while q * G_hat = -Inf32.
        st_nz = CoadjointMaxwellState2D(
            b_nz, U_nz, Float32[1.0f-2], Z4, Z4, Z4, Z4; q = -1.0f18)
        flds_nz = coadjoint_maxwell_fields(st_nz)
        @test all(isfinite, flds_nz.ϕ) && maximum(abs, flds_nz.ϕ) > 0.0f0
        # Cross-check against Float64
        b_nz64 = CoadjointFourierBasis2D((0.0, 1.0e18), (0.0, 1.0e18), 4, 4; hbar = 1.0e18)
        st_nz64 = CoadjointMaxwellState2D(b_nz64, ComplexF64.(U_nz), [Float64(1.0f-2)],
            zeros(4, 4), zeros(4, 4), zeros(4, 4), zeros(4, 4); q = Float64(-1.0f18))
        flds_nz64 = coadjoint_maxwell_fields(st_nz64)
        @test isapprox(flds_nz.ϕ, Float32.(flds_nz64.ϕ); rtol = 1.0f-4)
        inv_nz = coadjoint_maxwell_invariants(st_nz)
        inv_nz64 = coadjoint_maxwell_invariants(st_nz64)
        @test isfinite(inv_nz.energy_E_long) && inv_nz.energy_E_long > 0.0f0
        @test isapprox(inv_nz.energy_E_long, Float32(inv_nz64.energy_E_long); rtol = 1.0f-4)
        # Also step with nonzero density change so q / ki and q / kj scaling runs cleanly
        # Choose q = -3.0f21 -> q / kx_d1 = -3e21 / (6.28e-18) = -Inf32 while q * dn / ki is finite!
        st_qk = CoadjointMaxwellState2D(
            b_nz, U_nz, Float32[1.0f-2], Z4, Z4, Z4, Z4; q = -3.0f21)
        @test isinf(st_qk.q / b_nz.kx_d1[2])
        coadjoint_maxwell_step!(st_qk, CoadjointMaxwellSplitting(2; diamagnetic = false), 1.0f-1)
        st_qk64 = CoadjointMaxwellState2D(b_nz64, ComplexF64.(U_nz), [Float64(1.0f-2)],
            zeros(4, 4), zeros(4, 4), zeros(4, 4), zeros(4, 4); q = Float64(-3.0f21))
        coadjoint_maxwell_step!(
            st_qk64, CoadjointMaxwellSplitting(2; diamagnetic = false), Float64(1.0f-1))
        @test all(isfinite, st_qk.U) && all(isfinite, st_qk.Ex_perp) &&
              all(isfinite, st_qk.Ey_perp)
        @test maximum(abs, st_qk.Ex_perp) > 0.0f0 && maximum(abs, st_qk.Ey_perp) > 0.0f0
        @test isapprox(st_qk.Ex_perp, Float32.(st_qk64.Ex_perp); rtol = 1.0f-4, atol = 1.0f-6)
        @test isapprox(st_qk.Ey_perp, Float32.(st_qk64.Ey_perp); rtol = 1.0f-4, atol = 1.0f-6)

        # Nonzero Jx0 / Jy0 when q / (Lx * hy) overflows Float32
        U_j0 = Array{ComplexF32, 3}(undef, 4, 4, 1)
        for j in 1:4, i in 1:4

            U_j0[i, j, 1] = cis(b_c2.kx_d1[2] * b_c2.x[i] + b_c2.ky_d1[2] * b_c2.y[j]) *
                            0.25f0
        end
        st_j0 = CoadjointMaxwellState2D(
            b_c2, U_j0, Float32[1.0f-36], Z4, Z4, Z4, Z4; q = -1.5f19)
        @test isinf(st_j0.q / (b_c2.Lx * b_c2.hy))
        coadjoint_maxwell_step!(st_j0, CoadjointMaxwellSplitting(2; diamagnetic = false), 1.0f-20)
        b_c2_64 = CoadjointFourierBasis2D(
            (0.0, Float64(1.0f-18)), (0.0, Float64(1.0f-18)), 4, 4; hbar = Float64(1.0f-18))
        st_j0_64 = CoadjointMaxwellState2D(b_c2_64, ComplexF64.(U_j0), [Float64(1.0f-36)],
            zeros(4, 4), zeros(4, 4), zeros(4, 4), zeros(4, 4); q = Float64(-1.5f19))
        coadjoint_maxwell_step!(
            st_j0_64, CoadjointMaxwellSplitting(2; diamagnetic = false), Float64(1.0f-20))
        @test all(isfinite, st_j0.Ex_perp) && all(isfinite, st_j0.Ey_perp)
        @test maximum(abs, st_j0.Ex_perp) > 0.0f0 && maximum(abs, st_j0.Ey_perp) > 0.0f0
        @test isapprox(st_j0.Ex_perp, Float32.(st_j0_64.Ex_perp); rtol = 1.0f-4)
        @test isapprox(st_j0.Ey_perp, Float32.(st_j0_64.Ey_perp); rtol = 1.0f-4)
    end

    # 8. Subnormal-q energy_E_long and < floatmin(T) underflow guards in Float64 and Float32
    # 8a. Subnormal q and subnormal q_hxy in energy_E_long (fast path without T(0.5)*q pre-mul + _exact_half_mul3)
    U_sub = zeros(Complex{T}, 4, 4, 1)
    U_sub[1, 1, 1] = sqrt(T(0.75))
    U_sub[2, 1, 1] = sqrt(T(0.25))
    L_sub_hi = T === Float32 ? 1.0f15 : 1.0e120
    Λ_sub_hi = T === Float32 ? 1.0f38 : 1.0e300
    q_min = nextfloat(zero(T))
    b_sub_hi = CoadjointFourierBasis2D(
        (zero(T), L_sub_hi), (zero(T), L_sub_hi), 4, 4; hbar = L_sub_hi)
    st_sub_hi = CoadjointMaxwellState2D(
        b_sub_hi, U_sub, T[Λ_sub_hi], Z4, Z4, Z4, Z4; q = q_min)
    @test iszero(T(0.5) * q_min)
    @test abs(T(0.5) * (q_min * (b_sub_hi.hx * b_sub_hi.hy))) >= floatmin(T)
    flds_sub_hi = coadjoint_maxwell_fields(st_sub_hi)
    inv_sub_hi = coadjoint_maxwell_invariants(st_sub_hi)
    e_sub_hi_ref = T(BigFloat(0.5) * BigFloat(q_min) *
                     BigFloat(b_sub_hi.hx * b_sub_hi.hy) *
                     BigFloat(dot(flds_sub_hi.n, flds_sub_hi.ϕ)))
    @test maximum(abs, flds_sub_hi.ϕ) > zero(T)
    @test inv_sub_hi.energy_E_long isa T && isfinite(inv_sub_hi.energy_E_long)
    @test isapprox(inv_sub_hi.energy_E_long, e_sub_hi_ref; rtol = tol_sc)
    if T === Float32
        b_sub_hi64 = CoadjointFourierBasis2D((0.0, Float64(L_sub_hi)),
            (0.0, Float64(L_sub_hi)), 4, 4; hbar = Float64(L_sub_hi))
        st_sub_hi64 = CoadjointMaxwellState2D(b_sub_hi64, ComplexF64.(U_sub),
            [Float64(Λ_sub_hi)], zeros(4, 4), zeros(4, 4), zeros(4, 4), zeros(4, 4);
            q = Float64(q_min))
        inv_sub_hi64 = coadjoint_maxwell_invariants(st_sub_hi64)
        @test isapprox(inv_sub_hi.energy_E_long, Float32(inv_sub_hi64.energy_E_long);
            rtol = 1.0f-4)
    end

    # Odd subnormal q = 3 * nextfloat(0): pre-multiplying T(0.5) * q rounds 3 -> 2 ULPs (33% error)
    q_sub3 = T(3) * q_min
    st_sub3 = CoadjointMaxwellState2D(
        b_sub_hi, U_sub, T[Λ_sub_hi], Z4, Z4, Z4, Z4; q = q_sub3)
    flds_sub3 = coadjoint_maxwell_fields(st_sub3)
    inv_sub3 = coadjoint_maxwell_invariants(st_sub3)
    e_sub3_ref = T(BigFloat(0.5) * BigFloat(q_sub3) *
                   BigFloat(b_sub_hi.hx * b_sub_hi.hy) *
                   BigFloat(dot(flds_sub3.n, flds_sub3.ϕ)))
    @test inv_sub3.energy_E_long isa T && isfinite(inv_sub3.energy_E_long)
    @test isapprox(inv_sub3.energy_E_long, e_sub3_ref; rtol = tol_sc)

    # Subnormal q with q_hxy == 0 (< floatmin(T)): forces _exact_half_mul3(q, hxy, dnϕ)
    L_sub_lo = T(4.0)
    Λ_sub_lo = T === Float32 ? 1.0f30 : 1.0e180
    b_sub_lo = CoadjointFourierBasis2D(
        (zero(T), L_sub_lo), (zero(T), L_sub_lo), 4, 4; hbar = L_sub_lo)
    st_sub_lo = CoadjointMaxwellState2D(
        b_sub_lo, U_sub, T[Λ_sub_lo], Z4, Z4, Z4, Z4; q = q_min)
    @test iszero(T(0.5) * (q_min * (b_sub_lo.hx * b_sub_lo.hy)))
    flds_sub_lo = coadjoint_maxwell_fields(st_sub_lo)
    inv_sub_lo = coadjoint_maxwell_invariants(st_sub_lo)
    e_sub_lo_ref = T(BigFloat(0.5) * BigFloat(q_min) *
                     BigFloat(b_sub_lo.hx * b_sub_lo.hy) *
                     BigFloat(dot(flds_sub_lo.n, flds_sub_lo.ϕ)))
    @test inv_sub_lo.energy_E_long isa T && isfinite(inv_sub_lo.energy_E_long) &&
          inv_sub_lo.energy_E_long > zero(T)
    @test isapprox(inv_sub_lo.energy_E_long, e_sub_lo_ref; rtol = tol_sc)

    # Strictly nonzero subnormal q_hxy (0 < abs(q_hxy) < floatmin(T)): verifies abs(q_hxy) >= floatmin(T) avoids precision loss
    L_sub_nz = T === Float32 ? 4.0f-10 : 4.0e-100
    q_sub_nz = T === Float32 ? -1.3f-23 : -1.3e-115
    Λ_sub_nz = T === Float32 ? 1.0f13 : 1.0e80
    b_sub_nz = CoadjointFourierBasis2D(
        (zero(T), L_sub_nz), (zero(T), L_sub_nz), 4, 4; hbar = L_sub_nz)
    q_hxy_sub_nz = T(0.5) * (q_sub_nz * (b_sub_nz.hx * b_sub_nz.hy))
    @test !iszero(q_hxy_sub_nz) && abs(q_hxy_sub_nz) < floatmin(T)
    st_sub_nz = CoadjointMaxwellState2D(
        b_sub_nz, U_sub, T[Λ_sub_nz], Z4, Z4, Z4, Z4; q = q_sub_nz)
    flds_sub_nz = coadjoint_maxwell_fields(st_sub_nz)
    inv_sub_nz = coadjoint_maxwell_invariants(st_sub_nz)
    e_sub_nz_ref = T(BigFloat(0.5) * BigFloat(q_sub_nz) *
                     BigFloat(b_sub_nz.hx * b_sub_nz.hy) *
                     BigFloat(dot(flds_sub_nz.n, flds_sub_nz.ϕ)))
    @test inv_sub_nz.energy_E_long isa T && isfinite(inv_sub_nz.energy_E_long) &&
          inv_sub_nz.energy_E_long > zero(T)
    @test isapprox(inv_sub_nz.energy_E_long, e_sub_nz_ref; rtol = tol_sc)

    # 8b. _scaled_mul_complex underflow guard (abs(q * G_hat) < floatmin(T)) in fields and step_phi!
    L_u_qg = T === Float32 ? 1.0f-12 : 1.0e-100
    hbar_u_qg = T === Float32 ? 1.5f-38 : 1.0e-305
    Λ_u_qg = T === Float32 ? 1.0f13 : 1.0e80
    q_u_qg = T === Float32 ? -1.0f-20 : -1.0e-120
    dt_u_qg = T === Float32 ? 1.0f-13 : 1.0e-145
    b_u_qg = CoadjointFourierBasis2D(
        (zero(T), L_u_qg), (zero(T), L_u_qg), 4, 4; hbar = hbar_u_qg)
    @test abs(q_u_qg * b_u_qg.G_hat[2, 1]) < floatmin(T)
    st_u_qg = CoadjointMaxwellState2D(
        b_u_qg, U_sub, T[Λ_u_qg], Z4, Z4, Z4, Z4; q = q_u_qg)
    flds_u_qg = coadjoint_maxwell_fields(st_u_qg)
    q_u_qg_ref = T === Float32 ? -1.0f-10 : -1.0e-40
    st_u_qg_ref = CoadjointMaxwellState2D(
        b_u_qg, U_sub, T[Λ_u_qg], Z4, Z4, Z4, Z4; q = q_u_qg_ref)
    flds_u_qg_ref = coadjoint_maxwell_fields(st_u_qg_ref)
    ϕ_u_qg_ref = T.(BigFloat.(flds_u_qg_ref.ϕ) .*
                    (BigFloat(q_u_qg) / BigFloat(q_u_qg_ref)))
    @test eltype(flds_u_qg.ϕ) === T && all(isfinite, flds_u_qg.ϕ) &&
          maximum(abs, flds_u_qg.ϕ) > zero(T)
    @test isapprox(flds_u_qg.ϕ, ϕ_u_qg_ref; rtol = tol_sc)
    U_u_qg_before = copy(st_u_qg.U)
    coadjoint_maxwell_step!(
        st_u_qg, CoadjointMaxwellSplitting(2; diamagnetic = false), dt_u_qg)
    U_u_qg_ref = similar(U_sub)
    for j in 1:4, i in 1:4

        θ_ij = T(-(BigFloat(dt_u_qg) * BigFloat(q_u_qg) * BigFloat(ϕ_u_qg_ref[i, j])) /
                 BigFloat(hbar_u_qg))
        U_u_qg_ref[i, j, 1] = cis(θ_ij) * U_u_qg_before[i, j, 1]
    end
    @test eltype(st_u_qg.U) === Complex{T} && all(isfinite, st_u_qg.U)
    @test norm(st_u_qg.U - U_u_qg_before) > T(1e-4)
    @test isapprox(st_u_qg.U, U_u_qg_ref; rtol = tol_sc)
    if T === Float32
        b_u_qg64 = CoadjointFourierBasis2D((0.0, Float64(L_u_qg)),
            (0.0, Float64(L_u_qg)), 4, 4; hbar = Float64(hbar_u_qg))
        st_u_qg64 = CoadjointMaxwellState2D(b_u_qg64, ComplexF64.(U_sub),
            [Float64(Λ_u_qg)], zeros(4, 4), zeros(4, 4), zeros(4, 4), zeros(4, 4);
            q = Float64(q_u_qg))
        flds_u_qg64 = coadjoint_maxwell_fields(st_u_qg64)
        @test isapprox(flds_u_qg.ϕ, Float32.(flds_u_qg64.ϕ); rtol = 1.0f-4)
        coadjoint_maxwell_step!(
            st_u_qg64, CoadjointMaxwellSplitting(2; diamagnetic = false), Float64(dt_u_qg))
        @test isapprox(st_u_qg.U, ComplexF32.(st_u_qg64.U); rtol = 1.0f-4)
    end

    # 8c. fast_J0 underflow guards (abs(q / (Lx * hy)) < floatmin(T) and abs(q / (hx * Ly)) < floatmin(T))
    L_u_j0 = T === Float32 ? 1.0f12 : 1.0e100
    Ly_u_j0 = T(1.5) * L_u_j0
    Λ_u_j0 = T === Float32 ? 1.0f28 : 1.0e200
    q_u_j0 = T === Float32 ? -1.0f-23 : -1.0e-130
    dt_u_j0 = T === Float32 ? 1.0f18 : 1.0e130
    b_u_j0 = CoadjointFourierBasis2D(
        (zero(T), L_u_j0), (zero(T), Ly_u_j0), 4, 6; hbar = L_u_j0)
    @test abs(q_u_j0 / (b_u_j0.Lx * b_u_j0.hy)) < floatmin(T)
    @test abs(q_u_j0 / (b_u_j0.hx * b_u_j0.Ly)) < floatmin(T)
    U_u_j0 = Array{Complex{T}, 3}(undef, 4, 6, 1)
    inv_norm_46 = inv(sqrt(T(24)))
    for j in 1:6, i in 1:4

        U_u_j0[i, j, 1] = cis(b_u_j0.kx_d1[2] * b_u_j0.x[i] +
                              b_u_j0.ky_d1[2] * b_u_j0.y[j]) * inv_norm_46
    end
    Z46 = zeros(T, 4, 6)
    st_u_j0 = CoadjointMaxwellState2D(
        b_u_j0, U_u_j0, T[Λ_u_j0], Z46, Z46, Z46, Z46; q = q_u_j0)
    coadjoint_maxwell_step!(
        st_u_j0, CoadjointMaxwellSplitting(2; diamagnetic = false), dt_u_j0)
    ex_u_j0_ref = T(-(BigFloat(dt_u_j0) * BigFloat(q_u_j0) * BigFloat(Λ_u_j0) *
                      BigFloat(b_u_j0.vx[2])) / (BigFloat(b_u_j0.Lx) * BigFloat(b_u_j0.Ly)))
    ey_u_j0_ref = T(-(BigFloat(dt_u_j0) * BigFloat(q_u_j0) * BigFloat(Λ_u_j0) *
                      BigFloat(b_u_j0.vy[2])) / (BigFloat(b_u_j0.Lx) * BigFloat(b_u_j0.Ly)))
    @test eltype(st_u_j0.Ex_perp) === T && eltype(st_u_j0.Ey_perp) === T
    @test maximum(abs, st_u_j0.Ex_perp) > zero(T) &&
          maximum(abs, st_u_j0.Ey_perp) > zero(T)
    @test isapprox(st_u_j0.Ex_perp, fill(ex_u_j0_ref, 4, 6); rtol = tol_sc)
    @test isapprox(st_u_j0.Ey_perp, fill(ey_u_j0_ref, 4, 6); rtol = tol_sc)
    if T === Float32
        b_u_j064 = CoadjointFourierBasis2D((0.0, Float64(L_u_j0)),
            (0.0, Float64(Ly_u_j0)), 4, 6; hbar = Float64(L_u_j0))
        st_u_j064 = CoadjointMaxwellState2D(b_u_j064, ComplexF64.(U_u_j0),
            [Float64(Λ_u_j0)], zeros(4, 6), zeros(4, 6), zeros(4, 6), zeros(4, 6);
            q = Float64(q_u_j0))
        coadjoint_maxwell_step!(
            st_u_j064, CoadjointMaxwellSplitting(2; diamagnetic = false), Float64(dt_u_j0))
        @test isapprox(st_u_j0.Ex_perp, Float32.(st_u_j064.Ex_perp); rtol = 1.0f-4)
        @test isapprox(st_u_j0.Ey_perp, Float32.(st_u_j064.Ey_perp); rtol = 1.0f-4)
    end

    # 8d. _scaled_im_q_div_k underflow guard (abs(q / k) < floatmin(T)) in step_x and step_y
    L_u_qk = T === Float32 ? 1.0f-15 : 1.0e-100
    Λ_u_qk = T === Float32 ? 1.0f4 : 1.0e60
    q_u_qk = T === Float32 ? -1.0f-31 : -1.0e-230
    dt_u_qk = T === Float32 ? 1.0f-16 : 1.0e-102
    b_u_qk = CoadjointFourierBasis2D(
        (zero(T), L_u_qk), (zero(T), L_u_qk), 4, 4; hbar = L_u_qk)
    @test abs(q_u_qk / b_u_qk.kx_d1[2]) < floatmin(T)
    @test abs(q_u_qk / b_u_qk.ky_d1[2]) < floatmin(T)
    U_u_qk = zeros(Complex{T}, 4, 4, 1)
    U_u_qk[1, 1, 1] = sqrt(T(0.75))
    U_u_qk[2, 2, 1] = sqrt(T(0.25))
    st_u_qk = CoadjointMaxwellState2D(
        b_u_qk, U_u_qk, T[Λ_u_qk], Z4, Z4, Z4, Z4; q = q_u_qk)
    coadjoint_maxwell_step!(
        st_u_qk, CoadjointMaxwellSplitting(2; diamagnetic = false), dt_u_qk)
    q_u_qk_ref = T === Float32 ? -1.0f-15 : -1.0e-120
    st_u_qk_ref = CoadjointMaxwellState2D(
        b_u_qk, U_u_qk, T[Λ_u_qk], Z4, Z4, Z4, Z4; q = q_u_qk_ref)
    coadjoint_maxwell_step!(
        st_u_qk_ref, CoadjointMaxwellSplitting(2; diamagnetic = false), dt_u_qk)
    scale_u_qk = BigFloat(q_u_qk) / BigFloat(q_u_qk_ref)
    ex_u_qk_ref = T.(BigFloat.(st_u_qk_ref.Ex_perp) .* scale_u_qk)
    ey_u_qk_ref = T.(BigFloat.(st_u_qk_ref.Ey_perp) .* scale_u_qk)
    @test eltype(st_u_qk.Ex_perp) === T && eltype(st_u_qk.Ey_perp) === T
    @test all(isfinite, st_u_qk.Ex_perp) && all(isfinite, st_u_qk.Ey_perp)
    @test maximum(abs, st_u_qk.Ex_perp) > zero(T) &&
          maximum(abs, st_u_qk.Ey_perp) > zero(T)
    @test isapprox(st_u_qk.Ex_perp, ex_u_qk_ref; rtol = tol_sc)
    @test isapprox(st_u_qk.Ey_perp, ey_u_qk_ref; rtol = tol_sc)
    if T === Float32
        b_u_qk64 = CoadjointFourierBasis2D((0.0, Float64(L_u_qk)),
            (0.0, Float64(L_u_qk)), 4, 4; hbar = Float64(L_u_qk))
        st_u_qk64 = CoadjointMaxwellState2D(b_u_qk64, ComplexF64.(U_u_qk),
            [Float64(Λ_u_qk)], zeros(4, 4), zeros(4, 4), zeros(4, 4), zeros(4, 4);
            q = Float64(q_u_qk))
        coadjoint_maxwell_step!(
            st_u_qk64, CoadjointMaxwellSplitting(2; diamagnetic = false), Float64(dt_u_qk))
        @test isapprox(st_u_qk.Ex_perp, Float32.(st_u_qk64.Ex_perp); rtol = 1.0f-4)
        @test isapprox(st_u_qk.Ey_perp, Float32.(st_u_qk64.Ey_perp); rtol = 1.0f-4)
    end
end
