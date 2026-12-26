function _validate_maxwell_splitting(
        order::Integer, tol::Union{Nothing, Real}, max_iterations::Integer)
    if tol isa Bool
        throw(ArgumentError(
            "CoadjointMaxwellSplitting: tol must be finite and ≥ 0, got $tol"))
    end
    if max_iterations isa Bool
        throw(ArgumentError(
            "CoadjointMaxwellSplitting: max_iterations must lie in " *
            "1:$(typemax(Int32)), got $max_iterations"))
    end
    try
        return _validate_splitting(order, tol, max_iterations)
    catch e
        if e isa ArgumentError
            throw(ArgumentError(replace(
                e.msg, "CoadjointSplitting:" => "CoadjointMaxwellSplitting:"; count = 1)))
        end
        rethrow()
    end
end

@doc raw"""
    CoadjointMaxwellSplitting(; order = 2, diamagnetic = true, tol = nothing, max_iterations = 20)
    CoadjointMaxwellSplitting(order; diamagnetic = true, tol = nothing, max_iterations = 20)

Exact-Lie–Poisson split-step time integrator for [`CoadjointMaxwellState`](@ref) (1D2V),
[`CoadjointMaxwellState2D`](@ref) (2D2V), and [`CoadjointMaxwellState3D`](@ref) (3D3V) in Coulomb
gauge.

For 1D2V [`CoadjointMaxwellState`](@ref), splits the Hamiltonian into three pieces:

```math
\mathcal{H} = \mathcal{H}_{T_1}^{\mathrm{dia}} + \mathcal{H}_V^{\mathrm{dia}} +
\mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}} .
```

For 2D2V [`CoadjointMaxwellState2D`](@ref), splits the Hamiltonian into four Peierls–Coulomb
pieces:

```math
\mathcal{H} = \mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}} + \mathcal{H}_\phi +
\mathcal{H}_x^{\mathrm{dia}} + \mathcal{H}_y^{\mathrm{dia}} .
```

For 3D3V [`CoadjointMaxwellState3D`](@ref), splits the Hamiltonian into five Peierls–Coulomb
pieces:

```math
\mathcal{H} = \mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}} + \mathcal{H}_\phi +
\mathcal{H}_x^{\mathrm{dia}} + \mathcal{H}_y^{\mathrm{dia}} + \mathcal{H}_z^{\mathrm{dia}} .
```

When `diamagnetic = true` (default), the exact Casimir diamagnetic terms
(with ``\omega_p^2 = q^2 \sum \Lambda / L`` in 1D2V, ``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y)``
in 2D2V, and ``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y L_z)`` in 3D3V) are moved into
``\mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}}`` and integrated exactly by trigonometric rotation.
This removes the light-speed CFL limit of the free waves and the plasma-frequency step limit of the
spatially uniform (``k = 0``) plasma oscillation. In 2D2V and 3D3V, non-uniform modes keep a step
limit: their plasma response stays split between the potential and kinetic substeps. In 1D2V with
``\omega_p \ne 0``, the substep between the two halves of ``\Phi_{\mathrm{EM}}`` is one implicit
plasma substep ``P``: the Cayley transform of the kinetic and potential Hamiltonian at frozen
``\bar A_1`` and ``A_2``, with the potential of the mean of the old and new density. The exact
transform is unitary in the metric of the basis; the computed one is unitary up to the error of its
Krylov solves. Each solve of ``S \hat u = b`` ends at a residual ≤ `16 eps(T)` ``\|b\|``,
independent of `tol`, so the relative error of ``\hat u`` is of the order of `16 eps(T)`
``\|b\| / \|\hat u\|``. While that ratio is of order one, the step keeps the orthonormality to
rounding. The ratio grows with the step and with the potentials, and the loss of orthonormality
then exceeds rounding: at ``\omega_p \Delta t = 5.16`` on a perturbed state it reaches ``10^4``
after 15 steps, with a loss of up to 1747 `eps(T)` in `Float32` (K321 of `KNOWN_ISSUES.md`). The
linearisation of ``P`` about a uniform plasma has unit-modulus eigenvalues for every step, and the
longitudinal plasma response sets no stability step limit on either 1D basis up to the tested
``\omega_p \Delta t = 3.5``. A Picard iteration with Anderson acceleration solves for that
potential, with tolerance `tol` and budget `max_iterations`; it converges only up to a step that
depends on the state, and beyond that step the step throws `ErrorException` and rolls back.
Each Picard iterate solves the Cayley system matrix-free, by the GMRES of GeometricSolvers with
restart ``\min(N, 64)``, right-preconditioned by its kinetic diagonal, with operators applied by
FFT, so the workspace grows as ``O(N R)``. `tol` sets only the Picard iteration. Each solve has a
budget of 600 Arnoldi products; above ``N = 64`` the GMRES restarts and can stall, and the step
then also throws `ErrorException` and rolls back.

The transverse waves keep a stability step limit in 1D2V with `diamagnetic = true`, because
``\Phi_{\mathrm{EM}}`` and ``P`` are split. On [`CoadjointFourierBasis`](@ref),
``\Phi_{\mathrm{EM}}`` turns the mode ``k`` by ``\theta_k = \Delta t \sqrt{k^2 + \omega_p^2}``; on
[`CoadjointSplineBasis`](@ref), it uses the discrete spline dispersion frequency
``\omega_{\mathrm{em}, m} = \sqrt{K_{\mathrm{eig}, m} / M_{\mathrm{eig}, m}}`` in place of
``|k|``, which exceeds ``|k|`` near the grid limit (for degree-1 splines, up to
``\sqrt{12} / h_x`` rather than ``\pi / h_x``). ``P`` turns the density response of an occupied
orbital mode by a Cayley phase ``\varphi_k < \pi``. The slices with ``p_2 \ne 0`` couple them, and
near ``\theta_k + \varphi_k = 2\pi`` the wave grows without bound, also about a stable uniform
plasma. Each ``k`` has bands of unstable steps. On the 64-mode [`CoadjointFourierBasis`](@ref) for
``L = 4\pi``, `hbar = coadjoint_hbar(L, 4, 4)`, ``\omega_p = 1.32``, thermal velocities 0.9 and 1.1
and `order = 2`, the growth per step is at most 1.09 for ``\omega_p \Delta t < 2.7``, 1.24 at 3.0
and 1.93 at 5.16. No growing mode was found across ``k = 1, \dots, 31`` on that Fourier basis where
``\theta_k \le \pi``, so ``\Delta t \sqrt{k_{\max}^2 + \omega_p^2} \le \pi`` over all modes of the
Fourier basis avoids these bands; this bound is measured on [`CoadjointFourierBasis`](@ref), not
proved, and no corresponding band scan was run for [`CoadjointSplineBasis`](@ref) (which shows the
same low-mode growth in seed runs, while its high-mode phases follow ``\omega_{\mathrm{em}, m}``).
At `order = 4` a seed on the same plasma grows by 1.04 per step at ``\omega_p \Delta t = 2.25`` and
by 1.12 at 2.5 on both bases; no bound was determined for that order. At `order = 2` the energy of
a perturbed state of that plasma stays within 12 % over 30 steps at ``\omega_p \Delta t = 2.58``
(in a stable gap between the ``k = 3`` and ``k = 2`` bands) and grows by a factor of
``7 \cdot 10^4`` in 15 steps at 5.16 (K322 of `KNOWN_ISSUES.md`).

The implicit plasma substep removes the longitudinal plasma *stability* limit and adds a kinetic
*accuracy* condition. Its Cayley transform reproduces the exact kinetic phase of an occupied
Fourier mode ``m`` only while ``|\tau_{\mathrm{sub}}| (\lambda_m - \lambda_{\min}) \le \pi/2``, with
``\lambda_m = (v_m - q \bar A_1)^2 / (2\hbar)`` at the frozen ``\bar A_1`` of that substep and the
mode velocity ``v_m = \hbar k_m`` on [`CoadjointFourierBasis`](@ref). A step is exact in its
kinetic phase when ``|\Delta t| \, w \, (\lambda_{\max} - \lambda_{\min}) \le \pi/2`` holds at each
of its plasma substeps, with ``\lambda_{\max}`` the largest ``\lambda_m`` over the occupied modes,
``\lambda_{\min}`` the smallest over all modes, ``w = 1`` for `order = 2` and
``w = 2^{1/3}/(2 - 2^{1/3}) \approx 1.70`` for `order = 4`. The half of ``\Phi_{\mathrm{EM}}``
before a plasma substep can move ``\bar A_1``, so the frequencies at the start of the step do not
settle the condition. Beyond it an occupied mode gets an ``O(1)`` phase error, and the step can
err far more than `diamagnetic = false`, even at small ``\omega_p \Delta t``. At ``\omega_p = 0``
the step takes the exact explicit split, so the result jumps as ``\omega_p \to 0``. On smooth
perturbed states in the asymptotic regime with ``\omega_p \ne 0``, `diamagnetic = true` carries a
larger splitting error than `diamagnetic = false` on both the Fourier and spline bases, and at
order 4 the gap widens at larger steps.

Setting `diamagnetic = false` keeps the vacuum electromagnetic rotation in
``\mathcal{H}_{\mathrm{EM}}`` and the explicit split ``P = \Phi_V(\tau/2) \circ \Phi_{T_1}(\tau)
\circ \Phi_V(\tau/2)``, which keeps the plasma-frequency step limit; a 1D2V state with
``\omega_p = 0`` takes the explicit split too.

Supports `order = 2` (symmetric Strang splitting
``S_2(\tau) = \Phi_{\mathrm{EM}}(\tau/2) \circ P(\tau) \circ \Phi_{\mathrm{EM}}(\tau/2)``
in 1D2V,
``S_2(\tau) = \Phi_{\mathrm{EM}}(\tau/2) \circ \Phi_\phi(\tau/2) \circ \Phi_x(\tau/2) \circ \Phi_y(\tau) \circ \Phi_x(\tau/2) \circ \Phi_\phi(\tau/2) \circ \Phi_{\mathrm{EM}}(\tau/2)``
in 2D2V, and
``S_2(\tau) = \Phi_{\mathrm{EM}}(\tau/2) \circ \Phi_\phi(\tau/2) \circ \Phi_x(\tau/2) \circ \Phi_y(\tau/2) \circ \Phi_z(\tau) \circ \Phi_y(\tau/2) \circ \Phi_x(\tau/2) \circ \Phi_\phi(\tau/2) \circ \Phi_{\mathrm{EM}}(\tau/2)``
in 3D3V) and `order = 4` (symmetric Yoshida triple-jump composition
``S_2(w_1 \tau) \circ S_2(w_0 \tau) \circ S_2(w_1 \tau)``).

On [`CoadjointSplineBasis`](@ref), ``\Phi_V`` is a midpoint Padé-[2/2] approximation, not exact.
Its Picard iteration, and that of the 1D2V implicit plasma substep, use tolerance `tol` (default
`nothing`, resolving to `64 * eps(T)` in `T = eltype(st)`) and budget `max_iterations`. Throws
`ArgumentError` unless `order ∈ (2, 4)`, `tol === nothing` or finite non-`Bool` `tol ≥ 0`, and
non-`Bool` `1 ≤ max_iterations ≤ typemax(Int32)`.
"""
struct CoadjointMaxwellSplitting{TT <: Union{Nothing, Real}}
    order::Int
    diamagnetic::Bool
    tol::TT
    max_iterations::Int

    function CoadjointMaxwellSplitting(order::Integer, diamagnetic::Bool, tol::TT,
            max_iterations::Integer) where {TT <: Union{Nothing, Real}}
        ord, max_it = _validate_maxwell_splitting(order, tol, max_iterations)
        return new{TT}(ord, diamagnetic, tol, max_it)
    end
end

function CoadjointMaxwellSplitting(; order::Integer = 2, diamagnetic::Bool = true,
        tol::Union{Nothing, Real} = nothing, max_iterations::Integer = 20)
    return CoadjointMaxwellSplitting(order, diamagnetic, tol, max_iterations)
end

function CoadjointMaxwellSplitting(order::Integer; diamagnetic::Bool = true,
        tol::Union{Nothing, Real} = nothing, max_iterations::Integer = 20)
    return CoadjointMaxwellSplitting(order, diamagnetic, tol, max_iterations)
end

# The right preconditioner D = diag(eph) of the GMRES solve of the implicit Cayley system: it
# holds the `eph` vector of the implicit buffers, so it follows each update of the coefficients.
struct _MaxwellEphPreconditioner{T <: AbstractFloat}
    eph::Vector{Complex{T}}
end

# Buffers of the implicit plasma substep of `diamagnetic = true`: Fourier coefficients of the
# orbitals at the start (`Uhat0`) and of the candidate (`Uhat1`), the candidate in position or
# spline-coefficient space (`U1`), the coefficients `eph` and `cfac` of the Cayley system, the
# potentials of the Picard iteration with their Anderson buffers, and the buffers of the Krylov
# solve of `_maxwell_krylov_solve!`: the potential `Vd` on the Fourier grid, the work vectors, the
# last solution `kX` of each column, the `diag(eph)` preconditioner `kP`, and the workspace `kws`
# of `GeometricSolvers.gmres_solve!`, whose Arnoldi basis is N × (m + 1) for the restart
# m = min(N, 64). The mutable fields hold the budget of Arnoldi products per solve and four
# counters over all solves: the total and the largest Arnoldi product count of a solve, the
# number of solves that the floor rule ended, and the largest accepted true relative residual.
mutable struct _MaxwellImplicitBuffers{T <: AbstractFloat, W}
    const Uhat0::Matrix{Complex{T}}
    const Uhat1::Matrix{Complex{T}}
    const U1::Matrix{Complex{T}}
    const eph::Vector{Complex{T}}
    const cfac::Vector{T}
    const gain::Vector{T}
    const λ::Vector{T}
    const ϕ0::Vector{T}
    const ϕ1::Vector{T}
    const ϕbar::Vector{T}
    const ϕres::Vector{T}
    const J2_0::Vector{T}
    const J2_1::Vector{T}
    const aa_dF::Matrix{T}
    const aa_dG::Matrix{T}
    const aa_Q::Matrix{T}
    const aa_R::Matrix{T}
    const aa_γ::Vector{T}
    const aa_f::Vector{T}
    const aa_g::Vector{T}
    const aa_f_prev::Vector{T}
    const aa_g_prev::Vector{T}
    const Vd::Vector{T}
    const kt::Vector{Complex{T}}
    const kz::Vector{Complex{T}}
    const kz2::Vector{Complex{T}}
    const kzh::Vector{Complex{T}}
    const kb::Vector{Complex{T}}
    const kr::Vector{Complex{T}}
    const kX::Matrix{Complex{T}}
    const kP::_MaxwellEphPreconditioner{T}
    const kws::W
    krylov_budget::Int
    krylov_total_products::Int
    krylov_max_products::Int
    krylov_floor_solves::Int
    krylov_max_relres::T
end

# Depth (number of stored differences) of the Anderson acceleration of the Picard iteration.
const _MAXWELL_ANDERSON_DEPTH = 8

# Largest restart length of the GMRES solve of the implicit Cayley system, and its budget of
# Arnoldi products per solve.
const _MAXWELL_KRYLOV_RESTART = 64
const _MAXWELL_KRYLOV_BUDGET = 600

# z = D⁻¹ v for the preconditioner D = diag(eph).
function GeometricSolvers.apply_preconditioner!(
        z, P::_MaxwellEphPreconditioner, v)
    eph = P.eph
    @inbounds for m in eachindex(z, v, eph)
        z[m] = v[m] / eph[m]
    end
    return z
end

function _build_maxwell_implicit_buffers(
        ::Type{T}, N::Int, R_tot::Int) where {T <: AbstractFloat}
    m = min(N, _MAXWELL_ANDERSON_DEPTH)
    k = min(N, _MAXWELL_KRYLOV_RESTART)
    cv() = zeros(Complex{T}, N)
    eph = cv()
    P = _MaxwellEphPreconditioner{T}(eph)
    kws = GeometricSolvers.init_gmres_workspace(
        GeometricSolvers.GMRES(; maxiter = _MAXWELL_KRYLOV_BUDGET, restart = k, mgs = true,
            preconditioner = P), cv())
    return _MaxwellImplicitBuffers{T, typeof(kws)}(
        zeros(Complex{T}, N, R_tot), zeros(Complex{T}, N, R_tot), zeros(Complex{T}, N, R_tot),
        eph, zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N),
        zeros(T, N), zeros(T, N), zeros(T, N),
        zeros(T, N, m), zeros(T, N, m), zeros(T, N, m), zeros(T, m, m), zeros(T, m),
        zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N),
        zeros(T, N), cv(), cv(), cv(), cv(), cv(), cv(), zeros(Complex{T}, N, R_tot),
        P, kws, _MAXWELL_KRYLOV_BUDGET, 0, 0, 0, zero(T))
end

# One Anderson-accelerated update of x from the preconditioned residual f = imp.aa_f at
# iteration `it`: stores the differences of f and of g = x + f in circular buffers of depth m,
# solves min ‖f - ΔF γ‖ by modified Gram–Schmidt, dropping each column whose orthogonal part
# falls below √eps(T) of its norm, and sets x = g - ΔG γ.
function _maxwell_anderson_update!(x::Vector{T}, imp::_MaxwellImplicitBuffers{T},
        it::Int) where {T <: AbstractFloat}
    f = imp.aa_f
    g = imp.aa_g
    dF = imp.aa_dF
    dG = imp.aa_dG
    Q = imp.aa_Q
    R = imp.aa_R
    γ = imp.aa_γ
    N, m = size(dF)
    @inbounds for i in 1:N
        g[i] = x[i] + f[i]
    end
    if it > 1
        col = mod(it - 2, m) + 1
        @inbounds for i in 1:N
            dF[i, col] = f[i] - imp.aa_f_prev[i]
            dG[i, col] = g[i] - imp.aa_g_prev[i]
        end
    end
    copyto!(imp.aa_f_prev, f)
    copyto!(imp.aa_g_prev, g)
    n_cols = min(it - 1, m)
    copyto!(x, g)
    iszero(n_cols) && return x

    δ = sqrt(eps(T))
    @inbounds for j in 1:n_cols
        nrm0 = zero(T)
        for i in 1:N
            Q[i, j] = dF[i, j]
            nrm0 += dF[i, j] * dF[i, j]
        end
        nrm0 = sqrt(nrm0)
        for k in 1:(j - 1)
            rkj = zero(T)
            for i in 1:N
                rkj += Q[i, k] * Q[i, j]
            end
            R[k, j] = rkj
            for i in 1:N
                Q[i, j] -= rkj * Q[i, k]
            end
        end
        nrm = zero(T)
        for i in 1:N
            nrm += Q[i, j] * Q[i, j]
        end
        nrm = sqrt(nrm)
        if nrm > δ * nrm0 && nrm > zero(T)
            R[j, j] = nrm
            for i in 1:N
                Q[i, j] /= nrm
            end
        else
            R[j, j] = zero(T)
            for i in 1:N
                Q[i, j] = zero(T)
            end
        end
    end
    @inbounds for j in 1:n_cols
        s = zero(T)
        for i in 1:N
            s += Q[i, j] * f[i]
        end
        γ[j] = s
    end
    @inbounds for j in n_cols:-1:1
        if iszero(R[j, j])
            γ[j] = zero(T)
        else
            s = γ[j]
            for k in (j + 1):n_cols
                s -= R[j, k] * γ[k]
            end
            γ[j] = s / R[j, j]
        end
    end
    @inbounds for j in 1:n_cols
        γj = γ[j]
        iszero(γj) && continue
        for i in 1:N
            x[i] -= γj * dG[i, j]
        end
    end
    return x
end

struct _MaxwellFourierWorkspaceData{T <: AbstractFloat, PFU, PBU, PF1, PB1, IB}
    ω_em::Vector{T}
    ϕ::Vector{T}
    J2::Vector{T}
    buf1_c::Vector{Complex{T}}
    buf2_c::Vector{Complex{T}}
    hat1::Vector{Complex{T}}
    hat2::Vector{Complex{T}}
    U_backup::Matrix{Complex{T}}
    A2_backup::Vector{T}
    E2_backup::Vector{T}
    plan_fft_U::PFU
    plan_ifft_U::PBU
    plan_fft_1d::PF1
    plan_ifft_1d::PB1
    imp::IB
end

struct _MaxwellSplineWorkspaceData{T <: AbstractFloat, PFU, PBU, PF1, PB1, IB}
    D_imag::Vector{T}
    ω_em::Vector{T}
    Ψ_q::Matrix{Complex{T}}
    A2_q::Vector{T}
    w_n::Vector{T}
    w_j2::Vector{T}
    j2_n::Vector{T}
    b_load::Vector{T}
    ϕ_n::Vector{T}
    ϕ_next::Vector{T}
    ϕ_bar::Vector{T}
    ϕ_prev::Vector{T}
    ϕ_q::Vector{T}
    V_q::Vector{T}
    buf1_c::Vector{Complex{T}}
    buf2_c::Vector{Complex{T}}
    hat1::Vector{Complex{T}}
    hat2::Vector{Complex{T}}
    U_backup::Matrix{Complex{T}}
    A2_backup::Vector{T}
    E2_backup::Vector{T}
    C_next::Matrix{Complex{T}}
    C_tmp::Matrix{Complex{T}}
    q_nz_ptr::Vector{Int}
    q_nz_idx::Vector{Int}
    q_nz_wt::Vector{T}
    V_nz::Vector{T}
    A1::SparseMatrixCSC{Complex{T}, Int}
    A2::SparseMatrixCSC{Complex{T}, Int}
    B1::SparseMatrixCSC{Complex{T}, Int}
    B2::SparseMatrixCSC{Complex{T}, Int}
    F1::CyclicBandedLU{Complex{T}}
    F2::CyclicBandedLU{Complex{T}}
    plan_fft_U::PFU
    plan_ifft_U::PBU
    plan_fft_1d::PF1
    plan_ifft_1d::PB1
    imp::IB
end

function _build_maxwell_backup_and_plans(
        ::Type{T}, N::Int, R_tot::Int,
        buf1_c::Vector{Complex{T}}, hat1::Vector{Complex{T}}) where {T <: AbstractFloat}
    U_backup = Matrix{Complex{T}}(undef, N, R_tot)
    A2_backup = Vector{T}(undef, N)
    E2_backup = Vector{T}(undef, N)
    U_plan = zeros(Complex{T}, N, R_tot)
    plan_fft_U = plan_fft!(U_plan, 1)
    plan_ifft_U = plan_ifft!(U_plan, 1)
    plan_fft_1d = plan_fft(buf1_c)
    plan_ifft_1d = plan_ifft(hat1)
    return U_backup, A2_backup, E2_backup,
    plan_fft_U, plan_ifft_U, plan_fft_1d, plan_ifft_1d
end

function _build_maxwell_implicit_buffers_if(implicit::Bool,
        ::Type{T}, N::Int, R_tot::Int) where {T <: AbstractFloat}
    return implicit ? _build_maxwell_implicit_buffers(T, N, R_tot) : nothing
end

function _build_maxwell_workspace_data(
        basis::CoadjointFourierBasis{T}, R_tot::Int, ::Int, implicit::Bool) where {T}
    N = basis.N
    ω_em = abs.(basis.k)
    ϕ = Vector{T}(undef, N)
    J2 = Vector{T}(undef, N)
    buf1_c = zeros(Complex{T}, N)
    buf2_c = zeros(Complex{T}, N)
    hat1 = zeros(Complex{T}, N)
    hat2 = zeros(Complex{T}, N)
    U_backup, A2_backup, E2_backup,
    plan_fft_U, plan_ifft_U, plan_fft_1d, plan_ifft_1d = _build_maxwell_backup_and_plans(
        T, N, R_tot, buf1_c, hat1)
    return _MaxwellFourierWorkspaceData(
        ω_em, ϕ, J2, buf1_c, buf2_c, hat1, hat2,
        U_backup, A2_backup, E2_backup,
        plan_fft_U, plan_ifft_U, plan_fft_1d, plan_ifft_1d,
        _build_maxwell_implicit_buffers_if(implicit, T, N, R_tot))
end

function _build_maxwell_workspace_data(
        basis::CoadjointSplineBasis{T}, R_tot::Int, r_max::Int, implicit::Bool) where {T}
    N = basis.N
    Nq = length(basis.xq)
    M = basis.M
    nnz_M = length(nonzeros(M))

    D_imag = Vector{T}(imag.(fft(Vector{T}(basis.D[:, 1]))))
    D_imag[1] = zero(T)
    ω_em = T[m == 1 ? zero(T) :
             sqrt(max(zero(T), basis.K_eig[m])) / sqrt(basis.M_eig[m])
             for m in 1:N]

    Ψ_q = Matrix{Complex{T}}(undef, Nq, R_tot)
    A2_q = Vector{T}(undef, Nq)
    w_n = Vector{T}(undef, Nq)
    w_j2 = Vector{T}(undef, Nq)
    j2_n = Vector{T}(undef, Nq)
    b_load = Vector{T}(undef, N)
    ϕ_n = Vector{T}(undef, N)
    ϕ_next = Vector{T}(undef, N)
    ϕ_bar = Vector{T}(undef, N)
    ϕ_prev = Vector{T}(undef, N)
    ϕ_q = Vector{T}(undef, Nq)
    V_q = Vector{T}(undef, Nq)
    buf1_c = zeros(Complex{T}, N)
    buf2_c = zeros(Complex{T}, N)
    hat1 = zeros(Complex{T}, N)
    hat2 = zeros(Complex{T}, N)

    U_backup, A2_backup, E2_backup,
    plan_fft_U, plan_ifft_U, plan_fft_1d, plan_ifft_1d = _build_maxwell_backup_and_plans(
        T, N, R_tot, buf1_c, hat1)
    C_next = Matrix{Complex{T}}(undef, N, R_tot)
    C_tmp = Matrix{Complex{T}}(undef, N, r_max)

    q_nz_ptr, q_nz_idx, q_nz_wt = _build_spline_potential_table(basis)
    V_nz = zeros(T, nnz_M)

    A1 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), Complex{T}.(nonzeros(M)))
    A2 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), Complex{T}.(nonzeros(M)))
    B1 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), zeros(Complex{T}, nnz_M))
    B2 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), zeros(Complex{T}, nnz_M))
    F1 = CyclicBandedLU(A1)
    F2 = CyclicBandedLU(A2)

    return _MaxwellSplineWorkspaceData(
        D_imag, ω_em, Ψ_q, A2_q, w_n, w_j2, j2_n, b_load,
        ϕ_n, ϕ_next, ϕ_bar, ϕ_prev, ϕ_q, V_q,
        buf1_c, buf2_c, hat1, hat2,
        U_backup, A2_backup, E2_backup, C_next, C_tmp,
        q_nz_ptr, q_nz_idx, q_nz_wt, V_nz, A1, A2, B1, B2, F1, F2,
        plan_fft_U, plan_ifft_U, plan_fft_1d, plan_ifft_1d,
        _build_maxwell_implicit_buffers_if(implicit, T, N, R_tot))
end

function _check_maxwell_state_shapes(
        st::CoadjointMaxwellState, context::AbstractString)
    _check_maxwell_shape(st, context)
    Np2 = length(st.p2_nodes)
    length(st.p2_weights) == Np2 || throw(DimensionMismatch(
        "$context: st.p2_weights has length $(length(st.p2_weights)), expected $Np2"))
    length(st.slice_ranges) == Np2 || throw(DimensionMismatch(
        "$context: st.slice_ranges has length $(length(st.slice_ranges)), expected $Np2"))
    return nothing
end

@doc raw"""
    CoadjointMaxwellWorkspace(st::CoadjointMaxwellState; implicit = true)
    CoadjointMaxwellWorkspace(st::CoadjointMaxwellState2D)
    CoadjointMaxwellWorkspace(st::CoadjointMaxwellState3D)
    CoadjointMaxwellWorkspace(basis::CoadjointFourierBasis3D{T}, rank::Integer; q = -one(T), B0 = zero(T))

Preallocated workspace for [`coadjoint_maxwell_step!`](@ref) matching the spatial basis, charge
`q`, external magnetic field `B0`, and orbital dimensions of `st` (plus canonical ``p_2`` quadrature `(p2_nodes, p2_weights)`
and `slice_ranges` for 1D2V [`CoadjointMaxwellState`](@ref)).

Stores all field/orbital scratch buffers, batched FFTW plans, and 1D2V rollback backups
(`U_backup`, `A2_backup`, `E2_backup`). On [`CoadjointSplineBasis`](@ref), also precomputes
the circulant derivative eigenvalues `D_imag`, bare electromagnetic dispersion frequencies `ω_em`,
sparse potential assembly quadrature tables, Padé-[2/2] sparse matrices (`A1`, `A2`, `B1`, `B2`)
sharing `basis.M`'s sparsity pattern, and two reusable `SimpleSplines.CyclicBandedLU`
factorisations in `Complex{T}`.

For 1D2V, `implicit = true` (default) also allocates the buffers of the implicit plasma substep of
`CoadjointMaxwellSplitting(; diamagnetic = true)`, among them the ``N \times (\min(N, 64) + 1)``
complex Arnoldi basis of its Krylov solve; above ``N = 64`` their size grows linearly in ``N`` at
fixed rank. A workspace built with `implicit = false` holds none of them and serves only
`diamagnetic = false`; a `diamagnetic = true` step on it throws `ArgumentError` before any write.
"""
struct CoadjointMaxwellWorkspace{T <: AbstractFloat,
    BT <: Union{
        AbstractCoadjointBasis{T}, AbstractCoadjointBasis2D{T}, AbstractCoadjointBasis3D{T}},
    DT}
    basis::BT
    q::T
    p2_nodes::Vector{T}
    p2_weights::Vector{T}
    slice_ranges::Vector{UnitRange{Int}}
    n_cols::Int
    data::DT

    function CoadjointMaxwellWorkspace(
            st::CoadjointMaxwellState{
                T, BT}; implicit::Bool = true) where {
            T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}}
        _check_maxwell_state_shapes(st, "CoadjointMaxwellWorkspace")
        R_tot = size(st.U, 2)
        r_max = maximum(length, st.slice_ranges)
        data = _build_maxwell_workspace_data(st.basis, R_tot, r_max, implicit)
        return new{T, BT, typeof(data)}(
            st.basis, st.q, copy(st.p2_nodes), copy(st.p2_weights),
            copy(st.slice_ranges), R_tot, data)
    end

    function CoadjointMaxwellWorkspace(basis::BT, q::T, n_cols::Int,
            data::DT) where {T <: AbstractFloat,
            BT <: Union{AbstractCoadjointBasis2D{T}, AbstractCoadjointBasis3D{T}}, DT}
        return new{T, BT, DT}(
            basis, q, T[], T[], UnitRange{Int}[], n_cols, data)
    end
end

function _check_maxwell_workspace(st::CoadjointMaxwellState{TS},
        ws::CoadjointMaxwellWorkspace{TW},
        context::AbstractString = "coadjoint_maxwell_step!") where {TS, TW}
    _check_maxwell_state_shapes(st, context)
    if !(ws.basis isa AbstractCoadjointBasis) ||
       (st.basis isa CoadjointFourierBasis) != (ws.basis isa CoadjointFourierBasis)
        throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "state basis kind ($(nameof(typeof(st.basis))))"))
    end
    TS === TW || throw(ArgumentError(
        "$context: workspace element type $TW does not match state element type $TS"))
    length(ws.basis) == length(st.basis) || throw(ArgumentError(
        "$context: workspace basis length $(length(ws.basis)) does not match " *
        "state basis length $(length(st.basis))"))
    ws.basis.domain == st.basis.domain || throw(ArgumentError(
        "$context: workspace domain $(ws.basis.domain) does not match " *
        "state domain $(st.basis.domain)"))
    ws.basis.hbar == st.basis.hbar || throw(ArgumentError(
        "$context: workspace hbar $(ws.basis.hbar) does not match " *
        "state hbar $(st.basis.hbar)"))
    if st.basis isa CoadjointSplineBasis && ws.basis isa CoadjointSplineBasis
        degree(ws.basis.xbasis) == degree(st.basis.xbasis) || throw(ArgumentError(
            "$context: workspace spline degree $(degree(ws.basis.xbasis)) does not match " *
            "state spline degree $(degree(st.basis.xbasis))"))
    end
    ws.q == st.q || throw(ArgumentError(
        "$context: workspace charge q = $(ws.q) does not match state charge q = $(st.q)"))
    ws.p2_nodes == st.p2_nodes || throw(ArgumentError(
        "$context: workspace p2_nodes do not match state p2_nodes"))
    ws.p2_weights == st.p2_weights || throw(ArgumentError(
        "$context: workspace p2_weights do not match state p2_weights"))
    ws.n_cols == size(st.U, 2) || throw(ArgumentError(
        "$context: workspace column count $(ws.n_cols) does not match state column count $(size(st.U, 2))"))
    ws.slice_ranges == st.slice_ranges || throw(ArgumentError(
        "$context: workspace slice_ranges do not match state slice_ranges"))
    return nothing
end

function _check_maxwell_implicit_buffers(method::CoadjointMaxwellSplitting,
        ws::CoadjointMaxwellWorkspace, context::AbstractString)
    if method.diamagnetic && ws.data.imp === nothing
        throw(ArgumentError(
            "$context: diamagnetic = true needs a workspace with the implicit buffers; " *
            "build it with CoadjointMaxwellWorkspace(st; implicit = true)"))
    end
    return nothing
end

function _resolve_coadjoint_tol(
        ::Nothing, ::Type{T}, ::AbstractString) where {T <: AbstractFloat}
    return _resolve_coadjoint_tol(nothing, T)
end

function _resolve_coadjoint_tol(
        tol::Real, ::Type{T}, context::AbstractString) where {T <: AbstractFloat}
    tol_T = convert(T, tol)
    (isfinite(tol_T) && tol_T >= zero(T)) || throw(ArgumentError(
        "$context: tol must convert to a finite non-negative $T, " *
        "got $tol (converted to $tol_T)"))
    return tol_T
end

function _check_maxwell_state_finite(
        st::CoadjointMaxwellState{T}, context::AbstractString) where {T}
    all(isfinite, st.U) || throw(ArgumentError(
        "$context: st.U contains non-finite entries"))
    all(isfinite, st.Λ) || throw(ArgumentError(
        "$context: st.Λ contains non-finite entries"))
    all(>=(zero(T)), st.Λ) || throw(ArgumentError(
        "$context: st.Λ entries must be non-negative"))
    isfinite(st.A1_bar) || throw(ArgumentError(
        "$context: st.A1_bar is not finite"))
    isfinite(st.E1_bar) || throw(ArgumentError(
        "$context: st.E1_bar is not finite"))
    all(isfinite, st.A2) || throw(ArgumentError(
        "$context: st.A2 contains non-finite entries"))
    all(isfinite, st.E2) || throw(ArgumentError(
        "$context: st.E2 contains non-finite entries"))
    return nothing
end

@noinline function _throw_maxwell_overflow(kind::AbstractString, ::Type{T}) where {T}
    throw(ErrorException("coadjoint_maxwell_step!: $kind overflowed in $T"))
end

function _maxwell_plasma_freq(st::CoadjointMaxwellState{T}) where {T <: AbstractFloat}
    mass_Λ = zero(T)
    @inbounds for lc in st.Λ
        mass_Λ += lc
    end
    iszero(mass_Λ) && return zero(T), zero(T)
    ωp2 = ((st.q * st.q) * mass_Λ) / st.basis.L
    isfinite(ωp2) || _throw_maxwell_overflow("plasma frequency squared", T)
    return ωp2, sqrt(ωp2)
end

# Exact electromagnetic rotation Φ_EM(τ) for (A1_bar, E1_bar) and (A2, E2) on Fourier and Spline.
function _maxwell_step_EM!(st::CoadjointMaxwellState{T},
        data::Union{_MaxwellFourierWorkspaceData{T}, _MaxwellSplineWorkspaceData{T}},
        τ_sub::T, ωp::T, diamagnetic::Bool) where {T <: AbstractFloat}
    # Uniform longitudinal pair (A1_bar, E1_bar)
    a1_old = st.A1_bar
    e1_old = st.E1_bar
    if diamagnetic && !iszero(ωp)
        θ1 = ωp * τ_sub
        isfinite(θ1) || _throw_maxwell_overflow("EM longitudinal phase", T)
        s1, c1 = sincos(θ1)
        a1_new = c1 * a1_old - (s1 / ωp) * e1_old
        e1_new = c1 * e1_old + (ωp * s1) * a1_old
    else
        a1_new = a1_old - τ_sub * e1_old
        e1_new = e1_old
    end
    isfinite(a1_new) && isfinite(e1_new) ||
        _throw_maxwell_overflow("EM longitudinal update", T)
    st.A1_bar = a1_new
    st.E1_bar = e1_new

    # Transverse wave pair (A2, E2) in Fourier modes
    A2 = st.A2
    E2 = st.E2
    N = length(A2)
    buf1_c = data.buf1_c
    buf2_c = data.buf2_c
    hat1 = data.hat1
    hat2 = data.hat2
    ω_em = data.ω_em

    @inbounds for j in 1:N
        buf1_c[j] = Complex{T}(A2[j])
        buf2_c[j] = Complex{T}(E2[j])
    end
    mul!(hat1, data.plan_fft_1d, buf1_c)
    mul!(hat2, data.plan_fft_1d, buf2_c)

    @inbounds for m in 1:N
        ω_base = ω_em[m]
        ω = diamagnetic ? hypot(ω_base, ωp) : ω_base
        a_old = hat1[m]
        e_old = hat2[m]
        if iszero(ω)
            hat1[m] = a_old - τ_sub * e_old
            hat2[m] = e_old
        else
            θ = ω * τ_sub
            s, c = sincos(θ)
            hat1[m] = c * a_old - (s / ω) * e_old
            hat2[m] = c * e_old + (ω * s) * a_old
        end
    end

    mul!(buf1_c, data.plan_ifft_1d, hat1)
    mul!(buf2_c, data.plan_ifft_1d, hat2)
    @inbounds for j in 1:N
        A2[j] = real(buf1_c[j])
        E2[j] = real(buf2_c[j])
    end
    return nothing
end

# Exact Fourier potential and transverse-current kick Φ_V(τ). When `reuse_potential` is true,
# reuses `data.ϕ` from the preceding phase kick while recomputing `J2` against the current `st.A2`.
function _maxwell_fourier_step_V!(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        data::_MaxwellFourierWorkspaceData{T}, τ_sub::T,
        reuse_potential::Bool = false) where {T <: AbstractFloat}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    p2_col = st.p2_col
    p2_nodes = st.p2_nodes
    slice_ranges = st.slice_ranges
    A2 = st.A2
    E2 = st.E2
    q = st.q
    N, R_tot = size(U)

    ϕ = data.ϕ
    J2 = data.J2
    inv_hx = inv(basis.hx)
    q_inv_hx = q * inv_hx

    if reuse_potential
        @inbounds for j in 1:N
            qA2j = q * A2[j]
            sj = zero(T)
            for c in 1:R_tot
                sj += (Λ[c] * abs2(U[j, c])) * (p2_col[c] - qA2j)
            end
            J2[j] = q_inv_hx * sj
        end
    else
        buf1_c = data.buf1_c
        hat1 = data.hat1
        hat2 = data.hat2
        @inbounds for j in 1:N
            qA2j = q * A2[j]
            sn = zero(T)
            sj = zero(T)
            for c in 1:R_tot
                w_jc = Λ[c] * abs2(U[j, c])
                sn += w_jc
                sj += w_jc * (p2_col[c] - qA2j)
            end
            nj = sn * inv_hx
            J2[j] = q_inv_hx * sj
            buf1_c[j] = Complex{T}(nj)
        end

        mul!(hat1, data.plan_fft_1d, buf1_c)
        G_hat = basis.G_hat
        @inbounds for m in 1:N
            hat2[m] = (q * hat1[m]) * G_hat[m]
        end
        mul!(buf1_c, data.plan_ifft_1d, hat2)
        @inbounds for j in 1:N
            ϕ[j] = real(buf1_c[j])
        end
    end

    @inbounds for j in 1:N
        E2[j] -= τ_sub * J2[j]
    end

    hbar = basis.hbar
    @inbounds for (l, rng) in enumerate(slice_ranges)
        p2l = p2_nodes[l]
        for j in 1:N
            v2 = p2l - q * A2[j]
            V_jl = q * ϕ[j] + (v2 * T(0.5)) * v2
            iszero(V_jl) && continue
            θ = -(τ_sub * V_jl) / hbar
            p = cis(θ)
            for c in rng
                U[j, c] *= p
            end
        end
    end
    return nothing
end

# Exact Fourier longitudinal kinetic drift and E1_bar update Φ_T1(τ).
function _maxwell_fourier_step_T1!(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        data::_MaxwellFourierWorkspaceData{T}, τ_sub::T) where {T <: AbstractFloat}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    N, R_tot = size(U)

    mul!(U, data.plan_fft_U, U)
    v = basis.v
    qA1 = q * st.A1_bar
    hbar = basis.hbar
    invN = inv(T(N))
    P_kin_x = zero(T)

    @inbounds for m in 1:N
        vm = v[m] - qA1
        iszero(vm) && continue
        tm = (vm * T(0.5)) * vm
        if iszero(tm)
            s_m = zero(T)
            for c in 1:R_tot
                s_m += Λ[c] * abs2(U[m, c])
            end
            P_kin_x += (vm * invN) * s_m
        else
            θ = -(τ_sub * tm) / hbar
            p = cis(θ)
            s_m = zero(T)
            for c in 1:R_tot
                u_mc = U[m, c]
                s_m += Λ[c] * abs2(u_mc)
                U[m, c] = u_mc * p
            end
            P_kin_x += (vm * invN) * s_m
        end
    end

    mul!(U, data.plan_ifft_U, U)

    e1_new = st.E1_bar - τ_sub * (q / basis.L) * P_kin_x
    isfinite(e1_new) || _throw_maxwell_overflow("Fourier E1_bar update", T)
    st.E1_bar = e1_new
    return nothing
end

function _maxwell_explicit_plasma_step!(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        data::_MaxwellFourierWorkspaceData{T}, τ_sub::T, ::T, ::Int,
        reuse_potential::Bool = false) where {T <: AbstractFloat}
    half_τ = T(0.5) * τ_sub
    _maxwell_fourier_step_V!(st, data, half_τ, reuse_potential)
    _maxwell_fourier_step_T1!(st, data, τ_sub)
    _maxwell_fourier_step_V!(st, data, half_τ, false)
    return nothing
end

# Planned spline density and Poisson potential evaluation.
function _maxwell_spline_density_potential!(ϕ_out::Vector{T},
        data::_MaxwellSplineWorkspaceData{T}, basis::CoadjointSplineBasis{T},
        C::Matrix{Complex{T}}, Λ::Vector{T}, q::T) where {T <: AbstractFloat}
    Ψ_q = data.Ψ_q
    w_n = data.w_n
    b_load = data.b_load
    buf1_c = data.buf1_c
    hat1 = data.hat1
    Nq, R_tot = size(Ψ_q)
    N = basis.N

    mul!(Ψ_q, basis.B0T, C)
    wq = basis.wq
    @inbounds for q_idx in 1:Nq
        s = zero(T)
        for c in 1:R_tot
            s += Λ[c] * abs2(Ψ_q[q_idx, c])
        end
        w_n[q_idx] = wq[q_idx] * s
    end
    mul!(b_load, basis.B0, w_n)
    n0 = sum(b_load) / basis.L
    m_int = basis.m_int
    @inbounds for i in 1:N
        ri = q * (b_load[i] - n0 * m_int[i])
        buf1_c[i] = Complex{T}(ri)
    end
    mul!(hat1, data.plan_fft_1d, buf1_c)
    K_pinv_eig = basis.K_pinv_eig
    @inbounds for i in 1:N
        hat1[i] *= K_pinv_eig[i]
    end
    mul!(buf1_c, data.plan_ifft_1d, hat1)
    @inbounds for i in 1:N
        ϕ_out[i] = real(buf1_c[i])
    end
    return ϕ_out
end

function _maxwell_spline_weighted_j2!(j2_out::Vector{T},
        data::_MaxwellSplineWorkspaceData{T}, basis::CoadjointSplineBasis{T},
        Λ::Vector{T}, p2_col::Vector{T}, q::T) where {T <: AbstractFloat}
    Ψ_q = data.Ψ_q
    A2_q = data.A2_q
    wq = basis.wq
    Nq, R_tot = size(Ψ_q)
    @inbounds for q_idx in 1:Nq
        qA2q = q * A2_q[q_idx]
        sj = zero(T)
        for c in 1:R_tot
            sj += (Λ[c] * abs2(Ψ_q[q_idx, c])) * (p2_col[c] - qA2q)
        end
        j2_out[q_idx] = wq[q_idx] * (q * sj)
    end
    return j2_out
end

function _assemble_maxwell_spline_potential!(
        data::_MaxwellSplineWorkspaceData{T}) where {T <: AbstractFloat}
    V_q = data.V_q
    q_nz_ptr = data.q_nz_ptr
    q_nz_idx = data.q_nz_idx
    q_nz_wt = data.q_nz_wt
    V_nz = data.V_nz
    nnz_M = length(V_nz)
    @inbounds for k in 1:nnz_M
        s = zero(T)
        for p in q_nz_ptr[k]:(q_nz_ptr[k + 1] - 1)
            s += q_nz_wt[p] * V_q[q_nz_idx[p]]
        end
        V_nz[k] = s
    end
    return V_nz
end

# Exact-M-unitary midpoint Padé-[2/2] potential substep + midpoint trapezoidal E2 update on Spline.
function _maxwell_spline_step_V!(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::_MaxwellSplineWorkspaceData{T},
        τ_sub::T, tol_T::T, max_iterations::Int) where {T <: AbstractFloat}
    basis = st.basis
    C = st.U
    Λ = st.Λ
    p2_col = st.p2_col
    p2_nodes = st.p2_nodes
    slice_ranges = st.slice_ranges
    A2 = st.A2
    E2 = st.E2
    q = st.q
    N = basis.N
    Nq = length(basis.xq)

    s_T = τ_sub / basis.hbar
    isfinite(s_T) || throw(ErrorException(
        "coadjoint_maxwell_step!: scaled substep τ/hbar overflowed in $T"))

    α1 = Complex{T}(T(0.25), sqrt(T(3)) / T(12))
    α2 = conj(α1)
    c_a1 = Complex{T}(zero(T), s_T) * α1
    c_b1 = Complex{T}(zero(T), -s_T) * α2
    c_a2 = Complex{T}(zero(T), s_T) * α2
    c_b2 = Complex{T}(zero(T), -s_T) * α1

    A2_q = data.A2_q
    mul!(A2_q, basis.B0T, A2)

    ϕ_n = data.ϕ_n
    ϕ_next = data.ϕ_next
    ϕ_bar = data.ϕ_bar
    ϕ_prev = data.ϕ_prev
    ϕ_q = data.ϕ_q
    V_q = data.V_q
    j2_n = data.j2_n
    w_j2 = data.w_j2
    C_next = data.C_next
    C_tmp = data.C_tmp

    M_nz = nonzeros(basis.M)
    A1_sp = data.A1
    A2_sp = data.A2
    B1_sp = data.B1
    B2_sp = data.B2
    A1_nz = nonzeros(A1_sp)
    A2_nz = nonzeros(A2_sp)
    B1_nz = nonzeros(B1_sp)
    B2_nz = nonzeros(B2_sp)
    F1 = data.F1
    F2 = data.F2
    nnz_M = length(M_nz)

    _maxwell_spline_density_potential!(ϕ_n, data, basis, C, Λ, q)
    all(isfinite, ϕ_n) || _throw_maxwell_overflow("spline initial potential", T)
    _maxwell_spline_weighted_j2!(j2_n, data, basis, Λ, p2_col, q)
    all(isfinite, j2_n) || _throw_maxwell_overflow("spline initial current", T)
    copyto!(ϕ_bar, ϕ_n)

    mass = sum(data.b_load)
    c_floor = sqrt(T(N)) / (T(4) * T(π) * T(π))
    phi_floor = ((abs(q) * abs(mass)) * basis.L) * c_floor
    isfinite(phi_floor) || _throw_maxwell_overflow("spline Picard floor", T)

    converged = false
    last_res = T(Inf)
    for _ in 1:max_iterations
        mul!(ϕ_q, basis.B0T, ϕ_bar)

        for (l, rng) in enumerate(slice_ranges)
            p2l = p2_nodes[l]
            r_l = length(rng)
            @inbounds for q_idx in 1:Nq
                v2 = p2l - q * A2_q[q_idx]
                V_q[q_idx] = q * ϕ_q[q_idx] + (v2 * T(0.5)) * v2
            end
            V_nz = _assemble_maxwell_spline_potential!(data)
            @inbounds for k in 1:nnz_M
                mk = Complex{T}(M_nz[k])
                vk = V_nz[k]
                A1_nz[k] = mk + c_a1 * vk
                B1_nz[k] = mk + c_b1 * vk
                A2_nz[k] = mk + c_a2 * vk
                B2_nz[k] = mk + c_b2 * vk
            end

            C_l = view(C, :, rng)
            C_next_l = view(C_next, :, rng)
            C_tmp_l = view(C_tmp, :, 1:r_l)

            mul!(C_tmp_l, B1_sp, C_l)
            lu!(F1, A1_sp)
            ldiv!(F1, C_tmp_l)

            mul!(C_next_l, B2_sp, C_tmp_l)
            lu!(F2, A2_sp)
            ldiv!(F2, C_next_l)
        end

        all(isfinite, C_next) || throw(ErrorException(
            "coadjoint_maxwell_step!: spline Picard iteration produced non-finite orbitals"))

        _maxwell_spline_density_potential!(ϕ_next, data, basis, C_next, Λ, q)
        copyto!(ϕ_prev, ϕ_bar)
        @inbounds for i in 1:N
            ϕ_bar[i] = T(0.5) * (ϕ_n[i] + ϕ_next[i])
        end
        all(isfinite, ϕ_bar) || throw(ErrorException(
            "coadjoint_maxwell_step!: spline Picard iteration produced non-finite potential"))

        @inbounds for i in 1:N
            ϕ_prev[i] -= ϕ_bar[i]
        end
        res = norm(ϕ_prev)
        scale = max(norm(ϕ_bar), phi_floor)
        last_res = res
        if isfinite(res) && isfinite(scale) && (iszero(res) || res / scale <= tol_T)
            copyto!(C, C_next)

            # Midpoint trapezoidal transverse current J2_bar = (J2(C_n) + J2(C_next)) / 2
            _maxwell_spline_weighted_j2!(w_j2, data, basis, Λ, p2_col, q)
            @inbounds for q_idx in 1:Nq
                w_j2[q_idx] = T(0.5) * (j2_n[q_idx] + w_j2[q_idx])
            end
            b_load = data.b_load
            buf1_c = data.buf1_c
            hat1 = data.hat1
            mul!(b_load, basis.B0, w_j2)
            @inbounds for i in 1:N
                buf1_c[i] = Complex{T}(b_load[i])
            end
            mul!(hat1, data.plan_fft_1d, buf1_c)
            M_eig = basis.M_eig
            @inbounds for i in 1:N
                hat1[i] /= M_eig[i]
            end
            mul!(buf1_c, data.plan_ifft_1d, hat1)
            @inbounds for i in 1:N
                E2[i] -= τ_sub * real(buf1_c[i])
            end

            converged = true
            break
        end
    end

    converged || throw(ErrorException(
        "coadjoint_maxwell_step!: spline Picard iteration failed to converge in " *
        "$max_iterations iterations (residual = $last_res, tol = $tol_T)"))
    return nothing
end

# Exact circulant FFT longitudinal kinetic exponential and E1_bar update Φ_T1(τ) on Spline.
function _maxwell_spline_step_T1!(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::_MaxwellSplineWorkspaceData{T}, τ_sub::T) where {T <: AbstractFloat}
    basis = st.basis
    C = st.U
    Λ = st.Λ
    q = st.q
    hbar = basis.hbar
    N, R_tot = size(C)

    mul!(C, data.plan_fft_U, C)
    T_eig = basis.T_eig
    M_eig = basis.M_eig
    D_imag = data.D_imag
    qA1 = q * st.A1_bar
    c_shift = iszero(qA1) ? zero(T) : ((qA1 * T(0.5)) * qA1) / hbar
    invN = inv(T(N))
    P_kin_x = zero(T)

    @inbounds for m in 1:N
        λ_m = T_eig[m] - qA1 * (D_imag[m] / M_eig[m]) + c_shift
        θ = -(τ_sub * λ_m)
        p = cis(θ)
        p_weight = (hbar * D_imag[m] - qA1 * M_eig[m]) * invN
        s_m = zero(T)
        for c in 1:R_tot
            u_mc = C[m, c]
            s_m += Λ[c] * abs2(u_mc)
            C[m, c] = u_mc * p
        end
        P_kin_x += p_weight * s_m
    end

    mul!(C, data.plan_ifft_U, C)

    e1_new = st.E1_bar - τ_sub * (q / basis.L) * P_kin_x
    isfinite(e1_new) || _throw_maxwell_overflow("spline E1_bar update", T)
    st.E1_bar = e1_new
    return nothing
end

function _maxwell_explicit_plasma_step!(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::_MaxwellSplineWorkspaceData{T},
        τ_sub::T, tol_T::T, max_iterations::Int,
        ::Bool = false) where {T <: AbstractFloat}
    half_τ = T(0.5) * τ_sub
    _maxwell_spline_step_V!(st, data, half_τ, tol_T, max_iterations)
    _maxwell_spline_step_T1!(st, data, τ_sub)
    _maxwell_spline_step_V!(st, data, half_τ, tol_T, max_iterations)
    return nothing
end

# Basis hooks of the implicit plasma substep.

_maxwell_basis_label(::_MaxwellFourierWorkspaceData) = "Fourier"
_maxwell_basis_label(::_MaxwellSplineWorkspaceData) = "spline"

# Kinetic frequencies λ (of `M⁻¹ H_kin / hbar`, with the Doppler shift of A1_bar), the
# A1_bar-free frequencies ε of the preconditioner, and the Fourier symbol μ of the metric.
function _maxwell_kinetic_frequencies!(λ::Vector{T}, ε::Vector{T},
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        ::_MaxwellFourierWorkspaceData{T}) where {T <: AbstractFloat}
    basis = st.basis
    hbar = basis.hbar
    qA1 = st.q * st.A1_bar
    @inbounds for m in eachindex(λ)
        vm = basis.v[m] - qA1
        λ[m] = ((vm * T(0.5)) * vm) / hbar
        ε[m] = basis.T_kin[m] / hbar
    end
    return nothing
end

function _maxwell_kinetic_frequencies!(λ::Vector{T}, ε::Vector{T},
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::_MaxwellSplineWorkspaceData{T}) where {T <: AbstractFloat}
    basis = st.basis
    qA1 = st.q * st.A1_bar
    c_shift = iszero(qA1) ? zero(T) : ((qA1 * T(0.5)) * qA1) / basis.hbar
    @inbounds for m in eachindex(λ)
        λ[m] = basis.T_eig[m] - qA1 * (data.D_imag[m] / basis.M_eig[m]) + c_shift
        ε[m] = basis.T_eig[m]
    end
    return nothing
end

_maxwell_metric_symbol(::CoadjointFourierBasis{T}, ::Int) where {T} = one(T)
_maxwell_metric_symbol(basis::CoadjointSplineBasis, m::Int) = basis.M_eig[m]

# Longitudinal kinetic momentum Σ_m w_m Σ_c Λ_c |Û_mc|² from the Fourier coefficients Û.
function _maxwell_kinetic_momentum(st::CoadjointMaxwellState{T}, Uhat::Matrix{Complex{T}},
        data) where {T <: AbstractFloat}
    basis = st.basis
    Λ = st.Λ
    qA1 = st.q * st.A1_bar
    N, R_tot = size(Uhat)
    invN = inv(T(N))
    P = zero(T)
    @inbounds for m in 1:N
        w_m = basis isa CoadjointFourierBasis ? (basis.v[m] - qA1) * invN :
              (basis.hbar * data.D_imag[m] - qA1 * basis.M_eig[m]) * invN
        s_m = zero(T)
        for c in 1:R_tot
            s_m += Λ[c] * abs2(Uhat[m, c])
        end
        P += w_m * s_m
    end
    return P
end

# Fourier: Poisson potential ϕ of the density of U on the grid.
function _maxwell_implicit_potential!(ϕ_out::Vector{T},
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        data::_MaxwellFourierWorkspaceData{T}, U::Matrix{Complex{T}}) where {T <:
                                                                             AbstractFloat}
    basis = st.basis
    Λ = st.Λ
    q = st.q
    N, R_tot = size(U)
    inv_hx = inv(basis.hx)
    buf1_c = data.buf1_c
    hat1 = data.hat1
    @inbounds for j in 1:N
        s = zero(T)
        for c in 1:R_tot
            s += Λ[c] * abs2(U[j, c])
        end
        buf1_c[j] = Complex{T}(s * inv_hx)
    end
    mul!(hat1, data.plan_fft_1d, buf1_c)
    G_hat = basis.G_hat
    @inbounds for m in 1:N
        hat1[m] = (q * hat1[m]) * G_hat[m]
    end
    mul!(buf1_c, data.plan_ifft_1d, hat1)
    @inbounds for j in 1:N
        ϕ_out[j] = real(buf1_c[j])
    end
    all(isfinite, ϕ_out) || _throw_maxwell_overflow("Fourier implicit potential", T)
    return ϕ_out
end

function _maxwell_implicit_potential!(ϕ_out::Vector{T},
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::_MaxwellSplineWorkspaceData{T}, U::Matrix{Complex{T}}) where {T <:
                                                                            AbstractFloat}
    _maxwell_spline_density_potential!(ϕ_out, data, st.basis, U, st.Λ, st.q)
    all(isfinite, ϕ_out) || _throw_maxwell_overflow("spline implicit potential", T)
    return ϕ_out
end

# Fourier: transverse current J2 of U on the grid at fixed A2.
function _maxwell_implicit_current!(J2::Vector{T},
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        ::_MaxwellFourierWorkspaceData{T}, U::Matrix{Complex{T}}) where {T <: AbstractFloat}
    Λ = st.Λ
    p2_col = st.p2_col
    A2 = st.A2
    q = st.q
    N, R_tot = size(U)
    q_inv_hx = q * inv(st.basis.hx)
    @inbounds for j in 1:N
        qA2j = q * A2[j]
        sj = zero(T)
        for c in 1:R_tot
            sj += (Λ[c] * abs2(U[j, c])) * (p2_col[c] - qA2j)
        end
        J2[j] = q_inv_hx * sj
    end
    all(isfinite, J2) || _throw_maxwell_overflow("Fourier implicit current", T)
    return J2
end

# Spline: M-projected transverse current coefficients of the orbitals whose quadrature values
# the last `_maxwell_implicit_potential!` call left in `data.Ψ_q`, at fixed A2.
function _maxwell_implicit_current!(J2::Vector{T},
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::_MaxwellSplineWorkspaceData{T}, ::Matrix{Complex{T}}) where {T <:
                                                                           AbstractFloat}
    basis = st.basis
    mul!(data.A2_q, basis.B0T, st.A2)
    _maxwell_spline_weighted_j2!(data.w_j2, data, basis, st.Λ, st.p2_col, st.q)
    mul!(data.b_load, basis.B0, data.w_j2)
    buf1_c = data.buf1_c
    hat1 = data.hat1
    @inbounds for i in eachindex(J2)
        buf1_c[i] = Complex{T}(data.b_load[i])
    end
    mul!(hat1, data.plan_fft_1d, buf1_c)
    @inbounds for i in eachindex(J2)
        hat1[i] /= basis.M_eig[i]
    end
    mul!(buf1_c, data.plan_ifft_1d, hat1)
    @inbounds for i in eachindex(J2)
        J2[i] = real(buf1_c[i])
    end
    all(isfinite, J2) || _throw_maxwell_overflow("spline implicit current", T)
    return J2
end

# Fourier: the potential V - V̄ of slice p2l on the grid, in data.imp.Vd; returns the spatial
# mean V̄.
function _maxwell_implicit_fill_potential!(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        data::_MaxwellFourierWorkspaceData{T}, ϕ::Vector{T}, p2l::T) where {T <:
                                                                            AbstractFloat}
    q = st.q
    A2 = st.A2
    Vd = data.imp.Vd
    N = length(ϕ)
    V̄ = zero(T)
    @inbounds for j in 1:N
        v2 = p2l - q * A2[j]
        Vj = q * ϕ[j] + (v2 * T(0.5)) * v2
        Vd[j] = Vj
        V̄ += Vj
    end
    V̄ /= T(N)
    isfinite(V̄) || _throw_maxwell_overflow("Fourier implicit potential energy", T)
    @inbounds for j in 1:N
        Vd[j] -= V̄
    end
    return V̄
end

# Spline: the Galerkin entries of V - V̄ of slice p2l, on the sparsity of M, in data.V_nz;
# returns the spatial mean V̄ = ∫ V dx / L.
function _maxwell_implicit_fill_potential!(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::_MaxwellSplineWorkspaceData{T}, ϕ::Vector{T}, p2l::T) where {T <:
                                                                           AbstractFloat}
    basis = st.basis
    q = st.q
    A2_q = data.A2_q
    ϕ_q = data.ϕ_q
    V_q = data.V_q
    wq = basis.wq
    mul!(A2_q, basis.B0T, st.A2)
    mul!(ϕ_q, basis.B0T, ϕ)
    V̄ = zero(T)
    @inbounds for i in eachindex(V_q)
        v2 = p2l - q * A2_q[i]
        vq = q * ϕ_q[i] + (v2 * T(0.5)) * v2
        V_q[i] = vq
        V̄ += wq[i] * vq
    end
    V̄ /= basis.L
    isfinite(V̄) || _throw_maxwell_overflow("spline implicit potential energy", T)
    @inbounds for i in eachindex(V_q)
        V_q[i] -= V̄
    end
    _assemble_maxwell_spline_potential!(data)
    return V̄
end

# G z in place on imp.kz, with G the potential V - V̄: diagonal on the Fourier grid.
function _maxwell_krylov_apply_potential!(imp::_MaxwellImplicitBuffers{T},
        ::CoadjointFourierBasis{T}, ::_MaxwellFourierWorkspaceData{T}) where {T <:
                                                                              AbstractFloat}
    z = imp.kz
    Vd = imp.Vd
    @inbounds for j in eachindex(z)
        z[j] *= Vd[j]
    end
    return z
end

# Spline: the Galerkin matrix of V - V̄, with the entries data.V_nz on the sparsity of M.
function _maxwell_krylov_apply_potential!(imp::_MaxwellImplicitBuffers{T},
        basis::CoadjointSplineBasis{T},
        data::_MaxwellSplineWorkspaceData{T}) where {T <: AbstractFloat}
    M = basis.M
    rv = rowvals(M)
    V_nz = data.V_nz
    z = imp.kz
    z2 = imp.kz2
    fill!(z2, zero(Complex{T}))
    @inbounds for j in axes(M, 2)
        zj = z[j]
        for k in nzrange(M, j)
            z2[rv[k]] += V_nz[k] * zj
        end
    end
    copyto!(z, z2)
    return z
end

# imp.kzh = F G F⁻¹ imp.kt, with F the FFT, through the 1D plans of the workspace.
function _maxwell_krylov_potential_product!(imp::_MaxwellImplicitBuffers, basis, data)
    mul!(imp.kz, data.plan_ifft_1d, imp.kt)
    _maxwell_krylov_apply_potential!(imp, basis, data)
    mul!(imp.kzh, data.plan_fft_1d, imp.kz)
    return imp.kzh
end

# The Cayley matrix S = diag(eph) + i a diag(cfac) F G F⁻¹ of one p2 slice as the operator of
# the GMRES solve, with ia = i a: `op(out, v)` writes S v into `out`.
struct _MaxwellCayleyOperator{T <: AbstractFloat, IB, B, D}
    imp::IB
    ia::Complex{T}
    basis::B
    data::D
end

function (op::_MaxwellCayleyOperator{T})(out::AbstractVector{Complex{T}},
        v::AbstractVector{Complex{T}}) where {T <: AbstractFloat}
    imp = op.imp
    ia = op.ia
    eph = imp.eph
    cfac = imp.cfac
    t = imp.kt
    copyto!(t, v)
    zh = _maxwell_krylov_potential_product!(imp, op.basis, op.data)
    @inbounds for m in eachindex(out)
        out[m] = eph[m] * t[m] + (ia * cfac[m]) * zh[m]
    end
    return out
end

# Relative residual tolerances of the Krylov solve in T, independent of the Picard tolerance:
# the target 4 eps(T), and the floor 16 eps(T) that the floor rule accepts.
_maxwell_krylov_rtol(::Type{T}) where {T <: AbstractFloat} = T(4) * eps(T)

_maxwell_krylov_floor_rtol(::Type{T}) where {T <: AbstractFloat} = T(16) * eps(T)

# Solves S x = b from x, overwriting it, by the restarted GMRES of
# `GeometricSolvers.gmres_solve!`: restart m = min(N, 64), modified Gram–Schmidt,
# right-preconditioned by D = diag(eph), in the Euclidean inner product of the Fourier
# coefficients. Each call solves S d = r for the true residual r = b - S x and adds d to x; its
# cycles end when the Givens estimate is ≤ rtol ‖b‖. The solve ends when the true residual is
# ≤ rtol ‖b‖. The true residual can stall at the round-off floor while the estimate falls: after
# a call whose estimate converged, a true residual ≤ floor_rtol ‖b‖ is accepted (the floor rule);
# otherwise the next call starts from the true residual. b = 0 gives x = 0. The budget
# `imp.krylov_budget` counts the Arnoldi products of the calls; the products that form the true
# residuals and the restart residuals inside a call are not counted. Returns the Arnoldi products,
# and updates the counters of `imp`. Throws `ErrorException` naming the basis `label` when b or
# its norm is not finite, when a true residual is not finite, or when the Arnoldi products reach
# the budget before convergence.
function _maxwell_krylov_solve!(x::AbstractVector{Complex{T}},
        imp::_MaxwellImplicitBuffers{T}, b::AbstractVector{Complex{T}}, ia::Complex{T},
        st::CoadjointMaxwellState{T}, data, rtol::T, floor_rtol::T,
        label::AbstractString) where {T <: AbstractFloat}
    bn = norm(b)
    isfinite(bn) || _throw_maxwell_overflow("$label implicit Cayley right-hand side", T)
    if iszero(bn)
        fill!(x, zero(Complex{T}))
        return 0
    end
    op = _MaxwellCayleyOperator(imp, ia, st.basis, data)
    ws = imp.kws
    m = min(length(x), _MAXWELL_KRYLOV_RESTART)
    budget = imp.krylov_budget
    r = imp.kr
    products = 0
    β = _maxwell_krylov_residual!(r, op, x, b, label)
    floor_solve = false
    while β > rtol * bn
        products >= budget && throw(ErrorException(
            "coadjoint_maxwell_step!: $label Krylov solve failed to converge in $budget " *
            "Arnoldi products (relative residual = $(β / bn), tol = $rtol)"))
        d, info = GeometricSolvers.gmres_solve!(ws, op, imp.kP, r, β, rtol * bn / β,
            budget - products, m; mgs = true)
        products += Int(info.iterations)
        x .+= d
        β = _maxwell_krylov_residual!(r, op, x, b, label)
        if info.converged && rtol * bn < β <= floor_rtol * bn
            floor_solve = true
            break
        end
    end
    imp.krylov_total_products += products
    imp.krylov_max_products = max(imp.krylov_max_products, products)
    imp.krylov_floor_solves += floor_solve
    imp.krylov_max_relres = max(imp.krylov_max_relres, β / bn)
    return products
end

# r = b - S x with the operator `op`, one product; returns ‖r‖ and throws `ErrorException`
# naming the basis `label` when it is not finite.
function _maxwell_krylov_residual!(
        r::AbstractVector{Complex{T}}, op::_MaxwellCayleyOperator{T},
        x::AbstractVector{Complex{T}}, b::AbstractVector{Complex{T}},
        label::AbstractString) where {T <: AbstractFloat}
    op(r, x)
    @inbounds for i in eachindex(r, b)
        r[i] = b[i] - r[i]
    end
    β = norm(r)
    isfinite(β) || throw(ErrorException(
        "coadjoint_maxwell_step!: $label Krylov solve produced a non-finite iterate in $T"))
    return β
end

# One column of the implicit Cayley system: b = conj(eph) ⊙ û - i a cfac ⊙ F G F⁻¹ û from the
# Fourier coefficients û = u0, then the Krylov solve of S x = b from x, or, with `cold_start`,
# from the solution conj(eph) ⊙ û / eph of the kinetic part alone. Returns the Arnoldi products.
function _maxwell_krylov_column!(x::AbstractVector{Complex{T}},
        imp::_MaxwellImplicitBuffers{T}, u0::AbstractVector{Complex{T}}, ia::Complex{T},
        st::CoadjointMaxwellState{T}, data, cold_start::Bool, rtol::T, floor_rtol::T,
        label::AbstractString) where {T <: AbstractFloat}
    eph = imp.eph
    cfac = imp.cfac
    b = imp.kb
    copyto!(imp.kt, u0)
    zh = _maxwell_krylov_potential_product!(imp, st.basis, data)
    @inbounds for m in eachindex(b)
        b[m] = conj(eph[m]) * u0[m] - (ia * cfac[m]) * zh[m]
    end
    if cold_start
        @inbounds for m in eachindex(x)
            x[m] = (conj(eph[m]) * u0[m]) / eph[m]
        end
    end
    return _maxwell_krylov_solve!(x, imp, b, ia, st, data, rtol, floor_rtol, label)
end

# Cayley argument of a kinetic phase θ: tan(θ/2) for |θ| ≤ π/2, so that the Cayley transform
# reproduces the exact phase e^{-iθ}, and its tangent line 1 + (|θ| - π/2) beyond, so that the
# argument grows monotonically, never falls below θ/2, and stays finite.
function _maxwell_cayley_argument(θ::T) where {T <: AbstractFloat}
    a = abs(θ)
    θ_c = T(π) / T(2)
    x = a <= θ_c ? tan(a / T(2)) : one(T) + (a - θ_c)
    return copysign(x, θ)
end

# Implicit plasma substep of `diamagnetic = true` over τ_sub at frozen A1_bar and A2: the
# orbitals advance by the Cayley transform of `H = H_kin + V(ϕ̄)`, where `ϕ̄ = (ϕ(Uⁿ) + ϕ(Uⁿ⁺¹))/2`
# is the trapezoid potential, found by Picard iteration. The system is solved for the Fourier
# coefficients, where H_kin is diagonal with the kinetic frequencies λ_m, V acts as
# Ŵ = F G F⁻¹ with G the potential on the grid (Fourier) or its Galerkin matrix (spline), and μ_m
# is the metric symbol: S = diag(1 + i x_m) + i a Ŵ / μ with a = τ / (2 hbar). Each slice's
# reference energy, λ_min plus the mean V̄ of its potential energy, is taken out of the system and
# applied as the exact phase cis(-(τ λ_min + 2 a V̄)); x_m is the Cayley argument of the remaining
# kinetic phase τ (λ_m - λ_min). Each column of S x = b is solved matrix-free by the GMRES of
# `_maxwell_krylov_solve!`, which applies Ŵ through the 1D FFT plans. The exact transform is
# unitary in the basis metric. Each Krylov solve ends at a residual ≤ 16 eps(T) ‖b‖, independent of
# `tol`, which sets only the Picard iteration of the trapezoid potential, so the computed columns
# lose orthonormality in proportion to ‖b‖ / ‖x‖, which exceeds rounding at large steps (K321). The
# linearisation of this substep about a uniform plasma has unit-modulus eigenvalues for every τ,
# so the longitudinal plasma response sets no stability step limit (the Picard iteration still
# converges only up to a state-dependent step); an exact kinetic phase would alias and bring back
# resonance bands. The transverse waves of Φ_EM resonate with this substep at large steps (K322).
# E1_bar and E2 advance with the trapezoid kinetic momentum and transverse current, minus
# the uniform diamagnetic term `ωp² A` that Φ_EM integrates. The Picard update
# divides each Fourier mode of the residual by `1 + g0 (2 x / θ) / (1 + x²)` with
# g0 = (ωp τ / 2)², θ = τ ε_m and x its Cayley argument, the linear gain of a cold uniform
# plasma under this transform, and then takes an Anderson step over the last iterates.
function _maxwell_implicit_plasma_step!(st::CoadjointMaxwellState{T},
        data::Union{_MaxwellFourierWorkspaceData{T}, _MaxwellSplineWorkspaceData{T}},
        τ_sub::T, ωp2::T, tol_T::T, max_iterations::Int) where {T <: AbstractFloat}
    imp = data.imp
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    N = size(U, 1)
    label = _maxwell_basis_label(data)
    a, λ_min = _maxwell_implicit_coefficients!(st, data, τ_sub, ωp2)

    Uhat0 = imp.Uhat0
    Uhat1 = imp.Uhat1
    U1 = imp.U1
    copyto!(Uhat0, U)
    mul!(Uhat0, data.plan_fft_U, Uhat0)
    P0 = _maxwell_kinetic_momentum(st, Uhat0, data)
    ϕ0 = imp.ϕ0
    ϕ1 = imp.ϕ1
    ϕbar = imp.ϕbar
    ϕres = imp.ϕres
    gain = imp.gain
    _maxwell_implicit_potential!(ϕ0, st, data, U)
    _maxwell_implicit_current!(imp.J2_0, st, data, U)
    copyto!(ϕbar, ϕ0)

    c_floor = sqrt(T(N)) / (T(4) * T(π) * T(π))
    phi_floor = ((abs(q) * abs(sum(Λ))) * basis.L) * c_floor
    isfinite(phi_floor) || _throw_maxwell_overflow("$label Picard floor", T)

    ia = Complex{T}(zero(T), a)
    rtol_K = _maxwell_krylov_rtol(T)
    floor_rtol_K = _maxwell_krylov_floor_rtol(T)
    X = imp.kX
    last_res = T(Inf)
    for it in 1:max_iterations
        for (l, rng) in enumerate(st.slice_ranges)
            V̄ = _maxwell_implicit_fill_potential!(st, data, ϕbar, st.p2_nodes[l])
            θ_ref = τ_sub * λ_min + (T(2) * a) * V̄
            p_ref = cis(-θ_ref)
            # Each column starts from its solution of the last Picard iterate; the first
            # iterate starts from the solution of the kinetic part alone.
            for c in rng
                x = view(X, :, c)
                _maxwell_krylov_column!(x, imp, view(Uhat0, :, c), ia, st, data, it == 1,
                    rtol_K, floor_rtol_K, label)
                @inbounds for m in 1:N
                    Uhat1[m, c] = p_ref * x[m]
                end
            end
        end
        all(isfinite, Uhat1) || throw(ErrorException(
            "coadjoint_maxwell_step!: $label Picard iteration produced non-finite orbitals"))
        copyto!(U1, Uhat1)
        mul!(U1, data.plan_ifft_U, U1)

        _maxwell_implicit_potential!(ϕ1, st, data, U1)
        @inbounds for i in 1:N
            ϕres[i] = (T(0.5) * (ϕ0[i] + ϕ1[i])) - ϕbar[i]
        end
        res = norm(ϕres)
        scale = max(norm(ϕbar), phi_floor)
        last_res = res
        if isfinite(res) && isfinite(scale) && (iszero(res) || res / scale <= tol_T)
            _maxwell_implicit_fields!(st, data, τ_sub, ωp2, P0)
            copyto!(U, U1)
            return nothing
        end

        # Preconditioned residual, mode by mode, then the Anderson update of ϕ̄.
        buf1_c = data.buf1_c
        hat1 = data.hat1
        @inbounds for i in 1:N
            buf1_c[i] = Complex{T}(ϕres[i])
        end
        mul!(hat1, data.plan_fft_1d, buf1_c)
        @inbounds for m in 1:N
            hat1[m] /= gain[m]
        end
        mul!(buf1_c, data.plan_ifft_1d, hat1)
        @inbounds for i in 1:N
            imp.aa_f[i] = real(buf1_c[i])
        end
        _maxwell_anderson_update!(ϕbar, imp, it)
        all(isfinite, ϕbar) || throw(ErrorException(
            "coadjoint_maxwell_step!: $label Picard iteration produced non-finite potential"))
    end
    throw(ErrorException(
        "coadjoint_maxwell_step!: $label Picard iteration failed to converge in " *
        "$max_iterations iterations (residual = $last_res, tol = $tol_T)"))
end

# The coefficients of the implicit Cayley system over τ_sub in data.imp: the kinetic frequencies
# λ, the diagonal eph = 1 + i x_m with x_m the Cayley argument of τ_sub (λ_m - λ_min), the inverse
# metric symbol cfac, and the Picard preconditioner gain. Returns a = τ_sub / (2 hbar) and λ_min.
function _maxwell_implicit_coefficients!(st::CoadjointMaxwellState{T},
        data::Union{_MaxwellFourierWorkspaceData{T}, _MaxwellSplineWorkspaceData{T}},
        τ_sub::T, ωp2::T) where {T <: AbstractFloat}
    imp = data.imp
    basis = st.basis
    hbar = basis.hbar
    N = size(st.U, 1)
    label = _maxwell_basis_label(data)

    a = τ_sub / (T(2) * hbar)
    isfinite(a) || _throw_maxwell_overflow("$label implicit scaled substep τ/hbar", T)
    λ = imp.λ
    gain = imp.gain
    _maxwell_kinetic_frequencies!(λ, gain, st, data)
    g0 = (ωp2 * (T(0.5) * τ_sub)) * (T(0.5) * τ_sub)
    isfinite(g0) || _throw_maxwell_overflow("$label implicit plasma gain", T)
    λ_min = minimum(λ)
    eph = imp.eph
    cfac = imp.cfac
    @inbounds for m in 1:N
        θ = τ_sub * (λ[m] - λ_min)
        eph[m] = Complex{T}(one(T), _maxwell_cayley_argument(θ))
        cfac[m] = inv(_maxwell_metric_symbol(basis, m))
        θ_ε = τ_sub * gain[m]
        x_ε = _maxwell_cayley_argument(θ_ε)
        r_ε = iszero(θ_ε) ? one(T) : (T(2) * x_ε) / θ_ε
        gain[m] = one(T) + (g0 * r_ε) / (one(T) + x_ε * x_ε)
    end
    return a, λ_min
end

# Trapezoid E1_bar and E2 updates of the implicit plasma substep, from the moments of the start
# orbitals (P0, imp.J2_0) and of the accepted candidate (imp.Uhat1, imp.U1).
function _maxwell_implicit_fields!(st::CoadjointMaxwellState{T}, data, τ_sub::T, ωp2::T,
        P0::T) where {T <: AbstractFloat}
    imp = data.imp
    label = _maxwell_basis_label(data)
    P1 = _maxwell_kinetic_momentum(st, imp.Uhat1, data)
    e1_new = st.E1_bar - (τ_sub * (st.q / st.basis.L)) * (T(0.5) * (P0 + P1)) -
             (τ_sub * ωp2) * st.A1_bar
    isfinite(e1_new) || _throw_maxwell_overflow("$label E1_bar update", T)
    J2_1 = _maxwell_implicit_current!(imp.J2_1, st, data, imp.U1)
    J2_0 = imp.J2_0
    E2 = st.E2
    A2 = st.A2
    @inbounds for i in eachindex(E2)
        E2[i] = E2[i] - τ_sub * (T(0.5) * (J2_0[i] + J2_1[i])) - (τ_sub * ωp2) * A2[i]
    end
    st.E1_bar = e1_new
    return nothing
end

function _maxwell_plasma_step!(st::CoadjointMaxwellState{T},
        data::Union{_MaxwellFourierWorkspaceData{T}, _MaxwellSplineWorkspaceData{T}},
        τ_sub::T, ωp2::T, diamagnetic::Bool, tol_T::T,
        max_iterations::Int, reuse_potential::Bool = false) where {T <: AbstractFloat}
    # With ωp = 0 (q = 0 or Λ = 0) there is no self-consistent coupling, and the exact split
    # gives exact free streaming.
    if diamagnetic && !iszero(ωp2)
        _maxwell_implicit_plasma_step!(st, data, τ_sub, ωp2, tol_T, max_iterations)
    else
        _maxwell_explicit_plasma_step!(
            st, data, τ_sub, tol_T, max_iterations, reuse_potential)
    end
    return nothing
end

function _maxwell_strang_substep!(st::CoadjointMaxwellState{T},
        data::Union{_MaxwellFourierWorkspaceData{T}, _MaxwellSplineWorkspaceData{T}},
        τ_sub::T, ωp2::T, ωp::T, diamagnetic::Bool, tol_T::T,
        max_iterations::Int, reuse_potential::Bool = false) where {T <: AbstractFloat}
    half_τ = T(0.5) * τ_sub
    _maxwell_step_EM!(st, data, half_τ, ωp, diamagnetic)
    _maxwell_plasma_step!(
        st, data, τ_sub, ωp2, diamagnetic, tol_T, max_iterations, reuse_potential)
    _maxwell_step_EM!(st, data, half_τ, ωp, diamagnetic)
    return nothing
end

function _coadjoint_maxwell_step_impl!(
        st::CoadjointMaxwellState{T},
        method::CoadjointMaxwellSplitting,
        ws::CoadjointMaxwellWorkspace{T},
        τ_T::T, tol_T::T) where {T <: AbstractFloat}
    data = ws.data
    dia = method.diamagnetic
    max_it = method.max_iterations
    copyto!(data.U_backup, st.U)
    A1_backup = st.A1_bar
    E1_backup = st.E1_bar
    copyto!(data.A2_backup, st.A2)
    copyto!(data.E2_backup, st.E2)
    try
        ωp2, ωp = dia ? _maxwell_plasma_freq(st) : (zero(T), zero(T))
        if method.order == 2
            _maxwell_strang_substep!(st, data, τ_T, ωp2, ωp, dia, tol_T, max_it, false)
        else
            w1, w0 = _yoshida_weights(T)
            τ1 = w1 * τ_T
            τ0 = w0 * τ_T
            half_τ1 = T(0.5) * τ1
            τ_mid = T(0.5) * ((w1 + w0) * τ_T)
            _maxwell_step_EM!(st, data, half_τ1, ωp, dia)
            _maxwell_plasma_step!(st, data, τ1, ωp2, dia, tol_T, max_it, false)
            _maxwell_step_EM!(st, data, τ_mid, ωp, dia)
            _maxwell_plasma_step!(st, data, τ0, ωp2, dia, tol_T, max_it, true)
            _maxwell_step_EM!(st, data, τ_mid, ωp, dia)
            _maxwell_plasma_step!(st, data, τ1, ωp2, dia, tol_T, max_it, true)
            _maxwell_step_EM!(st, data, half_τ1, ωp, dia)
        end
    catch
        copyto!(st.U, data.U_backup)
        st.A1_bar = A1_backup
        st.E1_bar = E1_backup
        copyto!(st.A2, data.A2_backup)
        copyto!(st.E2, data.E2_backup)
        rethrow()
    end
    return st
end

@doc raw"""
    coadjoint_maxwell_step!(st::CoadjointMaxwellState, method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace, τ::Real) -> st
    coadjoint_maxwell_step!(st::CoadjointMaxwellState, method::CoadjointMaxwellSplitting, τ::Real) -> st

Advance the 1D2V coadjoint-orbit Vlasov–Maxwell state `st` in place by one step of length `τ`
using `method` and preallocated workspace `ws`, and return `st`. The three-argument convenience
form allocates a temporary [`CoadjointMaxwellWorkspace`](@ref) with
`implicit = method.diamagnetic`.

Before any write, validates the lengths of the state vectors, workspace compatibility (basis kind,
element type, length, domain, `hbar`, spline degree, `q`, `p2_nodes`, `p2_weights`,
`slice_ranges`, and column count), the implicit buffers of the workspace when
`method.diamagnetic`, finiteness of `τ` and `method.tol` in `T = eltype(st)`, finiteness of
`st.U`, `st.Λ`, `st.A1_bar`, `st.E1_bar`, `st.A2`, `st.E2`, and non-negativity of `st.Λ`. Throws
`DimensionMismatch` if a state vector has been resized and `ArgumentError` on all other invalid
inputs, including a `Bool` step `τ`. A zero
step (`τ == 0`) returns `st` unchanged; negative `τ` steps backward in time.

Recomputes ``\omega_p^2 = q^2 \sum \Lambda / L`` dynamically from `st.Λ` on each step. If the
Picard iteration of the spline Padé-[2/2] substep or of the implicit plasma substep fails to
converge within `method.max_iterations` or produces a non-finite iterate, the Krylov solve fails,
an outer ``O(1)`` check overflows, or any substep throws (such as `DomainError` from a non-finite
phase or a Padé factorisation error), rolls back all five mutable fields (`U`, `A1_bar`, `E1_bar`,
`A2`, `E2`) to their exact pre-step values and rethrows.

Evaluates in plain `T` arithmetic and does not rescale intermediate quantities, so a step, state,
or domain whose phases, plasma frequency, potentials, or fields approach `floatmin(T)` or
`floatmax(T)` can underflow or overflow.
"""
function coadjoint_maxwell_step!(st::CoadjointMaxwellState{T},
        method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace,
        τ::Real) where {T <: AbstractFloat}
    _check_maxwell_workspace(st, ws, "coadjoint_maxwell_step!")
    _check_maxwell_implicit_buffers(method, ws, "coadjoint_maxwell_step!")
    τ isa Bool && throw(ArgumentError(
        "coadjoint_maxwell_step!: the step τ must not be a Bool, got τ = $τ"))
    τ_T = _finite_step(τ, T)
    tol_T = _resolve_coadjoint_tol(method.tol, T, "coadjoint_maxwell_step!")
    _check_maxwell_state_finite(st, "coadjoint_maxwell_step!")
    iszero(τ_T) && return st
    return _coadjoint_maxwell_step_impl!(st, method, ws, τ_T, tol_T)
end

function coadjoint_maxwell_step!(
        st::CoadjointMaxwellState, method::CoadjointMaxwellSplitting, τ::Real)
    return coadjoint_maxwell_step!(st, method,
        CoadjointMaxwellWorkspace(st; implicit = method.diamagnetic), τ)
end

function _validate_maxwell_integrator_args(st::CoadjointMaxwellState,
        method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace,
        tspan::Tuple{Real, Real}, tstep::Real)
    _check_maxwell_workspace(st, ws, "CoadjointMaxwellIntegrator")
    _check_maxwell_implicit_buffers(method, ws, "CoadjointMaxwellIntegrator")
    (tstep isa Bool || tspan[1] isa Bool || tspan[2] isa Bool) && throw(ArgumentError(
        "CoadjointMaxwellIntegrator takes no Bool step or span; got $tspan and the step $tstep"))
    t₀, t₁, Δt = promote(tspan..., tstep)
    isfinite(Δt) && Δt > 0 || throw(ArgumentError(
        "CoadjointMaxwellIntegrator takes a finite and positive step; got $tstep"))
    isfinite(t₀) && isfinite(t₁) && t₀ <= t₁ || throw(ArgumentError(
        "CoadjointMaxwellIntegrator takes a finite span (t₀, t₁) with t₀ ≤ t₁; got $tspan"))
    (float(t₁) - float(t₀)) / float(Δt) < typemax(Int) || throw(ArgumentError(
        "CoadjointMaxwellIntegrator takes a span of fewer than typemax(Int) steps; " *
        "got $tspan and the step $tstep"))
    T = eltype(st)
    m = max(abs(t₀), abs(t₁))
    Δt > 2 * (eps(T(m)) + eps(float(m))) ||
        issorted((T(t) for t in t₀:Δt:t₁); lt = <=) ||
        throw(ArgumentError(
            "CoadjointMaxwellIntegrator takes a span whose times t₀:tstep:t₁ increase strictly " *
            "in the element type $T of the state; got a repeated time for $tspan and the step " *
            "$tstep"))
    return t₀, t₁, Δt
end

@doc raw"""
    CoadjointMaxwellIntegrator(st::CoadjointMaxwellState, method::CoadjointMaxwellSplitting, tspan::Tuple{Real, Real}, tstep::Real)
    CoadjointMaxwellIntegrator(st::CoadjointMaxwellState, method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace, tspan::Tuple{Real, Real}, tstep::Real)

Driver (`<: VlasovMethod`) for advancing a [`CoadjointMaxwellState`](@ref) `st` with `method` over
`tspan = (t₀, t₁)` with time step `tstep`. Calling [`run!`](@ref)`(int, h5file)` advances
`int.state` in place and writes the 1D2V trajectory snapshots to `h5file`.

Without `ws`, builds a [`CoadjointMaxwellWorkspace`](@ref) with `implicit = method.diamagnetic`.
Throws `DimensionMismatch` if a state vector has been resized, and `ArgumentError` for an
incompatible workspace, a workspace without the implicit buffers for `diamagnetic = true`, a
`Bool` step or span time, a non-finite or non-positive step, a non-finite or reversed span, a span
of `typemax(Int)` steps or more, or a time grid `t₀:tstep:t₁` that does not increase strictly in
`eltype(st)`.
"""
struct CoadjointMaxwellIntegrator{
    ST <: CoadjointMaxwellState,
    MT <: CoadjointMaxwellSplitting,
    WT <: CoadjointMaxwellWorkspace,
    TT <: Real
} <: VlasovMethod
    state::ST
    method::MT
    workspace::WT
    tspan::Tuple{TT, TT}
    tstep::TT

    function CoadjointMaxwellIntegrator(st::ST, method::MT, workspace::WT,
            tspan::Tuple{Real, Real}, tstep::Real) where {
            ST <: CoadjointMaxwellState, MT <: CoadjointMaxwellSplitting,
            WT <: CoadjointMaxwellWorkspace}
        t₀, t₁, Δt = _validate_maxwell_integrator_args(st, method, workspace, tspan, tstep)
        return new{ST, MT, WT, typeof(Δt)}(st, method, workspace, (t₀, t₁), Δt)
    end
end

function CoadjointMaxwellIntegrator(st::CoadjointMaxwellState,
        method::CoadjointMaxwellSplitting, tspan::Tuple{Real, Real}, tstep::Real)
    return CoadjointMaxwellIntegrator(
        st, method, CoadjointMaxwellWorkspace(st; implicit = method.diamagnetic), tspan, tstep)
end

@doc raw"""
    run!(int::CoadjointMaxwellIntegrator, h5file) -> int.state

Advance `int.state` over `t₀:tstep:t₁` in place with [`coadjoint_maxwell_step!`](@ref), write the
1D2V trajectory into the HDF5 file `h5file`, and return `int.state`.

Before opening `h5file`, validates workspace compatibility, step finiteness and positivity in
`eltype(int.state)`, HDF5 datatype support for `eltype(times)` and `eltype(int.state)`,
`method.tol` finiteness, and finiteness of all state fields (`U`, `Λ`, `A1_bar`, `E1_bar`, `A2`,
`E2`) and non-negativity of `Λ`, leaving any existing file untouched on error.

Writes datasets `t`, `Lambda`, `p2_nodes`, `p2_weights`, `U_real`, `U_imag`, `A1_bar`, `E1_bar`,
`A2`, `E2`, and attributes `hbar`, `q`, `status` (`"ok"` on completion, or
`"failed at step <s>: <E>"` if step `s` throws exception type `E`). Closes `h5file` cleanly even
when a step throws.
"""
function run!(int::CoadjointMaxwellIntegrator, h5file)
    (; state, method, workspace, tstep) = int
    t₀, t₁ = int.tspan
    times = t₀:tstep:t₁
    nt = length(times)
    N, R_tot = size(state)
    Np2 = length(state.p2_nodes)
    _check_maxwell_workspace(state, workspace, "run!")
    _check_run_step(state, tstep)
    DT = eltype(state)
    _check_hdf5_type(eltype(times))
    _check_hdf5_type(DT)
    _resolve_coadjoint_tol(method.tol, DT, "run!")
    _check_maxwell_state_finite(state, "run!")

    h5open(h5file, "w") do h5
        attrs(h5)["hbar"] = state.basis.hbar
        attrs(h5)["q"] = state.q
        h5t = create_dataset(h5, "t", eltype(times), (nt,); chunk = (1,))
        h5Λ = create_dataset(h5, "Lambda", DT, (R_tot,))
        h5p2n = create_dataset(h5, "p2_nodes", DT, (Np2,))
        h5p2w = create_dataset(h5, "p2_weights", DT, (Np2,))
        h5Ur = create_dataset(h5, "U_real", DT, (N, R_tot, nt); chunk = (N, R_tot, 1))
        h5Ui = create_dataset(h5, "U_imag", DT, (N, R_tot, nt); chunk = (N, R_tot, 1))
        h5A1 = create_dataset(h5, "A1_bar", DT, (nt,); chunk = (1,))
        h5E1 = create_dataset(h5, "E1_bar", DT, (nt,); chunk = (1,))
        h5A2 = create_dataset(h5, "A2", DT, (N, nt); chunk = (N, 1))
        h5E2 = create_dataset(h5, "E2", DT, (N, nt); chunk = (N, 1))

        h5Λ[:] = state.Λ
        h5p2n[:] = state.p2_nodes
        h5p2w[:] = state.p2_weights

        function store!(n)
            h5t[n] = times[n]
            h5Ur[:, :, n] = real.(state.U)
            h5Ui[:, :, n] = imag.(state.U)
            h5A1[n] = state.A1_bar
            h5E1[n] = state.E1_bar
            h5A2[:, n] = state.A2
            h5E2[:, n] = state.E2
            return nothing
        end

        store!(1)
        for s in 1:(nt - 1)
            try
                coadjoint_maxwell_step!(state, method, workspace, tstep)
            catch e
                attrs(h5)["status"] = "failed at step $s: $(nameof(typeof(e)))"
                rethrow()
            end
            store!(s + 1)
        end
        attrs(h5)["status"] = "ok"
    end

    return state
end
