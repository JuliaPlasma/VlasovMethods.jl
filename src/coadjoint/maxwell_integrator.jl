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

CFL-free exact-Lie–Poisson split-step time integrator for [`CoadjointMaxwellState`](@ref) (1D2V),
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
This removes the light-speed CFL limit and, on [`CoadjointFourierBasis`](@ref),
[`CoadjointFourierBasis2D`](@ref), and [`CoadjointFourierBasis3D`](@ref), the plasma-frequency step
limit of the spatially uniform (``k = 0``) plasma oscillation. It does not remove the step limit of
non-uniform modes: their plasma response stays split between the potential/kinetic substeps, and
their limit depends on the grid and can lie below ``\omega_p \Delta t = 1``. On
[`CoadjointSplineBasis`](@ref), a uniform state keeps that limit too, because its rounding-level
non-uniform content grows. Setting `diamagnetic = false` keeps the vacuum electromagnetic rotation
in ``\mathcal{H}_{\mathrm{EM}}``.

Supports `order = 2` (symmetric Strang splitting
``S_2(\tau) = \Phi_{\mathrm{EM}}(\tau/2) \circ \Phi_V(\tau/2) \circ \Phi_{T_1}(\tau) \circ \Phi_V(\tau/2) \circ \Phi_{\mathrm{EM}}(\tau/2)``
in 1D2V,
``S_2(\tau) = \Phi_{\mathrm{EM}}(\tau/2) \circ \Phi_\phi(\tau/2) \circ \Phi_x(\tau/2) \circ \Phi_y(\tau) \circ \Phi_x(\tau/2) \circ \Phi_\phi(\tau/2) \circ \Phi_{\mathrm{EM}}(\tau/2)``
in 2D2V, and
``S_2(\tau) = \Phi_{\mathrm{EM}}(\tau/2) \circ \Phi_\phi(\tau/2) \circ \Phi_x(\tau/2) \circ \Phi_y(\tau/2) \circ \Phi_z(\tau) \circ \Phi_y(\tau/2) \circ \Phi_x(\tau/2) \circ \Phi_\phi(\tau/2) \circ \Phi_{\mathrm{EM}}(\tau/2)``
in 3D3V) and `order = 4` (symmetric Yoshida triple-jump composition
``S_2(w_1 \tau) \circ S_2(w_0 \tau) \circ S_2(w_1 \tau)``).

On [`CoadjointSplineBasis`](@ref), ``\Phi_V`` is a midpoint Padé-[2/2] approximation, not exact:
its Picard iteration uses tolerance `tol` (default `nothing`, resolving to `64 * eps(T)` in
`T = eltype(st)`) and budget `max_iterations`. Throws `ArgumentError` unless `order ∈ (2, 4)`,
`tol === nothing` or finite non-`Bool` `tol ≥ 0`, and non-`Bool` `1 ≤ max_iterations ≤ typemax(Int32)`.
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

struct _MaxwellFourierWorkspaceData{T <: AbstractFloat, PFU, PBU, PF1, PB1}
    ω_em::Vector{T}
    n::Vector{T}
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
end

struct _MaxwellSplineWorkspaceData{T <: AbstractFloat, PFU, PBU, PF1, PB1, FL}
    D_imag::Vector{T}
    ω_em::Vector{T}
    Ψ_q::Matrix{Complex{T}}
    A2_q::Vector{T}
    w_n::Vector{T}
    w_j2::Vector{T}
    j2_n::Vector{T}
    b_load::Vector{T}
    rhs_pois::Vector{T}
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
    RHS::Matrix{Complex{T}}
    RHS_lu::Matrix{ComplexF64}
    C_lu::Matrix{ComplexF64}
    q_nz_ptr::Vector{Int}
    q_nz_idx::Vector{Int}
    q_nz_wt::Vector{T}
    V_nz::Vector{T}
    A1::SparseMatrixCSC{ComplexF64, Int}
    A2::SparseMatrixCSC{ComplexF64, Int}
    B1::SparseMatrixCSC{Complex{T}, Int}
    B2::SparseMatrixCSC{Complex{T}, Int}
    F1::FL
    F2::FL
    plan_fft_U::PFU
    plan_ifft_U::PBU
    plan_fft_1d::PF1
    plan_ifft_1d::PB1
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

function _build_maxwell_workspace_data(
        basis::CoadjointFourierBasis{T}, R_tot::Int, ::Int) where {T}
    N = basis.N
    ω_em = abs.(basis.k)
    n = Vector{T}(undef, N)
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
        ω_em, n, ϕ, J2, buf1_c, buf2_c, hat1, hat2,
        U_backup, A2_backup, E2_backup,
        plan_fft_U, plan_ifft_U, plan_fft_1d, plan_ifft_1d)
end

function _build_maxwell_workspace_data(
        basis::CoadjointSplineBasis{T}, R_tot::Int, r_max::Int) where {T}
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
    rhs_pois = Vector{T}(undef, N)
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
    RHS = Matrix{Complex{T}}(undef, N, r_max)
    RHS_lu = Matrix{ComplexF64}(undef, N, r_max)
    C_lu = Matrix{ComplexF64}(undef, N, r_max)

    q_nz_ptr, q_nz_idx, q_nz_wt = _build_spline_potential_table(basis)
    V_nz = zeros(T, nnz_M)

    A1 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), ComplexF64.(nonzeros(M)))
    A2 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), ComplexF64.(nonzeros(M)))
    B1 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), zeros(Complex{T}, nnz_M))
    B2 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), zeros(Complex{T}, nnz_M))
    F1 = lu(A1)
    F2 = lu(A2)

    return _MaxwellSplineWorkspaceData(
        D_imag, ω_em, Ψ_q, A2_q, w_n, w_j2, j2_n, b_load, rhs_pois,
        ϕ_n, ϕ_next, ϕ_bar, ϕ_prev, ϕ_q, V_q,
        buf1_c, buf2_c, hat1, hat2,
        U_backup, A2_backup, E2_backup, C_next, C_tmp, RHS, RHS_lu, C_lu,
        q_nz_ptr, q_nz_idx, q_nz_wt, V_nz, A1, A2, B1, B2, F1, F2,
        plan_fft_U, plan_ifft_U, plan_fft_1d, plan_ifft_1d)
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
    CoadjointMaxwellWorkspace(st::CoadjointMaxwellState)
    CoadjointMaxwellWorkspace(st::CoadjointMaxwellState2D)
    CoadjointMaxwellWorkspace(st::CoadjointMaxwellState3D)
    CoadjointMaxwellWorkspace(basis::CoadjointFourierBasis3D{T}, rank::Integer; q = -one(T), B0 = zero(T))

Preallocated workspace for [`coadjoint_maxwell_step!`](@ref) matching the spatial basis, charge
`q`, external magnetic field `B0`, and orbital dimensions of `st` (plus canonical ``p_2`` quadrature `(p2_nodes, p2_weights)`
and `slice_ranges` for 1D2V [`CoadjointMaxwellState`](@ref)).

Stores all field/orbital scratch buffers, batched FFTW plans, and rollback backups (`U_backup`,
`A2_backup`, `E2_backup` in 1D2V; `U_backup`, `Ax_backup`, `Ay_backup`, `Ex_perp_backup`,
`Ey_perp_backup` in 2D2V; `U_backup`, `Ax_backup`, `Ay_backup`, `Az_backup`, `Ex_perp_backup`,
`Ey_perp_backup`, `Ez_perp_backup` in 3D3V). On [`CoadjointSplineBasis`](@ref), also precomputes
the circulant derivative eigenvalues `D_imag`, bare electromagnetic dispersion frequencies `ω_em`,
sparse potential assembly quadrature tables, Padé-[2/2] sparse matrices (`A1`, `A2`, `B1`, `B2`)
sharing `basis.M`'s sparsity pattern, and reusable UMFPACK factorisations with `ComplexF64` solve
buffers for `Float32` compatibility.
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
            T, BT}) where {
            T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}}
        _check_maxwell_state_shapes(st, "CoadjointMaxwellWorkspace")
        R_tot = size(st.U, 2)
        r_max = maximum(length, st.slice_ranges)
        data = _build_maxwell_workspace_data(st.basis, R_tot, r_max)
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

@noinline function _throw_maxwell_phase_overflow(
        kind::AbstractString, ::Type{T}) where {T}
    throw(ErrorException("coadjoint_maxwell_step!: $kind phase overflowed in $T"))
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
        isfinite(θ1) || _throw_maxwell_phase_overflow("EM longitudinal", T)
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
            isfinite(θ) || _throw_maxwell_phase_overflow("EM transverse", T)
            s, c = sincos(θ)
            hat1[m] = c * a_old - (s / ω) * e_old
            hat2[m] = c * e_old + (ω * s) * a_old
        end
    end

    mul!(buf1_c, data.plan_ifft_1d, hat1)
    mul!(buf2_c, data.plan_ifft_1d, hat2)
    @inbounds for j in 1:N
        a2j = real(buf1_c[j])
        e2j = real(buf2_c[j])
        isfinite(a2j) && isfinite(e2j) ||
            _throw_maxwell_overflow("EM transverse update", T)
        A2[j] = a2j
        E2[j] = e2j
    end
    return nothing
end

# Exact Fourier potential and transverse-current kick Φ_V(τ).
function _maxwell_fourier_step_V!(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        data::_MaxwellFourierWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: AbstractFloat}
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

    n = data.n
    ϕ = data.ϕ
    J2 = data.J2
    buf1_c = data.buf1_c
    hat1 = data.hat1
    hat2 = data.hat2
    inv_hx = inv(basis.hx)
    q_inv_hx = q * inv_hx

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
        n[j] = nj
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

    @inbounds for j in 1:N
        e2_new = E2[j] - τ_sub * J2[j]
        if diamagnetic
            e2_new -= τ_sub * ωp2 * A2[j]
        end
        isfinite(e2_new) || _throw_maxwell_overflow("Fourier E2 update", T)
        E2[j] = e2_new
    end

    hbar = basis.hbar
    @inbounds for (l, rng) in enumerate(slice_ranges)
        p2l = p2_nodes[l]
        for j in 1:N
            v2 = p2l - q * A2[j]
            V_jl = q * ϕ[j] + (v2 * T(0.5)) * v2
            iszero(V_jl) && continue
            θ = -(τ_sub * V_jl) / hbar
            isfinite(θ) || _throw_maxwell_phase_overflow("Fourier potential kick", T)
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
        data::_MaxwellFourierWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: AbstractFloat}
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
            isfinite(θ) || _throw_maxwell_phase_overflow("Fourier kinetic", T)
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
    if diamagnetic
        e1_new -= τ_sub * ωp2 * st.A1_bar
    end
    isfinite(e1_new) || _throw_maxwell_overflow("Fourier E1_bar update", T)
    st.E1_bar = e1_new
    return nothing
end

function _maxwell_strang_substep!(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}},
        data::_MaxwellFourierWorkspaceData{T},
        τ_sub::T, ωp2::T, ωp::T, diamagnetic::Bool, ::T, ::Int) where {T <: AbstractFloat}
    half_τ = T(0.5) * τ_sub
    _maxwell_step_EM!(st, data, half_τ, ωp, diamagnetic)
    _maxwell_fourier_step_V!(st, data, half_τ, ωp2, diamagnetic)
    _maxwell_fourier_step_T1!(st, data, τ_sub, ωp2, diamagnetic)
    _maxwell_fourier_step_V!(st, data, half_τ, ωp2, diamagnetic)
    _maxwell_step_EM!(st, data, half_τ, ωp, diamagnetic)
    return nothing
end

# Planned spline density and Poisson potential evaluation.
function _maxwell_spline_density_potential!(ϕ_out::Vector{T},
        data::_MaxwellSplineWorkspaceData{T}, basis::CoadjointSplineBasis{T},
        C::Matrix{Complex{T}}, Λ::Vector{T}, q::T) where {T <: AbstractFloat}
    Ψ_q = data.Ψ_q
    w_n = data.w_n
    b_load = data.b_load
    rhs_pois = data.rhs_pois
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
        rhs_pois[i] = ri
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
        τ_sub::T, ωp2::T, diamagnetic::Bool, tol_T::T,
        max_iterations::Int) where {T <: AbstractFloat}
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
    RHS = data.RHS
    RHS_lu = data.RHS_lu
    C_lu = data.C_lu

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
                vq = q * ϕ_q[q_idx] + (v2 * T(0.5)) * v2
                isfinite(vq) || _throw_maxwell_overflow("spline potential", T)
                V_q[q_idx] = vq
            end
            V_nz = _assemble_maxwell_spline_potential!(data)
            @inbounds for k in 1:nnz_M
                mk = Complex{T}(M_nz[k])
                vk = V_nz[k]
                a1 = mk + c_a1 * vk
                b1 = mk + c_b1 * vk
                a2 = mk + c_a2 * vk
                b2 = mk + c_b2 * vk
                if !(isfinite(vk) && isfinite(a1) && isfinite(b1) &&
                     isfinite(a2) && isfinite(b2))
                    _throw_maxwell_overflow("spline Padé matrix", T)
                end
                A1_nz[k] = ComplexF64(a1)
                B1_nz[k] = b1
                A2_nz[k] = ComplexF64(a2)
                B2_nz[k] = b2
            end

            C_l = view(C, :, rng)
            C_next_l = view(C_next, :, rng)
            C_tmp_l = view(C_tmp, :, 1:r_l)
            RHS_l = view(RHS, :, 1:r_l)
            RHS_lu_l = view(RHS_lu, :, 1:r_l)
            C_lu_l = view(C_lu, :, 1:r_l)

            mul!(RHS_l, B1_sp, C_l)
            copyto!(RHS_lu_l, RHS_l)
            lu!(F1, A1_sp)
            ldiv!(C_lu_l, F1, RHS_lu_l)
            copyto!(C_tmp_l, C_lu_l)

            mul!(RHS_l, B2_sp, C_tmp_l)
            copyto!(RHS_lu_l, RHS_l)
            lu!(F2, A2_sp)
            ldiv!(C_lu_l, F2, RHS_lu_l)
            copyto!(C_next_l, C_lu_l)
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
                e2_new = E2[i] - τ_sub * real(buf1_c[i])
                if diamagnetic
                    e2_new -= τ_sub * ωp2 * A2[i]
                end
                isfinite(e2_new) || _throw_maxwell_overflow("spline E2 update", T)
                E2[i] = e2_new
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
        data::_MaxwellSplineWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: AbstractFloat}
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
        isfinite(θ) || _throw_maxwell_phase_overflow("spline kinetic", T)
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
    if diamagnetic
        e1_new -= τ_sub * ωp2 * st.A1_bar
    end
    isfinite(e1_new) || _throw_maxwell_overflow("spline E1_bar update", T)
    st.E1_bar = e1_new
    return nothing
end

function _maxwell_strang_substep!(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}},
        data::_MaxwellSplineWorkspaceData{T},
        τ_sub::T, ωp2::T, ωp::T, diamagnetic::Bool, tol_T::T,
        max_iterations::Int) where {T <: AbstractFloat}
    half_τ = T(0.5) * τ_sub
    _maxwell_step_EM!(st, data, half_τ, ωp, diamagnetic)
    _maxwell_spline_step_V!(st, data, half_τ, ωp2, diamagnetic, tol_T, max_iterations)
    _maxwell_spline_step_T1!(st, data, τ_sub, ωp2, diamagnetic)
    _maxwell_spline_step_V!(st, data, half_τ, ωp2, diamagnetic, tol_T, max_iterations)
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
            _maxwell_strang_substep!(st, data, τ_T, ωp2, ωp, dia, tol_T, max_it)
        else
            w1, w0 = _yoshida_weights(T)
            _maxwell_strang_substep!(st, data, w1 * τ_T, ωp2, ωp, dia, tol_T, max_it)
            _maxwell_strang_substep!(st, data, w0 * τ_T, ωp2, ωp, dia, tol_T, max_it)
            _maxwell_strang_substep!(st, data, w1 * τ_T, ωp2, ωp, dia, tol_T, max_it)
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
form allocates a temporary [`CoadjointMaxwellWorkspace`](@ref).

Before any write, validates state array shapes, workspace compatibility (basis kind, element type,
length, domain, `hbar`, spline degree, `q`, `p2_nodes`, `p2_weights`, `slice_ranges`, and column
count), finiteness of `τ` and `method.tol` in `T = eltype(st)`, finiteness of `st.U`, `st.Λ`,
`st.A1_bar`, `st.E1_bar`, `st.A2`, `st.E2`, and non-negativity of `st.Λ`. Throws
`DimensionMismatch` on array shape mismatches and `ArgumentError` on all other invalid inputs. A
zero step (`τ == 0`) returns `st` unchanged; negative `τ` steps backward in time.

Recomputes ``\omega_p^2 = q^2 \sum \Lambda / L`` dynamically from `st.Λ` on each step. If any
phase evaluation or field update overflows or the spline Padé-[2/2] Picard iteration fails to
converge within `method.max_iterations`, rolls back all five mutable fields (`U`, `A1_bar`,
`E1_bar`, `A2`, `E2`) to their exact pre-step values and throws `ErrorException`.

Evaluates in plain `T` arithmetic and does not rescale intermediate quantities, so a step, state,
or domain whose phases, plasma frequency, potentials, or fields approach `floatmin(T)` or
`floatmax(T)` (reached easily in `Float16`) can underflow or overflow; an overflow throws and rolls
back as above.
"""
function coadjoint_maxwell_step!(st::CoadjointMaxwellState{T},
        method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace,
        τ::Real) where {T <: AbstractFloat}
    _check_maxwell_workspace(st, ws, "coadjoint_maxwell_step!")
    τ_T = _finite_step(τ, T)
    tol_T = _resolve_coadjoint_tol(method.tol, T, "coadjoint_maxwell_step!")
    _check_maxwell_state_finite(st, "coadjoint_maxwell_step!")
    iszero(τ_T) && return st
    return _coadjoint_maxwell_step_impl!(st, method, ws, τ_T, tol_T)
end

function coadjoint_maxwell_step!(
        st::CoadjointMaxwellState, method::CoadjointMaxwellSplitting, τ::Real)
    return coadjoint_maxwell_step!(st, method, CoadjointMaxwellWorkspace(st), τ)
end

function _validate_maxwell_integrator_args(st::CoadjointMaxwellState,
        ws::CoadjointMaxwellWorkspace, tspan::Tuple{Real, Real}, tstep::Real)
    _check_maxwell_workspace(st, ws, "CoadjointMaxwellIntegrator")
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

Throws `DimensionMismatch` on invalid state array shapes and `ArgumentError` for an incompatible
workspace, a non-finite or non-positive step, a non-finite or reversed span, a span of
`typemax(Int)` steps or more, or a time grid `t₀:tstep:t₁` that does not increase strictly in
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
        t₀, t₁, Δt = _validate_maxwell_integrator_args(st, workspace, tspan, tstep)
        return new{ST, MT, WT, typeof(Δt)}(st, method, workspace, (t₀, t₁), Δt)
    end
end

function CoadjointMaxwellIntegrator(st::CoadjointMaxwellState,
        method::CoadjointMaxwellSplitting, tspan::Tuple{Real, Real}, tstep::Real)
    return CoadjointMaxwellIntegrator(
        st, method, CoadjointMaxwellWorkspace(st), tspan, tstep)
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
