function _validate_splitting(
        order::Integer, tol::Union{Nothing, Real}, max_iterations::Integer)
    (order == 2 || order == 4) || throw(ArgumentError(
        "CoadjointSplitting: order must be 2 or 4, got $order"))
    if tol !== nothing
        (isfinite(tol) && tol >= zero(tol)) || throw(ArgumentError(
            "CoadjointSplitting: tol must be finite and ≥ 0, got $tol"))
    end
    (1 <= max_iterations <= typemax(Int32)) || throw(ArgumentError(
        "CoadjointSplitting: max_iterations must lie in 1:$(typemax(Int32)), got $max_iterations"))
    return Int(order), Int(max_iterations)
end

@doc raw"""
    CoadjointSplitting(; order = 2, tol = nothing, max_iterations = 20)
    CoadjointSplitting(order; tol = nothing, max_iterations = 20)

CFL-free exact-Lie–Poisson split-step time integrator for [`CoadjointOrbitDistribution`](@ref).

Supports `order = 2` (symmetric Strang splitting) and `order = 4` (symmetric Yoshida triple-jump
composition of Strang substeps with weights ``w_1 = (2 - 2^{1/3})^{-1}`` and
``w_0 = -2^{1/3} w_1``). The velocity sets no limit on the step, but the splitting is unstable for a
step of the order of the inverse plasma frequency. The substeps:

  - On [`CoadjointFourierBasis`](@ref), each Strang substep composes exact unitary potential kicks
    and exact unitary Fourier kinetic drift ``V(\tau/2) \circ T(\tau) \circ V(\tau/2)``.
  - On [`CoadjointSineBasis`](@ref), each Strang substep composes the same exact unitary
    potential kicks with exact unitary DST-I kinetic drift.
  - On [`CoadjointSplineBasis`](@ref), each Strang substep composes an exact-``M``-unitary
    midpoint Padé-[2/2] potential substep with an exact circulant FFT kinetic exponential
    ``V_{\mathrm{Padé}[2/2]}(\tau/2) \circ T_{\exp}(\tau) \circ V_{\mathrm{Padé}[2/2]}(\tau/2)``.

The midpoint potential Picard iteration on [`CoadjointSplineBasis`](@ref) uses tolerance `tol`
and iteration budget `max_iterations`. When `tol === nothing` (default), each step resolves
`tol = 64 * eps(T)` in the element type `T` of the distribution.

Throws an `ArgumentError` unless `order ∈ (2, 4)`, `tol === nothing` or finite `tol ≥ 0`, and
`1 ≤ max_iterations ≤ typemax(Int32)`.
"""
struct CoadjointSplitting{TT <: Union{Nothing, Real}}
    order::Int
    tol::TT
    max_iterations::Int

    function CoadjointSplitting(order::Integer, tol::TT,
            max_iterations::Integer) where {TT <: Union{Nothing, Real}}
        ord, max_it = _validate_splitting(order, tol, max_iterations)
        return new{TT}(ord, tol, max_it)
    end
end

function CoadjointSplitting(; order::Integer = 2,
        tol::Union{Nothing, Real} = nothing, max_iterations::Integer = 20)
    return CoadjointSplitting(order, tol, max_iterations)
end

function CoadjointSplitting(order::Integer;
        tol::Union{Nothing, Real} = nothing, max_iterations::Integer = 20)
    return CoadjointSplitting(order, tol, max_iterations)
end

struct _FourierWorkspaceData{T <: AbstractFloat, PFU, PBU, PF1, PB1}
    ϕ::Vector{T}
    ρ_c::Vector{Complex{T}}
    ρ_hat::Vector{Complex{T}}
    ϕ_hat::Vector{Complex{T}}
    ϕ_c::Vector{Complex{T}}
    U_backup::Matrix{Complex{T}}
    plan_fft_U::PFU
    plan_ifft_U::PBU
    plan_fft_1d::PF1
    plan_ifft_1d::PB1
end

struct _SplineWorkspaceData{T <: AbstractFloat, PFU, PBU, PF1, PB1}
    Ψ_q::Matrix{Complex{T}}
    w_n::Vector{T}
    b_load::Vector{T}
    ϕ_n::Vector{T}
    ϕ_next::Vector{T}
    ϕ_bar::Vector{T}
    ϕ_prev::Vector{T}
    ϕ_q::Vector{T}
    buf_fft::Vector{Complex{T}}
    f_rhs::Vector{Complex{T}}
    ϕ_c::Vector{Complex{T}}
    C_backup::Matrix{Complex{T}}
    C_tmp::Matrix{Complex{T}}
    C_next::Matrix{Complex{T}}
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
end

function _build_spline_potential_table(basis::CoadjointSplineBasis{T}) where {T}
    B0 = basis.B0
    M = basis.M
    wq = basis.wq
    Nq = length(wq)
    nnz_M = length(nonzeros(M))
    M_colptr = M.colptr
    M_rowval = rowvals(M)
    B0_rowval = rowvals(B0)
    B0_nzval = nonzeros(B0)

    counts = zeros(Int, nnz_M)
    for q in 1:Nq
        r_q = nzrange(B0, q)
        for p2 in r_q
            j = B0_rowval[p2]
            c_lo = M_colptr[j]
            c_hi = M_colptr[j + 1] - 1
            for p1 in r_q
                i = B0_rowval[p1]
                k_nz = searchsortedfirst(M_rowval, i, c_lo, c_hi, Base.Order.Forward)
                if k_nz <= c_hi && M_rowval[k_nz] == i
                    counts[k_nz] += 1
                end
            end
        end
    end

    q_nz_ptr = Vector{Int}(undef, nnz_M + 1)
    q_nz_ptr[1] = 1
    @inbounds for k in 1:nnz_M
        q_nz_ptr[k + 1] = q_nz_ptr[k] + counts[k]
    end
    total = q_nz_ptr[nnz_M + 1] - 1
    q_nz_idx = Vector{Int}(undef, total)
    q_nz_wt = Vector{T}(undef, total)
    fill!(counts, 0)

    for q in 1:Nq
        w_q = wq[q]
        r_q = nzrange(B0, q)
        for p2 in r_q
            j = B0_rowval[p2]
            bj = B0_nzval[p2]
            c_lo = M_colptr[j]
            c_hi = M_colptr[j + 1] - 1
            for p1 in r_q
                i = B0_rowval[p1]
                k_nz = searchsortedfirst(M_rowval, i, c_lo, c_hi, Base.Order.Forward)
                if k_nz <= c_hi && M_rowval[k_nz] == i
                    pos = q_nz_ptr[k_nz] + counts[k_nz]
                    counts[k_nz] += 1
                    q_nz_idx[pos] = q
                    q_nz_wt[pos] = (w_q * B0_nzval[p1]) * bj
                end
            end
        end
    end

    return q_nz_ptr, q_nz_idx, q_nz_wt
end

function _build_workspace_data(basis::CoadjointFourierBasis{T}, r::Int) where {T}
    N = basis.N
    ϕ = Vector{T}(undef, N)
    ρ_c = zeros(Complex{T}, N)
    ρ_hat = zeros(Complex{T}, N)
    ϕ_hat = zeros(Complex{T}, N)
    ϕ_c = zeros(Complex{T}, N)
    U_backup = Matrix{Complex{T}}(undef, N, r)
    U_plan = zeros(Complex{T}, N, r)
    plan_fft_U = plan_fft!(U_plan, 1)
    plan_ifft_U = plan_ifft!(U_plan, 1)
    plan_fft_1d = plan_fft(ρ_c)
    plan_ifft_1d = plan_ifft(ϕ_hat)
    return _FourierWorkspaceData(
        ϕ, ρ_c, ρ_hat, ϕ_hat, ϕ_c, U_backup,
        plan_fft_U, plan_ifft_U, plan_fft_1d, plan_ifft_1d)
end

function _build_workspace_data(basis::CoadjointSplineBasis{T}, r::Int) where {T}
    N = basis.N
    Nq = length(basis.xq)
    M = basis.M
    nnz_M = length(nonzeros(M))

    Ψ_q = Matrix{Complex{T}}(undef, Nq, r)
    w_n = Vector{T}(undef, Nq)
    b_load = Vector{T}(undef, N)
    ϕ_n = Vector{T}(undef, N)
    ϕ_next = Vector{T}(undef, N)
    ϕ_bar = Vector{T}(undef, N)
    ϕ_prev = Vector{T}(undef, N)
    ϕ_q = Vector{T}(undef, Nq)
    buf_fft = zeros(Complex{T}, N)
    f_rhs = zeros(Complex{T}, N)
    ϕ_c = zeros(Complex{T}, N)

    C_backup = Matrix{Complex{T}}(undef, N, r)
    C_tmp = Matrix{Complex{T}}(undef, N, r)
    C_next = Matrix{Complex{T}}(undef, N, r)

    q_nz_ptr, q_nz_idx, q_nz_wt = _build_spline_potential_table(basis)
    V_nz = zeros(T, nnz_M)

    # Preserve M's exact structural sparsity pattern (never broadcast over zeroed sparse matrices).
    A1 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), Complex{T}.(nonzeros(M)))
    A2 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), Complex{T}.(nonzeros(M)))
    B1 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), zeros(Complex{T}, nnz_M))
    B2 = SparseMatrixCSC(N, N, copy(M.colptr), copy(M.rowval), zeros(Complex{T}, nnz_M))
    F1 = CyclicBandedLU(A1)
    F2 = CyclicBandedLU(A2)

    U_plan = zeros(Complex{T}, N, r)
    plan_fft_U = plan_fft!(U_plan, 1)
    plan_ifft_U = plan_ifft!(U_plan, 1)
    plan_fft_1d = plan_fft(buf_fft)
    plan_ifft_1d = plan_ifft(f_rhs)

    return _SplineWorkspaceData(
        Ψ_q, w_n, b_load, ϕ_n, ϕ_next, ϕ_bar, ϕ_prev, ϕ_q,
        buf_fft, f_rhs, ϕ_c, C_backup, C_tmp, C_next,
        q_nz_ptr, q_nz_idx, q_nz_wt, V_nz, A1, A2, B1, B2, F1, F2,
        plan_fft_U, plan_ifft_U, plan_fft_1d, plan_ifft_1d)
end

function _validate_workspace_rank(N::Int, rank::Integer)
    (1 <= rank <= N) || throw(ArgumentError(
        "CoadjointWorkspace: rank must lie in 1:$N, got $rank"))
    return Int(rank)
end

@doc raw"""
    AbstractCoadjointBasis2D{T <: AbstractFloat}

Abstract supertype of 2D periodic spatial bases for the 2D2V coadjoint-orbit density-operator
representation ``\rho = U \Lambda U^\dagger`` in floating-point precision `T`.

The concrete subtype is [`CoadjointFourierBasis2D`](@ref). It bounds the basis parameter of
[`CoadjointWorkspace`](@ref) together with [`AbstractCoadjointBasis`](@ref) and
[`AbstractCoadjointBasis3D`](@ref).
"""
abstract type AbstractCoadjointBasis2D{T <: AbstractFloat} end

@doc raw"""
    AbstractCoadjointBasis3D{T <: AbstractFloat}

Abstract supertype of 3D periodic spatial bases for the 3D3V coadjoint-orbit density-operator
representation ``\rho = U \Lambda U^\dagger`` in floating-point precision `T`.

The concrete subtype is [`CoadjointFourierBasis3D`](@ref). It bounds the basis parameter of
[`CoadjointWorkspace`](@ref) together with [`AbstractCoadjointBasis`](@ref) and
[`AbstractCoadjointBasis2D`](@ref).
"""
abstract type AbstractCoadjointBasis3D{T <: AbstractFloat} end

@doc raw"""
    CoadjointWorkspace(basis::AbstractCoadjointBasis, rank::Integer)
    CoadjointWorkspace(d::CoadjointOrbitDistribution)
    CoadjointWorkspace(basis::CoadjointFourierBasis2D{T}, rank::Integer; q = -one(T), B0 = zero(T))
    CoadjointWorkspace(d::CoadjointOrbitDistribution2D)
    CoadjointWorkspace(basis::CoadjointFourierBasis3D{T}, rank::Integer; q = -one(T), B0 = zero(T))
    CoadjointWorkspace(d::CoadjointOrbitDistribution3D)

Preallocated workspace for [`coadjoint_step!`](@ref) on `basis` and coadjoint-orbit rank `rank`.

Stores preallocated scratch arrays and FFTW plans for orbital and Poisson transforms, plus the
particle charge `q` and the external magnetic field `B0` (validated as in
[`CoadjointOrbitDistribution2D`](@ref)) for [`CoadjointFourierBasis2D`](@ref) (2D2V Vlasov–Poisson) and
[`CoadjointFourierBasis3D`](@ref) (3D3V Vlasov–Poisson, together with preallocated 1D kinetic phase
vectors). For [`CoadjointSplineBasis`](@ref), also precomputes the sparse potential assembly
quadrature table (`q_nz_ptr`, `q_nz_idx`, `q_nz_wt`), the Padé-[2/2] sparse matrices
(`A1`, `A2`, `B1`, `B2`) sharing the exact sparsity pattern of `basis.M`, and two reusable
`SimpleSplines.CyclicBandedLU` factorisations in `Complex{T}`.

Throws an `ArgumentError` unless `1 ≤ rank ≤ length(basis)` (and for 2D and 3D, `q` is finite and
nonzero in `eltype(basis)` and `B0` satisfies periodic Dirac flux quantisation or is zero).
"""
struct CoadjointWorkspace{T <: AbstractFloat,
    BT <: Union{
        AbstractCoadjointBasis{T}, AbstractCoadjointBasis2D{T}, AbstractCoadjointBasis3D{T}},
    DT}
    basis::BT
    rank::Int
    data::DT

    function CoadjointWorkspace(
            basis::BT, rank::Integer) where {
            T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}}
        r = _validate_workspace_rank(length(basis), rank)
        data = _build_workspace_data(basis, r)
        return new{T, BT, typeof(data)}(basis, r, data)
    end

    function CoadjointWorkspace(basis::BT, rank::Int,
            data::DT) where {
            T <: AbstractFloat,
            BT <: Union{AbstractCoadjointBasis2D{T}, AbstractCoadjointBasis3D{T}}, DT}
        return new{T, BT, DT}(basis, rank, data)
    end
end

function CoadjointWorkspace(d::CoadjointOrbitDistribution)
    return CoadjointWorkspace(d.basis, size(d.U, 2))
end

_resolve_coadjoint_tol(::Nothing, ::Type{T}) where {T <: AbstractFloat} = T(64) * eps(T)

function _resolve_coadjoint_tol(tol::Real, ::Type{T}) where {T <: AbstractFloat}
    tol_T = convert(T, tol)
    (isfinite(tol_T) && tol_T >= zero(T)) || throw(ArgumentError(
        "coadjoint_step!: tol must convert to a finite non-negative $T, " *
        "got $tol (converted to $tol_T)"))
    return tol_T
end

function _check_coadjoint_workspace(d::CoadjointOrbitDistribution{TD},
        ws::CoadjointWorkspace{TW},
        context::AbstractString = "coadjoint_step!") where {TD, TW}
    _check_distribution_shape(d, context)
    if nameof(typeof(ws.basis)) !== nameof(typeof(d.basis))
        throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "distribution basis kind ($(nameof(typeof(d.basis))))"))
    end
    TD === TW || throw(ArgumentError(
        "$context: workspace element type $TW does not match distribution element type $TD"))
    length(ws.basis) == length(d.basis) || throw(ArgumentError(
        "$context: workspace basis length $(length(ws.basis)) does not match " *
        "distribution basis length $(length(d.basis))"))
    ws.basis.domain == d.basis.domain || throw(ArgumentError(
        "$context: workspace domain $(ws.basis.domain) does not match " *
        "distribution domain $(d.basis.domain)"))
    ws.basis.hbar == d.basis.hbar || throw(ArgumentError(
        "$context: workspace hbar $(ws.basis.hbar) does not match " *
        "distribution hbar $(d.basis.hbar)"))
    if d.basis isa CoadjointSplineBasis && ws.basis isa CoadjointSplineBasis
        degree(ws.basis.xbasis) == degree(d.basis.xbasis) || throw(ArgumentError(
            "$context: workspace spline degree $(degree(ws.basis.xbasis)) does not match " *
            "distribution spline degree $(degree(d.basis.xbasis))"))
    end
    r = size(d.U, 2)
    ws.rank == r || throw(ArgumentError(
        "$context: workspace rank $(ws.rank) does not match distribution rank $r"))
    return nothing
end

# Zero-allocation planned density and potential evaluation on a Fourier basis.
function _fourier_density_potential!(data::_FourierWorkspaceData{T},
        basis::CoadjointFourierBasis{T}, U::Matrix{Complex{T}}, Λ::Vector{T}) where {T}
    N, r = size(U)
    ϕ = data.ϕ
    ρ_c = data.ρ_c
    ρ_hat = data.ρ_hat
    ϕ_hat = data.ϕ_hat
    ϕ_c = data.ϕ_c
    inv_hx = inv(basis.hx)

    @inbounds for j in 1:N
        s = zero(T)
        for a in 1:r
            s += Λ[a] * abs2(U[j, a])
        end
        ρj = s * inv_hx
        ρ_c[j] = Complex{T}(ρj)
    end
    mul!(ρ_hat, data.plan_fft_1d, ρ_c)
    G_hat = basis.G_hat
    @inbounds for m in 1:N
        ϕ_hat[m] = ρ_hat[m] * G_hat[m]
    end
    mul!(ϕ_c, data.plan_ifft_1d, ϕ_hat)
    @inbounds for j in 1:N
        ϕ[j] = real(ϕ_c[j])
    end
    return ϕ
end

@noinline function _throw_phase_overflow(kind::AbstractString, ::Type{T}) where {T}
    throw(ErrorException("coadjoint_step!: $kind phase overflowed in $T"))
end

# Potential kick U_ja ↦ exp(-i τ_kick ϕ_j / ħ) U_ja on the grid of a 1D Fourier or sine basis;
# `kind` names the kick in the overflow message.
function _potential_kick!(U::Matrix{Complex{T}}, ϕ::Vector{T},
        hbar::T, τ_kick::T, kind::String) where {T}
    N, r = size(U)
    @inbounds for j in 1:N
        ϕj = ϕ[j]
        iszero(ϕj) && continue
        θ = -(τ_kick * ϕj) / hbar
        isfinite(θ) || _throw_phase_overflow(kind, T)
        p = cis(θ)
        for a in 1:r
            U[j, a] *= p
        end
    end
    return nothing
end

function _coadjoint_potential_step!(U::Matrix{Complex{T}}, Λ::Vector{T},
        basis::CoadjointFourierBasis{T}, data::_FourierWorkspaceData{T},
        τ_kick::T, reuse_potential::Bool = false) where {T}
    ϕ = reuse_potential ? data.ϕ : _fourier_density_potential!(data, basis, U, Λ)
    _potential_kick!(U, ϕ, basis.hbar, τ_kick, "Fourier potential kick")
    return nothing
end

function _coadjoint_kinetic_step!(U::Matrix{Complex{T}},
        basis::CoadjointFourierBasis{T}, data::_FourierWorkspaceData{T},
        τ_sub::T) where {T}
    N, r = size(U)
    hbar = basis.hbar
    mul!(U, data.plan_fft_U, U)
    T_kin = basis.T_kin
    @inbounds for m in 1:N
        tm = T_kin[m]
        iszero(tm) && continue
        θ = -(τ_sub * tm) / hbar
        isfinite(θ) || _throw_phase_overflow("Fourier kinetic", T)
        p = cis(θ)
        for a in 1:r
            U[m, a] *= p
        end
    end
    mul!(U, data.plan_ifft_U, U)
    return nothing
end

function _strang_substep!(U::Matrix{Complex{T}}, Λ::Vector{T},
        basis::CoadjointFourierBasis{T}, data::_FourierWorkspaceData{T},
        τ_sub::T, reuse_potential::Bool = false) where {T}
    half_τ = T(0.5) * τ_sub
    _coadjoint_potential_step!(U, Λ, basis, data, half_τ, reuse_potential)
    _coadjoint_kinetic_step!(U, basis, data, τ_sub)
    _coadjoint_potential_step!(U, Λ, basis, data, half_τ, false)
    return nothing
end

# Zero-allocation planned density and potential evaluation on a periodic B-spline basis.
function _spline_density_potential!(ϕ_out::Vector{T}, data::_SplineWorkspaceData{T},
        basis::CoadjointSplineBasis{T}, C::Matrix{Complex{T}}, Λ::Vector{T}) where {T}
    Ψ_q = data.Ψ_q
    w_n = data.w_n
    b_load = data.b_load
    buf_fft = data.buf_fft
    f_rhs = data.f_rhs
    ϕ_c = data.ϕ_c

    Nq, r = size(Ψ_q)
    N = basis.N
    mul!(Ψ_q, basis.B0T, C)
    wq = basis.wq
    @inbounds for q in 1:Nq
        s = zero(T)
        for a in 1:r
            s += Λ[a] * abs2(Ψ_q[q, a])
        end
        w_n[q] = wq[q] * s
    end
    mul!(b_load, basis.B0, w_n)
    n0 = sum(b_load) / basis.L
    m_int = basis.m_int
    @inbounds for i in 1:N
        ri = b_load[i] - n0 * m_int[i]
        buf_fft[i] = Complex{T}(ri)
    end
    mul!(f_rhs, data.plan_fft_1d, buf_fft)
    K_pinv_eig = basis.K_pinv_eig
    @inbounds for i in 1:N
        f_rhs[i] *= K_pinv_eig[i]
    end
    mul!(ϕ_c, data.plan_ifft_1d, f_rhs)
    @inbounds for i in 1:N
        ϕ_out[i] = real(ϕ_c[i])
    end
    return ϕ_out
end

function _assemble_spline_potential!(data::_SplineWorkspaceData{T},
        basis::CoadjointSplineBasis{T}, ϕ_bar::Vector{T}) where {T}
    ϕ_q = data.ϕ_q
    mul!(ϕ_q, basis.B0T, ϕ_bar)
    q_nz_ptr = data.q_nz_ptr
    q_nz_idx = data.q_nz_idx
    q_nz_wt = data.q_nz_wt
    V_nz = data.V_nz
    nnz_M = length(V_nz)
    @inbounds for k in 1:nnz_M
        s = zero(T)
        for p in q_nz_ptr[k]:(q_nz_ptr[k + 1] - 1)
            s += q_nz_wt[p] * ϕ_q[q_nz_idx[p]]
        end
        V_nz[k] = s
    end
    return V_nz
end

function _spline_pade22_potential!(C::Matrix{Complex{T}}, Λ::Vector{T},
        basis::CoadjointSplineBasis{T}, data::_SplineWorkspaceData{T},
        τ_kick::T, tol_T::T, max_iterations::Int) where {T}
    N = basis.N
    s_T = τ_kick / basis.hbar
    isfinite(s_T) || throw(ErrorException(
        "coadjoint_step!: scaled substep τ/hbar overflowed in $T"))

    α1 = Complex{T}(T(0.25), sqrt(T(3)) / T(12))
    α2 = conj(α1)
    c_a1 = Complex{T}(zero(T), s_T) * α1
    c_b1 = Complex{T}(zero(T), -s_T) * α2
    c_a2 = Complex{T}(zero(T), s_T) * α2
    c_b2 = Complex{T}(zero(T), -s_T) * α1

    ϕ_n = data.ϕ_n
    ϕ_next = data.ϕ_next
    ϕ_bar = data.ϕ_bar
    ϕ_prev = data.ϕ_prev
    C_tmp = data.C_tmp
    C_next = data.C_next

    M_nz = nonzeros(basis.M)
    A1 = data.A1
    A2 = data.A2
    B1 = data.B1
    B2 = data.B2
    A1_nz = nonzeros(A1)
    A2_nz = nonzeros(A2)
    B1_nz = nonzeros(B1)
    B2_nz = nonzeros(B2)
    F1 = data.F1
    F2 = data.F2
    nnz_M = length(M_nz)

    _spline_density_potential!(ϕ_n, data, basis, C, Λ)
    copyto!(ϕ_bar, ϕ_n)
    mass = sum(data.b_load)
    c_floor = sqrt(T(N)) / (T(4) * T(π) * T(π))
    phi_floor = (abs(mass) * basis.L) * c_floor
    isfinite(phi_floor) || throw(ErrorException(
        "coadjoint_step!: spline Picard floor overflowed in $T"))

    converged = false
    last_res = T(Inf)
    for _ in 1:max_iterations
        V_nz = _assemble_spline_potential!(data, basis, ϕ_bar)
        @inbounds for k in 1:nnz_M
            mk = Complex{T}(M_nz[k])
            vk = V_nz[k]
            a1 = mk + c_a1 * vk
            b1 = mk + c_b1 * vk
            a2 = mk + c_a2 * vk
            b2 = mk + c_b2 * vk
            if !(isfinite(vk) && isfinite(a1) && isfinite(b1) &&
                 isfinite(a2) && isfinite(b2))
                throw(ErrorException("coadjoint_step!: spline Padé matrix overflowed in $T"))
            end
            A1_nz[k] = a1
            B1_nz[k] = b1
            A2_nz[k] = a2
            B2_nz[k] = b2
        end

        mul!(C_tmp, B1, C)
        lu!(F1, A1)
        ldiv!(F1, C_tmp)

        mul!(C_next, B2, C_tmp)
        lu!(F2, A2)
        ldiv!(F2, C_next)

        all(isfinite, C_next) || throw(ErrorException(
            "coadjoint_step!: spline Picard iteration produced non-finite orbitals"))

        _spline_density_potential!(ϕ_next, data, basis, C_next, Λ)
        copyto!(ϕ_prev, ϕ_bar)
        @inbounds for i in 1:N
            ϕ_bar[i] = T(0.5) * (ϕ_n[i] + ϕ_next[i])
        end
        all(isfinite, ϕ_bar) || throw(ErrorException(
            "coadjoint_step!: spline Picard iteration produced non-finite potential"))

        @inbounds for i in 1:N
            ϕ_prev[i] -= ϕ_bar[i]
        end
        res = norm(ϕ_prev)
        scale = max(norm(ϕ_bar), phi_floor)
        last_res = res
        if isfinite(res) && isfinite(scale) && (iszero(res) || res / scale <= tol_T)
            copyto!(C, C_next)
            converged = true
            break
        end
    end

    converged || throw(ErrorException(
        "coadjoint_step!: spline Picard iteration failed to converge in $max_iterations " *
        "iterations (residual = $last_res, tol = $tol_T)"))
    return nothing
end

function _spline_kinetic_exp!(C::Matrix{Complex{T}}, basis::CoadjointSplineBasis{T},
        data::_SplineWorkspaceData{T}, τ_sub::T) where {T}
    N, r = size(C)
    mul!(C, data.plan_fft_U, C)
    T_eig = basis.T_eig
    @inbounds for m in 1:N
        tm = T_eig[m]
        iszero(tm) && continue
        θ = -(τ_sub * tm)
        isfinite(θ) || _throw_phase_overflow("spline kinetic", T)
        p = cis(θ)
        for a in 1:r
            C[m, a] *= p
        end
    end
    mul!(C, data.plan_ifft_U, C)
    return nothing
end

function _spline_strang_substep!(C::Matrix{Complex{T}}, Λ::Vector{T},
        basis::CoadjointSplineBasis{T}, data::_SplineWorkspaceData{T},
        τ_sub::T, tol_T::T, max_iterations::Int) where {T}
    half_τ = T(0.5) * τ_sub
    _spline_pade22_potential!(C, Λ, basis, data, half_τ, tol_T, max_iterations)
    _spline_kinetic_exp!(C, basis, data, τ_sub)
    _spline_pade22_potential!(C, Λ, basis, data, half_τ, tol_T, max_iterations)
    return nothing
end

function _yoshida_weights(::Type{T}) where {T <: AbstractFloat}
    c = cbrt(T(2))
    w1 = inv(T(2) - c)
    w0 = -c * w1
    return w1, w0
end

# Strang or Yoshida step on a 1D Fourier or sine basis; `_strang_substep!`,
# `_coadjoint_potential_step!`, and `_coadjoint_kinetic_step!` dispatch on the basis. In order 4,
# the two exact junction potential kicks merge into single kicks of `(w1 + w0) * τ_T / 2`.
# The spline basis has its own method below.
function _coadjoint_step_impl!(
        d::CoadjointOrbitDistribution{T},
        method::CoadjointSplitting,
        workspace::CoadjointWorkspace{T},
        τ_T::T, ::T) where {T <: AbstractFloat}
    U = d.U
    Λ = d.Λ
    basis = d.basis
    data = workspace.data
    # Save pre-step orbitals once so any substep failure (Strang or Yoshida) rolls back cleanly.
    copyto!(data.U_backup, U)
    try
        if method.order == 2
            _strang_substep!(U, Λ, basis, data, τ_T, false)
        else
            w1, w0 = _yoshida_weights(T)
            τ1 = w1 * τ_T
            τ0 = w0 * τ_T
            half_τ1 = T(0.5) * τ1
            τ_mid = T(0.5) * ((w1 + w0) * τ_T)
            _coadjoint_potential_step!(U, Λ, basis, data, half_τ1, false)
            _coadjoint_kinetic_step!(U, basis, data, τ1)
            _coadjoint_potential_step!(U, Λ, basis, data, τ_mid, false)
            _coadjoint_kinetic_step!(U, basis, data, τ0)
            _coadjoint_potential_step!(U, Λ, basis, data, τ_mid, false)
            _coadjoint_kinetic_step!(U, basis, data, τ1)
            _coadjoint_potential_step!(U, Λ, basis, data, half_τ1, false)
        end
    catch
        copyto!(U, data.U_backup)
        rethrow()
    end
    return d
end

function _coadjoint_step_impl!(d::CoadjointOrbitDistribution{T, <:CoadjointSplineBasis{T}},
        method::CoadjointSplitting,
        workspace::CoadjointWorkspace{T, <:CoadjointSplineBasis{T}},
        τ_T::T, tol_T::T) where {T <: AbstractFloat}
    C = d.U
    Λ = d.Λ
    basis = d.basis
    data = workspace.data
    max_it = method.max_iterations

    # Save pre-step orbitals once so any substep failure (Strang or Yoshida) rolls back cleanly.
    copyto!(data.C_backup, C)
    try
        if method.order == 2
            _spline_strang_substep!(C, Λ, basis, data, τ_T, tol_T, max_it)
        else
            w1, w0 = _yoshida_weights(T)
            _spline_strang_substep!(C, Λ, basis, data, w1 * τ_T, tol_T, max_it)
            _spline_strang_substep!(C, Λ, basis, data, w0 * τ_T, tol_T, max_it)
            _spline_strang_substep!(C, Λ, basis, data, w1 * τ_T, tol_T, max_it)
        end
    catch
        copyto!(C, data.C_backup)
        rethrow()
    end
    return d
end

@doc raw"""
    coadjoint_step!(d::CoadjointOrbitDistribution, method::CoadjointSplitting, workspace::CoadjointWorkspace, τ::Real) -> d
    coadjoint_step!(d::CoadjointOrbitDistribution, method::CoadjointSplitting, τ::Real) -> d
    coadjoint_step!(d::CoadjointOrbitDistribution2D, method::CoadjointSplitting, workspace::CoadjointWorkspace, τ::Real) -> d
    coadjoint_step!(d::CoadjointOrbitDistribution2D, method::CoadjointSplitting, τ::Real) -> d
    coadjoint_step!(d::CoadjointOrbitDistribution3D, method::CoadjointSplitting, workspace::CoadjointWorkspace, τ::Real) -> d
    coadjoint_step!(d::CoadjointOrbitDistribution3D, method::CoadjointSplitting, τ::Real) -> d

Advance the coadjoint-orbit distribution `d` (1D1V [`CoadjointOrbitDistribution`](@ref), 2D2V
[`CoadjointOrbitDistribution2D`](@ref), or 3D3V [`CoadjointOrbitDistribution3D`](@ref)) in place
by one step of length `τ` using `method` and preallocated `workspace`, and return `d`. The
three-argument convenience methods allocate a temporary [`CoadjointWorkspace`](@ref).

Before any write to `d.U`, validates that `workspace` matches `d.basis` (kind, element type,
grid size, domain(s), `hbar`, spline degree in 1D, and charge `q` and magnetic field `B0` in 2D
and 3D) and rank, that
`τ` converts to a finite value in `T = eltype(d)` (printing `τ` as given), that `method.tol`
converts to a finite non-negative `T`, and that all entries of `d.U` and `d.Λ` are finite (and
for 2D and 3D, that `d.Λ` is non-negative). Throws `DimensionMismatch` when a rebound 1D `d.U`
does not have `length(d.basis)` rows, or when `d.Λ` does not have the rank of `d.U`, and
`ArgumentError` for every other failed check. A zero step (`τ == 0`) returns `d` unchanged;
negative `τ` steps backward in time.

On [`CoadjointOrbitDistribution2D`](@ref) and [`CoadjointOrbitDistribution3D`](@ref), each Strang
substep applies the symmetric ``T(\tau/2) \circ V(\tau) \circ T(\tau/2)`` composition; `order = 4`
applies the symmetric Yoshida triple jump.

If any phase evaluation overflows (on [`CoadjointFourierBasis`](@ref),
[`CoadjointSplineBasis`](@ref), [`CoadjointSineBasis`](@ref), [`CoadjointFourierBasis2D`](@ref),
or [`CoadjointFourierBasis3D`](@ref)), an orbital becomes non-finite in 3D, the Picard floor or
an entry of a spline Padé matrix overflows, or the midpoint potential Picard iteration on
[`CoadjointSplineBasis`](@ref) fails to converge within `method.max_iterations` on any Strang or
Yoshida substep, restores `d.U` to its exact pre-step state and throws `ErrorException`.

Every method evaluates in plain `T` arithmetic without rescaling intermediate quantities, so a
step, state, or domain whose phases, potentials, Picard floor, FFTs, or density sums approach
`floatmin(T)` or `floatmax(T)` can underflow or overflow (K191 in 1D, K192 and K196 in 2D, and
K204 in 3D); an overflow throws and restores `d.U` as above.
"""
function coadjoint_step!(d::CoadjointOrbitDistribution{T}, method::CoadjointSplitting,
        workspace::CoadjointWorkspace, τ::Real) where {T <: AbstractFloat}
    _check_coadjoint_workspace(d, workspace, "coadjoint_step!")
    τ_T = _finite_step(τ, T)
    tol_T = _resolve_coadjoint_tol(method.tol, T)
    all(isfinite, d.U) || throw(ArgumentError(
        "coadjoint_step!: d.U contains non-finite entries"))
    all(isfinite, d.Λ) || throw(ArgumentError(
        "coadjoint_step!: d.Λ contains non-finite entries"))
    iszero(τ_T) && return d
    return _coadjoint_step_impl!(d, method, workspace, τ_T, tol_T)
end

function coadjoint_step!(
        d::CoadjointOrbitDistribution, method::CoadjointSplitting, τ::Real)
    return coadjoint_step!(d, method, CoadjointWorkspace(d), τ)
end

function _validate_integrator_args(d::CoadjointOrbitDistribution,
        workspace::CoadjointWorkspace, tspan::Tuple{Real, Real}, tstep::Real)
    _check_coadjoint_workspace(d, workspace, "CoadjointIntegrator")
    t₀, t₁, Δt = promote(tspan..., tstep)
    isfinite(Δt) && Δt > 0 || throw(ArgumentError(
        "CoadjointIntegrator takes a finite and positive step; got $tstep"))
    isfinite(t₀) && isfinite(t₁) && t₀ <= t₁ || throw(ArgumentError(
        "CoadjointIntegrator takes a finite span (t₀, t₁) with t₀ ≤ t₁; got $tspan"))
    (float(t₁) - float(t₀)) / float(Δt) < typemax(Int) || throw(ArgumentError(
        "CoadjointIntegrator takes a span of fewer than typemax(Int) steps; " *
        "got $tspan and the step $tstep"))
    T = eltype(d)
    m = max(abs(t₀), abs(t₁))
    Δt > 2 * (eps(T(m)) + eps(float(m))) ||
        issorted((T(t) for t in t₀:Δt:t₁); lt = <=) ||
        throw(ArgumentError(
            "CoadjointIntegrator takes a span whose times t₀:tstep:t₁ increase strictly in " *
            "the element type $T of the state; got a repeated time for $tspan and the step " *
            "$tstep"))
    return t₀, t₁, Δt
end

@doc raw"""
    CoadjointIntegrator(d::CoadjointOrbitDistribution, method::CoadjointSplitting, tspan::Tuple{Real, Real}, tstep::Real)
    CoadjointIntegrator(d::CoadjointOrbitDistribution, method::CoadjointSplitting, workspace::CoadjointWorkspace, tspan::Tuple{Real, Real}, tstep::Real)

Driver (`<: VlasovMethod`) for advancing a [`CoadjointOrbitDistribution`](@ref) `d` with
`method` over `tspan = (t₀, t₁)` with time step `tstep`. Calling [`run!`](@ref)`(int, h5file)`
advances `d` in place and writes the trajectory snapshots to `h5file`.

Throws a `DimensionMismatch` when `d.U` does not have `length(d.basis)` rows, or when `d.Λ` does
not have the rank of `d.U`. Throws an `ArgumentError` for a workspace incompatible with `d`, a step that is not finite and positive, a
span that is not finite or has `t₁ < t₀`, a span of `typemax(Int)` steps or more, or a time grid
`t₀:tstep:t₁` that does not increase strictly in `eltype(d)`.
"""
struct CoadjointIntegrator{
    DT <: CoadjointOrbitDistribution,
    MT <: CoadjointSplitting,
    WT <: CoadjointWorkspace,
    TT <: Real
} <: VlasovMethod
    d::DT
    method::MT
    workspace::WT
    tspan::Tuple{TT, TT}
    tstep::TT

    function CoadjointIntegrator(d::DT, method::MT, workspace::WT,
            tspan::Tuple{Real, Real}, tstep::Real) where {
            DT <: CoadjointOrbitDistribution, MT <: CoadjointSplitting,
            WT <: CoadjointWorkspace}
        t₀, t₁, Δt = _validate_integrator_args(d, workspace, tspan, tstep)
        return new{DT, MT, WT, typeof(Δt)}(d, method, workspace, (t₀, t₁), Δt)
    end
end

function CoadjointIntegrator(d::CoadjointOrbitDistribution, method::CoadjointSplitting,
        tspan::Tuple{Real, Real}, tstep::Real)
    return CoadjointIntegrator(d, method, CoadjointWorkspace(d), tspan, tstep)
end

@doc raw"""
    run!(int::CoadjointIntegrator, h5file)

Advance `int.d` over `t₀:tstep:t₁` in place with [`coadjoint_step!`](@ref), write the trajectory
into the HDF5 file `h5file`, and return `int.d`.

Before opening `h5file`, validates workspace compatibility, step finiteness and positivity in
`eltype(int.d)`, HDF5 datatype support for `eltype(times)` and `eltype(int.d)`, `method.tol`
finiteness, and finiteness of `d.U` and `d.Λ`, leaving any existing file unchanged on error.

Writes datasets `t` (length `nt`), `Lambda` (size `(r,)`), `U_real` and `U_imag` (size
`(N, r, nt)`), and file attributes `hbar` and `status` (`"ok"` on completion, or
`"failed at step <s>: <E>"` if step `s` throws exception type `E`). Closes `h5file` cleanly even
when a step throws.
"""
function run!(int::CoadjointIntegrator, h5file)
    (; d, method, workspace, tstep) = int
    t₀, t₁ = int.tspan
    times = t₀:tstep:t₁
    nt = length(times)
    N, r = size(d)
    _check_coadjoint_workspace(d, workspace, "run!")
    _check_run_step(d, tstep)
    DT = eltype(d)
    _check_hdf5_type(eltype(times))
    _check_hdf5_type(DT)
    _resolve_coadjoint_tol(method.tol, DT)
    all(isfinite, d.U) || throw(ArgumentError("run!: d.U contains non-finite entries"))
    all(isfinite, d.Λ) || throw(ArgumentError("run!: d.Λ contains non-finite entries"))

    h5open(h5file, "w") do h5
        attrs(h5)["hbar"] = d.basis.hbar
        h5t = create_dataset(h5, "t", eltype(times), (nt,); chunk = (1,))
        h5Λ = create_dataset(h5, "Lambda", DT, (r,))
        h5Ur = create_dataset(h5, "U_real", DT, (N, r, nt); chunk = (N, r, 1))
        h5Ui = create_dataset(h5, "U_imag", DT, (N, r, nt); chunk = (N, r, 1))
        h5Λ[:] = d.Λ

        function store!(n)
            h5t[n] = times[n]
            h5Ur[:, :, n] = real.(d.U)
            h5Ui[:, :, n] = imag.(d.U)
            return nothing
        end

        store!(1)
        for s in 1:(nt - 1)
            try
                coadjoint_step!(d, method, workspace, tstep)
            catch e
                attrs(h5)["status"] = "failed at step $s: $(nameof(typeof(e)))"
                rethrow()
            end
            store!(s + 1)
        end
        attrs(h5)["status"] = "ok"
    end

    return d
end
