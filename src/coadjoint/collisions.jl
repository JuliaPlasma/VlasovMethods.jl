function _collision_real(x::Real, ::Type{T}, name::AbstractString) where {T}
    x isa Bool && throw(ArgumentError(
        "CoadjointLindbladCollision: $name must be a real number, not a Bool"))
    x_T = convert(T, x)
    isfinite(x_T) || throw(ArgumentError(
        "CoadjointLindbladCollision: $name must be finite in $T, got $x"))
    iszero(x_T) && !iszero(x) &&
        throw(ArgumentError(
            "CoadjointLindbladCollision: $name = $x underflows to zero in $T"))
    return x_T
end

# The rate B(x) = x / (eˣ - 1) of a jump that raises the energy by x T_eq, in units of the rate for
# x = 0. B(-x) = eˣ B(x), and B(-x) - B(x) = x.
_bernoulli_rate(x::T) where {T} = iszero(x) ? one(T) : x / expm1(x)

# The amplitudes `up[j]` and `down[j]` of the thermal jumps from the momentum v[j] of a Fourier
# basis to the next higher and the next lower lattice momentum, in the (FFTW) order of basis.v:
# the square roots of the rates B(x) of the jump n → n + 1 and B(-x) of the jump back, with
# x = (E[n + 1] - E[n]) / T_eq. The rates obey detailed balance with exp(-E / T_eq), and their
# difference x makes the drift linear in the velocity. The highest momentum has no jump up and the
# lowest none down: their amplitudes are zero, so a cyclic shift carries nothing across the end of
# the lattice. One operator holds every jump up and one every jump down, so each Lᴴ L is diagonal.
# Each operator shifts the whole lattice, across v = 0 too: the coherences ρ[n + k, n], whose sum
# over n is the density mode k, then move with the populations. Operators split at v = 0 would
# destroy the coherences between the two branches, and with them the density.
function _thermal_ladder(basis::CoadjointFourierBasis{T}, T_eq::T) where {T}
    N = basis.N
    E = basis.T_kin
    idx(n) = mod(n, N) + 1
    up = zeros(T, N)
    down = zeros(T, N)
    for n in (-(N ÷ 2)):((N ÷ 2) - 2)
        i, j = idx(n), idx(n + 1)
        x = (E[j] - E[i]) / T_eq
        up[i] = sqrt(_bernoulli_rate(x))
        down[j] = sqrt(_bernoulli_rate(-x))
    end
    return up, down
end

@doc raw"""
    CoadjointLindbladCollision(basis::CoadjointFourierBasis{T}; ν::Real, T_eq::Real, rmax::Integer = length(basis), rtol::Real = zero(T))

Linear quantum Fokker–Planck (Lindblad) collision operator on the coadjoint orbit of a
[`CoadjointOrbitDistribution`](@ref) on `basis`, relaxing the momentum distribution towards the
discrete Gibbs state ``\rho_{\mathrm{eq}} \propto e^{-H_{\mathrm{kin}} / T_{\mathrm{eq}}}`` of
the kinetic energies `basis.T_kin` at temperature `T_eq`.

The collision rate `ν ≥ 0` is that of the linear Fokker–Planck operator
``\nu\, \partial_v (v f + T_{\mathrm{eq}}\, \partial_v f)``, for every ``\hbar``: the mean momentum
relaxes at ``\nu`` and the kinetic energy above equilibrium at ``2 \nu``. To leading order the
spacing ``h_v = 2 \pi \hbar / L`` of the momentum lattice, `basis.hv`, lowers the two rates by the
relative amounts ``h_v^2 / (6 T_{\mathrm{eq}})`` and ``h_v^2 / (4 T_{\mathrm{eq}})``, and a
[`coadjoint_collision_step!`](@ref) with ``m`` substeps raises them by ``\nu \Delta t / (2m)`` and
``\nu \Delta t / m``.

The generator is ``\mathcal{D}(\rho) = \nu \tfrac{T_{\mathrm{eq}}}{h_v^2} \sum_m \left(L_m \rho
L_m^\dagger - \tfrac{1}{2} \{L_m^\dagger L_m, \rho\}\right)`` with two jump operators
``L_m`` that join neighbouring momenta ``v_n = \hbar k_n`` and ``v_{n+1}`` of the lattice, one
with the jumps ``v_{n+1} \to v_n`` and one with the jumps ``v_n \to v_{n+1}``. In the momentum
representation each is a shift by one lattice momentum times a diagonal matrix, so the operator
holds the amplitudes only, ``O(N)`` numbers. With ``x = (E_{n+1} - E_n) / T_{\mathrm{eq}}`` and
``B(x) = x / (e^x - 1)``, the jump ``v_n \to v_{n+1}`` has the amplitude ``B(x)^{1/2}`` and the jump
back ``B(-x)^{1/2}``. The rates obey detailed balance, so
``\mathcal{D}(\rho_{\mathrm{eq}}) = 0``, and ``B(-x) - B(x) = x`` makes the drift linear in the
velocity.

The operator keeps the mass and the positivity of ``\rho``. It keeps the spatial density up to
``O(\hbar^2)``: the density mode ``k`` decays at the rate
``\nu \hbar^2 k^2 / (16 T_{\mathrm{eq}})``, for a state that does not reach the edge of the momentum
lattice, where the density is lost faster. It keeps neither the momentum nor the energy, which relax
at ``\nu`` and ``2 \nu`` towards the fixed equilibrium at rest.

The rank cap `rmax` must hold the Maxwellian at `T_eq`, because each substep cuts the state to
`rmax` orbitals and the step restores the mass only. With 64 modes on ``L = 4\pi``,
``\hbar = 0.375`` and ``T_{\mathrm{eq}} = 1``, over ``\nu t = 0.2`` from a Maxwellian with drift 1
and a density mode of 10 %, the cap 40 gives the momentum rate ``\nu`` to 2 % and keeps the density
mode to 1e-3, and the cap 16 misses the rate by more than 20 % and changes the density mode by more
than 5 %.

Fields:

  - `basis::CoadjointFourierBasis{T}`: spatial basis;
  - `up::Vector{T}`, `down::Vector{T}`: the amplitudes, without the factor
    ``\nu T_{\mathrm{eq}} / h_v^2`` of the rates, of the jumps from each momentum to the next higher
    and to the next lower lattice momentum, in the order of `basis.v`; zero where the lattice ends;
  - `g::Vector{T}`: the diagonal `up.^2 .+ down.^2` of ``\sum_m L_m^\dagger L_m`` in the momentum
    representation;
  - `ν::T`, `T_eq::T`: collision rate and equilibrium temperature;
  - `rmax::Int`: rank cap of the state after a collision step;
  - `rtol::T`: relative weight below which a collision step sets an orbital weight to zero.

Throws an `ArgumentError` for a `Bool` or non-finite `ν`, `T_eq` or `rtol`, for a nonzero one
that converts to zero in `T`, for `ν < 0`, `T_eq ≤ 0` or an `rtol` outside `[0, 1]`, for a `T_eq`
so small that a jump rate ``B(\pm x)`` overflows, and for a `Bool` `rmax` or one outside
`1:length(basis)`.
"""
struct CoadjointLindbladCollision{T <: AbstractFloat}
    basis::CoadjointFourierBasis{T}
    up::Vector{T}
    down::Vector{T}
    g::Vector{T}
    ν::T
    T_eq::T
    rmax::Int
    rtol::T

    function CoadjointLindbladCollision(basis::CoadjointFourierBasis{T}; ν::Real,
            T_eq::Real, rmax::Integer = length(basis),
            rtol::Real = zero(T)) where {T <: AbstractFloat}
        N = length(basis)
        ν_T = _collision_real(ν, T, "ν")
        ν_T >= zero(T) || throw(ArgumentError(
            "CoadjointLindbladCollision: ν must be ≥ 0, got $ν"))
        T_eq_T = _collision_real(T_eq, T, "T_eq")
        T_eq_T > zero(T) || throw(ArgumentError(
            "CoadjointLindbladCollision: T_eq must be > 0, got $T_eq"))
        rtol_T = _collision_real(rtol, T, "rtol")
        # Both checks: an rtol slightly above 1 rounds to one(T).
        0 <= rtol <= 1 && zero(T) <= rtol_T <= one(T) || throw(ArgumentError(
            "CoadjointLindbladCollision: rtol must lie in [0, 1], got $rtol"))
        rmax isa Bool && throw(ArgumentError(
            "CoadjointLindbladCollision: rmax must be an integer, not a Bool"))
        1 <= rmax <= N || throw(ArgumentError(
            "CoadjointLindbladCollision: rmax = $rmax must lie in 1:$N"))

        up, down = _thermal_ladder(basis, T_eq_T)
        g = abs2.(up) .+ abs2.(down)
        all(isfinite, g) || throw(ArgumentError(
            "CoadjointLindbladCollision: T_eq = $T_eq gives a jump rate that overflows in $T"))
        return new{T}(basis, up, down, g, ν_T, T_eq_T, Int(rmax), rtol_T)
    end
end

const _HEEVR_BLASINT = LinearAlgebra.BlasInt

for (heevr, elty, relty) in ((:zheevr_, :ComplexF64, :Float64),
    (:cheevr_, :ComplexF32, :Float32))
    @eval function _heevr_top!(w::Vector{$relty}, Z::Matrix{$elty}, A::Matrix{$elty},
            il::Int, isuppz::Vector{_HEEVR_BLASINT}, work::Vector{$elty},
            rwork::Vector{$relty}, iwork::Vector{_HEEVR_BLASINT},
            m_info::Vector{_HEEVR_BLASINT}, lwork::Int, lrwork::Int, liwork::Int)
        n = size(A, 1)
        ccall((LinearAlgebra.BLAS.@blasfunc($heevr), Base.liblapack_name), Cvoid,
            (Ref{UInt8}, Ref{UInt8}, Ref{UInt8}, Ref{_HEEVR_BLASINT},
                Ptr{$elty}, Ref{_HEEVR_BLASINT}, Ref{$relty}, Ref{$relty},
                Ref{_HEEVR_BLASINT}, Ref{_HEEVR_BLASINT}, Ref{$relty}, Ptr{_HEEVR_BLASINT},
                Ptr{$relty}, Ptr{$elty}, Ref{_HEEVR_BLASINT}, Ptr{_HEEVR_BLASINT},
                Ptr{$elty}, Ref{_HEEVR_BLASINT}, Ptr{$relty}, Ref{_HEEVR_BLASINT},
                Ptr{_HEEVR_BLASINT}, Ref{_HEEVR_BLASINT}, Ptr{_HEEVR_BLASINT},
                Clong, Clong, Clong),
            UInt8('V'), UInt8('I'), UInt8('U'), n,
            A, max(1, n), zero($relty), zero($relty),
            il, n, -one($relty), m_info,
            w, Z, max(1, n), isuppz,
            work, lwork, rwork, lrwork,
            iwork, liwork, pointer(m_info, 2),
            1, 1, 1)
        return nothing
    end
end

# The QR decomposition of A, and the first n columns of its unitary factor, with the caller's work
# arrays: the methods of LinearAlgebra.LAPACK allocate theirs. lwork = -1 is a workspace query.
for (geqrf, ungqr, elty) in ((:zgeqrf_, :zungqr_, :ComplexF64),
    (:cgeqrf_, :cungqr_, :ComplexF32))
    @eval function _geqrf!(A::Matrix{$elty}, τ::Vector{$elty}, work::Vector{$elty},
            info::Vector{_HEEVR_BLASINT}, lwork::Int)
        m, n = size(A)
        ccall((LinearAlgebra.BLAS.@blasfunc($geqrf), Base.liblapack_name), Cvoid,
            (Ref{_HEEVR_BLASINT}, Ref{_HEEVR_BLASINT}, Ptr{$elty}, Ref{_HEEVR_BLASINT},
                Ptr{$elty}, Ptr{$elty}, Ref{_HEEVR_BLASINT}, Ptr{_HEEVR_BLASINT}),
            m, n, A, m, τ, work, lwork, info)
        return nothing
    end
    @eval function _ungqr!(A::Matrix{$elty}, n::Int, τ::Vector{$elty}, work::Vector{$elty},
            info::Vector{_HEEVR_BLASINT}, lwork::Int)
        m = size(A, 1)
        ccall((LinearAlgebra.BLAS.@blasfunc($ungqr), Base.liblapack_name), Cvoid,
            (Ref{_HEEVR_BLASINT}, Ref{_HEEVR_BLASINT}, Ref{_HEEVR_BLASINT}, Ptr{$elty},
                Ref{_HEEVR_BLASINT}, Ptr{$elty}, Ptr{$elty}, Ref{_HEEVR_BLASINT},
                Ptr{_HEEVR_BLASINT}),
            m, n, n, A, m, τ, work, lwork, info)
        return nothing
    end
end

# The buffers of the Kraus substeps on r orbitals, with n = min(N, 3r) the rank bound of ρ': the
# weighted orbitals A (N × r), the factor B of ρ' = B Bᴴ (N × 3r), its triangular factor R (n × 3r),
# M = R Rᴴ (n × n) with r eigenvectors Z, the LAPACK work arrays, and the FFT plans of A.
struct _KrausBuffers{T <: AbstractFloat, PF, PB}
    A::Matrix{Complex{T}}
    B::Matrix{Complex{T}}
    R::Matrix{Complex{T}}
    M::Matrix{Complex{T}}
    Z::Matrix{Complex{T}}
    w::Vector{T}
    τ::Vector{Complex{T}}
    isuppz::Vector{_HEEVR_BLASINT}
    work::Vector{Complex{T}}
    rwork::Vector{T}
    iwork::Vector{_HEEVR_BLASINT}
    m_info::Vector{_HEEVR_BLASINT}
    plan_fft_A::PF
    plan_ifft_A::PB

    function _KrausBuffers(basis::CoadjointFourierBasis{T}, r::Int) where {T}
        N = length(basis)
        n = min(N, 3 * r)
        A = zeros(Complex{T}, N, r)
        B = zeros(Complex{T}, N, 3 * r)
        M = zeros(Complex{T}, n, n)
        Z = zeros(Complex{T}, n, r)
        w = zeros(T, n)
        τ = zeros(Complex{T}, n)
        isuppz = zeros(_HEEVR_BLASINT, 2 * n)
        m_info = zeros(_HEEVR_BLASINT, 2)
        work = zeros(Complex{T}, 1)
        rwork = zeros(T, 1)
        iwork = zeros(_HEEVR_BLASINT, 1)
        # LAPACK workspace queries: a length of -1 returns the optimal sizes.
        _geqrf!(B, τ, work, m_info, -1)
        lwork = Int(real(work[1]))
        _ungqr!(B, n, τ, work, m_info, -1)
        lwork = max(lwork, Int(real(work[1])))
        _heevr_top!(w, Z, M, n - r + 1, isuppz, work, rwork, iwork, m_info, -1, -1, -1)
        lwork = max(lwork, Int(real(work[1])))
        plan_fft_A = plan_fft!(A, 1)
        plan_ifft_A = plan_ifft!(A, 1)
        return new{T, typeof(plan_fft_A), typeof(plan_ifft_A)}(
            A, B, zeros(Complex{T}, n, 3 * r), M, Z, w, τ, isuppz, zeros(Complex{T}, lwork),
            zeros(T, Int(rwork[1])), zeros(_HEEVR_BLASINT, Int(iwork[1])), m_info,
            plan_fft_A, plan_ifft_A)
    end
end

@doc raw"""
    CoadjointCollisionWorkspace(coll::CoadjointLindbladCollision)

Preallocated workspace for [`coadjoint_collision_step!`](@ref) and for the collisional
[`coadjoint_step!`](@ref) with `coll`: the ``N \times 3 r_{\max}`` factor of the mixed density
matrix with `r_max = coll.rmax`, the FFT plans, the LAPACK work arrays of its QR decomposition and
of the eigenproblem of size ``\min(N, 3 r_{\max})``, a backup of the state at rank `coll.rmax`,
and the [`CoadjointWorkspace`](@ref) of rank `coll.rmax` for the collisionless substep. At a fixed
`coll.rmax` it holds ``O(N)`` numbers.
"""
struct CoadjointCollisionWorkspace{
    T <: AbstractFloat, KT <: _KrausBuffers{T}, WT <: CoadjointWorkspace{T}}
    rmax::Int
    kraus::KT
    Λ_new::Vector{T}
    U_backup::Matrix{Complex{T}}
    Λ_backup::Vector{T}
    unitary::WT

    function CoadjointCollisionWorkspace(
            coll::CoadjointLindbladCollision{T}) where {T <: AbstractFloat}
        N = length(coll.basis)
        rmax = coll.rmax
        kraus = _KrausBuffers(coll.basis, rmax)
        unitary = CoadjointWorkspace(coll.basis, rmax)
        return new{T, typeof(kraus), typeof(unitary)}(rmax, kraus, zeros(T, rmax),
            zeros(Complex{T}, N, rmax), zeros(T, rmax), unitary)
    end
end

# The columns B = [K0 A, K1 A, K2 A] of ρ' = B Bᴴ for ρ = A Aᴴ and one substep h with h max g ≤ 1/2,
# all in the momentum representation, where K0 = (1 - h g)^(1/2) is diagonal and K1 = √h L_up and
# K2 = √h L_down are cyclic shifts of a diagonal. The max guards the root against round-off only.
# h = 0 is the identity channel.
function _kraus_columns!(B::Matrix{Complex{T}}, A::Matrix{Complex{T}},
        coll::CoadjointLindbladCollision{T}, h::T) where {T}
    (; up, down, g) = coll
    N, r = size(A)
    root_h = sqrt(h)
    @inbounds for a in 1:r, j in 1:N

        B[j, a] = A[j, a] * sqrt(max(zero(T), one(T) - h * g[j]))
        s = A[j, a] * root_h
        B[j == N ? 1 : j + 1, r + a] = up[j] * s
        B[j == 1 ? N : j - 1, 2r + a] = down[j] * s
    end
    return B
end

const _MAX_COLLISION_SUBSTEPS = 100_000

# The length h / m of a substep and their number m = max(1, ⌈2 h max g⌉) for a collision step dt,
# which covers h = ν dt T_eq / hv² jumps of unit rate. With h/m max g ≤ 1/2 each momentum keeps at
# least half of its weight in a substep. h takes the form ((ν dt) / hv) (T_eq / hv), because hv²
# can underflow, and falls back to ((ν dt) T_eq / hv) / hv where T_eq / hv overflows; h is zero
# where ν dt is.
function _collision_substeps(coll::CoadjointLindbladCollision{T}, dt::T,
        context::AbstractString) where {T}
    νdt = coll.ν * dt
    iszero(νdt) && return zero(T), 1
    isfinite(νdt) || throw(ArgumentError(
        "$context: ν * dt = $(coll.ν) * $dt overflows in $T, and a collision step takes at most " *
        "$_MAX_COLLISION_SUBSTEPS substeps"))
    hv = coll.basis.hv
    t_over_hv = coll.T_eq / hv
    h = isfinite(t_over_hv) ? (νdt / hv) * t_over_hv : ((νdt * coll.T_eq) / hv) / hv
    n = 2 * h * maximum(coll.g)
    # Not n > _MAX_COLLISION_SUBSTEPS, which a NaN passes.
    n <= _MAX_COLLISION_SUBSTEPS || throw(ArgumentError(
        "$context: a collision step dt = $dt with ν = $(coll.ν) needs more than " *
        "$_MAX_COLLISION_SUBSTEPS substeps"))
    m = max(1, ceil(Int, n))
    return h / m, m
end

function _check_collision_args(d::CoadjointOrbitDistribution{T},
        coll::CoadjointLindbladCollision{T}, ws::CoadjointCollisionWorkspace{T}, dt::Real,
        context::AbstractString) where {T}
    dt isa Bool &&
        throw(ArgumentError("$context: the step must be a real number, not a Bool"))
    dt_T = convert(T, dt)
    # dt >= 0 too: a tiny negative dt rounds to -0.0 in T.
    isfinite(dt_T) && dt_T >= zero(T) && dt >= 0 || throw(ArgumentError(
        "$context: the step must be finite and ≥ 0 in $T, got $dt"))
    b = d.basis
    for (name, other) in (("collision operator", coll.basis), (
        "workspace", ws.unitary.basis))
        length(other) == length(b) && other.domain == b.domain && other.hbar == b.hbar ||
            throw(ArgumentError(
                "$context: the $name basis (N, domain, hbar) does not match the distribution's"))
    end
    ws.rmax == coll.rmax || throw(ArgumentError(
        "$context: workspace rank cap $(ws.rmax) does not match coll.rmax = $(coll.rmax)"))
    size(d.U, 1) == length(b) && size(d.U, 2) <= length(b) &&
    length(d.Λ) == size(d.U, 2) || throw(DimensionMismatch(
        "$context: d.U is $(size(d.U)) and d.Λ has length $(length(d.Λ))"))
    all(isfinite, d.U) || throw(ArgumentError("$context: d.U contains non-finite entries"))
    all(λ -> isfinite(λ) && λ >= zero(T), d.Λ) || throw(ArgumentError(
        "$context: d.Λ must be finite and non-negative"))
    return dt_T
end

@noinline function _throw_collision_failure(msg::AbstractString)
    throw(ErrorException("coadjoint_collision_step!: $msg"))
end

# The r leading eigenpairs of B Bᴴ for the factor k.B and r = size(k.A, 2): the eigenvalues in
# k.w[1:r], ascending, and the orthonormal eigenvectors in the columns of k.A. With B = Q R they
# are those of the small matrix R Rᴴ, times Q. A B of lower rank needs no case of its own, because
# Q has orthonormal columns also where columns of B are zero. B Bᴴ is relative to the largest
# weight λ_max of the state; the call throws where it is outside the range in which its eigenvalues
# keep their digits.
function _leading_eigenpairs!(k::_KrausBuffers{T}, λ_max::T) where {T}
    (; A, B, R, M, Z, work) = k
    n = size(M, 1)
    r = size(A, 2)
    _geqrf!(B, k.τ, work, k.m_info, length(work))
    @inbounds for j in axes(R, 2), i in 1:n

        R[i, j] = i <= j ? B[i, j] : zero(Complex{T})
    end
    # Upper triangle only, which is what ?heevr reads.
    LinearAlgebra.BLAS.herk!('U', 'N', one(T), R, zero(T), M)
    # The trace bounds every entry of a positive semidefinite matrix, and a NaN or an Inf in R
    # reaches it. A subnormal λ_max gives weights whose rounding loses mass.
    trace = zero(T)
    @inbounds for i in 1:n
        trace += real(M[i, i])
    end
    iszero(λ_max) || floatmin(T) <= min(λ_max, trace) && isfinite(trace) ||
        _throw_collision_failure(
            "the mixed density matrix of a positive mass is outside the normal range of $T")

    _heevr_top!(k.w, Z, M, n - r + 1, k.isuppz, work, k.rwork, k.iwork,
        k.m_info, length(work), length(k.rwork), length(k.iwork))
    iszero(k.m_info[2]) && k.m_info[1] == r ||
        _throw_collision_failure("LAPACK ?heevr failed, info = $(k.m_info[2])")

    _ungqr!(B, n, k.τ, work, k.m_info, length(work))
    mul!(A, view(B, :, 1:n), Z)
    return k
end

# Write the weighted orbitals of the leading eigenpairs of k, as many as `next` holds, into next.A,
# and return next, which can be k. The weights are relative to the largest one: at a rank cap each
# substep drops a share of them, and their product over many substeps would underflow. The step
# rescales to the mass once, at its end.
function _next_substep!(next::KT, k::KT) where {T, KT <: _KrausBuffers{T}}
    N, r = size(next.A)
    skip = size(k.A, 2) - r
    w_max = k.w[skip + r]
    w_unit = w_max > zero(T) ? w_max : one(T)
    @inbounds for a in 1:r
        s = sqrt(max(k.w[skip + a], zero(T)) / w_unit)
        for j in 1:N
            next.A[j, a] = s * k.A[j, skip + a]
        end
    end
    return next
end

# Apply ρ' = Σ_j K_j ρ K_jᴴ in m substeps h (h = 0 is the identity channel), each of which keeps the
# leading coll.rmax eigenpairs, and write those of the last one into d. Nothing is written into d
# before every check has passed.
function _kraus_recompress!(d::CoadjointOrbitDistribution{T},
        coll::CoadjointLindbladCollision{T}, h::T, m::Int,
        ws::CoadjointCollisionWorkspace{T}) where {T}
    U = d.U
    Λ = d.Λ
    N, r = size(U)
    rmax = coll.rmax
    # The channel acts on every orbital, so a state above the rank cap takes buffers of its rank.
    k = r <= rmax ? ws.kraus : _KrausBuffers(coll.basis, r)
    A = k.A

    # The weights enter relative to the largest one, so neither they nor their sum overflow.
    λ_max = maximum(Λ; init = zero(T))
    λ_unit = iszero(λ_max) ? one(T) : λ_max
    # The factors 1/√N and √N make the unnormalised forward and 1/N-scaled inverse FFTs unitary.
    sqrtN = sqrt(T(N))
    mass = zero(T)
    # Zero columns pad a state below the rank cap.
    fill!(A, zero(Complex{T}))
    @inbounds for a in 1:r
        λ = Λ[a] / λ_unit
        mass += λ
        # Take sqrt(λ) before dividing by √N so a tiny nonzero weight cannot underflow first.
        s = sqrt(λ) / sqrtN
        for j in 1:N
            A[j, a] = s * U[j, a]
        end
    end
    mul!(A, k.plan_fft_A, A)
    _kraus_columns!(k.B, A, coll, h)
    _leading_eigenpairs!(k, λ_max)
    for _ in 2:m
        k = _next_substep!(ws.kraus, k)
        _kraus_columns!(k.B, k.A, coll, h)
        _leading_eigenpairs!(k, λ_max)
    end
    A = k.A
    r_A = size(A, 2)

    # Leading eigenvalues in descending order, clamped at zero against round-off.
    Λ_new = ws.Λ_new
    @inbounds for a in 1:rmax
        Λ_new[a] = max(k.w[r_A + 1 - a], zero(T))
    end
    # The identity channel (h = 0) keeps every weight: rtol applies to a collision step only, and
    # there once, after the last substep.
    thresh = iszero(h) ? zero(T) : coll.rtol * Λ_new[1]
    @inbounds for a in 1:rmax
        if zero(T) < Λ_new[a] < thresh
            Λ_new[a] = zero(T)
        end
    end
    # Rescale to the mass before the step, against truncation and the round-off of each step.
    kept = sum(Λ_new)
    if kept > zero(T)
        # In this order each partial product is at most the rank until λ_unit enters.
        @. Λ_new = Λ_new / kept * mass * λ_unit
    end
    all(isfinite, Λ_new) || _throw_collision_failure("a new weight exceeds floatmax($T)")

    mul!(A, k.plan_ifft_A, A)
    # Both arrays exist before either field changes, so a failed allocation leaves d intact.
    U_next = r == rmax ? U : Matrix{Complex{T}}(undef, N, rmax)
    Λ_next = r == rmax ? Λ : Vector{T}(undef, rmax)
    @inbounds for a in 1:rmax, j in 1:N

        U_next[j, a] = sqrtN * A[j, r_A + 1 - a]
    end
    copyto!(Λ_next, Λ_new)
    d.U = U_next
    d.Λ = Λ_next
    return d
end

@doc raw"""
    coadjoint_collision_step!(d::CoadjointOrbitDistribution, coll::CoadjointLindbladCollision, dt::Real, ws::CoadjointCollisionWorkspace) -> d

Advance `d` on a [`CoadjointFourierBasis`](@ref) by one collision step of length `dt` with a
trace-preserving Kraus channel of the Lindblad operator `coll`, and return `d`. The step takes
``m = \max(1, \lceil 2 h \max g \rceil)`` equal substeps, with
``h = \nu\, \Delta t\, T_{\mathrm{eq}} / h_v^2`` and the diagonal ``g`` of
``\sum_{j=1}^{2} L_j^\dagger L_j``. Each substep of length ``h_s = h / m`` is

```math
\rho' = \sum_{\ell=0}^{2} K_\ell \rho K_\ell^\dagger , \qquad
K_0 = \Bigl(I - h_s \sum_{j=1}^{2} L_j^\dagger L_j\Bigr)^{1/2} , \qquad
K_j = \sqrt{h_s}\, L_j \quad (j = 1, 2) ,
```

so that ``\sum_{\ell=0}^{2} K_\ell^\dagger K_\ell = I`` and ``\rho' \succeq 0``, and each momentum keeps at least
half of its weight in a substep. The Gibbs state of `coll` is a fixed point of the step for every
`dt`.

The step agrees with ``e^{\Delta t \mathcal{D}}`` to first order in `dt`: it has order one while one
substep is enough. A substep covers at most the time
``h_v^2 / (2 \nu T_{\mathrm{eq}} \max g)``, so at larger steps the error in time stays below a bound
of order ``h_v^2 / T_{\mathrm{eq}}``.

Each substep re-diagonalises ``\rho'`` and keeps its `coll.rmax` leading eigenpairs, so on return
`d` has rank `coll.rmax`, orthonormal `d.U` and non-negative weights `d.Λ` in descending order;
eigenvalues of ``\rho'`` below zero by round-off are set to zero. After the last substep, weights
below `coll.rtol * d.Λ[1]` are set to zero, and `d.Λ` is rescaled so that `sum(d.Λ)` keeps its value
before the step, against the truncation and the round-off of the step. The step keeps the mass and
the positivity, the density up to ``O(\hbar^2)``, and neither the momentum nor the energy, as the
docstring of [`CoadjointLindbladCollision`](@ref) states. A rank cap that cuts the state changes the
density, the momentum and the energy further. A call that changes the rank of `d` replaces `d.U`
and `d.Λ` by new arrays; a call at rank `coll.rmax` writes into them and does not allocate.

None of the three Kraus operators raises the rank ``r`` of `d`, so ``\rho'`` has a factor of ``3 r``
columns, on which the step works in the momentum representation. With ``N`` modes a step costs
``O(N r \log N + m N r^2)`` operations, where a `d` below the rank cap counts with ``r`` equal to
`coll.rmax`. This is ``O(N \log N)`` at a fixed rank, a fixed `coll.rmax` and one substep, and
``O(m N^3)`` at the default `rmax = length(basis)`. At a fixed ``\nu \Delta t`` the number of
substeps grows as ``\hbar^{-2}``.

For `coll.ν == 0` or `dt == 0`, and where ``h`` underflows to zero, returns `d` unchanged, without
writing to `d.U` and `d.Λ`.

Throws an `ArgumentError` for a `Bool`, non-finite or negative `dt`, for a `ν * dt` that
overflows, for a step that needs more than 100 000 substeps, for a basis of `coll` or `ws` that
differs from `d.basis` in `N`, domain or `hbar`, for a workspace of another rank cap, and for
non-finite entries of `d.U` or `d.Λ` or a negative `d.Λ`. Throws a `DimensionMismatch` for a `d.U`
without `length(d.basis)` rows, for a `d.U` with more than `length(d.basis)` columns, and for a
`d.Λ` whose length is not the column count of `d.U`. The weights enter relative to the largest one,
so a sum of `d.Λ` above `floatmax(T)` is no error. Throws an `ErrorException` and leaves `d`
unchanged where a new weight exceeds `floatmax(T)`, where the largest weight of a positive mass is
below `floatmin(T)`, so that the rounding of the new weights would lose mass, and where a `d.U` far
from orthonormal makes ``\rho'`` overflow or underflow.
"""
function coadjoint_collision_step!(
        d::CoadjointOrbitDistribution{T, <:CoadjointFourierBasis{T}},
        coll::CoadjointLindbladCollision{T}, dt::Real,
        ws::CoadjointCollisionWorkspace{T}) where {T <: AbstractFloat}
    dt_T = _check_collision_args(d, coll, ws, dt, "coadjoint_collision_step!")
    h, m = _collision_substeps(coll, dt_T, "coadjoint_collision_step!")
    iszero(h) && return d
    return _kraus_recompress!(d, coll, h, m, ws)
end

@doc raw"""
    coadjoint_step!(d::CoadjointOrbitDistribution, method::CoadjointSplitting, coll::CoadjointLindbladCollision, ws::CoadjointCollisionWorkspace, τ::Real) -> d

Advance `d` on a [`CoadjointFourierBasis`](@ref) by one Strang-split collisional step of length
`τ ≥ 0`: a [`coadjoint_collision_step!`](@ref) of length `τ / 2`, the collisionless
[`coadjoint_step!`](@ref) of length `τ` with `method` and `ws.unitary`, and a second collision
step of length `τ / 2`. Returns `d`.

The step has order one in `τ`, that of the collision steps, while one substep is enough for a
collision step. A substep never covers more than the time
``h_v^2 / (2 \nu T_{\mathrm{eq}} \max g)``, so the error in time of the collisions stays below a
bound of order ``h_v^2 / T_{\mathrm{eq}}``.

A `d` whose rank is not `coll.rmax` is first re-diagonalised to rank `coll.rmax` by the identity
channel, which replaces `d.U` and `d.Λ` by new arrays, sets no weight to zero by `coll.rtol`
and keeps `sum(d.Λ)`. Below the rank cap it keeps ``\rho`` up to round-off; above the cap it
keeps the `coll.rmax` leading eigenvectors of ``\rho``. For `coll.ν == 0` the step is then the
collisionless step. `τ == 0` returns `d` unchanged.

Throws the `ArgumentError`s and the `DimensionMismatch` of [`coadjoint_collision_step!`](@ref)
for `τ`, `coll`, `ws` and `d` before any write, with the `ν * dt` overflow check and the 100 000
substep limit applied to each collision half-step `τ / 2`. Where a substep throws, puts the
caller's arrays back into `d.U` and `d.Λ`, with their values before the call, and rethrows.
"""
function coadjoint_step!(d::CoadjointOrbitDistribution{T, <:CoadjointFourierBasis{T}},
        method::CoadjointSplitting, coll::CoadjointLindbladCollision{T},
        ws::CoadjointCollisionWorkspace{T}, τ::Real) where {T <: AbstractFloat}
    τ_T = _check_collision_args(d, coll, ws, τ, "coadjoint_step!")
    iszero(τ_T) && return d
    # The substeps of coadjoint_collision_step!(d, coll, τ / 2, ws), with h = 0 where τ / 2 rounds
    # to zero.
    h, m = _collision_substeps(coll, τ_T / 2, "coadjoint_step!")
    U_in = d.U
    Λ_in = d.Λ
    at_cap = size(U_in, 2) == coll.rmax
    if at_cap
        copyto!(ws.U_backup, U_in)
        copyto!(ws.Λ_backup, Λ_in)
    else
        # The re-diagonalisation writes new arrays into d and leaves U_in and Λ_in untouched.
        _kraus_recompress!(d, coll, zero(T), 1, ws)
    end
    try
        iszero(h) || _kraus_recompress!(d, coll, h, m, ws)
        coadjoint_step!(d, method, ws.unitary, τ_T)
        iszero(h) || _kraus_recompress!(d, coll, h, m, ws)
    catch
        d.U = U_in
        d.Λ = Λ_in
        if at_cap
            copyto!(U_in, ws.U_backup)
            copyto!(Λ_in, ws.Λ_backup)
        end
        rethrow()
    end
    return d
end
