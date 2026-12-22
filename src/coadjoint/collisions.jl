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

# The thermal momentum-ladder jump operators of a Fourier basis, in the momentum (FFTW-order)
# representation. Neighbouring lattice momenta n and n + 1 are joined by a cooling jump from the
# higher to the lower kinetic energy, of unit amplitude, and a heating jump back, of amplitude
# exp(-ΔE / (2 T_eq)), so that the rates obey detailed balance with exp(-E / T_eq). One operator
# holds every jump n + 1 → n and one every jump n → n + 1, so each Lᴴ L is diagonal. Each operator
# shifts the whole lattice, across v = 0 too: the coherences ρ[n + k, n], whose sum over n is the
# density mode k, then move with the populations. Operators split at v = 0 would destroy the
# coherences between the two branches, and with them the density.
function _thermal_ladder(basis::CoadjointFourierBasis{T}, T_eq::T) where {T}
    N = basis.N
    E = basis.T_kin
    idx(n) = mod(n, N) + 1
    L_left = zeros(Complex{T}, N, N)
    L_right = zeros(Complex{T}, N, N)
    # ΔE / T_eq first: 2 T_eq overflows for a T_eq near floatmax(T).
    amplitude(ΔE) = exp(-max(ΔE / T_eq, zero(T)) / T(2))
    for n in (-(N ÷ 2)):((N ÷ 2) - 2)
        i, j = idx(n), idx(n + 1)
        L_left[i, j] = amplitude(E[i] - E[j])
        L_right[j, i] = amplitude(E[j] - E[i])
    end
    return [L_left, L_right]
end

@doc raw"""
    CoadjointLindbladCollision(basis::CoadjointFourierBasis{T}; γ::Real, T_eq::Real, rmax::Integer = length(basis), rtol::Real = zero(T))

Linear quantum Fokker–Planck (Lindblad) collision operator on the coadjoint orbit of a
[`CoadjointOrbitDistribution`](@ref) on `basis`, relaxing the momentum distribution towards the
discrete Gibbs state ``\rho_{\mathrm{eq}} \propto e^{-H_{\mathrm{kin}} / T_{\mathrm{eq}}}`` of
the kinetic energies `basis.T_kin` at temperature `T_eq`.

The generator is ``\mathcal{D}(\rho) = \gamma \sum_m \left(L_m \rho L_m^\dagger - \tfrac{1}{2}
\{L_m^\dagger L_m, \rho\}\right)`` with the collision rate `γ ≥ 0` and two jump operators
`L` that join neighbouring momenta ``v_n = \hbar k_n`` and ``v_{n+1}`` of the lattice, one with
the jumps ``v_{n+1} \to v_n`` and one with the jumps ``v_n \to v_{n+1}``. A jump from the higher
to the lower kinetic energy has unit amplitude, and the jump back has the amplitude
``e^{-\Delta E / (2 T_{\mathrm{eq}})}``. The rates obey detailed balance, so
``\mathcal{D}(\rho_{\mathrm{eq}}) = 0``. The spatial density is kept up to ``O(\hbar^2)`` at a
fixed relaxation rate of the velocity distribution, for a state that does not reach the edge of
the momentum lattice.

Fields:

  - `basis::CoadjointFourierBasis{T}`: spatial basis;
  - `L::Vector{Matrix{Complex{T}}}`: the jump operators in the position representation of
    the orbitals, without the rate `γ`;
  - `γ::T`, `T_eq::T`: collision rate and equilibrium temperature;
  - `rmax::Int`: rank cap of the state after a collision step;
  - `rtol::T`: relative weight below which a collision step sets an orbital weight to zero;
  - `F::Matrix{Complex{T}}`: the unitary DFT matrix, `F * u == fft(u) / √N`;
  - `g::Vector{T}`: the diagonal of ``F \sum_m L_m^\dagger L_m F^\dagger`` in the momentum
    representation.

Throws an `ArgumentError` for a `Bool` or non-finite `γ`, `T_eq` or `rtol`, for a nonzero one
that converts to zero in `T`, for `γ < 0`, `T_eq ≤ 0` or an `rtol` outside `[0, 1]`, and for a
`Bool` `rmax` or one outside `1:length(basis)`.
"""
struct CoadjointLindbladCollision{T <: AbstractFloat}
    basis::CoadjointFourierBasis{T}
    L::Vector{Matrix{Complex{T}}}
    γ::T
    T_eq::T
    rmax::Int
    rtol::T
    F::Matrix{Complex{T}}
    g::Vector{T}

    function CoadjointLindbladCollision(basis::CoadjointFourierBasis{T}; γ::Real,
            T_eq::Real, rmax::Integer = length(basis),
            rtol::Real = zero(T)) where {T <: AbstractFloat}
        N = length(basis)
        γ_T = _collision_real(γ, T, "γ")
        γ_T >= zero(T) || throw(ArgumentError(
            "CoadjointLindbladCollision: γ must be ≥ 0, got $γ"))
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

        L_hat = _thermal_ladder(basis, T_eq_T)
        # The unitary DFT F (F * u == fft(u) / √N) maps orbitals to the momentum representation.
        F = fft(Matrix{Complex{T}}(I, N, N), 1) ./ sqrt(T(N))
        L = [adjoint(F) * (Lh * F) for Lh in L_hat]
        # Each Lh has at most one entry per row and per column, so Σ Lhᴴ Lh is diagonal: g.
        g = zeros(T, N)
        for Lh in L_hat, j in 1:N, i in 1:N
            g[j] += abs2(Lh[i, j])
        end
        return new{T}(basis, L, γ_T, T_eq_T, Int(rmax), rtol_T, F, g)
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

@doc raw"""
    CoadjointCollisionWorkspace(coll::CoadjointLindbladCollision)

Preallocated workspace for [`coadjoint_collision_step!`](@ref) and for the collisional
[`coadjoint_step!`](@ref) with `coll`: the Kraus factors ``K_0`` and
``\sqrt{\gamma \Delta t}\, K_0``, the ``N \times N`` buffers of the mixed density matrix, the
LAPACK `?heevr` work arrays of its partial eigendecomposition, a backup of the state at rank
`coll.rmax`, and the [`CoadjointWorkspace`](@ref) of rank `coll.rmax` for the collisionless
substep.
"""
struct CoadjointCollisionWorkspace{T <: AbstractFloat, WT <: CoadjointWorkspace{T}}
    rmax::Int
    K0::Matrix{Complex{T}}
    Ks::Matrix{Complex{T}}
    A::Matrix{Complex{T}}
    Y::Matrix{Complex{T}}
    Ys::Matrix{Complex{T}}
    Z::Matrix{Complex{T}}
    R::Matrix{Complex{T}}
    V::Matrix{Complex{T}}
    w::Vector{T}
    Λ_new::Vector{T}
    U_backup::Matrix{Complex{T}}
    Λ_backup::Vector{T}
    isuppz::Vector{_HEEVR_BLASINT}
    work::Vector{Complex{T}}
    rwork::Vector{T}
    iwork::Vector{_HEEVR_BLASINT}
    m_info::Vector{_HEEVR_BLASINT}
    unitary::WT

    function CoadjointCollisionWorkspace(
            coll::CoadjointLindbladCollision{T}) where {T <: AbstractFloat}
        N = length(coll.basis)
        rmax = coll.rmax
        nm() = zeros(Complex{T}, N, N)
        V = zeros(Complex{T}, N, rmax)
        w = zeros(T, N)
        isuppz = zeros(_HEEVR_BLASINT, 2 * N)
        m_info = zeros(_HEEVR_BLASINT, 2)
        work = zeros(Complex{T}, 1)
        rwork = zeros(T, 1)
        iwork = zeros(_HEEVR_BLASINT, 1)
        # LAPACK workspace query: lwork = lrwork = liwork = -1 returns the optimal sizes.
        _heevr_top!(
            w, V, nm(), N - rmax + 1, isuppz, work, rwork, iwork, m_info, -1, -1, -1)
        work = zeros(Complex{T}, max(1, Int(real(work[1]))))
        rwork = zeros(T, max(1, Int(rwork[1])))
        iwork = zeros(_HEEVR_BLASINT, max(1, Int(iwork[1])))
        unitary = CoadjointWorkspace(coll.basis, rmax)
        return new{T, typeof(unitary)}(
            rmax, nm(), nm(), nm(), nm(), nm(), nm(), nm(), V, w,
            zeros(T, rmax), zeros(Complex{T}, N, rmax), zeros(T, rmax),
            isuppz, work, rwork, iwork, m_info, unitary)
    end
end

# K = Fᴴ diag(f) F for the diagonal f(j) in the momentum representation; A is N × N scratch.
function _fourier_conjugate!(K::Matrix{Complex{T}}, F::Matrix{Complex{T}},
        A::Matrix{Complex{T}}, f::FT) where {T, FT}
    N = size(F, 1)
    @inbounds for j in 1:N
        fj = f(j)
        for i in 1:N
            A[i, j] = conj(F[j, i]) * fj
        end
    end
    mul!(K, A, F)
    return K
end

# K0 = (I + h Σ Lᴴ L)^(-1/2) = Fᴴ diag((1 + h g)^(-1/2)) F and Ks = √h K0, with h = γ dt.
# Ks takes the form Fᴴ diag((1/h + g)^(-1/2)) F, which stays finite where h * g overflows.
function _kraus_K0!(K0::Matrix{Complex{T}}, Ks::Matrix{Complex{T}},
        coll::CoadjointLindbladCollision{T}, h::T, A::Matrix{Complex{T}}) where {T}
    g = coll.g
    _fourier_conjugate!(K0, coll.F, A, j -> inv(sqrt(one(T) + h * g[j])))
    _fourier_conjugate!(Ks, coll.F, A, j -> inv(sqrt(inv(h) + g[j])))
    return K0, Ks
end

# The Kraus operators [K0, √(γ dt) L_1 K0, …] of one collision step of length dt.
function _kraus_operators(coll::CoadjointLindbladCollision{T}, dt::Real) where {T}
    h = coll.γ * convert(T, dt)
    N = length(coll.basis)
    K0, Ks = _kraus_K0!(Matrix{Complex{T}}(undef, N, N), Matrix{Complex{T}}(undef, N, N),
        coll, h, Matrix{Complex{T}}(undef, N, N))
    return vcat([K0], [L * Ks for L in coll.L])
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
    h = coll.γ * dt_T
    isfinite(h) || throw(ArgumentError(
        "$context: γ * dt = $(coll.γ) * $dt_T overflows in $T"))
    return dt_T, h
end

@noinline function _throw_collision_failure(msg::AbstractString)
    throw(ErrorException("coadjoint_collision_step!: $msg"))
end

# Apply ρ' = Σ_j K_j ρ K_jᴴ for h = γ dt (h = 0 is the identity channel) and write the leading
# coll.rmax eigenpairs of ρ' into d. Nothing is written into d before every check has passed.
function _kraus_recompress!(d::CoadjointOrbitDistribution{T},
        coll::CoadjointLindbladCollision{T}, h::T,
        ws::CoadjointCollisionWorkspace{T}) where {T}
    U = d.U
    Λ = d.Λ
    N, r = size(U)
    rmax = coll.rmax
    R = ws.R
    Av = view(ws.A, :, 1:r)
    Yv = view(ws.Y, :, 1:r)
    Ysv = view(ws.Ys, :, 1:r)
    Zv = view(ws.Z, :, 1:r)

    mass0 = zero(T)
    @inbounds for a in 1:r
        mass0 += Λ[a]
        s = sqrt(Λ[a])
        for j in 1:N
            Av[j, a] = s * U[j, a]
        end
    end
    _kraus_K0!(ws.K0, ws.Ks, coll, h, ws.Z)
    mul!(Yv, ws.K0, Av)
    mul!(R, Yv, adjoint(Yv))
    mul!(Ysv, ws.Ks, Av)
    for L in coll.L
        mul!(Zv, L, Ysv)
        mul!(R, Zv, adjoint(Zv), true, true)
    end
    # ?heevr reads the upper triangle of R and takes its diagonal as real.
    all(isfinite, R) ||
        _throw_collision_failure("the mixed density matrix overflowed in $T")

    _heevr_top!(ws.w, ws.V, R, N - rmax + 1, ws.isuppz, ws.work, ws.rwork, ws.iwork,
        ws.m_info, length(ws.work), length(ws.rwork), length(ws.iwork))
    iszero(ws.m_info[2]) && ws.m_info[1] == rmax ||
        _throw_collision_failure("LAPACK ?heevr failed, info = $(ws.m_info[2])")

    # Leading eigenvalues in descending order, clamped at zero against round-off.
    Λ_new = ws.Λ_new
    @inbounds for a in 1:rmax
        Λ_new[a] = max(ws.w[rmax + 1 - a], zero(T))
    end
    # The identity channel (h = 0) keeps every weight: rtol applies to a collision step only.
    thresh = iszero(h) ? zero(T) : coll.rtol * Λ_new[1]
    @inbounds for a in 1:rmax
        if zero(T) < Λ_new[a] < thresh
            Λ_new[a] = zero(T)
        end
    end
    # Rescale to the mass before the step, against truncation and the round-off of each step.
    kept = sum(Λ_new)
    # A sum that overflows would make the scale zero and commit an all-zero spectrum.
    isfinite(kept) || _throw_collision_failure("the eigendecomposition overflowed in $T")
    # Below floatmin(T) the retained weights are subnormal, and their rounding after the rescaling
    # loses mass; at zero the step would commit an all-zero spectrum.
    kept < floatmin(T) && mass0 > zero(T) &&
        _throw_collision_failure(
            "the retained weights of a positive mass underflowed below floatmin($T)")
    if kept > zero(T)
        scale = mass0 / kept
        Λ_new .*= scale
    end
    all(isfinite, Λ_new) && all(isfinite, ws.V) ||
        _throw_collision_failure("the eigendecomposition overflowed in $T")

    if r == rmax
        copyto!(Λ, Λ_new)
        @inbounds for a in 1:rmax, j in 1:N

            U[j, a] = ws.V[j, rmax + 1 - a]
        end
    else
        # Both arrays exist before either field changes, so a failed allocation leaves d intact.
        U_next = ws.V[:, rmax:-1:1]
        Λ_next = copy(Λ_new)
        d.U = U_next
        d.Λ = Λ_next
    end
    return d
end

@doc raw"""
    coadjoint_collision_step!(d::CoadjointOrbitDistribution, coll::CoadjointLindbladCollision, dt::Real, ws::CoadjointCollisionWorkspace) -> d

Advance `d` on a [`CoadjointFourierBasis`](@ref) by one collision step of length `dt` with the
exact trace-preserving Kraus channel of the Lindblad operator `coll`, and return `d`:

```math
\rho' = \sum_j K_j \rho K_j^\dagger , \qquad
K_0 = \Bigl(I + \gamma\,\Delta t \sum_m L_m^\dagger L_m\Bigr)^{-1/2} , \qquad
K_m = \sqrt{\gamma\,\Delta t}\, L_m K_0 ,
```

so that ``\sum_j K_j^\dagger K_j = I`` and ``\rho' \succeq 0`` for every `dt ≥ 0`. The
channel agrees with ``e^{\Delta t \mathcal{D}}`` to first order in ``\gamma \Delta t``, and its
fixed point differs from the Gibbs state of `coll` by ``O(\gamma \Delta t)``.

The step re-diagonalises ``\rho'`` and keeps its `coll.rmax` leading eigenpairs, so on return
`d` has rank `coll.rmax`, orthonormal `d.U` and non-negative weights `d.Λ` in descending order;
eigenvalues of ``\rho'`` below zero by round-off are set to zero. Weights below
`coll.rtol * d.Λ[1]` are set to zero. Then `d.Λ` is rescaled so that `sum(d.Λ)` keeps its value
before the step, against the truncation and the round-off of the step. A call that changes the
rank of `d` replaces `d.U` and `d.Λ` by new arrays; a call at rank `coll.rmax` writes into them
and does not allocate.

For `coll.γ == 0` or `dt == 0`, returns `d` unchanged, without writing to `d.U` and `d.Λ`.

Throws an `ArgumentError` for a `Bool`, non-finite or negative `dt`, for a `γ * dt` that
overflows, for a basis of `coll` or `ws` that differs from `d.basis` in `N`, domain or `hbar`, for
a workspace of another rank cap, and for non-finite entries of `d.U` or `d.Λ` or a negative
`d.Λ`. Throws a `DimensionMismatch` for a `d.U` without `length(d.basis)` rows, for a `d.U` with
more than `length(d.basis)` columns, and for a `d.Λ` whose length is not the column count of
`d.U`. Evaluates in plain `T` arithmetic: where the mixed density matrix, its
eigendecomposition or the sum of the retained weights overflows, or the retained weights of a
positive mass sum to less than `floatmin(T)`, it throws `ErrorException` and leaves `d`
unchanged.
"""
function coadjoint_collision_step!(
        d::CoadjointOrbitDistribution{T, <:CoadjointFourierBasis{T}},
        coll::CoadjointLindbladCollision{T}, dt::Real,
        ws::CoadjointCollisionWorkspace{T}) where {T <: AbstractFloat}
    _, h = _check_collision_args(d, coll, ws, dt, "coadjoint_collision_step!")
    iszero(h) && return d
    return _kraus_recompress!(d, coll, h, ws)
end

@doc raw"""
    coadjoint_step!(d::CoadjointOrbitDistribution, method::CoadjointSplitting, coll::CoadjointLindbladCollision, ws::CoadjointCollisionWorkspace, τ::Real) -> d

Advance `d` on a [`CoadjointFourierBasis`](@ref) by one Strang-split collisional step of length
`τ ≥ 0`: a [`coadjoint_collision_step!`](@ref) of length `τ / 2`, the collisionless
[`coadjoint_step!`](@ref) of length `τ` with `method` and `ws.unitary`, and a second collision
step of length `τ / 2`. Returns `d`.

A `d` whose rank is not `coll.rmax` is first re-diagonalised to rank `coll.rmax` by the identity
channel, which replaces `d.U` and `d.Λ` by new arrays, sets no weight to zero by `coll.rtol`
and keeps `sum(d.Λ)`. Below the rank cap it keeps ``\rho`` up to round-off; above the cap it
keeps the `coll.rmax` leading eigenvectors of ``\rho``. For `coll.γ == 0` the step is then the
collisionless step. `τ == 0` returns `d` unchanged.

Throws the `ArgumentError`s and the `DimensionMismatch` of [`coadjoint_collision_step!`](@ref)
for `τ`, `coll`, `ws` and `d` before any write. Where a substep throws, puts the caller's arrays
back into `d.U` and `d.Λ`, with their values before the call, and rethrows.
"""
function coadjoint_step!(d::CoadjointOrbitDistribution{T, <:CoadjointFourierBasis{T}},
        method::CoadjointSplitting, coll::CoadjointLindbladCollision{T},
        ws::CoadjointCollisionWorkspace{T}, τ::Real) where {T <: AbstractFloat}
    τ_T, _ = _check_collision_args(d, coll, ws, τ, "coadjoint_step!")
    iszero(τ_T) && return d
    U_in = d.U
    Λ_in = d.Λ
    at_cap = size(U_in, 2) == coll.rmax
    if at_cap
        copyto!(ws.U_backup, U_in)
        copyto!(ws.Λ_backup, Λ_in)
    else
        # The re-diagonalisation writes new arrays into d and leaves U_in and Λ_in untouched.
        _kraus_recompress!(d, coll, zero(T), ws)
    end
    # The h of coadjoint_collision_step!(d, coll, τ / 2, ws), which is zero where τ / 2 rounds to
    # zero.
    h_half = coll.γ * (τ_T / 2)
    try
        iszero(h_half) || _kraus_recompress!(d, coll, h_half, ws)
        coadjoint_step!(d, method, ws.unitary, τ_T)
        iszero(h_half) || _kraus_recompress!(d, coll, h_half, ws)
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
