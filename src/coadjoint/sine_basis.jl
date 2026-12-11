@doc raw"""
    CoadjointSineBasis{T <: AbstractFloat}(domain::Tuple{Real, Real}, K::Integer; hbar::Real)
    CoadjointSineBasis(domain::Tuple{Real, Real}, K::Integer; hbar::Real)

Reflecting-wall Dirichlet sine basis on `domain = (a, b)` of length ``L = b - a``, with `K ≥ 1`
orthonormal orbitals

```math
\phi_m(x) = \sqrt{2 / L} \, \sin\bigl(m \pi (x - a) / L\bigr) , \qquad m = 1, \dots, K ,
```

and semiclassical parameter `hbar > 0`, in floating-point precision `T ∈ {Float32, Float64}`, the
element types of FFTW's DST-I. Every orbital vanishes at both walls, so the density
``n(a) = n(b) = 0``.

The orbitals `U` of a [`CoadjointOrbitDistribution`](@ref) on this basis hold the grid values
``\sqrt{h_x} \, \psi(x_j)`` on the `K` interior DST-I nodes ``x_j = a + j h_x`` with
``h_x = L / (K + 1)``. The orthonormal DST-I (FFTW `RODFT00` scaled by ``1 / \sqrt{2 (K + 1)}``)
maps them to sine coefficients, so ``U^\dagger U = I_r`` holds for orthonormal orbitals, and
the density on the nodes is ``n_j = \sum_a \Lambda_a |U_{ja}|^2 / h_x``.

Stores the nodes `x`, the wavenumbers `k[m] = m π / L`, the exact diagonal kinetic eigenvalues
`T_kin[m] = (hbar * k[m])^2 / 2`, and the Dirichlet Poisson multipliers `G_hat[m] = 1 / k[m]^2`.
The electrostatic potential solves ``-\partial_x^2 \phi = n - \bar{n}`` with
``\phi(a) = \phi(b) = 0`` and the uniform neutralising background ``\bar{n} = \mathrm{mass} / L``.

[`coadjoint_step!`](@ref) composes, in each Strang substep, the potential kick
``U_{ja} \mapsto e^{-i (\tau / 2) \phi_j / \hbar} U_{ja}`` on the nodes, the exact kinetic drift
(orthonormal DST-I, the phase ``e^{-i \tau T_m / \hbar}``, inverse DST-I) and a second potential
kick; `order = 4` applies the Yoshida triple jump. [`coadjoint_invariants`](@ref) returns the
`mass` ``h_x \sum_j n_j``, the `momentum` ``\hbar \sum_a \Lambda_a \operatorname{Im}
\langle \psi_a, \partial_x \psi_a \rangle`` from the exact sine-mode matrix of ``\partial_x``, the
`energy_kinetic` ``\sum_a \Lambda_a \sum_m T_m |c_{ma}|^2`` from the sine coefficients
``c_{ma}``, the `energy_potential` ``\tfrac12 h_x \sum_j (n_j - \bar{n}) \phi_j``, their sum
`energy`, and the `purity_casimir` ``\operatorname{Tr}(\rho^2) / (4 \pi \hbar)``.

A distribution on this basis is constructed from factors only, as
`CoadjointOrbitDistribution(basis, U, Λ)`; the phase-space form
`CoadjointOrbitDistribution(basis, f0)` throws an `ArgumentError`.

Throws an `ArgumentError` for any other `T`, a `Bool` or `K < 1`, non-finite endpoints, a length
`L = b - a` that is not finite and positive in `T`, a `hbar` that is not finite and positive in
`T`, or `(L, K, hbar)` for which `T_kin` or `G_hat` overflows or underflows to zero in `T`.
"""
struct CoadjointSineBasis{T <: AbstractFloat} <: AbstractCoadjointBasis{T}
    domain::Tuple{T, T}
    N::Int
    L::T
    hx::T
    hbar::T
    x::Vector{T}
    k::Vector{T}
    T_kin::Vector{T}
    G_hat::Vector{T}

    function CoadjointSineBasis{T}(
            domain::Tuple{Real, Real}, K::Integer; hbar::Real) where {T <: AbstractFloat}
        T <: Union{Float32, Float64} ||
            throw(ArgumentError(
                "CoadjointSineBasis requires T = Float32 or Float64, which FFTW's DST-I " *
                "transforms, got T = $T"))
        K isa Bool &&
            throw(ArgumentError("CoadjointSineBasis requires an integer K ≥ 1, got the Bool $K"))
        K >= 1 || throw(ArgumentError("CoadjointSineBasis requires K ≥ 1, got K = $K"))
        a = convert(T, domain[1])
        b = convert(T, domain[2])
        L = b - a
        # A non-finite endpoint gives a non-finite L.
        isfinite(L) && L > zero(T) ||
            throw(ArgumentError(
                "CoadjointSineBasis requires a finite domain (a, b) with a finite length " *
                "b - a > 0 in $T, got ($a, $b)"))
        hbar_T = convert(T, hbar)
        isfinite(hbar_T) && hbar_T > zero(T) ||
            throw(ArgumentError(
                "CoadjointSineBasis requires finite hbar > 0 in $T, got $hbar (converted to $hbar_T)"))
        K_int = Int(K)
        hx = L / T(K_int + 1)
        x = T[a + T(j) * hx for j in 1:K_int]
        k = T[(T(π) * T(m)) / L for m in 1:K_int]
        T_kin = T[(hbar_T * km)^2 / T(2) for km in k]
        G_hat = T[(L / (T(π) * T(m)))^2 for m in 1:K_int]
        # A k that overflows gives a T_kin that overflows, and a spacing hx that underflows to
        # zero comes with a k that overflows.
        all(t -> isfinite(t) && t > zero(T), T_kin) &&
        all(g -> isfinite(g) && g > zero(T), G_hat) ||
            throw(ArgumentError(
                "CoadjointSineBasis spectral operators are not finite and positive in $T " *
                "for L = $L, K = $K_int, hbar = $hbar_T"))
        return new{T}((a, b), K_int, L, hx, hbar_T, x, k, T_kin, G_hat)
    end
end

function CoadjointSineBasis(domain::Tuple{Real, Real}, K::Integer; hbar::Real)
    T = promote_type(typeof(float(domain[1])), typeof(float(domain[2])))
    return CoadjointSineBasis{T}(domain, K; hbar)
end

# Value of the orthonormal sine orbital m at x. The argument is (x - a) / L with a division, so
# x = b gives exactly m and sinpi gives exactly zero at both walls.
function _sine_mode(basis::CoadjointSineBasis{T}, m::Integer, x::T) where {T}
    a = first(basis.domain)
    L = basis.L
    return sqrt(T(2) / L) * sinpi(T(m) * ((x - a) / L))
end

function _build_positive_factor(::CoadjointSineBasis, f0)
    throw(ArgumentError(
        "CoadjointOrbitDistribution: CoadjointSineBasis has no phase-space constructor from " *
        "f0; construct the distribution from factors as CoadjointOrbitDistribution(basis, U, Λ)"))
end

# Sine coefficients c = S U of the orbitals, with S the orthonormal DST-I.
function _sine_coefficients(basis::CoadjointSineBasis{T}, U::Matrix{Complex{T}}) where {T}
    C = U .* inv(sqrt(T(2) * T(basis.N + 1)))
    FFTW.r2r!(C, FFTW.RODFT00, 1)
    return C
end

# Density n(x) = Σ_a Λ_a |ψ_a(x)|² at a point x of the domain, from the sine expansion of the
# orbitals; it is exactly zero at both walls.
function _sine_density_at(
        d::CoadjointOrbitDistribution{T, <:CoadjointSineBasis{T}}, x::Real) where {T}
    basis = d.basis
    C = _sine_coefficients(basis, d.U)
    K, r = size(C)
    x_T = convert(T, x)
    n = zero(T)
    for a in 1:r
        ψ = zero(Complex{T})
        for m in 1:K
            ψ += C[m, a] * _sine_mode(basis, m, x_T)
        end
        n += d.Λ[a] * abs2(ψ)
    end
    return n
end

struct _SineWorkspaceData{T <: AbstractFloat, PU, P1}
    n::Vector{T}
    ϕ::Vector{T}
    U_backup::Matrix{Complex{T}}
    plan_dst_U::PU
    plan_dst_1d::P1
end

function _build_workspace_data(basis::CoadjointSineBasis{T}, r::Int) where {T}
    K = basis.N
    n = zeros(T, K)
    ϕ = zeros(T, K)
    U_backup = Matrix{Complex{T}}(undef, K, r)
    plan_dst_U = FFTW.plan_r2r!(zeros(Complex{T}, K, r), FFTW.RODFT00, 1)
    plan_dst_1d = FFTW.plan_r2r!(zeros(T, K), FFTW.RODFT00)
    return _SineWorkspaceData(n, ϕ, U_backup, plan_dst_U, plan_dst_1d)
end

# Density on the nodes and the Dirichlet potential of -∂ₓ²ϕ = n - n̄, n̄ = mass / L, through the
# orthonormal DST-I: ϕ = S G S (n - n̄) with S² = I. Writes data.n and data.ϕ, allocates nothing.
function _coadjoint_density_potential!(data::_SineWorkspaceData{T},
        basis::CoadjointSineBasis{T}, U::Matrix{Complex{T}}, Λ::Vector{T}) where {T}
    K, r = size(U)
    n = data.n
    ϕ = data.ϕ
    hx = basis.hx
    mass = zero(T)
    @inbounds for j in 1:K
        s = zero(T)
        for a in 1:r
            s += Λ[a] * abs2(U[j, a])
        end
        n[j] = s / hx
        mass += s
    end
    n_bar = mass / basis.L
    @inbounds for j in 1:K
        ϕ[j] = n[j] - n_bar
    end
    data.plan_dst_1d * ϕ
    scale = inv(T(2) * T(K + 1))
    G_hat = basis.G_hat
    @inbounds for m in 1:K
        ϕ[m] = (ϕ[m] * scale) * G_hat[m]
    end
    data.plan_dst_1d * ϕ
    return n, ϕ
end

function _sine_potential_kick!(U::Matrix{Complex{T}}, ϕ::Vector{T},
        hbar::T, τ_kick::T) where {T}
    K, r = size(U)
    @inbounds for j in 1:K
        ϕj = ϕ[j]
        iszero(ϕj) && continue
        θ = -(τ_kick * ϕj) / hbar
        isfinite(θ) || _throw_phase_overflow("sine potential kick", T)
        p = cis(θ)
        for a in 1:r
            U[j, a] *= p
        end
    end
    return nothing
end

function _sine_strang_substep!(U::Matrix{Complex{T}}, Λ::Vector{T},
        basis::CoadjointSineBasis{T}, data::_SineWorkspaceData{T}, τ_sub::T) where {T}
    K, r = size(U)
    half_τ = T(0.5) * τ_sub
    hbar = basis.hbar

    _, ϕ = _coadjoint_density_potential!(data, basis, U, Λ)
    _sine_potential_kick!(U, ϕ, hbar, half_τ)

    # Orthonormal DST-I, kinetic phase, inverse DST-I; both scalings 1 / √(2(K + 1)) are
    # applied together with the phase.
    data.plan_dst_U * U
    scale = inv(T(2) * T(K + 1))
    T_kin = basis.T_kin
    @inbounds for m in 1:K
        θ = -(τ_sub * T_kin[m]) / hbar
        isfinite(θ) || _throw_phase_overflow("sine kinetic", T)
        p = scale * cis(θ)
        for a in 1:r
            U[m, a] *= p
        end
    end
    data.plan_dst_U * U

    _, ϕ = _coadjoint_density_potential!(data, basis, U, Λ)
    _sine_potential_kick!(U, ϕ, hbar, half_τ)
    return nothing
end

function _coadjoint_step_impl!(
        d::CoadjointOrbitDistribution{T, <:CoadjointSineBasis{T}},
        method::CoadjointSplitting,
        workspace::CoadjointWorkspace{T, <:CoadjointSineBasis{T}},
        τ_T::T, ::T) where {T <: AbstractFloat}
    U = d.U
    Λ = d.Λ
    basis = d.basis
    data = workspace.data
    # Save pre-step orbitals once so any substep failure (Strang or Yoshida) rolls back cleanly.
    copyto!(data.U_backup, U)
    try
        if method.order == 2
            _sine_strang_substep!(U, Λ, basis, data, τ_T)
        else
            w1, w0 = _yoshida_weights(T)
            _sine_strang_substep!(U, Λ, basis, data, w1 * τ_T)
            _sine_strang_substep!(U, Λ, basis, data, w0 * τ_T)
            _sine_strang_substep!(U, Λ, basis, data, w1 * τ_T)
        end
    catch
        copyto!(U, data.U_backup)
        rethrow()
    end
    return d
end

# The workspace check compares only whether both bases are Fourier bases, so a sine basis
# paired with a spline basis of the same size, domain and hbar reaches the step. These two
# methods throw before any write to d.U.
function _coadjoint_step_impl!(d::CoadjointOrbitDistribution{T, <:CoadjointSineBasis{T}},
        ::CoadjointSplitting, workspace::CoadjointWorkspace, ::T, ::T) where {T}
    throw(ArgumentError(
        "coadjoint_step!: workspace basis kind ($(nameof(typeof(workspace.basis)))) does not " *
        "match distribution basis kind ($(nameof(typeof(d.basis))))"))
end

function _coadjoint_step_impl!(d::CoadjointOrbitDistribution{T},
        ::CoadjointSplitting, workspace::CoadjointWorkspace{T, <:CoadjointSineBasis{T}},
        ::T, ::T) where {T}
    throw(ArgumentError(
        "coadjoint_step!: workspace basis kind ($(nameof(typeof(workspace.basis)))) does not " *
        "match distribution basis kind ($(nameof(typeof(d.basis))))"))
end

function coadjoint_invariants(
        d::CoadjointOrbitDistribution{T, <:CoadjointSineBasis{T}}) where {T}
    basis = d.basis
    U = d.U
    Λ = d.Λ
    K, r = size(U)
    hx = basis.hx

    data = _build_workspace_data(basis, r)
    n, ϕ = _coadjoint_density_potential!(data, basis, U, Λ)
    mass = hx * sum(n)
    n_bar = mass / basis.L
    energy_potential = zero(T)
    @inbounds for j in 1:K
        energy_potential += (n[j] - n_bar) * ϕ[j]
    end
    energy_potential *= T(0.5) * hx

    # ⟨φ_p, ∂ₓ φ_q⟩ = 4 p q / (L (p² - q²)) for p + q odd, and zero otherwise.
    C = _sine_coefficients(basis, U)
    L = basis.L
    energy_kinetic = zero(T)
    momentum = zero(T)
    @inbounds for a in 1:r
        la = Λ[a]
        for m in 1:K
            energy_kinetic += la * basis.T_kin[m] * abs2(C[m, a])
        end
        for p in 1:K, q in 1:K

            isodd(p + q) || continue
            D_pq = (T(4) * T(p) / (T(p + q) * T(p - q))) * (T(q) / L)
            momentum += la * D_pq * imag(conj(C[p, a]) * C[q, a])
        end
    end
    momentum *= basis.hbar

    G_ov = adjoint(U) * U
    purity_casimir = _purity_casimir(G_ov, Λ, basis.hbar)
    energy = energy_kinetic + energy_potential

    return (; mass, momentum, energy_kinetic, energy_potential, energy, purity_casimir)
end
