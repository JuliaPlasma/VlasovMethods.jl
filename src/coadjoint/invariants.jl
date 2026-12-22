# Internal density and electrostatic-potential solvers.

function _coadjoint_density_potential!(ρ::Vector{T}, ϕ::Vector{T},
        ρ_c::Vector{Complex{T}}, ρ_hat::Vector{Complex{T}}, ϕ_hat::Vector{Complex{T}},
        basis::CoadjointFourierBasis{T}, U::Matrix{Complex{T}}, Λ::Vector{T}) where {T}
    N, r = size(U)
    inv_hx = inv(basis.hx)
    @inbounds for j in 1:N
        s = zero(T)
        for a in 1:r
            s += Λ[a] * abs2(U[j, a])
        end
        ρj = s * inv_hx
        ρ[j] = ρj
        ρ_c[j] = Complex{T}(ρj)
    end
    ρ_hat .= fft(ρ_c)
    ϕ_hat .= ρ_hat .* basis.G_hat
    ϕ_c = ifft(ϕ_hat)
    @inbounds for j in 1:N
        ϕ[j] = real(ϕ_c[j])
    end
    return ρ, ϕ
end

function _coadjoint_density_potential!(Ψ_q::Matrix{Complex{T}}, w_n::Vector{T},
        b_load::Vector{T}, rhs_pois::Vector{T}, ϕ_hat::Vector{T},
        buf_fft::Vector{Complex{T}},
        basis::CoadjointSplineBasis{T}, C::Matrix{Complex{T}}, Λ::Vector{T}) where {T}
    Nq, r = size(Ψ_q)
    N = basis.N
    mul!(Ψ_q, basis.B0T, C)
    @inbounds for q in 1:Nq
        s = zero(T)
        for a in 1:r
            s += Λ[a] * abs2(Ψ_q[q, a])
        end
        w_n[q] = basis.wq[q] * s
    end
    mul!(b_load, basis.B0, w_n)
    n0 = sum(b_load) / basis.L
    @inbounds for i in 1:N
        ri = b_load[i] - n0 * basis.m_int[i]
        rhs_pois[i] = ri
        buf_fft[i] = Complex{T}(ri)
    end
    f_rhs = fft(buf_fft)
    f_rhs .*= basis.K_pinv_eig
    ϕ_c = ifft(f_rhs)
    @inbounds for i in 1:N
        ϕ_hat[i] = real(ϕ_c[i])
    end
    return b_load, rhs_pois, ϕ_hat
end

# Scaled real non-negative purity Casimir Tr((G_ov * Diagonal(Λ))^2) / (4π ħ) for Hermitian G_ov.
function _purity_casimir(G_ov::Matrix{Complex{T}}, Λ::Vector{T}, hbar::T) where {T}
    inv_s = inv(sqrt(T(4) * T(π)) * sqrt(hbar))
    r = length(Λ)
    acc = zero(T)
    @inbounds for b in 1:r
        lb = Λ[b] * inv_s
        iszero(lb) && continue
        for a in 1:r
            la = Λ[a] * inv_s
            iszero(la) && continue
            g2 = abs2(G_ov[a, b])
            iszero(g2) && continue
            acc += (la * lb) * g2
        end
    end
    return acc
end

# Scaled L² norm √(Tr((G_ov * Diagonal(Λ))^2) / (2π ħ)) of the Wigner function, computed via
# binary-exponent splitting so neither extreme weights nor dead modes with huge weights cause
# representable norms to overflow or underflow.
function _coadjoint_l2(G_ov::Matrix{Complex{T}}, Λ::Vector{T}, hbar::T) where {T}
    isempty(Λ) && return zero(T)
    r = length(Λ)
    λ_max = maximum(Λ)
    iszero(λ_max) && return zero(T)
    !isfinite(λ_max) &&
        return isnan(λ_max) ? λ_max : (any(!iszero, G_ov) ? T(Inf) : T(NaN))

    mλ = Vector{T}(undef, r)
    eλ = Vector{Int}(undef, r)
    @inbounds for a in 1:r
        la = Λ[a]
        if iszero(la)
            mλ[a] = zero(T)
            eλ[a] = 0
        else
            mλ[a], eλ[a] = frexp(la)
        end
    end

    has_live = false
    has_inf = false
    e_max = typemin(Int)
    @inbounds for b in 1:r
        iszero(mλ[b]) && continue
        eb = eλ[b]
        for a in 1:r
            iszero(mλ[a]) && continue
            g = abs(G_ov[a, b])
            iszero(g) && continue
            if !isfinite(g)
                isnan(g) && return T(NaN)
                has_inf = true
                continue
            end
            _, eg = frexp(g)
            e_ab = eλ[a] + eb + 2 * eg
            if !has_live || e_ab > e_max
                e_max = e_ab
                has_live = true
            end
        end
    end
    has_inf && return T(Inf)
    !has_live && return zero(T)

    e_even = iseven(e_max) ? e_max : e_max + 1
    acc = zero(T)
    @inbounds for b in 1:r
        mb = mλ[b]
        iszero(mb) && continue
        eb = eλ[b]
        for a in 1:r
            ma = mλ[a]
            iszero(ma) && continue
            g = abs(G_ov[a, b])
            iszero(g) && continue
            mg, eg = frexp(g)
            shift = (eλ[a] + eb + 2 * eg) - e_even
            acc += ldexp((ma * mb) * (mg * mg), shift)
        end
    end

    mh, eh = frexp(hbar)
    if isodd(eh)
        mh *= T(2)
        eh -= 1
    end
    q = sqrt(acc) / sqrt(T(2) * T(π) * mh)
    return ldexp(q, (e_even ÷ 2) - (eh ÷ 2))
end

# The least Wigner value on the lattice x_j = a + (j - 1) hx, v_m = ħ k_m of the basis.
function _least_wigner_value(d::CoadjointOrbitDistribution{T}) where {T}
    b = d.basis
    x = T[first(b.domain) + (j - 1) * b.hx for j in 1:(b.N)]
    return minimum(wigner_distribution(d, x, b.v))
end

@doc raw"""
    coadjoint_invariants(d::CoadjointOrbitDistribution{T})

Compute the exact operator invariants of `d` in precision `T`, returning a `NamedTuple` with
fields `mass`, `momentum`, `energy`, `evolved_energy`, `l2`, `minimum`, `energy_kinetic`,
`energy_potential`, and `purity_casimir`. The first six are the names of [`invariants`](@ref).
Every field has type `T`, with `energy == energy_kinetic + energy_potential`, the physical energy,
and `purity_casimir = Tr(ρ²) / (4π ħ)`. These states have no energy gauge, so
`evolved_energy == energy`.

`l2 = √(2 purity_casimir)` is the ``L^2`` norm of the Wigner function, and `minimum` is the least
value of [`wigner_distribution`](@ref) on the ``N \times N`` lattice of the basis, which is negative
for many states. `minimum` takes ``O(N^3)`` time and ``O(N^2)`` memory per call and the other
fields ``O(N^2 r)`` time at most, for ``N`` basis functions and rank ``r``. On
[`CoadjointSineBasis`](@ref), which has no readout of ``f``, the field `minimum` is absent.

Uses exact Fourier spectral operators on [`CoadjointFourierBasis`](@ref), exact periodic
B-spline Galerkin matrices (`M`, `K`, `D`, `B0`) on [`CoadjointSplineBasis`](@ref), and exact
Dirichlet sine-mode operators on [`CoadjointSineBasis`](@ref).

Throws a `DimensionMismatch` if `d.U` does not have `length(d.basis)` rows or `d.Λ` does not have
`size(d.U, 2)` entries.
"""
function coadjoint_invariants(
        d::CoadjointOrbitDistribution{T, <:CoadjointFourierBasis{T}}) where {T}
    _check_distribution_shape(d, "coadjoint_invariants")
    basis = d.basis
    U = d.U
    Λ = d.Λ
    N, r = size(U)

    ρ = Vector{T}(undef, N)
    ϕ = Vector{T}(undef, N)
    ρ_c = Vector{Complex{T}}(undef, N)
    ρ_hat = Vector{Complex{T}}(undef, N)
    ϕ_hat = Vector{Complex{T}}(undef, N)
    _coadjoint_density_potential!(ρ, ϕ, ρ_c, ρ_hat, ϕ_hat, basis, U, Λ)

    mass = basis.hx * sum(ρ)
    energy_potential = T(0.5) * basis.hx * dot(ρ, ϕ)

    Uk = fft(U, 1)
    invN = inv(T(N))
    energy_kinetic = zero(T)
    momentum = zero(T)
    @inbounds for a in 1:r
        la = Λ[a] * invN
        for m in 1:N
            a2 = abs2(Uk[m, a])
            energy_kinetic += la * basis.T_kin[m] * a2
            momentum += la * basis.v[m] * a2
        end
    end

    G_ov = adjoint(U) * U
    purity_casimir = _purity_casimir(G_ov, Λ, basis.hbar)
    energy = energy_kinetic + energy_potential

    return (;
        mass, momentum, energy, evolved_energy = energy, l2 = _coadjoint_l2(G_ov, Λ, basis.hbar),
        minimum = _least_wigner_value(d), energy_kinetic, energy_potential, purity_casimir)
end

function coadjoint_invariants(
        d::CoadjointOrbitDistribution{T, <:CoadjointSplineBasis{T}}) where {T}
    _check_distribution_shape(d, "coadjoint_invariants")
    basis = d.basis
    C = d.U
    Λ = d.Λ
    N, r = size(C)
    Nq = length(basis.xq)

    Ψ_q = Matrix{Complex{T}}(undef, Nq, r)
    w_n = Vector{T}(undef, Nq)
    b_load = Vector{T}(undef, N)
    rhs_pois = Vector{T}(undef, N)
    ϕ_hat = Vector{T}(undef, N)
    buf_fft = Vector{Complex{T}}(undef, N)
    _coadjoint_density_potential!(Ψ_q, w_n, b_load, rhs_pois, ϕ_hat, buf_fft, basis, C, Λ)

    mass = sum(b_load)
    energy_potential = T(0.5) * dot(ϕ_hat, rhs_pois)

    C_h = basis.hbar .* C
    KC_h = basis.K * C_h
    DC_h = basis.D * C_h
    energy_kinetic = zero(T)
    momentum = zero(T)
    @inbounds for a in 1:r
        la = Λ[a]
        energy_kinetic += la * T(0.5) * real(dot(view(C_h, :, a), view(KC_h, :, a)))
        momentum += la * real(-im * dot(view(C, :, a), view(DC_h, :, a)))
    end

    G_ov = adjoint(C) * (basis.M * C)
    purity_casimir = _purity_casimir(G_ov, Λ, basis.hbar)
    energy = energy_kinetic + energy_potential

    return (;
        mass, momentum, energy, evolved_energy = energy, l2 = _coadjoint_l2(G_ov, Λ, basis.hbar),
        minimum = _least_wigner_value(d), energy_kinetic, energy_potential, purity_casimir)
end
