# Internal density and electrostatic-potential solvers shared with time integrators.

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
    @inbounds for m in 1:N
        ϕ_hat[m] = ρ_hat[m] * basis.G_hat[m]
    end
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
    @inbounds for i in 1:N
        f_rhs[i] *= basis.K_pinv_eig[i]
    end
    ϕ_c = ifft(f_rhs)
    @inbounds for i in 1:N
        ϕ_hat[i] = real(ϕ_c[i])
    end
    return b_load, rhs_pois, ϕ_hat
end

@doc raw"""
    coadjoint_invariants(d::CoadjointOrbitDistribution{T})

Compute the exact operator invariants of `d` in precision `T`, returning a `NamedTuple` with
fields `mass`, `momentum`, `energy_kinetic`, `energy_potential`, `energy`, and
`purity_casimir`. Every field has type `T`, with `energy == energy_kinetic + energy_potential`
and `purity_casimir = Tr(ρ²) / (4π ħ)`.

Uses exact Fourier spectral operators on [`CoadjointFourierBasis`](@ref) and exact periodic
B-spline Galerkin matrices (`M`, `K`, `D`, `B0`) on [`CoadjointSplineBasis`](@ref).
"""
function coadjoint_invariants(
        d::CoadjointOrbitDistribution{T, <:CoadjointFourierBasis{T}}) where {T}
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
    GL = G_ov * Diagonal(Λ)
    purity_casimir = real(tr(GL * GL)) / (T(4) * T(π) * basis.hbar)
    energy = energy_kinetic + energy_potential

    return (
        mass = T(mass),
        momentum = T(momentum),
        energy_kinetic = T(energy_kinetic),
        energy_potential = T(energy_potential),
        energy = T(energy),
        purity_casimir = T(purity_casimir)
    )
end

function coadjoint_invariants(
        d::CoadjointOrbitDistribution{T, <:CoadjointSplineBasis{T}}) where {T}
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

    KC = basis.K * C
    DC = basis.D * C
    half_hbar2 = T(0.5) * basis.hbar^2
    energy_kinetic = zero(T)
    momentum = zero(T)
    @inbounds for a in 1:r
        la = Λ[a]
        ca = view(C, :, a)
        energy_kinetic += la * half_hbar2 * real(dot(ca, view(KC, :, a)))
        momentum += la * real(-im * basis.hbar * dot(ca, view(DC, :, a)))
    end

    G_ov = adjoint(C) * (basis.M * C)
    GL = G_ov * Diagonal(Λ)
    purity_casimir = real(tr(GL * GL)) / (T(4) * T(π) * basis.hbar)
    energy = energy_kinetic + energy_potential

    return (
        mass = T(mass),
        momentum = T(momentum),
        energy_kinetic = T(energy_kinetic),
        energy_potential = T(energy_potential),
        energy = T(energy),
        purity_casimir = T(purity_casimir)
    )
end
