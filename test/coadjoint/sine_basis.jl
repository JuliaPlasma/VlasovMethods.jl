using LinearAlgebra
using Test
using VlasovMethods
using VlasovMethods: AbstractCoadjointBasis

# Orthonormal sine-mode matrix Φ[j, m] = φ_m(x_j) on the nodes of `basis`, from the package's
# own mode evaluator.
function _sine_mode_matrix(basis::CoadjointSineBasis{T}) where {T}
    K = length(basis)
    return T[VlasovMethods._sine_mode(basis, m, basis.x[j]) for j in 1:K, m in 1:K]
end

# Orbitals U = √hx Φ C for sine coefficients C, in closed form from sinpi, without the package.
function _sine_orbitals(::Type{T}, K::Int, C::AbstractMatrix) where {T}
    S = [sqrt(2 / (K + 1)) * sinpi(m * j / (K + 1)) for j in 1:K, m in 1:K]
    return Matrix{Complex{T}}(S * C)
end

# Smooth rank-2 state on the first four sine modes, with orthonormal coefficient columns.
function _sine_state(::Type{T}, domain, K::Int; hbar) where {T}
    basis = CoadjointSineBasis((T(domain[1]), T(domain[2])), K; hbar = T(hbar))
    C = zeros(ComplexF64, K, 2)
    C[1:4, 1] = [1.0, 0.5im, 0.3, -0.2im]
    C[1:4, 2] = [0.2, -0.4, 0.8im, 0.3]
    C = Matrix(qr(C).Q)[:, 1:2]
    return CoadjointOrbitDistribution(basis, _sine_orbitals(T, K, C), T[0.6, 0.4])
end

function _sine_evolve(::Type{T}, order::Int, nsteps::Int; K = 8, hbar = 0.1,
        tend = 1.0) where {T}
    d = _sine_state(T, (0.0, 1.0), K; hbar)
    ws = CoadjointWorkspace(d)
    method = CoadjointSplitting(order)
    τ = T(tend / nsteps)
    for _ in 1:nsteps
        coadjoint_step!(d, method, ws, τ)
    end
    return d
end

# tr(ρ^m) for m = 1, 2, 3 through the r × r matrix Λ Uᴴ U, which has the nonzero spectrum of
# ρ = U Λ Uᴴ.
function _casimir_traces(d::CoadjointOrbitDistribution)
    A = Diagonal(d.Λ) * (adjoint(d.U) * d.U)
    return [real(tr(A^m)) for m in 1:3]
end

function _alloc_sine_step(d::D, method::M, ws::W, τ::T) where {D, M, W, T}
    coadjoint_step!(d, method, ws, τ)
    return @allocated coadjoint_step!(d, method, ws, τ)
end

function _alloc_sine_control(a::A) where {A}
    collect(a)
    return @allocated collect(a)
end

@testset "CoadjointSineBasis construction and orthonormality" begin
    for T in (Float32, Float64)
        basis = CoadjointSineBasis((zero(T), T(2)), 6; hbar = T(0.2))
        @test basis isa CoadjointSineBasis{T}
        @test basis isa AbstractCoadjointBasis{T}
        @test eltype(basis) === T
        @test length(basis) == 6
        @test basis.domain === (zero(T), T(2))
        @test basis.L === T(2)
        @test basis.hx === T(2) / T(7)
        @test basis.hbar === T(0.2)
        for v in (basis.x, basis.k, basis.T_kin, basis.G_hat)
            @test v isa Vector{T}
            @test length(v) == 6
        end
        # Exact diagonal kinetic eigenvalues and Dirichlet multipliers, against closed forms.
        for m in 1:6
            km = T(π) * T(m) / T(2)
            @test basis.T_kin[m] ≈ T(0.2)^2 / 2 * km^2 rtol = 4 * eps(T)
            @test basis.G_hat[m] ≈ inv(km)^2 rtol = 4 * eps(T)
        end
        @test basis.x ≈ T[j * T(2) / 7 for j in 1:6] rtol = 4 * eps(T)

        # Promotion from the domain endpoints.
        @test CoadjointSineBasis((0, 1), 3; hbar = 0.5) isa CoadjointSineBasis{Float64}
        @test CoadjointSineBasis((0.0f0, 1.0f0), 3; hbar = 0.5) isa
              CoadjointSineBasis{Float32}

        # Φᵀ Φ hx = I_K to machine precision, 4 K eps(T), on the DST-I nodes.
        for (a, b) in ((0, 1), (0.1, 0.7), (0, 3e-8), (0, 3e8), (-3e-8, 7e-8)),
            K in (1, 2, 64, 513)

            bs = CoadjointSineBasis((T(a), T(b)), K; hbar = T(0.2))
            Φ = _sine_mode_matrix(bs)
            @test opnorm(Φ' * Φ * bs.hx - I) <= 4 * K * eps(T)
            # A shifted domain uses the nodes a + j L / (K + 1).
            @test bs.x[1] ≈ T(a) + bs.L / T(K + 1) rtol = 4 * eps(T)
        end
        # For K = 1 the orthonormal DST-I is the identity.
        b1 = CoadjointSineBasis((zero(T), one(T)), 1; hbar = T(0.2))
        U1 = Complex{T}[T(0.6) + T(0.8) * im;;]
        @test VlasovMethods._sine_coefficients(b1, U1) isa Matrix{Complex{T}}
        @test VlasovMethods._sine_coefficients(b1, U1) == U1
    end
end

@testset "CoadjointSineBasis decided edges" begin
    for T in (Float32, Float64)
        dom = (zero(T), one(T))
        bad_K = r"^ArgumentError: CoadjointSineBasis requires K ≥ 1"
        bad_bool = r"^ArgumentError: CoadjointSineBasis requires an integer K ≥ 1, got the Bool"
        bad_dom = r"^ArgumentError: CoadjointSineBasis requires a finite domain"
        bad_hbar = r"^ArgumentError: CoadjointSineBasis requires finite hbar > 0"
        bad_ops = r"^ArgumentError: CoadjointSineBasis spectral operators are not finite"
        bad_T = r"^ArgumentError: CoadjointSineBasis requires T = Float32 or Float64"
        @test_throws bad_K CoadjointSineBasis(dom, 0; hbar = one(T))
        @test_throws bad_K CoadjointSineBasis(dom, -1; hbar = one(T))
        @test_throws bad_bool CoadjointSineBasis(dom, true; hbar = one(T))
        @test_throws bad_bool CoadjointSineBasis(dom, false; hbar = one(T))
        # A K whose K + 1 nodes and spacing are not representable in Int.
        bad_K_big = r"^ArgumentError: CoadjointSineBasis requires K < typemax\(Int\)"
        @test_throws bad_K_big CoadjointSineBasis(dom, big(10)^30; hbar = one(T))
        @test_throws bad_K_big CoadjointSineBasis(dom, typemax(Int); hbar = one(T))
        @test_throws bad_dom CoadjointSineBasis((one(T), one(T)), 4; hbar = one(T))
        @test_throws bad_dom CoadjointSineBasis((one(T), zero(T)), 4; hbar = one(T))
        for h in (zero(T), -zero(T), -one(T), T(Inf), T(NaN))
            @test_throws bad_hbar CoadjointSineBasis(dom, 4; hbar = h)
        end
        for e in (T(Inf), -T(Inf), T(NaN))
            @test_throws bad_dom CoadjointSineBasis((zero(T), e), 4; hbar = one(T))
            @test_throws bad_dom CoadjointSineBasis((e, one(T)), 4; hbar = one(T))
        end
        # L = b - a overflows to Inf from finite endpoints.
        @test_throws bad_dom CoadjointSineBasis((-floatmax(T), floatmax(T)), 4; hbar = one(T))
        # T_kin or G_hat that overflow.
        @test_throws bad_ops CoadjointSineBasis(dom, 4; hbar = floatmax(T))
        @test_throws bad_ops CoadjointSineBasis((zero(T), floatmax(T) / 2), 1; hbar = one(T))
        @test_throws bad_ops CoadjointSineBasis(
            (zero(T), nextfloat(zero(T))), 4; hbar = one(T))
        # G_hat that overflows, with a finite and positive T_kin.
        L_big, h_big = T === Float32 ? (T(1e30), T(1e12)) : (T(1e200), T(1e100))
        @test_throws bad_ops CoadjointSineBasis((zero(T), L_big), 1; hbar = h_big)
        # T_kin that underflows to zero, with a finite G_hat.
        @test_throws bad_ops CoadjointSineBasis(dom, 4; hbar = floatmin(T))
        # G_hat that underflows to zero, with a finite and positive T_kin.
        h_small = T === Float32 ? T(1e-20) : T(1e-160)
        @test_throws bad_ops CoadjointSineBasis((zero(T), floatmin(T)), 1; hbar = h_small)
        # Element types that FFTW's DST-I does not transform.
        @test_throws bad_T CoadjointSineBasis{BigFloat}((0, 1), 4; hbar = 1)
        @test_throws bad_T CoadjointSineBasis{Float16}((0, 1), 4; hbar = 1)

        # The phase-space constructor is not supported on a sine basis.
        @test_throws r"^ArgumentError: CoadjointOrbitDistribution: CoadjointSineBasis has no phase-space constructor" CoadjointOrbitDistribution(
            CoadjointSineBasis((zero(T), one(T)), 8; hbar = T(0.2)), (x, v) -> one(T))
    end
end

@testset "CoadjointSineBasis Dirichlet Poisson solve" begin
    # Rank-1 state U = √hx φ₁(x_j), Λ = [1]: n - n̄ = -(1/L) cos(2π(x - a)/L) and the exact
    # Dirichlet solution ϕ(x) = (L / (2π²)) sin²(π(x - a)/L).
    for T in (Float32, Float64), (a, b) in ((0, 1), (0.1, 0.7), (0, 3e-8), (0, 3e8))

        K = 64
        basis = CoadjointSineBasis((T(a), T(b)), K; hbar = T(0.2))
        U = reshape(Complex{T}.(sqrt(basis.hx) .* _sine_mode_matrix(basis)[:, 1]), K, 1)
        d = CoadjointOrbitDistribution(basis, U, T[1])
        ws = CoadjointWorkspace(d)
        n, ϕ = VlasovMethods._coadjoint_density_potential!(ws.data, basis, d.U, d.Λ)
        @test n isa Vector{T}
        @test ϕ isa Vector{T}
        L = basis.L
        ϕ_exact = (L / (2 * T(π)^2)) .* sinpi.((basis.x .- basis.domain[1]) ./ L) .^ 2
        @test maximum(abs.(ϕ .- ϕ_exact)) / maximum(abs.(ϕ_exact)) < 1e-3
    end
end

@testset "CoadjointSineBasis invariants" begin
    for T in (Float32, Float64)
        L = T(2)
        K = 16
        hbar = T(0.3)
        basis = CoadjointSineBasis((zero(T), L), K; hbar)

        # ψ = (φ₁ + i φ₂) / √2: mass 1, ⟨p⟩ = -8ħ / (3L), kinetic energy ħ²/2 (π/L)² (1 + 4)/2.
        C = zeros(ComplexF64, K, 1)
        C[1, 1] = 1 / sqrt(2)
        C[2, 1] = im / sqrt(2)
        d = CoadjointOrbitDistribution(basis, _sine_orbitals(T, K, C), T[1])
        inv_d = coadjoint_invariants(d)
        # The basis has no readout of f, so the field `minimum` is absent.
        @test keys(inv_d) === (:mass, :momentum, :energy, :evolved_energy, :l2,
            :energy_kinetic, :energy_potential, :purity_casimir)
        for v in values(inv_d)
            @test v isa T
        end
        @test inv_d.evolved_energy == inv_d.energy
        @test inv_d.l2 ≈ inv(sqrt(2 * T(π) * hbar)) rtol = 16 * eps(T)
        @test inv_d.mass ≈ one(T) rtol = 16 * eps(T)
        @test inv_d.momentum ≈ -8 * hbar / (3 * L) rtol = 64 * eps(T)
        @test inv_d.energy_kinetic ≈ hbar^2 / 2 * (T(π) / L)^2 * T(5) / 2 rtol = 64 * eps(T)
        @test inv_d.energy == inv_d.energy_kinetic + inv_d.energy_potential
        @test inv_d.purity_casimir ≈ inv(4 * T(π) * hbar) rtol = 16 * eps(T)

        # A real orbital carries no momentum; the potential energy of the mode-1 state is
        # ½ ∫ (n - n̄) ϕ dx = L / (16 π²).
        K1 = 64
        basis1 = CoadjointSineBasis((zero(T), L), K1; hbar)
        C1 = zeros(ComplexF64, K1, 1)
        C1[1, 1] = 1
        d1 = CoadjointOrbitDistribution(basis1, _sine_orbitals(T, K1, C1), T[1])
        inv1 = coadjoint_invariants(d1)
        @test abs(inv1.momentum) <= 16 * eps(T)
        @test inv1.energy_kinetic ≈ hbar^2 / 2 * (T(π) / L)^2 rtol = 64 * eps(T)
        @test inv1.energy_potential ≈ L / (16 * T(π)^2) rtol = 1e-2
        # The background term ½ n̄² ∫ q dx is exact, so at K = 16 the value carries the K⁻⁴ error
        # of the solve (9e-8 in Float64) and rounding, not the K⁻² error of the node sum of q.
        d16 = CoadjointOrbitDistribution(basis, _sine_orbitals(T, K, C1[1:K, :]), T[1])
        E16 = coadjoint_invariants(d16).energy_potential
        @test E16 ≈ L / (16 * T(π)^2) rtol = 1e-6 + 64 * eps(T)

        # The mass is Σ_a Λ_a ‖U_a‖², finite where the node density Λ / hx overflows.
        b1 = CoadjointSineBasis((zero(T), one(T)), 1; hbar)
        d_big = CoadjointOrbitDistribution(b1, ones(Complex{T}, 1, 1), [floatmax(T)])
        @test coadjoint_invariants(d_big).mass ≈ floatmax(T) rtol = 8 * eps(T)

        # l2 avoids overflow and underflow from squaring Λ, and preserves zero states.
        b_s = CoadjointSineBasis((zero(T), one(T)), K; hbar = one(T))
        U_s = fill(Complex{T}(inv(sqrt(T(K)))), K, 1)
        Λ_hi = T === Float32 ? T(6.0f19) : T(6.0e154)
        Λ_lo = T === Float32 ? T(1.0f-30) : T(1.0e-200)
        @test coadjoint_invariants(CoadjointOrbitDistribution(b_s, U_s, T[zero(T)])).l2 ===
              zero(T)
        i_hi = coadjoint_invariants(CoadjointOrbitDistribution(b_s, U_s, T[Λ_hi]))
        @test isfinite(i_hi.l2)
        @test i_hi.l2 ≈ Λ_hi / sqrt(T(2) * T(π)) rtol = 16 * eps(T)
        i_lo = coadjoint_invariants(CoadjointOrbitDistribution(b_s, U_s, T[Λ_lo]))
        @test i_lo.l2 > zero(T)
        @test i_lo.l2 ≈ Λ_lo / sqrt(T(2) * T(π)) rtol = 16 * eps(T)

        # Dead zero-column orbital with huge weight preserves the live mode's l2.
        Λ_dead = T === Float32 ? T(1.0f30) : T(1.0e250)
        Λ_live = T === Float32 ? T(1.0f-18) : T(1.0e-150)
        U_dead = hcat(zeros(Complex{T}, K), U_s)
        i_dead = coadjoint_invariants(CoadjointOrbitDistribution(b_s, U_dead, T[Λ_dead, Λ_live]))
        i_live = coadjoint_invariants(CoadjointOrbitDistribution(b_s, U_s, T[Λ_live]))
        @test i_dead.l2 > zero(T)
        @test i_dead.l2 ≈ i_live.l2 rtol = 16 * eps(T)

        # A rebound U or a resized Λ that no longer fits the basis
        U0 = d.U
        for rows in (K - 1, K + 1)
            d.U = zeros(Complex{T}, rows, 1)
            @test_throws Regex("^DimensionMismatch: coadjoint_invariants: d\\.U has $rows rows, expected $K\$") coadjoint_invariants(d)
        end
        d.U = U0
        for len in (0, 2)
            d.Λ = ones(T, len)
            @test_throws Regex("^DimensionMismatch: coadjoint_invariants: d\\.Λ has length $len, expected 1\$") coadjoint_invariants(d)
        end
        d.Λ = T[1]
        @test all(map(≈, values(coadjoint_invariants(d)), values(inv_d)))
    end
end

@testset "CoadjointSineBasis free-particle standing wave" begin
    # With Λ = [0] the potential vanishes and one step is the exact free evolution
    # ψ(t) = Σ c_m exp(-i E_m t / ħ) φ_m with E_m = ħ²/2 (mπ/L)².
    for T in (Float32, Float64), order in (2, 4)

        K = 12
        L = 1.5
        hbar = 0.3
        τ = 0.7
        basis = CoadjointSineBasis((zero(T), T(L)), K; hbar = T(hbar))
        C = zeros(ComplexF64, K, 1)
        C[1, 1] = 1 / sqrt(2)
        C[2, 1] = 1 / sqrt(2)
        d = CoadjointOrbitDistribution(basis, _sine_orbitals(T, K, C), T[0])
        coadjoint_step!(d, CoadjointSplitting(order), τ)
        E = [hbar^2 / 2 * (m * π / L)^2 for m in 1:K]
        C_t = C .* cis.(-τ .* E ./ hbar)
        @test d.U isa Matrix{Complex{T}}
        @test opnorm(ComplexF64.(d.U) - _sine_orbitals(Float64, K, C_t)) <= 64 * K * eps(T)
    end
end

@testset "CoadjointSineBasis conservation and wall density" begin
    # The drift of ‖UᴴU - I‖, mass and purity grows linearly in the step count, by up to about
    # 8.5 eps(T) per step: over n steps each stays within 32 n eps(T).
    for T in (Float32, Float64), order in (2, 4), K in (8, 64)
        nsteps = 20
        tol = 32 * nsteps * eps(T)
        d = _sine_state(T, (0.0, 1.0), K; hbar = 0.1)
        ws = CoadjointWorkspace(d)
        method = CoadjointSplitting(order)
        inv0 = coadjoint_invariants(d)
        cas0 = _casimir_traces(d)
        U_start = copy(d.U)
        for _ in 1:nsteps
            coadjoint_step!(d, method, ws, T(0.05))
        end
        inv1 = coadjoint_invariants(d)
        @test d.U isa Matrix{Complex{T}}
        @test opnorm(d.U - U_start) > 0.1
        @test d.Λ == T[0.6, 0.4]
        e_U = opnorm(d.U' * d.U - I)
        @test e_U < tol
        @test abs(inv1.mass - inv0.mass) / inv0.mass < tol
        @test abs(inv1.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir < tol
        # tr((Λ G)^m) with G = I + E changes by at most m ‖E‖ relative, to first order.
        rel = abs.(_casimir_traces(d) .- cas0) ./ cas0
        @test all(m -> rel[m] <= m * e_U + 8 * eps(T), 1:3)
        ρ = Hermitian(d.U * Diagonal(d.Λ) * adjoint(d.U))
        @test minimum(eigvals(ρ)) >= -tol
        a, b = d.basis.domain
        @test VlasovMethods._sine_density_at(d, a) == 0
        @test VlasovMethods._sine_density_at(d, b) == 0
        @test VlasovMethods._sine_density_at(d, (a + b) / 2) > 0
    end

    # The same bound over n = 200 steps, at the largest K too.
    nsteps = 200
    for T in (Float32, Float64), order in (2, 4), K in (8, 64, 513)
        d = _sine_state(T, (0.0, 1.0), K; hbar = 0.1)
        ws = CoadjointWorkspace(d)
        method = CoadjointSplitting(order)
        inv0 = coadjoint_invariants(d)
        for _ in 1:nsteps
            coadjoint_step!(d, method, ws, T(0.05))
        end
        inv1 = coadjoint_invariants(d)
        bound = 32 * nsteps * eps(T)
        @test opnorm(d.U' * d.U - I) <= bound
        @test abs(inv1.mass - inv0.mass) / inv0.mass <= bound
        @test abs(inv1.purity_casimir - inv0.purity_casimir) / inv0.purity_casimir <= bound
    end

    # Domains on which L * inv(L) != 1: the wall density stays exactly zero after two
    # Strang steps.
    for (T, b) in ((Float32, 0.21), (Float64, 0.09))
        d = _sine_state(T, (0.0, b), 16; hbar = 0.1)
        @test d.basis.L * inv(d.basis.L) != 1
        coadjoint_step!(d, CoadjointSplitting(2), T(0.01))
        coadjoint_step!(d, CoadjointSplitting(2), T(0.01))
        n_a = VlasovMethods._sine_density_at(d, zero(T))
        n_b = VlasovMethods._sine_density_at(d, T(b))
        @test n_a isa T
        @test n_a == 0
        @test n_b == 0
    end
end

@testset "CoadjointSineBasis wall negative control" begin
    # A cosine mode √(2/L) cos(π(x - a)/L) does not vanish at the walls; the same grid
    # function, expanded in the sine basis, does.
    for T in (Float32, Float64)
        K = 16
        basis = CoadjointSineBasis((T(0.1), T(0.7)), K; hbar = T(0.2))
        a, b = basis.domain
        L = basis.L
        cosine_mode(x) = sqrt(T(2) / L) * cospi((x - a) / L)
        @test abs(cosine_mode(a)) > 1
        @test abs(cosine_mode(b)) > 1
        U = Complex{T}.(sqrt(basis.hx) .* cosine_mode.(basis.x))
        U ./= norm(U)
        d = CoadjointOrbitDistribution(basis, reshape(U, K, 1), T[1])
        @test VlasovMethods._sine_density_at(d, a) == 0
        @test VlasovMethods._sine_density_at(d, b) == 0
    end
end

@testset "CoadjointSineBasis temporal convergence order" begin
    ref = _sine_evolve(Float64, 4, 2048).U
    slope(e1, e2) = log2(e1 / e2)
    for T in (Float32, Float64)
        @test _sine_evolve(T, 2, 8).U isa Matrix{Complex{T}}
        e2 = [opnorm(ComplexF64.(_sine_evolve(T, 2, n).U) - ref) for n in (8, 16, 32)]
        @test all(s -> abs(s - 2) <= 0.1, (slope(e2[1], e2[2]), slope(e2[2], e2[3])))
        e4 = [opnorm(ComplexF64.(_sine_evolve(T, 4, n).U) - ref) for n in (8, 16)]
        @test abs(slope(e4[1], e4[2]) - 4) <= 0.15
    end
end

@testset "CoadjointSineBasis energy conservation under the potential kick" begin
    # The step conserves the energy H = E_kin + ½ ∫ (n - n̄) ϕ up to the splitting error only
    # when the kick has the phase -τϕ/ħ: a kick of the other sign or of twice the strength
    # integrates another Hamiltonian, and the energy drift then stays above 0.02 whatever the
    # step. Mass 10 makes E_pot / E_kin ≈ 0.13.
    function energy_drift(::Type{T}, order, n) where {T}
        d = _sine_state(T, (0.0, 1.0), 8; hbar = 0.1)
        d = CoadjointOrbitDistribution(d.basis, d.U, T[6, 4])
        E0 = coadjoint_invariants(d).energy
        ws = CoadjointWorkspace(d)
        for _ in 1:n
            coadjoint_step!(d, CoadjointSplitting(order), ws, T(1 / n))
        end
        E1 = coadjoint_invariants(d).energy
        @test E1 isa T
        return Float64(abs(E1 - E0) / abs(E0))
    end
    for T in (Float32, Float64)
        e16, e32 = energy_drift(T, 2, 16), energy_drift(T, 2, 32)
        @test e32 < 1e-3
        @test e16 / e32 >= 3.5
        # In Float32 the rounding of the energy, up to about 1e-5 over 64 steps, hides the
        # order-4 drift, so the order-4 rate is asserted in Float64 only.
        @test energy_drift(T, 4, 16) < 1e-4
    end
    @test energy_drift(Float64, 4, 32) / energy_drift(Float64, 4, 64) >= 12
end

@testset "CoadjointSineBasis step edges and rollback" begin
    for T in (Float32, Float64)
        d = _sine_state(T, (0.0, 1.0), 8; hbar = 0.1)
        ws = CoadjointWorkspace(d)
        U0 = copy(d.U)

        # dt = 0 is a no-op.
        @test coadjoint_step!(d, CoadjointSplitting(2), ws, zero(T)) === d
        @test d.U == U0

        # A non-finite step throws and leaves d.U untouched.
        for τ in (T(NaN), T(Inf), -T(Inf))
            @test_throws r"^ArgumentError: the step τ is not finite" coadjoint_step!(
                d, CoadjointSplitting(2), ws, τ)
            @test d.U == U0
        end

        # A kinetic phase overflow after the first potential kick rolls d.U back bit-exact.
        for order in (2, 4)
            @test_throws r"^coadjoint_step!: sine kinetic phase overflowed" coadjoint_step!(
                d, CoadjointSplitting(order), ws, floatmax(T) / 4)
            @test d.U == U0
        end
        # A potential-kick phase overflow rolls d.U back bit-exact too: with a large τ and a
        # tiny hbar the kick phase of the first substep overflows.
        dk = _sine_state(T, (0.0, 1.0), 8; hbar = 1e-12)
        Uk = copy(dk.U)
        @test_throws r"^coadjoint_step!: sine potential kick phase overflowed" coadjoint_step!(
            dk, CoadjointSplitting(2), floatmax(T) / 4)
        @test dk.U == Uk
        # The second half kick of an order-2 step overflows after a finite first kick: the
        # message names the sine kick, and d.U rolls back bit-exact.
        b2 = CoadjointSineBasis((zero(T), one(T)), 4; hbar = T(1e-3))
        U2 = zeros(Complex{T}, 4, 2)
        U2[1, 1] = 1
        U2[4, 2] = 1
        d2 = CoadjointOrbitDistribution(b2, U2, fill(floatmax(T) / 1800, 2))
        ws2 = CoadjointWorkspace(d2)
        U20 = copy(d2.U)
        _, ϕ0 = VlasovMethods._coadjoint_density_potential!(ws2.data, b2, copy(d2.U), d2.Λ)
        @test all(isfinite, (T(0.5) * T(64)) .* ϕ0 ./ b2.hbar)
        @test_throws r"^coadjoint_step!: sine potential kick phase overflowed" coadjoint_step!(
            d2, CoadjointSplitting(2), ws2, T(64))
        @test d2.U == U20

        # A workspace of another basis kind throws before any write.
        kind = r"^ArgumentError: coadjoint_step!: workspace basis kind"
        spline = CoadjointSplineBasis((zero(T), one(T)), 8, 3; hbar = T(0.1))
        @test_throws kind coadjoint_step!(
            d, CoadjointSplitting(2), CoadjointWorkspace(spline, 2), T(0.01))
        @test d.U == U0
        fourier = CoadjointFourierBasis((zero(T), one(T)), 8; hbar = T(0.1))
        @test_throws kind coadjoint_step!(
            d, CoadjointSplitting(2), CoadjointWorkspace(fourier, 2), T(0.01))
        ds = CoadjointOrbitDistribution(spline, Matrix{Complex{T}}(I, 8, 2), T[0.5, 0.5])
        Us = copy(ds.U)
        @test_throws kind coadjoint_step!(
            ds, CoadjointSplitting(2), CoadjointWorkspace(d), T(0.01))
        @test ds.U == Us
        @test d.U == U0

        # CoadjointIntegrator refuses a sine/spline pair of the same size, domain and hbar.
        integrator_kind = r"^ArgumentError: CoadjointIntegrator: workspace basis kind"
        @test_throws integrator_kind CoadjointIntegrator(
            d, CoadjointSplitting(2), CoadjointWorkspace(spline, 2), (0.0, 0.1), 0.05)
        @test_throws integrator_kind CoadjointIntegrator(
            ds, CoadjointSplitting(2), CoadjointWorkspace(d), (0.0, 0.1), 0.05)
    end
end

@testset "CoadjointSineBasis Poisson solve convergence in K" begin
    # Mode-1 state U = √hx φ₁(x_j), Λ = [1]: n - n̄ = -(1/L) cos(2π(x - a)/L) and the exact
    # potential ϕ(x) = (L / (2π²)) sin²(π(x - a)/L). The neutralising background is solved in
    # closed form, so the relative maximum error of ϕ on the nodes falls as K⁻⁴, from 4.8e-5 at
    # K = 16 to 2.2e-7 at K = 64 and 9.0e-10 at K = 256 in Float64.
    function potential_error(::Type{T}, K) where {T}
        basis = CoadjointSineBasis((zero(T), one(T)), K; hbar = T(0.2))
        U = reshape(Complex{T}.(sqrt(basis.hx) .* _sine_mode_matrix(basis)[:, 1]), K, 1)
        d = CoadjointOrbitDistribution(basis, U, T[1])
        ws = CoadjointWorkspace(d)
        _, ϕ = VlasovMethods._coadjoint_density_potential!(ws.data, basis, d.U, d.Λ)
        ϕ_exact = (basis.L / (2 * π^2)) .*
                  sinpi.(Float64.(basis.x) ./ Float64(basis.L)) .^ 2
        return maximum(abs.(Float64.(ϕ) .- ϕ_exact)) / maximum(abs.(ϕ_exact))
    end
    e = [potential_error(Float64, K) for K in (16, 64, 256)]
    @test e[1] < 1e-4
    @test e[1] / e[2] >= 100
    @test e[2] / e[3] >= 100
    # Float32 rounds ϕ at 6e-8 relative, so only the coarse error is asserted.
    @test potential_error(Float32, 16) < 1e-4
end

@testset "CoadjointSineBasis Poisson solve near floatmax" begin
    # K = 1: the orthonormal DST-I is the identity, so one orbital U = [1] of weight Λ on (0, L)
    # has n = 2Λ / L, n̄ = Λ / L, q = L² / 8 and ϕ = (L / π)² n - n̄ q = Λ L (2 / π² - 1 / 8).
    # The reference rounds a few times and the difference cancels about 3× (ϕ) and 6× (energy).
    for T in (Float32, Float64)
        # hx² overflows, although q = hx² / 2, ϕ and the potential energy are finite.
        L = T(2.2) * sqrt(floatmax(T))
        b = CoadjointSineBasis((zero(T), L), 1; hbar = L / 3)
        d = CoadjointOrbitDistribution(b, ones(Complex{T}, 1, 1), T[1])
        _, ϕ = VlasovMethods._coadjoint_density_potential!(
            CoadjointWorkspace(d).data, b, d.U, d.Λ)
        @test ϕ[1] ≈ L * (2 / T(π)^2 - T(1) / 8) rtol = 32 * eps(T)
        # ½ hx (n ϕ - n̄ q n) + mass² L / 24 = L (1 / π² - 1 / 12).
        E = coadjoint_invariants(d).energy_potential
        @test E ≈ L * (1 / T(π)^2 - T(1) / 12) rtol = 32 * eps(T)

        # q = L² / 8 overflows for L > √8 sqrt(floatmax), although n̄ q = L / 8, ϕ and the
        # potential energy are finite.
        L3 = T(3) * sqrt(floatmax(T))
        b3 = CoadjointSineBasis((zero(T), L3), 1; hbar = L3 / 3)
        d3 = CoadjointOrbitDistribution(b3, ones(Complex{T}, 1, 1), T[1])
        _, ϕ3 = VlasovMethods._coadjoint_density_potential!(
            CoadjointWorkspace(d3).data, b3, d3.U, d3.Λ)
        @test ϕ3[1] ≈ L3 * (2 / T(π)^2 - T(1) / 8) rtol = 32 * eps(T)
        E3 = coadjoint_invariants(d3).energy_potential
        @test E3 ≈ L3 * (1 / T(π)^2 - T(1) / 12) rtol = 32 * eps(T)

        # The unnormalised DST-I of n = 2Λ overflows, although ϕ is finite.
        Λ = floatmax(T) / 3
        b2 = CoadjointSineBasis((zero(T), one(T)), 1; hbar = one(T))
        d2 = CoadjointOrbitDistribution(b2, ones(Complex{T}, 1, 1), T[Λ])
        _, ϕ2 = VlasovMethods._coadjoint_density_potential!(
            CoadjointWorkspace(d2).data, b2, d2.U, d2.Λ)
        @test ϕ2[1] ≈ Λ * (2 / T(π)^2 - T(1) / 8) rtol = 32 * eps(T)
    end
end

@testset "CoadjointSineBasis potential kick is the gradient of the potential energy" begin
    # The kick phase is -τϕ_j/ħ with hx ϕ_j the derivative of E_pot with respect to the node
    # density up to a constant. The scaling U_j ↦ (1 + ε c_j) U_j with Σ_j n_j c_j = 0 changes
    # the mass at order ε² only, so E_pot(ε) - E_pot(-ε) = 4 ε hx Σ_j ϕ_j n_j c_j up to O(ε²)
    # relative, whatever the constant. K = 4 keeps the DST-I error of the background large
    # enough that an energy built from another solve of the background differs by more than
    # the tolerance.
    for T in (Float32, Float64)
        K = 4
        ε = T == Float32 ? T(1e-2) : T(1e-4)
        d = _sine_state(T, (0.0, 1.0), K; hbar = 0.1)
        d = CoadjointOrbitDistribution(d.basis, d.U, T[6, 4])
        ws = CoadjointWorkspace(d)
        n, ϕ = VlasovMethods._coadjoint_density_potential!(ws.data, d.basis, d.U, d.Λ)
        n, ϕ = copy(n), copy(ϕ)
        c = T[1, -2, 3, -1]
        c .-= sum(n .* c) / sum(n)
        c ./= maximum(abs, c)
        function energy_at(ε)
            Uε = d.U .* (1 .+ ε .* c)
            return coadjoint_invariants(
                CoadjointOrbitDistribution(d.basis, Uε, d.Λ)).energy_potential
        end
        fd = (energy_at(ε) - energy_at(-ε)) / (2 * ε)
        @test fd ≈ 2 * d.basis.hx * sum(ϕ .* n .* c) rtol = 10 * (ε^2 + eps(T) / ε)
    end
end

@testset "CoadjointSineBasis warm-step allocation" begin
    for T in (Float32, Float64)
        d = _sine_state(T, (0.0, 1.0), 32; hbar = 0.1)
        ws = CoadjointWorkspace(d)
        @test _alloc_sine_control(d.Λ) > 0
        for order in (2, 4)
            @test _alloc_sine_step(d, CoadjointSplitting(order), ws, T(0.01)) == 0
        end
    end
end

@testset "CoadjointSineBasis order-4 Yoshida composition and workspace reuse, $T" for T in (
    Float64, Float32)
    K = 32
    d0 = _sine_state(T, (0.0, 1.0), K; hbar = 0.1)
    basis = d0.basis
    τ = T(0.1)
    c = cbrt(T(2))
    w1 = inv(T(2) - c)
    w0 = -c * w1

    # One order-4 step vs three order-2 substeps (each with its own density/potential solves).
    d4 = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
    d2 = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
    ws4 = CoadjointWorkspace(d4)
    ws2 = CoadjointWorkspace(d2)
    coadjoint_step!(d4, CoadjointSplitting(4), ws4, τ)
    coadjoint_step!(d2, CoadjointSplitting(2), ws2, w1 * τ)
    coadjoint_step!(d2, CoadjointSplitting(2), ws2, w0 * τ)
    coadjoint_step!(d2, CoadjointSplitting(2), ws2, w1 * τ)
    @test eltype(d4.U) === Complex{T}
    @test d4.U != d0.U
    @test norm(d4.U - d2.U) / norm(d2.U) <= 256 * eps(T)

    # Order-4 time-reversibility: forward τ then backward -τ recovers d0.U to round-off.
    coadjoint_step!(d4, CoadjointSplitting(4), ws4, -τ)
    @test eltype(d4.U) === Complex{T}
    @test norm(d4.U - d0.U) / norm(d0.U) <= 256 * eps(T)

    # No cross-call potential carry: two order-4 steps on one workspace with d.U changed
    # between them match a second step on a fresh workspace bitwise.
    for mutate_kind in (:phase, :swap)
        d_reused = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
        ws_reused = CoadjointWorkspace(d_reused)
        coadjoint_step!(d_reused, CoadjointSplitting(4), ws_reused, τ)
        if mutate_kind === :phase
            d_reused.U[1, :] .*= cis(one(T))
        else
            row1 = copy(d_reused.U[1, :])
            d_reused.U[1, :] .= d_reused.U[K ÷ 2, :]
            d_reused.U[K ÷ 2, :] .= row1
        end
        d_fresh = CoadjointOrbitDistribution(basis, copy(d_reused.U), copy(d_reused.Λ))
        ws_fresh = CoadjointWorkspace(d_fresh)
        coadjoint_step!(d_reused, CoadjointSplitting(4), ws_reused, τ)
        coadjoint_step!(d_fresh, CoadjointSplitting(4), ws_fresh, τ)
        @test eltype(d_reused.U) === Complex{T}
        @test d_reused.U == d_fresh.U
    end

    # Direct check that reuse_potential = true reads workspace.data.ϕ without recomputing it.
    d_a = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
    d_b = CoadjointOrbitDistribution(basis, copy(d0.U), copy(d0.Λ))
    ws_a = CoadjointWorkspace(d_a)
    ws_b = CoadjointWorkspace(d_b)
    fill!(ws_a.data.ϕ, T(2.5))
    VlasovMethods._strang_substep!(d_a.U, d_a.Λ, basis, ws_a.data, τ, true)
    VlasovMethods._strang_substep!(d_b.U, d_b.Λ, basis, ws_b.data, τ, false)
    @test norm(d_a.U - d_b.U) / norm(d_b.U) > T(1e-2)
end

@testset "Three-argument coadjoint_step! infers state type on CoadjointSineBasis, $T" for T in (
    Float64, Float32)
    d = _sine_state(T, (0.0, 1.0), 16; hbar = 0.1)
    for ord in (2, 4)
        ret = @inferred coadjoint_step!(d, CoadjointSplitting(ord), T(0.02))
        @test ret === d && eltype(ret.U) === Complex{T}
    end
end
