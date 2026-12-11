using LinearAlgebra
using Test
using VlasovMethods
using VlasovMethods: _kraus_operators

const COADJOINT_COLLISION_EXPORTS = (
    :CoadjointLindbladCollision,
    :CoadjointCollisionWorkspace,
    :coadjoint_collision_step!
)

function _allocations(f::F, args...) where {F}
    f(args...)
    return @allocated f(args...)
end

# The fixture: N = 16 Fourier modes on (0, 2π) with hbar = 1/5, so that the momentum lattice
# v = n / 5, n = -8:7, has kinetic energies v^2 / 2 from 0 to 1.28, of the order of T_eq = 1.
const COLL_N = 16
const COLL_L = 2π

function _coll_basis(::Type{T}) where {T}
    CoadjointFourierBasis((zero(T), T(COLL_L)), COLL_N;
        hbar = T(0.2))
end

# A pure, filamented rank-1 state: a Gaussian packet with momentum kick 3 and a second
# packet with kick -5, normalised to mass one.
function _pure_state(basis::CoadjointFourierBasis{T}) where {T}
    x = basis.x
    ψ = Complex{T}[exp(-T(2) * (xj - T(2))^2) * cis(T(3) * xj) +
                   T(0.6) * exp(-T(2) * (xj - T(4))^2) * cis(-T(5) * xj) for xj in x]
    ψ ./= norm(ψ)
    return CoadjointOrbitDistribution(basis, reshape(ψ, :, 1), T[1])
end

_rho(d) = d.U * Diagonal(d.Λ) * adjoint(d.U)

function _unitary_dft(::Type{T}, N::Int) where {T}
    return Complex{T}[cispi(-2 * (m - 1) * (j - 1) / N) / sqrt(N) for m in 1:N, j in 1:N]
end

# The discrete Gibbs state exp(-T_kin / T_eq) / Z, diagonal in the momentum representation,
# in the position representation of the orbitals.
function _gibbs(basis::CoadjointFourierBasis{T}, T_eq::T) where {T}
    π_n = exp.(-basis.T_kin ./ T_eq)
    π_n ./= sum(π_n)
    F = _unitary_dft(T, basis.N)
    return adjoint(F) * Diagonal(π_n) * F
end

# The Lindblad dissipator γ Σ_m (L_m ρ L_mᴴ - {L_mᴴ L_m, ρ} / 2) of the jump operators of `coll`.
function _dissipator(coll, ρ)
    D = zero(ρ)
    for L in coll.L
        LhL = adjoint(L) * L
        D .+= L * ρ * adjoint(L) .- (LhL * ρ .+ ρ * LhL) ./ 2
    end
    return coll.γ .* D
end

function _entropy(Λ::AbstractVector{T}) where {T}
    p = Λ ./ sum(Λ)
    return -sum(x -> x > zero(T) ? x * log(x) : zero(T), p)
end

_unitarity_error(d) = opnorm(adjoint(d.U) * d.U - I)

_mass_tol(::Type{Float64}) = 1e-13
_mass_tol(::Type{Float32}) = 1.0f-5
_unitary_tol(::Type{Float64}) = 1e-12
# Float32: the orthogonality of LAPACK's eigenvectors, O(N eps), measured at 93 eps for N = 16.
_unitary_tol(::Type{Float32}) = 256 * eps(Float32)
_kraus_tol(::Type{Float64}) = 1e-13
_kraus_tol(::Type{Float32}) = 1.0f-5

@testset "Exports and docstrings" begin
    exported = names(VlasovMethods)
    for sym in COADJOINT_COLLISION_EXPORTS
        @test sym in exported
        @test Base.Docs.hasdoc(VlasovMethods, sym)
    end
end

@testset "Constructor and argument validation, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
    @test coll isa CoadjointLindbladCollision{T}
    @test coll.γ isa T && coll.γ == T(1)
    @test coll.T_eq isa T && coll.T_eq == T(1)
    @test coll.rmax == COLL_N
    @test coll.L isa Vector{Matrix{Complex{T}}}
    @test all(L -> size(L) == (COLL_N, COLL_N), coll.L)

    # γ < 0, T_eq ≤ 0, rmax < 1, non-finite and Bool arguments throw.
    for kw in ((; γ = -T(1), T_eq = T(1)), (; γ = T(1), T_eq = zero(T)),
        (; γ = T(1), T_eq = -T(1)), (; γ = T(NaN), T_eq = T(1)),
        (; γ = T(Inf), T_eq = T(1)), (; γ = T(1), T_eq = T(Inf)),
        (; γ = T(1), T_eq = T(NaN)), (; γ = true, T_eq = T(1)),
        (; γ = T(1), T_eq = true), (; γ = T(1), T_eq = T(1), rmax = 0),
        (; γ = T(1), T_eq = T(1), rmax = -2), (; γ = T(1), T_eq = T(1), rmax = true),
        (; γ = T(1), T_eq = T(1), rmax = COLL_N + 1),
        (; γ = T(1), T_eq = T(1), rtol = -T(1)), (; γ = T(1), T_eq = T(1), rtol = T(NaN)),
        (; γ = T(1), T_eq = T(1), rtol = nextfloat(one(T))),
        (; γ = T(1), T_eq = T(1), rtol = false))
        @test_throws r"^ArgumentError: CoadjointLindbladCollision: " CoadjointLindbladCollision(
            basis; kw...)
    end
    # γ = 0 is a valid, collisionless operator.
    @test CoadjointLindbladCollision(basis; γ = zero(T), T_eq = T(1)).γ == zero(T)

    ws = CoadjointCollisionWorkspace(coll)
    d = _pure_state(basis)
    U0 = copy(d.U)
    Λ0 = copy(d.Λ)
    # dt < 0, non-finite dt and Bool dt throw before any write.
    for dt in (-T(0.1), T(NaN), T(Inf), -T(Inf), true, false)
        @test_throws r"^ArgumentError: coadjoint_collision_step!: the step must be" coadjoint_collision_step!(
            d, coll, dt, ws)
        @test d.U == U0 && d.Λ == Λ0
    end
    # γ * dt that overflows in T throws.
    coll_big = CoadjointLindbladCollision(basis; γ = floatmax(T) / 2, T_eq = T(1))
    @test_throws r"^ArgumentError: coadjoint_collision_step!: γ \* dt" coadjoint_collision_step!(
        d, coll_big, T(4), ws)
    @test d.U == U0 && d.Λ == Λ0
    # A non-finite or negative state throws.
    d_bad = _pure_state(basis)
    d_bad.U[1, 1] = Complex{T}(NaN)
    @test_throws r"^ArgumentError: coadjoint_collision_step!: d.U contains non-finite" coadjoint_collision_step!(
        d_bad, coll, T(0.1), ws)
    d_neg = CoadjointOrbitDistribution(basis, Matrix{Complex{T}}(I, COLL_N, 2), T[1, 0])
    for bad in (-T(0.1), T(NaN))
        d_neg.Λ[2] = bad
        @test_throws r"^ArgumentError: coadjoint_collision_step!: d.Λ must be" coadjoint_collision_step!(
            d_neg, coll, T(0.1), ws)
    end
    # Inconsistent shapes of d.U and d.Λ throw.
    d_dim = _pure_state(basis)
    d_dim.Λ = T[1, 0]
    @test_throws r"^DimensionMismatch: coadjoint_collision_step!: d.U is \(16, 1\) and d.Λ has length 2$" coadjoint_collision_step!(
        d_dim, coll, T(0.1), ws)
    # A workspace of another rank cap throws.
    ws4 = CoadjointCollisionWorkspace(CoadjointLindbladCollision(
        basis; γ = T(1), T_eq = T(1),
        rmax = 4))
    @test_throws r"^ArgumentError: coadjoint_collision_step!: workspace rank cap" coadjoint_collision_step!(
        d, coll, T(0.1), ws4)
    # A distribution on another grid, or a workspace of another grid, throws.
    other = CoadjointFourierBasis((zero(T), T(COLL_L)), COLL_N; hbar = T(0.3))
    @test_throws r"^ArgumentError: coadjoint_collision_step!: the collision operator basis" coadjoint_collision_step!(
        _pure_state(other), coll, T(0.1), ws)
    ws_other = CoadjointCollisionWorkspace(CoadjointLindbladCollision(other; γ = T(1),
        T_eq = T(1)))
    @test_throws r"^ArgumentError: coadjoint_collision_step!: the workspace basis" coadjoint_collision_step!(
        d, coll, T(0.1), ws_other)
    @test d.U == U0 && d.Λ == Λ0
end

@testset "Nearest-neighbour thermal ladder, $T" for T in (Float64, Float32)
    # In the momentum representation each jump joins lattice momenta n and n + 1 for
    # n = -N/2:N/2-2, once down and once up: 2 (N - 1) transitions, none across the Nyquist wrap.
    basis = _coll_basis(T)
    T_eq = T(0.7)
    coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq)
    F = _unitary_dft(T, COLL_N)
    nmode(m) = m <= COLL_N ÷ 2 ? m - 1 : m - 1 - COLL_N
    transitions = Tuple{Int, Int, T}[]
    for L in coll.L
        L_hat = F * L * adjoint(F)
        for j in 1:COLL_N, i in 1:COLL_N

            abs(L_hat[i, j]) > T(1e-3) && push!(transitions, (nmode(j), nmode(i),
                abs(L_hat[i, j])))
        end
    end
    @test length(transitions) == 2 * (COLL_N - 1)
    @test all(((from, to, _),) -> abs(from - to) == 1, transitions)
    E(n) = (basis.hbar * n)^2 / 2
    for (from, to, amp) in transitions
        expected = E(to) < E(from) ? one(T) : exp(-(E(to) - E(from)) / (2 * T_eq))
        @test isapprox(amp, expected; rtol = 64 * eps(T))
    end
end

@testset "Trace-preserving Kraus operators, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    for γ in (T(0.25), T(1), T(5))
        coll = CoadjointLindbladCollision(basis; γ = γ, T_eq = T(1))
        # γ * dt from 1e-3 to the stiff 5.0 and beyond.
        for dt in (T(1e-3), T(0.2), T(5) / γ, T(1e3), floatmax(T) / γ)
            K = _kraus_operators(coll, dt)
            @test K isa Vector{Matrix{Complex{T}}}
            @test length(K) == length(coll.L) + 1
            S = sum(adjoint(Kj) * Kj for Kj in K)
            @test opnorm(S - I) < _kraus_tol(T)
        end
    end
end

@testset "Positivity, mass and unitarity for any dt, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll)
    # Stiff γ * dt = 5.0, steps far beyond it up to floatmax(T), where γ dt Σ Lᴴ L overflows,
    # and steps down to the smallest subnormal.
    for dt in (T(5), T(1e-2), T(1e2), T(1e6), floatmax(T) / 2, floatmax(T),
        nextfloat(zero(T)), floatmin(T), eps(T))
        d = _pure_state(basis)
        mass0 = coadjoint_invariants(d).mass
        @test mass0 isa T
        for _ in 1:10
            @test coadjoint_collision_step!(d, coll, dt, ws) === d
            @test d.U isa Matrix{Complex{T}}
            @test d.Λ isa Vector{T}
            @test size(d.U) == (COLL_N, coll.rmax)
            @test minimum(d.Λ) >= zero(T)
            @test issorted(d.Λ; rev = true)
            mass = coadjoint_invariants(d).mass
            @test mass isa T
            @test abs(mass - mass0) < _mass_tol(T)
            @test abs(sum(d.Λ) - mass0) < _mass_tol(T)
            @test _unitarity_error(d) < _unitary_tol(T)
        end
        # The eigenvalues of ρ itself, not only the stored weights, are non-negative.
        @test minimum(eigvals(Hermitian(_rho(d)))) >= -_unitary_tol(T)
    end
end

@testset "Rank cap and rtol truncation preserve mass, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    for (rmax, rtol) in ((4, zero(T)), (1, zero(T)), (COLL_N, T(1e-2)), (COLL_N, one(T)))
        coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1), rmax, rtol)
        ws = CoadjointCollisionWorkspace(coll)
        d = _pure_state(basis)
        mass0 = sum(d.Λ)
        for _ in 1:5
            coadjoint_collision_step!(d, coll, T(0.5), ws)
            @test size(d.U) == (COLL_N, rmax)
            @test length(d.Λ) == rmax
            @test minimum(d.Λ) >= zero(T)
            @test abs(sum(d.Λ) - mass0) < _mass_tol(T)
            @test _unitarity_error(d) < _unitary_tol(T)
            @test all(λ -> iszero(λ) || λ >= rtol * d.Λ[1], d.Λ)
        end
        # A zero state stays zero: no weight is kept, and none is rescaled.
        d0 = CoadjointOrbitDistribution(basis, Matrix{Complex{T}}(I, COLL_N, 1), T[0])
        coadjoint_collision_step!(d0, coll, T(0.5), ws)
        @test all(iszero, d0.Λ)
        @test _unitarity_error(d0) < _unitary_tol(T)
    end
end

@testset "Non-negative weights in round-off on a rank-deficient ρ', $T" for T in (
    Float64, Float32)
    # From a rank-1 state, ρ' has rank at most 1 + length(coll.L) < N, so most of its N
    # eigenvalues are zero up to round-off of either sign.
    basis = _coll_basis(T)
    coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
    @test 1 + length(coll.L) < COLL_N
    ws = CoadjointCollisionWorkspace(coll)
    for dt in (T(1e-3), T(0.1), T(5))
        d = _pure_state(basis)
        coadjoint_collision_step!(d, coll, dt, ws)
        @test count(iszero, d.Λ) + count(>(zero(T)), d.Λ) == COLL_N
        @test minimum(d.Λ) >= zero(T)
    end
end

@testset "Entropy increases towards the Gibbs equilibrium, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    T_eq = T(1)
    ρG = _gibbs(basis, T_eq)
    S_gibbs = _entropy(eigvals(Hermitian(ρG)))

    # Relaxation runs from the pure filamented state at γ * dt = 0.1 and 0.05: S_vN never
    # decreases, beyond 8 ulp, and the final state lies within O(γ dt) of the Gibbs state.
    final_err = T[]
    for dt in (T(0.1), T(0.05))
        coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq)
        ws = CoadjointCollisionWorkspace(coll)
        d = _pure_state(basis)
        S = T[_entropy(d.Λ)]
        @test S[1] == zero(T)
        # t = 200 relaxes the slowest mode of the ladder to below the O(γ dt) offset.
        nsteps = round(Int, T(200) / dt)
        for _ in 1:nsteps
            coadjoint_collision_step!(d, coll, dt, ws)
            push!(S, _entropy(d.Λ))
        end
        @test eltype(S) == T
        @test all(n -> S[n + 1] >= S[n] - 8 * eps(T) * max(one(T), S[n]), 1:nsteps)
        @test S[end] > T(0.9) * S_gibbs
        push!(final_err, opnorm(_rho(d) - ρG))
    end
    # The fixed point of the Kraus map is the Gibbs state up to O(γ dt): the distance halves
    # with dt and is small.
    @test final_err[1] < T(0.05)
    @test T(1.6) < final_err[1] / final_err[2] < T(2.4)
end

@testset "Gibbs state is the thermal fixed point (detailed balance), $T" for T in (
    Float64, Float32)
    basis = _coll_basis(T)
    for T_eq in (T(0.3), T(1), T(4))
        coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq)
        ρG = _gibbs(basis, T_eq)
        # The Lindblad generator vanishes on the Gibbs state.
        @test opnorm(_dissipator(coll, ρG)) < 64 * eps(T)
        # Hence one Kraus step moves it by O((γ dt)^2): the change drops fourfold when dt halves.
        ws = CoadjointCollisionWorkspace(coll)
        F = eigen(Hermitian(ρG))
        Δ = T[]
        for dt in (T(0.02), T(0.01))
            d = CoadjointOrbitDistribution(basis, F.vectors, max.(F.values, zero(T)))
            ρ0 = _rho(d)
            coadjoint_collision_step!(d, coll, dt, ws)
            push!(Δ, opnorm(_rho(d) - ρ0))
        end
        T == Float64 && @test T(3.2) < Δ[1] / Δ[2] < T(4.8)
        @test Δ[1] < T(1e-3)
    end
end

@testset "γ = 0 and dt = 0 are bit-exact no-ops without allocation, $T" for T in (
    Float64, Float32)
    basis = _coll_basis(T)
    coll0 = CoadjointLindbladCollision(basis; γ = zero(T), T_eq = T(1))
    coll1 = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll1)
    for (coll, dt) in ((coll0, T(0.5)), (coll0, T(5)), (coll1, zero(T)), (coll1, -zero(T)))
        d = _pure_state(basis)
        U = d.U
        Λ = d.Λ
        U0 = copy(U)
        Λ0 = copy(Λ)
        @test coadjoint_collision_step!(d, coll, dt, ws) === d
        @test d.U === U && d.Λ === Λ
        @test isequal(d.U, U0) && isequal(d.Λ, Λ0)
        @test _allocations(coadjoint_collision_step!, d, coll, dt, ws) == 0
    end
end

@testset "Negative control: explicit-Euler Lindblad breaks positivity, $T" for T in (
    Float64, Float32)
    basis = _coll_basis(T)
    coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll)
    for dt in (T(5), T(1))
        d = _pure_state(basis)
        ρ = _rho(d)
        ρ_euler = ρ .+ dt .* _dissipator(coll, ρ)
        @test minimum(eigvals(Hermitian((ρ_euler .+ adjoint(ρ_euler)) ./ 2))) < -T(0.1)
        # The Kraus step on the same fixture and dt stays positive.
        coadjoint_collision_step!(d, coll, dt, ws)
        @test minimum(d.Λ) >= zero(T)
    end
end

@testset "Overflow throws and leaves the state unchanged, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    # Four weights floatmax(T) / 2 on one and the same orbital e_1: ρ[1, 1] = 2 floatmax(T), so
    # the mixed density matrix overflows.
    coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll)
    U1 = zeros(Complex{T}, COLL_N, 4)
    U1[1, :] .= one(T)
    d = CoadjointOrbitDistribution(basis, U1, fill(floatmax(T) / 2, 4))
    U0 = copy(d.U)
    Λ0 = copy(d.Λ)
    @test_throws r"^coadjoint_collision_step!: the mixed density matrix overflowed" coadjoint_collision_step!(
        d, coll, T(1), ws)
    @test isequal(d.U, U0) && isequal(d.Λ, Λ0)

    # Two weights floatmax(T) whose sum overflows: the mass rescaling of a rank cap overflows.
    coll4 = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1), rmax = 4)
    ws4 = CoadjointCollisionWorkspace(coll4)
    U = zeros(Complex{T}, COLL_N, 2)
    U[1, 1] = U[2, 1] = U[1, 2] = inv(sqrt(T(2)))
    U[2, 2] = -inv(sqrt(T(2)))
    d2 = CoadjointOrbitDistribution(basis, U, T[floatmax(T), floatmax(T)])
    U0 = copy(d2.U)
    Λ0 = copy(d2.Λ)
    @test_throws r"^coadjoint_collision_step!: the eigendecomposition overflowed" coadjoint_collision_step!(
        d2, coll4, T(1), ws4)
    @test isequal(d2.U, U0) && isequal(d2.Λ, Λ0)
end

@testset "Strang-split coadjoint_step! with collisions, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    method = CoadjointSplitting()
    τ = T(0.05)

    # γ = 0 at the rank cap: the step is the collisionless step, up to a few ulp.
    coll0 = CoadjointLindbladCollision(basis; γ = zero(T), T_eq = T(1), rmax = 1)
    ws0 = CoadjointCollisionWorkspace(coll0)
    d_a = _pure_state(basis)
    d_b = _pure_state(basis)
    @test coadjoint_step!(d_a, method, coll0, ws0, τ) === d_a
    coadjoint_step!(d_b, method, CoadjointWorkspace(d_b), τ)
    @test isapprox(d_a.U, d_b.U; rtol = 8 * eps(T)) &&
          isapprox(d_a.Λ, d_b.Λ; rtol = 8 * eps(T))

    # With collisions, from rank 1 to the rank cap: positive, unitary, mass-conserving.
    for (rmax, dt) in ((COLL_N, τ), (COLL_N, T(5)), (6, τ))
        coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1), rmax)
        ws = CoadjointCollisionWorkspace(coll)
        d = _pure_state(basis)
        mass0 = coadjoint_invariants(d).mass
        for _ in 1:10
            coadjoint_step!(d, method, coll, ws, dt)
            @test size(d.U) == (COLL_N, rmax)
            @test minimum(d.Λ) >= zero(T)
            @test abs(coadjoint_invariants(d).mass - mass0) < _mass_tol(T)
            @test _unitarity_error(d) < _unitary_tol(T)
        end
        @test _entropy(d.Λ) > zero(T)
    end

    # γ = 0 below the rank cap: d is re-diagonalised to rank rmax by the identity channel, and
    # ρ is that of the collisionless step.
    coll0N = CoadjointLindbladCollision(basis; γ = zero(T), T_eq = T(1))
    d_c = _pure_state(basis)
    d_u = _pure_state(basis)
    coadjoint_step!(d_c, method, coll0N, CoadjointCollisionWorkspace(coll0N), τ)
    coadjoint_step!(d_u, method, CoadjointWorkspace(d_u), τ)
    @test size(d_c.U) == (COLL_N, COLL_N)
    @test opnorm(_rho(d_c) - _rho(d_u)) < _unitary_tol(T)

    # The step is the symmetric composition C(τ/2) ∘ U(τ) ∘ C(τ/2), for both splitting orders.
    coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll)
    for m in (method, CoadjointSplitting(4))
        d_s = _pure_state(basis)
        coadjoint_collision_step!(d_s, coll, T(0.01), ws)
        d_m = CoadjointOrbitDistribution(basis, copy(d_s.U), copy(d_s.Λ))
        coadjoint_step!(d_s, m, coll, ws, τ)
        coadjoint_collision_step!(d_m, coll, τ / 2, ws)
        coadjoint_step!(d_m, m, CoadjointWorkspace(d_m), τ)
        coadjoint_collision_step!(d_m, coll, τ / 2, ws)
        @test isapprox(d_s.U, d_m.U; rtol = 8 * eps(T)) &&
              isapprox(d_s.Λ, d_m.Λ; rtol = 8 * eps(T))
        @test minimum(d_s.Λ) >= zero(T)
    end

    # dt < 0, non-finite and Bool steps throw; τ = 0 returns d unchanged, also below the cap.
    d = _pure_state(basis)
    for bad in (-τ, T(NaN), T(Inf), true)
        @test_throws r"^ArgumentError: coadjoint_step!: the step must be" coadjoint_step!(
            d, method, coll, ws, bad)
    end
    U = d.U
    U0 = copy(U)
    @test coadjoint_step!(d, method, coll, ws, zero(T)) === d
    @test d.U === U && d.U == U0

    # A collisionless substep that overflows its phase restores the state and rethrows.
    coll_slow = CoadjointLindbladCollision(basis; γ = floatmin(T), T_eq = T(1))
    ws_slow = CoadjointCollisionWorkspace(coll_slow)
    d = _pure_state(basis)
    coadjoint_step!(d, method, coll_slow, ws_slow, τ)
    U0 = copy(d.U)
    Λ0 = copy(d.Λ)
    @test_throws r"phase overflowed" coadjoint_step!(d, method, coll_slow, ws_slow,
        floatmax(T) / 4)
    @test d.U == U0 && d.Λ == Λ0
end

@testset "Zero allocation per warm step, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    @test _allocations(collect, basis.x) > 0
    if Base.JLOptions().check_bounds != 1
        # skipped where a run forces --check-bounds=yes
        for rmax in (COLL_N, 5)
            coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1), rmax)
            ws = CoadjointCollisionWorkspace(coll)
            d = _pure_state(basis)
            coadjoint_collision_step!(d, coll, T(0.1), ws)
            @test _allocations(coadjoint_collision_step!, d, coll, T(0.1), ws) == 0
            @test _allocations(
                coadjoint_step!, d, CoadjointSplitting(), coll, ws, T(0.1)) ==
                  0
        end
    end
end
