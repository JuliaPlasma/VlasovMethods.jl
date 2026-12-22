using LinearAlgebra
using Test
using VlasovMethods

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

# The two jump operators of `coll`, dense and in the position representation of the orbitals:
# `down` moves each momentum to the next lower one, and `up` to the next higher one.
function _dense_jumps(coll::CoadjointLindbladCollision{T}) where {T}
    N = length(coll.basis)
    down = zeros(Complex{T}, N, N)
    up = zeros(Complex{T}, N, N)
    for j in 1:N
        down[mod1(j - 1, N), j] = coll.down[j]
        up[mod1(j + 1, N), j] = coll.up[j]
    end
    F = _unitary_dft(T, N)
    return [adjoint(F) * L * F for L in (down, up)]
end

# One collision step on the dense ρ, from the formulas of the channel and with no field of the
# operator: ρ' = K0 ρ K0 + h Σ_m L_m K0 ρ K0 L_mᴴ in the momentum order n = -N/2:N/2-1, then the
# rmax leading eigenpairs, rescaled to the mass of ρ. `swap` exchanges heating and cooling.
function _dense_step(ρ::Matrix{Complex{T}}, basis, h::T, T_eq::T, rmax::Int;
        swap::Bool = false) where {T}
    N = length(basis)
    modes = (-(N ÷ 2)):(N ÷ 2 - 1)
    F = Complex{T}[cispi(-2 * T(mod(n * (j - 1), N)) / N) / sqrt(T(N))
                   for n in modes, j in 1:N]
    E = T[(basis.hbar * (2 * T(π) / basis.L) * n)^2 / 2 for n in modes]
    down = zeros(T, N, N)
    up = zeros(T, N, N)
    for i in 1:(N - 1)
        x = (E[i + 1] - E[i]) / T_eq
        down[i, i + 1] = exp(-max(-x, zero(T)) / 2)
        up[i + 1, i] = exp(-max(x, zero(T)) / 2)
    end
    swap && ((down, up) = (permutedims(up), permutedims(down)))
    K0 = Diagonal([inv(sqrt(1 + h * g)) for g in diag(down' * down + up' * up)])
    R = K0 * (F * ρ * F') * K0
    V = eigen(Hermitian(R + h * (down * R * down' + up * R * up')))
    kept = (N - rmax + 1):N
    λ = max.(V.values[kept], zero(T))
    λ .*= real(tr(ρ)) / sum(λ)
    W = F' * V.vectors[:, kept]
    return W * Diagonal(λ) * W'
end

# The Lindblad dissipator γ Σ_m (L_m ρ L_mᴴ - {L_mᴴ L_m, ρ} / 2) of the jump operators of `coll`.
function _dissipator(coll, ρ)
    D = zero(ρ)
    for L in _dense_jumps(coll)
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

# `step!(d)` throws `pattern`, and `d` keeps its arrays and their values.
function _throws_unchanged(pattern, d, step!)
    U = d.U
    Λ = d.Λ
    U0 = copy(U)
    Λ0 = copy(Λ)
    @test_throws pattern step!(d)
    @test d.U === U && d.Λ === Λ
    @test isequal(d.U, U0) && isequal(d.Λ, Λ0)
end

_mass_tol(::Type{Float64}) = 1e-13
_mass_tol(::Type{Float32}) = 1.0f-5
# The mass error of the long relaxation run accumulates over thousands of steps. Float32: the
# bound is about 840 eps(Float32), and the error reaches 2.2e-5 on an Apple M4 Max.
_long_run_mass_tol(::Type{Float64}) = _mass_tol(Float64)
_long_run_mass_tol(::Type{Float32}) = 1.0f-4
_unitary_tol(::Type{Float64}) = 1e-12
# Float32: the eps multiple that the Float64 bound allows, 4096 eps. LAPACK's ?heevr loses
# orthogonality on the cluster of near-zero eigenvalues of ρ', in single steps of the relaxation
# runs by up to 1717 eps (N = 16, Apple M4 Max).
_unitary_tol(::Type{Float32}) = 4096 * eps(Float32)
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
    @test coll.up isa Vector{T} && coll.down isa Vector{T} && coll.g isa Vector{T}
    @test length(coll.up) == length(coll.down) == length(coll.g) == COLL_N
    @test coll.g == abs2.(coll.up) .+ abs2.(coll.down)

    # γ < 0, T_eq ≤ 0, rmax < 1, an rtol above 1 (1 + 2^-26 rounds to 1 in Float32), non-finite,
    # underflowing and Bool arguments throw, each with the phrase of its own guard.
    tiny = big"1e-400"
    for (kw, phrase) in (
        ((; γ = -T(1), T_eq = T(1)), "γ must be ≥ 0, got -1"),
        ((; γ = T(1), T_eq = zero(T)), "T_eq must be > 0, got 0"),
        ((; γ = T(1), T_eq = -T(1)), "T_eq must be > 0, got -1"),
        ((; γ = T(NaN), T_eq = T(1)), "γ must be finite in $T, got NaN"),
        ((; γ = T(Inf), T_eq = T(1)), "γ must be finite in $T, got Inf"),
        ((; γ = T(1), T_eq = T(Inf)), "T_eq must be finite in $T, got Inf"),
        ((; γ = T(1), T_eq = T(NaN)), "T_eq must be finite in $T, got NaN"),
        ((; γ = true, T_eq = T(1)), "γ must be a real number, not a Bool"),
        ((; γ = T(1), T_eq = true), "T_eq must be a real number, not a Bool"),
        ((; γ = tiny, T_eq = T(1)), "γ = 9\\.9\\d*e-401 underflows to zero in $T\$"),
        ((; γ = -tiny, T_eq = T(1)), "γ = -9\\.9\\d*e-401 underflows to zero in $T\$"),
        ((; γ = T(1), T_eq = tiny), "T_eq = 9\\.9\\d*e-401 underflows to zero in $T\$"),
        ((; γ = T(1), T_eq = T(1), rmax = 0), "rmax = 0 must lie in 1:16"),
        ((; γ = T(1), T_eq = T(1), rmax = -2), "rmax = -2 must lie in 1:16"),
        ((; γ = T(1), T_eq = T(1), rmax = true), "rmax must be an integer, not a Bool"),
        ((; γ = T(1), T_eq = T(1), rmax = COLL_N + 1), "rmax = 17 must lie in 1:16"),
        ((; γ = T(1), T_eq = T(1), rtol = -T(1)), "rtol must lie in \\[0, 1\\], got -1"),
        ((; γ = T(1), T_eq = T(1), rtol = T(NaN)), "rtol must be finite in $T, got NaN"),
        (
        (; γ = T(1), T_eq = T(1), rtol = nextfloat(one(T))), "rtol must lie in \\[0, 1\\]"),
        ((; γ = T(1), T_eq = T(1), rtol = 1 + 2.0^-26), "rtol must lie in \\[0, 1\\]"),
        ((; γ = T(1), T_eq = T(1), rtol = false), "rtol must be a real number, not a Bool"))
        @test_throws Regex("^ArgumentError: CoadjointLindbladCollision: " * phrase) CoadjointLindbladCollision(
            basis; kw...)
    end
    # A γ that underflows only in Float32.
    T == Float32 &&
        @test_throws r"^ArgumentError: CoadjointLindbladCollision: γ = 1.0e-50 underflows to zero in Float32$" CoadjointLindbladCollision(
            basis; γ = 1e-50, T_eq = 1)
    # γ = 0 is a valid, collisionless operator, and rtol = 1 a valid cutoff.
    @test CoadjointLindbladCollision(basis; γ = zero(T), T_eq = T(1)).γ == zero(T)
    @test CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1), rtol = 1).rtol == one(T)

    ws = CoadjointCollisionWorkspace(coll)
    d = _pure_state(basis)
    U0 = copy(d.U)
    Λ0 = copy(d.Λ)
    # dt < 0, also one that rounds to -0.0 in T, non-finite dt and Bool dt throw before any
    # write.
    for dt in (-T(0.1), -tiny, T(NaN), T(Inf), -T(Inf), true, false)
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
    step!(d) = coadjoint_collision_step!(d, coll, T(0.1), ws)
    for bad in (T(NaN), T(Inf))
        d_bad = _pure_state(basis)
        d_bad.U[1, 1] = Complex{T}(bad)
        _throws_unchanged(
            r"^ArgumentError: coadjoint_collision_step!: d.U contains non-finite", d_bad, step!)
    end
    d_neg = CoadjointOrbitDistribution(basis, Matrix{Complex{T}}(I, COLL_N, 2), T[1, 0])
    for bad in (-T(0.1), T(NaN), T(Inf))
        d_neg.Λ[2] = bad
        _throws_unchanged(
            r"^ArgumentError: coadjoint_collision_step!: d.Λ must be", d_neg, step!)
    end
    # Inconsistent shapes of d.U and d.Λ throw.
    d_dim = _pure_state(basis)
    d_dim.Λ = T[1, 0]
    @test_throws r"^DimensionMismatch: coadjoint_collision_step!: d.U is \(16, 1\) and d.Λ has length 2$" coadjoint_collision_step!(
        d_dim, coll, T(0.1), ws)
    # A d.U with more columns than N throws.
    d_wide = _pure_state(basis)
    d_wide.U = Matrix{Complex{T}}(I, COLL_N, COLL_N + 1)
    d_wide.Λ = zeros(T, COLL_N + 1)
    @test_throws r"^DimensionMismatch: coadjoint_collision_step!: d.U is \(16, 17\) and d.Λ has length 17$" coadjoint_collision_step!(
        d_wide, coll, T(0.1), ws)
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
    for L in _dense_jumps(coll)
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

    # A T_eq for which 2 T_eq overflows in T, on a lattice whose energies reach floatmax(T) / 2:
    # the heating amplitudes exp(-(2n + 1) / 192) stay below 1, against a BigFloat reference.
    big_basis = CoadjointFourierBasis((zero(T), T(COLL_L)), COLL_N;
        hbar = sqrt(floatmax(T) / 64))
    T_hot = floatmax(T) * T(0.75)
    @test !isfinite(2 * T_hot)
    coll_hot = CoadjointLindbladCollision(big_basis; γ = T(1), T_eq = T_hot)
    E_big(n) = (big(big_basis.hbar) * n)^2 / 2
    n_up = 0
    for L in _dense_jumps(coll_hot)
        L_hat = F * L * adjoint(F)
        for j in 1:COLL_N, i in 1:COLL_N

            from, to = nmode(j), nmode(i)
            abs(L_hat[i, j]) > T(1e-3) && E_big(to) > E_big(from) || continue
            expected = T(exp(-(E_big(to) - E_big(from)) / (2 * big(T_hot))))
            @test expected < T(0.999)
            @test isapprox(abs(L_hat[i, j]), expected; rtol = 64 * eps(T))
            n_up += 1
        end
    end
    @test n_up == COLL_N - 1
end

@testset "The density is kept up to O(ħ²), $T" for T in (Float64, Float32)
    # A collision changes the velocity and not the position, so the density mode of a perturbed
    # drifting Maxwellian must not decay. The lattice covers |v| ≤ 6 for each N, so ħ ∝ 1/N, and
    # γ ∝ 1/ħ² fixes the relaxation rate of the velocity distribution.
    density_mode(d) = begin
        n = vec(sum(abs2.(d.U) .* d.Λ', dims = 2))
        abs(sum(n[j] * cispi(-T(2) * (j - 1) / length(n)) for j in eachindex(n))) / sum(n)
    end
    L = T(4π)
    f0(x, v) = (1 + cos(x / 2) / 10) * exp(-(v - 1)^2 / 2) / sqrt(2 * T(π))
    loss = map((32, 64)) do N
        basis = CoadjointFourierBasis((zero(T), L), N; hbar = 6 * L / (T(π) * N))
        coll = CoadjointLindbladCollision(basis; γ = T(0.1) / basis.hv^2, T_eq = T(1))
        ws = CoadjointCollisionWorkspace(coll)
        d = CoadjointOrbitDistribution(basis, f0)
        before = coadjoint_invariants(d)
        mode0 = density_mode(d)
        for _ in 1:100
            coadjoint_collision_step!(d, coll, T(0.02), ws)
        end
        after = coadjoint_invariants(d)
        # The collisions act: the mean velocity relaxes towards zero.
        @test after.momentum / after.mass < T(0.9) * before.momentum / before.mass
        1 - density_mode(d) / mode0
    end
    @test eltype(loss) == T
    @test 0 < loss[1] < T(5e-3)
    @test 0 < loss[2] < loss[1] / 3
end

# The initial state of the dense comparison: a drifting Maxwellian with a density perturbation of
# 10 %, of rank r0, on a momentum lattice |v| ≤ 6.
function _drifting_maxwellian(::Type{T}, N::Int, r0::Int) where {T}
    L = T(4π)
    basis = CoadjointFourierBasis((zero(T), L), N; hbar = 6 * L / (T(π) * N))
    f0(x, v) = (1 + cos(x / 2) / 10) * exp(-(v - 1)^2 / 2)
    return CoadjointOrbitDistribution(basis, f0; rmax = r0, rtol = 0)
end

@testset "The step is the dense channel, $T" for T in (Float64, Float32)
    # (N, rank of the state, rmax): full rank, at the cap, below it and above it, the cap 1, the
    # smallest mesh, and 3 rmax just below, equal to and above N.
    shapes = (
        (32, 32, 32), (64, 8, 8), (64, 8, 24), (64, 24, 8), (64, 21, 21), (64, 22, 22),
        (32, 4, 1), (32, 1, 1), (12, 3, 3), (12, 4, 4), (12, 5, 5), (12, 12, 4),
        (4, 1, 1), (4, 2, 2), (4, 1, 4), (4, 4, 2), (4, 4, 4))
    for (N, r0, rmax) in shapes, h in T[1e-3, 0.05, 5], T_eq in T[0.5, 1]
        d = _drifting_maxwellian(T, N, r0)
        @test size(d.U) == (N, r0)
        coll = CoadjointLindbladCollision(d.basis; γ = 1, T_eq, rmax)
        ws = CoadjointCollisionWorkspace(coll)
        for _ in 1:3
            ρ = _rho(d)
            mass = sum(d.Λ)
            ref = _dense_step(ρ, d.basis, h, T_eq, rmax)
            swapped = _dense_step(ρ, d.basis, h, T_eq, rmax; swap = true)
            @test coadjoint_collision_step!(d, coll, h, ws) === d
            @test size(d.U) == (N, rmax) && length(d.Λ) == rmax
            # The dense eigensolver of the reference has an error of the same order, and a cap in a
            # cluster of eigenvalues raises both with the inverse of their gap.
            bound = 2048 * eps(T) * opnorm(ref)
            @test opnorm(_rho(d) - ref) <= bound
            # The control: exchanged heating and cooling amplitudes change ρ' at first order in h,
            # which is outside the bound for the two larger steps.
            @test opnorm(swapped - ref) > T(1e-3) * h * opnorm(ref)
            h > T(1e-3) && @test opnorm(swapped - ref) > bound
            @test issorted(d.Λ; rev = true) && last(d.Λ) >= zero(T)
            @test abs(sum(d.Λ) - mass) <= 64 * eps(T) * mass
            @test _unitarity_error(d) <= 256 * eps(T)
        end
    end
end

@testset "The held bytes grow linearly in N, $T" for T in (Float64, Float32)
    held = map((64, 512)) do N
        basis = CoadjointFourierBasis((zero(T), T(4π)), N; hbar = T(0.375))
        coll = CoadjointLindbladCollision(basis; γ = 1, T_eq = 1, rmax = 4)
        Base.summarysize((coll, CoadjointCollisionWorkspace(coll)))
    end
    # Linear growth gives at most 8, and one N × N array raises the ratio above 8.5.
    @test held[2] / held[1] <= 8.5
end

@testset "Trace-preserving Kraus operators, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    # The columns [K0, K1, K2] of the step on the identity are the Kraus operators in the momentum
    # representation.
    Id = Matrix{Complex{T}}(I, COLL_N, COLL_N)
    for γ in (T(0.25), T(1), T(5))
        coll = CoadjointLindbladCollision(basis; γ = γ, T_eq = T(1))
        # γ * dt from 1e-3 to the stiff 5.0 and beyond.
        for dt in (T(1e-3), T(0.2), T(5) / γ, T(1e3), floatmax(T) / max(γ, one(T)))
            # A large finite step, not the infinite-step limit.
            @test isfinite(dt) && isfinite(γ * dt)
            B = fill(Complex{T}(NaN), COLL_N, 3 * COLL_N)
            @test VlasovMethods._kraus_columns!(B, Id, coll, coll.γ * dt) === B
            K = [B[:, (m * COLL_N + 1):((m + 1) * COLL_N)] for m in 0:2]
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
        @test minimum(eigvals(Hermitian(_rho(d)))) >= -64 * eps(T)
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
        @test size(d0.U) == (COLL_N, rmax) && length(d0.Λ) == rmax
        @test all(iszero, d0.Λ)
        @test _unitarity_error(d0) < _unitary_tol(T)
        # So does a state whose assignable fields hold no orbital.
        d0.U = zeros(Complex{T}, COLL_N, 0)
        d0.Λ = T[]
        coadjoint_collision_step!(d0, coll, T(0.5), ws)
        @test size(d0.U) == (COLL_N, rmax) && d0.Λ == zeros(T, rmax)
        @test _unitarity_error(d0) < _unitary_tol(T)
        # At the rank cap the step writes into the arrays of the state.
        U = d.U
        Λ = d.Λ
        coadjoint_collision_step!(d, coll, T(0.5), ws)
        @test d.U === U && d.Λ === Λ
        # The workspace carries nothing from the step of one state into the step of another.
        d_used = _pure_state(basis)
        d_new = _pure_state(basis)
        coadjoint_collision_step!(d_used, coll, T(0.5), ws)
        coadjoint_collision_step!(d_new, coll, T(0.5), CoadjointCollisionWorkspace(coll))
        @test opnorm(_rho(d_used) - _rho(d_new)) <= 64 * eps(T)
    end
end

@testset "Non-negative weights in round-off on a rank-deficient ρ', $T" for T in (
    Float64, Float32)
    # From a rank-1 state, ρ' has rank at most 3, one per Kraus operator, so most of its N = 16
    # eigenvalues are zero up to round-off of either sign.
    basis = _coll_basis(T)
    coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll)
    for dt in (T(1e-3), T(0.1), T(5))
        d = _pure_state(basis)
        coadjoint_collision_step!(d, coll, dt, ws)
        @test count(iszero, d.Λ) + count(>(zero(T)), d.Λ) == COLL_N
        @test minimum(d.Λ) >= zero(T)
    end
end

# The exact fixed point σ*_h = Fᴴ diag(π*) F of the Kraus map of `coll` with h = γ dt, where
# π*_n ∝ exp(-E_n / T_eq) (1 + h g_n) and g = diag(F Σ_m L_mᴴ L_m Fᴴ), built from the jumps.
function _kraus_fixed_point(coll, basis::CoadjointFourierBasis{T}, h::T) where {T}
    F = _unitary_dft(T, basis.N)
    g = real(diag(F * sum(adjoint(L) * L for L in _dense_jumps(coll)) * adjoint(F)))
    π_n = exp.(-basis.T_kin ./ coll.T_eq) .* (one(T) .+ h .* g)
    π_n ./= sum(π_n)
    return F, π_n
end

# The relative entropy D(ρ‖σ) = Tr ρ log ρ - Tr ρ log σ of the state ρ = d / mass(d) to
# σ = Fᴴ diag(π_n) F.
function _relative_entropy(d, F, π_n::Vector{T}) where {T}
    p = d.Λ ./ sum(d.Λ)
    Uk = F * d.U
    logπ = log.(π_n)
    D = zero(T)
    for a in eachindex(p)
        p[a] > zero(T) || continue
        D += p[a] * log(p[a])
        for n in eachindex(logπ)
            D -= p[a] * abs2(Uk[n, a]) * logπ[n]
        end
    end
    return D
end

# The relative entropy Σ_n p_n log(p_n / π_n) of the momentum distribution p = diag(F ρ Fᴴ) of ρ.
function _momentum_relative_entropy(d, F, π_n::Vector{T}) where {T}
    p = vec(sum(abs2.(F * d.U) .* d.Λ', dims = 2)) ./ sum(d.Λ)
    return sum(p[n] > zero(T) ? p[n] * log(p[n] / π_n[n]) : zero(T) for n in eachindex(p))
end

# The initial states of the relaxation runs: name => (T_eq, orbital), each normalised to mass one.
function _relaxation_states(basis::CoadjointFourierBasis{T}) where {T}
    x = basis.x
    return (
        # The pure filamented fixture.
        pure = (T(1), vec(_pure_state(basis).U)),
        # A sharp packet at x = π, whose momentum spectrum is broad.
        sharp = (T(1), Complex{T}[exp(-T(40) * (xj - T(π))^2) for xj in x]),
        # The highest lattice momentum, k = 7.
        kick7 = (T(1), Complex{T}[cis(T(7) * xj) for xj in x]),
        # An equal superposition of the momenta ±7: S_vN overshoots S_Gibbs and then falls.
        pm7 = (T(1), Complex{T}[cis(T(7) * xj) + cis(-T(7) * xj) for xj in x]),
        # One grid point, flat across all momenta.
        delta = (T(1), Complex{T}[j == 5 ? one(T) : zero(T) for j in eachindex(x)]),
        # The plane wave k = 7 at a low temperature.
        cold7 = (T(0.05), Complex{T}[cis(T(7) * xj) for xj in x]))
end

@testset "Relative entropy to the fixed point decreases towards Gibbs, $T" for T in (
    Float64, Float32)
    basis = _coll_basis(T)
    # Relaxation runs to t = 200 at γ dt = 0.1 and 0.05, and 40 stiff steps at γ dt = 5. At each
    # step D(ρ‖σ*_h) does not increase beyond round-off, the mass and Uᴴ U = I hold, and the
    # weights stay non-negative.
    for (name, (T_eq, ψ)) in pairs(_relaxation_states(basis)),
        (dt, nsteps) in ((T(0.1), 2000), (T(0.05), 4000), (T(5), 40))

        coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq)
        ws = CoadjointCollisionWorkspace(coll)
        F, π_n = _kraus_fixed_point(coll, basis, coll.γ * dt)
        tol_D = 16 * eps(T) * max(one(T), maximum(abs, log.(π_n)))
        d = CoadjointOrbitDistribution(basis, reshape(ψ ./ norm(ψ), :, 1), T[1])
        mass0 = coadjoint_invariants(d).mass
        D0 = _relative_entropy(d, F, π_n)
        D0_mom = _momentum_relative_entropy(d, F, π_n)
        @test D0 isa T && D0_mom isa T
        D = D0
        max_increase = -floatmax(T)
        max_mass_err = zero(T)
        max_unitary_err = zero(T)
        min_Λ = floatmax(T)
        for _ in 1:nsteps
            coadjoint_collision_step!(d, coll, dt, ws)
            D_new = _relative_entropy(d, F, π_n)
            max_increase = max(max_increase, D_new - D)
            D = D_new
            max_mass_err = max(max_mass_err, abs(coadjoint_invariants(d).mass - mass0))
            max_unitary_err = max(max_unitary_err, _unitarity_error(d))
            min_Λ = min(min_Λ, minimum(d.Λ))
        end
        @test max_increase <= tol_D
        @test max_mass_err < _long_run_mass_tol(T)
        @test max_unitary_err < _unitary_tol(T)
        @test min_Λ >= zero(T)
        @test D isa T && max_mass_err isa T && max_unitary_err isa T
        # D(ρ‖σ*_h) is the relative entropy of the momentum distribution plus that of the
        # coherences. The momentum distribution meets the bound from each state. The coherences of
        # pure, sharp and delta hold their density, which decays only through the edge of this
        # narrow lattice (|v| ≤ 1.6) and at O(ħ²), about four times slower than the momentum
        # distribution relaxes, so D is above the bound at t = 200. The plane waves have no
        # coherence, and the edge destroys the one of the superposition of the momenta ±7.
        bound_mom = dt == T(5) ? D0_mom / 10 : sqrt(eps(T))
        bound = dt == T(5) ? D0 / 10 : sqrt(eps(T))
        @test _momentum_relative_entropy(d, F, π_n) <= bound_mom
        name in (:kick7, :pm7, :cold7) && @test D <= bound
    end

    # σ*_h is the fixed point of one Kraus step, for each temperature and step.
    for T_eq in (T(1), T(0.05)), dt in (T(0.1), T(0.05), T(5))

        coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq)
        ws = CoadjointCollisionWorkspace(coll)
        F, π_n = _kraus_fixed_point(coll, basis, coll.γ * dt)
        σ = adjoint(F) * Diagonal(π_n) * F
        d = CoadjointOrbitDistribution(basis, Matrix(adjoint(F)), copy(π_n))
        coadjoint_collision_step!(d, coll, dt, ws)
        @test opnorm(_rho(d) - σ) <= 64 * eps(T)
    end

    # The fixed point is the Gibbs state up to O(γ dt): from the plane wave k = 7 at t = 200 the
    # distance to the Gibbs state halves with dt and is small.
    ρG = _gibbs(basis, T(1))
    T_eq7, ψ7 = _relaxation_states(basis).kick7
    @test T_eq7 == T(1)
    final_err = T[]
    for dt in (T(0.1), T(0.05))
        coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
        ws = CoadjointCollisionWorkspace(coll)
        d = CoadjointOrbitDistribution(basis, reshape(ψ7 ./ norm(ψ7), :, 1), T[1])
        for _ in 1:round(Int, T(200) / dt)
            coadjoint_collision_step!(d, coll, dt, ws)
        end
        push!(final_err, opnorm(_rho(d) - ρG))
    end
    @test eltype(final_err) == T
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
        @test T(3.2) < Δ[1] / Δ[2] < T(4.8)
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
        # The dissipator is trace-free, so explicit Euler keeps the mass and loses positivity.
        @test abs(real(tr(ρ_euler)) - real(tr(ρ))) < _mass_tol(T)
        # The Kraus step on the same fixture and dt stays positive.
        coadjoint_collision_step!(d, coll, dt, ws)
        @test minimum(d.Λ) >= zero(T)
    end
end

@testset "Weights at the ends of the range, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    overflow = r"^coadjoint_collision_step!: a new weight exceeds floatmax\("
    outside = r"^coadjoint_collision_step!: the mixed density matrix of a positive mass is outside"
    # Four weights floatmax(T) / 2 on one and the same orbital e_1, a mass of 2 floatmax(T): the
    # leading new weight exceeds floatmax(T).
    coll = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll)
    U1 = zeros(Complex{T}, COLL_N, 4)
    U1[1, :] .= one(T)
    _throws_unchanged(
        overflow, CoadjointOrbitDistribution(basis, U1, fill(floatmax(T) / 2, 4)),
        d -> coadjoint_collision_step!(d, coll, T(1), ws))

    # Two weights floatmax(T): the rank cap rescales a new weight above floatmax(T).
    coll4 = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1), rmax = 4)
    ws4 = CoadjointCollisionWorkspace(coll4)
    U = zeros(Complex{T}, COLL_N, 2)
    U[1, 1] = U[2, 1] = U[1, 2] = inv(sqrt(T(2)))
    U[2, 2] = -inv(sqrt(T(2)))
    _throws_unchanged(
        overflow, CoadjointOrbitDistribution(basis, U, T[floatmax(T), floatmax(T)]),
        d -> coadjoint_collision_step!(d, coll4, T(1), ws4))

    # Two weights 0.75 floatmax(T) on the plane waves 3 and -5: their sum overflows and no new
    # weight does, so the step is that of the weights 0.75, times floatmax(T).
    waves = _unitary_dft(T, COLL_N)[:, [4, 12]]
    d_big = CoadjointOrbitDistribution(basis, waves, fill(T(0.75) * floatmax(T), 2))
    d_one = CoadjointOrbitDistribution(basis, waves, fill(T(0.75), 2))
    @test !isfinite(sum(d_big.Λ))
    coadjoint_collision_step!(d_big, coll, T(1), ws)
    coadjoint_collision_step!(d_one, coll, T(1), ws)
    @test all(isfinite, d_big.Λ)
    @test d_one.Λ[1] < T(0.75)
    @test isapprox(d_big.Λ ./ floatmax(T), d_one.Λ; rtol = 64 * eps(T))
    d_big.Λ ./= floatmax(T)
    @test opnorm(_rho(d_big) - _rho(d_one)) <= 64 * eps(T) * opnorm(_rho(d_one))

    # The step is linear in the weights.
    for s in (T(1e8), T(1e-8)), (c, w) in ((coll, ws), (coll4, ws4))

        d_1 = _pure_state(basis)
        coadjoint_collision_step!(d_1, c, T(0.1), w)
        d_s = CoadjointOrbitDistribution(basis, d_1.U, s .* d_1.Λ)
        coadjoint_collision_step!(d_1, c, T(0.5), w)
        coadjoint_collision_step!(d_s, c, T(0.5), w)
        @test isapprox(d_s.Λ, s .* d_1.Λ; rtol = 64 * eps(T))
        @test opnorm(_rho(d_s) - s .* _rho(d_1)) <= 64 * eps(T) * s * opnorm(_rho(d_1))
    end

    # Orbitals whose entries are finite and far from norm one: the squares in ρ' overflow or
    # underflow.
    for u in (floatmax(T) / 2, sqrt(floatmax(T)), floatmin(T))
        _throws_unchanged(
            outside, CoadjointOrbitDistribution(basis, fill(Complex{T}(u), COLL_N, 1), T[1]),
            d -> coadjoint_collision_step!(d, coll, T(1), ws))
    end

    # A largest weight just below floatmin(T) throws, although the mass of the two weights is above
    # it, and floatmin(T) itself does not.
    d_min = CoadjointOrbitDistribution(basis, waves, fill(prevfloat(floatmin(T)), 2))
    _throws_unchanged(outside, d_min, d -> coadjoint_collision_step!(d, coll, T(1), ws))
    d_min.Λ .= floatmin(T)
    coadjoint_collision_step!(d_min, coll, T(1), ws)
    @test isapprox(sum(d_min.Λ), 2 * floatmin(T); rtol = 64 * eps(T))

    # A positive subnormal mass on a flat orbital: the weights of ρ' round to zero. The step throws
    # rather than commit a zero spectrum, at the rank cap (rmax = 1) and below it, alone and in the
    # Strang split, whose re-diagonalisation below the cap throws before any write.
    coll1 = CoadjointLindbladCollision(basis; γ = T(1), T_eq = T(1), rmax = 1)
    for (c, w) in ((coll1, CoadjointCollisionWorkspace(coll1)), (coll, ws), (coll4, ws4))
        d_tiny = CoadjointOrbitDistribution(basis, fill(Complex{T}(1 / 4), COLL_N, 1),
            T[nextfloat(zero(T))])
        U = d_tiny.U
        Λ = d_tiny.Λ
        @test_throws outside coadjoint_collision_step!(d_tiny, c, T(0.1), w)
        @test d_tiny.U === U && d_tiny.Λ === Λ
        @test_throws outside coadjoint_step!(d_tiny, CoadjointSplitting(), c, w, T(0.1))
        @test d_tiny.U === U && d_tiny.Λ === Λ
        @test isequal(Λ, T[nextfloat(zero(T))])
    end

    # On N = 4 modes, a subnormal step keeps a diagonal ρ up to round-off.
    basis4 = CoadjointFourierBasis((zero(T), T(COLL_L)), 4; hbar = T(0.2))
    E4 = Matrix{Complex{T}}(I, 4, 4)
    # Finite weights of mass floatmax(T), on three position unit vectors: the step keeps them.
    a = floatmax(T) / 32
    w_big = T[a, a, floatmax(T) - (a + a)]
    c4 = CoadjointLindbladCollision(basis4; γ = T(1), T_eq = T(1), rmax = 4)
    d4 = CoadjointOrbitDistribution(basis4, E4[:, 1:3], w_big)
    coadjoint_collision_step!(d4, c4, nextfloat(zero(T)), CoadjointCollisionWorkspace(c4))
    @test isapprox(d4.Λ ./ floatmax(T), T[15 / 16, 1 / 32, 1 / 32, 0]; atol = 64 * eps(T))
    # Four subnormal weights nextfloat(0) at rank cap 3: the rescaled weights 4/3 nextfloat(0)
    # would round back to nextfloat(0) and lose a quarter of the mass. The step throws, and so does
    # the re-diagonalisation above the rank cap by the identity channel (γ = 0) in the split.
    c = CoadjointLindbladCollision(basis4; γ = T(1), T_eq = T(1), rmax = 3)
    c0 = CoadjointLindbladCollision(basis4; γ = zero(T), T_eq = T(1), rmax = 3)
    ws_c = CoadjointCollisionWorkspace(c)
    ws_c0 = CoadjointCollisionWorkspace(c0)
    for step! in (d -> coadjoint_collision_step!(d, c, nextfloat(zero(T)), ws_c),
        d -> coadjoint_step!(d, CoadjointSplitting(), c0, ws_c0, T(1e-3)))
        _throws_unchanged(outside,
            CoadjointOrbitDistribution(basis4, E4, fill(nextfloat(zero(T)), 4)), step!)
    end

    # A subnormal weight whose ratio λ / N underflows to zero while √λ / √N is normal: paired
    # with a compensating finite orbital of norm 1 / √λ, the orbital contributes unit weight and
    # must survive the FFT normalisation.
    λ_tiny = T(4) * nextfloat(zero(T))
    @test iszero(λ_tiny / T(COLL_N)) && sqrt(λ_tiny) >= floatmin(T)
    U_sub = zeros(Complex{T}, COLL_N, 2)
    U_sub[1, 1] = one(T)
    U_sub[2, 2] = one(T) / sqrt(λ_tiny)
    d_sub = CoadjointOrbitDistribution(basis, U_sub, T[one(T), λ_tiny])
    coadjoint_collision_step!(d_sub, coll, nextfloat(zero(T)), ws)
    @test isapprox(d_sub.Λ[1:2], T[0.5, 0.5]; rtol = 64 * eps(T))
    @test maximum(d_sub.Λ[3:end]) <= 64 * eps(T)
    ρ_expected = zeros(Complex{T}, COLL_N, COLL_N)
    ρ_expected[1, 1] = ρ_expected[2, 2] = T(0.5)
    @test opnorm(_rho(d_sub) - ρ_expected) <= 64 * eps(T)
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
    @test opnorm(_rho(d_c) - _rho(d_u)) < 64 * eps(T)

    # The re-diagonalisation applies no rtol cutoff: with rtol = 1 a rank-2 state keeps both
    # weights, and the step is still the collisionless step.
    coll0r = CoadjointLindbladCollision(basis; γ = zero(T), T_eq = T(1), rmax = 4, rtol = 1)
    U2 = _unitary_dft(T, COLL_N)[:, [2, 5]]
    d_c = CoadjointOrbitDistribution(basis, copy(U2), T[0.75, 0.25])
    d_u = CoadjointOrbitDistribution(basis, copy(U2), T[0.75, 0.25])
    coadjoint_step!(d_c, method, coll0r, CoadjointCollisionWorkspace(coll0r), τ)
    coadjoint_step!(d_u, method, CoadjointWorkspace(d_u), τ)
    @test size(d_c.U) == (COLL_N, 4)
    @test isapprox(d_c.Λ[1:2], T[0.75, 0.25]; rtol = 8 * eps(T))
    @test opnorm(_rho(d_c) - _rho(d_u)) < 64 * eps(T)

    # Above the rank cap: the step truncates a rank-3 state to rank rmax and keeps the mass,
    # with and without collisions. The distinct weights make each cap drop a distinct share.
    for (rmax, γ) in Iterators.product((1, 2), (0, 1))
        d = CoadjointOrbitDistribution(
            basis, _unitary_dft(T, COLL_N)[:, [2, 5, 9]], T[0.5, 0.3, 0.2])
        coll_t = CoadjointLindbladCollision(basis; γ = T(γ), T_eq = T(1), rmax)
        mass0 = sum(d.Λ)
        coadjoint_step!(d, method, coll_t, CoadjointCollisionWorkspace(coll_t), τ)
        @test size(d.U) == (COLL_N, rmax)
        @test eltype(d.Λ) === T
        @test abs(coadjoint_invariants(d).mass - mass0) < _mass_tol(T)
        @test abs(sum(d.Λ) - mass0) < _mass_tol(T)
    end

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
    for bad in (-τ, -big"1e-400", T(NaN), T(Inf), true)
        @test_throws r"^ArgumentError: coadjoint_step!: the step must be" coadjoint_step!(
            d, method, coll, ws, bad)
    end
    U = d.U
    U0 = copy(U)
    @test coadjoint_step!(d, method, coll, ws, zero(T)) === d
    @test d.U === U && d.U == U0

    # τ = nextfloat(0) at the rank cap, where τ / 2 rounds to zero: like the standalone collision
    # steps of length τ / 2, the split applies no collision half. Here a collision half would
    # throw, because the only weight of the state is subnormal. With γ = 4,
    # γ τ / 2 is nonzero and γ (τ / 2) is zero.
    for γ in (1, 4)
        coll_1 = CoadjointLindbladCollision(basis; γ = T(γ), T_eq = T(1), rmax = 1)
        τ_min = nextfloat(zero(T))
        d_s = CoadjointOrbitDistribution(basis, fill(Complex{T}(1 / 4), COLL_N, 1),
            T[nextfloat(zero(T))])
        d_m = CoadjointOrbitDistribution(basis, copy(d_s.U), copy(d_s.Λ))
        @test coadjoint_step!(d_s, method, coll_1, CoadjointCollisionWorkspace(coll_1),
            τ_min) === d_s
        coadjoint_step!(d_m, method, CoadjointWorkspace(d_m), τ_min)
        @test isequal(d_s.Λ, T[nextfloat(zero(T))])
        @test isapprox(d_s.U, d_m.U; rtol = 8 * eps(T))
    end

    # A collisionless substep that overflows its phase restores the state and rethrows.
    coll_slow = CoadjointLindbladCollision(basis; γ = floatmin(T), T_eq = T(1))
    ws_slow = CoadjointCollisionWorkspace(coll_slow)
    d = _pure_state(basis)
    coadjoint_step!(d, method, coll_slow, ws_slow, τ)
    U0 = copy(d.U)
    Λ0 = copy(d.Λ)
    @test_throws r"^coadjoint_step!: Fourier kinetic phase overflowed in" coadjoint_step!(
        d, method, coll_slow, ws_slow, floatmax(T) / 4)
    @test d.U == U0 && d.Λ == Λ0

    # Below the rank cap, the failed step leaves the caller's arrays in d, with their values.
    for rmax in (COLL_N, 4)
        coll_r = CoadjointLindbladCollision(basis; γ = floatmin(T), T_eq = T(1), rmax)
        ws_r = CoadjointCollisionWorkspace(coll_r)
        d = _pure_state(basis)
        U = d.U
        Λ = d.Λ
        U0 = copy(U)
        Λ0 = copy(Λ)
        @test_throws r"^coadjoint_step!: Fourier kinetic phase overflowed in" coadjoint_step!(
            d, method, coll_r, ws_r, floatmax(T) / 4)
        @test d.U === U && d.Λ === Λ
        @test d.U == U0 && d.Λ == Λ0
    end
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
