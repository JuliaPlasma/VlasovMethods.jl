using LinearAlgebra
using Test
using VlasovMethods

include("../helpers/allocations.jl")

const COADJOINT_COLLISION_EXPORTS = (
    :CoadjointLindbladCollision,
    :CoadjointCollisionWorkspace,
    :coadjoint_collision_step!
)

# The fixture: N = 16 Fourier modes on (0, 2π) with hbar = 1/5, so that the momentum lattice
# v = n / 5, n = -8:7, has kinetic energies v^2 / 2 from 0 to 1.28, of the order of T_eq = 1.
const COLL_N = 16
const COLL_L = 2π

function _coll_basis(::Type{T}) where {T}
    CoadjointFourierBasis((zero(T), T(COLL_L)), COLL_N;
        hbar = T(0.2))
end

# The operator whose jumps have the rate `rate` for ΔE = 0, ν = rate hv² / T_eq, so that a step dt
# covers h = rate dt. On the fixture with T_eq = 1, a unit rate is ν = 0.04.
function _jump_coll(basis::CoadjointFourierBasis{T}; rate, T_eq, kw...) where {T}
    return CoadjointLindbladCollision(
        basis; ν = T(rate) * basis.hv^2 / T(T_eq), T_eq, kw...)
end

# The rate x / (eˣ - 1) of a jump that raises the energy by x T_eq, in units of the rate for x = 0.
_jump_rate(x) = iszero(x) ? one(x) : x / expm1(x)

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
# operator: in the momentum order n = -N/2:N/2-1, m = ⌈2 h max g⌉ times the substep
# ρ' = K0 ρ K0 + h/m Σ_j L_j ρ L_jᴴ with K0 = (1 - h/m g)^(1/2) and the cut to the rmax leading
# eigenpairs, then the rescaling to the mass of ρ. `swap` exchanges heating and cooling.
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
        down[i, i + 1] = sqrt(_jump_rate(-x))
        up[i + 1, i] = sqrt(_jump_rate(x))
    end
    swap && ((down, up) = (permutedims(up), permutedims(down)))
    g = diag(down' * down + up' * up)
    m = max(1, ceil(Int, 2 * h * maximum(g)))
    K0 = Diagonal(sqrt.(1 .- h / m .* g))
    R = F * ρ * F'
    for _ in 1:m
        V = eigen(Hermitian(K0 * R * K0 + h / m * (down * R * down' + up * R * up')))
        W = V.vectors[:, (N - rmax + 1):N]
        R = W * Diagonal(max.(V.values[(N - rmax + 1):N], zero(T))) * W'
    end
    return F' * R * F .* (real(tr(ρ)) / real(tr(R)))
end

# The Lindblad dissipator ν T_eq / hv² Σ_m (L_m ρ L_mᴴ - {L_mᴴ L_m, ρ} / 2) of `coll`.
function _dissipator(coll, ρ)
    D = zero(ρ)
    for L in _dense_jumps(coll)
        LhL = adjoint(L) * L
        D .+= L * ρ * adjoint(L) .- (LhL * ρ .+ ρ * LhL) ./ 2
    end
    return (coll.ν * coll.T_eq / coll.basis.hv^2) .* D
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
# bound is about 840 eps(Float32), and the error reaches 2.8e-5 on an Apple M4 Max for starts
# perturbed by eps.
_long_run_mass_tol(::Type{Float64}) = _mass_tol(Float64)
_long_run_mass_tol(::Type{Float32}) = 1.0f-4
# The orthogonality error of the orbitals reaches 29 eps in both precisions, for starts perturbed by
# eps, in the relaxation runs with their thousands of steps (N = 16, Apple M4 Max).
_unitary_tol(::Type{T}) where {T} = 256 * eps(T)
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
    # Integers convert to the element type of the basis.
    coll = CoadjointLindbladCollision(basis; ν = 1, T_eq = 1)
    @test coll isa CoadjointLindbladCollision{T}
    @test coll.ν isa T && coll.ν == T(1)
    @test coll.T_eq isa T && coll.T_eq == T(1)
    @test coll.rmax == COLL_N
    @test coll.up isa Vector{T} && coll.down isa Vector{T} && coll.g isa Vector{T}
    @test length(coll.up) == length(coll.down) == length(coll.g) == COLL_N
    @test coll.g == abs2.(coll.up) .+ abs2.(coll.down)

    # ν < 0, T_eq ≤ 0, rmax < 1, an rtol above 1 (1 + 2^-26 rounds to 1 in Float32), non-finite,
    # underflowing and Bool arguments, and a T_eq so small that the rate ΔE / T_eq of a cooling jump
    # overflows, throw, each with the phrase of its own guard.
    tiny = big"1e-400"
    for (kw, phrase) in (
        ((; ν = -T(1), T_eq = T(1)), "ν must be ≥ 0, got -1"),
        ((; ν = T(1), T_eq = zero(T)), "T_eq must be > 0, got 0"),
        ((; ν = T(1), T_eq = -T(1)), "T_eq must be > 0, got -1"),
        ((; ν = T(NaN), T_eq = T(1)), "ν must be finite in $T, got NaN"),
        ((; ν = T(Inf), T_eq = T(1)), "ν must be finite in $T, got Inf"),
        ((; ν = T(1), T_eq = T(Inf)), "T_eq must be finite in $T, got Inf"),
        ((; ν = T(1), T_eq = T(NaN)), "T_eq must be finite in $T, got NaN"),
        ((; ν = true, T_eq = T(1)), "ν must be a real number, not a Bool"),
        ((; ν = T(1), T_eq = true), "T_eq must be a real number, not a Bool"),
        ((; ν = tiny, T_eq = T(1)), "ν = 9\\.9\\d*e-401 underflows to zero in $T\$"),
        ((; ν = -tiny, T_eq = T(1)), "ν = -9\\.9\\d*e-401 underflows to zero in $T\$"),
        ((; ν = T(1), T_eq = tiny), "T_eq = 9\\.9\\d*e-401 underflows to zero in $T\$"),
        ((; ν = T(1), T_eq = floatmin(T) / 64),
        "T_eq = .* gives a jump rate that overflows in $T\$"),
        ((; ν = T(1), T_eq = T(1), rmax = 0), "rmax = 0 must lie in 1:16"),
        ((; ν = T(1), T_eq = T(1), rmax = -2), "rmax = -2 must lie in 1:16"),
        ((; ν = T(1), T_eq = T(1), rmax = true), "rmax must be an integer, not a Bool"),
        ((; ν = T(1), T_eq = T(1), rmax = COLL_N + 1), "rmax = 17 must lie in 1:16"),
        ((; ν = T(1), T_eq = T(1), rtol = -T(1)), "rtol must lie in \\[0, 1\\], got -1"),
        ((; ν = T(1), T_eq = T(1), rtol = T(NaN)), "rtol must be finite in $T, got NaN"),
        (
        (; ν = T(1), T_eq = T(1), rtol = nextfloat(one(T))), "rtol must lie in \\[0, 1\\]"),
        ((; ν = T(1), T_eq = T(1), rtol = 1 + 2.0^-26), "rtol must lie in \\[0, 1\\]"),
        ((; ν = T(1), T_eq = T(1), rtol = false), "rtol must be a real number, not a Bool"))
        @test_throws Regex("^ArgumentError: CoadjointLindbladCollision: " * phrase) CoadjointLindbladCollision(
            basis; kw...)
    end
    # A ν that underflows only in Float32.
    T == Float32 &&
        @test_throws r"^ArgumentError: CoadjointLindbladCollision: ν = 1.0e-50 underflows to zero in Float32$" CoadjointLindbladCollision(
            basis; ν = 1e-50, T_eq = 1)
    # ν is required, and there is no keyword γ.
    @test_throws UndefKeywordError(:ν) CoadjointLindbladCollision(basis; T_eq = 1)
    @test_throws UndefKeywordError(:ν) CoadjointLindbladCollision(basis; γ = 1, T_eq = 1)
    @test_throws r"^MethodError: .*got unsupported keyword argument \"γ\""s CoadjointLindbladCollision(
        basis; ν = 1, γ = 1, T_eq = 1)
    # ν = 0 is a valid, collisionless operator, and rtol = 1 a valid cutoff.
    @test CoadjointLindbladCollision(basis; ν = zero(T), T_eq = T(1)).ν == zero(T)
    @test _jump_coll(basis; rate = T(1), T_eq = T(1), rtol = 1).rtol == one(T)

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
    # ν * dt that overflows in T throws.
    coll_big = CoadjointLindbladCollision(basis; ν = floatmax(T) / 2, T_eq = T(1))
    _throws_unchanged(
        r"^ArgumentError: coadjoint_collision_step!: ν \* dt = .* overflows in",
        d, d -> coadjoint_collision_step!(d, coll_big, T(4), ws))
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
    _throws_unchanged(
        r"^DimensionMismatch: coadjoint_collision_step!: d.U is \(16, 1\) and d.Λ has length 2$",
        d_dim, step!)
    # A d.U with more columns than N throws.
    d_wide = _pure_state(basis)
    d_wide.U = Matrix{Complex{T}}(I, COLL_N, COLL_N + 1)
    d_wide.Λ = zeros(T, COLL_N + 1)
    _throws_unchanged(
        r"^DimensionMismatch: coadjoint_collision_step!: d.U is \(16, 17\) and d.Λ has length 17$",
        d_wide, step!)
    # A workspace of another rank cap throws.
    ws4 = CoadjointCollisionWorkspace(_jump_coll(
        basis; rate = T(1), T_eq = T(1),
        rmax = 4))
    @test_throws r"^ArgumentError: coadjoint_collision_step!: workspace rank cap" coadjoint_collision_step!(
        d, coll, T(0.1), ws4)
    # A distribution on another grid, or a workspace of another grid, throws.
    other = CoadjointFourierBasis((zero(T), T(COLL_L)), COLL_N; hbar = T(0.3))
    _throws_unchanged(
        r"^ArgumentError: coadjoint_collision_step!: the collision operator basis",
        _pure_state(other), step!)
    ws_other = CoadjointCollisionWorkspace(_jump_coll(other; rate = T(1),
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
    coll = _jump_coll(basis; rate = T(1), T_eq)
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
        expected = sqrt(_jump_rate((E(to) - E(from)) / T_eq))
        @test isapprox(amp, expected; rtol = 64 * eps(T))
    end
    # A jump across an energy step far above T_eq: the cooling rate is ΔE / T_eq, and the heating
    # rate is zero, not NaN, where exp(ΔE / T_eq) overflows.
    cold = CoadjointLindbladCollision(basis; ν = T(1), T_eq = T(1e-6))
    @test isapprox(cold.down[2], sqrt(E(1) / T(1e-6)); rtol = 64 * eps(T))
    @test iszero(cold.up[1])

    # A T_eq for which 2 T_eq overflows in T, on a lattice whose energies reach floatmax(T) / 2:
    # the heating amplitudes, sqrt(x / (eˣ - 1)) with x = (2n + 1) / 96, stay below 1, against a
    # BigFloat reference.
    big_basis = CoadjointFourierBasis((zero(T), T(COLL_L)), COLL_N;
        hbar = sqrt(floatmax(T) / 64))
    T_hot = floatmax(T) * T(0.75)
    @test !isfinite(2 * T_hot)
    coll_hot = _jump_coll(big_basis; rate = T(1), T_eq = T_hot)
    E_big(n) = (big(big_basis.hbar) * n)^2 / 2
    n_up = 0
    for L in _dense_jumps(coll_hot)
        L_hat = F * L * adjoint(F)
        for j in 1:COLL_N, i in 1:COLL_N

            from, to = nmode(j), nmode(i)
            abs(L_hat[i, j]) > T(1e-3) && E_big(to) > E_big(from) || continue
            expected = T(sqrt(_jump_rate((E_big(to) - E_big(from)) / big(T_hot))))
            @test expected < T(0.999)
            @test isapprox(abs(L_hat[i, j]), expected; rtol = 64 * eps(T))
            n_up += 1
        end
    end
    @test n_up == COLL_N - 1
end

# The amplitude of the first density mode of `d`, relative to its mean density.
function _density_mode(d::CoadjointOrbitDistribution{T}) where {T}
    n = vec(sum(abs2.(d.U) .* d.Λ', dims = 2))
    return abs(sum(n[j] * cispi(-T(2) * (j - 1) / length(n)) for j in eachindex(n))) /
           sum(n)
end

# Collision steps of length `dt` up to t = 0.2 / ν, from a Maxwellian of temperature T_eq with the
# drift 1 and a density mode of 10 %, on L = 4π and a lattice |v| ≤ 6, so that ħ = 24 / N and
# hv = ħ / 2. Returns the relaxation rate of the momentum in units of ν, that of the kinetic energy
# above equilibrium in units of 2ν, the relative loss of the density mode, and the relative change
# of the mass.
function _relaxation(::Type{T}, N::Int, ν, T_eq, dt; rmax = N) where {T}
    L = T(4π)
    basis = CoadjointFourierBasis((zero(T), L), N; hbar = 6 * L / (T(π) * N))
    coll = CoadjointLindbladCollision(basis; ν, T_eq, rmax)
    ws = CoadjointCollisionWorkspace(coll)
    f0(x, v) = (1 + cos(x / 2) / 10) * exp(-(v - 1)^2 / (2 * T(T_eq)))
    d = CoadjointOrbitDistribution(basis, f0; rmax)
    p = exp.(-basis.T_kin ./ T(T_eq))
    thermal = sum(p .* basis.T_kin) / sum(p)
    excess(i) = i.energy_kinetic / i.mass - thermal
    before = coadjoint_invariants(d)
    mode = _density_mode(d)
    for _ in 1:round(Int, 0.2 / ν / dt)
        coadjoint_collision_step!(d, coll, dt, ws)
    end
    after = coadjoint_invariants(d)
    return (;
        momentum = -log(after.momentum / after.mass / (before.momentum / before.mass)) /
                   T(0.2),
        energy = -log(excess(after) / excess(before)) / T(0.4),
        loss = 1 - _density_mode(d) / mode, mass = after.mass / before.mass - 1)
end

@testset "The momentum relaxes at ν and the energy at 2ν for every ħ, $T" for T in (
    Float64, Float32)
    # The momentum rate has the relative errors -hv² / (6 T_eq) in ħ and ν dt / 2m in time, and the
    # energy rate -hv² / (4 T_eq) and ν dt / m. The runs with T_eq = 1 take ħ = 0.75 and 0.375, the
    # one with T_eq = 1/2 takes ħ = 0.375 and 0.25.
    for (ν, T_eq, dt, Ns) in ((0.1, 1, 0.05, (32, 64)), (1, 1, 0.05, (32, 64)),
        (0.1, 0.5, 0.05, (64, 96)))
        coarse, fine = map(N -> _relaxation(T, N, ν, T_eq, dt), Ns)
        @test coarse.momentum isa T && coarse.energy isa T && coarse.loss isa T
        for (r, N) in zip((coarse, fine), Ns)
            hv = T(12) / N
            bound = hv^2 / (4 * T(T_eq)) + T(0.005)
            @test abs(r.momentum - 1) <= bound
            @test abs(r.energy - 1) <= bound + T(0.01)
        end
        @test abs(fine.momentum - 1) <= T(0.02) && abs(fine.energy - 1) <= T(0.03)
        # Two values of ħ with one ν agree to 5 %.
        @test abs(fine.momentum / coarse.momentum - 1) <= T(0.05)
        @test abs(fine.energy / coarse.energy - 1) <= T(0.05)
        @test abs(fine.momentum - 1) < abs(coarse.momentum - 1)
        # A collision changes the velocity and not the position: the density mode k = 1/2 decays
        # at the rate ν ħ² k² / (16 T_eq) only, which falls by 4 when ħ halves.
        for (r, N) in zip((coarse, fine), Ns)
            @test isapprox(r.loss, T(0.2) * (T(24) / N)^2 / (64 * T(T_eq)); rtol = T(0.15))
        end
        T_eq == 1 && @test 0 < fine.loss < coarse.loss / 3
    end
end

@testset "A rank cap must hold the Maxwellian, $T" for T in (Float64, Float32)
    # ħ = 0.375 and T_eq = 1 on 64 modes. The cap 40 holds the state. The cap 16 truncates it in
    # each step, which is the control: only the mass, to which the step rescales, holds.
    full, low = map(rmax -> _relaxation(T, 64, 0.1, 1, 0.05; rmax), (40, 16))
    @test abs(full.momentum - 1) <= T(0.02) && abs(full.loss) <= T(1e-3)
    @test abs(low.momentum - 1) > T(0.2) && abs(low.loss) > T(0.05)
    @test abs(full.mass) <= _mass_tol(T) && abs(low.mass) <= _mass_tol(T)
end

@testset "The error in time of the collision step and the Strang split, $T" for T in (
    Float64, Float32)
    # The state at t = 1 after n steps on 32 modes with ħ = 0.75, in the precision S.
    function at_one(::Type{S}, ν, n, split) where {S}
        basis = CoadjointFourierBasis((zero(S), S(4π)), 32; hbar = 0.75)
        coll = CoadjointLindbladCollision(basis; ν, T_eq = 1)
        ws = CoadjointCollisionWorkspace(coll)
        d = CoadjointOrbitDistribution(
            basis, (x, v) -> (1 + cos(x / 2) / 10) * exp(-(v - 1)^2 / 2) / sqrt(2π))
        for _ in 1:n
            split ? coadjoint_step!(d, CoadjointSplitting(), coll, ws, 1 / n) :
            coadjoint_collision_step!(d, coll, 1 / n, ws)
        end
        return _rho(d)
    end
    # The reference takes 1024 steps in Float64, whose round-off is below each error here.
    for split in (false, true)
        ref = at_one(Float64, 0.1, 1024, split)
        states = [at_one(T, 0.1, n, split) for n in (8, 16, 32)]
        err = [opnorm(ρ - ref) / opnorm(ref) for ρ in states]
        if T == Float64
            # Both have order one.
            @test all(q -> 0.85 <= q <= 1.35, log2.(err[1:2] ./ err[2:3]))
        else
            # The round-off reaches about 135 eps for starts perturbed by eps, a fifth of the error
            # of 32 split steps, 645 eps, so the order is measured in Float64 only. Each state is
            # that of Float64 after the same number of steps, to the smallest power of two above
            # four times the round-off.
            for (ρ, n) in zip(states, (8, 16, 32))
                @test opnorm(ρ - at_one(Float64, 0.1, n, split)) <=
                      1024 * eps(T) * opnorm(ref)
            end
        end
        @test err[1] <= 1e-3
        # At ν = 1 the substeps bound the error in time.
        ref = at_one(Float64, 1, 1024, split)
        @test opnorm(at_one(T, 1, 8, split) - ref) <= 5e-3 * opnorm(ref)
    end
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
    # The two smaller steps take one substep on the lattices of 32 and 64 modes, and the largest one
    # several. Below the full rank it is shorter: a cut in each of 20 substeps amplifies a
    # perturbation of 4 eps of ρ to more than 1e5 eps, in the reference as in the step.
    for (N, r0, rmax) in shapes, h in T[1e-3, 0.05, rmax == N ? 5 : 0.5], T_eq in T[0.5, 1]
        d = _drifting_maxwellian(T, N, r0)
        @test size(d.U) == (N, r0)
        coll = _jump_coll(d.basis; rate = 1, T_eq, rmax)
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
            # The control: exchanged heating and cooling rates change ρ' at first order in h, which
            # is outside the bound for the two larger steps.
            @test opnorm(swapped - ref) > T(1e-3) * h * opnorm(ref)
            h > T(1e-3) && @test opnorm(swapped - ref) > bound
            @test issorted(d.Λ; rev = true) && last(d.Λ) >= zero(T)
            @test abs(sum(d.Λ) - mass) <= 64 * eps(T) * mass
            @test _unitarity_error(d) <= 256 * eps(T)
        end
    end
end

@testset "A lattice spacing whose square underflows, $T" for (T, hv, T_eq) in (
    (Float64, 1e-170, 1e-300), (Float32, 1e-25, 1e-30))
    # Every energy step is zero in T, so every jump has the unit rate, and h = ν dt T_eq / hv² is
    # finite although hv² is zero.
    basis = CoadjointFourierBasis((zero(T), T(COLL_L)), COLL_N; hbar = hv)
    @test iszero(basis.hv^2) && all(iszero, basis.T_kin)
    coll = CoadjointLindbladCollision(basis; ν = 1, T_eq)
    @test extrema(coll.g) == (1, 2)
    d = _pure_state(basis)
    ref = _dense_step(_rho(d), basis, T(0.4), T(T_eq), COLL_N)
    coadjoint_collision_step!(d, coll, 0.4 * hv * (hv / T_eq), CoadjointCollisionWorkspace(coll))
    @test opnorm(_rho(d) - ref) <= 256 * eps(T) * opnorm(ref)
end

@testset "The held bytes grow linearly in N, $T" for T in (Float64, Float32)
    held = map((64, 512)) do N
        basis = CoadjointFourierBasis((zero(T), T(4π)), N; hbar = T(0.375))
        coll = _jump_coll(basis; rate = 1, T_eq = 1, rmax = 4)
        Base.summarysize((coll, CoadjointCollisionWorkspace(coll)))
    end
    # Linear growth gives at most 8, and one N × N array raises the ratio above 8.5.
    @test held[2] / held[1] <= 8.5
end

@testset "Trace-preserving Kraus operators, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    # The columns [K0, K1, K2] of a substep on the identity are the Kraus operators in the momentum
    # representation. The largest substep has h max g = 1/2.
    Id = Matrix{Complex{T}}(I, COLL_N, COLL_N)
    for T_eq in (T(0.05), T(1), T(4)), share in (zero(T), T(1e-3), T(0.4), one(T))

        coll = CoadjointLindbladCollision(basis; ν = T(1), T_eq)
        B = fill(Complex{T}(NaN), COLL_N, 3 * COLL_N)
        h = share / (2 * maximum(coll.g))
        @test VlasovMethods._kraus_columns!(B, Id, coll, h) === B
        K = [B[:, (m * COLL_N + 1):((m + 1) * COLL_N)] for m in 0:2]
        S = sum(adjoint(Kj) * Kj for Kj in K)
        @test opnorm(S - I) < _kraus_tol(T)
        # Each momentum keeps at least half of its weight, and h = 0 is the identity channel.
        @test all(>=(T(0.5) - 8 * eps(T)), abs2.(diag(K[1])))
        iszero(h) && @test K[1] == I && iszero(K[2]) && iszero(K[3])
    end
end

@testset "Positivity, mass and unitarity for any dt, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    # Steps of h = 1e-2, 5 and 1e2 jumps, the last with about 400 substeps, and at ν = 1, h = 25 dt,
    # steps down to the smallest subnormal.
    for (rate, dt) in ((1, T(1e-2)), (1, T(5)), (1, T(1e2)), (25, nextfloat(zero(T))),
        (25, floatmin(T)), (25, eps(T)))
        coll = _jump_coll(basis; rate, T_eq = T(1))
        ws = CoadjointCollisionWorkspace(coll)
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
        coll = _jump_coll(basis; rate = T(1), T_eq = T(1), rmax, rtol)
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
    # From a rank-1 state, one substep gives ρ' of rank at most 3, one per Kraus operator, so most
    # of its N = 16 eigenvalues are zero up to round-off of either sign.
    basis = _coll_basis(T)
    coll = _jump_coll(basis; rate = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll)
    for dt in (T(1e-3), T(0.1), T(5))
        d = _pure_state(basis)
        coadjoint_collision_step!(d, coll, dt, ws)
        @test count(iszero, d.Λ) + count(>(zero(T)), d.Λ) == COLL_N
        @test minimum(d.Λ) >= zero(T)
    end
end

# The unitary DFT F and the weights π_n ∝ exp(-E_n / T_eq) of the Gibbs state Fᴴ diag(π) F.
function _gibbs_factors(basis::CoadjointFourierBasis{T}, T_eq::T) where {T}
    π_n = exp.(-basis.T_kin ./ T_eq)
    π_n ./= sum(π_n)
    return _unitary_dft(T, basis.N), π_n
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

@testset "Relative entropy to the Gibbs state decreases, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    # Relaxation runs over 200 jumps with h = 0.1 and 0.05 jumps per step, and 40 steps of 5 jumps,
    # which take several substeps. At each step D(ρ‖σ) to the Gibbs state σ does not increase beyond
    # round-off, the mass and Uᴴ U = I hold, and the weights stay non-negative.
    for (name, (T_eq, ψ)) in pairs(_relaxation_states(basis)),
        (dt, nsteps) in ((T(0.1), 2000), (T(0.05), 4000), (T(5), 40))

        coll = _jump_coll(basis; rate = T(1), T_eq)
        ws = CoadjointCollisionWorkspace(coll)
        F, π_n = _gibbs_factors(basis, T_eq)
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
        # D(ρ‖σ) is the relative entropy of the momentum distribution plus that of the
        # coherences. The momentum distribution meets the bound from each state. The coherences of
        # pure, sharp and delta hold their density, which decays only through the edge of this
        # narrow lattice (|v| ≤ 1.6) and at O(ħ²), about three times slower than the momentum
        # distribution relaxes, so D is above the bound after 200 jumps. The plane waves have no
        # coherence, and the edge destroys the one of the superposition of the momenta ±7.
        bound_mom = dt == T(5) ? D0_mom / 10 : sqrt(eps(T))
        bound = dt == T(5) ? D0 / 10 : sqrt(eps(T))
        @test _momentum_relative_entropy(d, F, π_n) <= bound_mom
        name in (:kick7, :pm7, :cold7) && @test D <= bound
    end
end

@testset "Gibbs state is the thermal fixed point (detailed balance), $T" for T in (
    Float64, Float32)
    basis = _coll_basis(T)
    for T_eq in (T(0.05), T(0.3), T(1), T(4))
        coll = _jump_coll(basis; rate = T(1), T_eq)
        ws = CoadjointCollisionWorkspace(coll)
        F, π_n = _gibbs_factors(basis, T_eq)
        σ = adjoint(F) * Diagonal(π_n) * F
        # The Lindblad generator vanishes on the Gibbs state.
        @test opnorm(_dissipator(coll, σ)) < 64 * eps(T)
        # So the step keeps it for every dt, with one substep and with several. The control: at
        # another temperature the step moves it.
        other = _jump_coll(basis; rate = T(1), T_eq = 2 * T_eq)
        for dt in (T(0.01), T(0.1), T(5), T(100))
            d = CoadjointOrbitDistribution(basis, Matrix(adjoint(F)), copy(π_n))
            coadjoint_collision_step!(d, coll, dt, ws)
            @test opnorm(_rho(d) - σ) <= 256 * eps(T) * opnorm(σ)
            coadjoint_collision_step!(d, other, dt, ws)
            @test opnorm(_rho(d) - σ) > T(1e-4) * opnorm(σ)
        end
    end
end

@testset "ν = 0 and dt = 0 are bit-exact no-ops without allocation, $T" for T in (
    Float64, Float32)
    basis = _coll_basis(T)
    coll0 = _jump_coll(basis; rate = zero(T), T_eq = T(1))
    coll1 = _jump_coll(basis; rate = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll1)
    # So is a positive dt for which ν dt, or h = ν dt T_eq / hv² alone, underflows to zero, and
    # ν = 0 or dt = 0 where T_eq / hv overflows.
    cold = CoadjointLindbladCollision(basis; ν = T(1), T_eq = T(0.01))
    hot0 = CoadjointLindbladCollision(basis; ν = zero(T), T_eq = floatmax(T) / 2)
    hot1 = CoadjointLindbladCollision(basis; ν = T(1), T_eq = floatmax(T) / 2)
    @test isinf(hot0.T_eq / basis.hv)
    for (coll, dt) in ((coll0, T(0.5)), (coll0, floatmax(T)), (coll1, zero(T)),
        (coll1, -zero(T)), (coll1, nextfloat(zero(T))), (cold, nextfloat(zero(T))),
        (hot0, T(1)), (hot1, zero(T)))
        d = _pure_state(basis)
        U = d.U
        Λ = d.Λ
        U0 = copy(U)
        Λ0 = copy(Λ)
        @test coadjoint_collision_step!(d, coll, dt, ws) === d
        @test d.U === U && d.Λ === Λ
        @test isequal(d.U, U0) && isequal(d.Λ, Λ0)
        @test min_allocated(coadjoint_collision_step!, d, coll, dt, ws) == 0
    end
end

@testset "Negative control: explicit-Euler Lindblad breaks positivity, $T" for T in (
    Float64, Float32)
    basis = _coll_basis(T)
    coll = _jump_coll(basis; rate = T(1), T_eq = T(1))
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
    coll = _jump_coll(basis; rate = T(1), T_eq = T(1))
    ws = CoadjointCollisionWorkspace(coll)
    U1 = zeros(Complex{T}, COLL_N, 4)
    U1[1, :] .= one(T)
    _throws_unchanged(
        overflow, CoadjointOrbitDistribution(basis, U1, fill(floatmax(T) / 2, 4)),
        d -> coadjoint_collision_step!(d, coll, T(1), ws))

    # Two weights floatmax(T): the rank cap rescales a new weight above floatmax(T).
    coll4 = _jump_coll(basis; rate = T(1), T_eq = T(1), rmax = 4)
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
    # Two orbitals of squared norm 0.75 floatmax(T): the entries of ρ' are finite, its trace is not.
    _throws_unchanged(outside,
        CoadjointOrbitDistribution(basis, sqrt(T(0.75) * floatmax(T)) .* waves, ones(T, 2)),
        d -> coadjoint_collision_step!(d, coll, T(0.1), ws))
    # An orbital of squared norm floatmax(T) / 4 does not: the transform to the momentum
    # representation keeps the norm. The step rescales to the mass 1.
    u = sqrt(floatmax(T) / (4 * COLL_N))
    d_large = CoadjointOrbitDistribution(basis, fill(Complex{T}(u), COLL_N, 1), T[1])
    d_unit = CoadjointOrbitDistribution(basis, fill(Complex{T}(1 / 4), COLL_N, 1), T[1])
    coadjoint_collision_step!(d_large, coll, T(1), ws)
    coadjoint_collision_step!(d_unit, coll, T(1), ws)
    @test opnorm(_rho(d_large) - _rho(d_unit)) <= 64 * eps(T)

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
    coll1 = _jump_coll(basis; rate = T(1), T_eq = T(1), rmax = 1)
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
    c4 = CoadjointLindbladCollision(basis4; ν = T(1), T_eq = T(1), rmax = 4)
    d4 = CoadjointOrbitDistribution(basis4, E4[:, 1:3], w_big)
    coadjoint_collision_step!(d4, c4, nextfloat(zero(T)), CoadjointCollisionWorkspace(c4))
    @test isapprox(d4.Λ ./ floatmax(T), T[15 / 16, 1 / 32, 1 / 32, 0]; atol = 64 * eps(T))
    # Four subnormal weights nextfloat(0) at rank cap 3: the rescaled weights 4/3 nextfloat(0)
    # would round back to nextfloat(0) and lose a quarter of the mass. The step throws, and so does
    # the re-diagonalisation above the rank cap by the identity channel (ν = 0) in the split.
    c = CoadjointLindbladCollision(basis4; ν = T(1), T_eq = T(1), rmax = 3)
    c0 = _jump_coll(basis4; rate = zero(T), T_eq = T(1), rmax = 3)
    ws_c = CoadjointCollisionWorkspace(c)
    ws_c0 = CoadjointCollisionWorkspace(c0)
    for step! in (d -> coadjoint_collision_step!(d, c, nextfloat(zero(T)), ws_c),
        d -> coadjoint_step!(d, CoadjointSplitting(), c0, ws_c0, T(1e-3)))
        _throws_unchanged(outside,
            CoadjointOrbitDistribution(basis4, E4, fill(nextfloat(zero(T)), 4)), step!)
    end

    # A subnormal weight whose ratio λ / N underflows to zero while √λ / √N is normal: paired
    # with a compensating finite orbital of norm 1 / √λ, the orbital contributes unit weight and
    # must survive the FFT normalisation. The step is so short that it keeps ρ to round-off, but
    # ν dt does not underflow to zero, where the step would return d unchanged.
    dt_tiny = 100 * nextfloat(zero(T))
    @test coll.ν * dt_tiny > zero(T)
    λ_tiny = T(4) * nextfloat(zero(T))
    @test iszero(λ_tiny / T(COLL_N)) && sqrt(λ_tiny) >= floatmin(T)
    U_sub = zeros(Complex{T}, COLL_N, 2)
    U_sub[1, 1] = one(T)
    U_sub[2, 2] = one(T) / sqrt(λ_tiny)
    d_sub = CoadjointOrbitDistribution(basis, U_sub, T[one(T), λ_tiny])
    coadjoint_collision_step!(d_sub, coll, dt_tiny, ws)
    @test isapprox(d_sub.Λ[1:2], T[0.5, 0.5]; rtol = 64 * eps(T))
    @test maximum(d_sub.Λ[3:end]) <= 64 * eps(T)
    ρ_expected = zeros(Complex{T}, COLL_N, COLL_N)
    ρ_expected[1, 1] = ρ_expected[2, 2] = T(0.5)
    @test opnorm(_rho(d_sub) - ρ_expected) <= 64 * eps(T)
end

@testset "A failed eigendecomposition leaves the state unchanged, $T" for T in (Float64, Float32)
    # LAPACK refuses a real work array, its tenth argument, that is too short.
    coll = _jump_coll(_coll_basis(T); rate = 1, T_eq = 1)
    ws = CoadjointCollisionWorkspace(coll)
    resize!(ws.kraus.rwork, 1)
    d = CoadjointOrbitDistribution(coll.basis, _unitary_dft(T, COLL_N), fill(T(1 / 16), COLL_N))
    _throws_unchanged(r"^coadjoint_collision_step!: LAPACK \?heevd failed, info = -10$", d,
        d -> coadjoint_collision_step!(d, coll, T(0.1), ws))
end

@testset "Strang-split coadjoint_step! with collisions, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    method = CoadjointSplitting()
    τ = T(0.05)

    # ν = 0 at the rank cap: the step is the collisionless step, up to a few ulp.
    coll0 = _jump_coll(basis; rate = zero(T), T_eq = T(1), rmax = 1)
    ws0 = CoadjointCollisionWorkspace(coll0)
    d_a = _pure_state(basis)
    d_b = _pure_state(basis)
    @test coadjoint_step!(d_a, method, coll0, ws0, τ) === d_a
    coadjoint_step!(d_b, method, CoadjointWorkspace(d_b), τ)
    @test isapprox(d_a.U, d_b.U; rtol = 8 * eps(T)) &&
          isapprox(d_a.Λ, d_b.Λ; rtol = 8 * eps(T))

    # With collisions, from rank 1 to the rank cap: positive, unitary, mass-conserving.
    for (rmax, dt) in ((COLL_N, τ), (COLL_N, T(5)), (6, τ))
        coll = _jump_coll(basis; rate = T(1), T_eq = T(1), rmax)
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

    # ν = 0 below the rank cap: d is re-diagonalised to rank rmax by the identity channel, and
    # ρ is that of the collisionless step.
    coll0N = _jump_coll(basis; rate = zero(T), T_eq = T(1))
    d_c = _pure_state(basis)
    d_u = _pure_state(basis)
    coadjoint_step!(d_c, method, coll0N, CoadjointCollisionWorkspace(coll0N), τ)
    coadjoint_step!(d_u, method, CoadjointWorkspace(d_u), τ)
    @test size(d_c.U) == (COLL_N, COLL_N)
    @test opnorm(_rho(d_c) - _rho(d_u)) < 64 * eps(T)

    # The re-diagonalisation applies no rtol cutoff: with rtol = 1 a rank-2 state keeps both
    # weights, and the step is still the collisionless step.
    coll0r = _jump_coll(basis; rate = zero(T), T_eq = T(1), rmax = 4, rtol = 1)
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
    for (rmax, rate) in Iterators.product((1, 2), (0, 1))
        d = CoadjointOrbitDistribution(
            basis, _unitary_dft(T, COLL_N)[:, [2, 5, 9]], T[0.5, 0.3, 0.2])
        coll_t = _jump_coll(basis; rate, T_eq = T(1), rmax)
        mass0 = sum(d.Λ)
        coadjoint_step!(d, method, coll_t, CoadjointCollisionWorkspace(coll_t), τ)
        @test size(d.U) == (COLL_N, rmax)
        @test eltype(d.Λ) === T
        @test abs(coadjoint_invariants(d).mass - mass0) < _mass_tol(T)
        @test abs(sum(d.Λ) - mass0) < _mass_tol(T)
    end

    # The step is the symmetric composition C(τ/2) ∘ U(τ) ∘ C(τ/2), for both splitting orders.
    coll = _jump_coll(basis; rate = T(1), T_eq = T(1))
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
    # throw, because the only weight of the state is subnormal. With ν = 4,
    # ν τ / 2 is nonzero and ν (τ / 2) is zero.
    for ν in (1, 4)
        coll_1 = CoadjointLindbladCollision(basis; ν, T_eq = T(1), rmax = 1)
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

    # A throwing second collision half-step after earlier substeps mutate d restores the state
    # and rethrows: at Λ ≈ 0.65 floatmax(T) the first collision half-step succeeds and mutates d,
    # the collisionless potential kick overflows to non-finite orbitals, and the second collision
    # half-step throws ErrorException and rolls d back bit-exact.
    coll_rb = _jump_coll(basis; rate = T(0.5), T_eq = T(0.02))
    ws_rb = CoadjointCollisionWorkspace(coll_rb)
    U_rb = Matrix(adjoint(_unitary_dft(T, COLL_N))[:, [1, 2]])
    Λ_rb = T[T(0.65) * floatmax(T), T(0.65) * floatmax(T)]
    d = CoadjointOrbitDistribution(basis, copy(U_rb), copy(Λ_rb))
    coadjoint_collision_step!(d, coll_rb, T(0.4), ws_rb)
    @test size(d.U, 2) == COLL_N && all(isfinite, d.U)
    U0 = copy(d.U)
    Λ0 = copy(d.Λ)
    @test_throws r"^coadjoint_collision_step!: the mixed density matrix of a positive mass is outside the normal range" coadjoint_step!(
        d, method, coll_rb, ws_rb, T(0.8))
    @test d.U == U0 && d.Λ == Λ0

    # Below the rank cap, the failed step leaves the caller's arrays in d, with their values.
    for rmax in (COLL_N, 4)
        coll_r = _jump_coll(basis; rate = T(0.5), T_eq = T(0.02), rmax)
        ws_r = CoadjointCollisionWorkspace(coll_r)
        d = CoadjointOrbitDistribution(basis, copy(U_rb), copy(Λ_rb))
        U = d.U
        Λ = d.Λ
        U0 = copy(U)
        Λ0 = copy(Λ)
        @test_throws r"^coadjoint_collision_step!: the mixed density matrix of a positive mass is outside the normal range" coadjoint_step!(
            d, method, coll_r, ws_r, T(0.8))
        @test d.U === U && d.Λ === Λ
        @test d.U == U0 && d.Λ == Λ0
    end
end

# The largest rate at which jumps leave a momentum, in units of ν T_eq / hv².
function _largest_rate(basis, T_eq)
    N = length(basis)
    E = [(Float64(basis.hv) * n)^2 / 2 for n in (-(N ÷ 2)):(N ÷ 2 - 1)]
    x = diff(E) ./ T_eq
    return maximum([_jump_rate.(x); 0.0] .+ [0.0; _jump_rate.(-x)])
end

@testset "Substeps, $T" for T in (Float64, Float32)
    basis = CoadjointFourierBasis((zero(T), T(4π)), 32; hbar = T(0.75))
    mean_jump = 1 / _largest_rate(basis, 1)
    coll = _jump_coll(basis; rate = 1, T_eq = 1)
    ws = CoadjointCollisionWorkspace(coll)

    # The plane wave at the edge of the lattice, where the rate is the largest, through 0.9 mean
    # jumps: two substeps leave 0.55² and a small return in place, where one would leave 0.1.
    edge = _unitary_dft(T, 32)[17:17, :]'
    d = CoadjointOrbitDistribution(basis, Matrix(edge), T[1])
    coadjoint_collision_step!(d, coll, 0.9 * mean_jump, ws)
    @test T(0.3) <= real(only(edge' * _rho(d) * edge)) <= T(0.5)

    # rtol cuts once, after the last substep: the step is that with rtol = 0 and one cut at the end.
    f0(x, v) = (1 + cos(x / 2) / 10) * exp(-(v - 1)^2 / 2)
    cut = _jump_coll(basis; rate = 1, T_eq = 1, rtol = 1e-2)
    d = CoadjointOrbitDistribution(basis, f0)
    ref = CoadjointOrbitDistribution(basis, f0)
    coadjoint_collision_step!(d, cut, 20 * mean_jump, ws)
    coadjoint_collision_step!(ref, coll, 20 * mean_jump, ws)
    mass = sum(ref.Λ)
    ref.Λ[ref.Λ .< T(1e-2) * ref.Λ[1]] .= 0
    ref.Λ .*= mass / sum(ref.Λ)
    @test count(iszero, d.Λ) > 0
    @test opnorm(_rho(d) - _rho(ref)) <= 256 * eps(T) * opnorm(_rho(ref))

    # A step that needs more than 100 000 substeps throws before any write, alone and in the split,
    # whose halves count one by one.
    slow = CoadjointLindbladCollision(basis; ν = 0.1, T_eq = 1)
    fast = CoadjointLindbladCollision(basis; ν = floatmax(T), T_eq = 1)
    for (c, dt) in ((slow, floatmax(T)), (fast, 1), (fast, 4), (slow, 1e8))
        state = CoadjointOrbitDistribution(basis, Matrix(edge), T[1])
        _throws_unchanged(
            r"^ArgumentError: coadjoint_collision_step!: .*100000 substeps", state,
            d -> coadjoint_collision_step!(d, c, dt, ws))
        _throws_unchanged(r"^ArgumentError: coadjoint_step!: .*100000 substeps", state,
            d -> coadjoint_step!(d, CoadjointSplitting(), c, ws, dt))
    end

    # 99 990 substeps run and 100 010 throw. At the rank cap 1 each substep drops a share of the
    # weight, and the product of the kept shares underflows. The step still keeps the mass.
    basis4 = CoadjointFourierBasis((zero(T), T(COLL_L)), 4; hbar = T(0.2))
    capped = _jump_coll(basis4; rate = 1, T_eq = 1, rmax = 1)
    ws4 = CoadjointCollisionWorkspace(capped)
    substeps(n) = n / (2 * _largest_rate(basis4, 1))
    d = CoadjointOrbitDistribution(basis4, fill(Complex{T}(1 / 2), 4, 1), T[0.75])
    coadjoint_collision_step!(d, capped, substeps(99_990), ws4)
    @test isapprox(d.Λ, T[0.75]; rtol = 8 * eps(T))
    _throws_unchanged(
        r"^ArgumentError: coadjoint_collision_step!: .*100000 substeps", d,
        d -> coadjoint_collision_step!(d, capped, substeps(100_010), ws4))
    # Each half of this split takes 75 000 substeps, which is below the limit.
    coadjoint_step!(d, CoadjointSplitting(), capped, ws4, substeps(150_000))
    @test isapprox(d.Λ, T[0.75]; rtol = 8 * eps(T))

    # T_eq / hv overflows to Inf while exact h = ν dt T_eq / hv² needs one substep.
    basis_hot = CoadjointFourierBasis((zero(T), T(2π)), 4; hbar = T(0.2))
    coll_hot = CoadjointLindbladCollision(basis_hot; ν = one(T), T_eq = floatmax(T) / 2)
    ws_hot = CoadjointCollisionWorkspace(coll_hot)
    dt_tiny = floatmin(T) / 200
    d_hot = CoadjointOrbitDistribution(basis_hot, fill(Complex{T}(1 / 2), 4, 1), T[1])
    @test coadjoint_collision_step!(d_hot, coll_hot, dt_tiny, ws_hot) === d_hot
    @test isapprox(sum(d_hot.Λ), one(T); rtol = 8 * eps(T))
    _throws_unchanged(
        r"^ArgumentError: coadjoint_collision_step!: .*100000 substeps", d_hot,
        d -> coadjoint_collision_step!(d, coll_hot, one(T), ws_hot))
end

@testset "Zero allocation per warm step, $T" for T in (Float64, Float32)
    basis = _coll_basis(T)
    @test min_allocated(collect, basis.x) > 0
    if Base.JLOptions().check_bounds != 1
        # skipped where a run forces --check-bounds=yes
        # One substep and about 20.
        for rmax in (COLL_N, 5), dt in (T(0.1), T(5))

            coll = _jump_coll(basis; rate = T(1), T_eq = T(1), rmax)
            ws = CoadjointCollisionWorkspace(coll)
            d = _pure_state(basis)
            coadjoint_collision_step!(d, coll, dt, ws)
            @test min_allocated(coadjoint_collision_step!, d, coll, dt, ws) == 0
            @test min_allocated(
                coadjoint_step!, d, CoadjointSplitting(), coll, ws, dt) ==
                  0
        end
    end
end
