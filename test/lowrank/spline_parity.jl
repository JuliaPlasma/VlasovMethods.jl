using LinearAlgebra: I, norm, svd, svdvals
using PoissonSolvers: FFTWBasis, Potential
using Profile: Profile
using Random: Xoshiro, randn
using SimpleSplines: BSplineBasis, PeriodicBSplineBasis, UniformMesh, Free, (..),
                     basis_values, quadrature_nodes, quadrature_weights
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, SplineLowRankFields1D1V, _basis_x

const VM = VlasovMethods

include("../helpers/dense_spline_parity.jl")

# The low-rank parity splitting on a state of a spline factor space. The oracles are the dense
# transcription of the algorithm in `test/helpers/dense_spline_parity.jl`, which forms the
# coefficients and evaluates the field by the spline model's averaged bracket, the dense full-order
# parity splitting there, RK4 of the spline model's field for the order, the energy of the spline
# model, and the mass matrices of the space.
#
# The spaces are cubic, with periodic x cells of [0, 4π) and clamped v cells: A has 16 × 29 cells
# of [−7.5, 7.5] (nx = 16, nv = 32), A33 16 × 30 (nv = 33), B 32 × 125 (nx = 32, nv = 128), and
# A3 the cells of A on [−3, 3]. The state F_A is the L² projection of
# (1 + 0.2 cos(x/2)) M(v) (1 + 0.3 v), M the Maxwellian; the rich state adds 0.05 R ∘ (1 ⊗ c_M),
# R standard normal of seed 1, drawn in Float64 and rounded to T, and c_M the coefficients of M.
# F_A is about 2e-12 of its maximum at v = ±7.5. The field has the spectral radius 523 on A, and
# the splitting, whose f⁻ substep is an explicit increment, is stable for τ ≤ 3e-3 there, so the
# steps take τ = 1e-3. On A3, F_A is about 1e-2 of its maximum at v = ±3: there the density rate
# of F_ϕ(f⁻) depends on ϕ, and the midpoints iterate more than twice; only the scenarios of the
# midpoint take it.

const PRECISIONS = (Float64, Float32)

function spline_problem(T, nxc, nvc, vmin, vmax)
    xb = PeriodicBSplineBasis(UniformMesh(nxc, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(nvc, T(vmin) .. T(vmax)), 3, Free())
    space = SplineFactorSpace(xb, vb)
    nx, nv = size(space)
    model = VlasovPoisson(TensorSplineDistribution(xb, vb, zeros(T, nx, nv)), Potential(xb))
    return (; T, xb, vb, space, nx, nv, model, w = SplineLowRankFields1D1V(space),
        d = dense_spline_parity_data(model))
end
const PROBLEMS = Dict{Any, Any}()
function problem(T, nxc, nvc; vmin = -7.5, vmax = 7.5)
    get!(() -> spline_problem(T, nxc, nvc, vmin, vmax), PROBLEMS, (T, nxc, nvc, vmin, vmax))
end
fixture_A(T) = problem(T, 16, 29)
fixture_A33(T) = problem(T, 16, 30)
fixture_B(T) = problem(T, 32, 125)
fixture_A3(T) = problem(T, 16, 29; vmin = -3, vmax = 3)

# the L² projections Mv⁻¹ (∫ ψⱼ g dv)ⱼ and Mx⁻¹ (∫ φᵢ g dx)ᵢ by the quadratures of the space
function vproject(P, g)
    q = P.space.vquadrature
    b = basis_values(q, 0) * (quadrature_weights(q) .* g.(quadrature_nodes(q)))
    return VM._mass_solve!(P.space.Uv, Vector{P.T}(b))
end
function xproject(P, g)
    q = P.space.xquadrature
    b = basis_values(q, 0) * (quadrature_weights(q) .* g.(quadrature_nodes(q)))
    return VM._mass_solve!(P.space.Ux, Vector{P.T}(b))
end

maxwellian(v) = exp(-v^2 / 2) / sqrt(2 * oftype(v, π))
function landau(P; α = 0.2, β = 0.3)
    T = P.T
    xproject(P, x -> 1 + T(α) * cos(x / 2)) *
    vproject(P, v -> maxwellian(v) * (1 + T(β) * v))'
end
function rich(P)
    T = P.T
    cM = vproject(P, maxwellian)
    R = T.(randn(Xoshiro(1), P.nx, P.nv))
    return landau(P) .+ T(0.05) .* R .* (ones(T, P.nx) * cM')
end

distribution(P, F) = TensorSplineDistribution(P.xb, P.vb, F)
coefficients(Y) = TensorSplineDistribution(Y).coefficients
rel(a, b) = norm(a .- b) / norm(b)
ranks(Y) = (size(Y.plus.S, 1), size(Y.minus.S, 1))
status(Y) = all(isfinite, Y.plus.S) && all(isfinite, Y.minus.S)
dense(p) = p.X * p.S * p.V'
function copy_part(p)
    LowRankDistribution(p.space, copy(p.X), copy(p.S), copy(p.V); nfixed = p.nfixed)
end
copy_state(Y) = LowRankParityDistribution(copy(Y.f0), copy_part(Y.plus), copy_part(Y.minus))
function snapshot(Y)
    (copy(Y.f0),
        (copy(getfield(p, s)) for p in (Y.plus, Y.minus) for s in (:X, :S, :V))...,
        Y.plus.nfixed, Y.minus.nfixed)
end
parity_bits(Y) = Y.plus.V == Y.plus.V[end:-1:1, :] && Y.minus.V == -Y.minus.V[end:-1:1, :]
function eltypes_are(Y, T)
    eltype(Y.f0) === T &&
        all(eltype(getfield(p, s)) === T for p in (Y.plus, Y.minus) for s in (:X, :S, :V))
end
function orthonormality(Y, P)
    maximum(maximum(abs, M - I)
    for M in (Y.plus.X' * P.d.Mx * Y.plus.X, Y.minus.X' * P.d.Mx * Y.minus.X,
        Y.plus.V' * P.d.Mv * Y.plus.V, Y.minus.V' * P.d.Mv * Y.minus.V))
end
# the largest relative distance of the coefficients of {1, v²} and of v from the spans of the
# fixed-mode columns of plus.V and minus.V
function fixed_mode_error(Y, P)
    Φ⁺ = hcat(vproject(P, one), vproject(P, abs2))
    Φ⁻ = reshape(vproject(P, identity), :, 1)
    proj(V, Φ) = norm(Φ - V * (V' * P.d.Mv * Φ)) / norm(Φ)
    return max(proj(Y.plus.V[:, 1:2], Φ⁺), proj(Y.minus.V[:, 1:1], Φ⁻))
end
energy(P, Y) = VM._spline_energy(P.model, coefficients(Y))
function thrown(f)
    try
        f()
        return nothing
    catch e
        return e
    end
end

@testset "the factorisation: full rank reproduces the coefficients, low rank the moments" begin
    for T in PRECISIONS
        P = fixture_A(T)
        F = rich(P)
        Yf = LowRankParityDistribution(distribution(P, F), (16, 16))
        @test eltypes_are(Yf, T)
        @test rel(coefficients(Yf), F) ≤ 100 * eps(T)

        Y = LowRankParityDistribution(distribution(P, F), (4, 3))
        @test eltypes_are(Y, T)
        @test ranks(Y) == (4, 3)
        @test (Y.plus.nfixed, Y.minus.nfixed) == (2, 1)
        @test orthonormality(Y, P) ≤ 50 * eps(T)
        @test fixed_mode_error(Y, P) ≤ 200 * eps(T)
        cs = (vproject(P, one), vproject(P, identity), vproject(P, abs2))
        function moment_error(G)
            maximum(maximum(abs, (G - F) * (P.d.Mv * c)) / maximum(abs, F * (P.d.Mv * c))
            for c in cs)
        end
        @test moment_error(coefficients(Y)) ≤ 200 * eps(T)
        # the control: each part factorised at the same rank without its fixed modes
        fp, fm = parity_split(F, Y.f0)
        control = ones(T, P.nx) * Y.f0' .+ dense(LowRankDistribution(P.space, fp, 4)) .+
                  dense(LowRankDistribution(P.space, fm, 3))
        @test moment_error(control) > 2000 * eps(T)
    end
end

@testset "the parity of the bases, bit for bit, at an even and an odd nv" begin
    for T in PRECISIONS
        P, P33 = fixture_A(T), fixture_A33(T)
        for Y in (LowRankParityDistribution(distribution(P, rich(P)), (16, 16)),
            LowRankParityDistribution(distribution(P, rich(P)), (4, 3)))
            @test parity_bits(Y)
        end
        Y = LowRankParityDistribution(distribution(P33, rich(P33)), (6, 6))
        @test P33.nv == 33
        @test parity_bits(Y)
        @test all(iszero, Y.minus.V[17, :])
    end
end

@testset "the construction refuses" begin
    for T in PRECISIONS
        P = fixture_A(T)
        nx, nv = P.nx, P.nv
        F = landau(P)
        build(G; kwargs...) = () -> LowRankParityDistribution(distribution(P, G), (4, 3);
            kwargs...)
        Pa = problem(T, 16, 29; vmin = -6, vmax = 5.9)
        e = thrown(() -> LowRankParityDistribution(distribution(Pa, ones(T, nx, nv)), (
            4, 3)))
        @test e isa ArgumentError && occursin("symmetric", e.msg)

        uneven = ones(T, nv)
        uneven[1] = 2
        @test thrown(build(F; background = uneven)) isa ArgumentError
        @test thrown(build(F; background = ones(T, nx, nv))) isa ArgumentError
        @test thrown(build(F; background = ones(T, nv - 1))) isa DimensionMismatch
        withnan = ones(T, nv)
        withnan[[3, nv - 2]] .= T(NaN)
        e = thrown(build(F; background = withnan))
        @test e isa ArgumentError && occursin("finite", e.msg)
        if T == Float32
            # finite in Float64, and Inf once converted to the element type of the state
            large = ones(Float64, nv)
            large[[3, nv - 2]] .= 1e39
            e = thrown(build(F; background = large))
            @test e isa ArgumentError && occursin("finite", e.msg)
        end
        for bad in (T(NaN), T(Inf))
            G = copy(F)
            G[2, 5] = bad
            e = thrown(build(G))
            @test e isa ArgumentError && occursin("finite", e.msg)
        end
        for rank in ((1, 3), (4, 0), (17, 3), (4, 17))
            @test thrown(() -> LowRankParityDistribution(distribution(P, F), rank)) isa
                  ArgumentError
        end
    end
end

@testset "one step against the dense transcription" begin
    for T in PRECISIONS
        bound = T == Float64 ? 1e-10 : 1e-2
        A, B, A3 = fixture_A(T), fixture_B(T), fixture_A3(T)
        for (P, F, rank, τ) in ((A, landau(A), (6, 6), 1e-3), (B, rich(B), (4, 4), 1e-3),
            (A3, landau(A3), (6, 6), 1e-2))
            Y₀ = LowRankParityDistribution(distribution(P, F), rank)
            fp, fm = dense_spline_parity_step(P.d, Y₀, T(τ))
            f_dense = ones(T, P.nx) * Y₀.f0' .+ fp .+ fm
            Y = lowrank_step!(copy_state(Y₀), LowRankParitySplitting(rank), P.w, 0, τ)
            @test norm(coefficients(Y) - f_dense) / norm(f_dense - coefficients(Y₀)) ≤ bound
            @test ranks(Y) == rank
            @test eltypes_are(Y, T)
        end
    end
end

@testset "the velocity range holds the rows of F(g)" begin
    for T in PRECISIONS
        P = fixture_B(T)
        Y = LowRankParityDistribution(distribution(P, rich(P)), (4, 4))
        g = ones(T, P.nx) * Y.f0' .+ dense(Y.plus)
        Fg = dense_spline_field(P.d, g, dense_spline_phi(P.d, g))
        range = VM._velocity_range(P.w, hcat(Y.f0, Y.plus.V))
        @test eltype(range) === T
        V = VM._parity_basis(P.space, Y.minus.V[:, 1:1], hcat(Y.minus.V[:, 2:end], range), -1)
        @test size(V, 2) < fld(P.nv, 2)
        @test norm(Fg - Fg * P.d.Mv * V * V') ≤ 1024 * eps(T) * norm(Fg)
    end
end

# The splitting conserves the energy up to round-off. The drift grows linearly with the step count
# by about the same number of eps(T) in Float32 and Float64, at most 0.31 eps(Float32) and 0.45
# eps(Float64) per step on Julia 1.13.4, with and without --check-bounds=yes, and an energy drift
# of the truncation error would not scale with eps(T). The Float32 bound takes one eps(Float32) per
# step, 400 eps(Float32) = 4.8e-5, against at most 122 eps(Float32) = 1.5e-5 measured in the two
# testsets below; scaling f0 by 1 + 2 eps(T) after each step drifts by 720 to 910 eps in both
# precisions.
const DRIFT_BOUND_32 = 400 * eps(Float32)

@testset "400 steps keep the fixed modes, the parity and the energy" begin
    for T in PRECISIONS
        bound = T == Float64 ? 1e-12 : DRIFT_BOUND_32
        A, A33 = fixture_A(T), fixture_A33(T)
        for (P, rank) in ((A, (6, 6)), (A, (4, 4)), (A, (2, 1)), (A33, (6, 6)))
            Y = LowRankParityDistribution(distribution(P, landau(P)), rank)
            method = LowRankParitySplitting(rank)
            H₀ = energy(P, Y)
            drift, kept, fixed = 0.0, true, 0.0
            for n in 1:400
                lowrank_step!(Y, method, P.w, 0, 1e-3)
                drift = max(drift, abs(energy(P, Y) - H₀) / abs(H₀))
                kept &= Y.plus.nfixed == 2 && Y.minus.nfixed == 1 && parity_bits(Y)
                fixed = max(fixed, fixed_mode_error(Y, P))
            end
            @test kept
            @test fixed ≤ 200 * eps(T)
            @test drift ≤ bound
            @test eltypes_are(Y, T)
        end
    end
end

@testset "400 steps on [−3, 3], where the midpoint iterates" begin
    for T in PRECISIONS
        bound = T == Float64 ? 1e-12 : DRIFT_BOUND_32
        P = fixture_A3(T)
        Y = LowRankParityDistribution(distribution(P, landau(P)), (6, 6))
        method = LowRankParitySplitting((6, 6))
        H₀ = energy(P, Y)
        drift, kept = 0.0, true
        for n in 1:400
            lowrank_step!(Y, method, P.w, 0, 1e-3)
            drift = max(drift, abs(energy(P, Y) - H₀) / abs(H₀))
            kept &= Y.plus.nfixed == 2 && Y.minus.nfixed == 1 && parity_bits(Y)
        end
        @test kept
        @test drift ≤ bound
        @test eltypes_are(Y, T)
    end
end

@testset "400-step shifted LowRankParitySplitting energy conservation, $T" for T in PRECISIONS
    xb = PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(29, T(-7.5) .. T(7.5)), 3, Free())
    space = SplineFactorSpace(xb, vb)
    f0(x, v) = (one(T) + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)) *
               (one(T) + T(0.3) * v)
    dist = TensorSplineDistribution(xb, vb, f0)
    model = VlasovPoisson(dist, Potential(xb); energy_gauge = ShiftedKineticEnergy())
    w = SplineLowRankFields1D1V(space; energy_gauge = ShiftedKineticEnergy())
    Y = LowRankParityDistribution(dist, (6, 6))
    method = LowRankParitySplitting((6, 6))

    A0 = copy(coefficients(Y))
    H0 = VM._spline_energy(model, A0)
    @test H0 isa T && H0 < zero(T)

    drift = zero(T)
    kept = true
    for _ in 1:400
        lowrank_step!(Y, method, w, zero(T), T(0.025))
        H = VM._spline_energy(model, coefficients(Y))
        drift = max(drift, abs(H - H0) / abs(H0))
        kept &= Y.plus.nfixed == 2 && Y.minus.nfixed == 1 && parity_bits(Y)
    end

    A1 = coefficients(Y)
    # The drift is the difference of two evaluations of the energy, each within 8 eps(T), and here
    # the steps add no growth: 3.0 eps(Float32) = 3.5e-7 from step 200 to step 400 on Julia 1.13.4,
    # with and without --check-bounds=yes, and one evaluation rounds by 0.4 eps(Float32). The
    # Float32 bound is 2 · 8 eps(Float32) = 1.9e-6. Scaling f0 by 1 + eps(T) after each step drifts
    # by 397 to 404 eps, and the energy drift of the truncation error of
    # ProjectorSplitting(:strang) with RK4 at rank 6 on this case, 6.0e-6 to 7.9e-6 in Float32 and
    # 1.0e-5 in Float64, does not scale with eps(T) and exceeds this bound.
    bound = T === Float64 ? 1e-12 : 16 * eps(Float32)
    @test kept
    @test drift ≤ bound
    @test eltypes_are(Y, T)
    @test rel(A1, A0) > T(1e-2)
end

@testset "the truncation keeps the moments of the fixed modes" begin
    for T in PRECISIONS
        P = fixture_A(T)
        Mv, Ux = P.d.Mv, Matrix(P.space.Ux)
        R = rich(P)
        g = R ./ 2 .+ R[:, end:-1:1] ./ 2
        Vm = VM._parity_fixed_modes(P.space, +1)
        V = VM._parity_basis(P.space, Vm, T.(randn(Xoshiro(2), P.nv, 10)), +1)
        @test size(V, 2) == 12
        @test V[:, 1:2] == Vm
        K = g * (Mv * V)
        X, S, V′ = VM._truncate_keeping_moments(P.space, K, V, 2; tol = 0, minrank = 4,
            rank = 4)
        @test size(S) == (4, 4)
        @test eltype(X) === eltype(S) === eltype(V′) === T
        @test rel(X * S * V′' * Mv * V[:, 1:2], K[:, 1:2]) ≤ 64 * eps(T)
        # the control: the whole of K truncated to the rank 4 by its SVD in L²
        W = svd(Ux * K).V[:, 1:4]
        @test rel((K * W * W')[:, 1:2], K[:, 1:2]) ≥ 1e-5
        # the discarded part has the L² norm of the singular tail of Ux K⊥
        σ = svdvals(Ux * K[:, 3:end])
        discarded = norm(Ux * (K - X * S * V′' * Mv * V))
        @test abs(discarded - norm(σ[3:end])) ≤ 64 * eps(T) * norm(σ)
        # the tolerance is relative to ‖Ux K‖
        r(c) = size(
            VM._truncate_keeping_moments(P.space, c .* K, V, 2; tol = 0.05,
                minrank = 2, rank = 12)[2],
            1)
        @test r(one(T)) == r(T(1e-6)) == 3
        # a tol between the two thresholds of the tail at the kept rank 1 of K⊥, relative to
        # ‖K‖ and to ‖Ux K‖, gives the rank of the ‖Ux K‖ rule and not that of the ‖K‖ rule
        least(ν, tol) = 2 + findfirst(j -> norm(σ[(j + 1):end]) ≤ tol * ν, 0:length(σ)) - 1
        νUx, νK = norm(Ux * K), norm(K)
        tol = T(norm(σ[2:end]) / sqrt(νUx * νK))
        @test least(νUx, tol) != least(νK, tol)
        X, S, V′ = VM._truncate_keeping_moments(P.space, K, V, 2; tol = tol, minrank = 2,
            rank = 12)
        @test size(S, 1) == least(νUx, tol)
    end
end

@testset "the closed space holds X̂, 1 and G X̂" begin
    for T in PRECISIONS
        P = fixture_B(T)
        X̂ = _basis_x(P.space, T.(randn(Xoshiro(3), P.nx, 8)))
        Xa = VM._closed_space(P.space, X̂, P.w)
        @test size(Xa) == (P.nx, 17)
        @test eltype(Xa) === T
        Ux = Matrix(P.space.Ux)
        # the potentials of the columns of X̂ as densities, by the spline model: the coefficients
        # X̂[:, c] bᵀ with ιvᵀ b = 1 have the density X̂[:, c]
        ιv = vec(sum(P.d.Mv; dims = 1))
        b = ιv ./ sum(abs2, ιv)
        GX̂ = reduce(hcat, [VM._spline_potential(P.model, X̂[:, c] * b') for c in 1:8])
        res(C) = norm(Ux * (C - Xa * (Xa' * P.d.Mx * C))) / norm(Ux * C)
        @test max(res(X̂), res(ones(T, P.nx, 1)), res(GX̂)) ≤ 64 * eps(T)

        A = fixture_A(T)
        X̂ = _basis_x(A.space, T.(randn(Xoshiro(4), A.nx, 12)))
        @test size(VM._closed_space(A.space, X̂, A.w), 2) == 16
    end
end

@testset "full rank reproduces the full-order parity splitting" begin
    for T in PRECISIONS
        bound = T == Float64 ? 1e-12 : 1e-4
        P = fixture_A(T)
        Y = LowRankParityDistribution(distribution(P, landau(P)), (16, 16))
        method = LowRankParitySplitting((16, 16))
        fp, fm = parity_split(coefficients(Y), Y.f0)
        difference = 0.0
        for n in 1:20
            lowrank_step!(Y, method, P.w, 0, 1e-3)
            fp, fm = dense_spline_full_parity_step(P.d, Y.f0, fp, fm, T(1e-3))
            difference = max(difference,
                rel(coefficients(Y), ones(T, P.nx) * Y.f0' .+ fp .+ fm))
        end
        @test difference ≤ bound
        @test eltypes_are(Y, T)
    end
end

@testset "the slope at full rank" begin
    P = fixture_A(Float64)
    F = landau(P)
    rhs(A) = VM._spline_1d1v_rhs!(similar(A), P.model, A)
    reference = copy(F)
    h = 1e-4
    for n in 1:2000
        k1 = rhs(reference)
        k2 = rhs(reference .+ (h / 2) .* k1)
        k3 = rhs(reference .+ (h / 2) .* k2)
        k4 = rhs(reference .+ h .* k3)
        reference .+= (h / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end
    τs = (2e-3, 1e-3, 5e-4)
    errors = map(τs) do τ
        Y = LowRankParityDistribution(distribution(P, F), (16, 16))
        method = LowRankParitySplitting((16, 16))
        for n in 1:round(Int, 0.2 / τ)
            lowrank_step!(Y, method, P.w, 0, τ)
        end
        rel(coefficients(Y), reference) * norm(reference) / norm(reference - F)
    end
    x, y = log.(collect(τs)), log.(collect(errors))
    slope = sum((x .- sum(x) / 3) .* (y .- sum(y) / 3)) / sum((x .- sum(x) / 3) .^ 2)
    @test abs(slope - 2) ≤ 0.2
end

@testset "the decided edges: a non-finite step, a zero step, another float type" begin
    message = r"^the step τ is not finite in the element type Float(32|64) of the state; got τ = "
    for T in PRECISIONS
        P = fixture_A(T)
        Y₀ = LowRankParityDistribution(distribution(P, landau(P)), (6, 6))
        method = LowRankParitySplitting((6, 6))
        for τ in (T == Float32 ? (NaN, Inf, -Inf, 1e39) : (NaN, Inf, -Inf))
            Y = copy_state(Y₀)
            before = snapshot(Y)
            e = thrown(() -> lowrank_step!(Y, method, P.w, 0, τ))
            @test e isa ArgumentError && occursin(message, e.msg)
            @test snapshot(Y) == before
        end
        A₀ = coefficients(Y₀)
        Y = lowrank_step!(copy_state(Y₀), method, P.w, 0, 0)
        @test maximum(abs, coefficients(Y) - A₀) ≤ 8 * eps(T) * maximum(abs, A₀)
        @test snapshot(Y) == snapshot(Y₀)
        if T == Float32
            Y64 = lowrank_step!(copy_state(Y₀), method, P.w, 0, 1e-3)
            Y32 = lowrank_step!(copy_state(Y₀), method, P.w, 0, 1.0f-3)
            @test snapshot(Y64) == snapshot(Y32)
        end
        Y = lowrank_step!(copy_state(Y₀), method, P.w, 0, -1e-3)
        @test status(Y) && all(isfinite, Y.plus.X) && all(isfinite, Y.minus.V)

        # the homogeneous state 1 ⊗ M is stationary
        H = ones(T, P.nx) * vproject(P, maxwellian)'
        Y = LowRankParityDistribution(distribution(P, H), (6, 6))
        for n in 1:10
            lowrank_step!(Y, method, P.w, 0, 1e-3)
        end
        @test maximum(abs, coefficients(Y) - H) ≤ 64 * eps(T) * maximum(abs, H)
        @test eltypes_are(Y, T)
    end
end

@testset "a non-finite state, an overflowing core, the wrong field, the ranks" begin
    for T in PRECISIONS
        P = fixture_A(T)
        Y₀ = LowRankParityDistribution(distribution(P, landau(P)), (6, 6))
        method = LowRankParitySplitting((6, 6))
        for spoil! in (Y -> (Y.plus.S[1, 1] = T(NaN)), Y -> (Y.plus.S[1, 1] = T(Inf)),
            Y -> (Y.plus.S .*= floatmax(T) / 2))
            Y = copy_state(Y₀)
            spoil!(Y)
            @test thrown(() -> lowrank_step!(Y, method, P.w, 0, 1e-3)) === nothing
            @test !status(Y)
            @test ranks(Y) == (6, 6)
        end

        # a grid state and its field of the same size: refused with ArgumentError before any write
        xd = (zero(T), T(4π))
        dist = GridDistribution(zeros(T, P.nx, P.nv), xd, (T(-7.5), T(7.5)))
        dist.values .= [(1 + T(0.2) * cos(x / 2)) * maxwellian(v)
                        for x in dist.x, v in dist.v]
        model = VlasovPoisson(dist, Potential(FFTWBasis(xd, P.nx)))
        Yg = LowRankParityDistribution(dist, (6, 6))
        grid_field = LowRankFields1D1V(Yg.plus.space, model.work)
        Ys = copy_state(Y₀)
        before_s = snapshot(Ys)
        es = thrown(() -> lowrank_step!(Ys, method, grid_field, 0, 1e-3))
        @test es isa ArgumentError
        @test occursin(
            r"^ArgumentError: LowRankParitySplitting takes a field of the state's factor space; got a LowRankFields1D1V on a state of a SplineFactorSpace$",
            sprint(showerror, es))
        @test snapshot(Ys) == before_s
        before_g = snapshot(Yg)
        eg = thrown(() -> lowrank_step!(Yg, method, P.w, 0, 1e-3))
        @test eg isa ArgumentError
        @test occursin(
            r"^ArgumentError: LowRankParitySplitting takes a field of the state's factor space; got a SplineLowRankFields1D1V on a state of a GridFactorSpace$",
            sprint(showerror, eg))
        @test snapshot(Yg) == before_g

        for (Y, m) in ((copy_state(Y₀), LowRankParitySplitting((17, 4))),
            (copy_state(Y₀), LowRankParitySplitting((17, 4); minrank = (2, 1))),
            (copy_state(Y₀), LowRankParitySplitting((4, 17); minrank = (2, 1))),
            (LowRankParityDistribution(distribution(P, landau(P)), (2, 1)),
            LowRankParitySplitting((4, 4))),
            (LowRankParityDistribution(distribution(P, landau(P)), (2, 4)),
            LowRankParitySplitting((4, 4))),
            (LowRankParityDistribution(distribution(P, landau(P)), (4, 1)),
            LowRankParitySplitting((4, 4))))
            before = snapshot(Y)
            @test thrown(() -> lowrank_step!(Y, m, P.w, 0, 1e-3)) isa ArgumentError
            @test snapshot(Y) == before
        end
    end
end

@testset "the midpoint iterates to its tolerance" begin
    message = r"^the K-substep midpoint of LowRankParitySplitting did not converge in 10 iterations: ‖r‖/‖y − y₀‖ = "
    for T in PRECISIONS
        rng = Xoshiro(5)
        y₀, c = T.(randn(rng, 4, 2)), T.(randn(rng, 4, 2))
        τ = T(0.5)
        rtol = 4096 * eps(T)
        tolerance(y) = rtol * norm(y .- y₀) + 4 * eps(T) * norm(y₀)
        function counted(R, y₀ = y₀, τ = τ)
            n = Ref(0)
            y = VM._midpoint(y -> (n[] += 1; R(y)), y₀, τ, "K")
            return y, n[]
        end
        two(R) = y₀ .+ τ .* R((y₀ .+ (y₀ .+ τ .* R(y₀))) ./ 2)
        residual(R, y, τ = τ) = norm(y .- (y₀ .+ τ .* R((y₀ .+ y) ./ 2)))

        # R = c + N y with N² = 0, the case of the grid: y₂ after 3 evaluations, also where the
        # residual of y₁ is a tenth of the tolerance
        for a in (one(T), 2 * rtol / (10 * τ))
            N = zeros(T, 4, 4)
            N[1, 4] = a
            R(y) = c .+ N * y
            y, n = counted(R)
            @test y isa Matrix{T}
            @test y == two(R)
            @test n == 3
        end

        # a contraction of q = τλ/2: the returned y meets the tolerance, where y₂ does not
        linear(q) = (λ = 2 * T(q) / τ; y -> c .+ λ .* y)
        R = linear(0.04)
        y, n = counted(R)
        @test residual(R, y) ≤ tolerance(y)
        @test residual(R, two(R)) > tolerance(two(R))
        yneg, _ = counted(R, y₀, -τ)
        @test residual(R, yneg, -τ) ≤ tolerance(yneg)

        # a slow one refuses after 10 iterates
        e = thrown(() -> counted(linear(0.95)))
        @test e isa ErrorException && occursin(message, e.msg)
        # the message names the substep that its caller gives
        e = thrown(() -> VM._midpoint(linear(0.95), y₀, τ, "S"))
        @test e isa ErrorException && startswith(e.msg, "the S-substep midpoint ")

        # an increment far below y₀, whose iterates stall at the round-off of the sum y₀ + τ R:
        # the term 4 eps(T) ‖y₀‖ of the tolerance accepts them, where the term relative to the
        # increment alone refuses
        s, q = T == Float64 ? (1e-8, 0.1) : (1e-6, 0.6)
        λ = 2 * T(q) / τ
        R = y -> T(s) .* c .+ λ .* (y .- y₀)
        y = thrown(() -> VM._midpoint(R, y₀, τ, "K"))
        @test y === nothing
        y, _ = counted(R)
        @test residual(R, y) ≤ tolerance(y)

        # the count: a contraction whose y₁₀ meets the tolerance returns it after 11
        # evaluations, and one that needs y₁₁ refuses
        q₁₀, q₁₁ = T == Float64 ? (0.055, 0.075) : (0.47, 0.51)
        y, n = counted(linear(q₁₀))
        @test n == 11
        @test residual(linear(q₁₀), y) ≤ tolerance(y)
        e = thrown(() -> counted(linear(q₁₁)))
        @test e isa ErrorException && occursin(message, e.msg)

        # a non-finite start returns its iterate
        ynan = copy(y₀)
        ynan[1, 1] = T(NaN)
        y = thrown(() -> VM._midpoint(y -> c .+ y, ynan, τ, "K"))
        @test y === nothing
        y = VM._midpoint(y -> c .+ y, ynan, τ, "K")
        @test y isa Matrix{T} && any(isnan, y)

        # a finite y₂ whose next iterate overflows returns that iterate, not y₂
        n = Ref(0)
        R = y -> (n[] += 1; n[] ≤ 2 ? c .+ y : fill(floatmax(T), size(y)) .* 2)
        y = VM._midpoint(R, y₀, τ, "K")
        @test n[] == 3
        @test y isa Matrix{T} && !all(isfinite, y)
    end
end

@testset "the step refuses at τ = 30 on [−3, 3] and leaves Y as it was" begin
    message = r"^the K-substep midpoint of LowRankParitySplitting did not converge in 10 iterations: ‖r‖/‖y − y₀‖ = "
    for T in PRECISIONS
        P = fixture_A3(T)
        Y = LowRankParityDistribution(distribution(P, landau(P)), (6, 6))
        before = snapshot(Y)
        e = thrown(() -> lowrank_step!(Y, LowRankParitySplitting((6, 6)), P.w, 0, 30))
        @test e isa ErrorException && occursin(message, e.msg)
        @test snapshot(Y) == before
    end
end

# A spline field whose f⁺ rates of the K- and L-substeps are scaled by k and l, so that a later
# substep is the first midpoint that can refuse: with k = 0 the K-midpoint returns its start, and
# with l = 0 the L-midpoint too. The f⁻ rate, the S-field, the potential, the velocity range and
# the closed space are those of the spline field.
struct ScaledRates{W, T}
    w::W
    k::T
    l::T
end
VM._velocity_range(f::ScaledRates, V) = VM._velocity_range(f.w, V)
VM._kfield!(K̇, K, V, f::ScaledRates) = VM._kfield!(K̇, K, V, f.w)
VM._kfield!(K̇, K, V, f::ScaledRates, ϕ) = f.k .* VM._kfield!(K̇, K, V, f.w, ϕ)
VM._lfield!(L̇, X, L, f::ScaledRates, ϕ) = f.l .* VM._lfield!(L̇, X, L, f.w, ϕ)
VM._sfield!(Ṡ, X, S, V, f::ScaledRates, ϕ) = VM._sfield!(Ṡ, X, S, V, f.w, ϕ)
VM._parity_potential(f::ScaledRates, f0, K, V) = VM._parity_potential(f.w, f0, K, V)
function VM._closed_space(space::SplineFactorSpace, X̂, f::ScaledRates)
    VM._closed_space(space, X̂, f.w)
end

@testset "the L- and the S-substep refuse under their own names and leave Y as it was" begin
    for T in PRECISIONS, (k, l, name) in ((0, 1, "L"), (0, 0, "S"))

        message = Regex("^the $name-substep midpoint of LowRankParitySplitting did not " *
                        "converge in 10 iterations: ")
        P = fixture_A3(T)
        Y = LowRankParityDistribution(distribution(P, landau(P)), (6, 6))
        before = snapshot(Y)
        field = ScaledRates(P.w, T(k), T(l))
        e = thrown(() -> VM._parity_step!(Y, LowRankParitySplitting((6, 6)), field, T(100)))
        @test e isa ErrorException && occursin(message, e.msg)
        @test snapshot(Y) == before
    end
end

# the bytes of one step through a function barrier, after a warm step
function step_bytes(Y::LT, method::MT, w::WT) where {LT, MT, WT}
    lowrank_step!(copy_state(Y), method, w, 0, 1e-3)
    Z = copy_state(Y)
    return @allocated lowrank_step!(Z, method, w, 0, 1e-3)
end

# every allocation of one step, recorded through a function barrier after a warm step
function step_allocations(Y::LT, method::MT, w::WT) where {LT, MT, WT}
    lowrank_step!(copy_state(Y), method, w, 0, 1e-3)
    Z = copy_state(Y)
    Profile.Allocs.clear()
    Profile.Allocs.@profile sample_rate=1 lowrank_step!(Z, method, w, 0, 1e-3)
    allocs = Profile.Allocs.fetch().allocs
    Profile.Allocs.clear()
    return allocs
end

# a space of the fixture's form with nxc × nvc cells and its workspace, without the dense oracle
function bare_problem(T, nxc, nvc)
    xb = PeriodicBSplineBasis(UniformMesh(nxc, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(nvc, T(-7.5) .. T(7.5)), 3, Free())
    space = SplineFactorSpace(xb, vb)
    nx, nv = size(space)
    return (; T, xb, vb, space, nx, nv, w = SplineLowRankFields1D1V(space))
end

@testset "the bytes of a step grow with nx + nv, and no allocation holds nx nv / 2 elements" begin
    # On 256 × 256 and 512 × 512 splines, one nx × nv array is 1 % to 3 % of the bytes of a step,
    # so the ratio of the bytes cannot see it. The largest allocation of a step, from the
    # v-integrals and the K field, holds about 170 n elements for n = nx = nv, so the limit of
    # nx nv / 2 elements per allocation sees one such array on the square space of 512 × 512
    # splines. `--check-bounds=yes` changes the compiled code that the measurement sees, so a run
    # with it skips the measurement.
    if Base.JLOptions().check_bounds != 1
        method = LowRankParitySplitting((4, 4))
        for T in PRECISIONS
            P = map(c -> bare_problem(T, c...), ((256, 253), (512, 509)))
            Y = map(p -> LowRankParityDistribution(distribution(p, landau(p)), (4, 4)), P)
            bytes = map((p, y) -> step_bytes(y, method, p.w), P, Y)
            @test bytes[2] / bytes[1] ≤ 3
            allocs = step_allocations(Y[2], method, P[2].w)
            @test !isempty(allocs)
            @test maximum(a -> a.size ÷ sizeof(T), allocs; init = 0) < P[2].nx * P[2].nv ÷ 2
        end
    end
end
