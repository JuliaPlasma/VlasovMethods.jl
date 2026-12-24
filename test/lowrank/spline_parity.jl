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
include("../helpers/reference_lowrank_path.jl")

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
coefficients(Y) = parity_merge(Y.f0, dense(Y.plus), dense(Y.minus))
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
# the same deviation for the factors X and V of one part on `space`
function orthonormality(X, V, space)
    maximum(maximum(abs, M - I) for M in (X' * (space.Mx * X), V' * (space.Mv * V)))
end
# the space of the problem P = A with its 29 v cells on [−8, 8] in place of [−7.5, 7.5]
function wider_space(P)
    SplineFactorSpace(P.xb, BSplineBasis(UniformMesh(29, P.T(-8) .. P.T(8)), 3, Free()))
end
# the largest relative distance of the coefficients of {1, v²} and of v from the spans of the
# fixed-mode columns of plus.V and minus.V
function fixed_mode_error(Y, P)
    Φ⁺ = hcat(vproject(P, one), vproject(P, abs2))
    Φ⁻ = reshape(vproject(P, identity), :, 1)
    proj(V, Φ) = norm(Φ - V * (V' * P.d.Mv * Φ)) / norm(Φ)
    return max(proj(Y.plus.V[:, 1:2], Φ⁺), proj(Y.minus.V[:, 1:1], Φ⁻))
end
# The stepped state Y of the space of P against that of its reference: the ranks and the numbers
# of fixed modes exactly, the coefficients to `bound * eps(T)` in norm, and orthonormal factors.
# Round-off turns the factors of the weak directions by 1e3 eps(T) and more. Each bound is the
# smallest power of two that is at least four times the largest change of the coefficients, in
# Float64 and Float32, under a relative perturbation of size eps(T) of every entry of X and S of
# the start (`scripts/lowrank_reference_roundoff.jl`).
function check_state(Y, Y_ref, P; bound)
    T = eltype(Y)
    @test ranks(Y) == ranks(Y_ref)
    @test (Y.plus.nfixed, Y.minus.nfixed) == (Y_ref.plus.nfixed, Y_ref.minus.nfixed)
    @test agree(coefficients(Y), coefficients(Y_ref); bound)
    @test orthonormality(Y, P) ≤ 50 * eps(T)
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
        @test TensorSplineDistribution(Yf).coefficients == coefficients(Yf)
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

@testset "the bases and three steps on the parity factors of the space against the reference" begin
    # The references factorise Eᵀ Mv E in every call of the parity basis and form the midpoint of
    # the Newton–GMRES residual by broadcast (`test/helpers/reference_lowrank_path.jl`). A step
    # makes the parity bases of two f⁻ substeps and one f⁺ step, 3 with :unweighted; :weighted
    # adds those of the three fixed modes and of the three truncations, 15 in all. A :gmres step
    # solves three midpoints, those of the K-, the L- and the S-step of f⁺.
    cases = []
    for T in PRECISIONS
        for P in (fixture_A(T), fixture_A33(T))
            A = T.(randn(Xoshiro(4), P.nv, 7))
            for parity in (+1, -1)
                for V₀ in (zeros(T, P.nv, 0), VM._parity_fixed_modes(P.space, parity))
                    V = VM._parity_basis(P.space, V₀, A, parity)
                    @test eltype(V) === T
                    @test size(V, 2) == size(V₀, 2) + 7
                    @test agree(V, reference_parity_basis(P.space, V₀, A, parity))
                end
            end
        end

        P = fixture_A(T)
        τ = T(1e-3)
        Y₀ = LowRankParityDistribution(distribution(P, rich(P)), (6, 6))
        for (truncation, solver) in Iterators.product((:unweighted, :weighted), (
            :fixedpoint, :gmres))
            method = LowRankParitySplitting((6, 6); truncation, stage2_solver = solver)
            function three_steps()
                local Y = copy_state(Y₀)
                for s in 1:3
                    lowrank_step!(Y, method, P.w, (s - 1) * τ, τ)
                end
                return Y
            end
            push!(cases, (;
                T, truncation, solver, Y₀, Y = three_steps(), run = three_steps))
        end
    end
    refs = with_reference_path() do
        map(cases) do c
            calls = copy(REFERENCE_CALLS)
            Y_ref = c.run()
            deltas = Dict(k => REFERENCE_CALLS[k] - calls[k] for k in keys(calls))
            return (Y_ref, deltas)
        end
    end
    for (c, (Y_ref, deltas)) in zip(cases, refs)
        @test deltas[:parity_basis] == 3 * (c.truncation === :weighted ? 15 : 3)
        @test c.Y !== Y_ref
        @test deltas[:midpoint_gmres] == (c.solver === :gmres ? 3 * 3 : 0)
        @test deltas[:fields] > 0
        # two f⁻ substeps and one f⁺ step per step; a :fixedpoint step iterates three midpoints
        @test deltas[:steps] == 3 * 3
        @test deltas[:parity_midpoint] == (c.solver === :fixedpoint ? 3 * 3 : 0)
        @test status(c.Y) && eltypes_are(c.Y, c.T)
        @test !isequal(snapshot(c.Y), snapshot(c.Y₀))
        # the largest change is 9.6 eps(T)
        check_state(c.Y, Y_ref, fixture_A(c.T); bound = 64)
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
        range = VM._velocity_range!(P.w, hcat(Y.f0, Y.plus.V))
        @test eltype(range) === T
        V = VM._parity_basis(P.space, Y.minus.V[:, 1:1], hcat(Y.minus.V[:, 2:end], range), -1)
        @test size(V, 2) < fld(P.nv, 2)
        @test norm(Fg - Fg * P.d.Mv * V * V') ≤ 1024 * eps(T) * norm(Fg)
    end
end

# The splitting conserves the energy up to round-off. The drift grows linearly with the step count
# by about the same number of eps(T) in Float32 and Float64, at most 0.31 eps(Float32) and 0.45
# eps(Float64) per step on Julia 1.13.4, with and without --check-bounds=yes, and an energy drift
# of the truncation error would not scale with eps(T). The bound takes one eps(T) per step,
# 400 eps(T), against at most 122 eps(Float32) and 179 eps(Float64) measured in the two testsets
# below; scaling f0 by 1 + 2 eps(T) after each step drifts by 720 to 910 eps in both precisions.

@testset "400 steps keep the fixed modes, the parity and the energy" begin
    for T in PRECISIONS
        bound = 400 * eps(T)
        A, A33 = fixture_A(T), fixture_A33(T)
        for (P, rank) in ((A, (6, 6)), (A, (4, 4)), (A, (2, 1)), (A33, (6, 6)))
            Y = LowRankParityDistribution(distribution(P, landau(P)), rank)
            method = LowRankParitySplitting(rank)
            H₀ = energy(P, Y)
            drift, kept, fixed = zero(T), true, zero(T)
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
        bound = 400 * eps(T)
        P = fixture_A3(T)
        Y = LowRankParityDistribution(distribution(P, landau(P)), (6, 6))
        method = LowRankParitySplitting((6, 6))
        H₀ = energy(P, Y)
        drift, kept = zero(T), true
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
    # bound is 2 · 8 eps(T), against at most 3.0 eps(Float32) and 7.4 eps(Float64) measured.
    # Scaling f0 by 1 + eps(T) after each step drifts by 397 to 404 eps, and the energy drift of
    # the truncation error of ProjectorSplitting(:strang) with RK4 at rank 6 on this case, 6.0e-6
    # to 7.9e-6 in Float32 and 1.0e-5 in Float64, does not scale with eps(T) and exceeds this
    # bound.
    bound = 16 * eps(T)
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
# with l = 0 the L-midpoint too. The f⁻ rate, the S-field, the potential, the velocity range, the
# closed space and the store of the step's arrays are those of the spline field.
struct ScaledRates{W, T}
    w::W
    k::T
    l::T
end
VM._buffer!(f::ScaledRates, key::Symbol, n::Integer) = VM._buffer!(f.w, key, n)
function VM._buffer!(f::ScaledRates, key::Symbol, m::Integer, n::Integer)
    VM._buffer!(f.w, key, m, n)
end
VM._velocity_range!(f::ScaledRates, V) = VM._velocity_range!(f.w, V)
VM._fminus_block!(f::ScaledRates, f0, plus, V) = VM._fminus_block!(f.w, f0, plus, V)
VM._kfield!(K̇, K, V, f::ScaledRates, ϕ, c) = (VM._kfield!(K̇, K, V, f.w, ϕ, c); K̇ .*= f.k)
VM._lfield!(L̇, X, L, f::ScaledRates, ϕ, c) = (VM._lfield!(L̇, X, L, f.w, ϕ, c); L̇ .*= f.l)
VM._sfield!(Ṡ, X, S, V, f::ScaledRates, ϕ, r, c) = VM._sfield!(Ṡ, X, S, V, f.w, ϕ, r, c)
function VM._kfield_potential!(K̇, K, V, f::ScaledRates, ϕ, c)
    VM._kfield_potential!(K̇, K, V, f.w, ϕ, c)
    return K̇ .*= f.k
end
function VM._lfield_potential!(L̇, X, L, f::ScaledRates, ϕ, c)
    VM._lfield_potential!(L̇, X, L, f.w, ϕ, c)
    return L̇ .*= f.l
end
function VM._sfield_potential!(Ṡ, X, S, V, f::ScaledRates, ϕ, r, c)
    VM._sfield_potential!(Ṡ, X, S, V, f.w, ϕ, r, c)
end
VM._potential!(ϕ, K, V, f::ScaledRates) = VM._potential!(ϕ, K, V, f.w)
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

# the minimum bytes of five warm steps on fresh copies of `Y`, through `min_allocated`
function step_bytes(Y::LT, method::MT, w::WT) where {LT, MT, WT}
    n_samples = 5
    Zs = [copy_state(Y) for _ in 1:(n_samples + 1)]
    idx = Ref(0)
    return min_allocated(n_samples,
        (zs, i, m, ws) -> lowrank_step!(zs[i[] += 1], m, ws, 0, 1e-3),
        Zs, idx, method, w)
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

# O(1) odd boundary pedestal on [-3, 3] where f⁻(±V) ≠ 0 and Stage-2 fixed-point fails to contract
function ped_odd(P)
    T = P.T
    return xproject(P, x -> one(T) + T(0.2) * cos(x / 2)) *
           vproject(P, maxwellian)' .+
           xproject(P, x -> T(2.0) * (one(T) + T(0.5) * sin(x / 2))) *
           vproject(P, v -> v / T(3))'
end

@testset "spline potential-only fields and exact affine JVP on K, L, S" begin
    for T in PRECISIONS
        P = fixture_A3(T)
        nx, nv = P.nx, P.nv
        w_un = P.w
        w_sh = SplineLowRankFields1D1V(P.space; energy_gauge = ShiftedKineticEnergy())
        Y = LowRankParityDistribution(distribution(P, ped_odd(P)), (4, 3))
        f0 = Y.f0
        X₀, S₀, V₀ = Y.plus.X, Y.plus.S, Y.plus.V
        X⁻, S⁻, V⁻ = Y.minus.X, Y.minus.S, Y.minus.V
        r₀, r⁻ = size(S₀, 1), size(S⁻, 1)
        tail(r) = (r⁻ + 1):(r⁻ + r)
        τ = T(0.3)
        rng = Xoshiro(23)

        # size mismatch, aliasing, and r = 0 guards
        ϕ0 = zeros(T, nx)
        @test_throws r"^DimensionMismatch: _kfield! on a spline space of " VM._kfield_potential!(
            zeros(T, nx + 1, r₀), X₀, V₀, w_un, ϕ0)
        @test_throws r"^DimensionMismatch: _lfield! on a spline space of " VM._lfield_potential!(
            zeros(T, nv + 1, r₀), X₀, V₀, w_un, ϕ0)
        @test_throws r"^DimensionMismatch: _sfield! on a spline space of " VM._sfield_potential!(
            zeros(T, r₀ + 1, r₀), X₀, S₀, V₀, w_un, ϕ0)
        @test_throws r"^ArgumentError: _kfield_potential!: the output K̇ shares memory with the input K$" VM._kfield_potential!(
            X₀, X₀, V₀, w_un, ϕ0)
        @test_throws r"^ArgumentError: _lfield_potential!: the output L̇ shares memory with the input L$" VM._lfield_potential!(
            V₀, X₀, V₀, w_un, ϕ0)
        @test_throws r"^ArgumentError: _sfield_potential!: the output Ṡ shares memory with the input S$" VM._sfield_potential!(
            S₀, X₀, S₀, V₀, w_un, ϕ0)
        @test size(VM._kfield_potential!(
            zeros(T, nx, 0), zeros(T, nx, 0), zeros(T, nv, 0), w_un, ϕ0)) == (nx, 0)
        @test size(VM._lfield_potential!(
            zeros(T, nv, 0), zeros(T, nx, 0), zeros(T, nv, 0), w_un, ϕ0)) == (nv, 0)
        @test size(VM._sfield_potential!(
            zeros(T, 0, 0), zeros(T, nx, 0), zeros(T, 0, 0), zeros(T, nv, 0), w_un, ϕ0)) ==
              (0, 0)

        for w in (w_un, w_sh)
            # K-substep JVP
            Kc, Vc = hcat(X⁻ * S⁻, zeros(T, nx, r₀)), hcat(V⁻, V₀)
            K̇ = similar(Kc)
            yK0 = X₀ * S₀
            kstep(K) = VM._kfield!(
                K̇, Kc, Vc, w, VM._parity_potential(w, f0, K, V₀))[:, tail(r₀)]
            FK(y) = y .- yK0 .- τ .* kstep((yK0 .+ y) ./ 2)
            yK = yK0 .+ T(0.2) .* T.(randn(rng, size(yK0)))
            wK = T.(randn(rng, size(yK0)))
            ϕK = VM._potential!(Vector{T}(undef, nx), wK, V₀, w)
            JwK = wK .- (τ / 2) .* VM._kfield_potential!(K̇, Kc, Vc, w, ϕK)[:, tail(r₀)]
            dFK = FK(yK .+ wK) .- FK(yK)
            @test eltype(JwK) === T
            @test norm(JwK .- wK) > T(1e-4) * norm(wK)
            @test norm(JwK .- dFK) ≤ 32 * eps(T) * (norm(FK(yK .+ wK)) + norm(FK(yK)))
            JwK_full = wK .- (τ / 2) .* VM._kfield!(K̇, Kc, Vc, w, ϕK)[:, tail(r₀)]
            @test norm(JwK_full .- dFK) > T(1e-2) * (norm(FK(yK .+ wK)) + norm(FK(yK)))

            # L-substep JVP
            Xc, Lc = hcat(X⁻, X₀), hcat(V⁻ * S⁻', zeros(T, nv, r₀))
            L̇ = similar(Lc)
            yL0 = V₀ * S₀'
            lstep(L) = VM._lfield!(
                L̇, Xc, Lc, w, VM._parity_potential(w, f0, X₀, L))[:, tail(r₀)]
            FL(y) = y .- yL0 .- τ .* lstep((yL0 .+ y) ./ 2)
            yL = yL0 .+ T(0.2) .* T.(randn(rng, size(yL0)))
            wL = T.(randn(rng, size(yL0)))
            ϕL = VM._potential!(Vector{T}(undef, nx), X₀, wL, w)
            JwL = wL .- (τ / 2) .* VM._lfield_potential!(L̇, Xc, Lc, w, ϕL)[:, tail(r₀)]
            dFL = FL(yL .+ wL) .- FL(yL)
            @test eltype(JwL) === T
            @test norm(JwL .- wL) > T(1e-4) * norm(wL)
            @test norm(JwL .- dFL) ≤ 32 * eps(T) * (norm(FL(yL .+ wL)) + norm(FL(yL)))
            JwL_full = wL .- (τ / 2) .* VM._lfield!(L̇, Xc, Lc, w, ϕL)[:, tail(r₀)]
            @test norm(JwL_full .- dFL) > T(1e-2) * (norm(FL(yL .+ wL)) + norm(FL(yL)))

            # S-substep JVP with rectangular Xa (na) and V̂ (nb), na ≠ nb
            X̂ = _basis_x(P.space, hcat(yK, X₀))
            V̂ = VM._parity_basis(P.space, V₀[:, 1:2], hcat(V₀[:, 3:end], yL), +1)
            Xa = VM._closed_space(P.space, X̂, w)
            na, nb = size(Xa, 2), size(V̂, 2)
            @test na != nb
            n = max(na, nb)
            Xs, Vs = hcat(X⁻, reference_pad(Xa, n)), hcat(V⁻, reference_pad(V̂, n))
            Ss = zeros(T, r⁻ + n, r⁻ + n)
            Ss[1:r⁻, 1:r⁻] .= S⁻
            Ṡ = similar(Ss)
            yS0 = VM.inner_x(P.space, Xa, X₀) * S₀ * VM.inner_v(P.space, V₀, V̂)
            sstep(S) = VM._sfield!(
                Ṡ, Xs, Ss, Vs, w, VM._parity_potential(w, f0, Xa * S, V̂))[
                tail(na), tail(nb)]
            FS(y) = y .- yS0 .- τ .* sstep((yS0 .+ y) ./ 2)
            yS = yS0 .+ T(0.2) .* T.(randn(rng, na, nb))
            wS = T.(randn(rng, na, nb))
            ϕS = VM._potential!(Vector{T}(undef, nx), Xa * wS, V̂, w)
            JwS = wS .-
                  (τ / 2) .* VM._sfield_potential!(Ṡ, Xs, Ss, Vs, w, ϕS)[
                tail(na), tail(nb)]
            dFS = FS(yS .+ wS) .- FS(yS)
            @test eltype(JwS) === T
            @test norm(JwS .- wS) > T(1e-4) * norm(wS)
            @test norm(JwS .- dFS) ≤ 32 * eps(T) * (norm(FS(yS .+ wS)) + norm(FS(yS)))
            JwS_full = wS .-
                       (τ / 2) .* VM._sfield!(Ṡ, Xs, Ss, Vs, w, ϕS)[tail(na), tail(nb)]
            @test norm(JwS_full .- dFS) > T(1e-2) * (norm(FS(yS .+ wS)) + norm(FS(yS)))
        end
    end
end

@testset "spline :gmres vs :fixedpoint, y₀ == 0, and step-time solver_tol validation" begin
    for T in PRECISIONS
        bound = T == Float64 ? 1e-10 : 1e-3
        for (P, τ) in ((fixture_A(T), T(1e-3)), (fixture_A3(T), T(1e-2)))
            Y₀ = LowRankParityDistribution(distribution(P, landau(P)), (6, 6))
            Y_fp = lowrank_step!(
                copy_state(Y₀), LowRankParitySplitting((6, 6); stage2_solver = :fixedpoint),
                P.w, 0, τ)
            Y_gm = lowrank_step!(
                copy_state(Y₀), LowRankParitySplitting((6, 6); stage2_solver = :gmres),
                P.w, 0, τ)
            inc = norm(coefficients(Y_gm) .- coefficients(Y₀))
            @test inc > 1000 * eps(T) * norm(coefficients(Y₀))
            @test norm(coefficients(Y_gm) .- coefficients(Y_fp)) / inc ≤ bound
            @test eltypes_are(Y_gm, T)
            @test parity_bits(Y_gm) && Y_gm.plus.nfixed == 2 && Y_gm.minus.nfixed == 1
        end

        # y₀ == 0: homogeneous (f⁺ = f⁻ = 0) and odd-only (f⁺ = 0, f⁻ ≠ 0)
        P = fixture_A(T)
        m_gm = LowRankParitySplitting((6, 6); stage2_solver = :gmres)
        H = ones(T, P.nx) * vproject(P, maxwellian)'
        Yh = LowRankParityDistribution(distribution(P, H), (6, 6))
        for _ in 1:10
            lowrank_step!(Yh, m_gm, P.w, 0, 1e-3)
        end
        @test status(Yh) && eltypes_are(Yh, T)
        @test maximum(abs, coefficients(Yh) - H) ≤ 64 * eps(T) * maximum(abs, H)

        F_odd = xproject(P, x -> one(T) + T(0.2) * cos(x / 2)) *
                vproject(P, v -> maxwellian(v) * v)'
        F_odd .= (F_odd .- F_odd[:, end:-1:1]) ./ 2
        bg0 = zeros(T, P.nv)
        Yo_fp = LowRankParityDistribution(distribution(P, F_odd), (6, 6); background = bg0)
        Yo_gm = copy_state(Yo_fp)
        Yo_fp.plus.S .= zero(T)
        Yo_gm.plus.S .= zero(T)
        lowrank_step!(Yo_fp, LowRankParitySplitting((6, 6); stage2_solver = :fixedpoint),
            P.w, 0, 1e-2)
        lowrank_step!(Yo_gm, m_gm, P.w, 0, 1e-2)
        @test status(Yo_gm) && eltypes_are(Yo_gm, T)
        @test norm(Yo_gm.plus.S) > 1000 * eps(T) * norm(Yo_gm.minus.S)
        @test rel(coefficients(Yo_gm), coefficients(Yo_fp)) ≤ bound
    end

    # step-time solver_tol overflow in Float32 (including τ = 0) leaves Y unchanged
    P32 = fixture_A(Float32)
    Y32 = LowRankParityDistribution(distribution(P32, landau(P32)), (6, 6))
    before = snapshot(Y32)
    for solver in (:fixedpoint, :gmres), τ in (1e-3, 0)

        m_ov = LowRankParitySplitting((6, 6); stage2_solver = solver, solver_tol = 1e39)
        e = thrown(() -> lowrank_step!(Y32, m_ov, P32.w, 0, τ))
        @test e isa ArgumentError && occursin("solver_tol", e.msg)
        @test snapshot(Y32) == before
    end
end

@testset "stiff spline step on [-3, 3] with odd boundary pedestal: :fixedpoint throws, :gmres converges" begin
    for T in PRECISIONS, gauge in (UnshiftedKineticEnergy(), ShiftedKineticEnergy())

        P = fixture_A3(T)
        model = VlasovPoisson(distribution(P, zeros(T, P.nx, P.nv)), Potential(P.xb);
            energy_gauge = gauge)
        w = SplineLowRankFields1D1V(P.space; energy_gauge = gauge)
        Y₀ = LowRankParityDistribution(distribution(P, ped_odd(P)), (6, 6))
        A₀ = copy(coefficients(Y₀))
        H₀ = VM._spline_energy(model, A₀)

        # :fixedpoint fails to contract at both τ = 0.2 and τ = 3.0 and leaves Y unchanged;
        # :gmres converges cleanly and conserves H / H̃ to the Stage-2 solver tolerance
        for τ in (0.2, 3.0)
            Y_fp = copy_state(Y₀)
            before_fp = snapshot(Y_fp)
            e_fp = thrown(() -> lowrank_step!(
                Y_fp, LowRankParitySplitting((6, 6); stage2_solver = :fixedpoint), w, 0, τ))
            @test e_fp isa ErrorException
            @test snapshot(Y_fp) == before_fp

            Y_gm = copy_state(Y₀)
            @test lowrank_step!(
                Y_gm, LowRankParitySplitting((6, 6); stage2_solver = :gmres), w, 0, τ) ===
                  Y_gm
            @test status(Y_gm) && eltypes_are(Y_gm, T)
            @test ranks(Y_gm) == (6, 6)
            @test Y_gm.plus.nfixed == 2 && Y_gm.minus.nfixed == 1 && parity_bits(Y_gm)
            A₁ = coefficients(Y_gm)
            @test rel(A₁, A₀) > T(1e-2)
            H₁ = VM._spline_energy(model, A₁)
            # Energy residual scales with Stage-2 solver tolerance 64 eps(T) times the growth of
            # the state norm (O(1) at τ = 0.2, ~10³ at τ = 3.0 where the explicit f⁻ step grows)
            ebound = 64 * eps(T) * max(one(T), norm(A₁) / norm(A₀))
            @test abs(H₁ - H₀) / abs(H₀) ≤ ebound
        end

        # per-substep K, L, S isolation: each substep individually fails :fixedpoint and succeeds under :gmres
        for (k, l, name) in ((1, 1, "K"), (0, 1, "L"), (0, 0, "S"))
            sf = ScaledRates(w, T(k), T(l))
            Y_sfp = copy_state(Y₀)
            before_s = snapshot(Y_sfp)
            e_s = thrown(() -> VM._parity_step!(
                Y_sfp, LowRankParitySplitting((6, 6); stage2_solver = :fixedpoint), sf, T(3.0)))
            @test e_s isa ErrorException &&
                  startswith(e_s.msg, "the $name-substep midpoint ")
            @test snapshot(Y_sfp) == before_s

            Y_sgm = copy_state(Y₀)
            @test VM._parity_step!(
                Y_sgm, LowRankParitySplitting((6, 6); stage2_solver = :gmres), sf, T(3.0)) ===
                  Y_sgm
            @test status(Y_sgm) && eltypes_are(Y_sgm, T)
        end
    end
end

@testset "a stiff :gmres step on the midpoint buffer against the reference" begin
    # At τ = 1e-3 the Float32 solves stop after one Newton iteration, whose residual reads the
    # midpoint at y₀ only; the stiff step at τ = 0.2 iterates, so each residual reads its own
    # midpoint. The reference forms it by broadcast (`test/helpers/reference_lowrank_path.jl`).
    cases = []
    for T in PRECISIONS
        P = fixture_A3(T)
        Y₀ = LowRankParityDistribution(distribution(P, ped_odd(P)), (6, 6))
        for truncation in (:unweighted, :weighted)
            method = LowRankParitySplitting((6, 6); truncation, stage2_solver = :gmres)
            stiff_step() = lowrank_step!(copy_state(Y₀), method, P.w, 0, T(0.2))
            push!(cases, (; T, Y₀, Y = stiff_step(), run = stiff_step))
        end
    end
    refs = with_reference_path() do
        map(cases) do c
            calls = REFERENCE_CALLS[:midpoint_gmres]
            fields = REFERENCE_CALLS[:fields]
            Y_ref = c.run()
            return (Y_ref, REFERENCE_CALLS[:midpoint_gmres] - calls,
                REFERENCE_CALLS[:fields] - fields)
        end
    end
    for (c, (Y_ref, gmres_calls, field_calls)) in zip(cases, refs)
        @test gmres_calls == 3
        @test field_calls > 0
        @test status(c.Y) && eltypes_are(c.Y, c.T)
        @test rel(coefficients(c.Y), coefficients(c.Y₀)) > c.T(1e-2)
        # the largest change is 148 eps(T)
        check_state(c.Y, Y_ref, fixture_A3(c.T); bound = 1024)
    end
end

@testset "spline :gmres K/L/S refusal, strict stopping options, rollback, non-finite and overflow" begin
    for T in PRECISIONS
        P = fixture_A3(T)
        Y₀ = LowRankParityDistribution(distribution(P, ped_odd(P)), (6, 6))

        # K, L, S refusal at max_iterations = 0 and at solver_tol = 0, max_iterations = 1:
        # solver_tol = 0 stops at the round-off floor 4 eps(T) ‖y₀‖, which five iterations can
        # reach, while after one iteration ‖F‖ is 8e-4 to 3e-2 in every substep and precision
        for (k, l, name) in ((1, 1, "K"), (0, 1, "L"), (0, 0, "S"))
            sf = ScaledRates(P.w, T(k), T(l))
            for (stol, maxit) in ((nothing, 0), (zero(T), 1))
                Y = copy_state(Y₀)
                before = snapshot(Y)
                m_fail = LowRankParitySplitting((6, 6);
                    stage2_solver = :gmres, solver_tol = stol, max_iterations = maxit)
                e = thrown(() -> VM._parity_step!(Y, m_fail, sf, T(0.2)))
                @test e isa ErrorException
                @test e isa ErrorException &&
                      occursin(
                    Regex("^the $name-substep Newton–GMRES solve of LowRankParitySplitting returned MAXITERS, with ‖F‖ = .* after $maxit iterations\$"),
                    e.msg)
                @test snapshot(Y) == before
            end
        end

        # rate_test = false prevents early SUCCESS(contracted = true) when θ * ‖Δ‖ underflows to 0
        # while ‖F‖ > 0 and f_abstol = f_reltol = x_reltol = 0
        rt_scales = T === Float64 ? T[1e-100, 1e-200, 1e-305, 1e-305] :
                    T[1.0f-15, 1.0f-30, 1.0f-42, 1.0f-42]
        rt_k = Ref(0)
        R_rt = z -> begin
            rt_k[] += 1
            idx = clamp(rt_k[] - 1, 1, 4)
            out_z = 2 .* z
            out_z[idx, 1] += rt_scales[idx]
            return out_z
        end
        e_rt = thrown(() -> VM._midpoint_gmres(
            R_rt, w -> zero(w), zeros(T, 4, 1), one(T), "K";
            tol = zero(T), max_iterations = 5))
        @test e_rt isa ErrorException &&
              occursin(
            r"^the K-substep Newton–GMRES solve of LowRankParitySplitting returned MAXITERS, with ‖F‖ = .* after 5 iterations$",
            e_rt.msg)

        # non-finite state under :gmres returns status = false without throwing
        m_gm = LowRankParitySplitting((6, 6); stage2_solver = :gmres)
        for spoil! in (Z -> (Z.plus.S[1, 1] = T(NaN)), Z -> (Z.plus.S[1, 1] = T(Inf)),
            Z -> (Z.minus.S[1, 1] = T(NaN)), Z -> (Z.minus.S[1, 1] = T(Inf)),
            Z -> (Z.plus.S .*= floatmax(T) / 2))
            Y = copy_state(Y₀)
            spoil!(Y)
            @test thrown(() -> lowrank_step!(Y, m_gm, P.w, 0, 1e-3)) === nothing
            @test !status(Y)
            @test ranks(Y) == (6, 6)
        end

        # finite scale overflow throws ErrorException
        y_ov = fill(T(0.6) * floatmax(T), 4, 2)
        e_ov = thrown(() -> VM._midpoint_gmres(
            z -> zeros(T, size(z)), z -> zeros(T, size(z)), y_ov, one(T), "S";
            tol = 64 * eps(T), max_iterations = 10))
        @test e_ov isa ErrorException && occursin("S-substep Newton–GMRES", e_ov.msg)
    end
end

@testset "spline :gmres 400-step energy conservation (unshifted and shifted)" begin
    for T in PRECISIONS
        # unshifted on A and A3
        ebound = 400 * 64 * eps(T)
        method = LowRankParitySplitting((6, 6); stage2_solver = :gmres)
        for P in (fixture_A(T), fixture_A3(T))
            Y = LowRankParityDistribution(distribution(P, landau(P)), (6, 6))
            H₀ = energy(P, Y)
            drift, kept = zero(T), true
            for _ in 1:400
                lowrank_step!(Y, method, P.w, 0, 1e-3)
                drift = max(drift, abs(energy(P, Y) - H₀) / abs(H₀))
                kept &= Y.plus.nfixed == 2 && Y.minus.nfixed == 1 && parity_bits(Y)
            end
            @test kept
            @test drift ≤ ebound
            @test eltypes_are(Y, T)
        end

        # shifted gauge on [-7.5, 7.5] at τ = 0.025
        xb = PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 3)
        vb = BSplineBasis(UniformMesh(29, T(-7.5) .. T(7.5)), 3, Free())
        space = SplineFactorSpace(xb, vb)
        f0(x, v) = (one(T) + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)) *
                   (one(T) + T(0.3) * v)
        dist = TensorSplineDistribution(xb, vb, f0)
        model = VlasovPoisson(dist, Potential(xb); energy_gauge = ShiftedKineticEnergy())
        w = SplineLowRankFields1D1V(space; energy_gauge = ShiftedKineticEnergy())
        Y = LowRankParityDistribution(dist, (6, 6))
        A0 = copy(coefficients(Y))
        H0 = VM._spline_energy(model, A0)
        drift, kept = zero(T), true
        for _ in 1:400
            lowrank_step!(Y, method, w, zero(T), T(0.025))
            H = VM._spline_energy(model, coefficients(Y))
            drift = max(drift, abs(H - H0) / abs(H0))
            kept &= Y.plus.nfixed == 2 && Y.minus.nfixed == 1 && parity_bits(Y)
        end
        @test kept
        @test drift ≤ ebound
        @test eltypes_are(Y, T)
        @test rel(coefficients(Y), A0) > T(1e-2)
    end
end

@testset "spline :gmres 512 × 512 Profile.Allocs allocates no nx × nv / 2 object" begin
    # skipped where a run forces --check-bounds=yes
    if Base.JLOptions().check_bounds != 1
        method = LowRankParitySplitting((4, 4); stage2_solver = :gmres)
        for T in PRECISIONS
            P = bare_problem(T, 512, 509)
            Y = LowRankParityDistribution(distribution(P, landau(P)), (4, 4))
            allocs = step_allocations(Y, method, P.w)
            @test !isempty(allocs)
            @test maximum(a -> a.size ÷ sizeof(T), allocs; init = 0) < P.nx * P.nv ÷ 2
        end
    end
end

@testset "the f⁻ block and the closures of the f⁺ step: whole-field columns and 0 bytes, $T" for T in PRECISIONS
    @info "check_bounds = $(Base.JLOptions().check_bounds)"
    P = fixture_A(T)
    Y = LowRankParityDistribution(distribution(P, rich(P)), (4, 3))
    @test eltypes_are(Y, T)
    check_parity_blocks(Y, P.w)
end

@testset "the potential and the velocity range of the spline workspace, $T" for T in PRECISIONS
    P = fixture_A(T)
    Y = LowRankParityDistribution(distribution(P, rich(P)), (6, 6))
    for (K, V) in ((Y.plus.X * Y.plus.S, Y.plus.V), (Y.minus.X, Y.minus.V * Y.minus.S'))
        ϕ = VM._parity_potential!(Vector{T}(undef, P.nx), P.w, Y.f0, K, V)
        @test eltype(ϕ) === T
        @test agree(ϕ, VM._parity_potential(P.w, Y.f0, K, V))
    end
    Vg = hcat(Y.f0, Y.plus.V)
    range = VM._velocity_range!(P.w, Vg)
    @test eltype(range) === T
    @test agree(range, reference_velocity_range(P.w, Vg))
end

@testset "the parity part in place, at an even and an odd number of rows, $T" for T in PRECISIONS
    # the middle row of an odd number of rows is its own mirror: kept by +1, zero by −1
    for n in (8, 9), parity in (+1, -1)

        A = T.(randn(Xoshiro(n), n, 3))
        P = VM._parity_part!(copy(A), parity)
        @test eltype(P) === T
        @test agree(P, (A .+ parity .* A[end:-1:1, :]) ./ 2)
        @test P == parity .* P[end:-1:1, :]
    end
end

@testset "one spline field under two weight widths against the reference" begin
    # the moment bases of σ = 2 after a step under σ = 1, in the store of one field
    cases = map(PRECISIONS) do T
        P = fixture_A(T)
        τ = T(1e-3)
        Y₀ = LowRankParityDistribution(distribution(P, rich(P)), (6, 6))
        one_width = LowRankParitySplitting((6, 6); truncation = :weighted, weight_sigma = 1)
        two_width = LowRankParitySplitting((6, 6); truncation = :weighted, weight_sigma = 2)
        lowrank_step!(copy_state(Y₀), one_width, P.w, 0, τ)
        function three_steps()
            local Y = copy_state(Y₀)
            for s in 1:3
                lowrank_step!(Y, two_width, P.w, (s - 1) * τ, τ)
            end
            return Y
        end
        return (; T, Y = three_steps(), run = three_steps)
    end
    refs = with_reference_path() do
        map(c -> c.run(), cases)
    end
    for (c, Y_ref) in zip(cases, refs)
        @test c.Y !== Y_ref
        @test status(c.Y) && eltypes_are(c.Y, c.T)
        # the largest change is 7.7 eps(T)
        check_state(c.Y, Y_ref, fixture_A(c.T); bound = 32)
    end
end

@testset "the weighted truncation on two velocity sides of one size, one field, $T" for T in PRECISIONS
    # the v cells of A on [−8, 8] against those on [−7.5, 7.5]: the moment bases follow the space
    P = fixture_A(T)
    space₂ = wider_space(P)
    @test size(space₂) == size(P.space)
    Y = LowRankParityDistribution(distribution(P, rich(P)), (6, 6))
    method = LowRankParitySplitting((6, 6); truncation = :weighted)
    for parity in (+1, -1)
        p = parity > 0 ? Y.plus : Y.minus
        K = p.X * p.S
        cut = (; tol = T(1e-8), minrank = 2, rank = 6)
        for space in (P.space, space₂)
            t = VM._truncate_parity_part(space, K, p.V, parity, method, P.w; cut...)
            t_ref = reference_truncate_parity_part(space, K, p.V, parity, method; cut...)
            (X, S, V, nfixed), (X_ref, S_ref, V_ref, nfixed_ref) = t, t_ref
            @test eltype(S) === T
            @test size(S) == size(S_ref)
            @test nfixed == nfixed_ref
            # A relative perturbation of size eps(T) of every entry of K moves the product by at
            # most 8.5 eps(T) and the factors by 334 eps(T) and more, in Float64 and Float32
            # (`scripts/lowrank_reference_roundoff.jl`). The bound is the smallest power of two
            # that is at least four times the change of the product.
            @test agree(X * S * V', X_ref * S_ref * V_ref'; bound = 64)
            @test orthonormality(X, V, space) ≤ 50 * eps(T)
        end
    end
end

@testset "discarded, $T, $truncation" for T in PRECISIONS,
    truncation in (:unweighted, :weighted)

    P = fixture_A(T)
    f(x, v) = (1 + T(0.3) * cos(x / 2) + T(0.1) * sin(x)) *
              (maxwellian(v - T(0.5)) + T(0.2) * v^2 * maxwellian(v) * sin(x / 2))
    Y = LowRankParityDistribution(TensorSplineDistribution(P.xb, P.vb, f), (3, 2))
    l2(F) = norm(P.space.Ux * F * P.space.Uv')
    check_parity_discarded(Y, P.w, T(0.05), l2; truncation)
end

@testset "held spline factors survive the next step, $T" for T in PRECISIONS
    P = fixture_A(T)
    τ = T(1e-3)
    Y₀ = LowRankParityDistribution(distribution(P, rich(P)), (6, 6))
    for truncation in (:unweighted, :weighted), solver in (:fixedpoint, :gmres)

        method = LowRankParitySplitting((6, 6); truncation, stage2_solver = solver)
        Y = copy_state(Y₀)
        lowrank_step!(Y, method, P.w, 0, τ)
        held = (Y.plus.X, Y.plus.S, Y.plus.V, Y.minus.X, Y.minus.S, Y.minus.V)
        before = map(copy, held)
        lowrank_step!(Y, method, P.w, τ, τ)
        @test held == before
        @test !isequal(snapshot(Y)[2:7], before)
        @test eltype(Y.plus.S) === eltype(Y.plus.X) === eltype(Y.minus.V) === T
    end
end
