using LinearAlgebra: dot, norm
using PoissonSolvers: FFTWBasis, Potential
using Random: Xoshiro
using SimpleSplines: BSplineBasis, Free, PeriodicBSplineBasis, UniformMesh, basis_integrals,
                     basis_values, quadrature_nodes, quadrature_weights, (..)
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, SplineLowRankFields1D1V

const VM = VlasovMethods

# A with zero columns up to n
pad(A, n) = hcat(A, zeros(eltype(A), size(A, 1), n - size(A, 2)))

function make_grid_lr(::Type{T}; nx = 12, nv = 24, vmax = T(6), rank = (4, 4)) where {T}
    L = T(4π)
    basis = FFTWBasis((zero(T), L), nx)
    x = basis.xgrid[1:nx]
    v = collect(range(-vmax, vmax; length = nv))
    vals = [(one(T) + T(0.15) * cos(T(0.5) * xi)) *
            (vj^2 * exp(-vj^2 / 2) / sqrt(T(2π))) *
            (one(T) + T(0.1) * vj * sin(T(0.5) * xi))
            for xi in x, vj in v]
    dist = GridDistribution(vals, (zero(T), L), (-vmax, vmax))
    model = VlasovPoisson(dist, Potential(basis))
    Y = LowRankParityDistribution(dist, rank)
    field = LowRankFields1D1V(Y.plus.space, model.work; closure = PeriodicVelocityClosure())
    return dist, model, Y, field
end

function make_spline_lr(::Type{T}; nx = 10, nv = 16, vmax = T(6), rank = (4, 4),
        energy_gauge = ShiftedKineticEnergy()) where {T}
    L = T(4π)
    xb = PeriodicBSplineBasis(UniformMesh(nx, zero(T) .. L), 3)
    vb = BSplineBasis(UniformMesh(nv - 3, (-vmax) .. vmax), 3, Free())
    f0(x, v) = (one(T) + T(0.1) * cos(T(0.5) * x)) * (v^2 * exp(-v^2 / 2) / sqrt(T(2π))) *
               (one(T) + T(0.08) * v * sin(T(0.5) * x))
    dist = TensorSplineDistribution(xb, vb, f0)
    space = SplineFactorSpace(xb, vb)
    model = VlasovPoisson(dist, Potential(xb); energy_gauge)
    Y = LowRankParityDistribution(dist, rank)
    field = SplineLowRankFields1D1V(space; energy_gauge)
    return dist, space, model, Y, field
end

function grid_inv(model, F)
    dist = model.distribution
    hx, hv = step(dist.x), step(dist.v)
    v = collect(dist.v)
    nx, nv = size(F)
    ρ = hv .* vec(sum(F; dims = 2))
    ϕ = model.work * ρ
    M = hx * sum(ρ)
    P = hx * hv * sum(F[i, j] * v[j] for i in 1:nx, j in 1:nv)
    H = (hx * hv / 2) * sum(F[i, j] * v[j]^2 for i in 1:nx, j in 1:nv) +
        (hx / 2) * dot(ρ, ϕ)
    C2 = (hx * hv / 2) * sum(abs2, F)
    return (; M, P, H, C2)
end

function spline_inv(model, space, A)
    dist = model.distribution
    load = VM._spline_load(model, A)
    phi = VM._load_potential(model, load)
    xq, vq = dist.xquadrature, dist.vquadrature
    ix = collect(basis_integrals(xq))
    iv = collect(basis_integrals(vq))
    vn = quadrature_nodes(vq)
    vw = quadrature_weights(vq)
    V0 = basis_values(vq, 0)
    iv_v = collect(V0 * (vw .* vn))
    iv_v2 = collect(V0 * (vw .* (vn .^ 2 ./ 2)))
    M = dot(ix, A * iv)
    P = dot(ix, A * iv_v)
    shift = VM._kinetic_shift(dist.vbasis, model.energy_gauge)
    H = dot(ix, A * iv_v2) + dot(phi, load) / 2 - (shift / 2) * M
    C2 = abs2(norm(space.Ux * A * transpose(space.Uv))) / 2
    return (; M, P, H, C2)
end

@testset "LowRankParityMidpoint and weighted truncation constructor validation" begin
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes a rank ≥ 2" LowRankParityMidpoint((
        1, 1))
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes a rank ≥ 2" LowRankParityMidpoint((
        2, 0))
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes 2 ≤ minrank" LowRankParityMidpoint(
        (4, 4); minrank = (5, 4))
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes finite tolerances" LowRankParityMidpoint(
        (4, 4); tol = (-1e-4, 0.0))
    @test_throws r"^ArgumentError: truncation of LowRankParityMidpoint must be :weighted or :unweighted" LowRankParityMidpoint(
        (4, 4); truncation = :bad)
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes finite weight_sigma > 0" LowRankParityMidpoint(
        (4, 4); weight_sigma = 0.0)
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes finite weight_sigma > 0" LowRankParityMidpoint(
        (4, 4); weight_sigma = Inf)
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes solver_tol === nothing" LowRankParityMidpoint(
        (4, 4); solver_tol = -1.0)
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes kl_solver_tol === nothing" LowRankParityMidpoint(
        (4, 4); kl_solver_tol = NaN)
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes 0 ≤ max_iterations" LowRankParityMidpoint(
        (4, 4); max_iterations = -1)

    @test_throws r"^ArgumentError: truncation of LowRankParitySplitting must be :unweighted or :weighted" LowRankParitySplitting(
        (4, 4); truncation = :bad)
    @test_throws r"^ArgumentError: LowRankParitySplitting takes finite weight_sigma > 0" LowRankParitySplitting(
        (4, 4); weight_sigma = -1.0)
end

@testset "Precomputed rectangular S-block operators match padded _sfield! ($T)" for T in (
    Float64, Float32)
    rng = Xoshiro(42)

    # Grid rectangular S-block vs padded _sfield!
    _, _, Yg, fg = make_grid_lr(T; nx = 10, nv = 18, rank = (3, 3))
    nx, nv = size(Yg)
    pp, qp, pm, qm = 5, 4, 3, 6
    Xp = randn(rng, T, nx, pp)
    Vp = randn(rng, T, nv, qp)
    Xm = randn(rng, T, nx, pm)
    Vm = randn(rng, T, nv, qm)
    Sp = randn(rng, T, pp, qp)
    Sm = randn(rng, T, pm, qm)
    ϕ = randn(rng, T, nx)

    n = max(pp + pm, qp + qm)
    Xs = pad(hcat(Xp, Xm), n)
    Vs = pad(hcat(Vp, Vm), n)
    Ss_p = zeros(T, n, n)
    Ss_p[1:pp, 1:qp] .= Sp
    Ss_m = zeros(T, n, n)
    Ss_m[(pp + 1):(pp + pm), (qp + 1):(qp + qm)] .= Sm
    ref_e2o = VM._sfield!(similar(Ss_p), Xs, Ss_p, Vs, fg, ϕ)[(pp + 1):(pp + pm), (qp + 1):(qp + qm)]
    ref_o2e = VM._sfield!(similar(Ss_m), Xs, Ss_m, Vs, fg, ϕ)[1:pp, 1:qp]
    ref_e2o_pot = VM._sfield_potential!(similar(Ss_p), Xs, Ss_p, Vs, fg, ϕ)[
        (pp + 1):(pp + pm), (qp + 1):(qp + qm)]

    blk_e2o = VM._parity_sblock(Xp, Vp, Xm, Vm, fg)
    blk_o2e = VM._parity_sblock(Xm, Vm, Xp, Vp, fg)
    got_e2o = VM._sblock_apply(blk_e2o, Sp, VM._sblock_pot(blk_e2o, ϕ))
    got_o2e = VM._sblock_apply(blk_o2e, Sm, VM._sblock_pot(blk_o2e, ϕ))
    got_e2o_pot = VM._sblock_apply(blk_e2o, Sp, VM._sblock_pot(blk_e2o, ϕ); include_kinetic = false)
    rtol = 64 * eps(T)
    @test isapprox(got_e2o, ref_e2o; rtol)
    @test isapprox(got_o2e, ref_o2e; rtol)
    @test isapprox(got_e2o_pot, ref_e2o_pot; rtol)

    # Spline rectangular S-block vs padded _sfield! (both energy gauges)
    for gauge in (ShiftedKineticEnergy(), UnshiftedKineticEnergy())
        _, _, _, Ys, fs = make_spline_lr(T; nx = 8, nv = 14, rank = (3, 3),
            energy_gauge = gauge)
        nxs, nvs = size(Ys)
        Xps = randn(rng, T, nxs, pp)
        Vps = randn(rng, T, nvs, qp)
        Xms = randn(rng, T, nxs, pm)
        Vms = randn(rng, T, nvs, qm)
        ϕs = randn(rng, T, nxs)
        Xss = pad(hcat(Xps, Xms), n)
        Vss = pad(hcat(Vps, Vms), n)
        ref_se2o = VM._sfield!(similar(Ss_p), Xss, Ss_p, Vss, fs, ϕs)[
            (pp + 1):(pp + pm), (qp + 1):(qp + qm)]
        ref_so2e = VM._sfield!(similar(Ss_m), Xss, Ss_m, Vss, fs, ϕs)[1:pp, 1:qp]
        ref_se2o_pot = VM._sfield_potential!(similar(Ss_p), Xss, Ss_p, Vss, fs, ϕs)[
            (pp + 1):(pp + pm), (qp + 1):(qp + qm)]

        sblk_e2o = VM._parity_sblock(Xps, Vps, Xms, Vms, fs)
        sblk_o2e = VM._parity_sblock(Xms, Vms, Xps, Vps, fs)
        @test isapprox(
            VM._sblock_apply(sblk_e2o, Sp, VM._sblock_pot(sblk_e2o, ϕs)), ref_se2o; rtol)
        @test isapprox(
            VM._sblock_apply(sblk_o2e, Sm, VM._sblock_pot(sblk_o2e, ϕs)), ref_so2e; rtol)
        @test isapprox(
            VM._sblock_apply(sblk_e2o, Sp, VM._sblock_pot(sblk_e2o, ϕs); include_kinetic = false),
            ref_se2o_pot; rtol)
    end
end

@testset "LowRankParityMidpoint Grid conservation, parity, and full-rank match ($T, $trunc)" for T in (
        Float64, Float32),
    trunc in (:weighted, :unweighted)

    _, model, Y, field = make_grid_lr(T; nx = 12, nv = 24, rank = (4, 4))
    F0 = copy(GridDistribution(Y).values)
    inv0 = grid_inv(model, F0)
    meth = LowRankParityMidpoint((4, 4); truncation = trunc, weight_sigma = 2.0)

    # τ = 0 leaves state unchanged
    X0p, S0p, V0p = copy(Y.plus.X), copy(Y.plus.S), copy(Y.plus.V)
    lowrank_step!(Y, meth, field, zero(T), zero(T))
    @test Y.plus.X == X0p && Y.plus.S == S0p && Y.plus.V == V0p

    τ = T(0.1)
    for k in 1:4
        lowrank_step!(Y, meth, field, (k - 1) * τ, τ)
    end
    F1 = GridDistribution(Y).values
    @test norm(F1 .- F0) > T(1e-3) * norm(F0)
    @test Y.plus.V == Y.plus.V[end:-1:1, :]
    @test Y.minus.V == -Y.minus.V[end:-1:1, :]
    @test Y.plus.nfixed == (trunc === :weighted ? 0 : 2)
    @test Y.minus.nfixed == (trunc === :weighted ? 0 : 1)

    inv1 = grid_inv(model, F1)
    rtol = T === Float64 ? 1e-11 : T(5e-4)
    @test isapprox(inv1.H, inv0.H; rtol)
    @test isapprox(inv1.M, inv0.M; rtol)
end

# a state with a momentum of 6.28 that is not symmetric under (x, v) → (-x, -v)
function asymmetric(T)
    (x, v) -> (1 + T(0.3) * cos(x / 2) + T(0.1) * sin(x)) *
              (exp(-(v - T(0.5))^2 / 2) + T(0.2) * v^2 * exp(-v^2 / 2) * sin(x / 2)) /
              sqrt(T(2π))
end

# The expected value of each part is the L² norm of the difference from the step without a bound of
# the rank, whose round-off eps(T) ‖f‖ sets the tolerance. At the ranks (3, 2) each part drops more
# than ‖f‖/1000.
@testset "discarded, $T, $truncation" for T in (Float64, Float32),
    truncation in (:weighted, :unweighted)

    xgrid = FFTWBasis((zero(T), T(4π)), 12).xgrid[1:12]
    grid = GridDistribution(
        [asymmetric(T)(x, v) for x in xgrid, v in range(-T(6), T(6); length = 24)],
        (zero(T), T(4π)), (-T(6), T(6)))
    model = VlasovPoisson(grid, Potential(FFTWBasis((zero(T), T(4π)), 12)))
    spline = TensorSplineDistribution(
        PeriodicBSplineBasis(UniformMesh(10, zero(T) .. T(4π)), 3),
        BSplineBasis(UniformMesh(13, -T(6) .. T(6)), 3, Free()), asymmetric(T))
    space = SplineFactorSpace(spline)
    cases = (
        (LowRankParityDistribution(grid, (3, 2)),
            LowRankFields1D1V(GridFactorSpace(grid), model.work),
            F -> sqrt(step(grid.x) * step(grid.v)) * norm(F), 12),
        (LowRankParityDistribution(spline, (3, 2)),
            SplineLowRankFields1D1V(space; energy_gauge = ShiftedKineticEnergy()),
            F -> norm(space.Ux * F * space.Uv'), 8))
    for (Y₀, field, l2, full) in cases
        τ = T(0.05)
        copy_part(p) = LowRankDistribution(
            p.space, copy(p.X), copy(p.S), copy(p.V); nfixed = p.nfixed)
        copy_parity(Y) = LowRankParityDistribution(
            copy(Y.f0), copy_part(Y.plus), copy_part(Y.minus))
        values(p) = p.X * p.S * p.V'
        Y, U = copy_parity(Y₀), copy_parity(Y₀)
        method = LowRankParityMidpoint((3, 2); truncation)
        lowrank_step!(Y, method, field, zero(T), τ)
        lowrank_step!(U, LowRankParityMidpoint((full, full); truncation, minrank = (3, 2)),
            field, zero(T), τ)
        norm_f = l2(Y.f0' .+ values(Y.plus) .+ values(Y.minus))
        for part in (:plus, :minus)
            p = getfield(Y, part)
            δ = l2(values(p) - values(getfield(U, part)))
            @test p.discarded isa T
            @test δ > norm_f / 1000
            @test abs(p.discarded - δ) ≤ (T === Float64 ? 1e-9 : 1e-2) * δ
        end
        kept = (Y.plus.discarded, Y.minus.discarded)
        @test invariants(field, Y).discarded == hypot(kept...)

        # a step of length zero and a step that throws leave the values
        lowrank_step!(Y, method, field, zero(T), zero(T))
        @test_throws r"^the K-substep Newton–GMRES solve of LowRankParityMidpoint returned MAXITERS" lowrank_step!(
            Y, LowRankParityMidpoint((3, 2); truncation, max_iterations = 0),
            field, zero(T), τ)
        @test (Y.plus.discarded, Y.minus.discarded) == kept

        # a core that is not finite gives NaN in both parts
        Y.minus.S[1, 1] = T(NaN)
        lowrank_step!(Y, method, field, zero(T), τ)
        @test isnan(Y.plus.discarded) && isnan(Y.minus.discarded)
        @test all(isnan, Y.plus.S) && all(isnan, Y.minus.S)
        @test (size(Y.plus.S), size(Y.minus.S)) == ((3, 3), (2, 2))
    end
end

# On a state symmetric under (x, v) → (-x, -v), P stays zero whatever the step does. The full-order method is the control: the tail of f at v = ±8 sets
# its change, 2.4e-7 in Float64, and round-off sets it in Float32.
@testset "momentum, $T" for T in (Float64, Float32)
    f = asymmetric(T)
    nx, nv, xd, vd = 16, 32, (zero(T), T(4π)), (T(-8), T(8))
    basis = FFTWBasis(xd, nx)
    dist = GridDistribution(
        [f(x, v) for x in basis.xgrid[1:nx], v in range(vd...; length = nv)], xd, vd)
    model = VlasovPoisson(dist, Potential(basis))
    momentum(F) = invariants(model, F).momentum
    bound = T == Float64 ? 1e-6 : 2e-4

    # the low-rank states are factorised before `run!` writes into `dist`
    for truncation in (:weighted, :unweighted)
        Y = LowRankParityDistribution(dist, (4, 4))
        field = LowRankFields1D1V(Y.plus.space, model.work)
        P₀ = momentum(GridDistribution(Y).values)
        @test P₀ > 6
        for n in 0:19
            lowrank_step!(
                Y, LowRankParityMidpoint((4, 4); truncation), field, T(0.1) * n, T(0.1))
        end
        ΔP = momentum(GridDistribution(Y).values) - P₀
        @test isfinite(ΔP)
        @test_broken abs(ΔP) ≤ bound  # K303, issue #298
    end

    P₀ = momentum(dist.values)
    F₀ = copy(dist.values)
    @test P₀ > 6
    method = ParityMidpoint(
        model, (zero(T), T(2)), T(0.1); tol = 64 * eps(T), max_iterations = 20)
    run!(method, joinpath(mktempdir(), "parity_midpoint.h5"))
    @test norm(dist.values - F₀) > T(1e-3) * norm(F₀)
    @test abs(momentum(dist.values) - P₀) ≤ bound
end

@testset "LowRankParityMidpoint zero solver tolerances converge to round-off ($T)" for T in (
    Float64, Float32)
    # the constructor accepts `solver_tol = 0` and `kl_solver_tol = 0`; the Newton–GMRES solves
    # then stop at their round-off floor and give the step of the default tolerances, up to the
    # default K/L tolerance `sqrt(eps(T))`
    _, _, Y_ref, field_ref = make_grid_lr(T; nx = 12, nv = 24, rank = (4, 4))
    F0 = copy(GridDistribution(Y_ref).values)
    lowrank_step!(Y_ref, LowRankParityMidpoint((4, 4)), field_ref, zero(T), T(0.1))
    F_ref = GridDistribution(Y_ref).values
    @test norm(F_ref .- F0) > T(1e-3) * norm(F0)
    rtol = sqrt(eps(T))
    for kw in ((; solver_tol = 0), (; kl_solver_tol = 0), (;
        solver_tol = 0, kl_solver_tol = 0))
        _, _, Y, field = make_grid_lr(T; nx = 12, nv = 24, rank = (4, 4))
        @test lowrank_step!(
            Y, LowRankParityMidpoint((4, 4); kw...), field, zero(T), T(0.1)) ===
              Y
        @test norm(GridDistribution(Y).values .- F_ref) ≤ rtol * norm(F_ref)
    end
end

@testset "LowRankParityMidpoint Spline CFL-free conservation and full-rank match ($T, $trunc, $gauge)" for T in (
        Float64, Float32),
    trunc in (:weighted, :unweighted),
    gauge in (UnshiftedKineticEnergy(), ShiftedKineticEnergy())
    _, space, model, Y, field = make_spline_lr(T; nx = 10, nv = 16, rank = (4, 4),
        energy_gauge = gauge)
    A0 = copy(TensorSplineDistribution(Y).coefficients)
    inv0 = spline_inv(model, space, A0)
    meth = LowRankParityMidpoint((4, 4); truncation = trunc, weight_sigma = 2.0)

    τ = T(0.1)
    for k in 1:3
        lowrank_step!(Y, meth, field, (k - 1) * τ, τ)
    end
    A1 = TensorSplineDistribution(Y).coefficients
    @test norm(A1 .- A0) > T(1e-3) * norm(A0)
    @test Y.plus.V == Y.plus.V[end:-1:1, :]
    @test Y.minus.V == -Y.minus.V[end:-1:1, :]

    inv1 = spline_inv(model, space, A1)
    rtol = T === Float64 ? 1e-11 : T(5e-4)
    @test isapprox(inv1.H, inv0.H; rtol)
end

@testset "LowRankParityMidpoint full rank matches ParityMidpoint (grid and spline)" begin
    # Grid full rank (8, 8) on 8x16
    dist_g, model_g, Y_g, field_g = make_grid_lr(Float64; nx = 8, nv = 16, rank = (8, 8))
    pm_g = ParityMidpoint(model_g, (0.0, 0.2), 0.1; tol = 1e-13)
    kin = repeat(collect(dist_g.v) .^ 2 ./ 2; inner = 8)
    F0_g = repeat(permutedims(pm_g.background), 8, 1)
    fp_g, fm_g = parity_split(dist_g.values, pm_g.background)
    fp_g, fm_g = VM._grid_parity_midpoint_step(pm_g, kin, F0_g, fp_g, fm_g, 0.1)
    F_ref = parity_merge(pm_g.background, fp_g, fm_g)

    meth_g = LowRankParityMidpoint((8, 8); solver_tol = 1e-13, kl_solver_tol = 1e-10)
    inv0_g = grid_inv(model_g, copy(GridDistribution(Y_g).values))
    lowrank_step!(Y_g, meth_g, field_g, 0.0, 0.1)
    F1_g = GridDistribution(Y_g).values
    @test norm(F1_g .- F_ref) / norm(F_ref) ≤ 1e-11
    inv1_g = grid_inv(model_g, F1_g)
    @test isapprox(inv1_g.C2, inv0_g.C2; rtol = 1e-11)

    # Spline full rank (8, 8) on 8x16
    dist_s, space_s, model_s, Y_s, field_s = make_spline_lr(Float64; nx = 8, nv = 16, rank = (
        8, 8))
    pm_s = ParityMidpoint(model_s, (0.0, 0.2), 0.1; tol = 1e-13)
    F0_s = repeat(permutedims(pm_s.background), 8, 1)
    fp_s, fm_s = parity_split(dist_s.coefficients, pm_s.background)
    fp_s, fm_s = VM._spline_parity_midpoint_step(pm_s, F0_s, fp_s, fm_s, 0.1)
    A_ref = parity_merge(pm_s.background, fp_s, fm_s)

    meth_s = LowRankParityMidpoint((8, 8); solver_tol = 1e-13, kl_solver_tol = 1e-10)
    inv0_s = spline_inv(model_s, space_s, copy(TensorSplineDistribution(Y_s).coefficients))
    lowrank_step!(Y_s, meth_s, field_s, 0.0, 0.1)
    A1_s = TensorSplineDistribution(Y_s).coefficients
    @test norm(A1_s .- A_ref) / norm(A_ref) ≤ 1e-11
    inv1_s = spline_inv(model_s, space_s, A1_s)
    @test isapprox(inv1_s.C2, inv0_s.C2; rtol = 1e-11)
end

@testset "Weighted truncation on LowRankParitySplitting preserves exact energy and reduces wall leakage" begin
    # Grid weighted LowRankParitySplitting
    _, model_g, Y_w, field_g = make_grid_lr(Float64; nx = 12, nv = 24, rank = (4, 4))
    inv0_g = grid_inv(model_g, GridDistribution(Y_w).values)
    meth_w = LowRankParitySplitting((4, 4); truncation = :weighted, weight_sigma = 2.0)
    for k in 1:10
        lowrank_step!(Y_w, meth_w, field_g, (k - 1) * 0.05, 0.05)
    end
    inv1_g = grid_inv(model_g, GridDistribution(Y_w).values)
    @test isapprox(inv1_g.H, inv0_g.H; rtol = 1e-12)
    @test isapprox(inv1_g.M, inv0_g.M; rtol = 1e-12)
    @test Y_w.plus.nfixed == 0 && Y_w.minus.nfixed == 0

    # Spline weighted LowRankParitySplitting
    _, space_s, model_s, Y_sw, field_s = make_spline_lr(Float64; nx = 10, nv = 16, rank = (
        4, 4))
    inv0_s = spline_inv(model_s, space_s, TensorSplineDistribution(Y_sw).coefficients)
    meth_sw = LowRankParitySplitting((4, 4); truncation = :weighted, weight_sigma = 2.0,
        stage2_solver = :gmres)
    for k in 1:5
        lowrank_step!(Y_sw, meth_sw, field_s, (k - 1) * 0.01, 0.01)
    end
    inv1_s = spline_inv(model_s, space_s, TensorSplineDistribution(Y_sw).coefficients)
    @test isapprox(inv1_s.H, inv0_s.H; rtol = 1e-12)

    # One-shot wall-leak comparison on a localized state: weighted keeps wall much cleaner than unweighted
    dist_w, _, _, _ = make_grid_lr(Float64; nx = 12, nv = 32, rank = (4, 4))
    v = collect(dist_w.v)
    F_loc = [(1 + 0.3 * cos(0.5 * x) + 0.2 * cos(1.0 * x) + 0.1 * cos(1.5 * x)) *
             (v_j^2 * exp(-v_j^2 / 2) + 0.3 * v_j^4 * exp(-v_j^2 / 2) * cos(x))
             for x in dist_w.x, v_j in v]
    d_loc = GridDistribution(F_loc, (0.0, 4π), (-6.0, 6.0))
    sp = GridFactorSpace(d_loc)
    f0 = VM._parity_background(F_loc, nothing)
    Fp, _ = parity_split(F_loc, f0)
    V_all = VM._parity_basis(sp, VM._parity_fixed_modes(sp, +1), transpose(Fp), +1)
    K_all = step(sp.v) .* (Fp * V_all)
    Xu, Su, Vu = VM._truncate_keeping_moments(
        sp, K_all, V_all, 2; tol = 0.0, minrank = 3, rank = 3)
    Xw, Sw, Vw = VM._truncate_weighted_moments(
        sp, K_all, V_all, +1; tol = 0.0, minrank = 3,
        rank = 3, sigma = 2.0)
    mw = abs.(v) .>= 5.5
    wall_u = maximum(abs, (Xu * Su * transpose(Vu))[:, mw])
    wall_w = maximum(abs, (Xw * Sw * transpose(Vw))[:, mw])
    @test wall_w < wall_u / 5
end

@testset "LowRankParityMidpoint step guards and non-finite status" begin
    _, model, Y, field = make_grid_lr(Float64; nx = 10, nv = 16, rank = (4, 4))
    meth = LowRankParityMidpoint((4, 4))
    # Bounded closure refused before τ = 0
    fb = LowRankFields1D1V(Y.plus.space, model.work; closure = BoundedVelocityClosure())
    @test_throws r"^ArgumentError: LowRankParityMidpoint runs on the periodic velocity closure" lowrank_step!(
        Y, meth, fb, 0.0, 0.0)
    # Non-finite τ refused
    @test_throws r"^ArgumentError: the step τ is not finite" lowrank_step!(
        Y, meth, field, 0.0, Inf)
    # Float32 overflow of solver_tol / weight_sigma refused before τ = 0
    _, _, Y32, f32 = make_grid_lr(Float32; nx = 10, nv = 16, rank = (4, 4))
    @test_throws r"^ArgumentError: solver_tol of LowRankParityMidpoint is not finite" lowrank_step!(
        Y32, LowRankParityMidpoint((4, 4); solver_tol = 1e100), f32, 0.0f0, 0.0f0)
    @test_throws r"^ArgumentError: weight_sigma of LowRankParityMidpoint is not finite" lowrank_step!(
        Y32, LowRankParityMidpoint((4, 4); weight_sigma = 1e100), f32, 0.0f0, 0.0f0)
    # Workspace guard fires before τ = NaN and before any write
    _, _, _, _, fs = make_spline_lr(Float64; nx = 10, nv = 16, rank = (4, 4))
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes a field of the state's factor space" lowrank_step!(
        Y, meth, fs, 0.0, NaN)
    _, _, _, f_other = make_grid_lr(Float64; nx = 8, nv = 16, rank = (4, 4))
    @test_throws r"^ArgumentError: LowRankParityMidpoint takes a LowRankFields1D1V of grid size" lowrank_step!(
        Y, meth, f_other, 0.0, 0.0)
    # Non-finite input sets both cores to NaN without throwing
    Y.plus.S[1, 1] = NaN
    lowrank_step!(Y, meth, field, 0.0, 0.05)
    @test !all(isfinite, Y.plus.S) && !all(isfinite, Y.minus.S)
    # Degenerate weight_sigma whose weighted moment Gram matrix is singular sets NaN cores cleanly
    _, _, Y_deg, f_deg = make_grid_lr(Float64; nx = 10, nv = 16, rank = (4, 4))
    lowrank_step!(
        Y_deg, LowRankParityMidpoint((4, 4); weight_sigma = 1e-3), f_deg, 0.0, 0.05)
    @test !all(isfinite, Y_deg.plus.S) && !all(isfinite, Y_deg.minus.S)

    # Newton–GMRES non-convergence throws and leaves Y unchanged
    _, _, Y_nc, f_nc = make_grid_lr(Float64; nx = 10, nv = 16, rank = (4, 4))
    snap = (copy(Y_nc.plus.X), copy(Y_nc.plus.S), copy(Y_nc.plus.V), Y_nc.plus.nfixed,
        copy(Y_nc.minus.X), copy(Y_nc.minus.S), copy(Y_nc.minus.V), Y_nc.minus.nfixed)
    @test_throws r"^the K-substep Newton–GMRES solve of LowRankParityMidpoint returned" lowrank_step!(
        Y_nc, LowRankParityMidpoint((4, 4); max_iterations = 0), f_nc, 0.0, 0.1)
    @test (Y_nc.plus.X, Y_nc.plus.S, Y_nc.plus.V, Y_nc.plus.nfixed,
        Y_nc.minus.X, Y_nc.minus.S, Y_nc.minus.V, Y_nc.minus.nfixed) == snap
end

@testset "LowRankParitySplitting unweighted guard after weighted step" begin
    _, model, Y, field = make_grid_lr(Float64; nx = 10, nv = 16, rank = (4, 4))
    lowrank_step!(Y, LowRankParityMidpoint((4, 4)), field, 0.0, 0.05)
    @test Y.plus.nfixed == 0 && Y.minus.nfixed == 0
    snap = (copy(Y.plus.X), copy(Y.plus.S), copy(Y.plus.V), Y.plus.nfixed,
        copy(Y.minus.X), copy(Y.minus.S), copy(Y.minus.V), Y.minus.nfixed)

    # Unweighted LowRankParitySplitting throws before τ = 0 and before any write
    for τ in (0.0, 0.05)
        @test_throws r"^ArgumentError: truncation = :unweighted of LowRankParitySplitting needs a state with nfixed = \(2, 1\)" lowrank_step!(
            Y, LowRankParitySplitting((4, 4)), field, 0.05, τ)
        @test (Y.plus.X, Y.plus.S, Y.plus.V, Y.plus.nfixed,
            Y.minus.X, Y.minus.S, Y.minus.V, Y.minus.nfixed) == snap
    end

    # Weighted LowRankParitySplitting and unweighted LowRankParityMidpoint both accept it
    H_before = grid_inv(model, GridDistribution(Y).values).H
    lowrank_step!(
        Y, LowRankParitySplitting((4, 4); truncation = :weighted), field, 0.05, 0.02)
    @test Y.plus.nfixed == 0 && Y.minus.nfixed == 0
    @test isapprox(grid_inv(model, GridDistribution(Y).values).H, H_before; rtol = 1e-12)

    lowrank_step!(
        Y, LowRankParityMidpoint((4, 4); truncation = :unweighted), field, 0.07, 0.05)
    @test Y.plus.nfixed == 2 && Y.minus.nfixed == 1
    @test isapprox(grid_inv(model, GridDistribution(Y).values).H, H_before; rtol = 1e-12)
end

@testset "LowRankParityMidpoint small perturbation scaling, edge ranks, τ < 0, and odd nv" begin
    # Linear Landau damping small perturbation in Float64 (ε = 1e-8) and Float32 (ε = 1e-3)
    for (T, eps_amp, tol_ref) in ((Float64, 1e-8, 1e-14), (Float32, 1.0f-3, 1.0f-7))
        nx, nv = 10, 18
        vmax = T(6)
        L = T(4π)
        basis = FFTWBasis((zero(T), L), nx)
        x = basis.xgrid[1:nx]
        v = collect(range(-vmax, vmax; length = nv))
        vals = [(one(T) + eps_amp * cos(T(0.5) * xi)) * (exp(-vj^2 / 2) / sqrt(T(2π)))
                for xi in x, vj in v]
        dist = GridDistribution(vals, (zero(T), L), (-vmax, vmax))
        model = VlasovPoisson(dist, Potential(basis))
        Y = LowRankParityDistribution(dist, (4, 4))
        Y_ref = LowRankParityDistribution(dist, (4, 4))
        field = LowRankFields1D1V(Y.plus.space, model.work; closure = PeriodicVelocityClosure())
        fp0, _ = parity_split(GridDistribution(Y).values, Y.f0)

        lowrank_step!(Y, LowRankParityMidpoint((4, 4)), field, zero(T), T(0.1))
        lowrank_step!(Y_ref,
            LowRankParityMidpoint((4, 4); solver_tol = tol_ref, kl_solver_tol = tol_ref),
            field, zero(T), T(0.1))
        dfp = parity_split(GridDistribution(Y).values, Y.f0)[1] .- fp0
        dfp_ref = parity_split(GridDistribution(Y_ref).values, Y_ref.f0)[1] .- fp0
        @test norm(dfp_ref) > zero(T)
        @test norm(dfp .- dfp_ref) / norm(dfp_ref) ≤ T(1e-3)
    end

    # Stationary equilibrium (ε = 0, τ = 1) and exact zero state succeed in Float32
    for amp in (1.0f0, 0.0f0)
        nx, nv = 8, 16
        L = Float32(4π)
        basis = FFTWBasis((0.0f0, L), nx)
        v = collect(range(-6.0f0, 6.0f0; length = nv))
        vals = [amp * exp(-vj^2 / 2) / sqrt(Float32(2π)) for _ in 1:nx, vj in v]
        dist = GridDistribution(vals, (0.0f0, L), (-6.0f0, 6.0f0))
        model = VlasovPoisson(dist, Potential(basis))
        Y = LowRankParityDistribution(dist, (3, 3))
        field = LowRankFields1D1V(Y.plus.space, model.work; closure = PeriodicVelocityClosure())
        lowrank_step!(Y, LowRankParityMidpoint((3, 3)), field, 0.0f0, 1.0f0)
        @test all(isfinite, Y.plus.S) && all(isfinite, Y.minus.S)
    end

    # Minimum rank (2, 1), adaptive rank (minrank < rank, tol > 0), odd nv, and τ < 0
    _, model_m, Y_m, field_m = make_grid_lr(Float64; nx = 8, nv = 15, rank = (2, 1))
    H0_m = grid_inv(model_m, GridDistribution(Y_m).values).H
    lowrank_step!(Y_m, LowRankParityMidpoint((2, 1)), field_m, 0.0, 0.1)
    @test size(Y_m.plus.S) == (2, 2) && size(Y_m.minus.S) == (1, 1)
    @test Y_m.plus.V == Y_m.plus.V[end:-1:1, :]
    @test Y_m.minus.V == -Y_m.minus.V[end:-1:1, :]
    @test isapprox(grid_inv(model_m, GridDistribution(Y_m).values).H, H0_m; rtol = 1e-11)

    _, model_a, Y_a, field_a = make_grid_lr(Float64; nx = 8, nv = 15, rank = (4, 4))
    H0_a = grid_inv(model_a, GridDistribution(Y_a).values).H
    lowrank_step!(Y_a,
        LowRankParityMidpoint((6, 6); minrank = (2, 1), tol = (1e-6, 1e-6)),
        field_a, 0.0, 0.1)
    @test 2 ≤ size(Y_a.plus.S, 1) ≤ 6 && 1 ≤ size(Y_a.minus.S, 1) ≤ 6
    @test isapprox(grid_inv(model_a, GridDistribution(Y_a).values).H, H0_a; rtol = 1e-11)

    # Full-rank odd nv: +τ followed by -τ recovers initial state and preserves C₂
    _, model_r, Y_r, field_r = make_grid_lr(Float64; nx = 8, nv = 15, rank = (8, 7))
    F0_r = copy(GridDistribution(Y_r).values)
    inv0_r = grid_inv(model_r, F0_r)
    meth_r = LowRankParityMidpoint((8, 7); solver_tol = 1e-13, kl_solver_tol = 1e-10)
    lowrank_step!(Y_r, meth_r, field_r, 0.0, 0.1)
    inv1_r = grid_inv(model_r, GridDistribution(Y_r).values)
    @test isapprox(inv1_r.C2, inv0_r.C2; rtol = 1e-11)
    lowrank_step!(Y_r, meth_r, field_r, 0.1, -0.1)
    @test norm(GridDistribution(Y_r).values .- F0_r) / norm(F0_r) ≤ 1e-11
end

@testset "LowRankParityMidpoint weighted step of a Float16 state" begin
    # The LU factor of the weighted truncation takes element types that LAPACK does not, so a
    # Float16 state steps. `Potential(FFTWBasis)` refuses Float16, so the field takes the Green's
    # matrix of the Float32 fixture, rounded to Float16.
    T = Float16
    _, model32, _, _ = make_grid_lr(Float32)
    L, vmax = T(4π), T(6)
    dist = GridDistribution(zeros(T, 12, 24), (zero(T), L), (-vmax, vmax))
    dist.values .= [(one(T) + T(0.15) * cos(T(0.5) * x)) *
                    (v^2 * exp(-v^2 / 2) / sqrt(T(2π))) *
                    (one(T) + T(0.1) * v * sin(T(0.5) * x)) for x in dist.x, v in dist.v]
    Y = LowRankParityDistribution(dist, (4, 4))
    field = LowRankFields1D1V(Y.plus.space, T.(model32.work))
    @test eltype(Y) === T
    before = (copy(Y.plus.X), copy(Y.plus.S), copy(Y.minus.S))
    lowrank_step!(
        Y, LowRankParityMidpoint((4, 4); truncation = :weighted), field, 0, T(0.05))
    @test eltype(Y.plus.S) === eltype(Y.plus.X) === eltype(Y.minus.V) === T
    @test all(isfinite, Y.plus.S) && all(isfinite, Y.minus.S)
    @test all(isfinite, Y.plus.X) && all(isfinite, Y.minus.X)
    @test !isequal((Y.plus.X, Y.plus.S, Y.minus.S), before)
end
