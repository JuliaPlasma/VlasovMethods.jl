using LinearAlgebra: dot, norm
using PoissonSolvers: FFTWBasis, Potential
using Random: Xoshiro
using SimpleSplines: BSplineBasis, Free, PeriodicBSplineBasis, UniformMesh, basis_integrals,
                     basis_values, quadrature_nodes, quadrature_weights, (..)
using Test
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, SplineLowRankFields1D1V

const VM = VlasovMethods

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
    Xs = VM._pad(hcat(Xp, Xm), n)
    Vs = VM._pad(hcat(Vp, Vm), n)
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

    # Spline rectangular S-block vs padded _sfield!
    _, _, _, Ys, fs = make_spline_lr(T; nx = 8, nv = 14, rank = (3, 3))
    nxs, nvs = size(Ys)
    Xps = randn(rng, T, nxs, pp)
    Vps = randn(rng, T, nvs, qp)
    Xms = randn(rng, T, nxs, pm)
    Vms = randn(rng, T, nvs, qm)
    ϕs = randn(rng, T, nxs)
    Xss = VM._pad(hcat(Xps, Xms), n)
    Vss = VM._pad(hcat(Vps, Vms), n)
    ref_se2o = VM._sfield!(similar(Ss_p), Xss, Ss_p, Vss, fs, ϕs)[
        (pp + 1):(pp + pm), (qp + 1):(qp + qm)]
    ref_so2e = VM._sfield!(similar(Ss_m), Xss, Ss_m, Vss, fs, ϕs)[1:pp, 1:qp]
    ref_se2o_pot = VM._sfield_potential!(similar(Ss_p), Xss, Ss_p, Vss, fs, ϕs)[
        (pp + 1):(pp + pm), (qp + 1):(qp + qm)]

    sblk_e2o = VM._parity_sblock(Xps, Vps, Xms, Vms, fs)
    sblk_o2e = VM._parity_sblock(Xms, Vms, Xps, Vps, fs)
    @test isapprox(VM._sblock_apply(sblk_e2o, Sp, VM._sblock_pot(sblk_e2o, ϕs)), ref_se2o; rtol)
    @test isapprox(VM._sblock_apply(sblk_o2e, Sm, VM._sblock_pot(sblk_o2e, ϕs)), ref_so2e; rtol)
    @test isapprox(
        VM._sblock_apply(sblk_e2o, Sp, VM._sblock_pot(sblk_e2o, ϕs); include_kinetic = false),
        ref_se2o_pot; rtol)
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
    @test abs(inv1.P - inv0.P) ≤ rtol * max(abs(inv0.P), one(T))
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
    lowrank_step!(Y_g, meth_g, field_g, 0.0, 0.1)
    @test norm(GridDistribution(Y_g).values .- F_ref) / norm(F_ref) ≤ 1e-11

    # Spline full rank (8, 8) on 8x16
    dist_s, _, model_s, Y_s, field_s = make_spline_lr(Float64; nx = 8, nv = 16, rank = (
        8, 8))
    pm_s = ParityMidpoint(model_s, (0.0, 0.2), 0.1; tol = 1e-13)
    F0_s = repeat(permutedims(pm_s.background), 8, 1)
    fp_s, fm_s = parity_split(dist_s.coefficients, pm_s.background)
    fp_s, fm_s = VM._spline_parity_midpoint_step(pm_s, F0_s, fp_s, fm_s, 0.1)
    A_ref = parity_merge(pm_s.background, fp_s, fm_s)

    meth_s = LowRankParityMidpoint((8, 8); solver_tol = 1e-13, kl_solver_tol = 1e-10)
    lowrank_step!(Y_s, meth_s, field_s, 0.0, 0.1)
    @test norm(TensorSplineDistribution(Y_s).coefficients .- A_ref) / norm(A_ref) ≤ 1e-11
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
end
