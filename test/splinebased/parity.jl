using Test
import HDF5
using HDF5: h5read
using LinearAlgebra: norm
using OffsetArrays: OffsetArray
using PoissonSolvers: Potential
using Random: Xoshiro
using SimpleSplines: BSplineBasis, Free, GeneralMesh, GradedMesh, PeriodicBSplineBasis,
                     RecombinedBSplineBasis, UniformMesh, (..)
using VlasovMethods
using VlasovMethods: _averaged_bracket, _hamiltonian_values, _kinetic_shift,
                     _spline_1d1v_rhs!, _spline_energy, _spline_potential,
                     _tensor_mass_solve

include("../helpers/reference_lowrank_path.jl")

# standard-normal draws in Float64, rounded to T
draw(rng, T, dims...) = T.(randn(rng, dims...))

# the periodic cubic x-basis on [0, 4π) and clamped cubic v-basis on [-V, V]
function parity_bases(T, nx = 16, ncv = 29, V = 7.5)
    xb = PeriodicBSplineBasis(UniformMesh(nx, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(ncv, -T(V) .. T(V)), 3, Free())
    return xb, vb
end

# the perturbed Maxwellian with an odd part, F_A(x, v)
function state_FA(T)
    return (x, v) -> (one(T) + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)) *
                     (one(T) + T(0.3) * v)
end

# the O(1) odd pedestal on [-3, 3] where f⁻(±V) ≠ 0 and J² ≠ 0
function state_ped_odd(T)
    return (x, v) -> (one(T) + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)) +
                     T(2.0) * (one(T) + T(0.5) * sin(x / 2)) * (v / T(3))
end

# build a spline Vlasov–Poisson model on (nx, ncv) over [0, 4π) × [-V, V]
function spline_parity_model(T; nx = 16, ncv = 29, V = 7.5, f = state_FA(T),
        energy_gauge = UnshiftedKineticEnergy())
    xb, vb = parity_bases(T, nx, ncv, V)
    dist = TensorSplineDistribution(xb, vb, f)
    return VlasovPoisson(dist, Potential(xb); energy_gauge)
end

# `run!` into a temporary HDF5 file and read back `(z, t, dist)`
function run_file(method)
    mktempdir() do dir
        file = joinpath(dir, "run.h5")
        dist = run!(method, file)
        return h5read(file, "z"), h5read(file, "t"), dist
    end
end

# the exception thrown by `f()`, or `nothing`
function thrown(f)
    try
        f()
    catch e
        return e
    end
    return nothing
end

# the number of HDF5 file handles currently open in the process
open_hdf5_files() = HDF5.API.h5f_get_obj_count(HDF5.API.H5F_OBJ_ALL, HDF5.API.H5F_OBJ_FILE)

# classic RK4 step of `_spline_1d1v_rhs!` for the temporal convergence reference
function rk4_spline(model, A0::Matrix{T}, nsteps::Int, τ::T) where {T}
    A = copy(A0)
    k1, k2, k3, k4 = similar(A), similar(A), similar(A), similar(A)
    for _ in 1:nsteps
        _spline_1d1v_rhs!(k1, model, A)
        _spline_1d1v_rhs!(k2, model, A .+ (τ / 2) .* k1)
        _spline_1d1v_rhs!(k3, model, A .+ (τ / 2) .* k2)
        _spline_1d1v_rhs!(k4, model, A .+ τ .* k3)
        A .+= (τ / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end
    return A
end

# one spline parity step with explicit Euler in Stage 2 (control for energy conservation)
function explicit_euler_stage2_step(model, F0, fp, fm, τ)
    dist = model.distribution
    shift = _kinetic_shift(dist.vbasis, model.energy_gauge)
    f_rhs(A, h) = _tensor_mass_solve(dist.xquadrature, dist.vquadrature,
        _averaged_bracket(dist, model.work, h, A))
    g1 = F0 .+ fp
    fm1 = fm .+
          (τ / 2) .*
          f_rhs(g1, _hamiltonian_values(dist, _spline_potential(model, g1), true, shift))
    fp_new = fp .+
             τ .*
             f_rhs(fm1, _hamiltonian_values(dist, _spline_potential(model, g1), true, shift))
    g2 = F0 .+ fp_new
    fm_new = fm1 .+
             (τ / 2) .*
             f_rhs(g2, _hamiltonian_values(dist, _spline_potential(model, g2), true, shift))
    return fp_new, fm_new
end

@testset "matrix parity_split and parity_merge, $T, nv = $nv" for T in (Float64, Float32),
    nv in (32, 33)

    rng = Xoshiro(11)
    f = draw(rng, T, 16, nv)
    g = draw(rng, T, 16, nv)
    f0 = g ./ 2 .+ g[:, end:-1:1] ./ 2

    fp, fm = parity_split(f, f0)
    @test eltype(fp) === T && eltype(fm) === T
    @test size(fp) == size(fm) == size(f)
    @test fm[:, end:-1:1] == -fm
    @test fp[:, end:-1:1] == fp
    @test norm(fm) > 0 && norm(fp) > 0
    isodd(nv) && @test all(iszero, fm[:, (nv + 1) ÷ 2])

    merged = parity_merge(f0, fp, fm)
    @test eltype(merged) === T
    @test maximum(abs, merged .- f) ≤ 4 * eps(T) * maximum(abs, f)

    # overflow-safe halving at floatmax(T)
    fh = copy(f)
    fh[1, 3], fh[1, nv - 2] = floatmax(T), -floatmax(T)
    fh[2, 5], fh[2, nv - 4] = floatmax(T), floatmax(T)
    fph, fmh = parity_split(fh, f0)
    @test eltype(fph) === T && eltype(fmh) === T
    @test all(isfinite, fph) && all(isfinite, fmh)
    mh = parity_merge(f0, fph, fmh)
    @test eltype(mh) === T && all(isfinite, mh)
    @test maximum(abs, mh .- fh) ≤ 4 * eps(T) * maximum(abs, fh)
    @test maximum(abs, mh[3:16, :] .- fh[3:16, :]) ≤
          4 * eps(T) * maximum(abs, fh[3:16, :])

    # background of the other float type preserves eltype(f) in parity_split
    S = T === Float64 ? Float32 : Float64
    fp_s, fm_s = parity_split(f, S.(f0))
    @test eltype(fp_s) === T && eltype(fm_s) === T
    @test isapprox(parity_merge(T.(S.(f0)), fp_s, fm_s), f; rtol = 8 * eps(T))

    # wrong sizes throw DimensionMismatch
    split_guard = r"^DimensionMismatch: parity_split takes a matrix background of size\(f\)"
    @test_throws split_guard parity_split(f, zeros(T, 16, nv - 1))
    @test_throws split_guard parity_split(f, zeros(T, 15, nv))
    @test_throws split_guard parity_split(f, zeros(T, 1, nv))
    @test_throws split_guard parity_split(f, zeros(T, 16, 1))

    merge_guard = r"^DimensionMismatch: parity_merge takes a matrix background and two parts of one size"
    @test_throws merge_guard parity_merge(f0, fp[:, 1:(end - 1)], fm)
    @test_throws merge_guard parity_merge(f0, fp, fm[1:(end - 1), :])
    @test_throws merge_guard parity_merge(zeros(T, 16, nv - 1), fp, fm)
    @test_throws merge_guard parity_merge(zeros(T, 1, nv), fp, fm)

    # offset-indexed arrays are refused
    offset_guard = r"^ArgumentError: offset arrays are not supported"
    @test_throws offset_guard parity_split(OffsetArray(f, 0:15, 0:(nv - 1)), f0)
    @test_throws offset_guard parity_split(f, OffsetArray(f0, 0:15, 0:(nv - 1)))
    @test_throws offset_guard parity_merge(OffsetArray(f0, 0:15, 0:(nv - 1)), fp, fm)
end

@testset "construction: spline ParitySplitting guards and accepted edges, $T" for T in (
    Float64, Float32)
    model = spline_parity_model(T)
    A0 = copy(model.distribution.coefficients)
    nx, nv = size(A0)
    f0_vec = vec(sum(A0 ./ (2 * nx) .+ A0[:, end:-1:1] ./ (2 * nx); dims = 1))
    rng = Xoshiro(12)
    B = draw(rng, T, nx, nv)
    f0_mat = B ./ 2 .+ B[:, end:-1:1] ./ 2

    # accepted edges
    m_def = ParitySplitting(model, (0, 1), 0.1)
    @test m_def isa VlasovMethods.VlasovMethod
    @test m_def.tstep === T(0.1) && m_def.tspan === (T(0), T(1))
    @test m_def.tol === 4096 * eps(T)
    @test m_def.work isa VlasovMethods._SplineParityFixedPoint
    @test m_def.background isa Vector{T} && m_def.background == reverse(m_def.background)

    m_gmres = ParitySplitting(model, (0, 1), 0.1; stage2_solver = :gmres)
    @test m_gmres.tol === 64 * eps(T) && m_gmres.work isa VlasovMethods._SplineParityGMRES

    m_vec = ParitySplitting(model, (0, 1), 0.1; background = f0_vec)
    @test m_vec.background isa Vector{T} && m_vec.background == reverse(m_vec.background)
    # negative even vector background (checks abs in evenness bound)
    m_neg_vec = ParitySplitting(model, (0, 1), 0.1; background = -abs.(f0_vec))
    @test m_neg_vec.background == reverse(m_neg_vec.background)

    m_mat = ParitySplitting(model, (0, 1), 0.1; background = f0_mat)
    @test m_mat.background isa Matrix{T} &&
          m_mat.background == m_mat.background[:, end:-1:1]
    # negative even matrix background
    m_neg_mat = ParitySplitting(model, (0, 1), 0.1; background = -abs.(f0_mat))
    @test m_neg_mat.background == m_neg_mat.background[:, end:-1:1]

    # 2 eps off mirror is accepted and stored bit-for-bit v-even
    jmax = argmax(abs.(f0_vec))
    b_vec = copy(f0_vec)
    b_vec[jmax] *= one(T) + 2 * eps(T)
    @test b_vec != reverse(b_vec)
    f0_v_stored = ParitySplitting(model, (0, 1), 0.1; background = b_vec).background
    @test eltype(f0_v_stored) === T && f0_v_stored == reverse(f0_v_stored)

    imax = argmax(abs.(f0_mat))
    b_mat = copy(f0_mat)
    b_mat[imax] *= one(T) + 2 * eps(T)
    @test b_mat != b_mat[:, end:-1:1]
    f0_m_stored = ParitySplitting(model, (0, 1), 0.1; background = b_mat).background
    @test eltype(f0_m_stored) === T && f0_m_stored == f0_m_stored[:, end:-1:1]

    # zero, floatmax, tol = 0, max_iterations = 0, equal tspan, odd nv = 33, shifted gauge, Float64 bg
    @test ParitySplitting(model, (0, 1), 0.1; background = zeros(T, nv)).background ==
          zeros(T, nv)
    @test ParitySplitting(model, (0, 1), 0.1; background = zeros(T, nx, nv)).background ==
          zeros(T, nx, nv)
    @test all(isfinite,
        ParitySplitting(model, (0, 1), 0.1; background = fill(floatmax(T), nv)).background)
    @test all(isfinite,
        ParitySplitting(model, (0, 1), 0.1;
            background = fill(floatmax(T), nx, nv)).background)
    @test ParitySplitting(model, (0, 1), 0.1; tol = 0).tol === zero(T)
    @test ParitySplitting(model, (0, 1), 0.1; max_iterations = 0).max_iterations === 0
    @test ParitySplitting(
        model, (0, 1), 0.1; max_iterations = typemax(Int32)).max_iterations ===
          Int(typemax(Int32))
    @test ParitySplitting(model, (0, 1), 0.1; max_iterations = Int32(5)).max_iterations ===
          5
    @test ParitySplitting(model, (1, 1), 0.1).tspan === (T(1), T(1))
    @test ParitySplitting(spline_parity_model(T; ncv = 30), (0, 1), 0.1) isa ParitySplitting
    @test ParitySplitting(
        spline_parity_model(T; energy_gauge = ShiftedKineticEnergy()), (0, 1), 0.1) isa
          ParitySplitting
    @test ParitySplitting(model, (0, 1), 0.1; background = Float64.(f0_vec)).background isa
          Vector{T}
    @test ParitySplitting(model, (0, 1), 0.1; background = Float64.(f0_mat)).background isa
          Matrix{T}

    # refused: stage2_solver
    @test_throws r"^ArgumentError: stage2_solver of ParitySplitting must be :fixedpoint or :gmres; got " ParitySplitting(
        model, (0, 1), 0.1; stage2_solver = :picard)

    # refused: non-clamped, nonuniform, or asymmetric velocity basis
    xb, vb = parity_bases(T, 16, 29, 7.5)
    vb_rec = RecombinedBSplineBasis(vb, Free(), Free())
    m_rec = VlasovPoisson(TensorSplineDistribution(xb, vb_rec, state_FA(T)), Potential(xb))
    @test_throws r"^ArgumentError: spline ParitySplitting needs the clamped Free\(\) velocity basis" ParitySplitting(
        m_rec, (0, 1), 0.1)

    vb_gr = BSplineBasis(GradedMesh(12, -T(7.5) .. T(7.5)), 3, Free())
    m_gr = VlasovPoisson(TensorSplineDistribution(xb, vb_gr, state_FA(T)), Potential(xb))
    @test_throws r"^ArgumentError: spline ParitySplitting needs a uniform velocity mesh on a symmetric interval" ParitySplitting(
        m_gr, (0, 1), 0.1)

    vb_gen = BSplineBasis(GeneralMesh(T[-7.5, -3.0, 0.0, 3.0, 7.5]), 3, Free())
    m_gen = VlasovPoisson(TensorSplineDistribution(xb, vb_gen, state_FA(T)), Potential(xb))
    @test_throws r"^ArgumentError: spline ParitySplitting needs a uniform velocity mesh on a symmetric interval" ParitySplitting(
        m_gen, (0, 1), 0.1)

    vb_asym = BSplineBasis(UniformMesh(29, -T(6.0) .. T(5.9)), 3, Free())
    m_asym = VlasovPoisson(TensorSplineDistribution(xb, vb_asym, state_FA(T)), Potential(xb))
    @test_throws r"^ArgumentError: spline ParitySplitting needs a uniform velocity mesh on a symmetric interval" ParitySplitting(
        m_asym, (0, 1), 0.1)

    # refused: non-finite coefficients or background (including Float64 1e39 into Float32)
    for bad in (T(NaN), T(Inf))
        m_bad = spline_parity_model(T)
        m_bad.distribution.coefficients[2, 3] = bad
        @test_throws r"^ArgumentError: .*must be finite" ParitySplitting(m_bad, (0, 1), 0.1)
    end
    for bad in (T(NaN), T(Inf))
        bv = copy(f0_vec)
        bv[4] = bad
        @test_throws r"^ArgumentError: .*must be finite" ParitySplitting(
            model, (0, 1), 0.1; background = bv)
        bm = copy(f0_mat)
        bm[2, 4] = bad
        @test_throws r"^ArgumentError: .*must be finite" ParitySplitting(
            model, (0, 1), 0.1; background = bm)
    end
    if T === Float32
        @test_throws r"^ArgumentError: .*must be finite" ParitySplitting(
            model, (0, 1), 0.1; background = fill(1e39, nv))
        @test_throws r"^ArgumentError: .*must be finite" ParitySplitting(
            model, (0, 1), 0.1; background = fill(1e39, nx, nv))
    end

    # refused: non-even vector or matrix background (100 eps off mirror)
    bv_odd = copy(f0_vec)
    bv_odd[jmax] *= one(T) + 100 * eps(T)
    @test_throws r"^ArgumentError: .*not even in v" ParitySplitting(
        model, (0, 1), 0.1; background = bv_odd)

    bm_odd = copy(f0_mat)
    bm_odd[imax] *= one(T) + 100 * eps(T)
    @test_throws r"^ArgumentError: .*not even in v" ParitySplitting(
        model, (0, 1), 0.1; background = bm_odd)

    # refused: wrong-size vector or matrix background
    vec_dim_guard = r"^DimensionMismatch: the background of spline ParitySplitting takes nv = "
    mat_dim_guard = r"^DimensionMismatch: the matrix background of spline ParitySplitting takes size "
    @test_throws vec_dim_guard ParitySplitting(
        model, (0, 1), 0.1; background = f0_vec[1:(end - 1)])
    @test_throws vec_dim_guard ParitySplitting(
        model, (0, 1), 0.1; background = zeros(T, nv + 1))
    @test_throws mat_dim_guard ParitySplitting(
        model, (0, 1), 0.1; background = zeros(T, nx, nv - 1))
    @test_throws mat_dim_guard ParitySplitting(
        model, (0, 1), 0.1; background = zeros(T, nx - 1, nv))
    @test_throws mat_dim_guard ParitySplitting(
        model, (0, 1), 0.1; background = zeros(T, 1, nv))

    # refused: unsupported background type
    @test_throws r"^ArgumentError: the background of spline ParitySplitting" ParitySplitting(
        model, (0, 1), 0.1; background = 1)
    @test_throws r"^ArgumentError: the background of spline ParitySplitting" ParitySplitting(
        model, (0, 1), 0.1; background = "bad")

    # refused: tstep, tspan, tol, max_iterations, TimeSeries overflow
    tsteps_bad = T === Float32 ? (-0.1, 0, NaN, Inf, -Inf, 1e39, true, false) :
                 (-0.1, 0, NaN, Inf, -Inf, true, false)
    for τ in tsteps_bad
        @test_throws r"^ArgumentError: the step tstep is not finite and positive" ParitySplitting(
            model, (0, 1), τ)
    end
    tspans_bad = T === Float32 ?
                 ((0, NaN), (Inf, 1), (-Inf, 1), (0, 1e39), (), (0,), (0, 1, 2), ("a", 1),
        (0, "b"), (false, true), (0, true), (false, 1)) :
                 ((0, NaN), (Inf, 1), (-Inf, 1), (), (0,), (0, 1, 2), ("a", 1), (0, "b"),
        (false, true), (0, true), (false, 1))
    for ts in tspans_bad
        @test_throws r"^ArgumentError: the time span tspan is not two finite times" ParitySplitting(
            model, ts, 0.1)
    end
    @test_throws r"^ArgumentError: the time span tspan does not point forward" ParitySplitting(
        model, (1, 0), 0.1)
    @test_throws r"^InexactError:" ParitySplitting(model, (0, 1), floatmin(T))

    tols_bad = T === Float32 ? (-eps(T), NaN, Inf, -Inf, 1e39, true, false) :
               (-eps(T), NaN, Inf, -Inf, true, false)
    for tol in tols_bad
        @test_throws r"^ArgumentError: the tolerance tol is not finite and non-negative" ParitySplitting(
            model, (0, 1), 0.1; tol)
    end
    for max_iterations in (-1, Int(typemax(Int32)) + 1, true, false)
        @test_throws r"^ArgumentError: max_iterations is not between 0 and typemax\(Int32\)" ParitySplitting(
            model, (0, 1), 0.1; max_iterations)
    end
end

@testset "400-step energy conservation and Euler control, $T" for T in (Float64, Float32)
    ebound = T === Float64 ? 1e-12 : 1e-4
    for (nv, ncv) in ((32, 29), (33, 30))
        # UnshiftedKineticEnergy, 400 steps of τ = 1e-3
        m_u = spline_parity_model(T; ncv, energy_gauge = UnshiftedKineticEnergy())
        A0 = copy(m_u.distribution.coefficients)
        H0 = _spline_energy(m_u, A0)
        z_u, t_u, _ = run_file(ParitySplitting(m_u, (zero(T), T(0.4)), T(1e-3)))
        @test eltype(z_u) === T && eltype(t_u) === T
        @test size(z_u) == (16 * nv, 401)
        @test maximum(abs, z_u[:, end] .- z_u[:, 1]) > 1000 * eps(T) * maximum(abs, z_u)
        du = maximum(
            n -> abs(_spline_energy(m_u, reshape(z_u[:, n], 16, nv)) - H0) / abs(H0),
            axes(z_u, 2))
        @test du ≤ ebound

        # ShiftedKineticEnergy, 400 steps of τ = 0.025
        m_s = spline_parity_model(T; ncv, energy_gauge = ShiftedKineticEnergy())
        H̃0 = _spline_energy(m_s, A0)
        z_s, t_s, _ = run_file(ParitySplitting(m_s, (zero(T), T(10.0)), T(0.025)))
        @test eltype(z_s) === T && eltype(t_s) === T
        @test size(z_s) == (16 * nv, 401)
        @test maximum(abs, z_s[:, end] .- z_s[:, 1]) > 1000 * eps(T) * maximum(abs, z_s)
        ds = maximum(
            n -> abs(_spline_energy(m_s, reshape(z_s[:, n], 16, nv)) - H̃0) / abs(H̃0),
            axes(z_s, 2))
        @test ds ≤ ebound
    end

    # explicit-Euler Stage 2 control drifts by at least 1e-6 over 40 shifted steps on A
    m_ctrl = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    A0 = copy(m_ctrl.distribution.coefficients)
    f0_vec = vec(sum(A0 ./ 32 .+ A0[:, end:-1:1] ./ 32; dims = 1))
    F0 = repeat(permutedims(f0_vec), 16, 1)
    fp, fm = parity_split(A0, F0)
    H̃0 = _spline_energy(m_ctrl, A0)
    d_euler = zero(T)
    for _ in 1:40
        fp, fm = explicit_euler_stage2_step(m_ctrl, F0, fp, fm, T(0.025))
        d_euler = max(d_euler, abs(_spline_energy(m_ctrl, F0 .+ fp .+ fm) - H̃0) / abs(H̃0))
    end
    @test d_euler ≥ T(1e-6)
end

@testset "matrix-background invariance, reversibility, stationary and small scale, $T" for T in (
    Float64, Float32)
    ebound = T === Float64 ? 1e-12 : 1e-4

    # matrix-background invariance over 10 shifted steps
    m1 = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    m2 = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    A0 = copy(m1.distribution.coefficients)
    nx, nv = size(A0)
    f0_vec = vec(sum(A0 ./ (2 * nx) .+ A0[:, end:-1:1] ./ (2 * nx); dims = 1))
    B = draw(Xoshiro(77), T, nx, nv)
    f0_mat = repeat(permutedims(f0_vec), nx, 1) .+
             T(0.05) .* (B ./ 2 .+ B[:, end:-1:1] ./ 2)
    z1, _, _ = run_file(ParitySplitting(m1, (zero(T), T(0.25)), T(0.025);
        background = f0_vec))
    z2, _, _ = run_file(ParitySplitting(m2, (zero(T), T(0.25)), T(0.025);
        background = f0_mat))
    @test eltype(z1) === T && eltype(z2) === T
    @test norm(z1[:, end] .- z1[:, 1]) > 1000 * eps(T) * norm(z1[:, 1])
    @test norm(z1 .- z2) ≤ 64 * eps(T) * norm(z1)

    # R_v-reversibility and ±τ-reversibility, beside a Lie control
    m_rev = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    meth_rev = ParitySplitting(m_rev, (zero(T), T(0.025)), T(0.025))
    F0 = repeat(permutedims(meth_rev.background), nx, 1)
    fp0, fm0 = parity_split(A0, F0)
    fp1, fm1 = VlasovMethods._spline_parity_step(meth_rev, F0, fp0, fm0, T(0.025))
    @test eltype(fp1) === T && eltype(fm1) === T
    # R_v-reversibility: reflect (fp1, fm1) -> (fp1, -fm1), step +τ, reflect back
    fpR, fmR = VlasovMethods._spline_parity_step(meth_rev, F0, fp1, -fm1, T(0.025))
    @test norm((F0 .+ fpR .- fmR) .- A0) ≤ 64 * eps(T) * norm(A0)
    # ±τ-reversibility: step -τ from (fp1, fm1)
    fpB, fmB = VlasovMethods._spline_parity_step(meth_rev, F0, fp1, fm1, -T(0.025))
    @test norm((F0 .+ fpB .+ fmB) .- A0) ≤ 64 * eps(T) * norm(A0)

    # Lie control (Stage 1 of τ + Stage 2 of τ, no Stage 3) misses R_v-reversibility by ≥ 1e-5
    fm_lie1 = VlasovMethods._spline_parity_fminus_step(meth_rev, F0, fp0, fm0, T(0.05))
    fp_lie1 = VlasovMethods._spline_parity_fplus_step(meth_rev, F0, fp0, fm_lie1, T(0.025))
    fm_lie2 = VlasovMethods._spline_parity_fminus_step(
        meth_rev, F0, fp_lie1, -fm_lie1, T(0.05))
    fp_lie2 = VlasovMethods._spline_parity_fplus_step(
        meth_rev, F0, fp_lie1, fm_lie2, T(0.025))
    @test norm((F0 .+ fp_lie2 .- fm_lie2) .- A0) / norm(A0) ≥ T(1e-5)

    # homogeneous Maxwellian stays stationary over 10 shifted steps
    hom_f = (x, v) -> exp(-v^2 / 2) / sqrt(T(2π))
    m_hom = spline_parity_model(T; f = hom_f, energy_gauge = ShiftedKineticEnergy())
    A_hom = copy(m_hom.distribution.coefficients)
    z_hom, _, _ = run_file(ParitySplitting(m_hom, (zero(T), T(0.25)), T(0.025)))
    @test eltype(z_hom) === T
    @test norm(z_hom[:, end] .- vec(A_hom)) ≤ 64 * eps(T) * norm(A_hom)

    # small scale 1e-4 * F_A keeps H̃ over 40 shifted steps
    small_f = (x, v) -> T(1e-4) * state_FA(T)(x, v)
    m_sm = spline_parity_model(T; f = small_f, energy_gauge = ShiftedKineticEnergy())
    A_sm = copy(m_sm.distribution.coefficients)
    H̃_sm0 = _spline_energy(m_sm, A_sm)
    z_sm, _, _ = run_file(ParitySplitting(m_sm, (zero(T), T(1.0)), T(0.025)))
    @test eltype(z_sm) === T
    @test norm(z_sm[:, end] .- z_sm[:, 1]) > 1000 * eps(T) * norm(z_sm[:, 1])
    d_sm = maximum(
        n -> abs(_spline_energy(m_sm, reshape(z_sm[:, n], nx, nv)) - H̃_sm0) / abs(H̃_sm0),
        axes(z_sm, 2))
    @test d_sm ≤ ebound
end

@testset "Stage 2 JVP, fixedpoint vs gmres, refusal and convergence, $T" for T in (
    Float64, Float32)

    # affine JVP exactness on A (seed 13)
    mA = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    τ = T(0.025)
    methA = ParitySplitting(mA, (zero(T), τ), τ; stage2_solver = :gmres)
    nx, nv = size(methA.initial)
    F0 = repeat(permutedims(methA.background), nx, 1)
    fp, fm = parity_split(methA.initial, F0)
    fm1 = VlasovMethods._spline_parity_fminus_step(methA, F0, fp, fm, τ)
    rng = Xoshiro(13)
    y = draw(rng, T, nx * nv)
    w = draw(rng, T, nx * nv)
    F(v) = VlasovMethods._spline_parity_fplus_residual!(
        similar(v), v, methA, F0, fp, fm1, τ)
    Jw = VlasovMethods._spline_parity_fplus_jvp!(similar(w), w, methA, fm1, τ)
    @test eltype(Jw) === T && eltype(F(y)) === T
    @test norm(Jw .- w) > T(1e-4) * norm(w)
    @test norm(Jw .- (F(y .+ w) .- F(y))) ≤ 16 * eps(T) * (norm(F(y .+ w)) + norm(F(y)))

    # A3 ([-3, 3]) at τ = 1e-2: :fixedpoint and :gmres agree
    mA3_fp = spline_parity_model(T; V = 3.0, energy_gauge = ShiftedKineticEnergy())
    mA3_gm = spline_parity_model(T; V = 3.0, energy_gauge = ShiftedKineticEnergy())
    A3_0 = copy(mA3_fp.distribution.coefficients)
    z_fp, _, _ = run_file(ParitySplitting(
        mA3_fp, (zero(T), T(1e-2)), T(1e-2); stage2_solver = :fixedpoint))
    z_gm, _, _ = run_file(ParitySplitting(
        mA3_gm, (zero(T), T(1e-2)), T(1e-2); stage2_solver = :gmres))
    @test eltype(z_fp) === T && eltype(z_gm) === T
    inc_gm = norm(z_gm[:, end] .- vec(A3_0))
    @test inc_gm > 1000 * eps(T) * norm(A3_0)
    @test norm(z_fp[:, end] .- z_gm[:, end]) / inc_gm ≤ (T === Float64 ? 1e-10 : 1e-2)

    # A3 with ped_odd at τ = 0.2: :fixedpoint refuses, :gmres converges
    m_ped_fp = spline_parity_model(
        T; V = 3.0, f = state_ped_odd(T), energy_gauge = ShiftedKineticEnergy())
    A_ped0 = copy(m_ped_fp.distribution.coefficients)
    meth_ped_fp = ParitySplitting(m_ped_fp, (zero(T), T(0.2)), T(0.2);
        stage2_solver = :fixedpoint, max_iterations = 10)
    mktempdir() do dir
        file = joinpath(dir, "ped_fp.h5")
        GC.enable(false)
        before = open_hdf5_files()
        e = try
            thrown(() -> run!(meth_ped_fp, file))
        finally
            after_close = open_hdf5_files()
            GC.enable(true)
            @test after_close == before
        end
        @test e isa ErrorException
        @test occursin(
            r"^the f⁺ midpoint solve of spline ParitySplitting did not converge in 10 iterations: ‖r‖/‖y − f⁺‖ = ",
            e.msg)
    end
    @test m_ped_fp.distribution.coefficients == A_ped0

    m_ped_gm = spline_parity_model(
        T; V = 3.0, f = state_ped_odd(T), energy_gauge = ShiftedKineticEnergy())
    H̃_ped0 = _spline_energy(m_ped_gm, A_ped0)
    z_ped_gm, t_ped_gm, dist_ped_gm = run_file(ParitySplitting(
        m_ped_gm, (zero(T), T(0.2)), T(0.2); stage2_solver = :gmres))
    @test eltype(z_ped_gm) === T && eltype(t_ped_gm) === T
    @test norm(z_ped_gm[:, end] .- vec(A_ped0)) > 1000 * eps(T) * norm(A_ped0)
    H̃_ped1 = _spline_energy(m_ped_gm, dist_ped_gm.coefficients)
    @test abs(H̃_ped1 - H̃_ped0) ≤ 64 * eps(T) * abs(H̃_ped0)

    # :gmres MAXITERS refusal at max_iterations = 0 and at tol = 0, max_iterations = 5
    for (kw_tol, kw_max) in ((64 * eps(T), 0), (zero(T), 5))
        m_fail = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
        A_start = copy(m_fail.distribution.coefficients)
        meth_fail = ParitySplitting(m_fail, (zero(T), T(0.025)), T(0.025);
            stage2_solver = :gmres, tol = kw_tol, max_iterations = kw_max)
        mktempdir() do dir
            file = joinpath(dir, "gmres_fail.h5")
            GC.enable(false)
            before = open_hdf5_files()
            e = try
                thrown(() -> run!(meth_fail, file))
            finally
                after_close = open_hdf5_files()
                GC.enable(true)
                @test after_close == before
            end
            @test e isa ErrorException
            @test occursin("MAXITERS", e.msg) && occursin("‖F‖", e.msg) &&
                  occursin("iterations", e.msg)
        end
        @test m_fail.distribution.coefficients == A_start
    end

    # :fixedpoint refusal at max_iterations = 0 and max_iterations = 1
    for kw_max in (0, 1)
        m_fp0 = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
        A_start = copy(m_fp0.distribution.coefficients)
        meth_fp0 = ParitySplitting(m_fp0, (zero(T), T(0.025)), T(0.025);
            stage2_solver = :fixedpoint, max_iterations = kw_max)
        e = mktempdir(dir -> thrown(() -> run!(meth_fp0, joinpath(dir, "fp0.h5"))))
        @test e isa ErrorException
        @test occursin(
            Regex("^the f⁺ midpoint solve of spline ParitySplitting did not converge in $kw_max iterations: ‖r‖/‖y − f⁺‖ = "),
            e.msg)
        @test m_fp0.distribution.coefficients == A_start
    end

    # :fixedpoint refusal of a non-finite Stage 2 iterate: the state scaled by 16 sqrt(floatmax)
    # is finite, and its midpoint field overflows
    amp = 16 * sqrt(floatmax(T))
    m_big = spline_parity_model(T; f = (x, v) -> amp * state_FA(T)(x, v))
    A_big = copy(m_big.distribution.coefficients)
    @test all(isfinite, A_big)
    meth_big = ParitySplitting(m_big, (zero(T), T(0.025)), T(0.025); stage2_solver = :fixedpoint)
    e = mktempdir(dir -> thrown(() -> run!(meth_big, joinpath(dir, "big.h5"))))
    @test e isa ErrorException
    @test occursin(
        r"^the f⁺ midpoint solve of spline ParitySplitting reached a non-finite iterate$",
        e.msg)
    @test m_big.distribution.coefficients == A_big

    # tolerance reaches the :gmres solve
    m_tight = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    m_loose = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    z_tight, _, _ = run_file(ParitySplitting(
        m_tight, (zero(T), T(0.25)), T(0.025); stage2_solver = :gmres))
    z_loose, _, _ = run_file(ParitySplitting(
        m_loose, (zero(T), T(0.25)), T(0.025); stage2_solver = :gmres, tol = one(T)))
    @test norm(z_tight .- z_loose) > 1000 * eps(T) * norm(z_tight)
end

@testset "shared _parity_midpoint: max_iterations = 0, 1 and non-finite / overflow policies, $T" for T in (
    Float64, Float32)
    y₀ = T[1 -2; 3 -4]
    τ = T(0.5)
    tol = 4096 * eps(T)
    abs_floor = 4 * eps(T) * norm(y₀)
    subject = "the f⁺ midpoint solve of spline ParitySplitting"
    origin_label = "f⁺"

    # max_iterations == 0: stationary start returns a copy (also at abs_floor == 0); non-zero
    # residual throws; non-finite returns
    y_zero = VlasovMethods._parity_midpoint(
        z -> zeros(T, size(z)), y₀, τ; tol, max_iterations = 0, abs_floor = zero(T),
        subject, origin_label)
    @test eltype(y_zero) === T && y_zero == y₀ && y_zero !== y₀
    e0 = thrown(() -> VlasovMethods._parity_midpoint(
        z -> ones(T, size(z)), y₀, τ; tol, max_iterations = 0, abs_floor, subject,
        origin_label))
    @test e0 isa ErrorException && occursin(
        r"^the f⁺ midpoint solve of spline ParitySplitting did not converge in 0 iterations: ‖r‖/‖y − f⁺‖ = Inf$",
        e0.msg)
    y_zero_nan = VlasovMethods._parity_midpoint(
        z -> fill(T(NaN), size(z)), y₀, τ; tol, max_iterations = 0, abs_floor, subject,
        origin_label)
    @test eltype(y_zero_nan) === T && any(isnan, y_zero_nan)

    # max_iterations == 1: constant map converges in 1 step; weak contraction converges at y₁ != y₂
    # and returns y₁; stronger linear map throws; non-finite returns
    c = T[2 -1; 0.5 1.5]
    y_one = VlasovMethods._parity_midpoint(
        z -> c, y₀, τ; tol, max_iterations = 1, abs_floor, subject, origin_label)
    @test eltype(y_one) === T && y_one == y₀ .+ τ .* c
    R_weak = z -> c .+ (T(100) * eps(T)) .* (z .- y₀)
    y1_weak = y₀ .+ τ .* R_weak(y₀)
    y2_weak = y₀ .+ τ .* R_weak((y₀ .+ y1_weak) ./ 2)
    @test y1_weak != y2_weak
    y_one_weak = VlasovMethods._parity_midpoint(
        R_weak, y₀, τ; tol, max_iterations = 1, abs_floor, subject, origin_label)
    @test eltype(y_one_weak) === T && y_one_weak == y1_weak
    e1 = thrown(() -> VlasovMethods._parity_midpoint(
        z -> c .+ T(0.5) .* z, y₀, τ; tol, max_iterations = 1, abs_floor, subject,
        origin_label))
    @test e1 isa ErrorException && occursin(
        r"^the f⁺ midpoint solve of spline ParitySplitting did not converge in 1 iterations: ‖r‖/‖y − f⁺‖ = ",
        e1.msg)
    n1 = Ref(0)
    y_one_inf = VlasovMethods._parity_midpoint(
        z -> (n1[] += 1; n1[] == 2 ? fill(T(Inf), size(z)) : c),
        y₀, τ; tol, max_iterations = 1, abs_floor, subject, origin_label)
    @test n1[] == 2 && eltype(y_one_inf) === T && !all(isfinite, y_one_inf)

    # max_iterations == 10 with origin_label = "f⁺": non-finite returns, finite difference overflow throws
    n_nan = Ref(0)
    y_nan = VlasovMethods._parity_midpoint(
        z -> (n_nan[] += 1; n_nan[] == 3 ? fill(T(NaN), size(z)) : c .+ T(0.1) .* z),
        y₀, τ; tol, max_iterations = 10, abs_floor, subject, origin_label)
    @test n_nan[] == 3 && eltype(y_nan) === T && any(isnan, y_nan)

    n_ov = Ref(0)
    bigval = floatmax(T) / 2
    R_ov = z -> (
        n_ov[] += 1; isodd(n_ov[]) ? fill(bigval, size(z)) : fill(-bigval, size(z)))
    e_ov = thrown(() -> VlasovMethods._parity_midpoint(
        R_ov, zeros(T, 4, 2), one(T); tol, max_iterations = 10, abs_floor = zero(T), subject,
        origin_label))
    @test e_ov isa ErrorException && occursin(
        r"^the f⁺ midpoint solve of spline ParitySplitting did not converge in 10 iterations: ‖r‖/‖y − f⁺‖ = Inf$",
        e_ov.msg)

    # two-array _parity_roundoff_floor stays finite when finite F0 and fp overflow F0 .+ fp
    F0_hi = fill(T(0.6) * floatmax(T), 2, 2)
    fp_hi = fill(T(0.6) * floatmax(T), 2, 2)
    s_hi = ldexp(one(T), exponent(T(0.6) * floatmax(T)))
    @test !all(isfinite, F0_hi .+ fp_hi)
    fl_hi = VlasovMethods._parity_roundoff_floor(T, F0_hi, fp_hi)
    @test fl_hi isa T && isfinite(fl_hi) && fl_hi > zero(T)
    @test isapprox(
        fl_hi, (4 * eps(T) * s_hi) * norm(F0_hi ./ s_hi .+ fp_hi ./ s_hi); rtol = 8 *
                                                                                  eps(T))

    # spline ParitySplitting with max_iterations = 0 and 1 succeeds on the stationary Maxwellian
    hom_f = (x, v) -> exp(-v^2 / 2) / sqrt(T(2π))
    for kw_max in (0, 1)
        m_hom = spline_parity_model(T; f = hom_f, energy_gauge = ShiftedKineticEnergy())
        A_hom = copy(m_hom.distribution.coefficients)
        z_hom, _, _ = run_file(ParitySplitting(
            m_hom, (zero(T), T(0.05)), T(0.025); stage2_solver = :fixedpoint,
            max_iterations = kw_max))
        @test eltype(z_hom) === T
        @test norm(z_hom[:, end] .- vec(A_hom)) ≤ 64 * eps(T) * norm(A_hom)
    end
end

@testset "the fixed-point midpoint of spline ParitySplitting against the reference, $T" for T in (
    Float64, Float32)
    # On the odd pedestal of [-3, 3] each midpoint iterates more than twice, so the iterates and
    # the midpoint pass through the arrays of the call many times. The reference makes new arrays
    # for each (`test/helpers/reference_lowrank_path.jl`).
    model() = spline_parity_model(T; V = 3.0, f = state_ped_odd(T))
    method() = ParitySplitting(model(), (zero(T), T(0.03)), T(0.01);
        stage2_solver = :fixedpoint)
    z, _, _ = run_file(method())
    calls = REFERENCE_CALLS[:parity_midpoint]
    z_ref, _, _ = with_reference_path(() -> run_file(method()))
    @test REFERENCE_CALLS[:parity_midpoint] - calls == 3
    @test eltype(z) === T && all(isfinite, z)
    @test z[:, end] != z[:, 1]
    @test agree(z, z_ref)
end

@testset ":gmres on an odd-dominated state, ε = $ε, $T" for T in (Float64, Float32),
    ε in (0, 1e-6)
    # The even part of (1 + 0.2 cos(x/2)) e^{-v²/2} (v + ε) is zero or small against its odd part.
    # For ε = 0 the coefficients are antisymmetrised and the background is zero, so
    # F0 + f⁺ == 0. A residual bound in ‖F0 + f⁺‖₂ alone is below the round-off of the residual
    # and throws on step 1 (for ε = 1e-6 in Float32 it is met); the bound in the norm of the
    # whole state is met. The energy is kept to 40 steps of the bound 64 eps(T) of the solve,
    # against E = |H(|A₀|)|.
    m = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy(),
        f = (x, v) -> (one(T) + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) * (v + T(ε)))
    A = m.distribution.coefficients
    nx, nv = size(A)
    ε == 0 && (A .= A ./ 2 .- A[:, end:-1:1] ./ 2)
    A0 = copy(A)
    background = ε == 0 ? zeros(T, nv) : nothing
    z, _, _ = run_file(ParitySplitting(
        m, (zero(T), one(T)), T(0.025); stage2_solver = :gmres, background))
    @test size(z) == (nx * nv, 41)
    @test eltype(z) == T
    E = abs(_spline_energy(m, abs.(A0)))
    H = [_spline_energy(m, reshape(z[:, n], nx, nv)) for n in axes(z, 2)]
    @test maximum(abs, H .- H[1]) ≤ 40 * 64 * eps(T) * E
    # f⁺ moves: the even part of the final coefficients is a fraction of the state
    Z = reshape(z[:, end], nx, nv)
    @test norm(Z ./ 2 .+ Z[:, end:-1:1] ./ 2) > 0.1 * norm(A0)
end

@testset "temporal order 2 and spatial order 4 (Float64)" begin
    # Float64 only: Float32 round-off floor (~1e-6) overlaps the fine-step and fine-mesh
    # truncation errors (~1.4e-5 and ~1.1e-5).
    T = Float64

    # Temporal order 2 against 200 RK4 steps of 1e-3 of shifted _spline_1d1v_rhs!
    m_ref = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    A0 = copy(m_ref.distribution.coefficients)
    A_ref = rk4_spline(m_ref, A0, 200, 1e-3)
    ref_inc = norm(A_ref .- A0)
    τs = [0.04, 0.02, 0.01]
    errs_t = map(τs) do τ
        m = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
        _, _, dist = run_file(ParitySplitting(m, (0.0, 0.2), τ))
        norm(dist.coefficients .- A_ref) / ref_inc
    end
    lx, ly = log.(τs), log.(errs_t)
    mx, my = sum(lx) / length(lx), sum(ly) / length(ly)
    slope = sum((lx .- mx) .* (ly .- my)) / sum((lx .- mx) .^ 2)
    @test 1.8 ≤ slope ≤ 2.2

    # Spatial order 4 on (8, 13), (16, 29), (32, 61) against (64, 125) on common 64 × 65 grid
    xs = range(0.0, 4π; length = 65)[1:64]
    vs = range(-7.5, 7.5; length = 65)
    eval_grid(dist) = [evaluate(dist, x, v) for x in xs, v in vs]

    m_fine = spline_parity_model(T; nx = 64, ncv = 125, energy_gauge = ShiftedKineticEnergy())
    _, _, dist_fine = run_file(ParitySplitting(m_fine, (0.0, 0.2), 2.5e-3))
    F_ref = eval_grid(dist_fine)
    errs_x = map(((8, 13), (16, 29), (32, 61))) do (nx, ncv)
        m = spline_parity_model(T; nx, ncv, energy_gauge = ShiftedKineticEnergy())
        _, _, dist = run_file(ParitySplitting(m, (0.0, 0.2), 2.5e-3))
        norm(eval_grid(dist) .- F_ref) / norm(F_ref)
    end
    @test log2(errs_x[1] / errs_x[2]) ≥ 3.5
    @test log2(errs_x[2] / errs_x[3]) ≥ 3.5
end

@testset "HDF5 run! layout and repeatability, $T" for T in (Float64, Float32)
    model = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    A0 = copy(model.distribution.coefficients)
    nx, nv = size(A0)
    method = ParitySplitting(model, (zero(T), T(0.5)), T(0.15))
    z1, t1, dist1 = run_file(method)
    @test size(z1) == (nx * nv, 4)
    @test eltype(z1) === T && eltype(t1) === T && eltype(dist1.coefficients) === T
    @test length(t1) == 4
    @test isapprox(t1, collect(zero(T):T(0.15):T(0.5)); rtol = 8 * eps(T))
    @test dist1 === model.distribution
    @test vec(dist1.coefficients) == z1[:, end]
    @test maximum(abs, z1[:, 1] .- vec(A0)) ≤ 4 * eps(T) * maximum(abs, A0)
    @test maximum(abs, z1[:, end] .- vec(A0)) > 1000 * eps(T) * maximum(abs, z1)

    # repeatability from the same method instance
    z2, t2, dist2 = run_file(method)
    @test dist2 === model.distribution
    @test t2 == t1
    @test maximum(abs, z1 .- z2) ≤ 8 * eps(T) * maximum(abs, z1)

    # matrix background run! repeatability and layout
    B = draw(Xoshiro(21), T, nx, nv)
    f0_mat = B ./ 2 .+ B[:, end:-1:1] ./ 2
    model_m = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    method_m = ParitySplitting(model_m, (zero(T), T(0.5)), T(0.15); background = f0_mat)
    zm1, tm1, dm1 = run_file(method_m)
    zm2, tm2, _ = run_file(method_m)
    @test size(zm1) == (nx * nv, 4) && eltype(zm1) === T && eltype(tm1) === T
    @test tm2 == tm1
    @test vec(dm1.coefficients) == zm1[:, end]
    @test maximum(abs, zm1 .- zm2) ≤ 8 * eps(T) * maximum(abs, zm1)

    # zero-step run (t₁ == t₀) writes one column and one time entry and updates coefficients
    model0 = spline_parity_model(T; energy_gauge = ShiftedKineticEnergy())
    A0_zero = copy(model0.distribution.coefficients)
    method0 = ParitySplitting(model0, (1.5, 1.5), 0.1)
    model0.distribution.coefficients .= zero(T)
    z0, t0, dist0 = run_file(method0)
    @test size(z0) == (nx * nv, 1)
    @test t0 == T[T(1.5)]
    @test eltype(z0) === T && eltype(t0) === T && eltype(dist0.coefficients) === T
    @test dist0 === model0.distribution
    @test vec(dist0.coefficients) == z0[:, 1]
    @test maximum(abs, z0[:, 1] .- vec(A0_zero)) ≤ 4 * eps(T) * maximum(abs, A0_zero)
end

# The step limit 2/ρ, with ρ the largest frequency of the field at a fixed Hamiltonian. The state
# is (1 + 0.5 cos(x/2)) exp(-v²/2)/√(2π) on 16 × 32 splines of [-6, 6].
@testset "unstable step, $T" for T in (Float64, Float32)
    f0(x, v) = (one(T) + T(0.5) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π))
    model(gauge) = spline_parity_model(T; V = 6, f = f0, energy_gauge = gauge)
    U, S = UnshiftedKineticEnergy(), ShiftedKineticEnergy()

    # the L² norm of a coefficient matrix by the mass matrices
    function l2(m, A)
        d = m.distribution
        Mx = VlasovMethods.mass_matrix(d.xquadrature)
        Mv = VlasovMethods.mass_matrix(d.vquadrature)
        return sqrt(sum(A .* (Mx * A * Mv)))
    end
    # 2/ρ at the state of the model and the mode of ρ, by 200 power steps from a random matrix
    function limit_and_mode(m)
        d = m.distribution
        hg = _hamiltonian_values(d, _spline_potential(m, d.coefficients), true,
            _kinetic_shift(d.vbasis, m.energy_gauge))
        F(A) = _tensor_mass_solve(d.xquadrature, d.vquadrature,
            _averaged_bracket(d, m.work, hg, A))
        f, ρ = draw(Xoshiro(31), T, size(d.coefficients)...), zero(T)
        for _ in 1:200
            f = F(f ./ l2(m, f))
            ρ = l2(m, f)
        end
        return 2 / ρ, f
    end
    # the growth, the step and the limit that the message of an unstable step names
    unstable = r"^the spline ParitySplitting is unstable.*?([0-9.e+-]+) times.*tstep = ([0-9.e+-]+).*2/ρ ≈ ([0-9.e+-]+)"
    run_error(m, τ, n; kwargs...) = thrown(
        () -> run_file(ParitySplitting(m, (zero(T), n * τ), τ; kwargs...)))

    # the estimate of ρ holds at a smooth state too, which has little of the mode of ρ
    for gauge in (U, S)
        m = model(gauge)
        limit, _ = limit_and_mode(m)
        ρ = VlasovMethods._spline_parity_frequency(m, m.distribution.coefficients)
        @test abs(2 / (ρ * limit) - 1) ≤ 0.01
    end

    # above the limit the run names the instability; the 19 steps at 1.5 × 2/ρ show the growth in
    # the last half step of f⁻ only
    for (gauge, factor, n, stage2_solver) in (
        (U, 5, 200, :fixedpoint), (S, 5, 200, :fixedpoint), (U, 5, 200, :gmres),
        (U, 20, 200, :fixedpoint), (U, 1.5, 19, :fixedpoint))
        m = model(gauge)
        A = copy(m.distribution.coefficients)
        limit, _ = limit_and_mode(m)
        τ = T(factor * limit)
        e = run_error(m, τ, n; stage2_solver)
        @test e isa ErrorException
        found = e isa ErrorException ? match(unstable, e.msg) : nothing
        @test found !== nothing
        found === nothing && continue
        growth, step, reported = parse.(T, found.captures)
        @test growth > T(1.01)
        @test step ≈ τ
        @test abs(reported / limit - 1) ≤ 0.15
        @test m.distribution.coefficients == A
    end

    # a step below the limit runs, also where the odd part of the mode of ρ raises the L² norm
    for gauge in (U, S), with_mode in (false, true)

        m = model(gauge)
        A = m.distribution.coefficients
        limit, mode = limit_and_mode(m)
        if with_mode
            odd = mode .- mode[:, end:-1:1]
            A .+= l2(m, A) / (2 * l2(m, odd)) .* odd
        end
        τ = T(0.9 * limit)
        z, _, _ = run_file(ParitySplitting(m, (zero(T), 100 * τ), τ))
        norms = [l2(m, reshape(c, 16, 32)) for c in eachcol(z)]
        growth = maximum(norms) / norms[1]
        @test with_mode ? 1.2 < growth < 1.5 : growth ≤ 1.01
    end

    # above the limit a run that shows no growth ends
    m = model(S)
    limit, _ = limit_and_mode(m)
    τ = T(1.5 * limit)
    z, _, _ = run_file(ParitySplitting(m, (zero(T), 10 * τ), τ))
    @test l2(m, reshape(z[:, end], 16, 32)) ≤ T(1.01) * l2(m, reshape(z[:, 1], 16, 32))

    # The check alone at the step 1, above the limit: a state plus `c` times an odd part of its
    # norm has the growth √(1 + c²). It is the same at the scales s and 1/s, whose squares
    # underflow and overflow, and a growth that overflows is no instability.
    s = T === Float64 ? T(1e-200) : T(1e-25)
    m = model(U)
    A = copy(m.distribution.coefficients)
    _, mode = limit_and_mode(m)
    odd = mode .- mode[:, end:-1:1]
    odd .*= l2(m, A) / l2(m, odd)
    for scale in (one(T), s, inv(s))
        m.distribution.coefficients .= scale .* A
        method = ParitySplitting(m, (zero(T), one(T)), one(T))
        F0 = repeat(permutedims(method.background), 16, 1)
        fp, _ = parity_split(method.initial, F0)
        check(a) = thrown(() -> VlasovMethods._check_spline_parity_growth(
            method, F0, fp, a .* odd, one(T)))
        @test check(T(0.1) * scale) === nothing
        e = check(2 * scale)
        found = e isa ErrorException ? match(unstable, e.msg) : nothing
        @test found !== nothing
        @test found !== nothing &&
              isapprox(parse(T, found[1]), sqrt(T(5)); rtol = 1024 * eps(T))
        scale == s && @test check(inv(s)) === nothing
    end

    # the zero state has no growth and runs at any step
    m = model(U)
    m.distribution.coefficients .= zero(T)
    z, _, _ = run_file(ParitySplitting(m, (zero(T), T(2)), one(T)))
    @test size(z, 2) == 3 && iszero(z)
end
