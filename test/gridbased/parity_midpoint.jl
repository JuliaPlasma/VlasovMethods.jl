import GeometricSolvers
import HDF5
using HDF5: h5open
using LinearAlgebra: dot, norm
using PoissonSolvers: FFTWBasis, Potential
using Random: Xoshiro
using Test
using VlasovMethods

include("../helpers/allocations.jl")

open_hdf5_files() = HDF5.API.h5f_get_obj_count(HDF5.API.H5F_OBJ_ALL, HDF5.API.H5F_OBJ_FILE)

# `make_grid_model` and `grid_midpoint_step_args`, shared with `grid_parity_allocations.jl`
include(joinpath(@__DIR__, "..", "..", "scripts", "grid_parity_common.jl"))

function grid_invariants(model, F)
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

@testset "Grid ParityMidpoint constructor validation ($T)" for T in (Float32, Float64)
    dist, model = make_grid_model(T)

    # accepted edges and stored field types
    pm = ParityMidpoint(model, (0, 1), 0.1)
    @test pm.tspan === (zero(T), one(T)) && pm.tstep === T(0.1)
    @test pm.tol === 64 * eps(T) && pm.max_iterations === 20
    @test ParityMidpoint(model, (1, 1), 0.1).tspan === (T(1), T(1))
    @test ParityMidpoint(model, (0, 1), 0.1; tol = 0).tol === zero(T)
    @test ParityMidpoint(model, (0, 1), 0.1; max_iterations = 0).max_iterations === 0
    @test ParityMidpoint(
        model, (0, 1), 0.1; max_iterations = typemax(Int32)).max_iterations ===
          Int(typemax(Int32))
    @test ParityMidpoint(model, (0, 1), 0.1; max_iterations = Int32(5)).max_iterations === 5

    tsteps_bad = T === Float32 ? (-0.1, 0, NaN, Inf, -Inf, 1e39, true, false) :
                 (-0.1, 0, NaN, Inf, -Inf, true, false)
    for τ in tsteps_bad
        @test_throws r"^ArgumentError: the step tstep is not finite and positive" ParityMidpoint(
            model, (0, 1), τ)
    end
    tspans_bad = T === Float32 ?
                 ((0, NaN), (Inf, 1), (-Inf, 1), (0, 1e39), (), (0,), (0, 1, 2), ("a", 1),
        (0, "b"), (false, true), (0, true), (false, 1)) :
                 ((0, NaN), (Inf, 1), (-Inf, 1), (), (0,), (0, 1, 2), ("a", 1), (0, "b"),
        (false, true), (0, true), (false, 1))
    for tspan in tspans_bad
        @test_throws r"^ArgumentError: the time span tspan is not two finite times" ParityMidpoint(
            model, tspan, 0.1)
    end
    @test_throws r"^ArgumentError: the time span tspan does not point forward" ParityMidpoint(
        model, (1, 0), 0.1)
    @test_throws r"^InexactError:" ParityMidpoint(model, (0, 1), floatmin(T))
    tols_bad = T === Float32 ? (-eps(T), NaN, Inf, -Inf, 1e39, true, false) :
               (-eps(T), NaN, Inf, -Inf, true, false)
    for tol in tols_bad
        @test_throws r"^ArgumentError: the tolerance tol is not finite and non-negative" ParityMidpoint(
            model, (0, 1), 0.1; tol)
    end
    for max_iterations in (-1, Int(typemax(Int32)) + 1, true, false)
        @test_throws r"^ArgumentError: max_iterations is not between 0 and typemax\(Int32\)" ParityMidpoint(
            model, (0, 1), 0.1; max_iterations)
    end

    asym = GridDistribution(copy(dist.values), (zero(T), T(4π)), (-T(5), T(6)))
    @test_throws r"^ArgumentError: the parity midpoint integrator needs a velocity grid symmetric" ParityMidpoint(
        VlasovPoisson(asym, Potential(FFTWBasis((zero(T), T(4π)), 12))), (0, 1), 0.1)

    bad_bg = collect(range(-one(T), one(T); length = 24))
    @test_throws r"^ArgumentError: the background f0 of the parity midpoint integrator is not even" ParityMidpoint(
        model, (0, 1), 0.1; background = bad_bg)
end

@testset "Grid ParityMidpoint residual and JVP on the step buffers ($T)" for T in (
    Float32, Float64)
    dist, model = make_grid_model(T)
    nx, nv = size(dist.values)
    n = nx * cld(nv, 2)
    τ = T(0.1)
    pm = ParityMidpoint(model, (zero(T), one(T)), τ)
    kinetic = repeat(collect(T, dist.v) .^ 2 ./ 2; inner = nx)
    F0 = vec(repeat(permutedims(pm.background), nx, 1))
    fp, fm = vec.(parity_split(pm.initial, pm.background))
    buffers = VlasovMethods._grid_parity_midpoint_buffers(pm)
    rng = Xoshiro(5)
    x = fp[1:n] .+ T(0.2) .* maximum(abs, fp) .* T.(randn(rng, n))
    w = T.(randn(rng, n))
    w .*= norm(x) / norm(w)
    r, Jw = Vector{T}(undef, n), Vector{T}(undef, n)
    @test min_allocated(VlasovMethods._grid_parity_midpoint_residual!,
        r, x, pm, kinetic, F0, fp, fm, τ, buffers) == 0
    # the second product at x reads g, h and m at x from the cache
    @test min_allocated(VlasovMethods._grid_parity_midpoint_jvp!,
        Jw, x, w, pm, kinetic, F0, fm, τ, buffers) == 0
    Jw_cached = copy(Jw)
    # a new iterate fills the cache again, without allocating, to the same derivative
    @test min_allocated(
        (Jw, x, w, pm, kinetic, F0, fm, τ, buffers) -> (
            buffers.x_c .= T(NaN);
            VlasovMethods._grid_parity_midpoint_jvp!(
                Jw, x, w, pm, kinetic, F0, fm, τ, buffers)),
        Jw, x, w, pm, kinetic, F0, fm, τ, buffers) == 0
    @test Jw == Jw_cached

    # The residual is a cubic polynomial in x, so the Richardson extrapolation of two central
    # differences is its derivative up to round-off. Each of the four bracket terms of the
    # derivative is at least 3e-4 here, far above the bound.
    R(x) = VlasovMethods._grid_parity_midpoint_residual!(
        Vector{T}(undef, n), x, pm, kinetic, F0, fp, fm,
        τ, VlasovMethods._grid_parity_midpoint_buffers(pm))
    D(ε) = (R(x .+ ε .* w) .- R(x .- ε .* w)) ./ (2ε)
    ε = T(0.1)
    roundoff = eps(T) * (norm(R(x .+ ε .* w)) + norm(R(x .- ε .* w))) / ε
    @test norm(Jw .- (4 .* D(ε / 2) .- D(ε)) ./ 3) ≤ 10 * roundoff

    # A step reads no Jacobian cache of an earlier step: buffers whose cache holds g, h and m at
    # the initial iterate of this step, but for another f⁻, give the step of fresh buffers.
    fpm, fmm, F0m = reshape(fp, nx, nv), reshape(fm, nx, nv), reshape(F0, nx, nv)
    x0 = vec(VlasovMethods._pack_even_mat(fpm))
    stale = VlasovMethods._grid_parity_midpoint_buffers(pm)
    VlasovMethods._grid_parity_midpoint_jvp!(
        similar(x0), x0, w, pm, kinetic, F0, 3 .* fm, τ, stale)
    step_stale = VlasovMethods._grid_parity_midpoint_step(
        pm, kinetic, F0m, fpm, fmm, τ, stale)
    step_fresh = VlasovMethods._grid_parity_midpoint_step(pm, kinetic, F0m, fpm, fmm, τ)
    @test all(isapprox.(step_stale, step_fresh; rtol = 8 * eps(T)))
end

@testset "Grid ParityMidpoint conservation, reversibility, order, and run! ($T)" for T in (
    Float64, Float32)
    dist, model = make_grid_model(T; nx = 12, nv = 24)
    F0 = copy(dist.values)
    inv0 = grid_invariants(model, F0)
    τ = T(0.1)

    pm = ParityMidpoint(model, (zero(T), 6 * τ), τ; tol = 32 * eps(T), max_iterations = 20)
    nx, nv = size(F0)
    kinetic = repeat(collect(T, dist.v) .^ 2 ./ 2; inner = nx)
    F0_mat = repeat(permutedims(pm.background), nx, 1)
    fp, fm = parity_split(F0, pm.background)
    for _ in 1:6
        fp, fm = VlasovMethods._grid_parity_midpoint_step(pm, kinetic, F0_mat, fp, fm, τ)
    end
    F1 = parity_merge(pm.background, fp, fm)
    @test norm(F1 .- F0) > T(1e-3) * norm(F0)
    @test fp == fp[:, end:-1:1]
    @test fm == -fm[:, end:-1:1]

    inv1 = grid_invariants(model, F1)
    rtol_cons = T === Float64 ? 1e-11 : T(2e-4)
    @test isapprox(inv1.H, inv0.H; rtol = rtol_cons)
    @test isapprox(inv1.C2, inv0.C2; rtol = rtol_cons)
    @test isapprox(inv1.M, inv0.M; rtol = rtol_cons)
    @test abs(inv1.P - inv0.P) ≤ rtol_cons * max(abs(inv0.P), one(T))

    # R-time-reversibility: negate fm, step 6 times, negate fm -> back to F0
    fp_r, fm_r = copy(fp), -fm
    for _ in 1:6
        fp_r, fm_r = VlasovMethods._grid_parity_midpoint_step(
            pm, kinetic, F0_mat, fp_r, fm_r, τ)
    end
    F_back = parity_merge(pm.background, fp_r, -fm_r)
    @test norm(F_back .- F0) / norm(F0) ≤ rtol_cons

    # run! HDF5 round-trip and failure invariance
    h5path = tempname() * ".h5"
    try
        out = run!(pm, h5path)
        @test out === model.distribution
        @test isapprox(out.values, F1; rtol = 8 * eps(T))
        h5open(h5path, "r") do f
            z = read(f["z"])
            t = read(f["t"])
            @test size(z) == (nx * nv, 7)
            @test length(t) == 7
            @test eltype(z) === T && eltype(t) === T
            @test t[1] === zero(T)
            @test isapprox(t, collect(zero(T):τ:(6 * τ)); rtol = 8 * eps(T))
            @test isapprox(reshape(z[:, 1], nx, nv), F0; rtol = 8 * eps(T))
            @test isapprox(reshape(z[:, end], nx, nv), F1; rtol = 8 * eps(T))
        end
    finally
        isfile(h5path) && rm(h5path)
    end

    # Zero-step run (t₁ == t₀) writes one column and one time entry and updates the distribution
    _, model0 = make_grid_model(T; nx = 12, nv = 24)
    F0_zero = copy(model0.distribution.values)
    pm0 = ParityMidpoint(model0, (T(1.5), T(1.5)), τ)
    model0.distribution.values .= zero(T)
    h5zero = tempname() * ".h5"
    try
        out0 = run!(pm0, h5zero)
        @test out0 === model0.distribution
        @test eltype(out0.values) === T
        h5open(h5zero, "r") do f
            z0 = read(f["z"])
            t0 = read(f["t"])
            @test size(z0) == (nx * nv, 1)
            @test t0 == T[T(1.5)]
            @test eltype(z0) === T && eltype(t0) === T
            @test vec(out0.values) == z0[:, 1]
            @test isapprox(reshape(z0[:, 1], nx, nv), F0_zero; rtol = 8 * eps(T))
        end
    finally
        isfile(h5zero) && rm(h5zero)
    end

    # Second-order convergence check against fine step in Float64
    if T === Float64
        _, mref = make_grid_model(Float64; nx = 8, nv = 16)
        pm_ref = ParityMidpoint(mref, (0.0, 0.2), 0.01; tol = 1e-13)
        kin_r = repeat(collect(mref.distribution.v) .^ 2 ./ 2; inner = 8)
        F0_r = repeat(permutedims(pm_ref.background), 8, 1)
        run_steps(dt) = begin
            pm_d = ParityMidpoint(mref, (0.0, 0.2), dt; tol = 1e-13)
            fp_d, fm_d = parity_split(mref.distribution.values, pm_d.background)
            for _ in 1:round(Int, 0.2 / dt)
                fp_d, fm_d = VlasovMethods._grid_parity_midpoint_step(
                    pm_d, kin_r, F0_r, fp_d, fm_d, dt)
            end
            parity_merge(pm_d.background, fp_d, fm_d)
        end
        F_fine = run_steps(0.01)
        e1 = norm(run_steps(0.1) .- F_fine) / norm(F_fine)
        e2 = norm(run_steps(0.05) .- F_fine) / norm(F_fine)
        @test log2(e1 / e2) > 1.85
    end

    # Unconverged solve throws and leaves distribution unchanged
    before = copy(model.distribution.values)
    pm_fail = ParityMidpoint(model, (zero(T), τ), τ; tol = zero(T), max_iterations = 0)
    h5fail = tempname() * ".h5"
    try
        GC.gc()
        GC.enable(false)
        before_handles = open_hdf5_files()
        after_handles = try
            @test_throws r"^the Schur midpoint solve of grid ParityMidpoint returned" run!(
                pm_fail, h5fail)
            open_hdf5_files()
        finally
            GC.enable(true)
        end
        @test after_handles == before_handles
        @test model.distribution.values == before
        # the file is closed on failure: it opens again for reading and for writing
        @test h5open(h5 -> haskey(h5, "z"), h5fail, "r")
        @test h5open(_ -> true, h5fail, "w")
    finally
        isfile(h5fail) && rm(h5fail)
    end
end

@testset "Grid ParityMidpoint residual scaling on small-amplitude and zero states" begin
    for (T, amp) in ((Float32, 1.0f-4), (Float64, 1e-13))
        dist0, _ = make_grid_model(T; nx = 10, nv = 18)
        vals = amp .* dist0.values
        dist = GridDistribution(vals, (zero(T), T(4π)), (-T(6), T(6)))
        model = VlasovPoisson(dist, Potential(FFTWBasis((zero(T), T(4π)), 10)))
        pm = ParityMidpoint(model, (zero(T), T(0.1)), T(0.1))
        kin = repeat(collect(T, dist.v) .^ 2 ./ 2; inner = 10)
        F0 = repeat(permutedims(pm.background), 10, 1)
        fp, fm = parity_split(vals, pm.background)
        fp1, fm1 = VlasovMethods._grid_parity_midpoint_step(pm, kin, F0, fp, fm, T(0.1))
        @test norm(fp1 .- fp) > T(1e-2) * norm(fp)
        inv0 = grid_invariants(model, vals)
        inv1 = grid_invariants(model, parity_merge(pm.background, fp1, fm1))
        rtol = T === Float64 ? 1e-11 : T(2e-4)
        @test isapprox(inv1.H, inv0.H; rtol)
        @test isapprox(inv1.C2, inv0.C2; rtol)
    end

    # Exact zero state succeeds in 0 iterations
    dist_z = GridDistribution(zeros(Float32, 8, 16), (0.0f0, Float32(4π)), (-6.0f0, 6.0f0))
    model_z = VlasovPoisson(dist_z, Potential(FFTWBasis((0.0f0, Float32(4π)), 8)))
    pm_z = ParityMidpoint(model_z, (0.0f0, 0.1f0), 0.1f0)
    kin_z = repeat(collect(Float32, dist_z.v) .^ 2 ./ 2; inner = 8)
    fp_z, fm_z = VlasovMethods._grid_parity_midpoint_step(
        pm_z, kin_z, zeros(Float32, 8, 16), zeros(Float32, 8, 16), zeros(Float32, 8, 16), 0.1f0)
    @test iszero(fp_z) && iszero(fm_z)
end

@testset "Grid ParityMidpoint buffers hold and reuse one solver ($T)" for T in (
    Float32, Float64)
    _, model = make_grid_model(T)
    pm, kinetic, F0, fp0, fm0, τ = grid_midpoint_step_args(model, T(0.1))
    buffers = VlasovMethods._grid_parity_midpoint_buffers(pm)
    @test buffers.solver isa GeometricSolvers.NonlinearSolver
    @test buffers.solver.method.linsolve.maxiter == 100
    @test buffers.solver.method.linsolve.restart == 30
    solver0 = buffers.solver

    fp1, fm1 = @inferred VlasovMethods._grid_parity_midpoint_step(
        pm, kinetic, F0, fp0, fm0, τ, buffers)
    @test buffers.solver === solver0
    @test eltype(fp1) === T && eltype(fm1) === T
    @test norm(fp1 .- fp0) > T(1e-3) * norm(fp0)

    # Fresh-buffer (6-argument) calls infer concretely across the solver union
    fp_fresh, fm_fresh = @inferred VlasovMethods._grid_parity_midpoint_step(
        pm, kinetic, F0, fp0, fm0, τ)
    @test fp_fresh == fp1 && fm_fresh == fm1

    fp2, fm2 = VlasovMethods._grid_parity_midpoint_step(
        pm, kinetic, F0, fp1, fm1, τ, buffers)
    @test buffers.solver === solver0
    @test eltype(fp2) === T && eltype(fm2) === T
    @test norm(fp2 .- fp1) > T(1e-3) * norm(fp1)

    # Shared buffers with arrays of another type (view or other precision) raise
    # GeometricSolvers' ArgumentError
    OtherT = T === Float64 ? Float32 : Float64
    @test_throws r"^ArgumentError: `solve!` needs parameters of type " VlasovMethods._grid_parity_midpoint_step(
        pm, kinetic, F0, view(fp0, :, :), fm0, τ, buffers)
    @test_throws r"^ArgumentError: `solve!` needs an iterate like the template given to `init`" VlasovMethods._grid_parity_midpoint_step(
        pm, kinetic, F0, OtherT.(fp0), fm0, τ, buffers)
end

@testset "Grid ParityMidpoint step allocation on shared buffers ($T)" for T in (
    Float32, Float64)
    _, model = make_grid_model(T; nx = 32, nv = 64)
    pm, kinetic, F0, fp, fm, τ = grid_midpoint_step_args(model, T(0.05))
    buffers = VlasovMethods._grid_parity_midpoint_buffers(pm)
    b_buffers = min_allocated(VlasovMethods._grid_parity_midpoint_buffers, pm)
    b_shared = min_allocated(
        VlasovMethods._grid_parity_midpoint_step, pm, kinetic, F0, fp, fm, τ, buffers)
    b_fresh = min_allocated(
        VlasovMethods._grid_parity_midpoint_step, pm, kinetic, F0, fp, fm, τ)
    @test b_buffers > 0
    @test b_fresh > 0
    @test b_shared ≤ b_fresh ÷ 2
    @test b_shared ≤ b_buffers ÷ 2
end

@testset "Grid ParityMidpoint four steps: shared vs fresh buffers ($T)" for T in (
    Float32, Float64)
    _, model = make_grid_model(T)
    pm, kinetic, F0, fp0, fm0, τ = grid_midpoint_step_args(model, T(0.1))
    buffers = VlasovMethods._grid_parity_midpoint_buffers(pm)
    fp_s, fm_s = copy(fp0), copy(fm0)
    fp_f, fm_f = copy(fp0), copy(fm0)
    for _ in 1:4
        fp_s, fm_s = VlasovMethods._grid_parity_midpoint_step(
            pm, kinetic, F0, fp_s, fm_s, τ, buffers)
        fp_f, fm_f = VlasovMethods._grid_parity_midpoint_step(
            pm, kinetic, F0, fp_f, fm_f, τ)
        @test eltype(fp_s) === T && eltype(fm_s) === T
        @test fp_s == fp_f
        @test fm_s == fm_f
    end
    @test norm(fp_s .- fp0) > T(1e-3) * norm(fp0)
    @test norm(fm_s .- fm0) > T(1e-3) * norm(fm0)
end

@testset "Grid ParityMidpoint mixed-precision τ converts to model precision ($T)" for (T, τ_other) in (
    (Float32, 0.05), (Float64, 0.05f0))
    _, model = make_grid_model(T)
    pm, kinetic, F0, fp0, fm0, τ_T = grid_midpoint_step_args(model, T(τ_other))
    buffers = VlasovMethods._grid_parity_midpoint_buffers(pm)

    fp_ref, fm_ref = VlasovMethods._grid_parity_midpoint_step(
        pm, kinetic, F0, fp0, fm0, τ_T)
    fp_mp, fm_mp = @inferred VlasovMethods._grid_parity_midpoint_step(
        pm, kinetic, F0, fp0, fm0, τ_other, buffers)
    @test eltype(fp_mp) === T && eltype(fm_mp) === T
    @test fp_mp == fp_ref && fm_mp == fm_ref
    @test norm(fp_mp .- fp0) > T(1e-3) * norm(fp0)
    @test norm(fm_mp .- fm0) > T(1e-3) * norm(fm0)

    fp_fresh, fm_fresh = @inferred VlasovMethods._grid_parity_midpoint_step(
        pm, kinetic, F0, fp0, fm0, τ_other)
    @test eltype(fp_fresh) === T && eltype(fm_fresh) === T
    @test fp_fresh == fp_ref && fm_fresh == fm_ref
end
