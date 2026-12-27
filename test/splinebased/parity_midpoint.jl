import HDF5
using HDF5: h5open
using LinearAlgebra: dot, norm
using PoissonSolvers: Potential
using Random: Xoshiro
using SimpleSplines: BSplineBasis, Free, PeriodicBSplineBasis, UniformMesh, basis_integrals,
                     basis_values, quadrature_nodes, quadrature_weights, (..)
using Test
using VlasovMethods

open_hdf5_files() = HDF5.API.h5f_get_obj_count(HDF5.API.H5F_OBJ_ALL, HDF5.API.H5F_OBJ_FILE)

function make_spline_model(::Type{T}; nx = 10, nv = 16, vmax = T(6),
        energy_gauge = ShiftedKineticEnergy()) where {T}
    L = T(4π)
    xb = PeriodicBSplineBasis(UniformMesh(nx, zero(T) .. L), 3)
    vb = BSplineBasis(UniformMesh(nv - 3, (-vmax) .. vmax), 3, Free())
    f0(x, v) = (one(T) + T(0.1) * cos(T(0.5) * x)) * (v^2 * exp(-v^2 / 2) / sqrt(T(2π))) *
               (one(T) + T(0.08) * v * sin(T(0.5) * x))
    dist = TensorSplineDistribution(xb, vb, f0)
    space = SplineFactorSpace(xb, vb)
    model = VlasovPoisson(dist, Potential(xb); energy_gauge)
    return dist, space, model
end

function spline_invariants(model, space, A)
    dist = model.distribution
    load = VlasovMethods._spline_load(model, A)
    phi = VlasovMethods._load_potential(model, load)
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
    shift = VlasovMethods._kinetic_shift(dist.vbasis, model.energy_gauge)
    H = dot(ix, A * iv_v2) + dot(phi, load) / 2 - (shift / 2) * M
    C2 = abs2(norm(space.Ux * A * transpose(space.Uv))) / 2
    return (; M, P, H, C2)
end

@testset "Spline ParityMidpoint constructor validation ($T)" for T in (Float64, Float32)
    dist, _, model = make_spline_model(T)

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

    xb = PeriodicBSplineBasis(UniformMesh(8, zero(T) .. T(4π)), 3)
    vb_asym = BSplineBasis(UniformMesh(10, -T(5) .. T(6)), 3, Free())
    d_asym = TensorSplineDistribution(xb, vb_asym, (x, v) -> exp(-v^2 / 2))
    @test_throws r"^ArgumentError: spline ParityMidpoint needs a uniform velocity mesh on a symmetric" ParityMidpoint(
        VlasovPoisson(d_asym, Potential(xb)), (0, 1), 0.1)

    bad_bg = collect(range(-one(T), one(T); length = size(dist.coefficients, 2)))
    @test_throws r"^ArgumentError: the background f0 of spline ParitySplitting is not even" ParityMidpoint(
        model, (0, 1), 0.1; background = bad_bg)
end

@testset "Spline ParityMidpoint matches GalerkinMidpoint, conserves H/H̃ and C₂, and runs ($T, $gauge)" for T in (
        Float64, Float32),
    gauge in (UnshiftedKineticEnergy(), ShiftedKineticEnergy())

    dist, space, model = make_spline_model(T; nx = 10, nv = 16, energy_gauge = gauge)
    A0 = copy(dist.coefficients)
    inv0 = spline_invariants(model, space, A0)
    τ = T(0.1)

    pm = ParityMidpoint(model, (zero(T), 4 * τ), τ; tol = 32 * eps(T), max_iterations = 20)
    nx, nv = size(A0)
    F0 = repeat(permutedims(pm.background), nx, 1)
    fp, fm = parity_split(A0, pm.background)
    for _ in 1:4
        fp, fm = VlasovMethods._spline_parity_midpoint_step(pm, F0, fp, fm, τ)
    end
    A1 = parity_merge(pm.background, fp, fm)
    @test norm(A1 .- A0) > T(1e-3) * norm(A0)
    @test fp == fp[:, end:-1:1]
    @test fm == -fm[:, end:-1:1]

    # Exact equivalence to monolithic GalerkinMidpoint at the same step size
    gm = GalerkinMidpoint(
        model, (zero(T), 4 * τ), τ; tol = 32 * eps(T), max_iterations = 20)
    A_gm = copy(A0)
    for k in 1:4
        A_gm = VlasovMethods._midpoint_step(gm, A_gm, k)
    end
    rtol_eq = T === Float64 ? 1e-11 : T(5e-4)
    @test norm(A1 .- A_gm) / norm(A_gm) ≤ rtol_eq

    # Exact H (or H̃) and C₂ conservation plus R-reversibility
    inv1 = spline_invariants(model, space, A1)
    @test isapprox(inv1.H, inv0.H; rtol = rtol_eq)
    @test isapprox(inv1.C2, inv0.C2; rtol = rtol_eq)

    fp_r, fm_r = copy(fp), -fm
    for _ in 1:4
        fp_r, fm_r = VlasovMethods._spline_parity_midpoint_step(pm, F0, fp_r, fm_r, τ)
    end
    A_back = parity_merge(pm.background, fp_r, -fm_r)
    @test norm(A_back .- A0) / norm(A0) ≤ rtol_eq

    # run! round-trip
    h5path = tempname() * ".h5"
    try
        out = run!(pm, h5path)
        @test out === model.distribution
        @test isapprox(out.coefficients, A1; rtol = 8 * eps(T))
        h5open(h5path, "r") do f
            z = read(f["z"])
            t = read(f["t"])
            @test size(z) == (nx * nv, 5)
            @test length(t) == 5
            @test eltype(z) === T && eltype(t) === T
            @test t[1] === zero(T)
            @test isapprox(t, collect(zero(T):τ:(4 * τ)); rtol = 8 * eps(T))
            @test isapprox(reshape(z[:, end], nx, nv), A1; rtol = 8 * eps(T))
        end
    finally
        isfile(h5path) && rm(h5path)
    end

    # Zero-step run (t₁ == t₀) writes one column and one time entry and updates coefficients
    _, _, model0 = make_spline_model(T; nx = 10, nv = 16, energy_gauge = gauge)
    A0_zero = copy(model0.distribution.coefficients)
    pm0 = ParityMidpoint(model0, (T(1.5), T(1.5)), τ)
    model0.distribution.coefficients .= zero(T)
    h5zero = tempname() * ".h5"
    try
        out0 = run!(pm0, h5zero)
        @test out0 === model0.distribution
        @test eltype(out0.coefficients) === T
        h5open(h5zero, "r") do f
            z0 = read(f["z"])
            t0 = read(f["t"])
            @test size(z0) == (nx * nv, 1)
            @test t0 == T[T(1.5)]
            @test eltype(z0) === T && eltype(t0) === T
            @test vec(out0.coefficients) == z0[:, 1]
            @test isapprox(reshape(z0[:, 1], nx, nv), A0_zero; rtol = 8 * eps(T))
        end
    finally
        isfile(h5zero) && rm(h5zero)
    end

    # Unconverged solve throws and leaves coefficients unchanged
    before = copy(model.distribution.coefficients)
    pm_fail = ParityMidpoint(model, (zero(T), τ), τ; tol = zero(T), max_iterations = 0)
    h5fail = tempname() * ".h5"
    try
        GC.gc()
        GC.enable(false)
        before_handles = open_hdf5_files()
        after_handles = try
            @test_throws r"^the Schur midpoint solve of spline ParityMidpoint returned" run!(
                pm_fail, h5fail)
            open_hdf5_files()
        finally
            GC.enable(true)
        end
        @test after_handles == before_handles
        @test model.distribution.coefficients == before
        # the file is closed on failure: it opens again for reading and for writing
        @test h5open(h5 -> haskey(h5, "z"), h5fail, "r")
        @test h5open(_ -> true, h5fail, "w")
    finally
        isfile(h5fail) && rm(h5fail)
    end
end

@testset "Spline ParityMidpoint small-amplitude scaling, odd nv, and matrix background" begin
    # Small-amplitude Float32 state advances f⁺ and matches GalerkinMidpoint
    dist0, _, _ = make_spline_model(Float32; nx = 8, nv = 14)
    dist_s = TensorSplineDistribution(
        dist0.xbasis, dist0.vbasis, 1.0f-4 .* dist0.coefficients)
    model_s = VlasovPoisson(dist_s, Potential(dist0.xbasis))
    pm_s = ParityMidpoint(model_s, (0.0f0, 0.1f0), 0.1f0)
    F0_s = repeat(permutedims(pm_s.background), 8, 1)
    fp_s, fm_s = parity_split(dist_s.coefficients, pm_s.background)
    fp1_s, fm1_s = VlasovMethods._spline_parity_midpoint_step(pm_s, F0_s, fp_s, fm_s, 0.1f0)
    @test norm(fp1_s .- fp_s) > 1.0f-2 * norm(fp_s)
    gm_s = GalerkinMidpoint(model_s, (0.0f0, 0.1f0), 0.1f0)
    A_gm = VlasovMethods._midpoint_step(gm_s, copy(dist_s.coefficients), 1)
    @test norm(parity_merge(pm_s.background, fp1_s, fm1_s) .- A_gm) / norm(A_gm) ≤ 5.0f-4

    # Odd nv with explicit matrix background matches GalerkinMidpoint and conserves H̃ and C₂
    dist_o, space_o, model_o = make_spline_model(Float64; nx = 8, nv = 15)
    A0_o = copy(dist_o.coefficients)
    bg_mat = (A0_o .+ A0_o[:, end:-1:1]) ./ 2
    pm_o = ParityMidpoint(
        model_o, (0.0, 0.1), 0.1; background = bg_mat, tol = 32 * eps(Float64))
    @test pm_o.background isa Matrix{Float64}
    h5path = tempname() * ".h5"
    try
        run!(pm_o, h5path)
    finally
        isfile(h5path) && rm(h5path)
    end
    A1_o = model_o.distribution.coefficients
    gm_o = GalerkinMidpoint(model_o, (0.0, 0.1), 0.1; tol = 32 * eps(Float64))
    A_gm_o = VlasovMethods._midpoint_step(gm_o, copy(A0_o), 1)
    @test norm(A1_o .- A_gm_o) / norm(A_gm_o) ≤ 1e-11
    inv0_o = spline_invariants(model_o, space_o, A0_o)
    inv1_o = spline_invariants(model_o, space_o, A1_o)
    @test isapprox(inv1_o.H, inv0_o.H; rtol = 1e-11)
    @test isapprox(inv1_o.C2, inv0_o.C2; rtol = 1e-11)
end

# At the step 0.5 on 32 × 64 splines the round-off of the residual is above the default tolerance,
# and the run reaches the floor and not less.
@testset "default tolerance ($T)" for T in (Float64, Float32)
    # (1 + 0.5 cos(x/2)) exp(-v²/2)/√(2π) times `scale`, plus `odd` times
    # (1 + 0.5 sin(x/2)) v exp(-v²/2), on nx × nv splines of [-6, 6]
    function landau_model(nx, nv; scale = one(T), odd = zero(T),
            energy_gauge = ShiftedKineticEnergy())
        xb = PeriodicBSplineBasis(UniformMesh(nx, zero(T) .. T(4π)), 3)
        vb = BSplineBasis(UniformMesh(nv - 3, -T(6) .. T(6)), 3, Free())
        f0(x, v) = (1 + T(0.5) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)) +
                   odd * (1 + T(0.5) * sin(x / 2)) * v * exp(-v^2 / 2)
        dist = TensorSplineDistribution(xb, vb, f0)
        dist.coefficients .*= scale
        model = VlasovPoisson(dist, Potential(xb); energy_gauge)
        return model, SplineFactorSpace(xb, vb)
    end
    # the states of `nsteps` steps, one per column, or the error
    function states(model, nsteps, τ; kwargs...)
        file = tempname() * ".h5"
        try
            run!(ParityMidpoint(model, (0, nsteps * τ), τ; kwargs...), file)
            return h5open(h5 -> read(h5["z"]), file, "r")
        catch e
            return e
        finally
            rm(file; force = true)
        end
    end

    # On 64 × 128 splines in the unshifted gauge the product of the step and the largest frequency is
    # about 400. The first solve takes at most 4 Newton iterations there, and more than 8 in Float64
    # with a GMRES that restarts after 30 vectors.
    for (nx, nv, energy_gauge, τ, kwargs) in (
        (32, 64, ShiftedKineticEnergy(), T(0.5), (;)),
        (32, 64, ShiftedKineticEnergy(), T(0.05), (;)),
        (64, 128, UnshiftedKineticEnergy(), T(0.05), (; max_iterations = 8)))
        nsteps = 4
        model, space = landau_model(nx, nv; energy_gauge)
        z = states(model, nsteps, τ; kwargs...)
        @test z isa Matrix{T}
        z isa Matrix{T} || continue
        @test size(z) == (nx * nv, nsteps + 1)
        invs = [spline_invariants(model, space, reshape(c, nx, nv)) for c in eachcol(z)]
        @test norm(z[:, 2] .- z[:, 1]) > T(1e-3) * norm(z[:, 1])
        @test maximum(abs(i.H - invs[1].H) for i in invs) ≤ 512 * eps(T) * abs(invs[1].H)
        @test maximum(abs(sqrt(i.C2 / invs[1].C2) - 1) for i in invs) ≤ 512 * eps(T)
    end

    # The noise is that of the reduced residual, which holds the first half of the columns. The
    # full one is even in v, so its norm is √2 times larger. With odd = 4 the part f⁻ is 7 times as
    # large as f⁺, and the noise without f⁻ is about a sixth of the one with it. Both norms are
    # samples of round-off, and their ratio varies from 0.6 to 1.3 between states that differ by
    # round-off. The mean over 16 such states is between 0.86 and 1.11 for 400 seeds.
    rng = Xoshiro(17)
    for odd in (zero(T), T(4))
        noise_model, _ = landau_model(32, 64; odd)
        d = noise_model.distribution
        shift = VlasovMethods._kinetic_shift(d.vbasis, noise_model.energy_gauge)
        ratios = map(1:16) do _
            A = d.coefficients .* (1 .+ eps(T) .* rand(rng, -1:1, size(d.coefficients)...))
            F0 = zero(A)
            fp, fm = parity_split(A, F0)
            hg = VlasovMethods._hamiltonian_values(
                d, VlasovMethods._spline_potential(noise_model, fp), true, shift)
            field(B) = VlasovMethods._spline_parity_field(noise_model, hg, B)
            residual(s) = 2 .* fp ./ s .-
                          T(0.5) .* field(fm ./ s .+ T(0.25) .* field(fp ./ s))
            full = norm(3 .* residual(3) .- residual(1))
            noise = VlasovMethods._spline_parity_midpoint_noise(
                noise_model, F0, fp, fm, T(0.5))
            return noise / (full / sqrt(T(2)))
        end
        @test isapprox(sum(ratios) / length(ratios), 1; rtol = 0.2)
    end

    # tol = 0 stops at the round-off floor, also from a state with a large odd part, the zero state
    # stays zero, a state of size √floatmin(T) takes the step, and a state whose field overflows
    # throws
    τ = T(0.05)
    for (scale, odd, kwargs) in (
        (one(T), zero(T), (; tol = 0)),
        (one(T), T(4), (; tol = 0)),
        (sqrt(floatmin(T)), zero(T), (;)))
        model, _ = landau_model(16, 32; scale, odd)
        z = states(model, 1, τ; kwargs...)
        @test z isa Matrix{T}
        z isa Matrix{T} || continue
        @test all(isfinite, z) && z[:, 2] != z[:, 1]
    end
    zero_model, _ = landau_model(16, 32; scale = zero(T))
    z = states(zero_model, 1, τ)
    @test z isa Matrix{T} && size(z, 2) == 2 && iszero(z)
    big_model, _ = landau_model(16, 32; scale = 16 * sqrt(floatmax(T)))
    A = copy(big_model.distribution.coefficients)
    @test states(big_model, 1, τ) isa ErrorException
    @test big_model.distribution.coefficients == A
end
