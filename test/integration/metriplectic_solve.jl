using ForwardDiff
import GeometricSolvers
using HDF5: h5read
using LinearAlgebra
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature,
                     TensorProductBasis, TensorProductQuadrature, local_width, nbasis
using StableRNGs
using Test
using VlasovMethods

const VM = VlasovMethods

include("../helpers/allocations.jl")

# One midpoint step of the metriplectic Lenard–Bernstein model. The reference is the result of
# the `NonlinearSolve` solve at commit `8419ed7`; `test/helpers/generate_metriplectic_reference.jl`
# takes the same step with `CollisionIntegrator` and reproduces it within `2·abstol`.
const N = 64
const NKNOT = 17
const ΔT = 1e-3
const REFERENCE = joinpath(@__DIR__, "..", "data", "lenard_bernstein_metriplectic_reference.txt")

# The absolute tolerance `3e-16·√N`, about `eps(Float64)·‖v‖₂` for this file's particles on
# [-2, 2]. The `Float32` solve scales it by `eps(Float32)/eps(Float64)`.
abstol_float64() = 3.0e-16 * sqrt(N)
abstol_float32() = 3.0e-16 * sqrt(N) * eps(Float32) / eps(Float64)

# The velocity domain is the support of the uniform particle cloud, so the projected
# distribution stays positive and the entropy derivative is defined everywhere. `domain` widens
# it to `[-domain, domain]`, and `ν` is the collision frequency.
function metriplectic_setup(::Type{T}, n::Int = N; ν = 1.0, domain = 2,
        bracket = JeyakumarBracket()) where {T}
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pdist = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, n); variables = vars))
    v0 = collect(range(T(-2), T(2); length = n))
    pdist.particles.v[1, :] .= v0
    pdist.particles.w[1, :] .= T(1) / n

    axis = BSplineBasis(UniformMesh(NKNOT - 1, -T(domain) .. T(domain)), 3, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))

    mlb = MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist); ν = ν, bracket = bracket)
    return mlb, v0
end

function metriplectic_setup_2d(::Type{T}, n1::Int = 10; ν = 1.0, domain = 3,
        bracket = DoughertyBracket()) where {T}
    rng = StableRNG(20261214)
    npart = n1^2
    vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, npart); variables = vars))
    xs = range(-2.4, 2.4; length = n1)
    m = 0
    w_raw = zeros(npart)
    for y in xs, x in xs

        m += 1
        pdist.particles.v[1, m] = T(x + 0.02 * randn(rng))
        pdist.particles.v[2, m] = T(y + 0.02 * randn(rng))
        w_raw[m] = exp(-x^2 / (2 * 1.2^2) - y^2 / (2 * 0.8^2)) + 0.1
    end
    pdist.particles.w[1, :] .= T.(w_raw ./ sum(w_raw))
    axis = BSplineBasis(UniformMesh(6, -T(domain) .. T(domain)), 2, Free())
    B = TensorProductBasis((axis, axis))
    sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    mlb = MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist); ν = ν, bracket = bracket)
    return mlb, copy(pdist.particles.v)
end

const DEFAULT_DOMAIN_MESSAGE = "64 of 64 particles left the velocity domain. Their weight " *
                               "would be dropped from the spline projection while they keep " *
                               "moving, and f_s would then be zero at their position, making " *
                               "f_s'/f_s a division by zero. Enlarge the domain, or give the " *
                               "mesh oversized end cells with `length_big_cell`."

function step_residual(v, v0, mlb, ::Type{T}) where {T}
    vm = (v .+ v0) ./ 2
    v̇ = similar(v)
    VM.collisional_vectorfield!(v̇, vm, mlb)
    return v .- (v0 .+ T(ΔT) .* v̇)
end

const REFERENCE_V = parse.(Float64, readlines(REFERENCE))

# Steady-state allocation measurement of `step!(integrator)` through `min_allocated`.
integrator_step_bytes(int::I) where {I} = min_allocated(step!, int)

# The seeded state of `test/helpers/generate_metriplectic_trajectory.jl`: the cell centres of
# [-2, 2], each moved by a draw uniform in ±1/64, with weights 1/N.
function seeded_setup()
    mlb, _ = metriplectic_setup(Float64)
    v0 = [-2 + (i - 0.5) * 4 / N for i in 1:N] .+
         (rand(StableRNG(20261010), N) .- 0.5) ./ 32
    mlb.distribution.particles.v[1, :] .= v0
    return mlb, v0
end

const TRAJECTORY = let
    stored = parse.(Float64,
        readlines(joinpath(@__DIR__, "..", "data",
            "lenard_bernstein_metriplectic_trajectory.txt")))
    [stored[((k - 1) * N + 1):(k * N)] for k in 1:(length(stored) ÷ N)]
end

# The tolerance `rtol = 64·eps(Float64)` matches the pins in `collision_operators.jl`:
# Anderson acceleration reaches the same fixed point to the solve tolerance, with last-bit
# differences from the stored unaccelerated Picard trajectory.
function matches_trajectory(states)
    length(states) == length(TRAJECTORY) || return false
    return all(isapprox.(states, TRAJECTORY; rtol = 64 * eps(Float64)))
end

@testset "Metriplectic Lenard–Bernstein CollisionIntegrator solve" begin
    @testset "Float64" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        int = CollisionIntegrator(mlb, ΔT; scheme = MidpointScheme(), abstol)
        res = @inferred step!(int)
        v = copy(mlb.distribution.particles.v[1, :])
        @test eltype(v) === Float64
        @test res.residual isa Float64
        @test res.residual ≤ abstol
        @test maximum(abs, v .- REFERENCE_V) ≤ abstol
        @test norm(step_residual(v, v0, mlb, Float64)) ≤ abstol
        @test int.step_count == 1
        @test int.t == ΔT
    end

    @testset "Float32" begin
        mlb, v0 = metriplectic_setup(Float32)
        abstol = abstol_float32()
        int = CollisionIntegrator(mlb, Float32(ΔT); scheme = MidpointScheme(), abstol)
        res = @inferred step!(int)
        v = copy(mlb.distribution.particles.v[1, :])
        @test eltype(v) === Float32
        @test res.residual isa Float32
        @test res.residual ≤ abstol
        @test maximum(abs, v .- Float32.(REFERENCE_V)) ≤ abstol
        @test norm(step_residual(v, v0, mlb, Float32)) ≤ abstol
    end

    @testset "a Dougherty step converges and conserves momentum and energy (1D and 2D, $T)" for T in (
        Float32, Float64)
        # 1D
        mlb, v0 = metriplectic_setup(T; bracket = DoughertyBracket())
        @test mlb.bracket isa DoughertyBracket
        abstol = T == Float32 ? abstol_float32() : abstol_float64()
        int = CollisionIntegrator(mlb, T(ΔT); scheme = MidpointScheme(), abstol)
        step!(int)
        v = copy(mlb.distribution.particles.v[1, :])
        r = step_residual(v, v0, mlb, T)
        w = vec(mlb.distribution.particles.w)
        @test norm(r) ≤ abstol
        @test maximum(abs, v .- v0) > 100 * abstol
        @test abs(dot(w, v) - dot(w, v0)) ≤ 64 * eps(T) * dot(w, abs.(v0))
        @test abs(dot(w, v .^ 2) - dot(w, v0 .^ 2)) ≤
              norm(w .* (v .+ v0)) * norm(r) + 64 * eps(T) * dot(w, v0 .^ 2)

        # 2D
        mlb2, v0_2 = metriplectic_setup_2d(T; bracket = DoughertyBracket())
        abstol2 = T == Float32 ? T(1e-4) : T(1e-12)
        int2 = CollisionIntegrator(mlb2, T(ΔT); scheme = MidpointScheme(), abstol = abstol2)
        res2 = @inferred step!(int2)
        v2 = copy(mlb2.distribution.particles.v)
        @test eltype(v2) === T
        @test res2.residual ≤ abstol2
        @test v2 != v0_2
        w2 = vec(mlb2.distribution.particles.w)
        # The accepted state `vⁿ + Δt f(m_k)` conserves momentum to rounding whatever the
        # residual, because `Σ w f = 0` at any midpoint `m_k`.
        @test norm(v2 * w2 .- v0_2 * w2) ≤
              64 * eps(T) * sum(w2 .* vec(sqrt.(sum(abs2, v0_2; dims = 1))))
        # With `Σ w f ⋅ m_k = 0` at the same midpoint, the energy changes by
        # `-(Δt/2) Σ w f ⋅ r_k`, at most `(Δt/2) abstol Σ w ‖f‖₁` with the solver residual
        # `‖r_k‖₂ ≤ abstol`, plus rounding.
        f2 = (v2 .- v0_2) ./ T(ΔT)
        E0_2 = dot(w2, vec(sum(abs2, v0_2; dims = 1))) / 2
        E2 = dot(w2, vec(sum(abs2, v2; dims = 1))) / 2
        @test abs(E2 - E0_2) ≤
              T(ΔT) / 2 * abstol2 * dot(w2, vec(sum(abs, f2; dims = 1))) +
              64 * eps(T) * E0_2
    end

    @testset "DiscreteGradientScheme via CollisionIntegrator (1D and 2D, $T)" for T in (
        Float32, Float64)
        for (setup_fn, dim) in ((metriplectic_setup, 1), (metriplectic_setup_2d, 2)),
            rule in (GonzalezGradient(), AVFGradient(5))

            mlb_ci, _ = setup_fn(T; bracket = DoughertyBracket())
            mlb_dg, _ = setup_fn(T; bracket = DoughertyBracket())
            abstol = T == Float32 ? T(2e-4) : T(1e-12)
            int = CollisionIntegrator(mlb_ci, T(ΔT);
                scheme = DiscreteGradientScheme(rule), abstol)
            r_ci = @inferred step!(int)
            r_dg = discrete_gradient_step!(mlb_dg, T(ΔT); abstol, gradient = rule)
            @test r_ci.residual isa T
            @test r_dg.residual isa T
            @test eltype(mlb_ci.distribution.particles.v) === T
            @test eltype(mlb_dg.distribution.particles.v) === T
            @test r_ci.residual ≤ abstol
            @test isapprox(
                mlb_ci.distribution.particles.v, mlb_dg.distribution.particles.v;
                rtol = 16 * eps(T))
            @test r_ci.iterations == r_dg.iterations
        end
    end

    @testset "the solve writes nothing to stdout" begin
        mlb, _ = metriplectic_setup(Float64)
        int = CollisionIntegrator(mlb, ΔT; abstol = abstol_float64())
        mktemp() do path, io
            redirect_stdout(io) do
                step!(int)
            end
            flush(io)
            @test filesize(path) == 0
        end
    end

    @testset "the stored derivative history is updated and shifted on each step" begin
        mlb, v0 = metriplectic_setup(Float64)
        int = CollisionIntegrator(mlb, ΔT; abstol = abstol_float64())
        step!(int)
        v1 = copy(mlb.distribution.particles.v[1, :])
        expected1 = similar(v1)
        VM.collisional_vectorfield!(expected1, v1, mlb)
        @test int.state_prev == v0
        @test int.rhs_history[1] == expected1
        @test all(iszero, int.rhs_history[2])

        step!(int)
        v2 = copy(mlb.distribution.particles.v[1, :])
        expected2 = similar(v2)
        VM.collisional_vectorfield!(expected2, v2, mlb)
        @test int.state_prev == v1
        @test int.rhs_history[1] == expected2
        @test int.rhs_history[2] == expected1
    end

    # The exit fixed-point update `vn + Δt v̇((vn + v_k)/2)` at the accepted iterate `v_k`. With a
    # zero history at `step_count = 3` (step 4), the Hermite guess is `5 state_prev − 4 vn`, and
    # `abstol = 1` accepts it so that is `v_k`.
    @testset "the step takes the fixed-point update at the accepted iterate" begin
        @testset "$(nameof(typeof(bracket)))" for bracket in (
            DoughertyBracket(), JeyakumarBracket())
            mlb, v0 = metriplectic_setup(Float64; bracket)
            vm = v0 .- 5.0e-4 .* v0 .* (1 .+ sin.(1:N) ./ 2)
            v_k = 5 .* vm .- 4 .* v0
            int = CollisionIntegrator(mlb, ΔT; scheme = MidpointScheme(), abstol = 1.0)
            copyto!(int.state_prev, vm)
            int.step_count = 3
            step!(int)
            v = copy(mlb.distribution.particles.v[1, :])
            f = similar(v0)
            VM.collisional_vectorfield!(f, (v0 .+ v_k) ./ 2, mlb)
            @test maximum(abs, v .- v_k) > 1.0e-3
            @test isapprox(v, v0 .+ ΔT .* f; rtol = 8 * eps(Float64))
        end
    end

    # From step 4 the guess is the cubic Hermite extrapolation of the last two states and their
    # endpoint vector fields, an O(Δt⁴) guess, so the first residual is the O(Δt³) local error
    # of the midpoint step: halving Δt divides it by about 8. A guess with the two derivatives
    # swapped is O(Δt²), and the constant guess `vn` gives `Δt f`, which halving divides by 2.
    @testset "the endpoint Hermite guess is third order in Δt" begin
        function first_residuals(nsteps, Δt)
            mlb, _ = seeded_setup()
            int = CollisionIntegrator(mlb, Δt; scheme = MidpointScheme(),
                abstol = abstol_float64(), extrapolate = true)
            logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
            Base.CoreLogging.with_logger(logger) do
                for _ in 1:nsteps
                    step!(int)
                end
            end
            return [r.kwargs[:residual]
                    for r in logger.logs
                    if r.message == "Collision midpoint residual" &&
                r.kwargs[:iteration] == 0]
        end

        coarse = first_residuals(8, 2ΔT)
        fine = first_residuals(16, ΔT)
        @test length(coarse) == 8
        @test length(fine) == 16
        @test 6 ≤ coarse[end] / fine[end] ≤ 11
    end

    @testset "a non-converging solve throws without mutating state or history" begin
        mlb, v0 = metriplectic_setup(Float64)
        abstol = abstol_float64()
        int = CollisionIntegrator(mlb, ΔT; abstol, max_iters = 3)
        prev_before = copy(int.state_prev)
        h1_before = copy(int.rhs_history[1])
        h2_before = copy(int.rhs_history[2])
        caught = try
            step!(int)
            nothing
        catch e
            e
        end
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        @test occursin("did not converge", message)
        @test occursin("MAXITERS", message)
        @test occursin("evaluations", message)
        @test occursin("residual", message)
        # Stored state and integrator history remain unchanged on failure
        @test mlb.distribution.particles.v[1, :] == v0
        @test int.state_prev == prev_before
        @test int.rhs_history[1] == h1_before
        @test int.rhs_history[2] == h2_before
        @test int.step_count == 0
        @test int.t == 0.0
    end

    @testset "a solve that meets a NaN throws without mutating state" begin
        mlb, v0 = metriplectic_setup(Float64; ν = NaN)
        int = CollisionIntegrator(mlb, ΔT; abstol = abstol_float64(), extrapolate = false)
        caught = try
            step!(int)
            nothing
        catch e
            e
        end
        @test caught isa ErrorException
        message = caught === nothing ? "" : sprint(showerror, caught)
        @test occursin("NONFINITE", message)
        @test occursin("NaN", message)
        @test mlb.distribution.particles.v[1, :] == v0
        @test int.step_count == 0
    end

    @testset "an exception from the model reaches the caller without mutating state" begin
        mlb, v0 = metriplectic_setup(Float64; ν = 1e6)
        int = CollisionIntegrator(mlb, ΔT; abstol = abstol_float64(), extrapolate = false)
        caught = try
            step!(int)
            nothing
        catch e
            e
        end
        @test caught isa DomainError
        @test caught !== nothing && caught.val == (-2.0 .. 2.0) &&
              caught.msg == DEFAULT_DOMAIN_MESSAGE
        @test mlb.distribution.particles.v[1, :] == v0
        @test int.step_count == 0
    end

    @testset "ten CollisionIntegrator steps of a seeded state match the stored trajectory" begin
        @test length(TRAJECTORY) == 10
        mlb, _ = seeded_setup()
        int = CollisionIntegrator(mlb, ΔT; scheme = MidpointScheme(), abstol = abstol_float64())
        states = Vector{Float64}[]
        for _ in 1:10
            step!(int)
            push!(states, copy(mlb.distribution.particles.v[1, :]))
        end
        @test matches_trajectory(states)
        @test int.step_count == 10
        @test isapprox(int.t, 10 * ΔT; rtol = 8 * eps(Float64))

        # `run!(int, 10)` reaches the exact same final state
        mlb2, _ = seeded_setup()
        int2 = CollisionIntegrator(mlb2, ΔT; scheme = MidpointScheme(), abstol = abstol_float64())
        dist = run!(int2, 10)
        @test dist === mlb2.distribution
        @test mlb2.distribution.particles.v[1, :] == states[end]
        @test int2.step_count == 10
    end

    @testset "run! zero steps, negative steps, and HDF5 output" begin
        for T in (Float32, Float64)
            abstol = T == Float32 ? abstol_float32() : abstol_float64()
            dt = T(ΔT)

            # Zero-step run! returns cleanly without mutating state or calling the solver
            mlb0, v0 = metriplectic_setup(T; ν = T(NaN))
            int0 = CollisionIntegrator(mlb0, dt; abstol, extrapolate = false)
            @test run!(int0, 0) === mlb0.distribution
            @test eltype(mlb0.distribution.particles.v) === T
            @test mlb0.distribution.particles.v[1, :] == v0
            @test int0.step_count == 0
            @test int0.t === zero(T)

            @test_throws r"^ArgumentError: run!: nsteps must be non-negative" run!(int0, -1)

            # HDF5 output for 1D and 2D
            mlb1, v1_0 = metriplectic_setup(T)
            int1 = CollisionIntegrator(mlb1, dt; abstol)
            h5_1 = joinpath(mktempdir(), "collision_1d_$(T).hdf5")
            @test run!(int1, h5_1, 3) === mlb1.distribution
            z1 = h5read(h5_1, "z")
            t1 = h5read(h5_1, "t")
            @test eltype(z1) === T
            @test eltype(t1) === T
            @test eltype(mlb1.distribution.particles.v) === T
            @test size(z1) == (N, 4)
            @test length(t1) == 4
            @test z1[:, 1] == v1_0
            @test z1[:, end] == mlb1.distribution.particles.v[1, :]
            @test z1[:, end] != v1_0
            @test isapprox(t1, T[0, dt, 2dt, 3dt]; rtol = 8 * eps(T))

            mlb2, v2_0 = metriplectic_setup_2d(T)
            abstol_2d = T == Float32 ? T(2e-4) : T(1e-12)
            int2 = CollisionIntegrator(
                mlb2, dt; scheme = DiscreteGradientScheme(AVFGradient(3)),
                abstol = abstol_2d)
            h5_2 = joinpath(mktempdir(), "collision_2d_$(T).hdf5")
            @test run!(int2, h5_2, 2) === mlb2.distribution
            z2 = h5read(h5_2, "z")
            t2 = h5read(h5_2, "t")
            @test eltype(z2) === T
            @test eltype(t2) === T
            @test eltype(mlb2.distribution.particles.v) === T
            @test size(z2) == (2, size(v2_0, 2), 3)
            @test z2[:, :, 1] == v2_0
            @test z2[:, :, end] == mlb2.distribution.particles.v
            @test z2[:, :, end] != v2_0
            @test isapprox(t2, T[0, dt, 2dt]; rtol = 8 * eps(T))

            # Zero-step HDF5 run writes initial condition only without calling solver
            h5_0 = joinpath(mktempdir(), "collision_0_$(T).hdf5")
            @test run!(int0, h5_0, 0) === mlb0.distribution
            z0 = h5read(h5_0, "z")
            t0 = h5read(h5_0, "t")
            @test eltype(z0) === T
            @test eltype(t0) === T
            @test z0[:, 1] == v0
            @test size(z0) == (N, 1)
            @test t0 == T[0]
            @test_throws r"^ArgumentError: run!: nsteps must be non-negative" run!(
                int0, h5_0, -2)
            @test_throws r"^ArgumentError: run!: nsteps must be less than typemax" run!(
                int0, h5_0, typemax(Int))
            @test_throws r"^ArgumentError: run!: nsteps must be less than typemax" run!(
                int0, h5_0, Int128(typemax(Int)) + 1)
        end
    end

    # Steady-state allocations from step 4 onward: ≤ 1 KiB in Float32 and Float64 for both
    # MidpointScheme and AVFGradient DiscreteGradientScheme, with allocating > 1 KiB controls.
    @testset "CollisionIntegrator allocates ≤ 1 KiB at step ≥ 4, $T" for T in (Float32, Float64)
        for n in (64, 256)
            mlb, _ = metriplectic_setup(T, n)
            abstol = 3.0e-16 * sqrt(n) * eps(T) / eps(Float64)
            int = CollisionIntegrator(mlb, T(ΔT); scheme = MidpointScheme(), abstol)
            # Run startup steps 1..3 so step 4 (warmup) and steps 5..9 (measured) run in steady state
            run!(int, 3)
            @test int.step_count == 3
            bytes = integrator_step_bytes(int)
            @test int.step_count == 9
            if Base.JLOptions().code_coverage == 0
                @test bytes ≤ 1024
            end
        end

        # Positive control for MidpointScheme: startup step (ODEProblem guess) on fresh integrators allocates > 1 KiB
        abstol_ctrl = T == Float32 ? abstol_float32() : abstol_float64()
        n_samples = 5
        ctrls = [CollisionIntegrator(metriplectic_setup(T, 64)[1], T(ΔT);
                     scheme = MidpointScheme(), abstol = abstol_ctrl)
                 for _ in 1:(n_samples + 1)]
        idx = Ref(0)
        @test min_allocated(n_samples, (cs, i) -> step!(cs[i[] += 1]), ctrls, idx) > 1024

        # AVFGradient(5) and GonzalezGradient DiscreteGradientScheme in 1D and 2D
        for setup_fn in (metriplectic_setup, metriplectic_setup_2d)
            dt_dg = setup_fn === metriplectic_setup_2d ? T(1e-4) : T(ΔT)
            mlb_dg, _ = setup_fn(T; bracket = DoughertyBracket())
            abstol_dg = T == Float32 ? T(2e-4) : T(1e-12)
            int_dg = CollisionIntegrator(mlb_dg, dt_dg;
                scheme = DiscreteGradientScheme(AVFGradient(5)), abstol = abstol_dg)
            run!(int_dg, 3)
            bytes_dg = integrator_step_bytes(int_dg)
            if Base.JLOptions().code_coverage == 0
                @test bytes_dg ≤ 1024
            end

            mlb_gz, _ = setup_fn(T; bracket = DoughertyBracket())
            int_gz = CollisionIntegrator(mlb_gz, dt_dg;
                scheme = DiscreteGradientScheme(GonzalezGradient()), abstol = abstol_dg)
            run!(int_gz, 3)
            if Base.JLOptions().code_coverage == 0
                @test integrator_step_bytes(int_gz) ≤ 1024
            end
        end
    end

    @testset "abstol, reltol, extrapolate, and custom methods" begin
        for T in (Float32, Float64)
            _, v0 = metriplectic_setup(T)
            dt = T(ΔT)
            abstol = T == Float32 ? abstol_float32() : abstol_float64()
            reltol_val = T == Float32 ? T(1e-4) : T(1e-6)

            # reltol active with abstol = 0
            mlb_r, _ = metriplectic_setup(T)
            int_r = CollisionIntegrator(
                mlb_r, dt; abstol = zero(T), reltol = reltol_val, extrapolate = false)
            res_r = step!(int_r)
            @test res_r.residual isa T
            @test res_r.iterations ≥ 1
            @test eltype(mlb_r.distribution.particles.v) === T
            @test mlb_r.distribution.particles.v[1, :] != v0

            # Non-convergence with abstol = 0 and reltol > 0 names reltol rather than abstol = 0
            mlb_rf, _ = metriplectic_setup(T)
            int_rf = CollisionIntegrator(
                mlb_rf, dt; abstol = zero(T), reltol = T(1e-12), max_iters = 1,
                extrapolate = false)
            err_rf = try
                step!(int_rf)
                nothing
            catch e
                e
            end
            @test err_rf isa ErrorException
            msg_rf = err_rf === nothing ? "" : sprint(showerror, err_rf)
            @test occursin("reltol =", msg_rf)
            @test !occursin("abstol =", msg_rf)

            # extrapolate = false matches extrapolate = true fixed point
            mlb_e, _ = metriplectic_setup(T)
            int_e = CollisionIntegrator(mlb_e, dt; abstol, extrapolate = true)
            res_e = step!(int_e)
            mlb_ne, _ = metriplectic_setup(T)
            int_ne = CollisionIntegrator(mlb_ne, dt; abstol, extrapolate = false)
            res_ne = step!(int_ne)
            @test res_e.residual isa T && res_ne.residual isa T
            @test eltype(mlb_e.distribution.particles.v) === T
            @test eltype(mlb_ne.distribution.particles.v) === T
            @test maximum(abs,
                mlb_e.distribution.particles.v[1, :] .-
                mlb_ne.distribution.particles.v[1, :]) ≤
                  10 * abstol

            # Custom Jacobian-free and Jacobian-requiring methods
            for m in (GeometricSolvers.Picard(), GeometricSolvers.Broyden(4),
                GeometricSolvers.Newton())
                mlb_m, _ = metriplectic_setup(T)
                int_m = CollisionIntegrator(mlb_m, dt; abstol, method = m)
                res_m = step!(int_m)
                v_m = mlb_m.distribution.particles.v[1, :]
                @test res_m.residual isa T
                @test eltype(v_m) === T
                @test norm(step_residual(v_m, v0, mlb_m, T)) ≤ abstol
                if T === Float64
                    @test maximum(abs, v_m .- REFERENCE_V) ≤ abstol
                end
            end
        end
    end

    @testset "refused CollisionIntegrator arguments" begin
        mlb64, v0_64 = metriplectic_setup(Float64)
        mlb32, v0_32 = metriplectic_setup(Float32)

        for Δt_bad in (0.0, -1e-3, NaN, Inf, -Inf)
            @test_throws r"^ArgumentError: CollisionIntegrator: Δt" CollisionIntegrator(
                mlb64, Δt_bad; abstol = 1e-12)
        end
        # Float64 Δt underflowing to 0.0f0 or overflowing to Inf32 in Float32
        for Δt_bad in (1e-50, 1e300)
            @test_throws r"^ArgumentError: CollisionIntegrator: Δt" CollisionIntegrator(
                mlb32, Δt_bad; abstol = 1.0f-4)
        end
        for abstol_bad in (-1e-12, NaN, Inf, -Inf)
            @test_throws r"^ArgumentError: CollisionIntegrator: abstol" CollisionIntegrator(
                mlb64, ΔT; abstol = abstol_bad)
        end
        @test_throws r"^ArgumentError: CollisionIntegrator: abstol" CollisionIntegrator(
            mlb64, ΔT; abstol = 0.0, reltol = 0.0)
        for reltol_bad in (-1e-6, NaN, Inf, -Inf)
            @test_throws r"^ArgumentError: CollisionIntegrator: reltol" CollisionIntegrator(
                mlb64, ΔT; abstol = 1e-12, reltol = reltol_bad)
        end
        # Positive sub-threshold tolerance narrowing to zero in Float32 while the other is positive
        @test_throws r"^ArgumentError: CollisionIntegrator: abstol .* underflows to zero" CollisionIntegrator(
            mlb32, Float32(ΔT); abstol = 1e-50, reltol = 1.0f-4)
        @test_throws r"^ArgumentError: CollisionIntegrator: reltol .* underflows to zero" CollisionIntegrator(
            mlb32, Float32(ΔT); abstol = 1.0f-4, reltol = 1e-50)
        @test_throws r"^ArgumentError: CollisionIntegrator: max_iters" CollisionIntegrator(
            mlb64, ΔT; abstol = 1e-12, max_iters = 0)
        @test_throws r"^ArgumentError: CollisionIntegrator: max_iters" CollisionIntegrator(
            mlb64, ΔT; abstol = 1e-12, max_iters = -3)

        # Invalid particle weights (≤ 0, NaN, Inf) are refused at construction and on step!
        for T in (Float32, Float64), bad_w in (zero(T), -one(T), T(NaN), T(Inf))

            mlb_w, v0_w = metriplectic_setup(T)
            mlb_w.distribution.particles.w[1, 1] = bad_w
            @test_throws r"^ArgumentError: the weight of particle 1" CollisionIntegrator(
                mlb_w, T(ΔT))
            @test mlb_w.distribution.particles.v[1, :] == v0_w

            # Weight corrupted after construction is refused by step! without mutating state
            for sch in (MidpointScheme(), DiscreteGradientScheme(GonzalezGradient()))
                mlb_s, v0_s = metriplectic_setup(T)
                int_s = CollisionIntegrator(mlb_s, T(ΔT); scheme = sch)
                mlb_s.distribution.particles.w[1, 1] = bad_w
                @test_throws r"^ArgumentError: the weight of particle 1" step!(int_s)
                @test mlb_s.distribution.particles.v[1, :] == v0_s
                @test int_s.step_count == 0
            end
        end

        # Contradictory scheme/gradient/extrapolate combinations
        @test_throws r"^ArgumentError: CollisionIntegrator: MidpointScheme does not use a discrete gradient" CollisionIntegrator(
            mlb64, ΔT; scheme = MidpointScheme(), gradient = GonzalezGradient())
        @test_throws r"^ArgumentError: CollisionIntegrator: pass `gradient` either inside DiscreteGradientScheme" CollisionIntegrator(
            mlb64, ΔT; scheme = DiscreteGradientScheme(GonzalezGradient()),
            gradient = AVFGradient(3))
        @test_throws r"^ArgumentError: CollisionIntegrator: DiscreteGradientScheme does not support extrapolation" CollisionIntegrator(
            mlb64, ΔT; scheme = DiscreteGradientScheme(GonzalezGradient()), extrapolate = true)

        # Jacobian-requiring method refused on DiscreteGradientScheme
        for bad_method in (GeometricSolvers.Newton(),
            GeometricSolvers.Fallback(GeometricSolvers.Anderson(4), GeometricSolvers.Newton()))
            @test_throws r"^ArgumentError: CollisionIntegrator: the fixed-point solve evaluates no Jacobian" CollisionIntegrator(
                mlb64, ΔT; scheme = DiscreteGradientScheme(GonzalezGradient()),
                abstol = 1e-12, method = bad_method)
        end

        # Empty particle list throws DomainError before constructing a zero-length solver
        vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
        pdist0 = ParticleDistribution(1, 1, ParticleList(zeros(Float64, 3, 0); variables = vars))
        mlb0 = MetriplecticLenardBernstein(pdist0, mlb64.entropy)
        @test_throws r"^DomainError with .*:\nCollisionIntegrator: state array must not be empty$" CollisionIntegrator(
            mlb0, ΔT; abstol = 1e-12)

        @test mlb64.distribution.particles.v[1, :] == v0_64
        @test mlb32.distribution.particles.v[1, :] == v0_32
    end

    @testset "the vector field takes dual numbers" begin
        mlb, v0 = metriplectic_setup(Float64)
        function field(v)
            v̇ = similar(v)
            VM.collisional_vectorfield!(v̇, v, mlb)
            return v̇
        end
        v = 0.99 .* v0
        dual = field(ForwardDiff.Dual.(v, v))
        @test isapprox(ForwardDiff.value.(dual), field(v); rtol = 64 * eps(Float64))
        h = 1e-6
        central = (field((1 + h) .* v) .- field((1 - h) .* v)) ./ 2h
        @test isapprox(ForwardDiff.partials.(dual, 1), central; rtol = 1e-6)
    end

    @testset "the buffered spline value is the point evaluation" begin
        for bc in (Free(), Dirichlet())
            b = BSplineBasis(UniformMesh(NKNOT - 1, -2.0 .. 2.0), 3, bc)
            c = collect(range(1.0, 2.0; length = nbasis(b)))
            values = zeros(local_width(b))
            for x in (-2.0, -1.9, -0.3, 1.95, 2.0)
                @test VM._spline_value!(values, b, c, x) == evaluate(b, c, x)
            end
        end
    end

    # Multi-seed convergence regression guard: shifted-normal particles with both brackets
    # converge across seeds where unaccelerated Picard fails.
    @testset "shifted-normal multi-seed convergence" begin
        for bracket in (DoughertyBracket(), JeyakumarBracket())
            for seed in 1:5
                rng = StableRNG(seed)
                npart = 200
                vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
                pdist = ParticleDistribution(
                    1, 1, ParticleList(zeros(Float64, 3, npart); variables = vars))
                v0 = 2.0 .+ randn(rng, npart)
                pdist.particles.v[1, :] .= v0
                pdist.particles.w[1, :] .= 1.0 / npart
                axis = BSplineBasis(UniformMesh(38, -10.0 .. 10.0), 3, Free())
                sdist = SplineDistribution(
                    1, 1, axis, SplineQuadrature(axis), zeros(Float64, nbasis(axis)))
                mlb = MetriplecticLenardBernstein(
                    pdist, CollisionEntropy(sdist); ν = 1.0, bracket)
                abstol = 8 * eps(Float64) * norm(v0)
                int = CollisionIntegrator(mlb, 8e-4; scheme = MidpointScheme(), abstol)
                run!(int, 63)
                vn = mlb.distribution.particles.v[1, :]
                w = vec(pdist.particles.w)
                E0 = dot(w, v0 .^ 2) / 2
                E1 = dot(w, vn .^ 2) / 2
                @test abs(E1 - E0) / E0 ≤ 1e-12
                @test abs(dot(w, vn) - dot(w, v0)) ≤ 1e-12 * abs(dot(w, v0))
            end
        end
    end

    # Trial `DomainError` handling in `MidpointScheme` for `MetriplecticLenardBernstein`:
    # a trial outside the velocity domain writes `NaN` into the residual and records the error so
    # `Fallback` or a globalized Newton method can recover; if all members fail, the recorded
    # `DomainError` is rethrown and state/history remain untouched.
    @testset "a trial outside the velocity domain" begin
        newton = GeometricSolvers.Newton()
        backtracking = GeometricSolvers.Newton(;
            globalization = GeometricSolvers.Backtracking())
        levenberg = GeometricSolvers.Newton(;
            globalization = GeometricSolvers.LevenbergMarquardt())

        @testset "a globalized Newton step backs off where the full step leaves the domain" begin
            abstol = 1.0e-12
            cases = ((2.1, 5.0, 0.02), (3.0, 50.0, -0.01), (3.0, 70.0, 0.01))
            globalizations = (GeometricSolvers.DogLeg(),
                GeometricSolvers.LevenbergMarquardt(), GeometricSolvers.StrongWolfe())
            for (d, ν, s) in cases
                mlb_ref, v0 = metriplectic_setup(Float64, N; ν = ν, domain = d)
                vm = (1 - s) .* v0
                guess = 5 .* vm .- 4 .* v0
                J = ForwardDiff.jacobian(x -> step_residual(x, v0, mlb_ref, Float64), guess)
                trial = guess .- J \ step_residual(guess, v0, mlb_ref, Float64)
                @test maximum(abs, (trial .+ v0) ./ 2) > d

                int_ref = CollisionIntegrator(mlb_ref, ΔT; abstol)
                copyto!(int_ref.state_prev, vm)
                int_ref.step_count = 3
                step!(int_ref)
                root = copy(mlb_ref.distribution.particles.v[1, :])
                @test maximum(abs, root .- v0) > 0.05

                for g in globalizations
                    mlb_g, _ = metriplectic_setup(Float64, N; ν = ν, domain = d)
                    int_g = CollisionIntegrator(mlb_g, ΔT; abstol,
                        method = GeometricSolvers.Newton(; globalization = g))
                    copyto!(int_g.state_prev, vm)
                    int_g.step_count = 3
                    step!(int_g)
                    @test maximum(abs, mlb_g.distribution.particles.v[1, :] .- root) ≤
                          100 * abstol
                end
            end
        end

        @testset "a failed globalized solve throws the DomainError of its trials" begin
            cases = ((levenberg, 2.1, 1.0e4, 0.0),
                (levenberg, 2.0, 1.0e6, 0.0),
                (backtracking, 2.1, 5.0, 0.02),
                (backtracking, 3.0, 50.0, -0.01),
                (backtracking, 3.0, 70.0, 0.01))
            for (method, d, ν, s) in cases
                mlb, v0 = metriplectic_setup(Float64, N; ν = ν, domain = d)
                vm = (1 - s) .* v0
                int = CollisionIntegrator(mlb, ΔT; abstol = 1.0e-12, method)
                copyto!(int.state_prev, vm)
                int.step_count = 3
                caught = try
                    step!(int)
                    nothing
                catch e
                    e
                end
                @test caught isa DomainError
                @test caught isa DomainError && caught.val == (-d .. d) &&
                      occursin(r"^[0-9]+ of 64 particles left the velocity domain\.", caught.msg)
                @test mlb.distribution.particles.v[1, :] == v0
                @test int.step_count == 3
            end
        end

        @testset "the default method runs its second member after the first leaves the domain" begin
            mlb_first, v0 = metriplectic_setup(Float64, N; ν = 20.0, domain = 2.1)
            abstol = abstol_float64()
            first_member, second_member = VM._MLB_DEFAULT_METHOD.members
            int_first = CollisionIntegrator(mlb_first, ΔT; abstol, method = first_member,
                extrapolate = false)
            caught = try
                step!(int_first)
                nothing
            catch e
                e
            end
            @test caught isa DomainError
            @test mlb_first.distribution.particles.v[1, :] == v0

            mlb_def, _ = metriplectic_setup(Float64, N; ν = 20.0, domain = 2.1)
            int_def = CollisionIntegrator(mlb_def, ΔT; abstol, extrapolate = false)
            step!(int_def)
            @test int_def.domain_error[] isa DomainError

            mlb_sec, _ = metriplectic_setup(Float64, N; ν = 20.0, domain = 2.1)
            int_sec = CollisionIntegrator(mlb_sec, ΔT; abstol, method = second_member,
                max_iters = 500, extrapolate = false)
            step!(int_sec)
            @test maximum(abs,
                mlb_def.distribution.particles.v[1, :] .-
                mlb_sec.distribution.particles.v[1, :]) ≤
                  10 * abstol
            @test maximum(abs, mlb_def.distribution.particles.v[1, :] .- v0) > 0.05
        end

        @testset "a solve without a valid iterate throws the model's DomainError" begin
            for method in (newton, backtracking, VM._MLB_DEFAULT_METHOD)
                mlb, v0 = metriplectic_setup(Float64, N; ν = 20.0, domain = 2.1)
                vm = 1.04 .* v0          # the guess 5 vm − 4 v0 = 1.2 v0 reaches ±2.4
                int = CollisionIntegrator(mlb, ΔT; abstol = 1.0e-12, method)
                copyto!(int.state_prev, vm)
                int.step_count = 3
                caught = try
                    step!(int)
                    nothing
                catch e
                    e
                end
                @test caught isa DomainError
                @test caught !== nothing &&
                      startswith(caught.msg, "4 of 64 particles left the velocity domain.")
                @test mlb.distribution.particles.v[1, :] == v0
                @test int.step_count == 3
            end
        end

        @testset "an accepted state outside the domain throws DomainError without mutating state" begin
            for method in (backtracking, VM._MLB_DEFAULT_METHOD)
                mlb, v0 = metriplectic_setup(Float64, N; ν = 1.0e4, domain = 2.1)
                int = CollisionIntegrator(
                    mlb, ΔT; abstol = 1.0e10, method, extrapolate = false)
                caught = try
                    step!(int)
                    nothing
                catch e
                    e
                end
                @test caught isa DomainError
                @test caught !== nothing &&
                      occursin("particles left the velocity domain", caught.msg)
                @test mlb.distribution.particles.v[1, :] == v0
                @test int.step_count == 0
            end
        end
    end
end
