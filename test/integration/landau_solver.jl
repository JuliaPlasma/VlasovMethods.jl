import GeometricSolvers
using LinearAlgebra: dot
using ParticleMethods: ParticleList
using SimpleSplines: TensorProductQuadrature
using Test
using VlasovMethods

const VM = VlasovMethods

include("../helpers/allocation_barriers.jl")

# No other test calls `Picard_iterate_Landau_nls!`. It is called on both sides of its
# `ti ≥ 4` branch, so an undefined global in either branch throws here.
function landau_solver_setup(::Type{T} = Float64) where {T}
    n1 = 16
    npart = n1^2
    vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, npart); variables = vars))
    # Cell centres inside the velocity domain, so the projected density stays positive.
    g = [T(-2) + (T(i) - T(1) / 2) * T(4) / n1 for i in 1:n1]
    pdist.particles.v[1, :] .= repeat(g; outer = n1)
    pdist.particles.v[2, :] .= repeat(g; inner = n1)
    pdist.particles.w[1, :] .= one(T) / npart

    axis = BSplineBasis(UniformMesh(8, T(-2) .. T(2)), 3, Free())
    B = TensorProductBasis((axis, axis))
    sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    return Landau(pdist, CollisionEntropy(sdist)), copy(pdist.particles.v)
end

# One step at `ti` and `Δt = 1e-6`, with `stdout` redirected into a file; returns what the step
# returns, what it wrote to the file, and the residuals of its debug messages.
function landau_step(landau, v_prev::AbstractMatrix{T}, ti) where {T}
    rhs_prev = zeros(T, 2, size(v_prev, 2), 2)
    path = tempname()
    logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    sol = open(path, "w") do io
        redirect_stdout(io) do
            Base.CoreLogging.with_logger(logger) do
                VM.Picard_iterate_Landau_nls!(
                    landau, T(1e-6), ti, zero(T), v_prev, copy(v_prev),
                    rhs_prev; abstol = 1e-12)
            end
        end
    end
    residuals = [r.kwargs[:residual]
                 for r in logger.logs if r.message == "Landau Picard residual"]
    return sol, read(path, String), residuals
end

# The kinetic energy `½ Σ_α w_α ‖v_α‖₂²` and the momentum `Σ_α w_α v_α`.
landau_energy(v, w) = sum(w .* vec(sum(abs2, v; dims = 1))) / 2
landau_momentum(v, w) = v * w

@testset "the Landau Picard solver runs" begin
    landau1, v_prev1 = landau_solver_setup()
    sol1, out1, res1 = landau_step(landau1, v_prev1, 1)
    landau4, v_prev4 = landau_solver_setup()
    sol4, out4, res4 = landau_step(landau4, v_prev4, 4)

    for sol in (sol1, sol4)
        @test sol isa NamedTuple{(:iterations, :residual)}
        @test sol.iterations ≥ 1
        @test sol.residual ≤ 1e-12
    end

    # the step moves the particles, from the midpoint guess of `ti < 4` and from the Hermite
    # guess of `ti ≥ 4`
    @test landau1.dist.particles.v != v_prev1
    @test landau4.dist.particles.v != v_prev4

    # The first residual tells the two guesses apart. With `v_prev_2 == v_prev` and
    # `rhs_prev == 0`, the Hermite guess is `v_prev`, whose residual is `Δt ‖f(v_prev)‖∞` up to
    # the rounding of `v_prev + Δt f` (relative `eps · ‖v‖∞ / (Δt ‖f‖∞)`, about 1e-10 here).
    # The guess of `ti < 4`, the midpoint extrapolation, has a residual below a hundredth of that
    # (measured 8.2e-15 against 5.9e-6), so it meets `abstol` at the first evaluation.
    landau0, _ = landau_solver_setup()
    f0 = similar(v_prev1)
    VM.collisional_vectorfield!(f0, v_prev1, (dist = landau0.dist, ent = landau0.entropy), landau0)
    @test isapprox(res4[1], 1e-6 * maximum(abs, f0); rtol = 1e-8)
    @test res1[1] ≤ 1e-2 * 1e-6 * maximum(abs, f0)
    @test sol1.iterations == 1
    @test length(res1) == 1

    # nothing is written to `stdout`
    @test isempty(out1)
    @test isempty(out4)
end

@testset "the step converges and conserves" begin
    Δt, abstol = 1e-3, 1e-12
    landau, v_prev = landau_solver_setup()
    w = vec(landau.dist.particles.w)
    rhs_prev = zeros(2, size(v_prev, 2), 2)
    sol = VM.Picard_iterate_Landau_nls!(landau, Δt, 4, 0.0, v_prev, copy(v_prev), rhs_prev;
        abstol)
    v_new = landau.dist.particles.v
    f = rhs_prev[:, :, 1]

    @test sol.residual ≤ abstol
    @test sol.iterations ≤ 20
    @test v_new != v_prev
    # the accepted state is the update of the stored derivative
    @test v_new == v_prev .+ Δt .* f

    # momentum: every Picard update `v_prev + Δt f` keeps `Σ w v` to round-off
    vnorms = sum(w .* vec(sqrt.(sum(abs2, v_prev; dims = 1))))
    @test all(abs.(landau_momentum(v_new, w) .- landau_momentum(v_prev, w)) .≤
              64 * eps() * vnorms)

    # energy: with `r_k = v_k − v_new` and `v_new − v_prev = Δt f_k`, where `f_k` is the vector
    # field at the midpoint `m_k = (v_k + v_prev)/2`,
    #   E(v_new) − E(v_prev) = Σ w (v_new − v_prev)·(v_new + v_prev)/2
    #                        = Δt Σ w f_k·(m_k − r_k/2) = −(Δt/2) Σ w f_k·r_k,
    # because `Σ w f·m = 0` for the vector field at its own midpoint. So the drift is at most
    # `(Δt/2) · abstol · Σ w ‖f_k‖₁`, plus the round-off of the two energies.
    E = landau_energy(v_prev, w)
    bound = Δt / 2 * abstol * sum(w .* vec(sum(abs, f; dims = 1))) + 64 * eps() * E
    @test abs(landau_energy(v_new, w) - E) ≤ bound

    # the identity behind the bound: `Σ w f(v)·v = 0` for the Landau vector field at `v`
    params = (dist = landau.dist, ent = landau.entropy)
    fv = similar(v_prev)
    VM.collisional_vectorfield!(fv, v_prev, params, landau)
    @test abs(sum(w .* vec(sum(fv .* v_prev; dims = 1)))) ≤
          64 * eps() * sum(w .* vec(sum(abs.(fv .* v_prev); dims = 1)))

    # the control: five Picard iterations and the last iterate kept, as a fixed loop takes them.
    # With `v_prev_2 == v_prev` and `rhs_prev == 0`, the Hermite guess is `v_prev`.
    v, g = copy(v_prev), similar(v_prev)
    VM.collisional_vectorfield!(g, (v .+ v_prev) ./ 2, params, landau)
    for _ in 1:5
        v .= v_prev .+ Δt .* g
        VM.collisional_vectorfield!(g, (v .+ v_prev) ./ 2, params, landau)
    end
    @test abs(landau_energy(v, w) - E) > bound
end

# The entropy `S_h = ∫ f_s log |f_s|` of the projection of `v`, and its rate `−ν Jᵀ L J` under the
# vector field at `v`, from the `J` and the `L` that one evaluation leaves in the cache.
function landau_entropy(v, landau)
    cache = landau.cache[eltype(v)]
    VM._projection!(cache.rhs, cache.vals, cache.mwork, v, landau.dist, cache.sdist)
    return CollisionEntropy(cache.sdist)()
end
function landau_entropy_rate(v, landau)
    VM.collisional_vectorfield!(similar(v), v, nothing, landau)
    cache = landau.cache[eltype(v)]
    return -landau.ν * dot(cache.J, cache.L * cache.J)
end

# `nsteps` steps of `Δt` from the fixture, each solved to `abstol`: the velocities before each
# step and after the last, and the solver's results.
function landau_run(nsteps, Δt; abstol = 1e-12, ν = 1.0)
    landau, v0 = landau_solver_setup()
    landau = Landau(landau.dist, landau.entropy; ν)
    rhs_prev = zeros(2, size(v0, 2), 2)
    vs = [copy(v0)]
    sols = map(1:nsteps) do n
        sol = VM.Picard_iterate_Landau_nls!(landau, Δt, n, n * Δt, vs[end],
            vs[max(1, end - 1)], rhs_prev; abstol)
        push!(vs, copy(landau.dist.particles.v))
        sol
    end
    return landau, vs, sols
end

@testset "a run conserves the momentum and the energy and dissipates the entropy" begin
    Δt, abstol, ν = 1e-3, 1e-12, 0.7
    landau, vs, sols = landau_run(20, Δt; abstol, ν)
    w = vec(landau.dist.particles.w)
    v0 = vs[1]
    @test all(sol -> sol.residual ≤ abstol, sols)
    @test vs[end] != v0

    # the mass is the sum of the weights, which no step changes
    @test landau.dist.particles.w == fill(1 / length(w), 1, length(w))
    momentum_bound = 64 * eps() * sum(w .* vec(sqrt.(sum(abs2, v0; dims = 1))))
    Ebound = 64 * eps() * landau_energy(v0, w)
    for n in 1:20
        vn, v1 = vs[n], vs[n + 1]
        # each step: the momentum to rounding, and the energy to the bound of
        # "the step converges and conserves", `(Δt/2) abstol Σ w ‖f‖₁` for `f = (v1 − vn)/Δt`
        @test all(abs.(landau_momentum(v1, w) .- landau_momentum(vn, w)) .≤ momentum_bound)
        Ebound += Δt / 2 * abstol * sum(w .* vec(sum(abs, (v1 .- vn) ./ Δt; dims = 1)))

        # the entropy falls at each step, at the rate `−ν Jᵀ L J ≤ 0` of the vector field at the
        # midpoint up to the truncation error of the midpoint rule, `O(Δt²)` relative: measured
        # at 6.0e-6 to 6.2e-6 for Δt = 1e-3 and 1.5e-6 for Δt = 5e-4
        ΔS = landau_entropy(v1, landau) - landau_entropy(vn, landau)
        @test ΔS < 0
        @test abs(ΔS / (Δt * landau_entropy_rate((vn .+ v1) ./ 2, landau)) - 1) ≤ 1e-4
    end
    @test all(abs.(landau_momentum(vs[end], w) .- landau_momentum(v0, w)) .≤
              20 * momentum_bound)
    @test abs(landau_energy(vs[end], w) - landau_energy(v0, w)) ≤ Ebound

    # the truncation error of the entropy is second order: half the step, a quarter the error
    errs = map((1e-3, 5e-4)) do h
        model, (vn, v1), _ = landau_run(1, h; abstol, ν)
        ΔS = landau_entropy(v1, model) - landau_entropy(vn, model)
        abs(ΔS / (h * landau_entropy_rate((vn .+ v1) ./ 2, model)) - 1)
    end
    @test 3.5 ≤ errs[1] / errs[2] ≤ 4.5
end

@testset "the Hermite guess is third order in Δt" begin
    # The residual of the first evaluation of a step is the error of its guess, to first order.
    # At the same time `t = 8e-3`, halving `Δt` divides a third-order guess error by 8, and the
    # second-order error of a guess that takes the midpoint fields as endpoint derivatives by 4.
    function guess_residual(nsteps, Δt)
        logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
        Base.CoreLogging.with_logger(() -> landau_run(nsteps, Δt; ν = 0.7), logger)
        firsts = [r.kwargs[:residual]
                  for r in logger.logs
                  if r.message == "Landau Picard residual" && r.kwargs[:iteration] == 0]
        @test length(firsts) == nsteps
        return firsts[end]
    end
    ratio = guess_residual(8, 1e-3) / guess_residual(16, 5e-4)
    @test 6 ≤ ratio ≤ 11
end

@testset "the residuals are debug messages" begin
    landau, v_prev = landau_solver_setup()
    Δt, abstol = 1e-3, 1e-12
    logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    sol = Base.CoreLogging.with_logger(logger) do
        VM.Picard_iterate_Landau_nls!(landau, Δt, 4, 0.0, v_prev, copy(v_prev),
            zeros(2, size(v_prev, 2), 2); abstol)
    end
    records = filter(r -> r.message == "Landau Picard residual", logger.logs)
    # one message per vector-field evaluation, with its iterate's max-norm residual
    @test length(records) == sol.iterations
    @test all(r -> r.level == Base.CoreLogging.Debug, records)
    @test [r.kwargs[:iteration] for r in records] == 0:(sol.iterations - 1)
    @test records[end].kwargs[:residual] == sol.residual
    @test sol.residual ≤ abstol

    # Under plain Picard, every earlier evaluation stays above `abstol` before termination.
    landau_p, v_prev_p = landau_solver_setup()
    logger_p = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    sol_p = Base.CoreLogging.with_logger(logger_p) do
        VM.Picard_iterate_Landau_nls!(landau_p, Δt, 4, 0.0, v_prev_p, copy(v_prev_p),
            zeros(2, size(v_prev_p, 2), 2); abstol, method = GeometricSolvers.Picard())
    end
    records_p = filter(r -> r.message == "Landau Picard residual", logger_p.logs)
    @test length(records_p) == sol_p.iterations
    @test all(r -> r.kwargs[:residual] > abstol, records_p[1:(end - 1)])
    @test records_p[end].kwargs[:residual] == sol_p.residual
    # With `v_prev_2 == v_prev` and `rhs_prev == 0`, the guess is `v_prev`, so its residual is
    # the max-norm of `Δt f(v_prev)`, up to the rounding of `v_prev + Δt f` (relative
    # `eps · ‖v‖∞ / (Δt ‖f‖∞)`, about 1e-13 here).
    landau0, _ = landau_solver_setup()
    f0 = similar(v_prev)
    VM.collisional_vectorfield!(f0, v_prev, (dist = landau0.dist, ent = landau0.entropy), landau0)
    @test isapprox(records[1].kwargs[:residual], Δt * maximum(abs, f0); rtol = 1e-10)
end

@testset "the step shifts the stored vector fields" begin
    landau, v_prev = landau_solver_setup()
    Δt = 1e-6
    rhs_prev = zeros(2, size(v_prev, 2), 2)
    rhs_prev[:, :, 1] .= 1
    rhs_prev[:, :, 2] .= 2
    VM.Picard_iterate_Landau_nls!(landau, Δt, 4, 0.0, v_prev, copy(v_prev), rhs_prev;
        abstol = 1e-12)
    # the accepted vector field enters column 1, and column 1 moves to column 2
    @test landau.dist.particles.v == v_prev .+ Δt .* rhs_prev[:, :, 1]
    @test all(==(1), rhs_prev[:, :, 2])
end

@testset "no convergence throws" begin
    # At Δt = 1e-2 the residuals of this fixture do not fall, and the 13th evaluation meets
    # particles that left [−2, 2]², so plain Picard with `max_iters = 10` stays below 13.
    landau, v_prev = landau_solver_setup()
    rhs_prev = zeros(2, size(v_prev, 2), 2)
    logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    err = Base.CoreLogging.with_logger(logger) do
        try
            VM.Picard_iterate_Landau_nls!(landau, 1e-2, 4, 0.0, v_prev, copy(v_prev),
                rhs_prev; abstol = 1e-12, max_iters = 10, method = GeometricSolvers.Picard())
            nothing
        catch e
            e
        end
    end
    # `max_iters` vector-field evaluations, each with its residual
    @test count(r -> r.message == "Landau Picard residual", logger.logs) == 10
    @test err isa ErrorException
    @test occursin("did not converge", err.msg)
    @test occursin("in 10 vector-field evaluations", err.msg)
    # the message names the last residual
    @test occursin(string(logger.logs[end].kwargs[:residual]), err.msg)
    @test landau.dist.particles.v == v_prev
    @test all(iszero, rhs_prev)

    # With the default Anderson fallback and a tight budget, non-convergence also throws and leaves
    # the particle velocities and stored right-hand sides unchanged.
    landau2, v_prev2 = landau_solver_setup()
    rhs_prev2 = zeros(2, size(v_prev2, 2), 2)
    logger2 = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    err2 = Base.CoreLogging.with_logger(logger2) do
        try
            VM.Picard_iterate_Landau_nls!(landau2, 1e-2, 4, 0.0, v_prev2, copy(v_prev2),
                rhs_prev2; abstol = 1e-12, max_iters = 2)
            nothing
        catch e
            e
        end
    end
    nevals = count(r -> r.message == "Landau Picard residual", logger2.logs)
    @test nevals ≥ 1
    @test err2 isa ErrorException
    @test occursin("did not converge", err2.msg)
    @test occursin("in $(nevals) vector-field evaluations", err2.msg)
    @test landau2.dist.particles.v == v_prev2
    @test all(iszero, rhs_prev2)
end

@testset "refused arguments" begin
    for ti in (1, 4),
        kw in ((abstol = 0.0,), (abstol = -1e-12,), (abstol = NaN,), (abstol = Inf,),
            (abstol = 1e-12, max_iters = 0))

        landau, v_prev = landau_solver_setup()
        rhs_prev = zeros(2, size(v_prev, 2), 2)
        # every vector-field evaluation, the guess's of `ti < 4` too, writes `K1` of the cache
        K1 = copy(landau.cache[Float64].K1)
        logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
        Base.CoreLogging.with_logger(logger) do
            @test_throws ArgumentError VM.Picard_iterate_Landau_nls!(
                landau, 1e-3, ti, 0.0, v_prev, copy(v_prev), rhs_prev; kw...)
        end
        @test landau.dist.particles.v == v_prev
        @test all(iszero, rhs_prev)
        # no vector field was evaluated
        @test !any(r -> r.message == "Landau Picard residual", logger.logs)
        @test isequal(landau.cache[Float64].K1, K1)
    end
    # `max_iters` is an integer iteration budget
    landau, v_prev = landau_solver_setup()
    @test_throws TypeError VM.Picard_iterate_Landau_nls!(landau, 1e-3, 4, 0.0, v_prev,
        copy(v_prev), zeros(2, size(v_prev, 2), 2); abstol = 1e-12, max_iters = 2.5)
    @test landau.dist.particles.v == v_prev
    # Jacobian-requiring methods are refused with an `ArgumentError`, and an empty particle list
    # throws `DomainError`.
    @test_throws r"^ArgumentError: the fixed-point solve of the Landau step evaluates no Jacobian" VM.Picard_iterate_Landau_nls!(
        landau, 1e-6, 4, 0.0, v_prev, copy(v_prev), zeros(2, size(v_prev, 2), 2);
        abstol = 1e-12, method = GeometricSolvers.Newton())
    # a matrix-free Newton differentiates the residual and never calls the Jacobian stub, and
    # a `Fallback` is refused when any member needs a Jacobian
    matrix_free = GeometricSolvers.Newton(; linsolve = GeometricSolvers.GMRES())
    with_newton = GeometricSolvers.Fallback(
        GeometricSolvers.Anderson(4), GeometricSolvers.Newton())
    for (method, name) in ((matrix_free, "Newton"), (with_newton, "Fallback"))
        @test_throws Regex("^ArgumentError: the fixed-point solve of the Landau step " *
                           "evaluates no Jacobian, and $name needs one") VM.Picard_iterate_Landau_nls!(
            landau, 1e-6, 4, 0.0, v_prev, copy(v_prev), zeros(2, size(v_prev, 2), 2);
            abstol = 1e-12, method)
    end
    @test landau.dist.particles.v == v_prev
    vars0 = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist0 = ParticleDistribution(1, 2, ParticleList(zeros(4, 0); variables = vars0))
    landau0 = Landau(pdist0, landau.entropy)
    @test_throws r"^DomainError with 0\.0:\nthe projected distribution is zero or not finite" VM.Picard_iterate_Landau_nls!(
        landau0, 1e-6, 4, 0.0, zeros(2, 0), zeros(2, 0), zeros(2, 0, 2); abstol = 1e-12)
end

@testset "a residual equal to abstol is accepted" begin
    landau, v_prev = landau_solver_setup()
    sol = VM.Picard_iterate_Landau_nls!(landau, 1e-3, 4, 0.0, v_prev, copy(v_prev),
        zeros(2, size(v_prev, 2), 2); abstol = 1e-12)
    # the same step with `abstol` at the residual it accepted stops at the same evaluation
    landau2, _ = landau_solver_setup()
    sol2 = VM.Picard_iterate_Landau_nls!(landau2, 1e-3, 4, 0.0, v_prev, copy(v_prev),
        zeros(2, size(v_prev, 2), 2); abstol = sol.residual)
    @test sol2 == sol
    @test landau2.dist.particles.v == landau.dist.particles.v
end

@testset "the residual is the max-norm" begin
    # With `v_prev_2 = v_prev .+ 100Δt` and `-100` in both columns of `rhs_prev`, the Hermite
    # guess is the line `v_prev .- 100Δt`. Every entry of its residual `-Δt (100 + f)` is
    # negative, because `‖f‖∞` is about 6 here, so its max-norm is at least `94Δt`, where the
    # largest entry is negative.
    landau, v_prev = landau_solver_setup()
    Δt, abstol = 1e-6, 1e-12
    rhs_prev = fill(-100.0, 2, size(v_prev, 2), 2)
    logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    sol = Base.CoreLogging.with_logger(logger) do
        VM.Picard_iterate_Landau_nls!(
            landau, Δt, 4, 0.0, v_prev, v_prev .+ 100Δt, rhs_prev;
            abstol)
    end
    records = filter(r -> r.message == "Landau Picard residual", logger.logs)
    @test records[1].kwargs[:residual] ≥ 94Δt
    @test sol.iterations > 1
    @test sol.residual ≤ abstol
    @test landau.dist.particles.v == v_prev .+ Δt .* rhs_prev[:, :, 1]
end

@testset "a view as v_prev at ti < 4" begin
    # the velocities as a slice of a history of steps, so that `v_prev` is a `SubArray`
    landau, v_prev = landau_solver_setup()
    history = zeros(size(v_prev)..., 2)
    history[:, :, 1] .= v_prev
    sol = VM.Picard_iterate_Landau_nls!(landau, 1e-6, 1, 0.0, view(history, :, :, 1),
        copy(v_prev), zeros(2, size(v_prev, 2), 2); abstol = 1e-12)
    # the same step from the `Matrix`
    landau2, _ = landau_solver_setup()
    sol2 = VM.Picard_iterate_Landau_nls!(landau2, 1e-6, 1, 0.0, v_prev, copy(v_prev),
        zeros(2, size(v_prev, 2), 2); abstol = 1e-12)
    @test sol == sol2
    @test landau.dist.particles.v == landau2.dist.particles.v
    @test landau.dist.particles.v != v_prev
    @test history[:, :, 1] == v_prev
end

@testset "mixed float types of Δt and t at ti ≥ 4" begin
    # `Float32` velocities and `t`, and a `Float64` `Δt`
    abstol = Float64(64 * eps(Float32))
    landau, v_prev = landau_solver_setup(Float32)
    rhs_prev = zeros(Float32, 2, size(v_prev, 2), 2)
    sol = VM.Picard_iterate_Landau_nls!(landau, 1e-6, 4, 0.0f0, v_prev, copy(v_prev),
        rhs_prev; abstol)
    # the same step with a `Float64` `t`
    landau2, _ = landau_solver_setup(Float32)
    rhs_prev2 = zeros(Float32, 2, size(v_prev, 2), 2)
    sol2 = VM.Picard_iterate_Landau_nls!(landau2, 1e-6, 4, 0.0, v_prev, copy(v_prev),
        rhs_prev2; abstol)
    @test sol == sol2
    @test landau.dist.particles.v == landau2.dist.particles.v
    @test landau.dist.particles.v != v_prev
    @test rhs_prev == rhs_prev2
end

@testset "mixed float types of Δt and t at ti < 4" begin
    # `Float32` velocities and `t`, and a `Float64` `Δt`
    abstol = Float64(64 * eps(Float32))
    landau, v_prev = landau_solver_setup(Float32)
    rhs_prev = zeros(Float32, 2, size(v_prev, 2), 2)
    sol = VM.Picard_iterate_Landau_nls!(landau, 1e-6, 1, 0.0f0, v_prev, copy(v_prev),
        rhs_prev; abstol)
    # the same step with a `Float64` `t`
    landau2, _ = landau_solver_setup(Float32)
    rhs_prev2 = zeros(Float32, 2, size(v_prev, 2), 2)
    sol2 = VM.Picard_iterate_Landau_nls!(landau2, 1e-6, 1, 0.0, v_prev, copy(v_prev),
        rhs_prev2; abstol)
    @test sol == sol2
    @test landau.dist.particles.v == landau2.dist.particles.v
    @test landau.dist.particles.v != v_prev
    @test rhs_prev == rhs_prev2
end

# The bytes of one step of the solver after a warm step, through a barrier whose arguments have
# concrete types. The guess of its first three steps and the vector field go through `_alloc6`
# and `_alloc4`.
function step_bytes(f::F, l::L, Δt::DT, ti::Int, t::TT, a::A, b::B, r::R,
        abstol::Float64) where {F, L, DT, TT, A, B, R}
    f(l, Δt, ti, t, a, b, r; abstol)
    return @allocated f(l, Δt, ti, t, a, b, r; abstol)
end
copy_first(a, b, c, d) = copy(a)
copy_first(a, b, c, d, e, g) = copy(a)

@testset "the Landau Picard solver allocates within its bounds, $T" for T in (Float32, Float64)
    landau, v_prev = landau_solver_setup(T)
    Δt, t = T(1e-6), zero(T)
    abstol = Float64(64 * eps(T))
    rhs_prev = zeros(T, 2, size(v_prev, 2), 2)
    params = (dist = landau.dist, ent = landau.entropy)

    # the bytes of the measured call
    picard = step_bytes(
        VM.Picard_iterate_Landau_nls!, landau, Δt, 4, t, v_prev,
        copy(v_prev), rhs_prev, abstol)
    guess = _alloc6(
        VM._landau_startup_guess!, similar(v_prev), v_prev, t, Δt, params, landau)
    # one vector-field evaluation, which factorises the stacked `K` into the buffers of the
    # cache's solver
    v = copy(landau.dist.particles.v)
    vf = _alloc4(VM.collisional_vectorfield!, similar(v), v, nothing, landau)

    # coverage instrumentation allocates on every counted line, so under it the assertions do
    # not run rather than being weakened
    if Base.JLOptions().code_coverage == 0
        @test vf == 0
        @test picard ≤ 1024
        @test guess ≤ 200_000
    end
    # the controls: each barrier sees an allocation
    @test _alloc4(copy_first, v, v, v, v) > 0
    @test _alloc6(copy_first, v_prev, v_prev, t, Δt, params, landau) > 0
    @test picard > 0
end
