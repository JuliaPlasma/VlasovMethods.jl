import GeometricSolvers
using LinearAlgebra: dot, norm
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, TensorProductBasis,
                     TensorProductQuadrature
using StableRNGs
using StaticArrays: SVector
using Test
using VlasovMethods

const VM = VlasovMethods

include("../helpers/allocation_barriers.jl")
include("../helpers/pairwise_landau.jl")

function landau_solver_setup(::Type{T} = Float64; n1::Int = 8, ncells::Int = 4,
        degree::Int = 2) where {T}
    npart = n1^2
    vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, npart); variables = vars))
    # Cell centres inside the velocity domain, so the projected density stays positive.
    g = [T(-2) + (T(i) - T(1) / 2) * T(4) / n1 for i in 1:n1]
    pdist.particles.v[1, :] .= repeat(g; outer = n1)
    pdist.particles.v[2, :] .= repeat(g; inner = n1)
    pdist.particles.w[1, :] .= one(T) / npart

    axis = BSplineBasis(UniformMesh(ncells, T(-2) .. T(2)), degree, Free())
    B = TensorProductBasis((axis, axis))
    sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    return Landau(pdist, CollisionEntropy(sdist)), copy(pdist.particles.v)
end

function landau_cubic_setup(::Type{T} = Float64) where {T}
    landau_solver_setup(T; n1 = 16, ncells = 8, degree = 3)
end

# Run one `step!(int)` with `stdout` redirected and `@debug` captured.
function logged_step!(int)
    path = tempname()
    logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    sol = open(path, "w") do io
        redirect_stdout(io) do
            Base.CoreLogging.with_logger(logger) do
                step!(int)
            end
        end
    end
    residuals = [r.kwargs[:residual]
                 for r in logger.logs if r.message == "Collision midpoint residual"]
    return sol, read(path, String), residuals
end

landau_energy(v, w) = sum(w .* vec(sum(abs2, v; dims = 1))) / 2
landau_momentum(v, w) = v * w

@testset "the Landau CollisionIntegrator runs at startup and steady state" begin
    landau1, v_prev1 = landau_solver_setup()
    int1 = CollisionIntegrator(landau1, 1e-6; scheme = MidpointScheme(), abstol = 1e-12)
    sol1, out1, res1 = logged_step!(int1)

    landau4, v_prev4 = landau_solver_setup()
    int4 = CollisionIntegrator(landau4, 1e-6; scheme = MidpointScheme(), abstol = 1e-12)
    int4.step_count = 3
    sol4, out4, res4 = logged_step!(int4)

    for sol in (sol1, sol4)
        @test sol isa NamedTuple{(:iterations, :residual)}
        @test sol.iterations ≥ 1
        @test sol.residual ≤ 1e-12
    end

    @test landau1.distribution.particles.v != v_prev1
    @test landau4.distribution.particles.v != v_prev4

    # With `state_prev == vn` and `rhs_history == 0` at `step_count = 3`, the Hermite guess is `vn`
    # with first residual `Δt ‖f(vn)‖∞`. At step 1 the startup midpoint extrapolation has residual
    # well below a hundredth of that and converges in 1 evaluation.
    landau0, _ = landau_solver_setup()
    f0 = similar(v_prev1)
    VM.collisional_vectorfield!(f0, v_prev1, landau0)
    @test isapprox(res4[1], 1e-6 * maximum(abs, f0); rtol = 1e-8)
    @test res1[1] ≤ 1e-2 * 1e-6 * maximum(abs, f0)
    @test sol1.iterations == 1
    @test length(res1) == 1

    @test isempty(out1)
    @test isempty(out4)
end

@testset "the step converges and conserves" begin
    Δt, abstol = 1e-3, 1e-12
    landau, v_prev = landau_cubic_setup()
    w = vec(landau.distribution.particles.w)
    int = CollisionIntegrator(landau, Δt; abstol, extrapolate = false)
    sol = @inferred step!(int)
    v_new = landau.distribution.particles.v
    f = int.rhs_history[1]

    @test sol.residual ≤ abstol
    @test sol.iterations ≤ 20
    @test v_new != v_prev
    @test v_new == v_prev .+ Δt .* f

    vnorms = sum(w .* vec(sqrt.(sum(abs2, v_prev; dims = 1))))
    @test all(abs.(landau_momentum(v_new, w) .- landau_momentum(v_prev, w)) .≤
              64 * eps() * vnorms)

    E = landau_energy(v_prev, w)
    bound = Δt / 2 * abstol * sum(w .* vec(sum(abs, f; dims = 1))) + 64 * eps() * E
    @test abs(landau_energy(v_new, w) - E) ≤ bound

    # Control: five plain Picard iterations fail the conservation bound
    v, g = copy(v_prev), similar(v_prev)
    VM.collisional_vectorfield!(g, (v .+ v_prev) ./ 2, landau)
    for _ in 1:5
        v .= v_prev .+ Δt .* g
        VM.collisional_vectorfield!(g, (v .+ v_prev) ./ 2, landau)
    end
    @test abs(landau_energy(v, w) - E) > bound
end

function landau_entropy(v, landau)
    cache = landau.cache[eltype(v)]
    VM._projection!(
        cache.rhs, cache.values, cache.mwork, v, landau.distribution, cache.sdist)
    return CollisionEntropy(cache.sdist)()
end
function landau_entropy_rate(v, landau)
    VM.collisional_vectorfield!(similar(v), v, landau)
    cache = landau.cache[eltype(v)]
    return -landau.ν * dot(cache.J, cache.L * cache.J)
end

function landau_run(nsteps, Δt; abstol = 1e-12, ν = 1.0, extrapolate = true,
        cubic::Bool = false)
    landau, v0 = cubic ? landau_cubic_setup() : landau_solver_setup()
    landau = Landau(landau.distribution, landau.entropy; ν)
    int = CollisionIntegrator(landau, Δt; scheme = MidpointScheme(), abstol, extrapolate)
    vs = [copy(v0)]
    sols = map(1:nsteps) do _
        sol = step!(int)
        push!(vs, copy(landau.distribution.particles.v))
        sol
    end
    return landau, vs, sols
end

@testset "a run conserves the momentum and the energy and dissipates the entropy" begin
    Δt, abstol, ν = 1e-3, 1e-12, 0.7
    nsteps = 8
    landau, vs, sols = landau_run(nsteps, Δt; abstol, ν, cubic = true)
    w = vec(landau.distribution.particles.w)
    v0 = vs[1]
    @test all(sol -> sol.residual ≤ abstol, sols)
    @test vs[end] != v0

    @test landau.distribution.particles.w == fill(1 / length(w), 1, length(w))
    momentum_bound_l = 64 * eps() * sum(w .* vec(sqrt.(sum(abs2, v0; dims = 1))))
    Ebound = 64 * eps() * landau_energy(v0, w)
    for n in 1:nsteps
        vn, v1 = vs[n], vs[n + 1]
        @test all(abs.(landau_momentum(v1, w) .- landau_momentum(vn, w)) .≤
                  momentum_bound_l)
        Ebound += Δt / 2 * abstol * sum(w .* vec(sum(abs, (v1 .- vn) ./ Δt; dims = 1)))

        ΔS = landau_entropy(v1, landau) - landau_entropy(vn, landau)
        @test ΔS < 0
        @test abs(ΔS / (Δt * landau_entropy_rate((vn .+ v1) ./ 2, landau)) - 1) ≤ 1e-4
    end
    @test all(abs.(landau_momentum(vs[end], w) .- landau_momentum(v0, w)) .≤
              nsteps * momentum_bound_l)
    @test abs(landau_energy(vs[end], w) - landau_energy(v0, w)) ≤ Ebound

    errs = map((1e-3, 5e-4)) do h
        model, (vn, v1), _ = landau_run(1, h; abstol, ν, cubic = true)
        ΔS = landau_entropy(v1, model) - landau_entropy(vn, model)
        abs(ΔS / (h * landau_entropy_rate((vn .+ v1) ./ 2, model)) - 1)
    end
    @test 3.5 ≤ errs[1] / errs[2] ≤ 4.5
end

# Hermite extrapolation from step 4 onward yields an O(Δt³) guess (ratio ≈ 8 on halving Δt)
# and reduces the step-4+ iteration count relative to a constant guess.
@testset "the Hermite guess is third order in Δt and reduces step ≥ 4 iterations" begin
    function guess_residuals(nsteps, Δt; extrapolate = true)
        logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
        _, _, sols = Base.CoreLogging.with_logger(
            () -> landau_run(nsteps, Δt; ν = 0.7, extrapolate), logger)
        firsts = [r.kwargs[:residual]
                  for r in logger.logs
                  if r.message == "Collision midpoint residual" &&
            r.kwargs[:iteration] == 0]
        @test length(firsts) == nsteps
        return firsts, sols
    end

    firsts_coarse, sols_hermite = guess_residuals(8, 1e-3; extrapolate = true)
    firsts_fine, _ = guess_residuals(16, 5e-4; extrapolate = true)
    ratio = firsts_coarse[end] / firsts_fine[end]
    @test 6 ≤ ratio ≤ 11

    # Compare against `extrapolate = false` (constant guess) at step ≥ 4
    firsts_const, sols_const = guess_residuals(8, 1e-3; extrapolate = false)
    @test firsts_coarse[end] < 1e-2 * firsts_const[end]
    @test sum(s.iterations for s in sols_hermite[4:8]) <
          sum(s.iterations for s in sols_const[4:8])
end

@testset "the residuals are debug messages" begin
    landau, v_prev = landau_solver_setup()
    Δt, abstol = 1e-3, 1e-12
    int = CollisionIntegrator(landau, Δt; abstol, extrapolate = false)
    logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    sol = Base.CoreLogging.with_logger(() -> step!(int), logger)
    records = filter(r -> r.message == "Collision midpoint residual", logger.logs)
    @test length(records) == sol.iterations
    @test all(r -> r.level == Base.CoreLogging.Debug, records)
    @test [r.kwargs[:iteration] for r in records] == 0:(sol.iterations - 1)
    @test records[end].kwargs[:residual] == sol.residual
    @test sol.residual ≤ abstol

    landau_p, _ = landau_solver_setup()
    int_p = CollisionIntegrator(landau_p, Δt; abstol, extrapolate = false,
        method = GeometricSolvers.Picard())
    logger_p = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    sol_p = Base.CoreLogging.with_logger(() -> step!(int_p), logger_p)
    records_p = filter(r -> r.message == "Collision midpoint residual", logger_p.logs)
    @test length(records_p) == sol_p.iterations
    @test all(r -> r.kwargs[:residual] > abstol, records_p[1:(end - 1)])
    @test records_p[end].kwargs[:residual] == sol_p.residual

    landau0, _ = landau_solver_setup()
    f0 = similar(v_prev)
    VM.collisional_vectorfield!(f0, v_prev, landau0)
    @test isapprox(records[1].kwargs[:residual], Δt * maximum(abs, f0); rtol = 1e-10)
end

@testset "the step shifts the stored vector fields" begin
    landau, v_prev = landau_solver_setup()
    Δt = 1e-6
    int = CollisionIntegrator(landau, Δt; abstol = 1e-12, extrapolate = false)
    fill!(int.rhs_history[1], 1.0)
    fill!(int.rhs_history[2], 2.0)
    step!(int)
    @test landau.distribution.particles.v == v_prev .+ Δt .* int.rhs_history[1]
    @test all(==(1.0), int.rhs_history[2])
    @test int.state_prev == v_prev
end

@testset "no convergence throws without mutating state or history" begin
    landau, v_prev = landau_solver_setup()
    int = CollisionIntegrator(landau, 1e-2; abstol = 1e-12, max_iters = 3,
        method = GeometricSolvers.Picard(), extrapolate = false)
    logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    err = Base.CoreLogging.with_logger(logger) do
        try
            step!(int)
            nothing
        catch e
            e
        end
    end
    @test count(r -> r.message == "Collision midpoint residual", logger.logs) == 3
    @test err isa ErrorException
    @test occursin("did not converge", err.msg)
    @test occursin("in 3 evaluations", err.msg)
    @test occursin("MAXITERS", err.msg)
    @test occursin(string(logger.logs[end].kwargs[:residual]), err.msg)
    @test landau.distribution.particles.v == v_prev
    @test all(iszero, int.rhs_history[1])
    @test all(iszero, int.rhs_history[2])
    @test int.step_count == 0

    # Default Anderson fallback with tight budget
    landau2, v_prev2 = landau_solver_setup()
    int2 = CollisionIntegrator(
        landau2, 1e-2; abstol = 1e-12, max_iters = 2, extrapolate = false)
    logger2 = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    err2 = Base.CoreLogging.with_logger(logger2) do
        try
            step!(int2)
            nothing
        catch e
            e
        end
    end
    nevals = count(r -> r.message == "Collision midpoint residual", logger2.logs)
    @test nevals ≥ 1
    @test err2 isa ErrorException
    @test occursin("did not converge", err2.msg)
    @test occursin("in $(nevals) evaluations", err2.msg)
    @test landau2.distribution.particles.v == v_prev2
    @test int2.step_count == 0
end

@testset "refused arguments" begin
    landau, v_prev = landau_solver_setup()
    K1 = copy(landau.cache[Float64].K1)

    for Δt_bad in (0.0, -1e-3, NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: CollisionIntegrator: Δt" CollisionIntegrator(
            landau, Δt_bad; abstol = 1e-12)
    end
    for abstol_bad in (0.0, -1e-12, NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: CollisionIntegrator: abstol" CollisionIntegrator(
            landau, 1e-3; abstol = abstol_bad)
    end
    for reltol_bad in (-1e-12, NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: CollisionIntegrator: reltol" CollisionIntegrator(
            landau, 1e-3; abstol = 1e-12, reltol = reltol_bad)
    end
    @test_throws r"^ArgumentError: CollisionIntegrator: max_iters" CollisionIntegrator(
        landau, 1e-3; abstol = 1e-12, max_iters = 0)
    @test_throws r"^TypeError:.*max_iters" CollisionIntegrator(
        landau, 1e-3; abstol = 1e-12, max_iters = 2.5)

    # DiscreteGradientScheme is refused on Landau
    @test_throws r"^ArgumentError: CollisionIntegrator: Landau does not support DiscreteGradientScheme" CollisionIntegrator(
        landau, 1e-3; scheme = DiscreteGradientScheme(GonzalezGradient()), abstol = 1e-12)
    @test_throws r"^ArgumentError: CollisionIntegrator: Landau uses MidpointScheme" CollisionIntegrator(
        landau, 1e-3; gradient = GonzalezGradient(), abstol = 1e-12)

    # Jacobian-requiring methods are refused on Landau
    matrix_free = GeometricSolvers.Newton(; linsolve = GeometricSolvers.GMRES())
    with_newton = GeometricSolvers.Fallback(
        GeometricSolvers.Anderson(4), GeometricSolvers.Newton())
    for (method, name) in ((GeometricSolvers.Newton(), "Newton"),
        (matrix_free, "Newton"), (with_newton, "Fallback"))
        @test_throws Regex("^ArgumentError: CollisionIntegrator: the fixed-point solve " *
                           "evaluates no Jacobian, and $name needs one") CollisionIntegrator(
            landau, 1e-6; abstol = 1e-12, method)
    end
    @test landau.distribution.particles.v == v_prev
    @test isequal(landau.cache[Float64].K1, K1)

    # Empty particle list throws ArgumentError in Landau and DomainError in CollisionIntegrator
    vars0 = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist0 = ParticleDistribution(1, 2, ParticleList(zeros(4, 0); variables = vars0))
    # ast-grep-ignore: test-throws-bare-type — upstream GeometricSolvers.LinearProblem owns the message
    @test_throws ArgumentError Landau(pdist0, landau.entropy)
    pw0 = PairwiseLandau(pdist0, landau.entropy)
    @test_throws r"^DomainError with .*:\nCollisionIntegrator: state array must not be empty$" CollisionIntegrator(
        pw0, 1e-6; abstol = 1e-12)
end

@testset "a residual equal to abstol is accepted" begin
    landau, _ = landau_solver_setup()
    int1 = CollisionIntegrator(landau, 1e-3; abstol = 1e-12, extrapolate = false)
    sol = step!(int1)
    landau2, _ = landau_solver_setup()
    int2 = CollisionIntegrator(landau2, 1e-3; abstol = sol.residual, extrapolate = false)
    sol2 = step!(int2)
    @test sol2 == sol
    @test landau2.distribution.particles.v == landau.distribution.particles.v
end

@testset "the residual is the max-norm" begin
    landau, v_prev = landau_solver_setup()
    Δt, abstol = 1e-6, 1e-12
    int = CollisionIntegrator(landau, Δt; abstol)
    copyto!(int.state_prev, v_prev .+ 100Δt)
    fill!(int.rhs_history[1], -100.0)
    fill!(int.rhs_history[2], -100.0)
    int.step_count = 3
    logger = Test.TestLogger(; min_level = Base.CoreLogging.Debug)
    sol = Base.CoreLogging.with_logger(() -> step!(int), logger)
    records = filter(r -> r.message == "Collision midpoint residual", logger.logs)
    @test records[1].kwargs[:residual] ≥ 94Δt
    @test sol.iterations > 1
    @test sol.residual ≤ abstol
    @test landau.distribution.particles.v == v_prev .+ Δt .* int.rhs_history[1]
end

@testset "Float32 Δt conversion and mixed precision" begin
    abstol = Float64(64 * eps(Float32))
    landau, v_prev = landau_solver_setup(Float32)
    int = CollisionIntegrator(landau, 1e-6; abstol)
    @test int.Δt isa Float32
    sol = @inferred step!(int)
    @test sol.residual isa Float32
    @test eltype(landau.distribution.particles.v) === Float32
    @test landau.distribution.particles.v != v_prev

    # Float64 Δt underflowing or overflowing in Float32 is refused
    for Δt_bad in (1e-50, 1e300)
        @test_throws r"^ArgumentError: CollisionIntegrator: Δt" CollisionIntegrator(
            landau, Δt_bad; abstol)
    end
end

# Steady-state allocation measurement of `step!(integrator)` through `min_allocated`.
ci_step_bytes(int::I) where {I} = min_allocated(step!, int)
copy_first(a, b, c) = copy(a)
copy_first(a, b, c, d, e) = copy(a)

@testset "the Landau CollisionIntegrator allocates within its bounds, $T" for T in (
    Float32, Float64)
    landau, v_prev = landau_solver_setup(T)
    Δt, t = T(1e-6), zero(T)
    abstol = Float64(64 * eps(T))
    int = CollisionIntegrator(landau, Δt; scheme = MidpointScheme(), abstol)
    # Run steps 1..3 so subsequent warm steps run in steady-state Hermite mode
    run!(int, 3)
    @test int.step_count == 3

    picard = ci_step_bytes(int)
    guess = _alloc5(
        VM._collision_startup_guess!, similar(v_prev), v_prev, t, Δt, landau)
    v = copy(landau.distribution.particles.v)
    vf = _alloc_efield(VM.collisional_vectorfield!, similar(v), v, landau)

    if Base.JLOptions().code_coverage == 0
        @test vf == 0
        @test picard ≤ 1024
        @test guess ≤ 200_000
    end
    # Positive control: startup step (ODEProblem guess) on fresh integrators allocates > 1 KiB
    n_samples = 5
    ctrls = [CollisionIntegrator(landau_solver_setup(T)[1], Δt;
                 scheme = MidpointScheme(), abstol) for _ in 1:(n_samples + 1)]
    idx = Ref(0)
    @test min_allocated(n_samples, (cs, i) -> step!(cs[i[] += 1]), ctrls, idx) > 1024
    @test _alloc_efield(copy_first, v, v, v) > 0
    @test _alloc5(copy_first, v_prev, v_prev, t, Δt, landau) > 0
end

@testset "PairwiseLandau CollisionIntegrator (DiscreteGradientScheme), $T" for T in (
    Float32, Float64)
    Δt = T(2e-3)
    abstol = T == Float32 ? T(1e-4) : T(1e-12)

    for rule in (GonzalezGradient(), AVFGradient(5))
        pw_ci = fixture(T)
        pw_dg = fixture(T)
        v0 = copy(pw_ci.distribution.particles.v)
        int = CollisionIntegrator(pw_ci, Δt; scheme = DiscreteGradientScheme(rule), abstol)
        @test int.scheme isa DiscreteGradientScheme
        r_ci = @inferred step!(int)
        r_dg = discrete_gradient_step!(pw_dg, Δt; abstol, gradient = rule)
        @test r_ci.iterations == r_dg.iterations
        @test r_ci.residual isa T
        @test r_ci.residual ≤ abstol
        @test eltype(pw_ci.distribution.particles.v) === T
        @test eltype(pw_dg.distribution.particles.v) === T
        @test pw_ci.distribution.particles.v != v0
        @test isapprox(pw_ci.distribution.particles.v, pw_dg.distribution.particles.v;
            rtol = 16 * eps(T))
    end

    # Steady-state allocations ≤ 1 KiB for AVFGradient(5) and for GonzalezGradient
    pw_alloc = fixture(T)
    int_alloc = CollisionIntegrator(pw_alloc, Δt;
        scheme = DiscreteGradientScheme(AVFGradient(5)), abstol)
    run!(int_alloc, 3)
    bytes = ci_step_bytes(int_alloc)
    if Base.JLOptions().code_coverage == 0
        @test bytes ≤ 1024
    end

    pw_gz = fixture(T)
    int_gz = CollisionIntegrator(pw_gz, Δt;
        scheme = DiscreteGradientScheme(GonzalezGradient()), abstol)
    run!(int_gz, 3)
    if Base.JLOptions().code_coverage == 0
        @test ci_step_bytes(int_gz) ≤ 1024
    end

    # Default scheme of PairwiseLandau is DiscreteGradientScheme(GonzalezGradient())
    pw_def = fixture(T)
    int_def = CollisionIntegrator(pw_def, Δt; abstol)
    @test int_def.scheme === DiscreteGradientScheme(GonzalezGradient())

    # Invalid particle weights refused at CollisionIntegrator construction and on step!
    for bad_w in (zero(T), -one(T), T(NaN), T(Inf))
        pw_w = fixture(T)
        pw_w.distribution.particles.w[1, 1] = bad_w
        @test_throws r"^ArgumentError: the weight of particle 1" CollisionIntegrator(
            pw_w, Δt; abstol)

        pw_s = fixture(T)
        v0_s = copy(pw_s.distribution.particles.v)
        int_s = CollisionIntegrator(pw_s, Δt; abstol)
        pw_s.distribution.particles.w[1, 1] = bad_w
        @test_throws r"^ArgumentError: the weight of particle 1" step!(int_s)
        @test pw_s.distribution.particles.v == v0_s
        @test int_s.step_count == 0
    end
end

@testset "PairwiseLandau CollisionIntegrator (MidpointScheme), $T" for T in (Float32, Float64)
    Δt = T(2e-3)
    abstol = T == Float32 ? T(1e-4) : T(1e-12)
    pw = fixture(T)
    v0 = copy(pw.distribution.particles.v)
    w = vec(pw.distribution.particles.w)
    P0 = v0 * w
    Pscale = sum(w .* vec(sqrt.(sum(abs2, v0; dims = 1))))

    int = CollisionIntegrator(pw, Δt; scheme = MidpointScheme(), abstol)
    @test int.scheme isa MidpointScheme
    for _ in 1:5
        r = @inferred step!(int)
        @test r.residual isa T
        @test r.residual ≤ abstol
        @test eltype(pw.distribution.particles.v) === T
    end
    @test int.step_count == 5
    @test pw.distribution.particles.v != v0
    # Each accepted state `vⁿ + Δt f(m_k)` conserves momentum to rounding whatever the
    # residual, because `Σ w f = 0` at any midpoint `m_k`.
    @test norm(pw.distribution.particles.v * w .- P0) ≤ 5 * 64 * eps(T) * Pscale

    # Steady-state allocations ≤ 1 KiB at step ≥ 4
    bytes_mp = ci_step_bytes(int)
    if Base.JLOptions().code_coverage == 0
        @test bytes_mp ≤ 1024
    end

    # Accepted out-of-domain state throws DomainError without mutating particles.v
    pw_oob = fixture(T)
    v_oob0 = copy(pw_oob.distribution.particles.v)
    int_oob = CollisionIntegrator(
        pw_oob, T(100.0); scheme = MidpointScheme(), abstol = T(1e10), extrapolate = false)
    @test_throws r"^DomainError with .*:\n[0-9]+ of [0-9]+ particles left" step!(int_oob)
    @test pw_oob.distribution.particles.v == v_oob0
    @test int_oob.step_count == 0
end
