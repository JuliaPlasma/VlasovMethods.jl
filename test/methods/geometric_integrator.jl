using GeometricBase: timesteps
using GeometricIntegrators: GeometricIntegrators
using GeometricEquations: GeometricEquations, ntime
using GeometricSolutions: GeometricSolutions
using GeometricSolvers: GeometricSolvers
using HDF5: HDF5, h5open
using ParticleMethods: ParticleTrajectory
using PoissonSolvers: FFTWBasis, Potential
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature, nbasis, (..)
using Test
using VlasovMethods

# A uniform particle distribution inside the spline domain, so the projection stays positive and
# the conservative models do not stop on the positivity check (KNOWN_ISSUES.md, K8).
function lenard_bernstein(M; npart = 200)
    dist = initialize!(ParticleDistribution(1, 1, npart),
        UniformDistribution((0.0, 1.0), (-2.0, 2.0); seed = 1234))
    axis = BSplineBasis(UniformMesh(7, -2.5 .. 2.5), 2, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(nbasis(axis)))
    M(dist, CollisionEntropy(sdist))
end

@testset "run! of a GeometricIntegrator, $M" for M in (LenardBernstein,
    ConservativeLenardBernstein, RescaledConservativeLenardBernstein)
    tspan = (0.0, 5e-3)
    tstep = 1e-3
    times = tspan[1]:tstep:tspan[2]

    model = lenard_bernstein(M)
    v₀ = copy(model.distribution.particles.v[1, :])
    method = VlasovMethods.GeometricIntegrator(model, tspan, tstep)
    h5file = joinpath(mktempdir(), "geometric_integrator.hdf5")
    @test run!(method, h5file) === model.distribution
    sol = GeometricIntegrators.integrate(
        VlasovMethods.GeometricIntegrator(lenard_bernstein(M), tspan, tstep).integrator)
    @test ntime(sol) + 1 == length(times)

    h5open(h5file, "r") do h5
        traj = ParticleTrajectory(h5)
        @test length(traj) == length(times)
        @test timesteps(traj) ≈ times
        @test timesteps(traj) == [sol.t[n] for n in 0:ntime(sol)]
        @test traj[1].v[1, :] == v₀
        @test traj[2].v[1, :] != traj[1].v[1, :]
        # the positions and the weights do not change
        @test traj[1].x == traj[end].x == model.distribution.particles.x
        @test traj[1].w == traj[end].w == model.distribution.particles.w
        # the last step is the final integration state, written back into the model's particles
        @test traj[end].v[1, :] == model.distribution.particles.v[1, :]
        # each step is the state of the same step of `integrate` on the same problem
        @test all(traj[n + 1].v[1, :] == sol.q[n] for n in 0:ntime(sol))
    end
end

# The first step is the initial state of the problem, which the method copied from the model's
# particles when it was built; a later change of the particles reaches neither.
@testset "run! of a GeometricIntegrator writes the initial state of the problem" begin
    model = lenard_bernstein(LenardBernstein)
    method = VlasovMethods.GeometricIntegrator(model, (0.0, 2e-3), 1e-3)
    v₀ = copy(method.equation.ics.q)
    model.distribution.particles.v .= 0

    h5file = joinpath(mktempdir(), "geometric_integrator_initial.hdf5")
    run!(method, h5file)
    h5open(h5file, "r") do h5
        @test ParticleTrajectory(h5)[1].v[1, :] == v₀
    end
end

# A grid model holds no particles: `run!` writes the dataset `z`, one column per state, and the
# dataset `t` of the times of the solution of the same problem.
@testset "run! of a GeometricIntegrator of a grid model writes z and t" begin
    k, nx, nv = 0.5, 8, 17
    basis = FFTWBasis((0.0, 2π / k), nx)
    x = basis.xgrid[1:nx]
    v = range(-6.0, 6.0; length = nv)
    values = (1 .+ 0.01 .* cos.(k .* x)) .* exp.(-v' .^ 2 ./ 2) ./ sqrt(2π)
    grid_model() = VlasovPoisson(
        GridDistribution(copy(values), (0.0, 2π / k), (-6.0, 6.0)), Potential(basis))
    build(model) = VlasovMethods.GeometricIntegrator(
        model, (0.0, 0.3), 0.1, GeometricIntegrators.RK4())

    model = grid_model()
    h5file = joinpath(mktempdir(), "geometric_integrator_grid.hdf5")
    @test run!(build(model), h5file) === model.distribution
    z, t = h5open(h5file, "r") do h5
        read(h5["z"]), read(h5["t"])
    end

    sol = GeometricIntegrators.integrate(build(grid_model()).integrator)
    @test size(z) == (nx * nv, ntime(sol) + 1)
    @test t == [sol.t[n] for n in 0:ntime(sol)]
    @test all(z[:, n + 1] == vec(sol.q[n]) for n in 0:ntime(sol))
    @test z[:, end] == vec(model.distribution.values)
end

# One Newton iteration and no absolute residual bound end every step of the implicit midpoint rule
# with `MAXITERS`: `run!` warns at the failures 1, 2 and 4 of the 5 steps, names the code and the
# step, and writes every state. Only the records of VlasovMethods are compared: under
# `--depwarn=yes`, as `Pkg.test()` runs, the progress bar of `run!` logs a deprecation warning of
# ProgressMeter (K243), which each new test logger records.
@testset "run! of a GeometricIntegrator warns at a capped step and goes on" begin
    tspan = (0.0, 5e-3)
    tstep = 1e-3
    method = GeometricIntegrators.ImplicitMidpoint()

    model = lenard_bernstein(LenardBernstein)
    v₀ = copy(model.distribution.particles.v[1, :])
    equation = VlasovMethods.GeometricIntegrator(model, tspan, tstep, method).equation
    integrator = GeometricIntegrators.Integrators.GeometricIntegrator(equation, method;
        solver = VlasovMethods._lb_solver(method, model), max_iterations = 1, f_abstol = 0.0)
    capped = VlasovMethods.GeometricIntegrator(model, equation, integrator)
    h5file = joinpath(mktempdir(), "geometric_integrator_capped.hdf5")

    logs, dist = Test.collect_test_logs(() -> run!(capped, h5file))
    records = filter(log -> log._module === VlasovMethods, logs)
    @test [log.level for log in records] == fill(Base.CoreLogging.Warn, 3)
    @test length(records) == 3 &&
          all(occursin.([r"MAXITERS.* n=1\b", r"MAXITERS.* n=2\b", r"MAXITERS.* n=4\b"],
        [log.message for log in records]))
    @test dist === model.distribution

    h5open(h5file, "r") do h5
        traj = ParticleTrajectory(h5)
        @test length(traj) == 6
        @test traj[1].v[1, :] == v₀
        @test traj[2].v[1, :] != traj[1].v[1, :]
        @test traj[end].v[1, :] == model.distribution.particles.v[1, :]
    end
end

# The right-hand side of the Lenard–Bernstein model turns to `NaN` from the time `2.2e-3`, so the
# Newton solve of the implicit midpoint rule returns `NONFINITE` at the third step of `1e-3`.
# `run!` throws, closes the file, leaves the model's particles as they were, and keeps the initial
# state and two steps in the file.
@testset "run! of a GeometricIntegrator keeps the steps before a NONFINITE step" begin
    tspan = (0.0, 5e-3)
    tstep = 1e-3
    method = GeometricIntegrators.ImplicitMidpoint()

    model = lenard_bernstein(LenardBernstein)
    v₀ = copy(model.distribution.particles.v[1, :])
    equation = VlasovMethods.GeometricIntegrator(model, tspan, tstep, method).equation
    function v_fail(v̇, t, q, params)
        equation.equation.v(v̇, t, q, params)
        t ≥ 2.2e-3 && (v̇ .= NaN)
        return nothing
    end
    integrator(equ) = GeometricIntegrators.Integrators.GeometricIntegrator(
        equ, method; solver = VlasovMethods._lb_solver(method, model))
    failing = GeometricEquations.ODEProblem(
        v_fail, tspan, tstep, copy(equation.ics.q); parameters = equation.parameters)
    sol = GeometricIntegrators.integrate(integrator(equation))

    h5file = joinpath(mktempdir(), "geometric_integrator_nonfinite.hdf5")
    gi = VlasovMethods.GeometricIntegrator(model, failing, integrator(failing))
    # The garbage collector is off from the run to the count of the open handles of the file, so
    # that no finalizer closes a handle that `run!` leaves open.
    gc_enabled = GC.enable(false)
    nhandles = try
        @test_throws r"^GeometricSolvers returned NONFINITE at step n=3 " run!(gi, h5file)
        h5open(h5 -> HDF5.API.h5f_get_obj_count(h5, HDF5.API.H5F_OBJ_FILE), h5file, "r")
    finally
        GC.enable(gc_enabled)
    end
    @test nhandles == 1
    @test model.distribution.particles.v[1, :] == v₀
    h5open(h5file, "r") do h5
        traj = ParticleTrajectory(h5)
        @test length(traj) == 3
        @test all(traj[n + 1].v[1, :] == sol.q[n] for n in 0:2)
        @test timesteps(traj) == [sol.t[n] for n in 0:2]
    end
end

# Each return code of a step, as `run!` reads it: `nothing` and `SUCCESS` change nothing,
# `NONFINITE` and `SINGULAR` throw, and every other failure is counted and warned at the failures
# 1, 2, 4, 8, … of the run. No fixture of the package makes a step return `SINGULAR`, `STALLED` or
# `LINESEARCH_FAILED`, so the statuses are built here.
@testset "run! reads the status of each step" begin
    GS = GeometricSolvers
    status(code) = GS.SolverStatus{Float64}(
        code, Int32(3), 0.5, 0.25, Int32(0), false, false)

    @test @test_logs(VlasovMethods._check_status(nothing, 7, 2)) == 2
    @test @test_logs(VlasovMethods._check_status(status(GS.SUCCESS), 7, 2)) == 2

    for code in (GS.NONFINITE, GS.SINGULAR)
        @test_throws ErrorException("GeometricSolvers returned $(code) at step n=7 after 3 " *
                                    "iterations, with residual norm 0.5") VlasovMethods._check_status(
            status(code), 7, 2)
    end

    for code in (GS.MAXITERS, GS.STALLED, GS.LINESEARCH_FAILED)
        warning = Regex("^GeometricSolvers returned $(code) at step n=7, failure 4 of this run")
        @test @test_logs((:warn, warning, VlasovMethods),
            VlasovMethods._check_status(status(code), 7, 3)) == 4
        @test @test_logs(VlasovMethods._check_status(status(code), 7, 4)) == 5
    end
end

@testset "the method argument of GeometricIntegrator(::LenardBernstein, …)" begin
    tspan = (0.0, 5e-3)
    tstep = 1e-3
    build(method...) = VlasovMethods.GeometricIntegrator(
        lenard_bernstein(LenardBernstein), tspan, tstep, method...)

    default = build()
    midpoint = build(GeometricIntegrators.ImplicitMidpoint())
    @test GeometricIntegrators.Integrators.method(midpoint.integrator) isa
          GeometricIntegrators.ImplicitMidpoint

    # the default is `RK438`: its run is that of `RK438()` passed as the method, step for step
    rk = GeometricIntegrators.integrate(default.integrator)
    rk438 = GeometricIntegrators.integrate(build(GeometricIntegrators.RK438()).integrator)
    @test all(rk.q[n] == rk438.q[n] for n in 0:ntime(rk))

    # the first step of the given method solves the implicit midpoint rule, to a relative
    # residual of 4e-14, and the default's does not, at 6e-5
    sol = GeometricIntegrators.integrate(midpoint.integrator)
    problem = midpoint.equation
    residual(q) =
        let v̇ = similar(q[0])
            problem.equation.v(v̇, 0.0, (q[0] .+ q[1]) ./ 2, problem.parameters)
            maximum(abs, q[1] .- q[0] .- tstep .* v̇) / maximum(abs, q[1] .- q[0])
        end
    @test residual(sol.q) < 1e-10
    @test residual(rk.q) > 1e-6
end

@testset "the method argument of GeometricIntegrator(::$M, …)" for M in (
    ConservativeLenardBernstein, RescaledConservativeLenardBernstein)
    tspan = (0.0, 5e-3)
    tstep = 1e-3
    build(method...) = VlasovMethods.GeometricIntegrator(
        lenard_bernstein(M), tspan, tstep, method...)

    default = build()
    rk438 = build(GeometricIntegrators.RK438())
    @test GeometricIntegrators.Integrators.method(default.integrator) isa
          GeometricIntegrators.ImplicitMidpoint
    # `RK438()` builds a generic Runge–Kutta method, so compare its tableau
    tableau(m) = GeometricIntegrators.Integrators.tableau(m)
    @test tableau(GeometricIntegrators.Integrators.method(rk438.integrator)) ==
          tableau(GeometricIntegrators.RK438())
    @test tableau(GeometricIntegrators.Integrators.method(rk438.integrator)) !=
          tableau(GeometricIntegrators.RK4())

    # the default is the implicit midpoint rule: its run is that of `ImplicitMidpoint()` passed as
    # the method, step for step
    mid = GeometricIntegrators.integrate(default.integrator)
    midpoint = GeometricIntegrators.integrate(
        build(GeometricIntegrators.ImplicitMidpoint()).integrator)
    @test all(mid.q[n] == midpoint.q[n] for n in 0:ntime(mid))

    # the first step of the default solves the implicit midpoint rule, and that of the given
    # `RK438` does not
    rk = GeometricIntegrators.integrate(rk438.integrator)
    problem = default.equation
    residual(q) =
        let v̇ = similar(q[0])
            problem.equation.v(v̇, 0.0, (q[0] .+ q[1]) ./ 2, problem.parameters)
            maximum(abs, q[1] .- q[0] .- tstep .* v̇) / maximum(abs, q[1] .- q[0])
        end
    @test residual(mid.q) < 1e-10
    @test residual(rk.q) > 1e-6
end

# The span ends two ulps below `62 * 8e-4`, so the last of 62 steps of `8e-4` ends past `t₁`: the
# equation's `ntime` counts it, 62 steps. The solution's grid takes it from GeometricSolutions
# 0.7.1, 63 points, and drops it up to 0.7.0, whose grid is the range `t₀:8e-4:t₁`, 61 steps on 62
# points, the last at `0.0488`. `run!` writes one slice per point of the solution's grid on both
# (K93, K127).
@testset "run! of a GeometricIntegrator over a span that is not a whole number of steps" begin
    tspan = (0.0, prevfloat(prevfloat(62 * 8e-4)))
    tstep = 8e-4

    model = lenard_bernstein(LenardBernstein)
    method = VlasovMethods.GeometricIntegrator(model, tspan, tstep)
    @test ntime(method.equation) == length(tspan[1]:tstep:tspan[2]) == 62
    h5file = joinpath(mktempdir(), "geometric_integrator.hdf5")
    @test run!(method, h5file) === model.distribution

    # the steps are the states of `integrate` on the same problem, at the times of its solution
    sol = GeometricIntegrators.integrate(
        VlasovMethods.GeometricIntegrator(
        lenard_bernstein(LenardBernstein), tspan, tstep).integrator)
    @test ntime(sol) + 1 == (pkgversion(GeometricSolutions) ≥ v"0.7.1" ? 63 : 62)
    h5open(h5file, "r") do h5
        traj = ParticleTrajectory(h5)
        @test length(traj) == ntime(sol) + 1
        @test timesteps(traj) == [sol.t[n] for n in 0:ntime(sol)]
        @test traj[1].x == traj[end].x
        @test traj[end].v[1, :] == model.distribution.particles.v[1, :]
        @test all(traj[n + 1].v[1, :] == sol.q[n] for n in 0:ntime(sol))
    end
end
