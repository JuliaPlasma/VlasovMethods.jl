using GeometricIntegrators: GeometricIntegrators
using GeometricSolvers: GeometricSolvers
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature, nbasis, (..)
using StableRNGs
using Test
using VlasovMethods

# The solver of the implicit midpoint rule of the `GeometricIntegrator` of the three
# Lenard–Bernstein models of a 1D velocity space: GeometricSolvers' matrix-free Newton–GMRES by
# default, and with `solver = nothing` the method's default of GeometricIntegratorsBase,
# GeometricSolvers' Newton with a dense LU factorisation of the Jacobian.

const LB_MODELS = (LenardBernstein, ConservativeLenardBernstein,
    RescaledConservativeLenardBernstein)

# `N` particles in `T`, drawn uniformly on `[-2, 2]` with weights of their own, drawn on
# `[0.5, 1.5]` and normalised, on a quadratic basis of `ncells + 2` functions on `[-2.5, 2.5]`,
# `M = 9` by default. The projection stays positive at every particle (KNOWN_ISSUES.md, K8).
function weighted_lenard_bernstein(M, ::Type{T}, N; ncells = 7) where {T}
    rng = StableRNG(1234)
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pdist = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, N); variables = vars))
    pdist.particles.v[1, :] .= T.(4 .* rand(rng, N) .- 2)
    w = 0.5 .+ rand(rng, N)
    pdist.particles.w[1, :] .= T.(w ./ sum(w))
    axis = BSplineBasis(UniformMesh(ncells, T(-2.5) .. T(2.5)), 2, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))
    return M(pdist, CollisionEntropy(sdist))
end

function midpoint(model, tspan, tstep; kwargs...)
    VlasovMethods.GeometricIntegrator(model, tspan, tstep,
        GeometricIntegrators.ImplicitMidpoint(); kwargs...)
end

# `n` steps of `method` from its initial condition: the states, the status that each step returns,
# the largest count of inner GMRES iterations of each step where the method has a solver whose
# linear method is a `GMRES`, and the residual of the implicit midpoint rule of each step relative
# to the largest velocity.
function steps(method, n)
    problem = method.equation
    int = method.integrator
    h = VlasovMethods.GeometricEquations.timestep(problem)
    q = [collect(problem.ics.q)]
    status = Any[]
    inner = Int[]
    step = GeometricIntegrators.GeometricIntegratorsBase.solutionstep(
        int, VlasovMethods.GeometricEquations.initialstate(problem))
    for k in 1:n
        GeometricIntegrators.reset!(step, k * h)
        push!(status, GeometricIntegrators.integrate!(step, int))
        push!(q, collect(step.q))
        int.solver !== nothing && int.solver.method.linsolve isa GeometricSolvers.GMRES &&
            push!(inner, GeometricSolvers.max_inner_iterations(int.solver))
    end
    v̇ = similar(q[1])
    residual = map(1:n) do k
        problem.equation.v(v̇, zero(h), (q[k] .+ q[k + 1]) ./ 2, problem.parameters)
        maximum(abs, q[k + 1] .- q[k] .- h .* v̇) / maximum(abs, q[k + 1])
    end
    return (; q, status, inner, residual)
end

@testset "the solver of GeometricIntegrator(::$(nameof(M)), …, ImplicitMidpoint()), $T" for M in LB_MODELS,
    T in (Float32, Float64)

    model = weighted_lenard_bernstein(M, T, 200)
    h = T(1e-2)

    # the default: GeometricSolvers' Newton with GMRES, the forcing fixed at `64eps(T)`, room for
    # `max(30, M + 3)` inner iterations, 30 at `M = 9`, and the absolute residual test
    int = midpoint(model, (zero(T), h), h).integrator
    @test int.solver.method isa GeometricSolvers.Newton{<:GeometricSolvers.GMRES}
    @test int.solver.method.linsolve.forcing === GeometricSolvers.FixedForcing(64eps(T))
    @test int.solver.method.linsolve.maxiter == 30
    @test int.solver.options.f_reltol == 0

    # beyond `M = 27` the cap is `M + 3`: 45 for the 42 functions on 40 cells
    wide = weighted_lenard_bernstein(M, T, 200; ncells = 40)
    @test nbasis(wide.entropy.distribution.basis) == 42
    @test VlasovMethods._lb_solver(GeometricIntegrators.ImplicitMidpoint(), wide).linsolve.maxiter ==
          45

    # `solver = nothing` takes the method's default of GeometricIntegratorsBase, Newton with a dense
    # LU factorisation of the Jacobian, with the integrator's default options
    dense = midpoint(model, (zero(T), h), h; solver = nothing).integrator
    @test dense.solver.method.linsolve isa GeometricSolvers.LUFactorization
    @test !(dense.solver isa typeof(int.solver))

    # a given solver passes on, with the absolute residual test. The solver holds the method
    # adapted to the real type of the iterate, so in `Float32` it is another object than `given`:
    # its fields are compared instead.
    given = GeometricSolvers.Newton(; linsolve = GeometricSolvers.GMRES(; maxiter = 50))
    custom = midpoint(model, (zero(T), h), h; solver = given).integrator
    @test custom.solver.method.linsolve.maxiter == 50
    @test custom.solver.method.linsolve.forcing isa
          GeometricSolvers.EisenstatWalkerChoice2{T}
    @test custom.solver.options.f_reltol == 0

    # every other method has no default solver
    @test VlasovMethods._lb_solver(GeometricIntegrators.RK438(), model) === nothing
end

@testset "the default implicit midpoint of $(nameof(M)) holds no dense matrix, $T, N = $N" for M in LB_MODELS,
    T in (Float32, Float64), N in (200, 2000)

    # after one step, which builds the GMRES workspace, the integrator holds at most 164 N values
    # (Float32, N = 200), the Krylov basis of `maxiter + 1` columns, the work vectors and the model;
    # the bound of `(2 maxiter + 128) N` values is linear in N
    model = weighted_lenard_bernstein(M, T, N)
    h = T(1e-2)
    int = midpoint(model, (zero(T), h), h)
    GeometricIntegrators.integrate(int.integrator)
    maxiter = int.integrator.solver.method.linsolve.maxiter
    @test Base.summarysize(int.integrator) ≤ (2maxiter + 128) * N * sizeof(T)

    # the control, at the small N only: the dense Newton of `solver = nothing` holds the N × N
    # Jacobian
    if N ≤ 200
        dense = midpoint(model, (zero(T), h), h; solver = nothing)
        @test Base.summarysize(dense.integrator) ≥ N^2 * sizeof(T)
    end
end

@testset "the matrix-free implicit midpoint of $(nameof(M)) agrees with the dense Newton, $T" for M in LB_MODELS,
    T in (Float32, Float64)

    nsteps = 5
    h = T(1e-2)
    tspan = (zero(T), nsteps * h)
    matrix_free = midpoint(weighted_lenard_bernstein(M, T, 200), tspan, h)
    dense = midpoint(weighted_lenard_bernstein(M, T, 200), tspan, h; solver = nothing)
    mf = steps(matrix_free, nsteps)
    de = steps(dense, nsteps)

    # each step returns its status, in the element type of the state, and succeeds
    @test all(s -> s isa GeometricSolvers.SolverStatus{T}, mf.status)
    @test all(s -> s isa GeometricSolvers.SolverStatus{T}, de.status)
    @test all(s -> s.code == GeometricSolvers.SUCCESS, mf.status)
    @test all(s -> s.code == GeometricSolvers.SUCCESS, de.status)
    @test length(mf.status) == length(de.status) == nsteps

    # no Newton step reaches the cap of its inner GMRES iterations; the dense run has none
    maxiter = matrix_free.integrator.solver.method.linsolve.maxiter
    @test length(mf.inner) == nsteps
    @test all(<(maxiter), mf.inner)
    @test isempty(de.inner)

    # each step solves the implicit midpoint rule to round-off: the residual `q₁ - q₀ - h f`
    # carries the roundings of `q₁`, `q₀` and their difference, and `h` times the error of `f`,
    # below `4eps(T)` relative to the largest velocity. With the relative residual test of
    # GeometricSolvers' default, `f_reltol = √eps`, a `Float64` step stops at 11 to 904 eps.
    @test maximum(mf.residual) ≤ 4eps(T)
    @test maximum(de.residual) ≤ 4eps(T)

    # both solve each step to round-off, so the states differ by round-off, bounded by two
    # roundings per step relative to the largest value
    @test maximum(abs, mf.q[end] .- de.q[end]) ≤ nsteps * 2eps(T) * maximum(abs, de.q[end])
    @test mf.q[end] != mf.q[1]
end

@testset "the default implicit midpoint of $(nameof(M)) conserves the momentum and the energy and decreases the entropy, $T" for M in (
        ConservativeLenardBernstein, RescaledConservativeLenardBernstein),
    T in (Float32, Float64)

    # the span keeps every particle inside the spline domain `[-2.5, 2.5]`; at 20 steps one leaves
    nsteps = 10
    h = T(1e-2)
    N = 200
    run(method = GeometricIntegrators.ImplicitMidpoint()) = steps(
        VlasovMethods.GeometricIntegrator(weighted_lenard_bernstein(M, T, N),
            (zero(T), nsteps * h), h, method), nsteps)
    model = weighted_lenard_bernstein(M, T, N)
    w = model.distribution.particles.w[1, :]
    res = run()

    # the midpoint rule conserves the particle momentum `Σ w v` and energy `Σ w v²`, both invariants
    # of the right-hand side, up to the residual `r` of each step: the momentum changes by `Σ w r`
    # and the energy by `Σ w r (q₀ + q₁)`, with `Σ w = 1`. The pairwise sums add
    # `log₂(N)` roundings each.
    vmax = maximum(q -> maximum(abs, q), res.q)
    sums = 2 * ceil(Int, log2(N))
    P = [sum(w .* q) for q in res.q]
    E = [sum(w .* q .^ 2) for q in res.q]
    boundP = (4nsteps + sums) * eps(T) * vmax
    boundE = (8nsteps + sums) * eps(T) * vmax^2
    @test maximum(abs, P .- P[1]) ≤ boundP
    @test maximum(abs, E .- E[1]) ≤ boundE

    # the control: the explicit Euler rule breaks the energy by at least ten times the bound; it
    # keeps the momentum, a linear invariant, as every Runge–Kutta method does. The explicit
    # midpoint rule changes the energy by only 2.5e-5 in `Float32`, inside the bound.
    explicit = run(GeometricIntegrators.ExplicitEuler())
    @test abs(sum(w .* explicit.q[end] .^ 2) - E[1]) ≥ 10boundE

    # the entropy `S_h` of the projection decreases from step to step
    sdist = model.entropy.distribution
    S = map(res.q) do q
        projection(q, model.distribution, sdist)
        CollisionEntropy(sdist)()
    end
    @test all(diff(S) .< 0)
end
