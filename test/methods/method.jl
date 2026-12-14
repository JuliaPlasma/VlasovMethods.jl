import GeometricSolvers
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature, nbasis
using Test
using VlasovMethods

const VM = VlasovMethods
const GS = GeometricSolvers

@testset "a step budget gives each member of a Fallback an equal share that never falls" begin
    # a single method takes `max_iters - 1` outer iterations after the first evaluation
    @test [VM._member_iterations(GS.Picard(), n) for n in 1:6] == 0:5
    @test [VM._member_iterations(GS.Anderson(4), n) for n in 1:6] == 0:5

    two = GS.Fallback(GS.Anderson(4), GS.Picard(; damping = 0.5))
    three = GS.Fallback(GS.Picard(; damping = 0.5), GS.Anderson(3), GS.Broyden(4))
    @test [VM._member_iterations(two, n) for n in 1:8] == [0, 0, 1, 1, 2, 2, 3, 3]
    @test [VM._member_iterations(three, n) for n in 1:8] == [0, 0, 0, 1, 1, 1, 2, 2]

    for method in (GS.Fallback(GS.Anderson(4)), two, three,
        VM._LANDAU_DEFAULT_METHOD, VM._MLB_DEFAULT_METHOD)
        m = length(method.members)
        shares = [VM._member_iterations(method, n) for n in 1:200]
        # no member gets fewer iterations when the budget grows
        @test all(n -> shares[n + 1] ≥ shares[n], 1:199)
        # the members together take at most `max_iters - 1` outer iterations, and one more
        # iteration for each would exceed it
        @test all(n -> m * shares[n] ≤ n - 1 < m * (shares[n] + 1), 1:200)
    end

    # the shares of the default methods at the default budgets of the steps
    @test VM._member_iterations(VM._LANDAU_DEFAULT_METHOD, 100) == 49
    @test VM._member_iterations(VM._MLB_DEFAULT_METHOD, 1000) == 499
end

@testset "the methods that need a Jacobian" begin
    for method in (GS.Picard(), GS.Picard(; damping = 0.5), GS.Anderson(4), GS.Broyden(4),
        VM._LANDAU_DEFAULT_METHOD, VM._MLB_DEFAULT_METHOD)
        @test !VM._needs_jacobian(method)
    end
    for method in (GS.Newton(), GS.Newton(; linsolve = GS.GMRES()),
        GS.Fallback(GS.Anderson(4), GS.Newton()))
        @test VM._needs_jacobian(method)
    end
end

@testset "CollisionIntegrator and discrete_gradient_step! split Fallback budgets via _member_iterations" begin
    npart = 64
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pdist = ParticleDistribution(1, 1, ParticleList(zeros(Float64, 3, npart); variables = vars))
    pdist.particles.v[1, :] .= collect(range(-2.0, 2.0; length = npart))
    pdist.particles.w[1, :] .= 1.0 / npart
    axis = BSplineBasis(UniformMesh(16, -2.0 .. 2.0), 3, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(nbasis(axis)))
    mlb = MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist); bracket = JeyakumarBracket())

    two = GS.Fallback(GS.Picard(; damping = 1e-3), GS.Anderson(4))
    three = GS.Fallback(GS.Picard(; damping = 1e-3), GS.Picard(; damping = 1e-3), GS.Anderson(4))
    for scheme in (MidpointScheme(), DiscreteGradientScheme(GonzalezGradient()))
        for (m, budget) in ((GS.Picard(), 10), (two, 11), (three, 13))
            int = CollisionIntegrator(
                mlb, 1e-3; scheme, abstol = 1e-12, max_iters = budget,
                method = m)
            @test int.options.max_iterations == VM._member_iterations(m, budget)
        end
    end

    # Live budget enforcement: a slow first member fails, and the fast second member converges
    # only when `fld(max_iters - 1, 2)` reaches the budget `k - 1` it needs alone.
    slow = GS.Picard(; damping = 1e-3)
    fast = GS.Anderson(GS.Picard(; damping = 0.5), 3)
    fallback = GS.Fallback(slow, fast)
    abstol = 3.0e-16 * sqrt(npart)
    function converges(method, max_iters; dg = false)
        pd = ParticleDistribution(1, 1, ParticleList(zeros(Float64, 3, npart); variables = vars))
        pd.particles.v[1, :] .= collect(range(-2.0, 2.0; length = npart))
        pd.particles.w[1, :] .= 1.0 / npart
        sd = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(nbasis(axis)))
        m = MetriplecticLenardBernstein(pd, CollisionEntropy(sd); bracket = JeyakumarBracket())
        try
            if dg
                discrete_gradient_step!(m, 1e-3; abstol = 1e-12, max_iters, method)
            else
                int = CollisionIntegrator(
                    m, 1e-3; scheme = MidpointScheme(), abstol, max_iters,
                    method, extrapolate = false)
                step!(int)
            end
            return true
        catch e
            e isa ErrorException || rethrow()
            return false
        end
    end

    k_mp = findfirst(n -> converges(fast, n; dg = false), 1:60)
    @test k_mp !== nothing && k_mp ≥ 3
    @test !converges(slow, k_mp; dg = false)
    @test !converges(fallback, 2 * (k_mp - 1); dg = false)
    @test converges(fallback, 2 * (k_mp - 1) + 1; dg = false)

    k_dg = findfirst(n -> converges(fast, n; dg = true), 1:60)
    @test k_dg !== nothing && k_dg ≥ 3
    @test !converges(slow, k_dg; dg = true)
    @test !converges(fallback, 2 * (k_dg - 1); dg = true)
    @test converges(fallback, 2 * (k_dg - 1) + 1; dg = true)
end

@testset "CollisionIntegrator MidpointScheme steps non-metriplectic CollisionOperators through Hermite startup" begin
    npart = 64
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    axis = BSplineBasis(UniformMesh(8, -2.0 .. 2.0), 3, Free())
    for M in (LenardBernstein, ConservativeLenardBernstein, RescaledConservativeLenardBernstein)
        pd = ParticleDistribution(1, 1, ParticleList(zeros(Float64, 3, npart); variables = vars))
        pd.particles.v[1, :] .= collect(range(-1.5, 1.5; length = npart))
        pd.particles.w[1, :] .= 1.0 / npart
        sd = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(nbasis(axis)))
        model = M(pd, CollisionEntropy(sd))
        int = CollisionIntegrator(model, 1e-4; scheme = MidpointScheme(), abstol = 1e-10)
        for _ in 1:5
            r = step!(int)
            @test r.residual ≤ 1e-10
        end
        @test int.step_count == 5
    end
end
