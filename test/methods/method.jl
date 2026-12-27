import GeometricBase
import GeometricIntegrators
import GeometricSolvers
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature, TensorProductBasis,
                     TensorProductQuadrature, nbasis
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

@testset "CollisionIntegrator resolves the default scheme of each model and gradient" begin
    function particles(v)
        d, n = size(v)
        vars = d == 1 ? (x = 1:1, v = 2:2, z = 1:2, w = 3:3) :
               (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
        pd = ParticleDistribution(1, d, ParticleList(zeros(d + 2, n); variables = vars))
        pd.particles.v .= v
        pd.particles.w[1, :] .= (1:n) ./ sum(1:n)
        return pd
    end
    axis = BSplineBasis(UniformMesh(8, -2.0 .. 2.0), 3, Free())
    entropy_1d() = CollisionEntropy(
        SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(nbasis(axis))))
    function entropy_2d()
        B = TensorProductBasis((axis, axis))
        CollisionEntropy(
            SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(size(B)...)))
    end
    v1 = reshape(collect(range(-1.5, 1.5; length = 16)), 1, 16)
    v2 = vcat(repeat(range(-1.2, 1.2; length = 4); outer = 4)',
        repeat(range(-1.1, 1.3; length = 4); inner = 4)')

    gradients = (GonzalezGradient(), AVFGradient(5))
    for model in (MetriplecticLenardBernstein(particles(v1), entropy_1d()),
        PairwiseLandau(particles(v2), entropy_2d()))
        int = CollisionIntegrator(model, 1e-3; abstol = 1e-12)
        @test int.scheme ==
              (model isa PairwiseLandau ? DiscreteGradientScheme(GonzalezGradient()) :
               MidpointScheme())
        for gradient in gradients
            @test CollisionIntegrator(model, 1e-3; gradient, abstol = 1e-12).scheme ==
                  DiscreteGradientScheme(gradient)
        end
    end

    landau = Landau(particles(v2), entropy_2d())
    @test CollisionIntegrator(landau, 1e-3; abstol = 1e-12).scheme == MidpointScheme()
    lb = LenardBernstein(particles(v1), entropy_1d())
    @test CollisionIntegrator(lb, 1e-3; abstol = 1e-12).scheme == MidpointScheme()
    for gradient in gradients
        @test_throws r"^ArgumentError: CollisionIntegrator: Landau uses MidpointScheme" CollisionIntegrator(
            landau, 1e-3; gradient, abstol = 1e-12)
        @test_throws r"^ArgumentError: CollisionIntegrator: LenardBernstein does not support DiscreteGradientScheme" CollisionIntegrator(
            lb, 1e-3; gradient, abstol = 1e-12)
    end
end

@testset "CollisionIntegrator MidpointScheme steps non-metriplectic CollisionOperators through Hermite startup" begin
    npart = 64
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    for T in (Float32, Float64)
        axis = BSplineBasis(UniformMesh(8, T(-2.0) .. T(2.0)), 3, Free())
        abstol = T == Float32 ? T(1e-5) : T(1e-10)
        for M in (LenardBernstein, ConservativeLenardBernstein,
            RescaledConservativeLenardBernstein)
            pd = ParticleDistribution(
                1, 1, ParticleList(zeros(T, 3, npart); variables = vars))
            v0 = collect(range(T(-1.5), T(1.5); length = npart))
            pd.particles.v[1, :] .= v0
            pd.particles.w[1, :] .= one(T) / npart
            sd = SplineDistribution(
                1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))
            model = M(pd, CollisionEntropy(sd); ν = one(T))
            int = CollisionIntegrator(model, T(1e-4); scheme = MidpointScheme(), abstol)
            for _ in 1:5
                r = step!(int)
                @test r.residual isa T
                @test r.residual ≤ abstol
                @test eltype(model.distribution.particles.v) === T
            end
            @test int.step_count == 5
            @test model.distribution.particles.v[1, :] != v0
        end
    end
end

@testset "CollisionIntegrator accepted-state out-of-domain rollback on non-metriplectic operators, $T" for T in (
    Float32, Float64)
    npart = 64
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    # Case 1: loose abstol accepts initial iterate whose endpoint leaves the domain
    axis1 = BSplineBasis(UniformMesh(8, T(-2.0) .. T(2.0)), 3, Free())
    for M in (LenardBernstein, ConservativeLenardBernstein,
        RescaledConservativeLenardBernstein)
        pd = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, npart); variables = vars))
        pd.particles.v[1, :] .= collect(range(T(-1.99), T(1.99); length = npart))
        pd.particles.w[1, :] .= one(T) / npart
        sd = SplineDistribution(
            1, 1, axis1, SplineQuadrature(axis1), zeros(T, nbasis(axis1)))
        model = M(pd, CollisionEntropy(sd); ν = T(100.0))
        v0 = copy(model.distribution.particles.v)
        int = CollisionIntegrator(
            model, one(T); scheme = MidpointScheme(), abstol = T(1e10), extrapolate = false)
        @test_throws r"^DomainError with .*:\n[0-9]+ of [0-9]+ particles left" step!(int)
        @test eltype(model.distribution.particles.v) === T
        @test model.distribution.particles.v == v0
        @test int.step_count == 0
    end

    # Case 2: tight abstol on LenardBernstein where v_mid stays inside [-2.02, 2.02] while
    # accepted endpoint vn + h * f leaves the domain
    axis2 = BSplineBasis(UniformMesh(8, T(-2.02) .. T(2.02)), 3, Free())
    abstol_tight = T == Float32 ? T(1e-5) : T(1e-12)
    pd = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, npart); variables = vars))
    vs = collect(range(T(-2.0), T(2.0); length = npart))
    pd.particles.v[1, :] .= vs
    w_raw = exp.(-T(3) .* vs .^ 2) .+ T(0.01)
    pd.particles.w[1, :] .= w_raw ./ sum(w_raw)
    sd = SplineDistribution(
        1, 1, axis2, SplineQuadrature(axis2), zeros(T, nbasis(axis2)))
    model = LenardBernstein(pd, CollisionEntropy(sd); ν = one(T))
    v0 = copy(model.distribution.particles.v)
    int = CollisionIntegrator(
        model, T(0.02); scheme = MidpointScheme(), abstol = abstol_tight,
        extrapolate = false)
    @test_throws r"^DomainError with .*:\n[0-9]+ of [0-9]+ particles left" step!(int)
    @test eltype(model.distribution.particles.v) === T
    @test model.distribution.particles.v == v0
    @test int.step_count == 0
end

@testset "CollisionIntegrator large max_iters clamping and scaled L2 residual norm, $T" for T in (
    Float32, Float64)
    npart = 32
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pd = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, npart); variables = vars))
    pd.particles.v[1, :] .= collect(range(T(-2.0), T(2.0); length = npart))
    pd.particles.w[1, :] .= one(T) / npart
    axis = BSplineBasis(UniformMesh(8, T(-2.5) .. T(2.5)), 3, Free())
    sd = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))
    mlb = MetriplecticLenardBernstein(pd, CollisionEntropy(sd); ν = one(T))

    int_max = CollisionIntegrator(mlb, T(1e-3); max_iters = typemax(Int))
    @test int_max.max_iters == typemax(Int)
    @test int_max.options.max_iterations == typemax(Int32)

    over32 = Int(typemax(Int32)) + 2
    int_pic = CollisionIntegrator(
        mlb, T(1e-3); method = GS.Picard(), max_iters = over32)
    @test int_pic.max_iters == over32
    @test int_pic.options.max_iterations == typemax(Int32)

    @test_throws r"^ArgumentError: CollisionIntegrator: max_iters exceeds typemax" CollisionIntegrator(
        mlb, T(1e-3); max_iters = Int128(typemax(Int)) + 1)

    # Scaled L2 residual norm avoids overflow above sqrt(floatmax(T))
    big_val = T == Float32 ? T(1e25) : T(1e160)
    y_big = fill(big_val, 4)
    rn = VM._residual_norm(y_big, GS.L2Norm())
    @test rn isa T
    @test isfinite(rn)
    @test isapprox(rn, T(2) * big_val; rtol = 8 * eps(T))
end

@testset "CollisionIntegrator supertype, AbstractDiscreteGradient dispatch, and pure B-spline AVFGradient(5) default" begin
    @test CollisionIntegrator <: VM.VlasovMethod
    @test !(CollisionIntegrator <: GeometricIntegrators.AbstractGeometricIntegrator)

    # Pure B-spline 1D and 2D MetriplecticLenardBernstein and 2D Landau default to AVFGradient(5),
    # not nullary AVFGradient() (2 nodes).
    axis1 = BSplineBasis(UniformMesh(8, -3.0 .. 3.0), 3, Free())
    sd1 = SplineDistribution(1, 1, axis1, SplineQuadrature(axis1), ones(nbasis(axis1)))
    smlb1 = MetriplecticLenardBernstein(sd1, CollisionEntropy(sd1))

    axis2 = BSplineBasis(UniformMesh(6, -3.0 .. 3.0), 2, Free())
    B2 = TensorProductBasis((axis2, axis2))
    sd2 = SplineDistribution(1, 2, B2, TensorProductQuadrature(B2), ones(size(B2)...))
    smlb2 = MetriplecticLenardBernstein(sd2, CollisionEntropy(sd2))
    slan2 = Landau(sd2, CollisionEntropy(sd2))

    for m in (smlb1, smlb2, slan2)
        gdef = VM._default_dg_gradient(m)
        @test gdef == AVFGradient(5)
        @test gdef != AVFGradient()
        @test GeometricBase.nnodes(gdef.quadrature) == 5

        sdef = VM._default_scheme(m, nothing)
        @test sdef == DiscreteGradientScheme(AVFGradient(5))
        @test GeometricBase.nnodes(sdef.gradient.quadrature) == 5

        int = CollisionIntegrator(m, 1e-3; abstol = 1e-10)
        @test int isa VM.VlasovMethod
        @test int.scheme == DiscreteGradientScheme(AVFGradient(5))
        @test GeometricBase.nnodes(int.scheme.gradient.quadrature) == 5
    end

    # DiscreteGradientScheme and CollisionIntegrator accept any AbstractDiscreteGradient
    M = [2.0 0.0; 0.0 3.0]
    for rule in (GonzalezGradient(), GonzalezGradient(M), MeanValueGradient(3), AVFGradient(5))
        @test rule isa GeometricIntegrators.AbstractDiscreteGradient
        sc = DiscreteGradientScheme(rule)
        @test sc.gradient == rule
        @test sc == DiscreteGradientScheme(deepcopy(rule))
        @test hash(sc) == hash(DiscreteGradientScheme(deepcopy(rule)))
        int = CollisionIntegrator(smlb1, 1e-3; gradient = rule, abstol = 1e-10)
        @test int.scheme == DiscreteGradientScheme(rule)
    end
end
