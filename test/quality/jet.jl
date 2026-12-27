using JET
using ForwardDiff
using LinearAlgebra
using ParticleMethods: ParticleList
using PoissonSolvers
using Random
using ReducedBasisMethods: get_DEIM_indices
using ReducedComplexityModeling: ParameterSpace, Parameter
using SimpleSplines: SplineQuadrature, TensorProductQuadrature
using VlasovMethods
using VlasovMethods: AnalyticHamiltonian, DEIMElectricField, IntegratorParameters,
                     ReducedElectricField, ReducedIntegratorCache, SAcceleration,
                     ScaledField,
                     Snapshots, VAcceleration, VlasovHamiltonian, coefficients, efield!,
                     energy, full_leapfrog_step!, leapfrog_step!, s_drift!, s_lorentz!,
                     save_full_solution, save_solution, update!
using ElectromagneticFields
# the two packages of the HNN extension, which the last block below analyses
using AbstractNeuralNetworks: AbstractNeuralNetworks, Chain, Dense, NeuralNetwork, params
using GeometricOptimizers: GradientMethod, TrainingOptimizer
using Test

include("../helpers/external_fields.jl")
include("../helpers/poisson_field.jl")

# Static optimisation analysis of the hot paths: every function of `src/` that a test file
# asserts with `min_allocated`, at the concrete argument types those tests pass. A runtime
# dispatch on one of these paths is what the allocation tests measure only indirectly.
# Each further element type that a test outside `test/quality/` passes directly to the same
# method is analysed at it too: the external-field tests run in `Float64` and `Float32`, so
# each of their methods is analysed once per precision.

if isdefined(JET, :JET_AVAILABLE) ? JET.JET_AVAILABLE : JET.JET_LOADABLE
    # test/distributions/spline_distribution.jl: projection onto a 1-D velocity space
    pd1 = ParticleDistribution(1, 1, 10)
    sd1 = SplineDistribution(1, 1, 21, 4, (-6.0, 6.0), 0, Free())
    v1 = pd1.particles.v[1, :]
    @test isempty(JET.get_reports(JET.report_opt(projection,
        (typeof(v1), typeof(pd1), typeof(sd1)); target_modules = (VlasovMethods,))))

    # test/distributions/spline_distribution.jl: projection onto a 2-D velocity space
    pd2 = ParticleDistribution(1, 2, 10)
    sd2 = SplineDistribution(1, 2, 11, 4, (-6.0, 6.0), 0, Free())
    @test isempty(JET.get_reports(JET.report_opt(projection,
        (typeof(pd2.particles.v), typeof(pd2), typeof(sd2));
        target_modules = (VlasovMethods,))))

    # test/integration/vlasov_poisson.jl: the Vlasov–Poisson right-hand side, on its two
    # `min_allocated` calls, at the `Float64` argument types of that test.
    pmodel = VlasovPoisson(ParticleDistribution(1, 1, 10),
        Potential(PeriodicBasisSpline((0.0, 1.0), 3, 16)))
    pmethod = SplittingMethod(pmodel, (0.0, 1.0), 0.1)
    pparams = pmethod.equation.parameters
    pz = pmodel.distribution.particles.z
    pż = similar(pz)
    @test isempty(JET.get_reports(JET.report_opt(VAcceleration(pmodel),
        (typeof(pż), Float64, typeof(pz), typeof(pparams));
        target_modules = (VlasovMethods,))))
    @test isempty(JET.get_reports(JET.report_opt(SAcceleration(pmodel),
        (typeof(pż), Float64, typeof(pz), Float64, typeof(pparams));
        target_modules = (VlasovMethods,))))

    # test/models/vlasov_with_external_fields.jl and
    # test/integration/electromagnetic_fields_ext.jl: the external-field push, on the
    # `min_allocated` calls of `test_push_does_not_allocate`, at the argument types those files pass
    # — a copied state matrix, in both precisions, with the constant `UniformField` and the ABC
    # `FieldFunctions` the extension adapts.
    for T in (Float64, Float32)
        for field in (UniformField(zeros(T, 3), zeros(T, 3)),
            FieldFunctions(ABCEquilibrium(T(1.3), T(0.7), T(0.45))))
            model = VlasovWithExternalFields(
                particle_distribution(T, 10), field; charge = 2, mass = 3)
            params = SplittingMethod(model, (zero(T), one(T)), T(0.1)).equation.parameters
            z = copy(model.distribution.particles.z)
            for f in (s_drift!, s_lorentz!)
                @test isempty(JET.get_reports(JET.report_opt(f,
                    (typeof(z), T, typeof(z), T, typeof(params));
                    target_modules = (VlasovMethods,))))
            end
        end
    end
    # test/integration/sodeensemble.jl: the Hamiltonian invariant, on its `min_allocated` call, at
    # the types of an ensemble member's state and parameters, which the test builds as copies.
    pensemble = (w = copy(pmodel.distribution.particles.w),)
    @test isempty(JET.get_reports(JET.report_opt(VlasovHamiltonian(pmodel),
        (Float64, typeof(copy(pz)), typeof(pensemble));
        target_modules = (VlasovMethods,))))

    # test/gridbased/collisions.jl: the three hot index paths, asserted zero allocations through
    # `min_allocated`
    nx, nv = 3, 5
    vc = collect(range(-3.0, 3.0; length = nv))
    qc = VlasovMethods.QuadraticCollisions(
        nx, nv, 1.0 / nx, (vc[end] - vc[1]) / (nv - 1), vc)
    ct = VlasovMethods.CollisionTensor(Float64, nx, nv, qc)
    Nc = nx * nv
    rt = VlasovMethods.ReducedCollisionTensor(ct, ones(Nc, 2), ones(Nc, 3), ones(Nc, 2))
    @test isempty(JET.get_reports(JET.report_opt(qc,
        (CartesianIndex{2}, CartesianIndex{2}, CartesianIndex{2});
        target_modules = (VlasovMethods,))))
    @test isempty(JET.get_reports(JET.report_opt(getindex,
        (typeof(ct), Int, Int, Int); target_modules = (VlasovMethods,))))
    @test isempty(JET.get_reports(JET.report_opt(getindex,
        (typeof(rt), Int, Int, Int); target_modules = (VlasovMethods,))))

    # test/electric_field.jl and test/particles/electric_field.jl: the full-order field and the
    # two reduced fields, on their `min_allocated` calls, at the `Float64` and `Float32` argument
    # types those files pass. Each field is analysed once per precision, because each test file
    # runs both.
    for T in (Float64, Float32)
        # `poisson_field` sets the same seed; the `randn` draws below continue its stream
        Random.seed!(1234)
        efield, q, w = poisson_field(T; n = 200)
        Ψₓ = Matrix(qr(randn(T, 200, 20)).Q)
        Ψₑ = Matrix(qr(randn(T, 200, 8)).Q)
        p = get_DEIM_indices(Ψₑ)
        X = Ψₓ' * q
        E = similar(X)
        for f in (efield, ReducedElectricField(efield, Ψₓ, X),
            DEIMElectricField(efield, Ψₓ, Ψₑ, p, X))
            @test isempty(JET.get_reports(JET.report_opt(update!,
                (typeof(f), typeof(X), typeof(w), T); target_modules = (VlasovMethods,))))
            @test isempty(JET.get_reports(JET.report_opt(efield!,
                (typeof(f), typeof(E), typeof(X)); target_modules = (VlasovMethods,))))
            @test isempty(JET.get_reports(JET.report_opt(f,
                (typeof(E), typeof(X), typeof(w), T); target_modules = (VlasovMethods,))))
            @test isempty(JET.get_reports(JET.report_opt(energy,
                (typeof(f),); target_modules = (VlasovMethods,))))
        end
    end

    # test/particles/time_marching.jl and test/particles/reduced_equations.jl: the leapfrog step
    # and the save of the reduced march, and the gradient of the analytic Hamiltonian, on the
    # `min_allocated` calls of those two files, at their `Float64` and `Float32` argument types.
    for T in (Float64, Float32)
        field, x, _ = poisson_field(T; n = 200)
        Ψ = Matrix(qr(randn(T, 200, 20)).Q)
        X = Ψ' * x
        efield = ReducedElectricField(field, Ψ, X)
        nh = length(coefficients(efield))
        SS = Snapshots(T, 1, 200, nh, 11, ParameterSpace(Parameter(:β, T(6), T(6), 1)))
        ip = IntegratorParameters(T(1e-4), 10, 11, nh, 200, 1)
        ic = ReducedIntegratorCache(ip, 20)

        @test isempty(JET.get_reports(JET.report_opt(leapfrog_step!,
            (typeof(ic), typeof(efield), T, T); target_modules = (VlasovMethods,))))
        @test isempty(JET.get_reports(JET.report_opt(save_solution,
            (typeof(SS), typeof(ic), typeof(Ψ), typeof(efield), Int, T, Int);
            target_modules = (VlasovMethods,))))

        h = AnalyticHamiltonian(T(6))
        xg = randn(Xoshiro(5), T, 1000)
        gg = zeros(T, 1000)
        @test isempty(JET.get_reports(JET.report_opt(h,
            (typeof(gg), T, typeof(xg), typeof(NamedTuple()));
            target_modules = (VlasovMethods,))))

        # the `Dual` states of Newton's `JacobianAutodiff`, which the Lobatto run passes
        xd = ForwardDiff.Dual.(xg, one(T))
        gd = similar(xd)
        @test isempty(JET.get_reports(JET.report_opt(h,
            (typeof(gd), T, typeof(xd), typeof(NamedTuple()));
            target_modules = (VlasovMethods,))))
    end

    # test/electric_field.jl: the χ-scaled field, on its `min_allocated` calls, at the `Float64` and
    # `Float32` argument types that file passes.
    for T in (Float64, Float32)
        Random.seed!(1234)
        field, q, w = poisson_field(T; n = 200)
        sc = ScaledField(field, T(2))
        E = similar(q)
        @test isempty(JET.get_reports(JET.report_opt(update!,
            (typeof(sc), typeof(q), typeof(w), T); target_modules = (VlasovMethods,))))
        @test isempty(JET.get_reports(JET.report_opt(efield!,
            (typeof(sc), typeof(E), typeof(q)); target_modules = (VlasovMethods,))))
        @test isempty(JET.get_reports(JET.report_opt(energy,
            (typeof(sc),); target_modules = (VlasovMethods,))))
        @test isempty(JET.get_reports(JET.report_opt(coefficients,
            (typeof(sc),); target_modules = (VlasovMethods,))))
    end

    # test/particles/time_marching.jl: the step and the save of the full-order march, on their
    # `min_allocated` calls, at their `Float64` and `Float32` argument types.
    for T in (Float64, Float32)
        Random.seed!(1234)
        field, q, w = poisson_field(T; n = 200)
        x, v, a = copy(q), copy(q), similar(q)
        SS = Snapshots(T, 1, length(q), length(coefficients(field)), 11,
            ParameterSpace(Parameter(:β, T(6), T(6), 1)))
        @test isempty(JET.get_reports(JET.report_opt(full_leapfrog_step!,
            (typeof(x), typeof(v), typeof(a), typeof(w), typeof(field), T, T);
            target_modules = (VlasovMethods,))))
        @test isempty(JET.get_reports(JET.report_opt(save_full_solution,
            (typeof(SS), typeof(x), typeof(v), typeof(w), typeof(field), Int, T, Int);
            target_modules = (VlasovMethods,))))
    end

    # test/gridbased/vlasov_poisson_1d1v.jl: the grid right-hand side, on its two `min_allocated`
    # calls, a `Vector` state and the problem's own state, at the `Float64` and `Float32` argument
    # types of that test.
    for T in (Float64, Float32)
        xd = (zero(T), T(4π))
        gdist = GridDistribution(ones(T, 16, 64), xd, (T(-7.5), T(7.5)))
        gmodel = VlasovPoisson(gdist, Potential(FFTWBasis(xd, 16)))
        gprob = GeometricIntegrator(gmodel, (zero(T), one(T)), T(0.1)).equation
        gparams = gprob.parameters
        for gq in (vec(copy(gdist.values)), copy(gprob.ics.q))
            @test isempty(JET.get_reports(JET.report_opt(VlasovMethods._grid_1d1v_rhs!,
                (typeof(gq), T, typeof(gq), typeof(gparams)); target_modules = (VlasovMethods,))))
        end
    end

    # test/gridbased/parity.jl and test/gridbased/parity_midpoint.jl: the residual and the JVP of
    # the f⁺ solve of `ParitySplitting` and of the Schur midpoint solve of `ParityMidpoint`, on
    # their `min_allocated` calls with the step buffers, at the `Float64` and `Float32` argument
    # types of those tests.
    for T in (Float64, Float32)
        xd = (zero(T), T(4π))
        pgdist = GridDistribution(ones(T, 16, 32), xd, (T(-7.5), T(7.5)))
        pgmodel = VlasovPoisson(pgdist, Potential(FFTWBasis(xd, 16)))
        V = Vector{T}
        ps = ParitySplitting(pgmodel, (0, 1), T(0.1))
        psbuffers = VlasovMethods._parity_buffers(ps)
        @test isempty(JET.get_reports(JET.report_opt(VlasovMethods._parity_fplus_residual!,
            (V, V, typeof(ps), V, V, V, V, T, typeof(psbuffers));
            target_modules = (VlasovMethods,))))
        @test isempty(JET.get_reports(JET.report_opt(VlasovMethods._parity_fplus_jvp!,
            (V, V, typeof(ps), V, T, typeof(psbuffers)); target_modules = (VlasovMethods,))))
        pmid = ParityMidpoint(pgmodel, (zero(T), one(T)), T(0.1))
        pmbuffers = VlasovMethods._grid_parity_midpoint_buffers(pmid)
        @test isempty(JET.get_reports(JET.report_opt(
            VlasovMethods._grid_parity_midpoint_residual!,
            (V, V, typeof(pmid), V, V, V, V, T, typeof(pmbuffers));
            target_modules = (VlasovMethods,))))
        @test isempty(JET.get_reports(JET.report_opt(
            VlasovMethods._grid_parity_midpoint_jvp!,
            (V, V, V, typeof(pmid), V, V, V, T, typeof(pmbuffers));
            target_modules = (VlasovMethods,))))
    end

    # test/integration/metriplectic_solve.jl: `step!` of `CollisionIntegrator` on a
    # `MetriplecticLenardBernstein` model, in both `Float64` and `Float32`, for both
    # `MidpointScheme` and `DiscreteGradientScheme(AVFGradient(3))`.
    for T in (Float64, Float32)
        mpdist = ParticleDistribution(1, 1,
            ParticleList(zeros(T, 3, 64); variables = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)))
        mpdist.particles.w[1, :] .= one(T) / 64
        maxis = BSplineBasis(UniformMesh(16, T(-2) .. T(2)), 3, Free())
        msdist = SplineDistribution(1, 1, maxis, SplineQuadrature(maxis),
            zeros(T, nbasis(maxis)))
        mlb = MetriplecticLenardBernstein(mpdist, CollisionEntropy(msdist))
        for scheme in (MidpointScheme(), DiscreteGradientScheme(AVFGradient(3)))
            mint = CollisionIntegrator(mlb, T(1e-3); scheme, abstol = T(1e-4))
            @test isempty(JET.get_reports(JET.report_opt(step!,
                (typeof(mint),); target_modules = (VlasovMethods,))))
        end
    end

    # test/integration/landau_solver.jl: `step!` of `CollisionIntegrator` on a `Landau` model,
    # in both `Float64` and `Float32`.
    for T in (Float64, Float32)
        npart = 16
        lpdist = ParticleDistribution(1, 2,
            ParticleList(zeros(T, 4, npart); variables = (
                x = 1:1, v = 2:3, z = 1:3, w = 4:4)))
        lpdist.particles.w[1, :] .= one(T) / npart
        laxis = BSplineBasis(UniformMesh(8, T(-2) .. T(2)), 3, Free())
        lB = TensorProductBasis((laxis, laxis))
        lsdist = SplineDistribution(
            1, 2, lB, TensorProductQuadrature(lB), zeros(T, size(lB)...))
        landau = Landau(lpdist, CollisionEntropy(lsdist))
        lint = CollisionIntegrator(landau, T(1e-6); scheme = MidpointScheme(), abstol = T(1e-4))
        @test isempty(JET.get_reports(JET.report_opt(step!,
            (typeof(lint),); target_modules = (VlasovMethods,))))
    end

    # test/coadjoint/integrator.jl: the coadjoint-orbit split-step hot path on both Fourier
    # and periodic B-spline workspaces, in both `Float64` and `Float32`.
    for T in (Float64, Float32)
        cL = T(4π)
        cN = 16
        cr = 4
        chbar = coadjoint_hbar(cL, T(4.0), cr)
        function cf0(x, v)
            (one(T) + T(0.2) * cos(T(2π) * T(x) / cL)) *
            exp(-T(0.5) * T(v)^2) / sqrt(T(2π))
        end
        cfb = CoadjointFourierBasis((zero(T), cL), cN; hbar = chbar)
        csb = CoadjointSplineBasis((zero(T), cL), cN, 3; hbar = chbar)
        cdf = CoadjointOrbitDistribution(cfb, cf0; rmax = cr)
        cds = CoadjointOrbitDistribution(csb, cf0; rmax = cr)
        cwsf = CoadjointWorkspace(cdf)
        cwss = CoadjointWorkspace(cds)
        for cm in (CoadjointSplitting(2), CoadjointSplitting(2; tol = T(1e-6)))
            @test isempty(JET.get_reports(JET.report_opt(coadjoint_step!,
                (typeof(cdf), typeof(cm), typeof(cwsf), T);
                target_modules = (VlasovMethods,))))
            @test isempty(JET.get_reports(JET.report_opt(coadjoint_step!,
                (typeof(cds), typeof(cm), typeof(cwss), T);
                target_modules = (VlasovMethods,))))
        end

        # test/coadjoint/sine_basis.jl: the coadjoint-orbit split-step hot path on the
        # reflecting-wall Dirichlet sine workspace, in both `Float64` and `Float32`.
        csnb = CoadjointSineBasis((zero(T), cL), cN; hbar = chbar)
        csnd = CoadjointOrbitDistribution(
            csnb, Matrix{Complex{T}}(I, cN, cr), fill(inv(T(cr)), cr))
        csnws = CoadjointWorkspace(csnd)
        for cm in (CoadjointSplitting(2), CoadjointSplitting(4))
            @test isempty(JET.get_reports(JET.report_opt(coadjoint_step!,
                (typeof(csnd), typeof(cm), typeof(csnws), T);
                target_modules = (VlasovMethods,))))
        end

        # test/coadjoint/collisions.jl: the Kraus Lindblad collision step and its Strang-split
        # collisional step on a Fourier workspace.
        ccoll = CoadjointLindbladCollision(cfb; ν = one(T), T_eq = one(T), rmax = cr)
        ccws = CoadjointCollisionWorkspace(ccoll)
        @test isempty(JET.get_reports(JET.report_opt(coadjoint_collision_step!,
            (typeof(cdf), typeof(ccoll), T, typeof(ccws));
            target_modules = (VlasovMethods,))))
        @test isempty(JET.get_reports(JET.report_opt(coadjoint_step!,
            (typeof(cdf), typeof(CoadjointSplitting(2)), typeof(ccoll), typeof(ccws), T);
            target_modules = (VlasovMethods,))))

        # test/coadjoint/maxwell_integrator.jl: the 1D2V coadjoint-orbit Vlasov–Maxwell
        # split-step hot path on both Fourier and periodic B-spline workspaces, in both
        # `Float64` and `Float32`, for both `diamagnetic = true` and `diamagnetic = false`.
        function cmf0(x, v1, v2)
            (one(T) + T(0.2) * cos(T(2π) * T(x) / cL)) *
            exp(-T(0.5) * (T(v1)^2 + T(v2)^2)) / (T(2) * T(π))
        end
        cmA2(x) = T(0.1) * sin(T(2π) * T(x) / cL)
        cmE2(x) = T(0.05) * cos(T(2π) * T(x) / cL)
        cmstf = CoadjointMaxwellState(
            cfb, cmf0, (T(-3.0), T(3.0)), 3, cmA2, cmE2; rmax = cr)
        cmsts = CoadjointMaxwellState(
            csb, cmf0, (T(-3.0), T(3.0)), 3, cmA2, cmE2; rmax = cr)
        cmwsf = CoadjointMaxwellWorkspace(cmstf)
        cmwss = CoadjointMaxwellWorkspace(cmsts)
        cmwsf_noimp = CoadjointMaxwellWorkspace(cmstf; implicit = false)
        cmwss_noimp = CoadjointMaxwellWorkspace(cmsts; implicit = false)
        for dia in (true, false),
            cmm in (CoadjointMaxwellSplitting(2; diamagnetic = dia),
                CoadjointMaxwellSplitting(4; diamagnetic = dia, tol = T(1e-6)))

            @test isempty(JET.get_reports(JET.report_opt(coadjoint_maxwell_step!,
                (typeof(cmstf), typeof(cmm), typeof(cmwsf), T);
                target_modules = (VlasovMethods,))))
            @test isempty(JET.get_reports(JET.report_opt(coadjoint_maxwell_step!,
                (typeof(cmsts), typeof(cmm), typeof(cmwss), T);
                target_modules = (VlasovMethods,))))
            if !dia
                @test isempty(JET.get_reports(JET.report_opt(coadjoint_maxwell_step!,
                    (typeof(cmstf), typeof(cmm), typeof(cmwsf_noimp), T);
                    target_modules = (VlasovMethods,))))
                @test isempty(JET.get_reports(JET.report_opt(coadjoint_maxwell_step!,
                    (typeof(cmsts), typeof(cmm), typeof(cmwss_noimp), T);
                    target_modules = (VlasovMethods,))))
            end
        end

        # test/coadjoint/distribution_2d.jl: the 2D2V coadjoint-orbit Vlasov–Poisson
        # split-step hot path on `CoadjointFourierBasis2D`, in both `Float64` and `Float32`.
        c2b = CoadjointFourierBasis2D((zero(T), cL), (zero(T), T(3π)), 8, 6; hbar = one(T))
        function c2f0(x, y, vx, vy)
            (one(T) + T(0.2) * cos(T(2π) * T(x) / cL + T(2π) * T(y) / T(3π))) *
            exp(-T(0.5) * (T(vx)^2 + T(vy)^2)) / (T(2) * T(π))
        end
        c2d = CoadjointOrbitDistribution2D(c2b, c2f0; rmax = cr)
        c2ws = CoadjointWorkspace(c2d)
        for c2m in (CoadjointSplitting(2), CoadjointSplitting(4; tol = T(1e-6)))
            @test isempty(JET.get_reports(JET.report_opt(coadjoint_step!,
                (typeof(c2d), typeof(c2m), typeof(c2ws), T);
                target_modules = (VlasovMethods,))))
        end

        # test/coadjoint/maxwell_2d.jl: the 2D2V coadjoint-orbit Vlasov–Maxwell
        # Peierls–Coulomb split-step hot path on `CoadjointFourierBasis2D`, in both
        # `Float64` and `Float32`, for both `diamagnetic = true` and `diamagnetic = false`.
        cm2Ax(x, y) = T(0.05) * cos(T(2π) * T(y) / T(3π))
        cm2Ay(x, y) = -T(0.06) * sin(T(2π) * T(x) / cL)
        cm2Ex(x, y) = T(0.04) * sin(T(2π) * T(y) / T(3π))
        cm2Ey(x, y) = T(0.03) * cos(T(2π) * T(x) / cL)
        cm2st = CoadjointMaxwellState2D(c2b, c2f0, cm2Ax, cm2Ay, cm2Ex, cm2Ey; rmax = cr)
        cm2ws = CoadjointMaxwellWorkspace(cm2st)
        for dia in (true, false),
            cm2m in (CoadjointMaxwellSplitting(2; diamagnetic = dia),
                CoadjointMaxwellSplitting(4; diamagnetic = dia, tol = T(1e-6)))

            @test isempty(JET.get_reports(JET.report_opt(coadjoint_maxwell_step!,
                (typeof(cm2st), typeof(cm2m), typeof(cm2ws), T);
                target_modules = (VlasovMethods,))))
        end

        # test/coadjoint/distribution_3d.jl: the 3D3V coadjoint-orbit Vlasov–Poisson
        # split-step hot path on `CoadjointFourierBasis3D`, in both `Float64` and `Float32`.
        c3b = CoadjointFourierBasis3D(
            (zero(T), cL), (zero(T), T(3π)), (zero(T), T(2.5π)), 6, 4, 4; hbar = one(T))
        function c3fx(x, vx)
            (one(T) + T(0.2) * cos(T(2π) * T(x) / cL)) *
            exp(-T(0.5) * T(vx)^2) / sqrt(T(2π))
        end
        function c3fy(y, vy)
            (one(T) + T(0.15) * sin(T(2π) * T(y) / T(3π))) *
            exp(-T(0.5) * T(vy)^2) / sqrt(T(2π))
        end
        function c3fz(z, vz)
            (one(T) + T(0.1) * cos(T(2π) * T(z) / T(2.5π))) *
            exp(-T(0.5) * T(vz)^2) / sqrt(T(2π))
        end
        c3d = CoadjointOrbitDistribution3D(c3b, c3fx, c3fy, c3fz; rmax = cr)
        c3ws = CoadjointWorkspace(c3d)
        for c3m in (CoadjointSplitting(2), CoadjointSplitting(4; tol = T(1e-6)))
            @test isempty(JET.get_reports(JET.report_opt(coadjoint_step!,
                (typeof(c3d), typeof(c3m), typeof(c3ws), T);
                target_modules = (VlasovMethods,))))
        end

        # test/coadjoint/maxwell_3d.jl: the 3D3V coadjoint-orbit Vlasov–Maxwell
        # Peierls–Coulomb split-step hot path on `CoadjointFourierBasis3D`, in both
        # `Float64` and `Float32`, for both `diamagnetic = true` and `diamagnetic = false`.
        cm3Ax(x, y, z) = T(0.05) * cos(T(2π) * T(y) / T(3π))
        cm3Ay(x, y, z) = -T(0.06) * sin(T(2π) * T(x) / cL)
        cm3Az(x, y, z) = T(0.04) * cos(T(2π) * T(x) / cL + T(2π) * T(y) / T(3π))
        cm3Ex(x, y, z) = T(0.03) * sin(T(2π) * T(z) / T(2.5π))
        cm3Ey(x, y, z) = T(0.02) * cos(T(2π) * T(x) / cL)
        cm3Ez(x, y, z) = T(0.03) * sin(T(2π) * T(y) / T(3π))
        cm3st = CoadjointMaxwellState3D(
            c3b, c3fx, c3fy, c3fz, cm3Ax, cm3Ay, cm3Az, cm3Ex, cm3Ey, cm3Ez; rmax = cr)
        cm3ws = CoadjointMaxwellWorkspace(cm3st)
        for dia in (true, false),
            cm3m in (CoadjointMaxwellSplitting(2; diamagnetic = dia),
                CoadjointMaxwellSplitting(4; diamagnetic = dia, tol = T(1e-6)))

            @test isempty(JET.get_reports(JET.report_opt(coadjoint_maxwell_step!,
                (typeof(cm3st), typeof(cm3m), typeof(cm3ws), T);
                target_modules = (VlasovMethods,))))
        end

        # test/coadjoint/adiabatic.jl: in-place adiabatic Green multiplier update on 2D and 3D bases.
        @test isempty(JET.get_reports(JET.report_opt(coadjoint_adiabatic_electrons!,
            (typeof(c2b),); target_modules = (VlasovMethods,))))
        @test isempty(JET.get_reports(JET.report_opt(coadjoint_adiabatic_electrons!,
            (typeof(c3b),); target_modules = (VlasovMethods,))))
    end

    # test/flowmap/: the kick and the sweep of the flow-map method, and a point of its potential
    for T in (Float64, Float32)
        modes = FourierModes(T(4π), 3)
        W = VlasovMethods._FlowMapWork(modes, ones(T, 4))
        rule = VlasovMethods._particle_rule(T, 1)
        VT = Vector{T}
        for (f, types) in (
            (VlasovMethods._flow_map_kick!, (VT, VT, VT, VT, VT, VT, VT, T)),
            (VlasovMethods._flow_map_sweep!,
            (typeof(W), typeof(rule), T, VT, VT, Matrix{T})),
            (electric_field, (SpaceTimePotential{T}, T, T)))
            @test isempty(JET.get_reports(JET.report_opt(f, types;
                target_modules = (VlasovMethods,))))
        end
        φ = SpaceTimePotential(modes, T[0, 1], one(T), ones(T, 6, 2, 1))
        @test isempty(JET.get_reports(JET.report_opt(φ, (T, T);
            target_modules = (VlasovMethods,))))
    end

    # test/hnn.jl: the epoch of the HNN extension, at the argument types of that file's allocation
    # test. It is the one method a training run reaches a thousand times.
    let extension = Base.get_extension(VlasovMethods, :VlasovMethodsHNNExt)
        @test extension !== nothing
        m, samples, batchsize = 3, 20, 4
        model = Chain(Dense(m, m, tanh), Dense(m, m, tanh),
            Dense(m, 1, identity; use_bias = false))
        ps = deepcopy(params(NeuralNetwork(model)))
        state = extension.TrainingState(model, ps, randn(Xoshiro(4), m, samples),
            randn(Xoshiro(5), m, samples), batchsize)
        opt = TrainingOptimizer(ps; algorithm = GradientMethod(), linesearch = 1e-2)
        @test isempty(JET.get_reports(JET.report_opt(extension.epoch!,
            (typeof(state), typeof(opt), Vector{Int}, Int, Vector{Float64});
            target_modules = (extension,))))
    end
else
    @test_skip "JET does not work on this Julia version"  # aviatesk/JET.jl#681
end
