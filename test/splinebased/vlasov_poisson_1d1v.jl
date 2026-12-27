using Test
import HDF5
using HDF5: h5open, h5read
using LinearAlgebra: eigvals
using Random: Xoshiro
using SimpleSplines: BSplineBasis, PeriodicBSplineBasis, UniformMesh, GradedMesh,
                     GeneralMesh,
                     Free, Dirichlet, (..)
using PoissonSolvers: FFTWBasis, PeriodicBasisSpline, Potential
using VlasovMethods
using VlasovMethods: _galerkin_form, _averaged_form, _spline_1d1v_rhs!, _spline_energy,
                     _spline_mass

include("../helpers/allocations.jl")

struct _S1dBadGauge <: VlasovMethods.KineticEnergyGauge end

include(joinpath(@__DIR__, "..", "helpers", "spline_galerkin.jl"))

const GS = VlasovMethods.GeometricSolvers

median(x) = sort(x)[(length(x) + 1) ÷ 2]

function spline_model(T, f; nv = 100)
    xb, vb = spline_bases(T; nv)
    dist = TensorSplineDistribution(xb, vb, f)
    return VlasovPoisson(dist, Potential(xb)), spline_tables(xb, vb)
end

field(model, A) = _spline_1d1v_rhs!(similar(A), model, A)

# `run!` into a new file, and the states and the times it writes
function run_states(method)
    file = tempname(; suffix = ".hdf5")
    dist = run!(method, file)
    return dist, h5read(file, "z"), h5read(file, "t")
end

# the Landau state on 16 × 32 splines of [-6, 6] in the shifted gauge, times `scale`
function landau_start(T; scale = one(T))
    xb, vb = spline_bases(T; nv = 32, V = 6)
    dist = TensorSplineDistribution(xb, vb, landau_state(T, 0.5))
    dist.coefficients .*= scale
    return VlasovPoisson(dist, Potential(xb); energy_gauge = ShiftedKineticEnergy())
end

# the error of one step of `τ`, or `nothing`
function midpoint_error(model, τ; kwargs...)
    try
        run!(GalerkinMidpoint(model, (0, τ), τ; kwargs...), tempname(; suffix = ".hdf5"))
    catch e
        return e
    end
    return nothing
end

# the Newton–GMRES solver of the midpoint step from A with no stop but the iteration count; for
# `sign = -1` the bracket term of its derivative has the wrong sign
function unstopped_newton(T, model, A, τ, sign)
    function jvp!(Jv, y, w, p)
        VlasovMethods._midpoint_jvp!(Jv, model, A, τ, y, w)
        sign == 1 || (Jv .= 2 .* w .- Jv)
        return Jv
    end
    return GS.Newton(;
        linsolve = GS.GMRES(; maxiter = 100, forcing = GS.FixedForcing(T(1e-3))),
        jacobian = GS.JVPFunction(jvp!))
end
function unstopped_options(T, max_iterations)
    GS.Options(T; f_abstol = 0, f_reltol = 0, x_reltol = 0, max_iterations)
end

# the least and the last ‖F‖₂ of `n` Newton iterations of the midpoint step from A
function newton_residuals(model, A, τ, n; sign = 1)
    T = eltype(A)
    norms = T[]
    function residual!(r, y, p)
        VlasovMethods._midpoint_residual!(r, model, A, τ, y)
        push!(norms, norm(r))
        return r
    end
    GS.solve(GS.NonlinearProblem(residual!), copy(vec(A)),
        unstopped_newton(T, model, A, τ, sign); options = unstopped_options(T, n))
    return minimum(norms), last(norms)
end

# the number of HDF5 files that the process holds open
open_hdf5_files() = HDF5.API.h5f_get_obj_count(HDF5.API.H5F_OBJ_ALL, HDF5.API.H5F_OBJ_FILE)

# the test's own implicit midpoint step of the plain field, by Newton–GMRES; the largest relative
# energy change over `nsteps` steps
function plain_midpoint_drift(t, A, nsteps, τ, tol)
    T = eltype(A)
    nx, nv = size(A)
    H₀ = spline_H(t, A)
    drift = zero(T)
    for _ in 1:nsteps
        A₀ = A
        function F!(r, y, p)
            f̄ = (A₀ .+ reshape(y, nx, nv)) ./ 2
            r .= y .- vec(A₀) .- τ .* vec(plain_bracket(t, spline_phi(t, f̄), true, f̄))
            return r
        end
        function jvp!(Jv, y, w, p)
            f̄ = (A₀ .+ reshape(y, nx, nv)) ./ 2
            W = reshape(w, nx, nv)
            J = plain_bracket(t, spline_phi(t, W), false, f̄) .+
                plain_bracket(t, spline_phi(t, f̄), true, W)
            Jv .= w .- (τ / 2) .* vec(J)
            return Jv
        end
        method = GS.Newton(;
            linsolve = GS.GMRES(; maxiter = 100, forcing = GS.FixedForcing(1e-3)),
            jacobian = GS.JVPFunction(jvp!))
        options = GS.Options(T; f_abstol = tol * norm(A₀), f_reltol = 0, x_reltol = 0,
            max_iterations = 10)
        y, status = GS.solve(GS.NonlinearProblem(F!), copy(vec(A₀)), method; options)
        @test status.code === GS.SUCCESS
        A = reshape(y, nx, nv)
        drift = max(drift, abs(spline_H(t, A) - H₀) / abs(H₀))
    end
    return drift
end

@testset "construction ($T)" for T in (Float64, Float32)
    xb, vb = spline_bases(T)
    dist = TensorSplineDistribution(xb, vb, landau_state(T))

    # the potential is a spline potential on the x-basis of the distribution
    @test_throws r"^ArgumentError: the potential of the spline Vlasov–Poisson model solves -φ'' = ρ by a PoissonSolverSpline" VlasovPoisson(
        dist, Potential(FFTWBasis((zero(T), T(4π)), 16)))
    other_basis = r"^ArgumentError: the potential of the spline Vlasov–Poisson model is on the x-basis"
    for b in (PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(2π)), 3),
        PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 2),
        PeriodicBSplineBasis(UniformMesh(32, zero(T) .. T(4π)), 3))
        @test_throws other_basis VlasovPoisson(dist, Potential(b))
    end
    # breakpoints that both element types hold exactly, in the other element type
    S = T === Float64 ? Float32 : Float64
    on8 = TensorSplineDistribution(
        PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(8)), 3), vb,
        landau_state(T))
    @test_throws other_basis VlasovPoisson(on8,
        Potential(PeriodicBSplineBasis(UniformMesh(16, zero(S) .. S(8)), 3)))
    # a quadratic Dirichlet basis on the breakpoints of a quadratic periodic basis has as many
    # functions, and PoissonSolverSpline accepts it
    xq2 = PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 2)
    dirichlet = BSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 2, Dirichlet())
    @test nbasis(dirichlet) == nbasis(xq2)
    @test_throws other_basis VlasovPoisson(
        TensorSplineDistribution(xq2, vb, landau_state(T)),
        Potential(dirichlet))
    model = VlasovPoisson(dist, Potential(xb))
    @test model.distribution === dist

    # the coefficient matrices of the forms, the field, the energy and the mass have the size of
    # the distribution's
    wrong = r"^DimensionMismatch: a coefficient matrix of the distribution has the size"
    A, B = dist.coefficients, zeros(T, 16, 99)
    @test_throws wrong _spline_1d1v_rhs!(similar(B), model, A)
    @test_throws wrong _spline_1d1v_rhs!(similar(A), model, B)
    @test_throws wrong _galerkin_form(dist, A, A, B)
    @test_throws wrong _galerkin_form(dist, B, A, A)
    @test_throws wrong _averaged_form(dist, A, B, A)
    @test_throws wrong _spline_energy(model, B)
    @test_throws wrong _spline_mass(model, B)

    # the method converts the span and the step, and copies the coefficients
    method = GalerkinMidpoint(model, (0.0, 1.0), 0.1)
    @test method isa VlasovMethods.VlasovMethod
    @test method.tspan === (zero(T), one(T))
    @test method.tstep === T(0.1)
    @test method.tol === 4eps(T)
    @test method.max_iterations == 10
    @test method.initial == dist.coefficients
    @test method.initial !== dist.coefficients
    m2 = GalerkinMidpoint(model, (0, 2), 1 // 4; tol = 1e-3, max_iterations = 0)
    @test m2.tspan === (zero(T), T(2)) && m2.tstep === T(0.25)
    @test m2.tol === T(1e-3) && m2.max_iterations == 0

    # non-finite coefficients
    for bad in (T(NaN), T(Inf), T(-Inf))
        C = copy(dist.coefficients)
        C[3, 7] = bad
        bad_model = VlasovPoisson(TensorSplineDistribution(xb, vb, C), Potential(xb))
        @test_throws r"^ArgumentError: .*finite" GalerkinMidpoint(bad_model, (0.0, 1.0), 0.1)
    end

    # the step, the time span, the tolerance and the iteration count
    for τ in (-0.1, 0, NaN, Inf, -Inf, true, false)
        @test_throws r"^ArgumentError: the step tstep is not finite and positive" GalerkinMidpoint(
            model, (0.0, 1.0), τ)
    end
    # a step that overflows the element type, named as it was given
    T === Float32 &&
        @test_throws r"^ArgumentError: the step tstep is not finite and positive .* got tstep = 1.0e39$" GalerkinMidpoint(
            model, (0.0, 1.0), 1e39)
    tspans_bad = T === Float32 ?
                 ((0, NaN), (Inf, 1), (-Inf, 1), (0, 1e39), (), (0,), (0, 1, 2), ("a", 1),
        (0, "b"), (false, true), (0, true), (false, 1)) :
                 ((0, NaN), (Inf, 1), (-Inf, 1), (), (0,), (0, 1, 2), ("a", 1), (0, "b"),
        (false, true), (0, true), (false, 1))
    for tspan in tspans_bad
        @test_throws r"^ArgumentError: the time span tspan is not two finite times" GalerkinMidpoint(
            model, tspan, 0.1)
    end
    @test_throws r"^ArgumentError: the time span tspan does not point forward" GalerkinMidpoint(
        model, (1, 0), 0.1)
    @test GalerkinMidpoint(model, (1, 1), 0.1).tspan === (T(1), T(1))
    @test_throws r"^InexactError:" GalerkinMidpoint(model, (0, 1), floatmin(T))
    tols_bad = T === Float32 ? (-1, -eps(T), NaN, Inf, -Inf, 1e39, true, false) :
               (-1, -eps(T), NaN, Inf, -Inf, true, false)
    for tol in tols_bad
        @test_throws r"^ArgumentError: the tolerance tol is not finite and non-negative" GalerkinMidpoint(
            model, (0.0, 1.0), 0.1; tol)
    end
    @test GalerkinMidpoint(model, (0.0, 1.0), 0.1; tol = 0).tol === zero(T)
    for max_iterations in (-1, Int(typemax(Int32)) + 1, true, false)
        @test_throws r"^ArgumentError: max_iterations is not between 0 and typemax\(Int32\)" GalerkinMidpoint(
            model, (0.0, 1.0), 0.1; max_iterations)
    end
    @test GalerkinMidpoint(
        model, (0.0, 1.0), 0.1; max_iterations = typemax(Int32)).max_iterations ===
          Int(typemax(Int32))
    @test GalerkinMidpoint(
        model, (0.0, 1.0), 0.1; max_iterations = Int32(5)).max_iterations === 5
end

@testset "form ($T)" for T in (Float64, Float32)
    xb, vb = spline_bases(T)
    dist = TensorSplineDistribution(xb, vb, zeros(T, 16, 100))
    t8 = spline_tables(xb, vb; nq = 8)

    # the default quadrature is exact: it agrees with eight points per cell
    rng = Xoshiro(1)
    for _ in 1:10
        a, b, c = (randn(rng, T, 16, 100) for _ in 1:3)
        value = _galerkin_form(dist, a, b, c)
        @test value isa T
        ref = plain_form(t8, a, b, c)
        @test abs(value - ref) ≤ 16384eps(T) * abs(ref)
    end

    # the averaged form is totally antisymmetric, the plain form is not
    rng = Xoshiro(2)
    plain = T[]
    for _ in 1:20
        a, b, c = (randn(rng, T, 16, 100) for _ in 1:3)
        Tabc, Tbca, Tcab = _galerkin_form(dist, a, b, c), _galerkin_form(dist, b, c, a),
        _galerkin_form(dist, c, a, b)
        S = abs(Tabc) + abs(Tbca) + abs(Tcab)
        t̄ = _averaged_form(dist, a, b, c)
        @test t̄ isa T
        @test abs(t̄ + _averaged_form(dist, b, a, c)) ≤ 16eps(T) * S
        @test abs(t̄ + _averaged_form(dist, a, c, b)) ≤ 16eps(T) * S
        @test abs(t̄ + _averaged_form(dist, c, b, a)) ≤ 16eps(T) * S
        @test abs(t̄ - _averaged_form(dist, b, c, a)) ≤ 16eps(T) * S
        @test abs(t̄ - (Tabc + Tbca + Tcab) / 3) ≤ 16eps(T) * S
        push!(plain, abs(Tabc + _galerkin_form(dist, b, a, c)) / S)

        # on functions that vanish at ±V the plain form is antisymmetric in its first two slots
        for g in (a, b, c)
            g[:, 1] .= 0
            g[:, end] .= 0
        end
        Tabc, Tbac = _galerkin_form(dist, a, b, c), _galerkin_form(dist, b, a, c)
        @test abs(Tabc + Tbac) ≤ 1024eps(T) * (abs(Tabc) + abs(Tbac))
    end
    @test median(plain) ≥ 0.02
end

@testset "field ($T)" for T in (Float64, Float32)
    # the field is the averaged form tested against Ψ, for an even and an odd count of v-splines
    for nv in (100, 101)
        model, t = spline_model(T, pedestal_state(T); nv)
        dist = model.distribution
        A = dist.coefficients
        Ȧ = similar(A)
        @test _spline_1d1v_rhs!(Ȧ, model, A) === Ȧ
        @test eltype(Ȧ) === T
        ĥ = spline_hhat(t, A)
        for s in 1:5
            Ψ = randn(Xoshiro(s), T, 16, nv)
            sc = abs(_galerkin_form(dist, Ψ, ĥ, A)) + abs(_galerkin_form(dist, ĥ, A, Ψ)) +
                 abs(_galerkin_form(dist, A, Ψ, ĥ))
            @test abs(dot(Ψ, t.Mx * Ȧ * t.Mv) - _averaged_form(dist, Ψ, ĥ, A)) ≤
                  64eps(T) * sc
        end

        # the field is equivariant under the reflection v ↦ -v
        C = A .+ T(0.01) .* randn(Xoshiro(9), T, 16, nv)
        r = field(model, C)
        @test norm(field(model, reflect(C)) .+ reflect(r)) ≤ 256eps(T) * norm(r)
    end

    for (name, f) in (("Landau", landau_state(T)), ("pedestal", pedestal_state(T)))
        model, t = spline_model(T, f)
        A = model.distribution.coefficients
        Ȧ = field(model, A)

        # the energy rate vanishes; the plain field's does not where f reaches ±V
        ∇H = energy_gradient(t, A)
        sc = norm(∇H) * norm(t.Mx * Ȧ * t.Mv)
        @test abs(dot(∇H, Ȧ)) ≤ 8eps(T) * sc
        if name == "pedestal"
            @test abs(dot(∇H, plain_field(t, A))) ≥ 1e-6 * sc
        end

        # the energy and the mass are the test's own
        H = _spline_energy(model, A)
        @test H isa T
        @test abs(H - spline_H(t, A)) ≤ 64eps(T) * abs(H)
        M = _spline_mass(model, A)
        @test M isa T
        @test abs(M - spline_M(t, A)) ≤ 64eps(T) * abs(M)

        # the mass rate is the boundary flux (1/3) ∫ φ' (f(x, V) − f(x, −V)) dx
        rate = dot(t.ix, Ȧ * t.iv)
        flux = spline_flux(t, A)
        @test abs(rate - flux) ≤ 64eps(T) * abs(M) * norm(Ȧ) / norm(A)
        name == "pedestal" && @test abs(flux) ≥ 1e-3
    end

    # a homogeneous Maxwellian is stationary
    landau, _ = spline_model(T, landau_state(T))
    homogeneous, _ = spline_model(T, (x, v) -> exp(-v^2 / 2) / sqrt(T(2π)))
    @test norm(field(homogeneous, homogeneous.distribution.coefficients)) ≤
          1024eps(T) * norm(field(landau, landau.distribution.coefficients))
end

@testset "nonuniform x-mesh ($T)" for T in (Float64, Float32)
    # 16 cells of [0, 4π) of widths between 0.52 and 1.48 times the mean
    L = T(4π)
    bp = collect(range(zero(T), L; length = 17))
    bp[2:16] .+= (L / 16) .* T(1.25) .* sin.(T(2π) .* (1:15) ./ 16)
    xb = PeriodicBSplineBasis(GeneralMesh(bp), 3)
    _, vb = spline_bases(T)
    t = spline_tables(xb, vb)
    K = t.X1 * (t.wx .* t.X1')
    nonuniform(f) = VlasovPoisson(TensorSplineDistribution(xb, vb, f), Potential(xb))

    # a homogeneous Maxwellian has no field and is stationary
    landau = nonuniform(landau_state(T))
    homogeneous = nonuniform((x, v) -> exp(-v^2 / 2) / sqrt(T(2π)))
    H₀, A₀ = homogeneous.distribution.coefficients, landau.distribution.coefficients
    φ̂ = VlasovMethods._spline_potential(homogeneous, H₀)
    @test eltype(φ̂) === T
    @test norm(φ̂) ≤ 1024eps(T) * norm(VlasovMethods._spline_potential(landau, A₀))
    @test norm(field(homogeneous, H₀)) ≤ 1024eps(T) * norm(field(landau, A₀))

    for f in (landau_state(T), pedestal_state(T))
        model = nonuniform(f)
        A = model.distribution.coefficients
        # φ solves -φ'' = ρ - ρ̄ for the mean ρ̄ = ∫ρ dx / L, and ∫φ dx = 0
        b = t.Mx * (A * t.iv)
        b̃ = b .- (sum(b) / sum(t.ix)) .* t.ix
        φ̂ = VlasovMethods._spline_potential(model, A)
        @test norm(K * φ̂ - b̃) ≤ 64eps(T) * norm(b)
        @test abs(dot(t.ix, φ̂)) ≤ 64eps(T) * sum(t.ix) * norm(φ̂, Inf)

        # the energy is the kinetic energy and ½ ∫ (φ')² dx of the test's own potential
        φx = t.X1' * solve(t.solver, b̃)
        H = _spline_energy(model, A)
        @test H isa T
        @test abs(H - (dot(t.ix, A * t.kv) + sum(t.wx .* φx .^ 2) / 2)) ≤ 64eps(T) * abs(H)

        # the energy is quadratic in A, so its central difference along the field is its rate,
        # which vanishes
        Ȧ = field(model, A)
        ε = norm(A) / norm(Ȧ)
        H⁺, H⁻ = _spline_energy(model, A .+ ε .* Ȧ), _spline_energy(model, A .- ε .* Ȧ)
        @test abs(H⁺ - H⁻) ≤ 64eps(T) * (abs(H⁺) + abs(H⁻))
    end

    # GalerkinMidpoint conserves energy over 40 steps on the nonuniform x-mesh
    run_model = nonuniform(landau_state(T))
    A_init = copy(run_model.distribution.coefficients)
    H_init = _spline_energy(run_model, A_init)
    τ = T(0.05)
    _, z, _ = run_states(GalerkinMidpoint(run_model, (zero(T), 40 * τ), τ))
    @test size(z) == (length(A_init), 41)
    @test eltype(z) === T
    @test norm(z[:, end] .- z[:, 1]) > 1000 * eps(T) * norm(z[:, 1])
    @test maximum(
        abs(_spline_energy(run_model, reshape(c, size(A_init))) - H_init)
    for c in eachcol(z)) ≤
          128 * eps(T) * abs(H_init)
end

@testset "residual and its derivative ($T)" for T in (Float64, Float32)
    model, _ = spline_model(T, pedestal_state(T))
    A = model.distribution.coefficients
    τ = T(0.05)
    y = vec(A .+ T(0.1) .* randn(Xoshiro(4), T, 16, 100) .* A)
    w = vec(randn(Xoshiro(5), T, 16, 100) .* A)
    F(y) = VlasovMethods._midpoint_residual!(similar(y), model, A, τ, y)

    # F(Y) = Y − A − τ Mx⁻¹ r(f̄) Mv⁻¹, with the field of the averaged form
    f̄ = (A .+ reshape(y, 16, 100)) ./ 2
    ref = y .- vec(A) .- τ .* vec(field(model, f̄))
    @test eltype(F(y)) === T
    @test norm(F(y) .- ref) ≤ 64eps(T) * norm(y)
    @test F(vec(A)) != zero(vec(A))

    # F is quadratic in y, so its central difference is its derivative up to round-off
    Jw = VlasovMethods._midpoint_jvp!(similar(w), model, A, τ, y, w)
    @test eltype(Jw) === T
    difference = (F(y .+ w) .- F(y .- w)) ./ 2
    @test norm(Jw .- difference) ≤ 64eps(T) * (norm(F(y .+ w)) + norm(F(y .- w)))
    @test norm(Jw .- w) ≥ 1e-4 * norm(w)
end

@testset "stored midpoint potential ($T)" for T in (Float64, Float32)
    model, _ = spline_model(T, pedestal_state(T))
    A = model.distribution.coefficients
    τ = T(0.05)
    y = vec(A .+ T(0.1) .* T.(randn(Xoshiro(4), 16, 100)) .* A)
    z = vec(A .- T(0.1) .* T.(randn(Xoshiro(6), 16, 100)) .* A)
    w = vec(T.(randn(Xoshiro(5), 16, 100)) .* A)
    F(v) = VlasovMethods._midpoint_residual!(similar(v), model, A, τ, v)
    J(v, cache) = VlasovMethods._midpoint_jvp!(similar(w), model, A, τ, v, w, cache)
    J(v) = VlasovMethods._midpoint_jvp!(similar(w), model, A, τ, v, w)

    # nothing is stored before the first residual, so no iterate matches the stored one
    cache = VlasovMethods._midpoint_cache(A)
    @test eltype(cache.y) === T && length(cache.y) == length(A)
    @test all(isnan, cache.y)

    # the residual stores a copy of its iterate, and its value is that of the plain residual
    r = VlasovMethods._midpoint_residual!(similar(y), model, A, τ, y, cache)
    @test eltype(r) === T
    @test r == F(y)
    @test cache.y == y && cache.y !== y

    # at the stored iterate the derivative is that of the plain path, bit for bit
    Jy = J(y, cache)
    @test eltype(Jy) === T
    @test Jy == J(y)

    # at the stored iterate the derivative takes the stored values and solves no potential: with
    # the values of the midpoint of z put in their place, it is no longer the plain derivative
    other = VlasovMethods._midpoint_cache(A)
    VlasovMethods._midpoint_residual!(similar(z), model, A, τ, z, other)
    h̄ = cache.h̄[]
    cache.h̄[] = other.h̄[]
    @test J(y, cache) != Jy
    cache.h̄[] = h̄
    @test J(y, cache) == Jy

    # at another iterate the derivative is the central difference of the residual there, within
    # the bound of "residual and its derivative", and the stored iterate stays
    Jz = J(z, cache)
    @test eltype(Jz) === T
    difference = (F(z .+ w) .- F(z .- w)) ./ 2
    @test norm(Jz .- difference) ≤ 64eps(T) * (norm(F(z .+ w)) + norm(F(z .- w)))
    @test Jz == J(z)
    @test cache.y == y

    # an iterate that differs from the stored one in one element computes the potential again
    y₁ = copy(y)
    y₁[17] += T(0.5) * abs(A[17]) + T(0.01)
    @test J(y₁, cache) == J(y₁)

    # an iterate with a NaN never matches the stored copy, and gives the plain derivative
    yₙ = copy(y)
    yₙ[3] = T(NaN)
    VlasovMethods._midpoint_residual!(similar(y), model, A, τ, yₙ, cache)
    @test isequal(J(yₙ, cache), J(yₙ))
end

@testset "midpoint steps with the stored potential ($T)" for T in (Float64, Float32)
    τ = T(0.05)
    model, _ = spline_model(T, landau_state(T))
    method = GalerkinMidpoint(model, (0, 3τ), τ; tol = 64eps(T))
    _, z, _ = run_states(method)
    @test size(z, 2) == 4

    # three steps with the stored potential equal three steps of the plain residual and
    # derivative, bit for bit, and equal the states that run! writes
    A = B = copy(method.initial)
    for s in 1:3
        A₀ = A
        A = VlasovMethods._midpoint_step(method, A, s)
        B = VlasovMethods._midpoint_step(method, B, s, nothing)
        @test eltype(A) === T && eltype(B) === T
        @test A != A₀
        @test A == B
        @test vec(A) == z[:, s + 1]
    end

    # Overwriting a shared workspace on another iterate — via a cache miss, an uncached call,
    # another cache, or an external cache hit — must never make a subsequent call reuse stale
    # workspace Hamiltonian buffers for the previous iterate.
    let
        A₀ = copy(method.initial)
        y₁ = vec(A₀) .* T(1.1)
        z₁ = vec(A₀) .* T(0.5)
        w₁ = vec(A₀)
        Jv_ref = copy(VlasovMethods._midpoint_jvp!(similar(y₁), model, A₀, τ, y₁, w₁))

        # (1) cache miss on the same cache
        ws_m = VlasovMethods._galerkin_midpoint_workspace(model)
        cache_m = VlasovMethods._midpoint_cache(A₀)
        VlasovMethods._midpoint_residual!(similar(y₁), model, A₀, τ, y₁, cache_m, ws_m)
        @test VlasovMethods._midpoint_jvp!(
            similar(y₁), model, A₀, τ, y₁, w₁, cache_m, ws_m) ==
              Jv_ref
        VlasovMethods._midpoint_jvp!(similar(y₁), model, A₀, τ, z₁, w₁, cache_m, ws_m)
        @test VlasovMethods._midpoint_jvp!(
            similar(y₁), model, A₀, τ, y₁, w₁, cache_m, ws_m) ==
              Jv_ref

        # (2) interleaved uncached residual on the same workspace
        ws_m = VlasovMethods._galerkin_midpoint_workspace(model)
        cache_m = VlasovMethods._midpoint_cache(A₀)
        VlasovMethods._midpoint_residual!(similar(y₁), model, A₀, τ, y₁, cache_m, ws_m)
        VlasovMethods._midpoint_residual!(similar(y₁), model, A₀, τ, z₁, nothing, ws_m)
        @test VlasovMethods._midpoint_jvp!(
            similar(y₁), model, A₀, τ, y₁, w₁, cache_m, ws_m) ==
              Jv_ref

        # (3) interleaved residual with a second cache on the same workspace
        ws_m = VlasovMethods._galerkin_midpoint_workspace(model)
        cache_m = VlasovMethods._midpoint_cache(A₀)
        cache_2 = VlasovMethods._midpoint_cache(A₀)
        VlasovMethods._midpoint_residual!(similar(y₁), model, A₀, τ, y₁, cache_m, ws_m)
        VlasovMethods._midpoint_residual!(similar(y₁), model, A₀, τ, z₁, cache_2, ws_m)
        @test VlasovMethods._midpoint_jvp!(
            similar(y₁), model, A₀, τ, y₁, w₁, cache_m, ws_m) ==
              Jv_ref

        # (4) interleaved uncached JVP on the same workspace
        ws_m = VlasovMethods._galerkin_midpoint_workspace(model)
        cache_m = VlasovMethods._midpoint_cache(A₀)
        VlasovMethods._midpoint_residual!(similar(y₁), model, A₀, τ, y₁, cache_m, ws_m)
        VlasovMethods._midpoint_jvp!(similar(y₁), model, A₀, τ, z₁, w₁, nothing, ws_m)
        @test VlasovMethods._midpoint_jvp!(
            similar(y₁), model, A₀, τ, y₁, w₁, cache_m, ws_m) ==
              Jv_ref

        # (5) external non-aliasing cache hit on the same workspace after another cache overwrote it
        ws_m = VlasovMethods._galerkin_midpoint_workspace(model)
        cache_m = VlasovMethods._midpoint_cache(A₀)
        cache_2 = VlasovMethods._midpoint_cache(A₀)
        cache_ext = VlasovMethods._midpoint_cache(A₀)
        VlasovMethods._midpoint_residual!(similar(y₁), model, A₀, τ, y₁, cache_ext)
        VlasovMethods._midpoint_residual!(similar(y₁), model, A₀, τ, y₁, cache_m, ws_m)
        VlasovMethods._midpoint_residual!(similar(y₁), model, A₀, τ, z₁, cache_2, ws_m)
        @test VlasovMethods._midpoint_jvp!(
            similar(y₁), model, A₀, τ, y₁, w₁, cache_ext, ws_m) == Jv_ref
        @test VlasovMethods._midpoint_jvp!(
            similar(y₁), model, A₀, τ, y₁, w₁, cache_m, ws_m) ==
              Jv_ref

        # Mismatched input lengths fail loudly rather than indexing out of bounds.
        short = Vector{T}(undef, length(y₁) - 1)
        @test_throws r"^DimensionMismatch: expected midpoint arrays of length" VlasovMethods._midpoint_residual!(
            short, model, A₀, τ, y₁, nothing, ws_m)
        @test_throws r"^DimensionMismatch: expected midpoint arrays of length" VlasovMethods._midpoint_jvp!(
            short, model, A₀, τ, y₁, w₁, nothing, ws_m)
    end

    # Warm workspace evaluations of `_midpoint_residual!`, `_midpoint_jvp!`, and a reused
    # `_midpoint_step!` allocate no quadrature-grid arrays; skipped under coverage instrumentation
    # or where a run forces `--check-bounds=yes`.
    if Base.JLOptions().code_coverage == 0 && Base.JLOptions().check_bounds != 1
        ws = VlasovMethods._galerkin_midpoint_workspace(model)
        cache = VlasovMethods._midpoint_cache(method.initial)
        solver = VlasovMethods._midpoint_solver(method, ws, cache)
        A₀ = copy(method.initial)
        y₀ = vec(A₀)
        z₀ = y₀ .* T(0.9)
        r_buf = similar(y₀)
        w_buf = copy(y₀)
        Jv_buf = similar(y₀)
        @test min_allocated(
            VlasovMethods._midpoint_residual!, r_buf, model, A₀, τ, y₀, cache, ws) == 0
        @test min_allocated(
            VlasovMethods._midpoint_jvp!, Jv_buf, model, A₀, τ, y₀, w_buf, cache, ws) == 0
        @test min_allocated(
            VlasovMethods._midpoint_jvp!, Jv_buf, model, A₀, τ, z₀, w_buf, cache, ws) == 0
        @test min_allocated(
            VlasovMethods._midpoint_jvp!, Jv_buf, model, A₀, τ, y₀, w_buf, nothing, ws) == 0
        @test min_allocated(
            VlasovMethods._midpoint_step!, solver, ws, cache, method, A₀, 1) <
              512
        @test min_allocated(collect, y₀) > 0
    end
end

@testset "step ($T)" for T in (Float64, Float32)
    τ = T(0.05)
    bound = T === Float64 ? 1e-12 : 1e-4

    # the pedestal state reaches ±V, so its mass moves by the boundary flux
    model, t = spline_model(T, pedestal_state(T))
    A = copy(model.distribution.coefficients)
    method = GalerkinMidpoint(model, (0, 40τ), τ; tol = 64eps(T))
    _, z, times = run_states(method)
    @test size(z, 2) == 41 && length(times) == 41
    states = [reshape(z[:, n], 16, 100) for n in axes(z, 2)]
    @test states[1] == A
    @test states[2] != A
    H₀, M₀ = spline_H(t, A), spline_M(t, A)
    @test maximum(abs(spline_H(t, S) - H₀) / abs(H₀) for S in states) ≤ bound
    for n in 1:40
        Δ = spline_M(t, states[n + 1]) - spline_M(t, states[n])
        flux = spline_flux(t, (states[n] .+ states[n + 1]) ./ 2)
        @test abs(Δ - τ * flux) ≤ 64eps(T) * abs(M₀)
    end
    @test maximum(abs(spline_M(t, S) - M₀) / abs(M₀) for S in states) ≥ 1e-7

    # the plain field's own implicit midpoint step drifts in energy
    @test plain_midpoint_drift(t, A, 40, τ, 64eps(T)) ≥ 1e-4

    # one step and one step of the reflected state return to the start
    model, _ = spline_model(T, landau_state(T))
    A = copy(model.distribution.coefficients)
    A₁ = run!(GalerkinMidpoint(model, (0, τ), τ), tempname(; suffix = ".hdf5")).coefficients
    @test A₁ != A
    back = VlasovPoisson(
        TensorSplineDistribution(model.distribution.xbasis,
            model.distribution.vbasis, reflect(A₁)),
        model.potential)
    A₂ = run!(GalerkinMidpoint(back, (0, τ), τ), tempname(; suffix = ".hdf5")).coefficients
    @test norm(reflect(A₂) .- A) ≤ 64eps(T) * norm(A)
end

@testset "stopping test ($T)" for T in (Float64, Float32)
    τ = T(0.05)
    model, _ = spline_model(T, landau_state(T))
    A = copy(model.distribution.coefficients)
    F(y) = VlasovMethods._midpoint_residual!(similar(y), model, A, τ, y)

    # the solve stops at ‖F‖₂ ≤ tol ‖A‖₂: at half the residual of the start the target binds
    # after the first Newton iteration, and a target looser by a factor of 2 accepts the start
    tol = norm(F(vec(A))) / (2 * norm(A))
    Y = run!(GalerkinMidpoint(model, (0, τ), τ; tol), tempname(; suffix = ".hdf5")).coefficients
    @test eltype(Y) === T
    @test Y != A
    @test norm(F(vec(Y))) ≤ tol * norm(A)

    # above the target only the iteration count ends the solve, because the step test is off
    err = midpoint_error(landau_start(T), τ; max_iterations = 1)
    @test err isa ErrorException
    @test occursin("returned MAXITERS", err.msg) && occursin("after 1 iterations", err.msg)

    # with tol = 0 the solve stops at the round-off floor
    zero_tol = landau_start(T)
    A₀ = copy(zero_tol.distribution.coefficients)
    @test midpoint_error(zero_tol, τ; tol = 0) === nothing
    A₁ = zero_tol.distribution.coefficients
    r = VlasovMethods._midpoint_residual!(similar(vec(A₀)), zero_tol, A₀, τ, vec(A₁))
    @test A₁ != A₀
    @test 0 < norm(r) ≤ 64eps(T) * norm(A₀)

    # the target: tol ‖A‖, or four times the noise where that is larger, up to √eps ‖A‖, which
    # also stands for a noise that is not finite
    target(tol, scale, noise) = VlasovMethods._midpoint_target(T(tol), T(scale), T(noise))
    tol = 4eps(T)
    @test target(tol, 1, 0) === tol
    @test target(tol, 1, 16eps(T)) === 64eps(T)
    @test target(tol, 2, 16eps(T)) === 64eps(T)
    @test target(1e-2, 2, 16eps(T)) === 2 * T(1e-2)
    @test all(noise -> target(tol, 1, noise) === sqrt(eps(T)), (1, Inf, NaN))
    @test all(noise -> target(tol, 2, noise) === 2 * sqrt(eps(T)), (1, Inf, NaN))
    @test all(noise -> target(tol, 0, noise) === zero(T), (0, 1, Inf, NaN))
    @test all(noise -> target(0, Inf, noise) === T(Inf), (Inf, NaN))
    @test all(noise -> target(tol, Inf, noise) === T(Inf), (Inf, NaN))

    # a state of size √floatmin(T) takes the step, and a state whose field overflows throws and
    # leaves the distribution as it was
    small = landau_start(T; scale = sqrt(floatmin(T)))
    A₀ = copy(small.distribution.coefficients)
    @test midpoint_error(small, τ) === nothing
    @test small.distribution.coefficients != A₀
    @test all(isfinite, small.distribution.coefficients)
    big = landau_start(T; scale = 16 * sqrt(floatmax(T)))
    A₀ = copy(big.distribution.coefficients)
    @test midpoint_error(big, τ) isa ErrorException
    @test big.distribution.coefficients == A₀
    big_inf = landau_start(T)
    fill!(big_inf.distribution.coefficients, floatmax(T) / 2)
    A₀ = copy(big_inf.distribution.coefficients)
    @test midpoint_error(big_inf, τ; tol = 0) isa ErrorException
    @test big_inf.distribution.coefficients == A₀
end

# Both solves with default arguments: on 32 × 64 splines the round-off of the residual is above
# 4 eps(T) ‖A‖, and the runs reach the floor and not less.
@testset "default tolerance ($(nameof(typeof(bracket))), $T)" for T in (Float64, Float32),
    bracket in (CyclicBracket(), WallProjectedBracket())

    τ = T(0.05)
    xb, vb = spline_bases(T; nx = 32, nv = 64, V = 6)
    t = spline_tables(xb, vb)
    model = VlasovPoisson(
        TensorSplineDistribution(xb, vb, landau_state(T, 0.5)), Potential(xb);
        energy_gauge = ShiftedKineticEnergy(), bracket)
    A = copy(model.distribution.coefficients)

    # one step ends within ten times the least residual of 14 Newton iterates with no stop, and
    # the least residual is above the default tolerance
    least, _ = newton_residuals(model, A, τ, 14)
    A₁ = VlasovMethods._midpoint_step(GalerkinMidpoint(model, (0, τ), τ), A, 1)
    F = VlasovMethods._midpoint_residual!(similar(vec(A)), model, A, τ, vec(A₁))
    @test 4eps(T) * norm(A) < least
    @test norm(F) ≤ 10 * least

    # a derivative whose bracket term has the wrong sign does not reach the target
    if T === Float64
        _, last = newton_residuals(model, A, τ, 10; sign = -1)
        @test last > 1e5 * 10 * least
        method = GalerkinMidpoint(model, (0, τ), τ)
        ws = VlasovMethods._galerkin_midpoint_workspace(model)
        cache = VlasovMethods._midpoint_cache(A)
        solver = GS.init(
            GS.NonlinearProblem((r, y, p) -> VlasovMethods._midpoint_residual!(
                r, model, ws.A, τ, y, cache, ws)),
            ws.y_guess, unstopped_newton(T, model, ws.A, τ, -1);
            options = unstopped_options(T, method.max_iterations))
        err = try
            VlasovMethods._midpoint_step!(solver, ws, cache, method, A, 1)
        catch e
            e
        end
        @test err isa ErrorException && occursin("returned MAXITERS", err.msg)
    end

    # the run keeps the evolved energy H - (V²/2) M and the L² norm
    _, z, _ = run_states(GalerkinMidpoint(model, (0, 20τ), τ))
    @test size(z, 2) == 21
    states = [reshape(c, size(A)) for c in eachcol(z)]
    @test states[2] != A
    for q in (S -> spline_H(t, S) - 18 * spline_M(t, S), S -> sqrt(dot(S, t.Mx * S * t.Mv)))
        q₀ = q(A)
        @test maximum(abs(q(S) - q₀) for S in states) ≤ 512eps(T) * abs(q₀)
    end
end

@testset "zero state ($T)" for T in (Float64, Float32)
    model, _ = spline_model(T, (x, v) -> zero(x))
    @test iszero(model.distribution.coefficients)
    _, z, _ = run_states(GalerkinMidpoint(model, (0.0, 0.15), 0.05))
    @test size(z, 2) == 4
    @test all(iszero, z)
end

@testset "failure ($T)" for T in (Float64, Float32)
    model, _ = spline_model(T, landau_state(T))
    A = copy(model.distribution.coefficients)
    method = GalerkinMidpoint(model, (0.0, 1.0), 0.05; max_iterations = 0)
    file = tempname(; suffix = ".hdf5")
    # the garbage collector is held off, so that no finalizer closes a handle that run! leaves
    # open; HDF5 refuses to truncate a file that is open
    GC.gc()
    before = open_hdf5_files()
    GC.enable(false)
    err = try
        run!(method, file)
    catch e
        e
    end
    after = open_hdf5_files()
    initial = h5open(file, "r") do h5
        read(h5["z"])[:, 1]
    end
    reopened = try
        close(h5open(file, "w"))
        true
    catch
        false
    end
    GC.enable(true)
    @test err isa ErrorException
    @test occursin("MAXITERS", err.msg)
    @test occursin("‖F‖", err.msg) && occursin("iterations", err.msg)
    # the file is closed and holds the initial state, and the distribution keeps its coefficients
    @test after == before
    @test reopened
    @test initial == vec(A)
    @test model.distribution.coefficients == A
end

@testset "run ($T)" for T in (Float64, Float32)
    model, _ = spline_model(T, landau_state(T))
    A = copy(model.distribution.coefficients)
    dist, z, times = run_states(GalerkinMidpoint(model, (0.0, 1.0), 0.3))
    @test size(z) == (16 * 100, 4)
    @test times == collect(T(0):T(0.3):T(1))
    @test eltype(z) === T && eltype(times) === T && eltype(dist.coefficients) === T
    @test z[:, 1] == vec(A)
    @test z[:, 2] != z[:, 1]
    @test dist === model.distribution
    @test vec(dist.coefficients) == z[:, end]

    # two runs of one method start from the same state
    method = GalerkinMidpoint(model, (0.0, 0.25), 0.05)
    _, z₁, _ = run_states(method)
    _, z₂, _ = run_states(method)
    @test size(z₁, 2) == 6
    @test z₁ == z₂

    # zero-step run (t₁ == t₀) writes one column and one time entry and updates coefficients
    model0, _ = spline_model(T, landau_state(T))
    A0 = copy(model0.distribution.coefficients)
    method0 = GalerkinMidpoint(model0, (1.5, 1.5), 0.1)
    model0.distribution.coefficients .= zero(T)
    dist0, z0, t0 = run_states(method0)
    @test size(z0) == (16 * 100, 1)
    @test t0 == T[T(1.5)]
    @test eltype(z0) === T && eltype(t0) === T && eltype(dist0.coefficients) === T
    @test dist0 === model0.distribution
    @test z0[:, 1] == vec(A0)
    @test vec(dist0.coefficients) == z0[:, 1]
end

# 50-step Arnoldi estimate of the largest eigenvalue magnitude of a linearised field operator
function arnoldi_rho(apply!, n; m = 50, seed = 7)
    rng = Xoshiro(seed)
    Q = zeros(Float64, n, m + 1)
    H = zeros(Float64, m + 1, m)
    q = randn(rng, n)
    Q[:, 1] .= q ./ norm(q)
    w = zeros(Float64, n)
    for k in 1:m
        apply!(w, view(Q, :, k))
        for _ in 1:2
            for j in 1:k
                qj = view(Q, :, j)
                h = dot(qj, w)
                H[j, k] += h
                w .-= h .* qj
            end
        end
        H[k + 1, k] = norm(w)
        H[k + 1, k] == 0 && return maximum(abs, eigvals(H[1:k, 1:k]))
        Q[:, k + 1] .= w ./ H[k + 1, k]
    end
    return maximum(abs, eigvals(H[1:m, 1:m]))
end

function s1d_FA(T)
    (x, v) -> (one(T) + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)) *
              (one(T) + T(0.3) * v)
end
function s1d_pedestal(T)
    (x, v) -> (one(T) + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)) +
              T(0.05) * (one(T) + T(0.3) * sin(x / 2) * v / T(7.5))
end

@testset "kinetic-energy gauge construction ($T)" for T in (Float64, Float32)
    V = T(7.5)
    xb = PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 3)
    bp_sym = T[-7.5, -5.0, -2.0, 0.0, 2.0, 5.0, 7.5]

    for vb in (BSplineBasis(UniformMesh(29, -V .. V), 3, Free()),
        BSplineBasis(GradedMesh(29, -V .. V), 3, Free()),
        BSplineBasis(GeneralMesh(bp_sym), 3, Free()))
        dist = TensorSplineDistribution(xb, vb, s1d_FA(T))
        mu = VlasovPoisson(dist, Potential(xb))
        @test mu.energy_gauge === UnshiftedKineticEnergy()
        @test VlasovMethods._kinetic_shift(vb, UnshiftedKineticEnergy()) === zero(T)

        mu_exp = VlasovPoisson(dist, Potential(xb); energy_gauge = UnshiftedKineticEnergy())
        @test mu_exp.energy_gauge === UnshiftedKineticEnergy()

        ms = VlasovPoisson(dist, Potential(xb); energy_gauge = ShiftedKineticEnergy())
        @test ms.energy_gauge === ShiftedKineticEnergy()
        @test VlasovMethods._kinetic_shift(vb, ShiftedKineticEnergy()) === V^2
    end

    # UnshiftedKineticEnergy accepts asymmetric domains; ShiftedKineticEnergy refuses them
    asym_msg = r"^ArgumentError: ShiftedKineticEnergy requires a symmetric velocity domain \[-V, V\]; got "
    for (va, vb_end) in ((T(-6), T(5.9)), (zero(T), T(10)),
        (-V, V * (one(T) + 100eps(T))), (-V, nextfloat(V)))
        vb_asym = BSplineBasis(UniformMesh(12, va .. vb_end), 3, Free())
        dist_asym = TensorSplineDistribution(xb, vb_asym, zeros(T, 16, nbasis(vb_asym)))
        @test VlasovPoisson(dist_asym, Potential(xb)).energy_gauge ===
              UnshiftedKineticEnergy()
        @test VlasovPoisson(
            dist_asym, Potential(xb); energy_gauge = UnshiftedKineticEnergy()).energy_gauge ===
              UnshiftedKineticEnergy()
        @test_throws asym_msg VlasovPoisson(
            dist_asym, Potential(xb); energy_gauge = ShiftedKineticEnergy())
    end

    # invalid gauges throw TypeError naming VlasovPoisson and keyword energy_gauge
    vb = BSplineBasis(UniformMesh(29, -V .. V), 3, Free())
    dist = TensorSplineDistribution(xb, vb, zeros(T, 16, nbasis(vb)))
    tmsg = r"^TypeError: in VlasovPoisson, in keyword energy_gauge,"
    for bad in (_S1dBadGauge(), :shifted, nothing)
        @test_throws tmsg VlasovPoisson(dist, Potential(xb); energy_gauge = bad)
    end

    # GridDistribution and ParticleDistribution keep the 2-arg constructor only
    gd = GridDistribution(zeros(T, 16, 16), (zero(T), T(4π)), (-V, V))
    gpot = Potential(FFTWBasis((zero(T), T(4π)), 16))
    gmodel = VlasovPoisson(gd, gpot)
    @test gmodel.energy_gauge === UnshiftedKineticEnergy()
    # ast-grep-ignore: test-throws-bare-type
    @test_throws MethodError VlasovPoisson(gd, gpot; energy_gauge = ShiftedKineticEnergy())

    if T === Float64
        pd = ParticleDistribution(1, 1, 10)
        ppot = Potential(PeriodicBasisSpline((0.0, 1.0), 3, 16))
        pmodel = VlasovPoisson(pd, ppot)
        @test pmodel.energy_gauge === UnshiftedKineticEnergy()
        # ast-grep-ignore: test-throws-bare-type
        @test_throws MethodError VlasovPoisson(pd, ppot; energy_gauge = ShiftedKineticEnergy())
    end
end

@testset "shifted kinetic-energy gauge ($T)" for T in (Float64, Float32)
    V = T(7.5)
    s = V^2
    xb = PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(29, -V .. V), 3, Free())
    t = spline_tables(xb, vb)

    # pedestal state has nonzero f(±V) on purpose to exercise the boundary flux and gauge split
    dist = TensorSplineDistribution(xb, vb, s1d_pedestal(T))
    model_u = VlasovPoisson(dist, Potential(xb))
    model_s = VlasovPoisson(dist, Potential(xb); energy_gauge = ShiftedKineticEnergy())
    A = copy(dist.coefficients)

    H = _spline_energy(model_u, A)
    M = _spline_mass(model_u, A)
    H̃ = _spline_energy(model_s, A)
    @test H isa T && M isa T && H̃ isa T
    @test abs(H̃ - (H - (s / 2) * M)) ≤ 64eps(T) * abs(H)

    Ȧu = field(model_u, A)
    Ȧs = field(model_s, A)
    @test eltype(Ȧu) === T && eltype(Ȧs) === T
    @test norm(Ȧs .- Ȧu) / norm(Ȧu) ≥ T(0.5)

    # shifted energy rate and L² rate vanish
    ε = norm(A) / norm(Ȧs)
    H̃p = _spline_energy(model_s, A .+ ε .* Ȧs)
    H̃m = _spline_energy(model_s, A .- ε .* Ȧs)
    @test abs(H̃p - H̃m) ≤ 64eps(T) * (abs(H̃p) + abs(H̃m))
    @test abs(dot(A, t.Mx * Ȧs * t.Mv)) ≤ 64eps(T) * norm(A) * norm(t.Mx * Ȧs * t.Mv)

    # mass rate matches the boundary flux of the unshifted model
    flux = spline_flux(t, A)
    @test abs(flux) ≥ T(1e-2)
    @test abs(dot(t.ix, Ȧs * t.iv) - flux) ≤ 256eps(T) * abs(flux)
    @test abs(dot(t.ix, Ȧs * t.iv) - dot(t.ix, Ȧu * t.iv)) ≤ 256eps(T) * abs(flux)

    # on F_A (vanishing at ±7.5), shifted and unshifted fields agree closely
    distF = TensorSplineDistribution(xb, vb, s1d_FA(T))
    muF = VlasovPoisson(distF, Potential(xb))
    msF = VlasovPoisson(distF, Potential(xb); energy_gauge = ShiftedKineticEnergy())
    AF = distF.coefficients
    ȦuF, ȦsF = field(muF, AF), field(msF, AF)
    @test eltype(ȦsF) === T
    @test norm(ȦsF .- ȦuF) / norm(ȦuF) ≤ (T === Float64 ? 1e-8 : 1e-3)

    # shifted _midpoint_residual! and exact _midpoint_jvp! (hW retains kinetic = false)
    τ = T(0.05)
    y = vec(A .+ T(0.1) .* randn(Xoshiro(14), T, size(A)...) .* A)
    w = vec(randn(Xoshiro(15), T, size(A)...) .* A)
    Fs(z) = VlasovMethods._midpoint_residual!(similar(z), model_s, A, τ, z)
    f̄ = (A .+ reshape(y, size(A))) ./ 2
    ref_res = y .- vec(A) .- τ .* vec(field(model_s, f̄))
    @test eltype(Fs(y)) === T
    @test norm(Fs(y) .- ref_res) ≤ 64eps(T) * norm(y)
    Jw = VlasovMethods._midpoint_jvp!(similar(w), model_s, A, τ, y, w)
    @test eltype(Jw) === T
    diff_jvp = (Fs(y .+ w) .- Fs(y .- w)) ./ 2
    @test norm(Jw .- diff_jvp) ≤ 64eps(T) * (norm(Fs(y .+ w)) + norm(Fs(y .- w)))
    @test norm(Jw .- w) ≥ T(1e-4) * norm(w)

    # 40 GalerkinMidpoint steps keep H̃ to solve tolerance while unshifted H drifts on pedestal
    method_s = GalerkinMidpoint(model_s, (0, 40τ), τ; tol = 64eps(T))
    _, zs, times_s = run_states(method_s)
    @test size(zs, 2) == 41 && length(times_s) == 41
    @test eltype(zs) === T && eltype(times_s) === T
    states_s = [reshape(zs[:, n], size(A)) for n in axes(zs, 2)]
    @test states_s[1] == A && states_s[2] != A
    bound = T === Float64 ? 1e-12 : 1e-4
    @test maximum(abs(_spline_energy(model_s, S) - H̃) / abs(H̃) for S in states_s) ≤ bound
    @test maximum(abs(_spline_energy(model_u, S) - H) / abs(H) for S in states_s) ≥ T(1e-3)
end

# A state with momentum, not symmetric in v, that does not vanish at the ends ±3.5
function invariants_model(T; energy_gauge = ShiftedKineticEnergy(), bracket = CyclicBracket())
    xb, vb = spline_bases(T; nv = 32, V = 3.5)
    f₀(x, v) = (1 + T(0.3) * cos(x / 2)) * exp(-(v - T(0.5))^2 / 2) / sqrt(T(2π))
    dist = TensorSplineDistribution(xb, vb, f₀)
    return VlasovPoisson(dist, Potential(xb); energy_gauge, bracket)
end

# The six invariants from the node values of f on the test's own tables, for the shift s of the
# gauge
function reference_invariants(t, A, s)
    f, _, _ = grid_values(t, A)
    H, M = spline_H(t, A), sum(t.W .* f)
    return (mass = M, momentum = sum(t.W .* f .* t.vq'), energy = H,
        evolved_energy = H - s / 2 * M, l2 = sqrt(sum(t.W .* f .^ 2)), minimum = minimum(f))
end

# the invariants of the first and the last state of ten steps of `τ`, and both states
function invariants_run(method, model::VlasovPoisson, τ)
    T = eltype(model.distribution)
    A₀ = copy(model.distribution.coefficients)
    _, z, _ = run_states(method(
        model, (zero(T), 10τ), τ; tol = 64eps(T), max_iterations = 20))
    # the parity methods store the sum of the two parts of the initial state
    @test norm(z[:, 1] - vec(A₀)) ≤ 8eps(T) * norm(A₀)
    @test norm(z[:, end] - z[:, 1]) > 1e-4 * norm(A₀)
    return invariants(model, z[:, 1]), invariants(model, z[:, end]),
    reshape(z[:, end], size(A₀))
end

@testset "invariants ($T)" for T in (Float64, Float32)
    s = T(3.5)^2
    relative(a, b) = abs(a - b) / abs(b)
    model = invariants_model(T)
    dist = model.distribution
    t = spline_tables(dist.xbasis, dist.vbasis)
    A = copy(dist.coefficients)

    a, b, B = invariants_run(GalerkinMidpoint, model, T(0.05))
    for (i, S) in ((a, A), (b, B))
        r = reference_invariants(t, S, s)
        @test keys(i) === (:mass, :momentum, :energy, :evolved_energy, :l2, :minimum)
        @test all(x -> x isa T, values(i))
        for k in keys(r)
            @test abs(i[k] - r[k]) ≤
                  (T === Float64 ? 1e-12 : 2e-4) * max(abs(r[k]), maximum(S))
        end
    end
    @test a.momentum > 6
    @test abs(b.minimum - minimum(B)) > 1e-4

    # the state is the matrix or the vector of a column of `z`; neither it nor the model is written
    A₀ = copy(A)
    @test invariants(model, A) === a
    @test A == A₀ && dist.coefficients == B

    # in the shifted gauge the evolved energy is kept, and the physical one follows the mass
    unshifted = invariants_model(T; energy_gauge = UnshiftedKineticEnergy())
    for (method, τ, change) in ((GalerkinMidpoint, T(0.05), 1e-4),
        (ParitySplitting, T(0.01), 1e-5), (ParityMidpoint, T(0.01), 1e-5))
        a, b, B = invariants_run(method, invariants_model(T), τ)
        @test relative(b.energy, a.energy) > change
        @test relative(b.evolved_energy, a.evolved_energy) ≤ 64eps(T)
        @test abs((b.energy - a.energy) - (b.evolved_energy - a.evolved_energy) -
                  s / 2 * (b.mass - a.mass)) ≤ 64eps(T) * s / 2 * a.mass

        # the control: without the shift the two energies of the state are one number, and the
        # physical energy does not depend on the gauge
        u = invariants(unshifted, B)
        @test u.energy === u.evolved_energy
        @test u.energy == b.energy
    end

    # in the unshifted gauge the stepped trajectory keeps the physical energy (= evolved_energy)
    for (method, τ) in ((GalerkinMidpoint, T(0.05)),
        (ParitySplitting, T(0.002)), (ParityMidpoint, T(0.01)))
        a, b, _ = invariants_run(
            method, invariants_model(T; energy_gauge = UnshiftedKineticEnergy()), τ)
        @test a.energy === a.evolved_energy
        @test b.energy === b.evolved_energy
        @test relative(b.energy, a.energy) ≤ 64eps(T)
    end

    # the wall-projected bracket keeps the physical energy, and `evolved_energy` is the gauge's
    a, b, _ = invariants_run(
        GalerkinMidpoint, invariants_model(T; bracket = WallProjectedBracket()), T(0.05))
    @test relative(b.energy, a.energy) ≤ 512eps(T)
    for i in (a, b)
        @test abs(i.evolved_energy - (i.energy - s / 2 * i.mass)) ≤
              64eps(T) * s / 2 * i.mass
    end

    # zero, scaled and non-finite states
    @test all(iszero, invariants(model, zero(A)))
    i = invariants(model, A)
    for c in (T(1e8), T(1e-8))
        j = invariants(model, c .* A)
        for k in (:mass, :momentum, :l2)
            @test j[k] ≈ c * i[k] rtol = 512eps(T)
        end
    end
    # the squares of 1e-30 underflow in Float32
    @test invariants(model, T(1e-30) .* A).l2 ≈ T(1e-30) * i.l2 rtol = 512eps(T)
    for bad in (T(NaN), T(Inf))
        C = copy(A)
        C[3, 5] = bad
        j = invariants(model, C)
        @test !any(isfinite, (j.mass, j.energy, j.evolved_energy, j.l2))
        isnan(bad) && @test isnan(j.minimum)
    end

    # a state that does not fit
    @test_throws r"^DimensionMismatch: a coefficient matrix of the distribution" invariants(
        model, A[:, 1:(end - 1)])
    # `reshape` raises this one
    # ast-grep-ignore: test-throws-bare-type
    @test_throws DimensionMismatch invariants(model, vec(A)[2:end])
    S = T === Float64 ? Float32 : Float64
    for C in (S.(A), vec(S.(A)))
        # ast-grep-ignore: test-throws-bare-type
        @test_throws MethodError invariants(model, C)
    end
end

@testset "shifted spectral-radius reduction" begin
    for (V, ncv, min_ratio) in ((7.5, 29, 15.0), (25.0, 97, 70.0))
        xb = PeriodicBSplineBasis(UniformMesh(16, 0.0 .. 4π), 3)
        vb = BSplineBasis(UniformMesh(ncv, -V .. V), 3, Free())
        dist = TensorSplineDistribution(xb, vb, s1d_FA(Float64))
        model_u = VlasovPoisson(dist, Potential(xb))
        model_s = VlasovPoisson(dist, Potential(xb); energy_gauge = ShiftedKineticEnergy())
        A = dist.coefficients
        nx, nv = size(A)
        ε = 1e-6
        rho_of(m) = arnoldi_rho(nx * nv) do out, v
            W = reshape(v, nx, nv)
            fp = field(m, A .+ ε .* W)
            fm = field(m, A .- ε .* W)
            out .= vec((fp .- fm) ./ (2ε))
            return out
        end
        ρu, ρs = rho_of(model_u), rho_of(model_s)
        @test ρu isa Float64 && ρs isa Float64
        @test ρu / ρs ≥ min_ratio
    end
end
