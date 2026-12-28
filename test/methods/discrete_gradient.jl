using ForwardDiff
import GeometricBase
import GeometricEquations
import GeometricIntegrators
import GeometricSolutions
import GeometricSolvers
using LinearAlgebra
using OffsetArrays: OffsetArray
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature,
                     TensorProductBasis, TensorProductQuadrature, nbasis
using StableRNGs
using StaticArrays: SVector
using Test
using VlasovMethods

include("../helpers/allocation_barriers.jl")
include("../helpers/pairwise_landau.jl")

@testset "shared discrete-gradient types and retired privates" begin
    @test VlasovMethods.GonzalezGradient === GeometricIntegrators.GonzalezGradient
    @test VlasovMethods.MeanValueGradient === GeometricIntegrators.MeanValueGradient
    @test VlasovMethods.AVFGradient === GeometricIntegrators.AVFGradient
    @test VlasovMethods.AVFGradient === VlasovMethods.MeanValueGradient
    @test !isdefined(VlasovMethods, :DiscreteGradient)
    @test !isdefined(VlasovMethods, :_gauss_legendre_rule)
    @test getfield(VM, :discrete_gradient!) === GeometricIntegrators.discrete_gradient!
    @test GonzalezGradient() isa GeometricIntegrators.AbstractDiscreteGradient
    @test MeanValueGradient(5) isa GeometricIntegrators.AbstractDiscreteGradient
    @test AVFGradient(5) isa GeometricIntegrators.AbstractDiscreteGradient
    for sym in (:GonzalezGradient, :MeanValueGradient, :AVFGradient,
        :CollisionGeometricIntegrator)
        @test sym in names(VlasovMethods)
    end
end

@testset "the Gonzalez gradient" begin
    model = fixture()
    v0 = copy(model.distribution.particles.v)
    g0 = similar(v0)
    VM.entropy_gradient!(g0, v0, model)
    @test g0 ≈ gradS(v0, model) rtol=1e-14

    # Δv = 0: the gradient at v0, bit for bit
    gd = similar(v0)
    VM.discrete_gradient!(gd, v0, copy(v0), model, GonzalezGradient())
    @test gd == g0
    @test all(isfinite, gd)

    # Δv ≠ 0: the discrete gradient identity, and the midpoint gradient as the control
    d = randn(StableRNG(5), 2, 144)
    v1 = v0 .+ 1e-3 .* d ./ norm(d)
    VM.discrete_gradient!(gd, v0, v1, model, GonzalezGradient())
    ΔS = Sh(v1, model) - Sh(v0, model)
    @test ΔS < 0
    @test abs(ΔS - dot(v1 .- v0, gd)) ≤ 1e-12 * abs(ΔS)
    gm = similar(v0)
    VM.entropy_gradient!(gm, (v0 .+ v1) ./ 2, model)
    @test abs(ΔS - dot(v1 .- v0, gm)) > 1e-10 * abs(ΔS)

    # the base point is the midpoint: the formula of eq:disc_grad_props, written out
    Δv = v1 .- v0
    g = gradS((v0 .+ v1) ./ 2, model)
    gref = g .+ Δv .* ((Sh(v1, model) - Sh(v0, model) - dot(Δv, g)) / sum(abs2, Δv))
    @test gd ≈ gref rtol=1e-12

    # only a computed |Δv|² of zero takes the midpoint gradient: at |Δv|² = 1e-10 the
    # correction applies
    v1 = v0 .+ 1e-5 .* d ./ norm(d)
    VM.discrete_gradient!(gd, v0, v1, model, GonzalezGradient())
    VM.entropy_gradient!(gm, (v0 .+ v1) ./ 2, model)
    @test gd != gm
    ΔS = Sh(v1, model) - Sh(v0, model)
    @test abs(ΔS - dot(v1 .- v0, gd)) ≤ 1e-12 * abs(ΔS)
end

@testset "one step conserves" begin
    model = fixture()
    vn = copy(model.distribution.particles.v)
    w = weights(model)
    Δt, abstol = 2e-3, 1e-12

    r = discrete_gradient_step!(model, Δt; abstol)
    v1 = copy(model.distribution.particles.v)
    @test r.residual ≤ abstol
    @test 1 ≤ r.iterations ≤ 10
    @test v1 != vn
    @test all(abs.(momentum(v1, w) .- momentum(vn, w)) .≤ momentum_bound(vn, w))
    @test abs(energy(v1, w) - energy(vn, w)) ≤ energy_bound(vn, v1, Δt, abstol, w)

    # the control: 𝔾(vⁿ) in place of 𝔾(m_k) breaks the energy, at order Δt²
    ΔE = map((2e-3, 1e-3)) do h
        vc = written_step(model, vn, h, abstol; G_at_old = true)
        e = abs(energy(vc, w) - energy(vn, w))
        @test e > energy_bound(vn, vc, h, abstol, w)
        e
    end
    @test 3.5 ≤ ΔE[1] / ΔE[2] ≤ 4.5

    # ν = 0.7 scales f: the step is the written-out step
    m7 = fixture(; ν = 0.7)
    discrete_gradient_step!(m7, Δt; abstol)
    @test maximum(abs, m7.distribution.particles.v .- written_step(m7, vn, Δt, abstol)) ≤
          abstol
end

@testset "the accepted state is the update" begin
    model = fixture()
    vn = copy(model.distribution.particles.v)
    w = weights(model)
    Δt, abstol = 8e-3, 1e-6

    r = discrete_gradient_step!(model, Δt; abstol)
    v1 = copy(model.distribution.particles.v)
    @test 1 ≤ r.iterations ≤ 10
    @test r.residual ≤ abstol
    @test abs(energy(v1, w) - energy(vn, w)) ≤ energy_bound(vn, v1, Δt, abstol, w)

    # plain Picard takes the exact three iterations of the written-out loop
    mp = fixture()
    rp = discrete_gradient_step!(mp, Δt; abstol, method = GeometricSolvers.Picard())
    @test rp.iterations == 3
    @test abs(energy(mp.distribution.particles.v, w) - energy(vn, w)) ≤
          energy_bound(vn, mp.distribution.particles.v, Δt, abstol, w)

    # the control: the iterate v_k accepted in place of vⁿ + Δt f_k
    vc = written_step(model, vn, Δt, abstol; accept_iterate = true)
    @test abs(energy(vc, w) - energy(vn, w)) > energy_bound(vn, vc, Δt, abstol, w)
end

@testset "S_h decreases over 20 steps" begin
    model = fixture()
    w = weights(model)
    Δt, abstol = 2e-3, 1e-12
    ν = model.ν
    v0 = copy(model.distribution.particles.v)
    gd = similar(v0)
    gm = similar(v0)
    Gg = similar(v0)
    Ebound = 0.0
    for n in 1:20
        vn = copy(model.distribution.particles.v)
        discrete_gradient_step!(model, Δt; abstol)
        v1 = copy(model.distribution.particles.v)
        Ebound += energy_bound(vn, v1, Δt, abstol, w)

        ΔS = Sh(v1, model) - Sh(vn, model)
        Δv = v1 .- vn
        VM.discrete_gradient!(gd, vn, v1, model, GonzalezGradient())
        VM.apply_G!(Gg, (vn .+ v1) ./ 2, gd, model)
        @test ΔS < 0
        @test abs(ΔS - dot(Δv, gd)) ≤ 1e-12 * abs(ΔS)
        @test abs(ΔS - Δt * ν * dot(gd, Gg)) ≤ 1e-9 * abs(ΔS)

        # the control: the midpoint gradient breaks the discrete gradient identity
        VM.entropy_gradient!(gm, (vn .+ v1) ./ 2, model)
        @test abs(ΔS - dot(Δv, gm)) > 1e-10 * abs(ΔS)
    end
    v20 = model.distribution.particles.v
    @test all(abs.(momentum(v20, w) .- momentum(v0, w)) .≤ 20 * momentum_bound(v0, w))
    @test abs(energy(v20, w) - energy(v0, w)) ≤ Ebound
    @test anisotropy(v20, w) < anisotropy(v0, w)
end

@testset "refused arguments" begin
    model = fixture()
    before = copy(model.distribution.particles.v)
    for Δt in (0.0, -2e-3, NaN, Inf)
        @test throws_with(() -> discrete_gradient_step!(model, Δt; abstol = 1e-12),
            ArgumentError, "Δt")
    end
    for abstol in (0.0, -1e-12, NaN, Inf)
        @test throws_with(
            () -> discrete_gradient_step!(model, 2e-3; abstol), ArgumentError,
            "abstol")
    end
    @test throws_with(
        () -> discrete_gradient_step!(model, 2e-3; abstol = 1e-12, max_iters = 0),
        ArgumentError, "max_iters")
    @test throws_with(
        () -> discrete_gradient_step!(
            model, 2e-3; abstol = 1e-12, method = GeometricSolvers.Newton()),
        ArgumentError, "evaluates no Jacobian")
    # a matrix-free Newton differentiates the residual and never calls the Jacobian stub, and
    # a `Fallback` is refused when any member needs a Jacobian
    matrix_free = GeometricSolvers.Newton(; linsolve = GeometricSolvers.GMRES())
    with_newton = GeometricSolvers.Fallback(
        GeometricSolvers.Anderson(4), GeometricSolvers.Newton())
    for (method, name) in ((matrix_free, "Newton"), (with_newton, "Fallback"))
        @test throws_with(
            () -> discrete_gradient_step!(model, 2e-3; abstol = 1e-12, method),
            ArgumentError, "evaluates no Jacobian, and $name needs one")
    end
    @test model.distribution.particles.v == before

    # Δt is checked in the element type of the velocities: a Float64 Δt that is positive and
    # finite, but zero or Inf in Float32, is refused, and the particles do not move
    m32 = fixture(Float32)
    before32 = copy(m32.distribution.particles.v)
    for Δt in (1e-50, 1e300)
        @test throws_with(() -> discrete_gradient_step!(m32, Δt; abstol = 1.0f-4),
            ArgumentError, "Δt must be finite and positive in Float32, got $Δt")
    end
    @test m32.distribution.particles.v == before32
    # the control: the same Δt is accepted by a Float64 model
    r = discrete_gradient_step!(fixture(), 1e-50; abstol = 1e-12)
    @test r.iterations ≥ 1

    # abstol is checked in the element type of the velocities: a Float64 abstol that is
    # positive and finite, but zero or Inf in Float32, is refused, and the particles do not move
    for abstol in (1e-50, 1e300)
        @test throws_with(() -> discrete_gradient_step!(m32, 2.0f-3; abstol),
            ArgumentError, "abstol must be finite and positive in Float32, got $abstol")
    end
    @test m32.distribution.particles.v == before32
    # the control: a Float64 model accepts abstol = 1e300
    r_tol = discrete_gradient_step!(fixture(), 2e-3; abstol = 1e300)
    @test r_tol.iterations ≥ 1
end

@testset "no convergence throws" begin
    model = fixture()
    before = copy(model.distribution.particles.v)
    @test throws_with(
        () -> discrete_gradient_step!(model, 2e-3; abstol = 1e-12, max_iters = 2),
        ErrorException, "did not converge in 2 evaluations")
    @test model.distribution.particles.v == before

    # a residual equal to abstol is accepted: the last residual of the thrown step, printed
    # in full, as abstol of the same step. Plain Picard, because the two members of the default
    # method take no iteration at `max_iters = 2`, and both evaluations are at vⁿ.
    picard = GeometricSolvers.Picard()
    err = try
        discrete_gradient_step!(model, 2e-3; abstol = 1e-12, max_iters = 2, method = picard)
    catch e
        e
    end
    r2 = parse(Float64, match(r"the last residual is (\S+),", err.msg).captures[1])
    @test discrete_gradient_step!(
        model, 2e-3; abstol = r2, max_iters = 2, method = picard) ==
          (iterations = 2, residual = r2)

    # a residual that is not finite never meets abstol: ν = NaN makes f_0 and r_0 NaN (a
    # second evaluation would project the NaN iterate, which throws a DomainError)
    v, w = fixture_particles(Float64)
    nan_model = build(v, w; ν = NaN)
    @test throws_with(
        () -> discrete_gradient_step!(
            nan_model, 2e-3; abstol = 1e-12, max_iters = 1, method = picard),
        ErrorException, "did not converge in 1 evaluations")
    @test nan_model.distribution.particles.v == v
end

@testset "the errors of the model pass through the step" begin
    # equal velocities
    model = fixture()
    v = model.distribution.particles.v
    v[:, 23] .= v[:, 7]
    before = copy(v)
    @test throws_with(
        () -> discrete_gradient_step!(model, 2e-3; abstol = 1e-12), DomainError,
        "particles 7 and 23 have equal velocities")
    @test model.distribution.particles.v == before

    # near-equal velocities, where the Coulomb kernel is not finite or is zero
    for (T, d) in ((Float32, 1.0f-13), (Float32, 1.0f-30), (Float64, 1e-110), (
        Float64, 1e-200))
        v, w = fixture_particles(T)
        v[:, 7] .= 0
        v[:, 23] .= (d, 0)
        model = build(v, w)
        @test throws_with(
            () -> discrete_gradient_step!(model, T(2e-3); abstol = T(1e-4)), DomainError,
            "particles 7 and 23 have velocities too close")
        @test model.distribution.particles.v == v
    end

    # a weight that is not positive and finite, set after construction
    for bad in (0.0, -1e-3, NaN, Inf)
        model = fixture()
        before = copy(model.distribution.particles.v)
        model.distribution.particles.w[1, 17] = bad
        @test throws_with(() -> discrete_gradient_step!(model, 2e-3; abstol = 1e-12),
            ArgumentError, "weight of particle 17")
        @test model.distribution.particles.v == before
    end

    # one particle does not move; no particle and a NaN velocity throw
    one_particle = build(reshape([0.1, -0.2], 2, 1), [1.0])
    @test discrete_gradient_step!(one_particle, 2e-3; abstol = 1e-12) ==
          (iterations = 1, residual = 0.0)
    @test one_particle.distribution.particles.v == reshape([0.1, -0.2], 2, 1)
    @test_throws DomainError discrete_gradient_step!(build(zeros(2, 0), zeros(0)), 2e-3;
        abstol = 1e-12)
    model = fixture()
    model.distribution.particles.v[1, 5] = NaN
    before = copy(model.distribution.particles.v)
    @test_throws DomainError discrete_gradient_step!(model, 2e-3; abstol = 1e-12)
    @test isequal(model.distribution.particles.v, before)
end

@testset "Float32" begin
    v32, w32 = fixture_particles(Float32)
    m32 = build(v32, w32)
    Δt, abstol = 2.0f-3, 1.0f-4
    r = discrete_gradient_step!(m32, Δt; abstol)
    v1 = copy(m32.distribution.particles.v)
    @test r.residual isa Float32
    @test r.residual ≤ abstol
    @test eltype(v1) == Float32
    @test v1 != v32
    @test all(abs.(momentum(v1, w32) .- momentum(v32, w32)) .≤ momentum_bound(v32, w32))
    @test abs(energy(v1, w32) - energy(v32, w32)) ≤ energy_bound(v32, v1, Δt, abstol, w32)
end

# the control that the barrier `_alloc5` sees an allocation
copy_first_5(a, b, c, d, e) = copy(a)

# The relative increments ‖v_{k+1} − v_k‖ / ‖v_{k+1} − vⁿ‖ of the fixed-point iteration of the
# step, written out with the rule `gradient` and no acceptance: from v_0 = vⁿ,
# f_k = ν 𝔾(m_k) ∇̄S(vⁿ, v_k), m_k = (vⁿ + v_k)/2 and v_{k+1} = vⁿ + Δt f_k.
function increments(model, vn, Δt, gradient; iters = 40)
    T = eltype(vn)
    h = T(Δt)
    ν = T(model.ν)
    vk = copy(vn)
    g = similar(vk)
    m = similar(vk)
    f = similar(vk)
    out = zeros(T, iters)
    for k in 1:iters
        VM.discrete_gradient!(g, vn, vk, model, gradient)
        m .= (vn .+ vk) ./ 2
        VM.apply_G!(f, m, g, model)
        f .*= ν
        vnext = vn .+ h .* f
        out[k] = norm(vnext .- vk, Inf) / norm(vnext .- vn, Inf)
        vk .= vnext
    end
    return out
end

@testset "the quadrature rule" begin
    for nq in (1, 2, 3, 5, 8)
        rule = AVFGradient(nq)
        τ = GeometricBase.nodes(rule.quadrature)
        ω = GeometricBase.weights(rule.quadrature)
        @test GeometricBase.nnodes(rule.quadrature) == nq
        @test rule == MeanValueGradient(nq)
        @test length(τ) == nq == length(ω)
        @test eltype(τ) === Float64 === eltype(ω)
        @test all(t -> 0 < t < 1, τ)
        @test issorted(τ)
        @test all(i -> abs(τ[i] + τ[nq + 1 - i] - 1) ≤ 1e-15, 1:nq)
        @test all(>(0), ω)
        @test abs(sum(ω) - 1) ≤ 1e-15
        # exact on τ^k for every k ≤ 2nq − 1
        @test maximum(k -> abs(sum(ω .* τ .^ k) - 1 / (k + 1)), 0:(2nq - 1)) ≤ 1e-14
    end
    @test GeometricBase.nodes(AVFGradient(1).quadrature) == [0.5]
    @test GeometricBase.weights(AVFGradient(1).quadrature) == [1.0]

    # the nullary default is the shared two-point Gauß–Legendre rule
    @test GeometricBase.nnodes(AVFGradient().quadrature) == 2
    @test AVFGradient() == MeanValueGradient(2)
    @test GeometricBase.nodes(AVFGradient().quadrature) ==
          GeometricBase.nodes(AVFGradient(2).quadrature)

    # the rule sums its nodes with the weights, written out from its quadrature rule
    model = fixture()
    v0 = copy(model.distribution.particles.v)
    d = randn(StableRNG(5), 2, 144)
    d ./= norm(d, Inf)
    v1 = v0 .+ 1e-3 .* d
    g = similar(v0)
    gt = similar(v0)
    ref = similar(v0)
    for nq in (1, 2, 5)
        rule = AVFGradient(nq)
        τ = GeometricBase.nodes(rule.quadrature)
        ω = GeometricBase.weights(rule.quadrature)
        VM.discrete_gradient!(g, v0, v1, model, rule)
        fill!(ref, 0)
        for i in 1:nq
            VM.entropy_gradient!(gt, v0 .+ τ[i] .* (v1 .- v0), model)
            ref .+= ω[i] .* gt
        end
        @test maximum(abs, g .- ref) ≤ 1e-14 * maximum(abs, ref)
    end
end

@testset "nq = 1 is the midpoint gradient" begin
    model = fixture()
    v0 = copy(model.distribution.particles.v)
    d = randn(StableRNG(5), 2, 144)
    d ./= norm(d, Inf)
    v1 = v0 .+ 1e-3 .* d
    g = similar(v0)
    gm = similar(v0)
    VM.discrete_gradient!(g, v0, v1, model, AVFGradient(1))
    VM.entropy_gradient!(gm, (v0 .+ v1) ./ 2, model)
    @test isapprox(g, gm; rtol = 8 * eps(Float64))

    # the single node is the midpoint of the segment
    @test isapprox(v0 .+ GeometricBase.nodes(AVFGradient(1).quadrature)[1] .* (v1 .- v0),
        (v0 .+ v1) ./ 2; rtol = 8 * eps(Float64))
end

@testset "the identity at a step's displacement" begin
    model = fixture()
    vn = copy(model.distribution.particles.v)
    Δt, abstol = 2e-3, 1e-12
    discrete_gradient_step!(model, Δt; abstol)
    v1 = copy(model.distribution.particles.v)
    ΔS = Sh(v1, model) - Sh(vn, model)
    @test ΔS < 0
    @test maximum(abs, v1 .- vn) ≈ 5.863e-4 atol = 1e-7
    @test abs(ΔS) ≈ 1.973e-4 atol = 1e-7
    g = similar(vn)
    for nq in (2, 5, 8)
        VM.discrete_gradient!(g, vn, v1, model, AVFGradient(nq))
        @test abs(ΔS - dot(v1 .- vn, g)) ≤ 1e-10 * abs(ΔS)
    end

    # the control: the midpoint gradient breaks the bound
    VM.discrete_gradient!(g, vn, v1, model, AVFGradient(1))
    @test abs(ΔS - dot(v1 .- vn, g)) > 1e-10 * abs(ΔS)
end

@testset "the identity falls with nq" begin
    model = fixture()
    v0 = copy(model.distribution.particles.v)
    d = randn(StableRNG(7), 2, 144)
    d ./= norm(d, Inf)
    v1 = v0 .+ 1e-1 .* d
    ΔS = Sh(v1, model) - Sh(v0, model)
    g = similar(v0)
    rel = map((1, 2, 3, 5)) do nq
        VM.discrete_gradient!(g, v0, v1, model, AVFGradient(nq))
        abs(ΔS - dot(v1 .- v0, g)) / abs(ΔS)
    end
    @test rel[2] ≤ rel[1] / 5
    @test rel[3] ≤ rel[2] / 5
    @test rel[4] ≤ 1e-5
end

@testset "Δv = 0" begin
    model = fixture()
    v0 = copy(model.distribution.particles.v)
    g0 = similar(v0)
    VM.entropy_gradient!(g0, v0, model)
    g = similar(v0)
    # one evaluation at `v0`, bit for bit, for every rule
    for nq in (1, 2, 5)
        VM.discrete_gradient!(g, v0, copy(v0), model, AVFGradient(nq))
        @test g == g0
    end
end

@testset "one AVF step" begin
    model = fixture()
    vn = copy(model.distribution.particles.v)
    w = weights(model)
    Δt, abstol = 2e-3, 1e-12
    r = discrete_gradient_step!(model, Δt; abstol, gradient = AVFGradient(5))
    v1 = copy(model.distribution.particles.v)
    @test 1 ≤ r.iterations ≤ 12
    @test r.residual ≤ abstol
    @test v1 != vn
    @test all(abs.(momentum(v1, w) .- momentum(vn, w)) .≤ momentum_bound(vn, w))
    @test abs(energy(v1, w) - energy(vn, w)) ≤ energy_bound(vn, v1, Δt, abstol, w)

    # the step is the one written out from the rule's own nodes and weights
    written = written_step(model, vn, Δt, abstol; gradient = AVFGradient(5))
    @test maximum(abs, written .- v1) ≤ abstol

    # the control: 𝔾(vⁿ) in place of 𝔾 at the midpoint breaks the energy bound at both steps, by
    # the square of the ratio of the step sizes
    dE = map((2e-3, 1e-3)) do Δt
        control = fixture()
        vc0 = copy(control.distribution.particles.v)
        vc1 = written_step(control, vc0, Δt, abstol;
            gradient = AVFGradient(5), G_at_old = true)
        @test abs(energy(vc1, w) - energy(vc0, w)) > energy_bound(vc0, vc1, Δt, abstol, w)
        abs(energy(vc1, w) - energy(vc0, w))
    end
    @test dE[1] / dE[2] ≈ 4 rtol = 0.25
end

@testset "the domain of the accepted state" begin
    # The nodes of the five-point rule lie below 0.954 of the segment, so none of them leaves the
    # domain of the spline basis while the accepted state does: the projection at the accepted
    # state throws, as the entropy of `v1` does for the Gonzalez rule, and the particles stay as
    # they were.
    v0, w = fixture_particles(Float64)
    L = maximum(abs, v0) + 1e-3
    model = build(v0, w; L)
    pv = model.distribution.particles.v
    f = similar(pv)
    gap, frac = 1e-5, 1.03
    found = false
    for a in axes(pv, 2), c in 1:2

        s = sign(v0[c, a])
        pv .= v0
        pv[c, a] = s * (L - gap)
        VM.collisional_vectorfield!(f, pv, model)
        s * f[c, a] ≥ 1e-3 || continue
        Δt = frac * gap / (s * f[c, a])
        for rule in (AVFGradient(5), GonzalezGradient())
            pv .= v0
            pv[c, a] = s * (L - gap)
            before = copy(pv)
            @test throws_with(
                () -> discrete_gradient_step!(model, Δt; abstol = 1e-12,
                    gradient = rule),
                DomainError, "domain")
            @test pv == before
        end
        found = true
        break
    end
    @test found
end

@testset "the relaxed state, both rules" begin
    model = fixture()
    w = weights(model)
    for _ in 1:250
        discrete_gradient_step!(model, 8e-3; abstol = 1e-12)
    end
    vn = copy(model.distribution.particles.v)
    @test 1.14 < anisotropy(vn, w) < 1.143

    # 16 starts: the relaxed state, and 15 copies with each entry moved by −2 to 2 ulps
    starts = map(0:15) do s
        v = copy(vn)
        s == 0 && return v
        rng = StableRNG(s)
        for i in eachindex(v)
            k = floor(Int, 5 * rand(rng)) - 2
            for _ in 1:abs(k)
                v[i] = k > 0 ? nextfloat(v[i]) : prevfloat(v[i])
            end
        end
        return v
    end

    # the largest relative increment of the evaluations 11 to 40 of each rule, from each start:
    # at most 6.68e-13 for the averaged-vector-field rule, and 0 on 10 of the 16 starts
    tail(x) = maximum(x[11:40])
    a_max = maximum(v -> tail(increments(model, v, 8e-3, AVFGradient(5))), starts)
    g_max = map(v -> tail(increments(model, v, 8e-3, GonzalezGradient())), starts)
    @test a_max ≤ 1.5e-12
    # the median of the 16 values: the mean of the eighth and the ninth
    # measured 2.77e-11 for the Gonzalez rule, with the 16 starts from 1.50e-11 to 4.71e-11
    gs = sort(g_max)
    @test (gs[8] + gs[9]) / 2 ≥ 1e-11

    # one step from the relaxed state with each rule, and the residual of the state it returns
    # against the fixed point of the averaged-vector-field map there
    ∇̄S = similar(vn)
    f = similar(vn)
    function map_residual(gradient)
        m = fixture()
        m.distribution.particles.v .= vn
        discrete_gradient_step!(m, 8e-3; abstol = 1e-12, gradient)
        v1 = copy(m.distribution.particles.v)
        VM.discrete_gradient!(∇̄S, vn, v1, m, AVFGradient(5))
        VM.apply_G!(f, (vn .+ v1) ./ 2, ∇̄S, m)
        return maximum(abs, vn .+ 8e-3 * m.ν .* f .- v1)
    end
    @test map_residual(AVFGradient(5)) ≤ 1e-12
    @test map_residual(GonzalezGradient()) > 1e-10
end

@testset "twenty AVF steps" begin
    model = fixture()
    w = weights(model)
    Δt, abstol = 2e-3, 1e-12
    v0 = copy(model.distribution.particles.v)
    Ebound = 0.0
    smallest, worst, worst_control = Inf, 0.0, 0.0
    g = similar(v0)
    for n in 1:20
        vn = copy(model.distribution.particles.v)
        discrete_gradient_step!(model, Δt; abstol, gradient = AVFGradient(5))
        v1 = copy(model.distribution.particles.v)
        Ebound += energy_bound(vn, v1, Δt, abstol, w)

        ΔS = Sh(v1, model) - Sh(vn, model)
        @test ΔS < 0
        smallest = min(smallest, -ΔS)
        VM.discrete_gradient!(g, vn, v1, model, AVFGradient(5))
        worst = max(worst, abs(ΔS - dot(v1 .- vn, g)) / abs(ΔS))
        @test abs(ΔS - dot(v1 .- vn, g)) ≤ 1e-7 * abs(ΔS)

        # the control: the midpoint gradient is one node of the rule, and breaks the bound
        VM.discrete_gradient!(g, vn, v1, model, AVFGradient(1))
        worst_control = max(worst_control, abs(ΔS - dot(v1 .- vn, g)) / abs(ΔS))
    end
    v20 = model.distribution.particles.v
    @test smallest > 0
    @test worst > 0
    @test worst_control > 1e-7
    @test all(abs.(momentum(v20, w) .- momentum(v0, w)) .≤ 20 * momentum_bound(v0, w))
    @test abs(energy(v20, w) - energy(v0, w)) ≤ Ebound
    @test anisotropy(v20, w) < anisotropy(v0, w)
    @test 1.211 < anisotropy(v20, w) < 1.214
end

@testset "Float32, nq = 0 and the hot path" begin
    v32, w32 = fixture_particles(Float32)
    m32 = build(v32, w32)
    v0 = copy(m32.distribution.particles.v)
    d = randn(StableRNG(5), Float32, 2, 144)
    d ./= norm(d, Inf)
    v1 = v0 .+ 1.0f-3 .* d
    ΔS = Sh(v1, m32) - Sh(v0, m32)
    g = similar(v0)
    gt = similar(v0)
    ref = similar(v0)
    for nq in (2, 5)
        rule = AVFGradient(nq)
        VM.discrete_gradient!(g, v0, v1, m32, rule)
        @test eltype(g) == Float32
        @test abs(ΔS - dot(v1 .- v0, g)) ≤ 1e-5

        # the rule stays in Float32, using nearer-endpoint interpolation for c_i > 1/2
        τ = GeometricBase.nodes(rule.quadrature)
        ω = GeometricBase.weights(rule.quadrature)
        fill!(ref, 0)
        for i in 1:nq
            cᵢ = Float32(τ[i])
            vnode = cᵢ <= 0.5f0 ? (v0 .+ cᵢ .* (v1 .- v0)) :
                    (v1 .+ (1.0f0 - cᵢ) .* (v0 .- v1))
            VM.entropy_gradient!(gt, vnode, m32)
            ref .+= Float32(ω[i]) .* gt
        end
        @test isapprox(g, ref; rtol = 8 * eps(Float32))
    end

    Δt, abstol = 2.0f-3, 1.0f-4
    r = discrete_gradient_step!(m32, Δt; abstol, gradient = AVFGradient(5))
    y1 = copy(m32.distribution.particles.v)
    @test eltype(y1) == Float32
    @test r.iterations == 2
    @test r.residual ≤ abstol
    @test abs(energy(y1, w32) - energy(v0, w32)) ≤ energy_bound(v0, y1, Δt, abstol, w32)

    # an nq below 1 is refused, and an nq that is not an integer has no method
    for bad in (0, -1)
        @test throws_with(
            () -> AVFGradient(bad), ArgumentError, "number of quadrature nodes s")
    end
    @test_throws MethodError AVFGradient(2.5)

    # the hot path: no allocation after a warm call and a concrete return, in both precisions
    m64 = build(Float64.(v0), Float64.(w32))
    for (model, v) in ((m32, v0), (m64, Float64.(v0)))
        x = v .+ eltype(v)(1e-3) .* eltype(v).(d)
        y = similar(v)
        for nq in (1, 5)
            rule = AVFGradient(nq)
            @test _alloc5(VM.discrete_gradient!, y, v, x, model, rule) == 0
            @inferred VM.discrete_gradient!(y, v, x, model, rule)
        end
        @test _alloc5(copy_first_5, y, v, x, model, AVFGradient(5)) > 0
    end
end

@testset "a large nq" begin
    model = fixture()
    vn = copy(model.distribution.particles.v)
    r = discrete_gradient_step!(model, 2e-3; abstol = 1e-12, gradient = AVFGradient(40))
    @test 1 ≤ r.iterations ≤ 12
    @test r.residual ≤ 1e-12
    @test copy(model.distribution.particles.v) != vn

    d = randn(StableRNG(5), 2, 144)
    d ./= norm(d, Inf)
    v1 = vn .+ 1e-3 .* d
    g = similar(vn)
    VM.discrete_gradient!(g, vn, v1, model, AVFGradient(40))
    ΔS = Sh(v1, model) - Sh(vn, model)
    @test abs(ΔS - dot(v1 .- vn, g)) ≤ 1e-10 * abs(ΔS)
end

@testset "the labels, the cost and the pages" begin
    d_alias = string(@doc AVFGradient)
    @test occursin("MeanValueGradient", d_alias)
    d_mvg = string(@doc MeanValueGradient)
    for word in ("MeanValueGradient", "AVFGradient", "quadrature", "McLachlan")
        @test occursin(word, d_mvg)
    end
    ds = string(@doc discrete_gradient_step!)
    for word in ("AVFGradient", "GonzalezGradient", "quadrature error")
        @test occursin(word, ds)
    end
    @test :AVFGradient in names(VlasovMethods)
    @test :MeanValueGradient in names(VlasovMethods)
end

@testset "Anderson convergence on the 12 × 12 K91 cell mesh" begin
    rng = StableRNG(20261107)
    npart = 1600
    v0 = zeros(2, npart)
    v0[1, :] .= sqrt(0.5) .* randn(rng, npart)
    v0[2, :] .= sqrt(0.3) .* randn(rng, npart)
    w = fill(1 / npart, npart)
    function make_k91_model()
        vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
        pdist = ParticleDistribution(1, 2, ParticleList(zeros(4, npart); variables = vars))
        pdist.particles.v .= v0
        pdist.particles.w[1, :] .= w
        axis = BSplineBasis(UniformMesh(12, -3.0 .. 3.0), 2, Free())
        B = TensorProductBasis((axis, axis))
        sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(size(B)...))
        return PairwiseLandau(pdist, CollisionEntropy(sdist); γ = 0, ν = 1.0)
    end

    # The default Anderson fallback converges across the steps where plain Picard diverges.
    m_default = make_k91_model()
    for _ in 1:3
        r = discrete_gradient_step!(m_default, 1e-5; abstol = 1e-7)
        @test r.residual ≤ 1e-7
    end

    # Control: plain Picard fails to converge on the second step.
    m_picard = make_k91_model()
    @test_throws r"^the discrete gradient iteration did not converge in " begin
        for _ in 1:3
            discrete_gradient_step!(m_picard, 1e-5; abstol = 1e-7,
                method = GeometricSolvers.Picard())
        end
    end
end

# Steady-state allocation measurement of `discrete_gradient_step!` through `min_allocated`.
function dg_step_bytes(
        model::M, Δt::DT, abstol::AT, gradient::GT, method::MT) where {M, DT, AT, GT, MT}
    return min_allocated(discrete_gradient_step!, model, Δt; abstol, gradient, method)
end

@testset "preallocated discrete_gradient_step! solver reuse and allocations, $T" for T in (
    Float32, Float64)
    model = fixture(T)
    Δt = T(2e-3)
    abstol = T == Float32 ? T(1e-4) : T(1e-12)
    rule = AVFGradient(3)

    # Cached solver exists and matches element type
    @test model.solver !== nothing
    @test model.solver.x isa Vector{T}

    # Warm steady-state step with AVFGradient(3) and default method allocates ≤ 1 KiB
    bytes = dg_step_bytes(model, Δt, abstol, rule, VM._LANDAU_DEFAULT_METHOD)
    if Base.JLOptions().code_coverage == 0
        @test bytes ≤ 1024
    end
    # Positive control: custom method builds a fresh solver and allocates well above 1 KiB
    custom_bytes = dg_step_bytes(model, Δt, abstol, rule, GeometricSolvers.Picard())
    @test custom_bytes > 1024

    # Custom method does not mutate the cached solver state
    model2 = fixture(T)
    discrete_gradient_step!(model2, Δt; abstol, gradient = rule)
    saved_x = copy(model2.solver.x)
    saved_state = model2.solver.state
    r_custom = discrete_gradient_step!(
        model2, Δt; abstol, gradient = rule, method = GeometricSolvers.Picard())
    @test r_custom.residual ≤ abstol
    @test model2.solver.x == saved_x
    @test model2.solver.state === saved_state

    # After custom method call, default method still reuses cached solver within ≤ 1 KiB
    bytes_after = dg_step_bytes(model2, Δt, abstol, rule, VM._LANDAU_DEFAULT_METHOD)
    if Base.JLOptions().code_coverage == 0
        @test bytes_after ≤ 1024
    end
end

@testset "discrete_gradient! shape, indexing, and aliasing guards, $T" for T in (
    Float32, Float64)
    model = fixture(T)
    v0 = copy(model.distribution.particles.v)
    N = size(v0, 2)
    rng = StableRNG(19)
    v1 = v0 .+ T(1e-3) .* T.(randn(rng, 2, N))
    for rule in (GonzalezGradient(), AVFGradient(3))
        # Shape mismatch does not mutate output
        gd_bad = fill(T(42), 2, N - 1)
        @test_throws r"^DimensionMismatch: ∇̄S has size" VM.discrete_gradient!(
            gd_bad, v0, v1, model, rule)
        @test all(==(T(42)), gd_bad)
        gd_ok = fill(T(42), 2, N)
        @test_throws r"^DimensionMismatch: v0 has size" VM.discrete_gradient!(
            gd_ok, v0[:, 1:(N - 1)], v1, model, rule)
        @test all(==(T(42)), gd_ok)
        @test_throws r"^DimensionMismatch: v1 has size" VM.discrete_gradient!(
            gd_ok, v0, v1[:, 1:(N - 1)], model, rule)
        @test all(==(T(42)), gd_ok)

        # Non-1-based OffsetArray inputs throw ArgumentError without mutating output or cache
        fill!(model.cache[T].v, T(-7))
        gd_off = OffsetArray(fill(T(42), 2, N), 0:1, 0:(N - 1))
        @test_throws r"^ArgumentError: offset arrays are not supported" VM.discrete_gradient!(
            gd_off, v0, v1, model, rule)
        @test all(==(T(42)), gd_off)
        @test all(==(T(-7)), model.cache[T].v)
        @test_throws r"^ArgumentError: offset arrays are not supported" VM.discrete_gradient!(
            gd_ok, OffsetArray(copy(v0), 0:1, 0:(N - 1)), v1, model, rule)
        @test all(==(T(42)), gd_ok)
        @test all(==(T(-7)), model.cache[T].v)
        @test_throws r"^ArgumentError: offset arrays are not supported" VM.discrete_gradient!(
            gd_ok, v0, OffsetArray(copy(v1), 0:1, 0:(N - 1)), model, rule)
        @test all(==(T(42)), gd_ok)
        @test all(==(T(-7)), model.cache[T].v)

        # Overlapping views throw ArgumentError without mutating buffers
        buf0 = hcat(copy(v0), fill(T(99), 2))
        @test_throws r"^ArgumentError: discrete_gradient!: output `∇̄S` must not alias input `v0`$" VM.discrete_gradient!(
            view(buf0, :, 2:(N + 1)), view(buf0, :, 1:N), v1, model, rule)
        @test buf0[:, 1:N] == v0 && buf0[:, N + 1] == fill(T(99), 2)
        buf1 = hcat(copy(v1), fill(T(99), 2))
        @test_throws r"^ArgumentError: discrete_gradient!: output `∇̄S` must not alias input `v1`$" VM.discrete_gradient!(
            view(buf1, :, 2:(N + 1)), v0, view(buf1, :, 1:N), model, rule)
        @test buf1[:, 1:N] == v1 && buf1[:, N + 1] == fill(T(99), 2)
    end
end

@testset "edge checks in Float32 without mutating particles" begin
    m32 = fixture(Float32)
    before = copy(m32.distribution.particles.v)
    for Δt in (0.0f0, -2.0f-3, NaN32, Inf32, -Inf32)
        @test throws_with(() -> discrete_gradient_step!(m32, Δt; abstol = 1.0f-4),
            ArgumentError, "Δt")
    end
    for abstol in (0.0f0, -1.0f-4, NaN32, Inf32, -Inf32)
        @test throws_with(() -> discrete_gradient_step!(m32, 2.0f-3; abstol),
            ArgumentError, "abstol")
    end
    @test throws_with(
        () -> discrete_gradient_step!(m32, 2.0f-3; abstol = 1.0f-4, max_iters = 0),
        ArgumentError, "max_iters")
    @test throws_with(
        () -> discrete_gradient_step!(
            m32, 2.0f-3; abstol = 1.0f-4, method = GeometricSolvers.Newton()),
        ArgumentError, "evaluates no Jacobian")
    @test m32.distribution.particles.v == before

    # Non-positive / non-finite weight in Float32
    for bad in (0.0f0, -1.0f-3, NaN32, Inf32)
        m = fixture(Float32)
        b = copy(m.distribution.particles.v)
        m.distribution.particles.w[1, 17] = bad
        @test throws_with(() -> discrete_gradient_step!(m, 2.0f-3; abstol = 1.0f-4),
            ArgumentError, "weight of particle 17")
        @test m.distribution.particles.v == b
    end

    # Empty particles in Float32
    @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" discrete_gradient_step!(
        build(zeros(Float32, 2, 0), zeros(Float32, 0)), 2.0f-3; abstol = 1.0f-4)
end

# 1D and 2D MetriplecticLenardBernstein fixtures for generic discrete gradient tests.
function mlb_dg_fixture_1d(::Type{T}; bracket = DoughertyBracket(), ν = one(T),
        domain_bound = 2, ncells = 16, npart = 64) where {T}
    rng = StableRNG(20261214)
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pdist = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, npart); variables = vars))
    xs = range(-1.8, 1.8; length = npart)
    v = T[xs[i] + 0.02 * randn(rng) for i in 1:npart]
    w_raw = [exp(-x^2 / (2 * 1.1^2)) + 0.15 + 0.05 * sin(2x) for x in xs]
    pdist.particles.v[1, :] .= v
    pdist.particles.w[1, :] .= T.(w_raw ./ sum(w_raw))
    axis = BSplineBasis(UniformMesh(ncells, T(-domain_bound) .. T(domain_bound)), 3, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))
    return MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist); ν = T(ν), bracket)
end

function mlb_dg_fixture_2d(::Type{T}; bracket = DoughertyBracket(), ν = one(T),
        domain_bound = 4, ncells = 8) where {T}
    v, w = fixture_particles(T)
    npart = size(v, 2)
    vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, npart); variables = vars))
    pdist.particles.v .= v
    pdist.particles.w[1, :] .= w
    axis = BSplineBasis(UniformMesh(ncells, T(-domain_bound) .. T(domain_bound)), 2, Free())
    B = TensorProductBasis((axis, axis))
    sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    return MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist); ν = T(ν), bracket)
end

@testset "PairwiseLandau γ = 0 and γ = -3 discrete gradient in Float32 and Float64" begin
    for T in (Float32, Float64), γ in (-3, 0),
        rule in (GonzalezGradient(), AVFGradient(5))
        model = fixture(T; γ = γ, ν = T(0.7))
        vn = copy(model.distribution.particles.v)
        w = weights(model)
        Δt = T(1e-3)
        abstol = T == Float32 ? T(2e-4) : T(1e-12)
        S0 = VM.entropy_value(vn, model)
        r = discrete_gradient_step!(model, Δt; abstol, gradient = rule)
        v1 = copy(model.distribution.particles.v)
        S1 = VM.entropy_value(v1, model)

        @test eltype(v1) === T
        @test r.residual isa T
        @test r.residual ≤ abstol
        @test v1 != vn
        @test all(abs.(momentum(v1, w) .- momentum(vn, w)) .≤ momentum_bound(vn, w))
        @test abs(energy(v1, w) - energy(vn, w)) ≤ energy_bound(vn, v1, Δt, abstol, w)
        if rule isa GonzalezGradient
            @test S1 ≤ S0 + 64 * eps(T) * abs(S0)
        end
        @test S1 < S0
    end
end

@testset "generic metriplectic seam: state_array, entropy_value, entropy_gradient!, apply_bracket!" begin
    for T in (Float32, Float64)
        # PairwiseLandau: apply_bracket! omits ν and equals apply_G!
        pw = fixture(T; ν = T(0.7))
        vp = VM.state_array(pw)
        @test vp === pw.distribution.particles.v
        ∇Sp = similar(vp)
        VM.entropy_gradient!(∇Sp, vp, pw)
        bp = similar(vp)
        gp = similar(vp)
        VM.apply_bracket!(bp, vp, ∇Sp, pw)
        VM.apply_G!(gp, vp, ∇Sp, pw)
        @test bp == gp
        vfp = similar(vp)
        VM.collisional_vectorfield!(vfp, vp, pw)
        @test isapprox(vfp, T(0.7) .* bp; rtol = 8 * eps(T))

        # 1D and 2D MetriplecticLenardBernstein: apply_bracket! omits ν even at ν = 0
        for (make_m, dim) in ((mlb_dg_fixture_1d, 1), (mlb_dg_fixture_2d, 2))
            for bracket in (DoughertyBracket(), JeyakumarBracket())
                m7 = make_m(T; bracket, ν = T(0.7))
                m0 = make_m(T; bracket, ν = zero(T))
                vm = VM.state_array(m7)
                @test size(vm) == (dim == 1 ? (size(m7.distribution.particles.v, 2),) :
                       size(m7.distribution.particles.v))
                ∇Sm = similar(vm)
                VM.entropy_gradient!(∇Sm, vm, m7)
                bm7 = similar(vm)
                bm0 = similar(vm)
                rhs7 = similar(vm)
                VM.apply_bracket!(bm7, vm, ∇Sm, m7)
                VM.apply_bracket!(bm0, vm, ∇Sm, m0)
                VM.metriplectic_rhs!(rhs7, vm, ∇Sm, m7)
                @test bm7 == bm0
                @test isapprox(rhs7, T(0.7) .* bm7; rtol = 8 * eps(T))
                @test dot(∇Sm, bm7) < zero(T)
            end
        end
    end
end

@testset "generic discrete_gradient! on 1D and 2D MetriplecticLenardBernstein, $T" for T in (
    Float32, Float64)
    for (make_m, dim) in ((mlb_dg_fixture_1d, 1), (mlb_dg_fixture_2d, 2))
        mlb = make_m(T; bracket = DoughertyBracket(), ν = T(0.7))
        v0 = copy(VM.state_array(mlb))
        rng = StableRNG(41 + dim)
        d = T.(randn(rng, size(v0)...))
        d ./= norm(d, Inf)
        # In Float32 the rounding bound below (5e-6 in 1D, 1.4e-5 in 2D) lies above the O(|Δv|³)
        # error of the midpoint gradient at |Δv| = 1e-2 (1.4e-6, 3.6e-6), so the step is larger.
        δ = T === Float32 ? T(0.25) : T(1e-2)
        v1 = v0 .+ δ .* d
        Δv = v1 .- v0

        g0 = similar(v0)
        VM.entropy_gradient!(g0, v0, mlb)
        gd = similar(v0)
        gm = similar(v0)

        # Δv = 0 matches entropy_gradient! bit for bit
        for rule in (GonzalezGradient(), AVFGradient(5))
            VM.discrete_gradient!(gd, v0, copy(v0), mlb, rule)
            @test gd == g0
        end

        # Gonzalez discrete gradient satisfies S(v1) - S(v0) = dot(v1 - v0, ∇̄S)
        # to the rounding of the two entropies and of the dot product
        S0 = VM.entropy_value(v0, mlb)
        S1 = VM.entropy_value(v1, mlb)
        ΔS = S1 - S0
        rounding(g) = 16 * eps(T) * (abs(S0) + abs(S1) + dot(abs.(Δv), abs.(g)))
        VM.discrete_gradient!(gd, v0, v1, mlb, GonzalezGradient())
        VM.entropy_gradient!(gm, (v0 .+ v1) ./ 2, mlb)
        @test eltype(gd) === T
        tol_gonzalez = rounding(gd)
        @test abs(ΔS - dot(Δv, gd)) ≤ tol_gonzalez
        # Control: the midpoint gradient, without the Gonzalez correction, breaks the identity
        @test abs(ΔS - dot(Δv, gm)) > tol_gonzalez

        # AVF discrete gradient satisfies the identity to its quadrature error, estimated by
        # the difference to the 32-point rule, and allocates 0 bytes
        gr = similar(v0)
        VM.discrete_gradient!(gr, v0, v1, mlb, AVFGradient(32))
        VM.discrete_gradient!(gd, v0, v1, mlb, AVFGradient(5))
        @test eltype(gd) === T
        tol_avf = rounding(gd) + 2 * abs(dot(Δv, gd .- gr))
        @test abs(ΔS - dot(Δv, gd)) ≤ tol_avf
        # Control: the midpoint gradient, the one-point rule, misses the AVF bound
        @test abs(ΔS - dot(Δv, gm)) > tol_avf
        if Base.JLOptions().code_coverage == 0
            @test _alloc5(VM.discrete_gradient!, gd, v0, v1, mlb, AVFGradient(5)) == 0
        end
        @inferred VM.discrete_gradient!(gd, v0, v1, mlb, AVFGradient(5))

        # Cache buffer aliasing and silent narrowing into a narrower output buffer are refused
        vcache = mlb.cache[T].v
        gcache = mlb.cache[T].dS
        for rule in (GonzalezGradient(), AVFGradient(5))
            @test_throws r"^ArgumentError: discrete_gradient!: cache buffer `cache_v` must not alias input `v0`" VM.discrete_gradient!(
                gd, vcache, v1, mlb, rule)
            @test_throws r"^ArgumentError: discrete_gradient!: cache buffer `cache_v` must not alias input `v1`" VM.discrete_gradient!(
                gd, v0, vcache, mlb, rule)
        end
        @test_throws r"^ArgumentError: discrete_gradient!: cache buffer `cache_grad` must not alias input `v0`" VM.discrete_gradient!(
            gd, gcache, v1, mlb, AVFGradient(5))
        @test_throws r"^ArgumentError: discrete_gradient!: cache buffer `cache_grad` must not alias input `v1`" VM.discrete_gradient!(
            gd, v0, gcache, mlb, AVFGradient(5))
        if T === Float64
            gd32 = zeros(Float32, size(v0))
            for rule in (GonzalezGradient(), AVFGradient(5))
                @test_throws r"^ArgumentError: discrete_gradient!: output `∇̄S` of element type Float32 cannot hold Float64 values without narrowing" VM.discrete_gradient!(
                    gd32, v0, v1, mlb, rule)
            end
        end
    end
end

@testset "generic discrete_gradient_step! on 1D and 2D MetriplecticLenardBernstein" begin
    for T in (Float32, Float64),
        (make_m, dim) in ((mlb_dg_fixture_1d, 1), (mlb_dg_fixture_2d, 2)),
        bracket in (DoughertyBracket(), JeyakumarBracket()),
        rule in (GonzalezGradient(), AVFGradient(5))
        mlb = make_m(T; bracket, ν = T(0.7))
        v0 = copy(VM.state_array(mlb))
        w = weights(mlb)
        Δt = T(1e-3)
        abstol = T == Float32 ? T(2e-4) : T(1e-12)

        S_prev = VM.entropy_value(v0, mlb)
        P0 = dim == 1 ? dot(w, v0) : momentum(v0, w)
        E0 = dim == 1 ? dot(w, v0 .^ 2) / 2 : energy(v0, w)
        Pscale = dim == 1 ? sum(w .* abs.(v0)) :
                 sum(w .* vec(sqrt.(sum(abs2, v0; dims = 1))))
        Ebound = zero(T)

        for _ in 1:3
            vn = copy(VM.state_array(mlb))
            r = discrete_gradient_step!(mlb, Δt; abstol, gradient = rule)
            v1 = copy(VM.state_array(mlb))
            @test eltype(v1) === T
            @test r.residual isa T
            @test r.residual ≤ abstol
            @test 1 ≤ r.iterations ≤ 50
            @test v1 != vn

            S1 = VM.entropy_value(v1, mlb)
            @test S1 < S_prev
            if rule isa GonzalezGradient
                @test S1 ≤ S_prev + 64 * eps(T) * abs(S_prev)
                gd = similar(v1)
                VM.discrete_gradient!(gd, vn, v1, mlb, GonzalezGradient())
                Bg = similar(v1)
                VM.apply_bracket!(Bg, (vn .+ v1) ./ 2, gd, mlb)
                @test dot(gd, Bg) < zero(T)
                tol_diss = T == Float32 ?
                           abstol * sum(abs, gd) + 64 * eps(T) * abs(S_prev) :
                           T(1e-8) * abs(S1 - S_prev)
                @test abs((S1 - S_prev) - Δt * T(mlb.ν) * dot(gd, Bg)) ≤ tol_diss
            end
            fstep = (v1 .- vn) ./ Δt
            Ebound += if dim == 1
                Δt / 2 * abstol * sum(w .* abs.(fstep)) + 64 * eps(T) * E0
            else
                energy_bound(vn, v1, Δt, abstol, w)
            end
            S_prev = S1
        end

        vf = copy(VM.state_array(mlb))
        Pf = dim == 1 ? dot(w, vf) : momentum(vf, w)
        Ef = dim == 1 ? dot(w, vf .^ 2) / 2 : energy(vf, w)
        @test all(abs.(Pf .- P0) .≤ 3 * 64 * eps(T) * Pscale)
        @test abs(Ef - E0) ≤ Ebound
    end
end

@testset "MetriplecticLenardBernstein discrete_gradient_step! rollback, failure, and allocations" begin
    # Out-of-domain accepted state rollback without mutating `model.distribution.particles.v`.
    # With `abstol = 1e10`, the first evaluation at `vn` (strictly inside the domain) is accepted
    # by the solver, while the fixed-point update `vn + Δt * f(vn)` at `Δt = 1.0` leaves the
    # domain so only the post-solve projection before write-back catches it.
    for T in (Float32, Float64),
        make_m in (mlb_dg_fixture_1d, mlb_dg_fixture_2d),
        rule in (AVFGradient(5), GonzalezGradient())
        mlb = make_m(T; bracket = DoughertyBracket(), ν = one(T))
        before = copy(mlb.distribution.particles.v)
        @test throws_with(
            () -> discrete_gradient_step!(mlb, one(T); abstol = T(1e10), gradient = rule),
            DomainError, "domain")
        @test eltype(mlb.distribution.particles.v) === T
        @test mlb.distribution.particles.v == before
    end

    # Non-convergence throws without mutating particles: the default two-member Fallback makes
    # 2 evaluations at max_iters = 1, and single-member Picard makes 2 evaluations at max_iters = 2.
    for T in (Float32, Float64), make_m in (mlb_dg_fixture_1d, mlb_dg_fixture_2d)

        mlb = make_m(T; bracket = JeyakumarBracket())
        before = copy(mlb.distribution.particles.v)
        tight = T == Float32 ? T(1e-7) : T(1e-15)
        @test throws_with(
            () -> discrete_gradient_step!(mlb, T(1e-3); abstol = tight, max_iters = 1),
            ErrorException, "did not converge in 2 evaluations")
        @test eltype(mlb.distribution.particles.v) === T
        @test mlb.distribution.particles.v == before
        @test throws_with(
            () -> discrete_gradient_step!(mlb, T(1e-3); abstol = tight, max_iters = 2,
                method = GeometricSolvers.Picard()),
            ErrorException, "did not converge in 2 evaluations")
        @test mlb.distribution.particles.v == before
    end

    # Bad particle weights (≤ 0, NaN, Inf) and overflowing max_iters are refused before mutation
    for T in (Float32, Float64), bad_w in (zero(T), -one(T), T(NaN), T(Inf))

        mlb = mlb_dg_fixture_1d(T; bracket = DoughertyBracket())
        before = copy(mlb.distribution.particles.v)
        mlb.distribution.particles.w[1, 1] = bad_w
        @test_throws r"^ArgumentError: the weight of particle 1" discrete_gradient_step!(
            mlb, T(1e-3); abstol = T(1e-4))
        @test mlb.distribution.particles.v == before
    end
    let mlb = mlb_dg_fixture_1d(Float32)
        @test_throws r"^ArgumentError: max_iters exceeds typemax" discrete_gradient_step!(
            mlb, 1.0f-3; abstol = 1.0f-4, max_iters = Int128(typemax(Int)) + 1)
    end

    # Unsupported non-metriplectic models are refused before any work
    mlb1 = mlb_dg_fixture_1d(Float64)
    lb = LenardBernstein(mlb1.distribution, mlb1.entropy)
    @test throws_with(
        () -> discrete_gradient_step!(lb, 1e-3; abstol = 1e-12),
        ArgumentError, "does not support discrete gradient")

    # Preallocated solver reuse and ≤ 1 KiB allocations with AVFGradient(5) in Float32 & Float64
    for T in (Float32, Float64), make_m in (mlb_dg_fixture_1d, mlb_dg_fixture_2d)

        mlb = make_m(T; bracket = DoughertyBracket(), ν = T(0.7))
        Δt = T(1e-3)
        abstol = T == Float32 ? T(2e-4) : T(1e-12)
        rule = AVFGradient(5)
        bytes = dg_step_bytes(mlb, Δt, abstol, rule, VM._LANDAU_DEFAULT_METHOD)
        if Base.JLOptions().code_coverage == 0
            @test bytes ≤ 1024
        end
        custom_bytes = dg_step_bytes(mlb, Δt, abstol, rule, GeometricSolvers.Picard())
        @test custom_bytes > 1024
    end
end

# The Gonzalez gradient through the public `discrete_gradient!` in every residual of a step: a
# step with this rule evaluates S_h at vⁿ and at the iterate in each residual, the reference of
# the step that takes S_h(vⁿ) once.
struct PublicGonzalez <: GeometricIntegrators.AbstractDiscreteGradient end
function GeometricIntegrators.discrete_gradient!(∇̄S::AbstractArray, v0::AbstractArray,
        v1::AbstractArray, model::VM.CollisionOperator, ::PublicGonzalez)
    return VM.discrete_gradient!(∇̄S, v0, v1, model, GonzalezGradient())
end

# A step size and a tolerance at which a step of the fixture evaluates its residual at least 3
# times: 4 times in `Float32` and more in `Float64`.
dg_step_parameters(::Type{Float32}) = (8.0f-3, 1.0f-5)
dg_step_parameters(::Type{Float64}) = (2e-3, 1e-12)

@testset "a Gonzalez step equals the step that evaluates S_h(vⁿ) in every residual, $T" for T in (
    Float32, Float64)
    Δt, abstol = dg_step_parameters(T)
    model = fixture(T)
    ref = fixture(T)
    vn = copy(model.distribution.particles.v)
    for _ in 1:3
        r = discrete_gradient_step!(model, Δt; abstol, gradient = GonzalezGradient())
        rr = discrete_gradient_step!(ref, Δt; abstol, gradient = PublicGonzalez())
        @test r.iterations ≥ 3
        @test r == rr
        @test model.distribution.particles.v == ref.distribution.particles.v
    end
    @test eltype(model.distribution.particles.v) === T
    @test model.distribution.particles.v != vn

    # the same through the step of the `CollisionIntegrator`
    model = fixture(T)
    ref = fixture(T)
    int = CollisionIntegrator(model, Δt; scheme = DiscreteGradientScheme(), abstol)
    int_ref = CollisionIntegrator(
        ref, Δt; scheme = DiscreteGradientScheme(PublicGonzalez()), abstol)
    for _ in 1:3
        @test step!(int) == step!(int_ref)
        @test model.distribution.particles.v == ref.distribution.particles.v
    end
    @test model.distribution.particles.v != vn
end

# A pure B-spline 1D `MetriplecticLenardBernstein` on cubic splines of 16 cells of [-5, 5], with
# the projection of a shifted Gaussian plus 0.01; with `zero_block`, the first four coefficients
# are zero, so that f_s is zero at the first quadrature nodes.
function spline_mlb_1d(::Type{T}; zero_block = false) where {T}
    basis = BSplineBasis(UniformMesh(16, T(-5) .. T(5)), 3, Free())
    sd = SplineDistribution(1, 1, basis, SplineQuadrature(basis), zeros(T, nbasis(basis)))
    project_function(v -> exp(-(v[1] - 0.3)^2 / 1.2) / sqrt(1.2π) + 0.01, sd)
    zero_block && (sd.coefficients[1:4] .= 0)
    return MetriplecticLenardBernstein(sd, CollisionEntropy(sd); ν = T(0.8))
end

@testset "a Newton step of a pure B-spline model with the Gonzalez gradient, $T" for T in (
    Float32, Float64)
    Δt = T(0.15)
    abstol = T == Float32 ? T(1e-5) : T(1e-12)
    model = spline_mlb_1d(T)
    ref = spline_mlb_1d(T)
    f0 = copy(model.distribution.coefficients)
    r = discrete_gradient_step!(model, Δt; abstol, gradient = GonzalezGradient())
    rr = discrete_gradient_step!(ref, Δt; abstol, gradient = PublicGonzalez())
    @test r == rr
    @test r.residual ≤ abstol
    @test eltype(model.distribution.coefficients) === T
    @test model.distribution.coefficients != f0
    @test model.distribution.coefficients == ref.distribution.coefficients

    # f_s zero at a node: the same `DomainError` as the reference, and the state untouched
    model = spline_mlb_1d(T; zero_block = true)
    ref = spline_mlb_1d(T; zero_block = true)
    f0 = copy(model.distribution.coefficients)
    err(m, g) =
        try
            discrete_gradient_step!(m, Δt; abstol, gradient = g)
            nothing
        catch e
            e
        end
    e = err(model, GonzalezGradient())
    @test e isa DomainError
    @test sprint(showerror, e) == sprint(showerror, err(ref, PublicGonzalez()))
    @test occursin("the projected distribution is zero or not finite", sprint(showerror, e))
    @test model.distribution.coefficients == f0
end

# The minimum bytes of five warm calls of `f` of two arguments, through `min_allocated`.
alloc2(f::F, a::A, b::B) where {F, A, B} = min_allocated(f, a, b)
call_entropy(sd) = CollisionEntropy(sd)()
copy_first_2(a, b) = copy(a)

@testset "the entropy of a particle model allocates nothing, $T" for T in (Float32, Float64)
    @test alloc2(copy_first_2, zeros(T, 8), 0) > 0
    @test _alloc_energy(copy, zeros(T, 8)) > 0
    pw = fixture(T)
    v = copy(pw.distribution.particles.v)
    S = VM.entropy_value(v, pw)
    @test S isa T
    @test S == Sh(v, pw)
    sd = pw.cache[T].sdist
    v1 = v .+ T.(1e-3 .* randn(StableRNG(12), size(v)...))
    g = similar(v)
    if Base.JLOptions().code_coverage == 0
        @test alloc2(VM.entropy_value, v, pw) == 0
        @test _alloc_energy(call_entropy, sd) < 1024
        @test _alloc5(VM.discrete_gradient!, g, v, v1, pw, GonzalezGradient()) == 0
    end
    for make_m in (mlb_dg_fixture_1d, mlb_dg_fixture_2d)
        mlb = make_m(T)
        vm = copy(VM.state_array(mlb))
        vm1 = vm .+ T.(1e-3 .* randn(StableRNG(13), size(vm)...))
        gm = similar(vm)
        @test VM.entropy_value(vm, mlb) isa T
        if Base.JLOptions().code_coverage == 0
            @test alloc2(VM.entropy_value, vm, mlb) == 0
            @test _alloc_energy(call_entropy, mlb.cache[T].sdist) < 1024
            @test _alloc5(VM.discrete_gradient!, gm, vm, vm1, mlb, GonzalezGradient()) == 0
        end
    end
end

# A `Float32` state on a `Float64` model: the cache of the state's type holds `Float32` buffers
# on the model's `Float64` basis and nodes, and the entropy of its projection is the entropy of
# the cache's spline distribution, in `Float64` as the point evaluation gives it.
@testset "the entropy of a Float32 state on a Float64 particle model" begin
    for model in (fixture(Float64), mlb_dg_fixture_1d(Float64), mlb_dg_fixture_2d(Float64))
        v = Float32.(VM.state_array(model))
        S = VM.entropy_value(v, model)
        @test eltype(model.cache[Float32].sdist) === Float32
        @test S === CollisionEntropy(model.cache[Float32].sdist)()
        @test S isa Float64
    end
end

# The same state on the 1D particle model: `compute_J!` samples the spline with the `Float32`
# buffers of the cache at each `Float64` node rounded to `Float32`. The reference is that loop,
# written here, followed by the projection of `compute_J!`; a node left unrounded moves the
# samples by round-off at some nodes.
@testset "compute_J! of a Float32 state on a Float64 particle model rounds each node" begin
    model = mlb_dg_fixture_1d(Float64)
    v = Float32.(VM.state_array(model))
    ∇S = similar(v)
    VM.entropy_gradient!(∇S, v, model)
    cache = model.cache[Float32]
    sdist = cache.sdist
    b = sdist.basis
    c = sdist.coefficients
    q = sdist.quadrature
    x = quadrature_nodes(q)
    w = quadrature_weights(q)
    @test eltype(x) === Float64
    @test eltype(c) === Float32

    buf = similar(cache.values)
    g = similar(cache.g)
    for r in eachindex(x, w)
        j₀ = evaluate_all!(buf, b, Float32(x[r]), 0)
        f = zero(Float32)
        for t in eachindex(buf)
            j = basis_index(b, j₀ + t - 1)
            1 ≤ j ≤ nbasis(b) || continue
            f += buf[t] * c[j]
        end
        g[r] = Float32(w[r]) * (one(f) + log(abs(f)))
    end
    rhs = mul!(similar(cache.rhs), basis_values(q, 0), g)
    J_ref = mass_solve!(similar(cache.J), mass_operator(sdist), rhs)

    J = similar(cache.J)
    VM.compute_J!(J, sdist, cache)
    @test eltype(J) === Float32
    @test cache.g == g
    @test J == J_ref
    @test cache.J == J_ref
end

# A collision model, a `PairwiseLandau` or a pure B-spline model, that counts its evaluations of
# S_h, those at a state equal to `vn`, and those at a state of another element type (the dual
# numbers of a Newton Jacobian); `catch_de` selects the branch of the residual that catches a
# `DomainError`.
struct CountingModel{MT, DT, CT, D, ST, VT} <: VM.CollisionOperator
    inner::MT
    distribution::DT
    cache::CT
    ν::D
    solver::ST
    vn::VT
    catch_de::Bool
    evals::Base.RefValue{Int}
    at_vn::Base.RefValue{Int}
    other_type::Base.RefValue{Int}
end
function CountingModel(inner; catch_de = false)
    vn = Float64.(VM.state_array(inner))
    return CountingModel(inner, inner.distribution, inner.cache, inner.ν, inner.solver, vn,
        catch_de, Ref(0), Ref(0), Ref(0))
end
function VM.entropy_value(v::AbstractArray, m::CountingModel)
    m.evals[] += 1
    v == m.vn && (m.at_vn[] += 1)
    eltype(v) === eltype(VM.state_array(m.inner)) || (m.other_type[] += 1)
    return VM.entropy_value(v, m.inner)
end
VM._catch_trial_domain_error(m::CountingModel) = m.catch_de
VM._apply_dg_rhs!(f, v, ∇̄S, ν, m::CountingModel) = VM._apply_dg_rhs!(f, v, ∇̄S, ν, m.inner)
function VM.entropy_gradient!(∇S::AbstractArray, v::AbstractArray, m::CountingModel)
    VM.entropy_gradient!(∇S, v, m.inner)
end
function VM.apply_bracket!(y::AbstractArray, v::AbstractArray, x::AbstractArray,
        m::CountingModel)
    VM.apply_bracket!(y, v, x, m.inner)
end
VM._supports_discrete_gradient(::CountingModel) = true
VM._check_dg_size(name, a, m::CountingModel) = VM._check_dg_size(name, a, m.inner)
VM._dg_node_buffer(m::CountingModel, ::Type{T}) where {T} = VM._dg_node_buffer(m.inner, T)
VM._dg_grad_buffer(m::CountingModel, ::Type{T}) where {T} = VM._dg_grad_buffer(m.inner, T)
VM._dg_cache(m::CountingModel, ::Type{T}) where {T} = VM._dg_cache(m.inner, T)
VM._model_dg_solver(m::CountingModel) = VM._model_dg_solver(m.inner)
VM._check_step_model(m::CountingModel) = VM._check_step_model(m.inner)
function VM._validate_accepted_state!(v::AbstractArray, m::CountingModel)
    VM._validate_accepted_state!(v, m.inner)
end

@testset "a Gonzalez step evaluates S_h at vⁿ at most once, $T" for T in (Float32, Float64)
    Δt, abstol = dg_step_parameters(T)

    # the public gradient: none at v1 == v0, two otherwise
    cm = CountingModel(fixture(T))
    v0 = copy(cm.distribution.particles.v)
    g = similar(v0)
    VM.discrete_gradient!(g, v0, copy(v0), cm, GonzalezGradient())
    @test cm.evals[] == 0
    v1 = v0 .+ T.(1e-3 .* randn(StableRNG(11), 2, size(v0, 2)))
    VM.discrete_gradient!(g, v0, v1, cm, GonzalezGradient())
    @test cm.evals[] == 2
    @test cm.at_vn[] == 1

    # a step: the counted model takes the step of the model it wraps
    cm = CountingModel(fixture(T))
    ref = fixture(T)
    r = discrete_gradient_step!(cm, Δt; abstol, gradient = GonzalezGradient())
    @test r == discrete_gradient_step!(ref, Δt; abstol, gradient = GonzalezGradient())
    @test cm.distribution.particles.v == ref.distribution.particles.v
    k = r.iterations
    @test k ≥ 3
    @test cm.at_vn[] ≤ 1
    @test cm.evals[] ≤ k + 1

    # the control: the rule that evaluates S_h(vⁿ) in every residual exceeds both bounds
    cm = CountingModel(fixture(T))
    r = discrete_gradient_step!(cm, Δt; abstol, gradient = PublicGonzalez())
    @test cm.at_vn[] > 1
    @test cm.evals[] > r.iterations + 1
end

@testset "a Gonzalez step that catches a DomainError evaluates S_h at vⁿ at most once, $T" for T in (
    Float32, Float64)
    Δt, abstol = dg_step_parameters(T)
    cm = CountingModel(fixture(T); catch_de = true)
    @test VM._catch_trial_domain_error(cm)
    ref = fixture(T)
    r = discrete_gradient_step!(cm, Δt; abstol, gradient = GonzalezGradient())
    @test r == discrete_gradient_step!(ref, Δt; abstol, gradient = GonzalezGradient())
    @test cm.distribution.particles.v == ref.distribution.particles.v
    @test eltype(cm.distribution.particles.v) === T
    k = r.iterations
    @test k ≥ 3
    @test cm.at_vn[] ≤ 1
    @test cm.evals[] ≤ k + 1

    # the control: the rule that evaluates S_h(vⁿ) in every residual
    cm = CountingModel(fixture(T); catch_de = true)
    discrete_gradient_step!(cm, Δt; abstol, gradient = PublicGonzalez())
    @test cm.at_vn[] > 1
end

# The residuals of a Newton step evaluate S_h at the primal iterates and, for the Jacobian, at
# dual numbers: `other_type` counts the second, which reach the dual branch of the residual.
@testset "a Newton step of a pure B-spline model evaluates S_h at vⁿ at most once, $T, catch_de = $catch_de" for T in (
        Float32, Float64),
    catch_de in (true, false)

    Δt = T(0.15)
    abstol = T == Float32 ? T(1e-5) : T(1e-12)
    cm = CountingModel(spline_mlb_1d(T); catch_de)
    @test VM._catch_trial_domain_error(cm) == catch_de
    ref = spline_mlb_1d(T)
    f0 = copy(ref.distribution.coefficients)
    r = discrete_gradient_step!(cm, Δt; abstol, gradient = GonzalezGradient())
    @test r == discrete_gradient_step!(ref, Δt; abstol, gradient = GonzalezGradient())
    @test cm.distribution.coefficients == ref.distribution.coefficients
    @test eltype(cm.distribution.coefficients) === T
    @test cm.distribution.coefficients != f0
    @test cm.other_type[] ≥ 1
    @test cm.at_vn[] ≤ 1
    @test cm.evals[] - cm.other_type[] ≤ r.iterations + 1

    # the control: the rule that evaluates S_h(vⁿ) in every residual, the dual ones included
    cm = CountingModel(spline_mlb_1d(T); catch_de)
    discrete_gradient_step!(cm, Δt; abstol, gradient = PublicGonzalez())
    @test cm.at_vn[] > cm.other_type[] ≥ 1
end

# A `PairwiseLandau` whose S_h is evaluated in `Float64` whatever the element type of the state.
struct WideEntropyModel{MT, DT, CT, D, ST} <: VM.CollisionOperator
    inner::MT
    distribution::DT
    cache::CT
    ν::D
    solver::ST
end
function WideEntropyModel(inner)
    WideEntropyModel(inner, inner.distribution, inner.cache, inner.ν, inner.solver)
end
function VM.entropy_value(v::AbstractArray, m::WideEntropyModel)
    VM.entropy_value(Float64.(v), m.inner)
end
function VM.entropy_gradient!(∇S::AbstractArray, v::AbstractArray, m::WideEntropyModel)
    VM.entropy_gradient!(∇S, v, m.inner)
end
function VM.apply_bracket!(y::AbstractArray, v::AbstractArray, x::AbstractArray,
        m::WideEntropyModel)
    VM.apply_bracket!(y, v, x, m.inner)
end
VM._supports_discrete_gradient(::WideEntropyModel) = true
VM._check_dg_size(name, a, m::WideEntropyModel) = VM._check_dg_size(name, a, m.inner)
function VM._dg_node_buffer(m::WideEntropyModel, ::Type{T}) where {T}
    VM._dg_node_buffer(m.inner, T)
end
function VM._dg_grad_buffer(m::WideEntropyModel, ::Type{T}) where {T}
    VM._dg_grad_buffer(m.inner, T)
end
VM._dg_cache(m::WideEntropyModel, ::Type{T}) where {T} = VM._dg_cache(m.inner, T)
VM._model_dg_solver(m::WideEntropyModel) = VM._model_dg_solver(m.inner)
VM._check_step_model(m::WideEntropyModel) = VM._check_step_model(m.inner)
function VM._validate_accepted_state!(v::AbstractArray, m::WideEntropyModel)
    VM._validate_accepted_state!(v, m.inner)
end

@testset "a Gonzalez step keeps S_h(vⁿ) in the type of the entropy, $T" for T in (
    Float32, Float64)
    Δt, abstol = dg_step_parameters(T)
    a = WideEntropyModel(fixture(T))
    b = WideEntropyModel(fixture(T))
    v = copy(a.distribution.particles.v)
    @test VM.entropy_value(v, a) isa Float64
    for _ in 1:3
        r = discrete_gradient_step!(a, Δt; abstol, gradient = GonzalezGradient())
        @test r == discrete_gradient_step!(b, Δt; abstol, gradient = PublicGonzalez())
        @test a.distribution.particles.v == b.distribution.particles.v
    end
    @test eltype(a.distribution.particles.v) === T
    @test a.distribution.particles.v != v

    # the holder of S_h(vⁿ): one for the Gonzalez gradient only
    pw = fixture(T)
    @test VM._entropy_at_start_ref(GonzalezGradient(), v, pw) isa Ref{Union{Nothing, T}}
    @test VM._entropy_at_start_ref(AVFGradient(5), v, pw) === nothing
    @test VM._entropy_at_start_ref(MeanValueGradient(5), v, pw) === nothing
end

function spline_mlb_2d(::Type{T}) where {T}
    axis = BSplineBasis(UniformMesh(4, T(-3) .. T(3)), 2, Free())
    B = TensorProductBasis((axis, axis))
    sd = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    project_function(
        v -> T(exp(-((v[1] - 0.2)^2 + (v[2] + 0.15)^2) / 1.4) / (1.4 * π) + 0.02), sd)
    return MetriplecticLenardBernstein(sd, CollisionEntropy(sd); ν = T(0.8))
end

function spline_landau_2d(::Type{T}) where {T}
    axis = BSplineBasis(UniformMesh(4, T(-3) .. T(3)), 2, Free())
    B = TensorProductBasis((axis, axis))
    sd = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    project_function(
        v -> T(exp(-((v[1] - 0.2)^2 + (v[2] + 0.15)^2) / 1.4) / (1.4 * π) + 0.02), sd)
    return Landau(sd, CollisionEntropy(sd); γ = 0, ν = T(0.8))
end

@testset "pre-delegation empty, non-finite, and cache aliasing guards, $T" for T in (
    Float32, Float64)
    # Empty state (same and mixed element types) raises model DomainError instead of returning untouched
    empty_pw = build(zeros(T, 2, 0), zeros(T, 0))
    empty_g = zeros(T, 2, 0)
    for rule in (GonzalezGradient(), AVFGradient(3), MeanValueGradient(2))
        @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" GeometricIntegrators.discrete_gradient!(
            empty_g, zeros(T, 2, 0), zeros(T, 2, 0), empty_pw, rule)
        if T === Float64
            @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" GeometricIntegrators.discrete_gradient!(
                empty_g, zeros(Float64, 2, 0), zeros(Float32, 2, 0), empty_pw, rule)
        end
    end

    # Narrowing check compares against float(promote_type(T0, T1)) so Int inputs refuse Int/Float32 outputs
    if T === Float64
        smlb_int = spline_mlb_1d(Float64)
        f0_int = round.(Int, 100 .* smlb_int.distribution.coefficients)
        f1_int = f0_int .+ 1
        @test_throws r"^ArgumentError: discrete_gradient!: output `∇̄S` of element type Int64 cannot hold Float64 values without narrowing$" GeometricIntegrators.discrete_gradient!(
            similar(f0_int), f0_int, f1_int, smlb_int, GonzalezGradient())
        @test_throws r"^ArgumentError: discrete_gradient!: output `∇̄S` of element type Float32 cannot hold Float64 values without narrowing$" GeometricIntegrators.discrete_gradient!(
            zeros(Float32, size(f0_int)), f0_int, f1_int, smlb_int, AVFGradient(3))
    end

    # Non-finite primal entries and cache aliasing across every cache type (PairwiseLandau,
    # ParticleMLB 1D/2D, SplineMLB 1D/2D, SplineLandau 2D)
    cache_models = (
        (fixture(T), r"^DomainError with .*:\n1 of \d+ particles left the velocity domain"),
        (mlb_dg_fixture_1d(T),
            r"^DomainError with .*:\n1 of \d+ particles left the velocity domain"),
        (mlb_dg_fixture_2d(T),
            r"^DomainError with .*:\n1 of \d+ particles left the velocity domain"),
        (spline_mlb_1d(T),
            r"^DomainError with NaN:\nentropy_gradient!: spline coefficient array contains non-finite entries$"),
        (spline_mlb_2d(T),
            r"^DomainError with NaN:\nentropy_gradient!: spline coefficient array contains non-finite entries$"),
        (spline_landau_2d(T),
            r"^DomainError with NaN:\nentropy_gradient!: spline coefficient array contains non-finite entries$")
    )
    for (idx_m, (model, err_pat)) in enumerate(cache_models)
        u0 = copy(VM.state_array(model))
        u1 = u0 .+ T(1e-3) .* T.(randn(StableRNG(30 + idx_m), size(u0)...))
        g_out = similar(u0)
        for bad in (T(NaN), T(Inf), -T(Inf))
            u0_bad = copy(u0)
            u0_bad[firstindex(u0_bad) + 1] = bad
            u1_bad = copy(u1)
            u1_bad[firstindex(u1_bad) + 2] = bad
            for rule in (GonzalezGradient(), AVFGradient(3))
                @test_throws err_pat GeometricIntegrators.discrete_gradient!(
                    g_out, u0_bad, u1, model, rule)
                @test_throws err_pat GeometricIntegrators.discrete_gradient!(
                    g_out, u0, u1_bad, model, rule)
            end
        end

        vbuf = VM._dg_node_buffer(model, T)
        gbuf = VM._dg_grad_buffer(model, T)
        @test_throws r"^ArgumentError: discrete_gradient!: output `∇̄S` must not alias input `cache_v`$" GeometricIntegrators.discrete_gradient!(
            vbuf, u0, u1, model, GonzalezGradient())
        @test_throws r"^ArgumentError: discrete_gradient!: output `∇̄S` must not alias input `cache_grad`$" GeometricIntegrators.discrete_gradient!(
            gbuf, u0, u1, model, AVFGradient(3))
        @test_throws r"^ArgumentError: discrete_gradient!: cache buffer `cache_v` must not alias input `v0`$" GeometricIntegrators.discrete_gradient!(
            g_out, vbuf, u1, model, GonzalezGradient())
        @test_throws r"^ArgumentError: discrete_gradient!: cache buffer `cache_v` must not alias input `v1`$" GeometricIntegrators.discrete_gradient!(
            g_out, u0, vbuf, model, GonzalezGradient())
        @test_throws r"^ArgumentError: discrete_gradient!: cache buffer `cache_grad` must not alias input `v0`$" GeometricIntegrators.discrete_gradient!(
            g_out, gbuf, u1, model, AVFGradient(3))
        @test_throws r"^ArgumentError: discrete_gradient!: cache buffer `cache_grad` must not alias input `v1`$" GeometricIntegrators.discrete_gradient!(
            g_out, u0, gbuf, model, AVFGradient(3))
    end
end

@testset "MeanValueGradient zero S_h evaluations, GonzalezGradient(M), spline zero-alloc and ForwardDiff.Dual, $T" for T in (
    Float32, Float64)
    # MeanValueGradient / AVFGradient evaluates S_h zero times
    cm = CountingModel(fixture(T))
    Δt, abstol = dg_step_parameters(T)
    r = discrete_gradient_step!(cm, Δt; abstol, gradient = MeanValueGradient(5))
    @test r.residual ≤ abstol
    @test cm.evals[] == 0

    # GonzalezGradient(M) with non-identity SPD diagonal metric satisfies chain rule and differs from Euclidean
    smlb = spline_mlb_1d(T)
    f0 = copy(smlb.distribution.coefficients)
    n = length(f0)
    f1 = f0 .+ T(1e-2) .* T.(randn(StableRNG(37), n))
    M = Diagonal(T[one(T) + T(0.3) * i for i in 1:n]) |> Matrix
    rule_M = GonzalezGradient(M)
    g_euc = similar(f0)
    g_M = similar(f0)
    GeometricIntegrators.discrete_gradient!(g_euc, f0, f1, smlb, GonzalezGradient())
    GeometricIntegrators.discrete_gradient!(g_M, f0, f1, smlb, rule_M)
    ΔS = VM.entropy_value(f1, smlb) - VM.entropy_value(f0, smlb)
    @test eltype(g_M) === T
    @test abs(ΔS - dot(f1 .- f0, g_M)) ≤
          64 * eps(T) * (abs(ΔS) + dot(abs.(f1 .- f0), abs.(g_M)))
    @test !isapprox(g_M, g_euc; rtol = T(1e-4))

    # Zero-allocation warm discrete_gradient! and @inferred across SplineMLB 1D/2D,
    # SplineLandau 2D, and GonzalezGradient(M) on PairwiseLandau, with local positive control
    smlb2 = spline_mlb_2d(T)
    f0_2 = copy(smlb2.distribution.coefficients)
    f1_2 = f0_2 .+ T(1e-3) .* T.(randn(StableRNG(38), size(f0_2)...))
    g_2 = similar(f0_2)

    slan2 = spline_landau_2d(T)
    f0_l = copy(slan2.distribution.coefficients)
    f1_l = f0_l .+ T(1e-3) .* T.(randn(StableRNG(39), size(f0_l)...))
    g_l = similar(f0_l)

    pw_m = fixture(T)
    v0_pw = copy(pw_m.distribution.particles.v)
    v1_pw = v0_pw .+ T(1e-3) .* T.(randn(StableRNG(40), size(v0_pw)...))
    g_pw = similar(v0_pw)
    M_pw = Diagonal(T[one(T) + T(0.1) * (i % 7) for i in 1:length(v0_pw)]) |> Matrix
    rule_M_pw = GonzalezGradient(M_pw)

    if Base.JLOptions().code_coverage == 0
        @test _alloc5(copy_first_5, g_M, f0, f1, smlb, AVFGradient(5)) > 0
        for rule in (GonzalezGradient(), rule_M, AVFGradient(5), MeanValueGradient(3))
            @test _alloc5(
                GeometricIntegrators.discrete_gradient!, g_M, f0, f1, smlb, rule) == 0
        end
        for rule in (GonzalezGradient(), AVFGradient(5), MeanValueGradient(3))
            @test _alloc5(
                GeometricIntegrators.discrete_gradient!, g_2, f0_2, f1_2, smlb2, rule) == 0
            @test _alloc5(
                GeometricIntegrators.discrete_gradient!, g_l, f0_l, f1_l, slan2, rule) == 0
        end
        @test _alloc5(
            GeometricIntegrators.discrete_gradient!, g_pw, v0_pw, v1_pw, pw_m, rule_M_pw) ==
              0
    end
    for rule in (GonzalezGradient(), rule_M, AVFGradient(5), MeanValueGradient(3))
        @inferred GeometricIntegrators.discrete_gradient!(g_M, f0, f1, smlb, rule)
    end
    for rule in (GonzalezGradient(), AVFGradient(5), MeanValueGradient(3))
        @inferred GeometricIntegrators.discrete_gradient!(g_2, f0_2, f1_2, smlb2, rule)
        @inferred GeometricIntegrators.discrete_gradient!(g_l, f0_l, f1_l, slan2, rule)
    end
    @inferred GeometricIntegrators.discrete_gradient!(g_pw, v0_pw, v1_pw, pw_m, rule_M_pw)

    # ForwardDiff.Dual Jacobian accuracy at x != f0 (vs central finite differences) and at
    # x == f0 (vs 0.5 * ∇²S_h(f0)), joint (v0, v1) Jacobian, primal cache immutability,
    # and coincident primal Dual evaluation with lazy S0.
    H_f0 = ForwardDiff.jacobian(f0) do x
        out = similar(x)
        VM.entropy_gradient!(out, x, smlb)
        return out
    end
    g0_ref = similar(f0)
    VM.entropy_gradient!(g0_ref, f0, smlb)
    f1_pos = f0 .* (one(T) .+ T(0.05) .* T.(randn(StableRNG(41), n)))
    h_rel = cbrt(eps(T))
    fd_rtol = T(4) / minimum(abs, f0) * (h_rel^2 + eps(T) / h_rel)
    for rule in (GonzalezGradient(), AVFGradient(5))
        saved_buf1 = copy(smlb.cache[T].dg_cache.buf1)
        saved_buf2 = copy(smlb.cache[T].dg_cache.buf2)
        J = ForwardDiff.jacobian(f1_pos) do x
            out = similar(x)
            GeometricIntegrators.discrete_gradient!(out, f0, x, smlb, rule)
            return out
        end
        J_coinc = ForwardDiff.jacobian(f0) do x
            out = similar(x)
            GeometricIntegrators.discrete_gradient!(out, f0, x, smlb, rule)
            return out
        end
        J_joint = ForwardDiff.jacobian(vcat(f0, f0)) do xy
            out = similar(xy, n)
            GeometricIntegrators.discrete_gradient!(
                out, @view(xy[1:n]), @view(xy[(n + 1):(2n)]), smlb, rule)
            return out
        end
        @test smlb.cache[T].dg_cache.buf1 == saved_buf1
        @test smlb.cache[T].dg_cache.buf2 == saved_buf2

        J_fd = Matrix{T}(undef, n, n)
        gp = similar(f0)
        gm = similar(f0)
        xp = copy(f1_pos)
        xm = copy(f1_pos)
        for j in 1:n
            hj = h_rel * abs(f1_pos[j])
            xp[j] = f1_pos[j] + hj
            xm[j] = f1_pos[j] - hj
            GeometricIntegrators.discrete_gradient!(gp, f0, xp, smlb, rule)
            GeometricIntegrators.discrete_gradient!(gm, f0, xm, smlb, rule)
            J_fd[:, j] .= (gp .- gm) ./ (T(2) * hj)
            xp[j] = f1_pos[j]
            xm[j] = f1_pos[j]
        end
        @test size(J) == (n, n)
        @test all(isfinite, J)
        @test norm(J .- J_fd) ≤ fd_rtol * norm(J)
        @test isapprox(J_coinc, T(0.5) .* H_f0; rtol = 64 * eps(T))
        @test isapprox(J_joint[:, 1:n], T(0.5) .* H_f0; rtol = 64 * eps(T))
        @test isapprox(J_joint[:, (n + 1):(2n)], T(0.5) .* H_f0; rtol = 64 * eps(T))
    end
    cm_dual = CountingModel(spline_mlb_1d(T))
    f0_d = copy(VM.state_array(cm_dual))
    f1_d = ForwardDiff.Dual.(f0_d, one(T))
    gd_d = similar(f1_d)
    S0_ref = Ref{Union{Nothing, T}}(nothing)
    VM._dg_gradient!(gd_d, f0_d, f1_d, cm_dual, GonzalezGradient(), S0_ref)
    @test cm_dual.evals[] == 0
    @test S0_ref[] === nothing
    @test isapprox(ForwardDiff.value.(gd_d), g0_ref; rtol = 8 * eps(T))
    @test isapprox(ForwardDiff.partials.(gd_d, 1), T(0.5) .* (H_f0 * ones(T, n));
        rtol = 64 * eps(T))
end

@testset "CollisionGeometricIntegrator adapter parity and protocol, $T" for T in (
    Float32, Float64)
    Δt = T(1e-3)
    abstol = T == Float32 ? T(2e-4) : T(1e-12)
    nsteps = 5

    # 1. PairwiseLandau with GonzalezGradient and MeanValueGradient (including nsteps = 1)
    for rule in (GonzalezGradient(), MeanValueGradient(5))
        m_ref = fixture(T)
        m_ad = fixture(T)
        ci_ref = CollisionIntegrator(
            m_ref, Δt; scheme = DiscreteGradientScheme(rule), abstol)
        ci_ad = CollisionIntegrator(
            m_ad, Δt; scheme = DiscreteGradientScheme(rule), abstol)
        gi = CollisionGeometricIntegrator(ci_ad, nsteps)
        @test gi isa GeometricIntegrators.AbstractGeometricIntegrator

        states_ref = [copy(VM.state_array(m_ref))]
        for _ in 1:nsteps
            step!(ci_ref)
            push!(states_ref, copy(VM.state_array(m_ref)))
        end

        sol = GeometricIntegrators.integrate(gi)
        @test sol.retcode === GeometricSolutions.ReturnCode.Success
        @test sol.stats.naccept == nsteps
        for k in 0:nsteps
            @test eltype(sol.q[k]) === T
            @test sol.q[k] == states_ref[k + 1]
        end
        @test VM.state_array(m_ad) == VM.state_array(m_ref)
        @test VM.state_array(m_ad) != states_ref[1]

        # Reproducible on repeated integrate(gi) via reset!
        sol2 = GeometricIntegrators.integrate(gi)
        @test sol2.retcode === GeometricSolutions.ReturnCode.Success
        for k in 0:nsteps
            @test sol2.q[k] == sol.q[k]
        end
    end

    # Single-step nsteps = 1 and non-Int integer counts (Int32, UInt8)
    for ns in (1, Int32(2), UInt8(2))
        m_ref = fixture(T)
        m_ad = fixture(T)
        ci_ref = CollisionIntegrator(m_ref, Δt; abstol)
        gi = CollisionGeometricIntegrator(m_ad, Δt, ns; abstol)
        for _ in 1:Int(ns)
            step!(ci_ref)
        end
        sol = GeometricIntegrators.integrate(gi)
        @test sol.retcode === GeometricSolutions.ReturnCode.Success
        @test sol.stats.naccept == Int(ns)
        @test sol.q[end] == VM.state_array(m_ref)
    end

    # 2. 1D particle MetriplecticLenardBernstein with MidpointScheme (past Hermite startup step 4)
    for extrap in (true, false)
        m_ref = mlb_dg_fixture_1d(T)
        m_ad = mlb_dg_fixture_1d(T)
        ci_ref = CollisionIntegrator(
            m_ref, Δt; scheme = MidpointScheme(), abstol, extrapolate = extrap)
        gi = CollisionGeometricIntegrator(
            m_ad, Δt, nsteps; scheme = MidpointScheme(), abstol, extrapolate = extrap)
        states_ref = [copy(VM.state_array(m_ref))]
        for _ in 1:nsteps
            step!(ci_ref)
            push!(states_ref, copy(VM.state_array(m_ref)))
        end
        # Exercise explicit integrate! and verify reproducibility via reset!
        sol = GeometricSolutions.GeometricSolution(GeometricEquations.problem(gi))
        GeometricIntegrators.integrate!(sol, gi)
        @test sol.retcode === GeometricSolutions.ReturnCode.Success
        @test sol.stats.naccept == nsteps
        for k in 0:nsteps
            @test sol.q[k] == states_ref[k + 1]
        end
        @test gi.integrator.step_count == nsteps
        sol_repeat = GeometricIntegrators.integrate(gi)
        @test sol_repeat.retcode === GeometricSolutions.ReturnCode.Success
        @test gi.integrator.step_count == nsteps
        for k in 0:nsteps
            @test sol_repeat.q[k] == states_ref[k + 1]
        end
    end

    # 3. Already-stepped CollisionIntegrator preserves step_count, t, state_prev, and rhs_history
    #    (MidpointScheme with Hermite extrapolation and DiscreteGradientScheme)
    m_pre_ref = mlb_dg_fixture_1d(T)
    m_pre_ad = mlb_dg_fixture_1d(T)
    dt_pre = T(5e-3)
    ci_pre_ref = CollisionIntegrator(
        m_pre_ref, dt_pre; scheme = MidpointScheme(), abstol, extrapolate = true)
    ci_pre_ad = CollisionIntegrator(
        m_pre_ad, dt_pre; scheme = MidpointScheme(), abstol, extrapolate = true)
    for _ in 1:3
        step!(ci_pre_ref)
        step!(ci_pre_ad)
    end
    gi_pre = CollisionGeometricIntegrator(ci_pre_ad, 3)
    pre_states = [copy(VM.state_array(m_pre_ref))]
    for _ in 1:3
        step!(ci_pre_ref)
        push!(pre_states, copy(VM.state_array(m_pre_ref)))
    end
    sol_pre = GeometricIntegrators.integrate(gi_pre)
    @test sol_pre.retcode === GeometricSolutions.ReturnCode.Success
    @test ci_pre_ad.step_count == ci_pre_ref.step_count == 6
    @test isapprox(ci_pre_ad.t, ci_pre_ref.t; rtol = 8 * eps(T))
    for k in 0:3
        @test isapprox(sol_pre.q[k], pre_states[k + 1]; rtol = 8 * eps(T))
    end
    @test isapprox(VM.state_array(m_pre_ad), VM.state_array(m_pre_ref); rtol = 8 * eps(T))
    # Repeated integrate restores the step-3 snapshot (not zero) and matches sol_pre
    sol_pre2 = GeometricIntegrators.integrate(gi_pre)
    @test ci_pre_ad.step_count == 6
    for k in 0:3
        @test sol_pre2.q[k] == sol_pre.q[k]
    end

    m_sdg_ref = spline_mlb_1d(T)
    m_sdg_ad = spline_mlb_1d(T)
    dt_s = T(0.1)
    abstol_s = T == Float32 ? T(1e-5) : T(1e-12)
    ci_sdg_ref = CollisionIntegrator(m_sdg_ref, dt_s; abstol = abstol_s)
    ci_sdg_ad = CollisionIntegrator(m_sdg_ad, dt_s; abstol = abstol_s)
    for _ in 1:2
        step!(ci_sdg_ref)
        step!(ci_sdg_ad)
    end
    gi_sdg = CollisionGeometricIntegrator(ci_sdg_ad, 2)
    sdg_states = [copy(VM.state_array(m_sdg_ref))]
    for _ in 1:2
        step!(ci_sdg_ref)
        push!(sdg_states, copy(VM.state_array(m_sdg_ref)))
    end
    sol_sdg = GeometricIntegrators.integrate(gi_sdg)
    @test sol_sdg.retcode === GeometricSolutions.ReturnCode.Success
    @test ci_sdg_ad.step_count == ci_sdg_ref.step_count == 4
    for k in 0:2
        @test sol_sdg.q[k] == sdg_states[k + 1]
    end
    sol_sdg2 = GeometricIntegrators.integrate(gi_sdg)
    @test ci_sdg_ad.step_count == 4
    for k in 0:2
        @test sol_sdg2.q[k] == sol_sdg.q[k]
    end
    # Verify reset! restores non-default rhs_history_exp entries and t exactly
    ci_exp = CollisionIntegrator(spline_mlb_1d(T), dt_s; abstol = abstol_s)
    ci_exp.rhs_history_exp[1] = 5
    ci_exp.rhs_history_exp[2] = -4
    ci_exp.t = T(0.75)
    gi_exp = CollisionGeometricIntegrator(ci_exp, (T(0.2), T(0.3)))
    ci_exp.rhs_history_exp[1] = 0
    ci_exp.rhs_history_exp[2] = 0
    ci_exp.t = zero(T)
    GeometricBase.reset!(gi_exp)
    @test ci_exp.rhs_history_exp[1] == 5
    @test ci_exp.rhs_history_exp[2] == -4
    @test ci_exp.t == T(0.75)
    # Verify reset! restores the wrapped model state array directly
    q_exp_0 = copy(VM.state_array(ci_exp.model))
    VM.state_array(ci_exp.model) .+= T(0.01)
    GeometricBase.reset!(gi_exp)
    @test VM.state_array(ci_exp.model) == q_exp_0

    # 4. Pure B-spline 1D MLB via tspan = (0, 0.3) and (0.2, 0.3) with Δt = 0.1 and init/step!/solve!
    m_ref = spline_mlb_1d(T)
    m_ad = spline_mlb_1d(T)
    ci_ref = CollisionIntegrator(m_ref, dt_s; abstol = abstol_s)
    gi = CollisionGeometricIntegrator(m_ad, (zero(T), T(0.3)), dt_s; abstol = abstol_s)
    states_ref = [copy(VM.state_array(m_ref))]
    for _ in 1:3
        step!(ci_ref)
        push!(states_ref, copy(VM.state_array(m_ref)))
    end
    run = GeometricIntegrators.GeometricIntegratorsBase.init(gi)
    GeometricIntegrators.GeometricIntegratorsBase.step!(run)
    @test run.n == 1
    @test !run.done
    sol = GeometricIntegrators.GeometricIntegratorsBase.solve!(run)
    @test run.done
    @test sol.retcode === GeometricSolutions.ReturnCode.Success
    @test sol.stats.naccept == 3
    for k in 0:3
        @test sol.q[k] == states_ref[k + 1]
    end

    # Shifted 1-step span (0.2, 0.3) with Δt = 0.1 where 0.3 - 0.2 rounds 1 ulp below 0.1 in Float64
    m_shift_ref = spline_mlb_1d(T)
    m_shift_ad = spline_mlb_1d(T)
    step!(CollisionIntegrator(m_shift_ref, dt_s; abstol = abstol_s))
    gi_shift = CollisionGeometricIntegrator(
        m_shift_ad, (T(0.2), T(0.3)), dt_s; abstol = abstol_s)
    sol_shift = GeometricIntegrators.integrate(gi_shift)
    @test sol_shift.stats.naccept == 1
    @test sol_shift.q[end] == VM.state_array(m_shift_ref)

    # 5. Pure B-spline 2D Landau parity through CollisionGeometricIntegrator
    m_l2_ref = spline_landau_2d(T)
    m_l2_ad = spline_landau_2d(T)
    dt_l2 = T(1e-2)
    abstol_l2 = T == Float32 ? T(1e-4) : T(1e-11)
    ci_l2_ref = CollisionIntegrator(m_l2_ref, dt_l2; abstol = abstol_l2)
    gi_l2 = CollisionGeometricIntegrator(m_l2_ad, dt_l2, 2; abstol = abstol_l2)
    l2_states = [copy(VM.state_array(m_l2_ref))]
    for _ in 1:2
        step!(ci_l2_ref)
        push!(l2_states, copy(VM.state_array(m_l2_ref)))
    end
    sol_l2 = GeometricIntegrators.integrate(gi_l2)
    @test sol_l2.retcode === GeometricSolutions.ReturnCode.Success
    @test sol_l2.stats.naccept == 2
    for k in 0:2
        @test eltype(sol_l2.q[k]) === T
        @test sol_l2.q[k] == l2_states[k + 1]
    end
    @test VM.state_array(m_l2_ad) != l2_states[1]

    # 6. Constructor argument guards (anchored to each guard's distinguishing phrase) and safeguard propagation
    m_err = fixture(T)
    ci_err = CollisionIntegrator(m_err, Δt; abstol, max_iters = 1)
    for bad_n in (0, -1, -big(10)^400)
        @test_throws r"^ArgumentError: CollisionGeometricIntegrator: nsteps must be ≥ 1, got " CollisionGeometricIntegrator(
            ci_err, bad_n)
    end
    for bad_bool in (true, false)
        @test_throws r"^ArgumentError: CollisionGeometricIntegrator: nsteps must be an integer ≥ 1, got " CollisionGeometricIntegrator(
            ci_err, bad_bool)
    end
    for huge_n in (typemax(Int), Int128(typemax(Int)) + 1, big(10)^400)
        @test_throws r"^ArgumentError: CollisionGeometricIntegrator: nsteps must be < typemax\(Int\), got " CollisionGeometricIntegrator(
            ci_err, huge_n)
    end
    # Error messages for huge BigInt / BigFloat inputs stay compact (< 200 chars)
    for huge_call in (
        () -> CollisionGeometricIntegrator(ci_err, big(10)^400),
        () -> CollisionGeometricIntegrator(ci_err, -big(10)^400),
        () -> CollisionGeometricIntegrator(ci_err, (zero(T), big(10)^400)),
        () -> CollisionGeometricIntegrator(ci_err, (zero(T), BigFloat("1e4000"))),
        () -> VM._check_adapter_step_count(BigFloat(0), BigFloat("1e4000"), BigFloat(1) /
                                                                            3),
        () -> VM._check_adapter_step_count(BigFloat(0), BigFloat("1e-10"), BigFloat(1) / 3),
        () -> VM._check_adapter_step_count(BigFloat(0), BigFloat(1), BigFloat(1) / 3, 2)
    )
        err = try
            huge_call()
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test length(sprint(showerror, err)) < 200
    end
    @test_throws r"^ArgumentError: CollisionGeometricIntegrator: step count for timespan .* exceeds representable Int range$" CollisionGeometricIntegrator(
        ci_err, typemax(Int) - 1)
    unrep_n = T === Float32 ? 2^24 + 1 : 2^53 + 1
    @test_throws r"^ArgumentError: CollisionGeometricIntegrator: nsteps = .* cannot be represented exactly in " CollisionGeometricIntegrator(
        ci_err, unrep_n)
    ci_big_t = CollisionIntegrator(m_err, Δt; abstol, max_iters = 1)
    ci_big_t.t = T === Float32 ? T(1e7) : T(1e14)
    @test_throws r"^ArgumentError: CollisionGeometricIntegrator: nsteps = 1 produces a non-finite or non-increasing time span " CollisionGeometricIntegrator(
        ci_big_t, 1)

    for bad_bool_span in ((true, T(2)), (zero(T), true))
        @test_throws r"^ArgumentError: CollisionGeometricIntegrator: tspan endpoints must be real numbers, not Bool, got " CollisionGeometricIntegrator(
            ci_err, bad_bool_span)
    end
    for bad_span in ((one(T), zero(T)), (one(T), one(T)), (zero(T), T(Inf)),
        (-T(Inf), one(T)), (T(NaN), one(T)), (zero(T), T(NaN)))
        @test_throws r"^ArgumentError: CollisionGeometricIntegrator: tspan must be finite with tspan\[2\] > tspan\[1\] in " CollisionGeometricIntegrator(
            ci_err, bad_span)
    end
    @test_throws r"^ArgumentError: CollisionGeometricIntegrator: tspan width overflows in " CollisionGeometricIntegrator(
        ci_err, (-floatmax(T), floatmax(T)))
    @test_throws r"^ArgumentError: CollisionGeometricIntegrator: tspan width .* produces 0 steps \(< 1\) for Δt = " CollisionGeometricIntegrator(
        ci_err, (zero(T), Δt / T(2)))
    @test_throws r"^ArgumentError: CollisionGeometricIntegrator: step count for timespan .* exceeds representable Int range$" CollisionGeometricIntegrator(
        ci_err, (zero(T), floatmax(T) / T(10)))

    before_err = copy(VM.state_array(m_err))
    gi_err = CollisionGeometricIntegrator(ci_err, 2)
    @test_throws r"^the discrete gradient iteration did not converge in " GeometricIntegrators.integrate(
        gi_err)
    @test VM.state_array(m_err) == before_err
end
