using ForwardDiff: ForwardDiff
using OffsetArrays: OffsetArray
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature, nbasis,
                     TensorProductBasis, TensorProductQuadrature, evaluate!
using StableRNGs
using Test
using VlasovMethods

const VM = VlasovMethods

# `N` particles of uniform weight, drawn uniformly on the spline domain `[-2, 2]`, so that the L²
# projection stays positive (KNOWN_ISSUES.md, K8), and a cubic clamped basis on 17 nodes.
function setup(::Type{T}, N) where {T}
    rng = StableRNG(20261102)
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pdist = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, N); variables = vars))
    pdist.particles.v[1, :] .= T.(4 .* rand(rng, N) .- 2)
    pdist.particles.w[1, :] .= one(T) / max(N, 1)
    axis = BSplineBasis(UniformMesh(17, T(-2) .. T(2)), 3, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))
    return pdist, sdist
end

# 24 particles of uniform weight drawn uniformly on `[-2, 2]` with the seed `0x5EED`, on the cubic
# basis of 17 knots of `metriplectic_setup` in `test/integration/metriplectic_solve.jl`. The
# projection of so few particles undershoots below zero between them. The seed is an `Int`: the
# StableRNGs of the `[compat]` floor seeds from `Int32` and `Int64` only.
function mlb_setup(::Type{T}) where {T}
    N = 24
    rng = StableRNG(Int(0x5EED))
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pdist = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, N); variables = vars))
    pdist.particles.v[1, :] .= T.(4 .* rand(rng, N) .- 2)
    pdist.particles.w[1, :] .= one(T) / N
    axis = BSplineBasis(UniformMesh(16, T(-2) .. T(2)), 3, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))
    return MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist)), pdist, sdist
end

# The bytes of one call after a warm call, through barriers of fixed arity whose arguments have
# concrete types: a 3-argument vector field `f!(v̇, q, model)`, `compute_J!(J, sdist, cache)`, and
# a coefficient function `f(sdist, pdist, q, values)`.
function vf_bytes(f!::F, v̇::A, q::B, m::C) where {F, A, B, C}
    f!(v̇, q, m)
    return @allocated f!(v̇, q, m)
end
function compute_J_bytes(f!::F, J::A, s::B, c::C) where {F, A, B, C}
    f!(J, s, c)
    return @allocated f!(J, s, c)
end
function coefficient_bytes(f::F, s::A, p::B, q::C, b::D) where {F, A, B, C, D}
    f(s, p, q, b)
    return @allocated f(s, p, q, b)
end

# Direct allocating reference for `LenardBernstein`, independent of the cache path.
function lb_direct_allocating!(v̇, q, model)
    fs = projection(q, model.distribution, model.entropy.distribution)
    dfdv = derivative(fs)
    v̇ .= -model.ν .* (dfdv.(q) ./ fs.(q) .+ q)
    return v̇
end

# A `Dual{Nothing, T, 12}` copy of `q`, as the Jacobian of `ImplicitMidpoint` passes.
function dual12(q::AbstractVector{T}) where {T}
    ForwardDiff.Dual{Nothing}.(q, ntuple(_ -> one(T), 12)...)
end

const LB_MODELS = (LenardBernstein, ConservativeLenardBernstein,
    RescaledConservativeLenardBernstein)
const ALL_LB_MODELS = (LenardBernstein, ConservativeLenardBernstein,
    RescaledConservativeLenardBernstein, MetriplecticLenardBernstein)
const CONSERVATIVE = (ConservativeLenardBernstein, RescaledConservativeLenardBernstein)
const COEFFICIENTS = ((ConservativeLenardBernstein, VM.compute_coefficients),
    (RescaledConservativeLenardBernstein, VM.compute_coefficients_rclb))

# The five particle sums of a coefficient function in `BigFloat`, over the same terms in the type
# of the state: the weights, the velocities and the values of the spline at them. The sums are
# `n`, `nu`, `neps` and the two sums of `w g` and `w v g` with `g = f_s' / f_s`.
function particle_sums(sdist, pdist, q::AbstractVector{VT}, values) where {VT}
    w = pdist.particles.w
    n = nu = neps = G1 = G2 = big(0.0)
    for α in eachindex(q)
        wα, vα = big(VT(w[1, α])), big(q[α])
        g = big(evaluate!(values, sdist.spline, q[α], 1) /
                evaluate!(values, sdist.spline, q[α]))
        n += wα
        nu += wα * vα
        neps += wα * vα^2
        G1 += wα * g
        G2 += wα * vα * g
    end
    return n, nu, neps, G1, G2
end

# The coefficients of the two systems from those sums, as the functions solve them
function conservative_solve(n, nu, neps, G1, G2)
    Δ = n * neps - nu^2
    return (nu * G2 - neps * G1) / Δ, (nu * G1 - n * G2) / Δ
end
function rescaled_solve(n, nu, neps, G1, G2)
    den = nu * G1 - n * G2
    return (n * neps - nu^2) / den, (nu * G2 - neps * G1) / den
end

@testset "CollisionOperator hierarchy, fields, accessors, and unified cache" begin
    @test VM.CollisionOperator <: VM.VlasovModel
    pdist, sdist = setup(Float64, 64)
    ent = CollisionEntropy(sdist)
    @test ent.distribution === sdist
    @test VM.distribution(ent) === sdist
    @test !hasfield(CollisionEntropy, :dist)

    for M in ALL_LB_MODELS
        @test M <: VM.CollisionOperator
        model = M(pdist, ent)
        @test model.distribution === pdist
        @test model.entropy === ent
        @test VM.distribution(model) === pdist
        @test VM.entropy(model) === ent
        @test !hasfield(M, :dist)
        @test !hasfield(M, :ent)
    end

    for M in LB_MODELS
        model = M(pdist, ent)
        @test parent(model.cache) isa VM.LenardBernsteinCache
    end

    for removed in (:LBCache, :CLBCache, :RCLBCache, :LB_rhs!, :LB_rhs_GI!, :CLB_rhs_GI!,
        :RCLB_rhs_GI!, :compute_entropy, :compute_dS_discrete_gradient!)
        @test !isdefined(VM, removed)
    end
end

@testset "Lenard–Bernstein buffers" begin
    @testset "$(nameof(M)) allocates nothing, $T, N = $N" for M in ALL_LB_MODELS,
        T in (Float32, Float64), N in (256, 2000)
        pdist, sdist = setup(T, N)
        model = M(pdist, CollisionEntropy(sdist))
        q = copy(pdist.particles.v[1, :])
        v̇ = similar(q)

        @test @inferred(VM.collisional_vectorfield!(v̇, q, model)) === v̇
        @test eltype(v̇) === T
        # coverage instrumentation allocates on every counted line, so under it the assertion
        # does not run rather than being weakened
        if Base.JLOptions().code_coverage == 0
            @test vf_bytes(VM.collisional_vectorfield!, v̇, q, model) == 0
        end
        # the control: the barrier sees the allocations of the direct allocating reference
        @test vf_bytes(lb_direct_allocating!, similar(q), q, model) > 0
    end

    @testset "compute_J! allocates nothing (1D and 2D), $T" for T in (Float32, Float64)
        # 1D
        pdist, sdist = setup(T, 256)
        mlb = MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist))
        cache = mlb.cache[T]
        projection(copy(pdist.particles.v[1, :]), pdist, cache.sdist)
        @test @inferred(VM.compute_J!(cache.J, cache.sdist, cache)) === cache.J
        if Base.JLOptions().code_coverage == 0
            @test compute_J_bytes(VM.compute_J!, cache.J, cache.sdist, cache) == 0
        end
        @test compute_J_bytes((J, s, c) -> VM.compute_J!(copy(J), s, c), cache.J, cache.sdist, cache) >
              0

        # 2D
        rng = StableRNG(20261213)
        N2 = 144
        vars2 = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
        pdist2 = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, N2); variables = vars2))
        pdist2.particles.v .= T.(3.6 .* rand(rng, 2, N2) .- 1.8)
        pdist2.particles.w[1, :] .= one(T) / N2
        axis2 = BSplineBasis(UniformMesh(4, T(-2) .. T(2)), 2, Free())
        B2 = TensorProductBasis((axis2, axis2))
        sdist2 = SplineDistribution(
            1, 2, B2, TensorProductQuadrature(B2), zeros(T, size(B2)...))
        mlb2 = MetriplecticLenardBernstein(pdist2, CollisionEntropy(sdist2))
        cache2 = mlb2.cache[T]
        projection(copy(pdist2.particles.v), pdist2, cache2.sdist)
        @test @inferred(VM.compute_J!(cache2.J, cache2.sdist, cache2)) === cache2.J
        if Base.JLOptions().code_coverage == 0
            @test compute_J_bytes(VM.compute_J!, cache2.J, cache2.sdist, cache2) == 0
        end
        @test compute_J_bytes((J, s, c) -> VM.compute_J!(copy(J), s, c), cache2.J, cache2.sdist, cache2) >
              0

        # Foreign quadrature throws ArgumentError (1D and 2D)
        axis_other = BSplineBasis(UniformMesh(17, T(-2) .. T(2)), 3, Free())
        sdist_other = SplineDistribution(
            1, 1, axis_other, SplineQuadrature(axis_other), zeros(T, nbasis(axis_other)))
        @test_throws r"^ArgumentError: compute_J!: `sdist` does not share the quadrature" VM.compute_J!(
            cache.J, sdist_other, cache)

        axis2_other = BSplineBasis(UniformMesh(4, T(-2) .. T(2)), 2, Free())
        B2_other = TensorProductBasis((axis2_other, axis2_other))
        sdist2_other = SplineDistribution(
            1, 2, B2_other, TensorProductQuadrature(B2_other), zeros(T, size(B2_other)...))
        @test_throws r"^ArgumentError: compute_J!: `sdist` does not share the quadrature" VM.compute_J!(
            cache2.J, sdist2_other, cache2)

        # Size mismatches, non-1-based indexing, and wrong cache type throw before mutating J
        for (c, sd) in ((cache, cache.sdist), (cache2, cache2.sdist))
            M = length(c.J)
            J_long = fill(T(77), M + 1)
            @test_throws r"^DimensionMismatch: compute_J!: J has size" VM.compute_J!(
                J_long, sd, c)
            @test all(==(T(77)), J_long)

            J_short = fill(T(77), M - 1)
            @test_throws r"^DimensionMismatch: compute_J!: J has size" VM.compute_J!(
                J_short, sd, c)
            @test all(==(T(77)), J_short)

            J_mat = fill(T(77), 1, M)
            @test_throws r"^DimensionMismatch: compute_J!: J has size" VM.compute_J!(
                J_mat, sd, c)
            @test all(==(T(77)), J_mat)

            J_off = OffsetArray(fill(T(77), M), 0:(M - 1))
            @test_throws r"^ArgumentError: offset arrays are not supported" VM.compute_J!(
                J_off, sd, c)
            @test all(==(T(77)), J_off)
        end

        @test_throws r"^MethodError: no method matching (?:VlasovMethods\.)?compute_J!\(" VM.compute_J!(
            zeros(T, length(cache.J)), cache.sdist, VM.LenardBernsteinCache(pdist, sdist))
        @test_throws r"^MethodError: no method matching (?:VlasovMethods\.)?compute_J!\(" VM.compute_J!(
            zeros(T, length(cache2.J)), cache2.sdist, VM.LenardBernsteinCache(pdist2, sdist2))
    end

    @testset "$(nameof(f)) allocates nothing, $T, N = $N" for (M, f) in COEFFICIENTS,
        T in (Float32, Float64), N in (256, 2000)
        pdist, sdist = setup(T, N)
        model = M(pdist, CollisionEntropy(sdist))
        cache = model.cache[T]
        q = copy(pdist.particles.v[1, :])
        projection(q, pdist, cache.sdist)

        A = @inferred f(cache.sdist, pdist, q, cache.values)
        @test A isa Tuple{T, T}
        @test A == f(cache.sdist, pdist, q)
        if Base.JLOptions().code_coverage == 0
            @test coefficient_bytes(f, cache.sdist, pdist, q, cache.values) == 0
        end
        # the control: the three-argument form allocates its own buffer
        @test coefficient_bytes((s, p, q, _) -> f(s, p, q), cache.sdist, pdist, q,
            cache.values) > 0
    end

    @testset "$(nameof(f)) sums compensated, $T" for (M, f, solve) in (
            (ConservativeLenardBernstein, VM.compute_coefficients, conservative_solve),
            (RescaledConservativeLenardBernstein, VM.compute_coefficients_rclb,
            rescaled_solve)),
        T in (Float32, Float64)
        # 2000 uniform weights of 1/2000: a plain sum of a constant term loses the same rounding
        # error at every step, and the coefficients carry that error, 2e-5 in `Float32` and
        # 6e-14 in `Float64`. The compensated sums stay within a few ulp of the exact ones.
        pdist, sdist = setup(T, 2000)
        model = M(pdist, CollisionEntropy(sdist))
        cache = model.cache[T]
        q = copy(pdist.particles.v[1, :])
        projection(q, pdist, cache.sdist)

        A = @inferred f(cache.sdist, pdist, q, cache.values)
        @test A isa Tuple{T, T}
        R = solve(particle_sums(cache.sdist, pdist, q, cache.values)...)
        @test all(i -> abs(A[i] - R[i]) <= 8 * eps(T) * abs(R[i]), 1:2)
        if Base.JLOptions().code_coverage == 0
            @test coefficient_bytes(f, cache.sdist, pdist, q, cache.values) == 0
        end
    end

    @testset "$(nameof(M)), Dual state, N = $N" for M in ALL_LB_MODELS,
        N in (256, 2000)

        pdist, sdist = setup(Float64, N)
        model = M(pdist, CollisionEntropy(sdist))
        q = copy(pdist.particles.v[1, :])
        qd = dual12(q)
        v̇d = similar(qd)

        # the first call of the type builds its cache
        @test @inferred(VM.collisional_vectorfield!(v̇d, qd, model)) === v̇d
        @test haskey(model.cache.caches, eltype(qd))
        if Base.JLOptions().code_coverage == 0
            @test vf_bytes(VM.collisional_vectorfield!, v̇d, qd, model) == 0
        end
        # the control: the same right-hand side on a copy of the state, which the barrier sees
        @test vf_bytes((v̇, q, m) -> VM.collisional_vectorfield!(v̇, copy(q), m),
            similar(qd), qd, model) > 0

        # the value parts are the right-hand side of the values. The banded mass solve takes
        # LAPACK for a `Float64` load vector and a generic solve for a `Dual` one, so they agree
        # to the bound of the reference pins of `test/integration/collision_operators.jl`, not
        # bit for bit
        v̇ = similar(q)
        VM.collisional_vectorfield!(v̇, q, model)
        @test isapprox(ForwardDiff.value.(v̇d), v̇; rtol = 64 * eps(Float64))

        # Directional derivative matches central finite difference at N = 256
        if N == 256
            dir = [sin(0.2 * i) for i in 1:N]
            qdir = ForwardDiff.Dual{Nothing}.(q, dir)
            v̇dir = similar(qdir)
            VM.collisional_vectorfield!(v̇dir, qdir, model)
            h = 1e-6
            v̇p, v̇m = similar(q), similar(q)
            VM.collisional_vectorfield!(v̇p, q .+ h .* dir, model)
            VM.collisional_vectorfield!(v̇m, q .- h .* dir, model)
            fd = (v̇p .- v̇m) ./ (2h)
            @test isapprox(ForwardDiff.partials.(v̇dir, 1), fd; rtol = 1e-5, atol = 1e-7)
        end
    end

    @testset "the buffer of the three-argument $(nameof(f))" for (M, f) in COEFFICIENTS
        # a `Float32` state on a `Float64` spline: the buffer that the call allocates holds the
        # `Float64` evaluations, as a buffer of the caller does
        pdist, sdist = setup(Float64, 256)
        q = copy(pdist.particles.v[1, :])
        projection(q, pdist, sdist)
        q32 = Float32.(q)
        width = local_width(sdist.basis)
        @test f(sdist, pdist, q32) == f(sdist, pdist, q32, zeros(Float64, width))
        @test f(sdist, pdist, q32) != f(sdist, pdist, q32, zeros(Float32, width))
    end

    @testset "$(nameof(f)), a Float32 state on a Float64 model" for (M, f) in COEFFICIENTS
        # the sums run in the type of the state, with the weights converted to it
        pdist, sdist = setup(Float64, 256)
        model = M(pdist, CollisionEntropy(sdist))
        cache = model.cache[Float32]
        q32 = Float32.(pdist.particles.v[1, :])
        projection(q32, pdist, cache.sdist)

        A = @inferred f(cache.sdist, pdist, q32, cache.values)
        @test A isa Tuple{Float32, Float32}
        if Base.JLOptions().code_coverage == 0
            @test coefficient_bytes(f, cache.sdist, pdist, q32, cache.values) == 0
        end
    end

    @testset "collisional_vectorfield!(::$(nameof(M))), a Float32 state on a Float64 model" for M in ALL_LB_MODELS
        pdist, sdist = setup(Float64, 256)
        model = M(pdist, CollisionEntropy(sdist))
        q32 = Float32.(pdist.particles.v[1, :])
        v̇ = similar(q32)

        @test @inferred(VM.collisional_vectorfield!(v̇, q32, model)) === v̇
        @test eltype(v̇) === Float32
        if Base.JLOptions().code_coverage == 0
            @test vf_bytes(VM.collisional_vectorfield!, v̇, q32, model) == 0
        end
    end

    @testset "collisional_vectorfield!(::LenardBernstein) agrees with direct formula, $T" for T in (
        Float32, Float64)
        pdist, sdist = setup(T, 256)
        model = LenardBernstein(pdist, CollisionEntropy(sdist))
        q = copy(pdist.particles.v[1, :])
        v̇, v̇₀ = similar(q), similar(q)
        VM.collisional_vectorfield!(v̇, q, model)
        lb_direct_allocating!(v̇₀, q, model)
        @test isapprox(v̇, v̇₀; rtol = 8 * eps(T))
    end

    @testset "$(nameof(M)) projects with the cache's buffers" for M in LB_MODELS
        # the projection writes the spline of the parent cache, which is the entropy's
        pdist, sdist = setup(Float64, 256)
        model = M(pdist, CollisionEntropy(sdist))
        q = copy(pdist.particles.v[1, :])
        VM.collisional_vectorfield!(similar(q), q, model)
        cache = parent(model.cache)
        @test cache.sdist === model.entropy.distribution
        @test length(cache.rhs) == nbasis(sdist.basis)
        @test length(cache.values) == local_width(sdist.basis)
        ref = SplineDistribution(
            1, 1, sdist.basis, sdist.quadrature, zeros(nbasis(sdist.basis)))
        projection(q, pdist, ref)
        @test cache.sdist.coefficients == ref.coefficients
    end

    @testset "$(nameof(M)) builds its cache on a tensor-product basis" for M in LB_MODELS
        # the buffers of a tensor-product basis are one vector per axis, not one vector
        T = Float64
        vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
        pdist = ParticleDistribution(
            1, 2, ParticleList(zeros(T, 4, 16); variables = vars))
        axis = BSplineBasis(UniformMesh(5, T(-2) .. T(2)), 2, Free())
        B = TensorProductBasis((axis, axis))
        sdist = SplineDistribution(
            1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
        model = M(pdist, CollisionEntropy(sdist))
        cache = model.cache[T]
        @test cache.values isa NTuple{2, Vector{T}}
        @test length.(cache.values) == ntuple(_ -> local_width(axis), 2)
        @test length(cache.rhs) == nbasis(B)

        # Calling collisional_vectorfield! on a 2D non-metriplectic model throws ArgumentError at entry
        v2 = zeros(T, 2, 16)
        v̇2 = fill(T(99), 2, 16)
        @test_throws r"^ArgumentError: collisional_vectorfield!: .* supports only 1D velocity spaces, got VD = 2$" VM.collisional_vectorfield!(
            v̇2, v2, model)
        @test all(==(T(99)), v̇2)
    end

    @testset "edge cases: empty, one particle, mismatch, NaN, Inf for $(nameof(M))" for M in ALL_LB_MODELS
        # N = 0 (empty): all four throw DomainError before division by zero
        pdist0, sdist0 = setup(Float64, 0)
        model0 = M(pdist0, CollisionEntropy(sdist0))
        q0 = copy(pdist0.particles.v[1, :])
        @test_throws r"^DomainError with .*:\ncollisional_vectorfield!: velocity array must not be empty$" VM.collisional_vectorfield!(
            similar(q0), q0, model0)

        # N = 1 (single particle)
        pdist1, sdist1 = setup(Float64, 1)
        model1 = M(pdist1, CollisionEntropy(sdist1))
        q1 = copy(pdist1.particles.v[1, :])
        v̇1 = similar(q1)
        if M === LenardBernstein
            @test isequal(VM.collisional_vectorfield!(v̇1, q1, model1),
                lb_direct_allocating!(similar(q1), q1, model1))
            @test length(v̇1) == 1
        elseif M === MetriplecticLenardBernstein
            @test_throws r"^DomainError with .*:\nthe velocities have no spread" VM.collisional_vectorfield!(
                v̇1, q1, model1)
        else
            # the 2×2 system of the coefficients is singular without a velocity spread
            phrase = M === ConservativeLenardBernstein ?
                     "the coefficient system is singular" :
                     "the rescaled coefficient system is singular"
            err = try
                VM.collisional_vectorfield!(v̇1, q1, model1)
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test startswith(err.msg, phrase)
        end

        # Mismatched v and v̇ throw DimensionMismatch before mutating v̇ or cache
        pdist, sdist = setup(Float64, 64)
        model = M(pdist, CollisionEntropy(sdist))
        q = copy(pdist.particles.v[1, :])
        v̇_bad = fill(99.0, 63)
        @test_throws r"^DimensionMismatch: collisional_vectorfield!: v̇ has size" VM.collisional_vectorfield!(
            v̇_bad, q, model)
        @test all(==(99.0), v̇_bad)
        # Matching (v̇, v) with wrong particle count or wrong ndims throws DimensionMismatch on v
        q_short = q[1:63]
        v̇_short = fill(99.0, 63)
        @test_throws r"^DimensionMismatch: collisional_vectorfield!: v has size" VM.collisional_vectorfield!(
            v̇_short, q_short, model)
        @test all(==(99.0), v̇_short)
        q_mat = reshape(copy(q), 1, 64)
        v̇_mat = fill(99.0, 1, 64)
        @test_throws r"^DimensionMismatch: collisional_vectorfield!: v has size" VM.collisional_vectorfield!(
            v̇_mat, q_mat, model)
        @test all(==(99.0), v̇_mat)
        # Non-1-based OffsetArray inputs throw ArgumentError before mutating v̇
        v̇_off = OffsetArray(fill(99.0, 64), 0:63)
        @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
            v̇_off, q, model)
        @test all(==(99.0), v̇_off)
        q_off = OffsetArray(copy(q), 0:63)
        v̇_ok = fill(99.0, 64)
        @test_throws r"^ArgumentError: offset arrays are not supported" VM.collisional_vectorfield!(
            v̇_ok, q_off, model)
        @test all(==(99.0), v̇_ok)
        # Overlapping views and identical arrays throw ArgumentError without mutating either
        buf = vcat(copy(q), 99.0)
        @test_throws r"^ArgumentError: collisional_vectorfield!: output `v̇` must not alias input `v`$" VM.collisional_vectorfield!(
            view(buf, 2:65), view(buf, 1:64), model)
        @test buf[1:64] == q && buf[65] == 99.0
        q_same = copy(q)
        @test_throws r"^ArgumentError: collisional_vectorfield!: output `v̇` must not alias input `v`$" VM.collisional_vectorfield!(
            q_same, q_same, model)
        @test q_same == q
        # Disjoint views into the same backing buffer succeed and match separate arrays
        ref = VM.collisional_vectorfield!(similar(q), q, model)
        disjoint = vcat(copy(q), zeros(64))
        VM.collisional_vectorfield!(view(disjoint, 65:128), view(disjoint, 1:64), model)
        @test view(disjoint, 65:128) == ref
        # Empty v against non-empty model throws DomainError
        @test_throws r"^DomainError with .*:\ncollisional_vectorfield!: velocity array must not be empty$" VM.collisional_vectorfield!(
            Float64[], Float64[], model)
        # NaN and Inf throw DomainError in projection
        for bad in (NaN, Inf, -Inf)
            q_bad = copy(q)
            q_bad[1] = bad
            @test_throws r"^DomainError with .*:\n1 of 64 particles left the velocity domain" VM.collisional_vectorfield!(
                similar(q_bad), q_bad, model)
        end
    end
end

# ∂S_h/∂v_α of `compute_dS!`, from 𝕃 of `compute_J!`, is the gradient of S_h = ∫ f_s log|f_s|
# (`eq:disc_entropy`) of the projected particles, against a central difference of
# `CollisionEntropy`.
@testset "metriplectic Lenard-Bernstein gradient on a sign-changing projection" begin
    mlb, pdist, sdist = mlb_setup(Float64)
    v = copy(pdist.particles.v[1, :])
    projection(v, pdist, sdist)

    # f_s changes sign at the nodes, and no node value is close enough to zero for the
    # difference step to cross the singularity of log|f_s|
    fnodes = [sdist.spline(x) for x in quadrature_nodes(sdist.quadrature)]
    @test minimum(fnodes) < 0
    @test minimum(abs, fnodes) > 1e-8

    cache = mlb.cache[Float64]
    J = VM.compute_J!(zeros(nbasis(sdist.basis)), sdist, cache)
    dS = VM.compute_dS!(
        similar(v), zeros(local_width(sdist.basis)), J, v, sdist, pdist)

    h = 1e-6
    entropy_at(u) = (projection(u, pdist, sdist); CollisionEntropy(sdist)())
    central = map(eachindex(v)) do α
        vp, vm = copy(v), copy(v)
        vp[α] += h
        vm[α] -= h
        (entropy_at(vp) - entropy_at(vm)) / 2h
    end
    @test maximum(abs, central - dS) ≤ 1e-6 * maximum(abs, dS)
end

@testset "CollisionEntropy of a sign-changing projection, $T" for T in (Float32, Float64)
    _, pdist, sdist = mlb_setup(T)
    projection(copy(pdist.particles.v[1, :]), pdist, sdist)
    x = quadrature_nodes(sdist.quadrature)
    w = quadrature_weights(sdist.quadrature)
    f = [sdist.spline(xr) for xr in x]
    @test minimum(f) < 0
    terms = [w[r] * f[r] * log(abs(f[r])) for r in eachindex(x)]
    S = CollisionEntropy(sdist)()
    @test S isa T
    @test abs(S - sum(terms)) ≤ 8 * eps(T) * sum(abs, terms)
end

# log|f_s| is -Inf at a zero of f_s and undefined at a non-finite value, so 𝕃 and the entropy
# refuse both.
@testset "a zero projection throws, $T" for T in (Float32, Float64)
    mlb, _, sdist = mlb_setup(T)
    sdist.coefficients .= 0
    @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" VM.compute_J!(
        zeros(T, nbasis(sdist.basis)), sdist, mlb.cache[T])
    @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" CollisionEntropy(sdist)()
end

@testset "a non-finite projection throws, $T" for T in (Float32, Float64)
    mlb, _, sdist = mlb_setup(T)
    for bad in (T(NaN), T(Inf))
        sdist.coefficients .= one(T)
        sdist.coefficients[5] = bad
        @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" VM.compute_J!(
            zeros(T, nbasis(sdist.basis)), sdist, mlb.cache[T])
        @test_throws r"^DomainError with .*:\nthe projected distribution is zero or not finite" CollisionEntropy(sdist)()
    end
end

# The conservative operators assume f_s > 0: their pointwise ratio f_s'/f_s is undefined at
# f_s = 0, and their H-theorem holds only for f_s ≥ 0. So their coefficients refuse a projection
# that is negative at a particle.
@testset "the conservative coefficients refuse a sign-changing projection, $T" for T in (
    Float32, Float64)
    pdist, sdist = setup(T, 256)
    project_function(v -> v^2 - one(T) / 4, sdist)
    q = copy(pdist.particles.v[1, :])
    @test minimum(sdist.spline(qα) for qα in q) < 0
    for (_, f) in COEFFICIENTS
        @test_throws DomainError f(sdist, pdist, q)
    end
end
