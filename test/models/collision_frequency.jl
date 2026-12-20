using LinearAlgebra
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature, nbasis,
                     TensorProductBasis, TensorProductQuadrature
using StableRNGs
using StaticArrays: SVector
using Test
using VlasovMethods

include("../helpers/pairwise_landau.jl")

# The collision frequency `ν` of the eight collision-model constructors defaults to one in the
# element type of the distribution, and an explicit `ν` keeps its own type.

# `N` particles of uniform weight, drawn uniformly on `[-2, 2]`, and a cubic clamped basis on 17
# cells of `[-2, 2]`: the fixture of `test/models/lenard_bernstein_buffers.jl`.
function lb_setup(::Type{T}, N = 256) where {T}
    rng = StableRNG(20261102)
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pdist = ParticleDistribution(1, 1, ParticleList(zeros(T, 3, N); variables = vars))
    pdist.particles.v[1, :] .= T.(4 .* rand(rng, N) .- 2)
    pdist.particles.w[1, :] .= one(T) / N
    axis = BSplineBasis(UniformMesh(17, T(-2) .. T(2)), 3, Free())
    sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(T, nbasis(axis)))
    return pdist, sdist
end

# `n1²` particles of uniform weight at the cell centres of an `n1 × n1` grid on `[-2, 2]²`, and a
# cubic clamped basis of 8 × 8 cells: the fixture of `test/models/landau.jl`.
function landau_particles(::Type{T}, n1 = 16) where {T}
    g = [T(-2) + (T(i) - T(1) / 2) * T(4) / n1 for i in 1:n1]
    centres = [(a, b) for b in g for a in g]
    npart = length(centres)
    vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, npart); variables = vars))
    pdist.particles.v[1, :] .= first.(centres)
    pdist.particles.v[2, :] .= last.(centres)
    pdist.particles.w[1, :] .= one(T) / npart
    axis = BSplineBasis(UniformMesh(8, T(-2) .. T(2)), 3, Free())
    B = TensorProductBasis((axis, axis))
    sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    return pdist, sdist
end

# The particles of `fixture_particles` in `test/helpers/pairwise_landau.jl` on quadratic splines
# of 8 × 8 cells of `[-4, 4]²`.
function pairwise_particles(::Type{T}) where {T}
    v, w = fixture_particles(T)
    N = size(v, 2)
    vars = (x = 1:1, v = 2:3, z = 1:3, w = 4:4)
    pdist = ParticleDistribution(1, 2, ParticleList(zeros(T, 4, N); variables = vars))
    pdist.particles.v .= v
    pdist.particles.w[1, :] .= w
    axis = BSplineBasis(UniformMesh(8, T(-4) .. T(4)), 2, Free())
    B = TensorProductBasis((axis, axis))
    sdist = SplineDistribution(1, 2, B, TensorProductQuadrature(B), zeros(T, size(B)...))
    return pdist, sdist
end

# A pure B-spline distribution of quadratic splines on `n` cells of `[-3.5, 3.5]` per velocity
# dimension, with the coefficients one.
function spline_setup(::Type{T}, VD, n = 4) where {T}
    axis = BSplineBasis(UniformMesh(n, T(-3.5) .. T(3.5)), 2, Free())
    if VD == 1
        return SplineDistribution(
            1, 1, axis, SplineQuadrature(axis), ones(T, nbasis(axis)))
    end
    B = TensorProductBasis((axis, axis))
    return SplineDistribution(1, 2, B, TensorProductQuadrature(B), ones(T, size(B)...))
end

# Each constructor, called on fresh fixtures of the element type `T` with the keywords `kw`.
function particle_landau(T; kw...)
    p, s = landau_particles(T)
    return Landau(p, CollisionEntropy(s); kw...)
end
function pairwise_landau(T; kw...)
    p, s = pairwise_particles(T)
    return PairwiseLandau(p, CollisionEntropy(s); kw...)
end
function particle_lb(M)
    return function (T; kw...)
        p, s = lb_setup(T)
        return M(p, CollisionEntropy(s); kw...)
    end
end
function spline_landau(T; kw...)
    s = spline_setup(T, 2)
    return Landau(s, CollisionEntropy(s); kw...)
end
function spline_mlb(T; kw...)
    s = spline_setup(T, 1)
    return MetriplecticLenardBernstein(s, CollisionEntropy(s); kw...)
end

const PARTICLE_MODELS = (
    "Landau (particle)" => particle_landau,
    "PairwiseLandau" => pairwise_landau,
    "LenardBernstein" => particle_lb(LenardBernstein),
    "ConservativeLenardBernstein" => particle_lb(ConservativeLenardBernstein),
    "RescaledConservativeLenardBernstein" =>
        particle_lb(RescaledConservativeLenardBernstein),
    "MetriplecticLenardBernstein (particle)" => particle_lb(MetriplecticLenardBernstein)
)
const MODELS = (PARTICLE_MODELS...,
    "Landau (pure B-spline)" => spline_landau,
    "MetriplecticLenardBernstein (pure B-spline)" => spline_mlb)

# The state that each particle model's vector field reads: the velocities of its distribution,
# as a vector for the models of one velocity dimension.
function state(model)
    v = model.distribution.particles.v
    return size(v, 1) == 1 ? copy(v[1, :]) : copy(v)
end

@testset "the collision frequency ν of the collision models" begin
    @testset "the default ν of $name in $T" for (name, make) in MODELS,
        T in (Float32, Float64)

        model = make(T)
        @test model.ν isa T
        @test model.ν == 1
    end

    @testset "an explicit ν keeps its type on a $T distribution" for T in (Float32, Float64)
        @test particle_landau(T; ν = 2.0).ν isa Float64
        @test spline_landau(T; ν = 2.0).ν isa Float64
        m = pairwise_landau(T; ν = 2.0f0)
        @test m.ν isa Float32
        @test m.ν == 2
    end

    @testset "default ν and ν = 1.0, $name in $T" for (name, make) in PARTICLE_MODELS,
        T in (Float32, Float64)

        m_default = make(T)
        m_one = make(T; ν = 1.0)
        q = state(m_default)
        @test q == state(m_one)
        v̇_default = VlasovMethods.collisional_vectorfield!(similar(q), q, m_default)
        v̇_one = VlasovMethods.collisional_vectorfield!(similar(q), q, m_one)
        @test eltype(v̇_default) == T
        @test any(!iszero, v̇_default)
        @test v̇_default == v̇_one
    end

    @testset "one step of PairwiseLandau, default ν and ν = 1.0, $T" for T in (Float32, Float64)
        m_default = pairwise_landau(T)
        m_one = pairwise_landau(T; ν = 1.0)
        v0 = copy(m_default.distribution.particles.v)
        abstol = T === Float32 ? 1.0f-4 : 1e-12
        discrete_gradient_step!(m_default, T(2e-3); abstol)
        discrete_gradient_step!(m_one, T(2e-3); abstol)
        @test eltype(m_default.distribution.particles.v) == T
        @test m_default.distribution.particles.v != v0
        @test m_default.distribution.particles.v == m_one.distribution.particles.v
    end
end
