using ParticleMethods: ParticleList
using Random
using Statistics
using Test
using VlasovMethods
using VlasovMethods: ImportanceSampling

# The mean-of-a-sample assertions below use `atol = 3.5/sqrt(np)`. For a uniform distribution of
# width w the standard error of the mean is w/sqrt(12 np), so on the widest domain here that
# tolerance is about 3.0 standard errors — each such assertion therefore fails about 0.27 % of
# the time, and there are 120 of them across the uniform and shifted-uniform testsets. That is
# roughly a one-in-four chance that some assertion fails on any given run.
#
# Each example draws from `MersenneTwister(seed)` of its constructor's default seed, not from the
# global RNG, so the outcome is deterministic and a failure is reproducible rather than
# intermittent, whatever other testsets of the suite drew before this file.
#
# The 3σ tolerance is deliberate. Widening it to 5/sqrt(np) would make the tests robust rather
# than merely reproducible, but that is a change to what they assert.

npart_list = [10, 100, 1000, 10000, 100000]
domainx = (-5.0, 5.0)

@testset "1D Particle Distribution Tests - Normal" begin
    for np in npart_list
        dist = initialize!(ParticleDistribution(1, 1, np), NormalDistribution())

        @test eltype(dist) == Float64
        @test size(dist) == (2, np)
        @test length(dist.particles.v) == np

        @test mean(dist.particles.v) ≈ 0.0 atol = 3.5/sqrt(np)
        @test sum(dist.particles.w) ≈ 1.0 atol = 1e-8
    end
end

# K104: `initialize!` of `NormalDistribution` draws the positions and then the velocities from one
# stream, `MersenneTwister(seed)`, so that the two are independent draws. A reseed between them
# would make them the same normal draws, so that the correlation of `x` and `v` is one. Under
# independent draws the sample correlation has the standard error 1/√N. The seed of the
# constructor alone fixes the velocities: two seeds give different ones, and one seed gives the
# same ones whatever the global generator drew in between.
@testset "NormalDistribution draws independent positions and velocities" begin
    np = 10_000
    first_draw = initialize!(ParticleDistribution(1, 1, np), NormalDistribution(seed = 1))
    other_seed = initialize!(ParticleDistribution(1, 1, np), NormalDistribution(seed = 2))
    rand()
    same_seed = initialize!(ParticleDistribution(1, 1, np), NormalDistribution(seed = 1))

    x = vec(first_draw.particles.x)
    v = vec(first_draw.particles.v)
    @test abs(cor(x, v)) < 4 / sqrt(np)
    @test vec(other_seed.particles.v) != v
    @test vec(same_seed.particles.v) == v
end

# K105: `initialize!` of `ShiftedNormalV` draws its velocities from `MersenneTwister(seed)` of the
# constructor's seed, not from the global generator. A seed of the global generator before the
# call does not change the velocities; a seed of the constructor does.
@testset "ShiftedNormalV draws its velocities from the constructor's seed" begin
    Random.seed!(1)
    first_draw = initialize!(ParticleDistribution(1, 1, 100), ShiftedNormalV(seed = 1))
    Random.seed!(2)
    second_draw = initialize!(ParticleDistribution(1, 1, 100), ShiftedNormalV(seed = 1))
    @test second_draw.particles.v == first_draw.particles.v

    other_seed = initialize!(ParticleDistribution(1, 1, 100), ShiftedNormalV(seed = 2))
    @test other_seed.particles.v != first_draw.particles.v
end

@testset "1D Particle Distribution Tests - Shifted Normal" begin
    for np in npart_list
        for shift in -2.0:1.0:+2.0
            dist = initialize!(ParticleDistribution(1, 1, np), ShiftedNormalV(domainx, shift))

            @test eltype(dist) == Float64
            @test size(dist) == (2, np)
            @test length(dist.particles.v) == np

            @test mean(dist.particles.v) ≈ shift atol = 3.5/sqrt(np)
            @test sum(dist.particles.w) ≈ 1.0 atol = 1e-8
        end
    end
end

@testset "1D Particle Distribution Tests - Double Maxwellian" begin
    for np in npart_list
        for shift in -2.0:1.0:+2.0
            dist = initialize!(ParticleDistribution(1, 1, np), DoubleMaxwellian(shift = shift))

            @test eltype(dist) == Float64
            @test size(dist) == (2, np)
            @test length(dist.particles.v) == np

            @test mean(dist.particles.v) ≈ 0.0 atol = 3.5/sqrt(np)
            @test sum(dist.particles.w) ≈ 1.0 atol = 1e-8
        end
    end
end

@testset "1D Particle Distribution Tests - Uniform" begin
    domain_list = [(-2.0, 2.0), (-1.0, 1.0), (-2.0, 0.0), (0.0, +2.0)]

    for np in npart_list
        for domainv in domain_list
            dist = initialize!(ParticleDistribution(1, 1, np), UniformDistribution(domainx, domainv))

            @test eltype(dist) == Float64
            @test size(dist) == (2, np)
            @test length(dist.particles.v) == np

            @test mean(dist.particles.v) ≈ (domainv[1] + domainv[2])/2 atol = 3.5/sqrt(np)
            @test sum(dist.particles.w) ≈ 1.0 atol = 1e-8
        end
    end
end

@testset "1D Particle Distribution Tests - Shifted Uniform" begin
    domain_list = [(-2.0, 2.0), (-1.0, 1.0), (-2.0, 0.0), (0.0, +2.0)]

    for np in npart_list
        for shift in -2.0:1.0:+2.0
            for domainv in domain_list
                dist = initialize!(ParticleDistribution(1, 1, np),
                    ShiftedUniformDistribution(domainx, domainv, shift))

                @test eltype(dist) == Float64
                @test size(dist) == (2, np)
                @test length(dist.particles.v) == np

                @test mean(dist.particles.v) ≈ (domainv[1] + domainv[2])/2 + shift atol = 3.5/sqrt(np)
                @test sum(dist.particles.w) ≈ 1.0 atol = 1e-8
            end
        end
    end
end

# The 1D1V distribution of `np` particles of the element type `T`, built by the second form from a
# list with the weight `w` as a variable row: the positions and velocities of
# `ParticleDistribution(1, 1, np)`, which is always `Float64` and holds `w` as a per-particle
# parameter.
function particle_distribution(::Type{T}, np) where {T}
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    return ParticleDistribution(1, 1, ParticleList(zeros(T, 3, np); variables = vars))
end

@testset "1D Particle Distribution Tests - Bump on Tail" begin
    params = BumpOnTail(seed = 1234)
    L = 2π / params.κ

    # The accept–reject draw, on a `Float64` and on a `Float32` distribution: every particle is
    # drawn inside the periodic domain with the equal weight `L / np`, and about the share `α` of
    # them is in the tail at `v₀ = 4.5`. In the bulk, `v > 3` is a share of about `1e-3`.
    for dist in (ParticleDistribution(1, 1, 1000), particle_distribution(Float32, 1000))
        @test initialize!(dist, params) === dist
        x, v = vec(dist.particles.x), vec(dist.particles.v)
        @test all(!iszero, x)
        @test all(0 .≤ x .≤ L)
        @test sum(dist.particles.w) ≈ L
        @test count(>(3), v) / length(v) ≈ params.α atol = 0.03
    end

    # The importance-sampling draw takes every uniform proposal and weights it by the `x`-marginal
    # `1 - ε cos(κx)`, whose integral over the domain is `L`.
    dist = ParticleDistribution(1, 1, 1000)
    @test initialize!(dist, params, ImportanceSampling()) === dist
    x, w = vec(dist.particles.x), vec(dist.particles.w)
    @test all(0 .≤ x .≤ L)
    @test w ≈ (1 .- params.ε .* cos.(params.κ .* x)) .* L ./ 1000
    @test sum(w) ≈ L rtol = 1e-2
    @test count(>(3), vec(dist.particles.v)) / 1000 ≈ params.α atol = 0.03
end

@testset "1D Particle Distribution Tests - Bump" begin
    # The accept–reject draw of the bump: every velocity lies in the proposal interval `[-b, b]`
    # and every particle has the weight `1 / np`.
    params = Bump(seed = 1234)
    dist = ParticleDistribution(1, 1, 100)
    @test initialize!(dist, params) === dist
    @test all(==(1 / 100), dist.particles.w)
    @test all(abs.(dist.particles.v) .≤ params.b)
end

# The first form stores the weight once, as the per-particle parameter `w`, a `1 × N` matrix beside
# the matrix of the variables `x`, `v` and `z`. The second form wraps any list, one with `w` as a
# variable included.
@testset "the weight is a per-particle parameter" begin
    dist = ParticleDistribution(1, 2, 5)
    @test size(dist) == (3, 5)
    @test size(dist.particles.list) == (3, 5)
    @test keys(dist.particles.indices) == (:v, :x, :z)
    @test :w ∉ keys(dist.particles.indices)
    @test dist.particles.w isa Matrix{Float64}
    @test size(dist.particles.w) == (1, 5)
    @test size(dist.particles[2].w) == (1,)

    # A write `w[1, n] = …`, as the examples do, changes the weight of particle `n` and no variable.
    dist.particles.w[1, 3] = 0.5
    @test dist.particles[3].w == [0.5]
    @test dist.particles.w == [0.0 0.0 0.5 0.0 0.0]
    @test all(iszero, dist.particles.list)

    # The second form keeps a list with `w` as a variable row.
    wvar = particle_distribution(Float64, 4)
    @test size(wvar) == (3, 4)
    @test :w in keys(wvar.particles.indices)
    @test size(wvar.particles.w) == (1, 4)

    # An example gives the same particles on the first form as on the second form with a list that
    # holds `w` as a variable row.
    for example in (ShiftedNormalV((-5.0, 5.0), 2.0; seed = 1),
        DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 2.0, seed = 1))
        new = initialize!(ParticleDistribution(1, 1, 200), example)
        old = initialize!(particle_distribution(Float64, 200), example)
        @test new.particles.x == old.particles.x
        @test new.particles.v == old.particles.v
        @test new.particles.w == old.particles.w
        @test sum(new.particles.w) ≈ 1
    end

    # The edges: no particle, one particle, and a caller's per-particle parameter beside `w`.
    empty = ParticleDistribution(1, 1, 0)
    @test size(empty) == (2, 0)
    @test size(empty.particles.w) == (1, 0)

    one_particle = ParticleDistribution(1, 1, 1)
    @test one_particle.particles[1].w == [0.0]

    charged = ParticleDistribution(1, 1, 3; particle_parameters = (q = [1.0 2.0 3.0],))
    @test charged.particles.q == [1.0 2.0 3.0]
    @test charged.particles.w == zeros(1, 3)
    @test charged.particles[2].q == [2.0]

    @test_throws r"^ArgumentError: ParticleDistribution sets the per-particle parameter w" ParticleDistribution(
        1, 1, 3; particle_parameters = (w = ones(1, 3),))

    @test_throws r"^ArgumentError: ParticleDistribution sets the variables x, v, and z" ParticleDistribution(
        1, 1, 3; variables = (x = 1:1,))

    @test ParticleDistribution(1, 1, 3; parameters = (m = 2.0,)).particles.m == 2.0
end
