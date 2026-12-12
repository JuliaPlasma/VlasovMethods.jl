# `Bump` draws its proposals and its accept–reject tests from `Random.MersenneTwister(seed)` of its
# keyword `seed`, so that a sample depends on the seed alone and not on the state of the global
# generator, and its parameters are promoted to one type.

using Random
using Test
using VlasovMethods

"The velocities and weights of a sample of `example` of 1000 particles."
function sample(example)
    p = initialize!(ParticleDistribution(1, 1, 1000), example).particles
    return (v = copy(p.v), w = copy(p.w))
end

@testset "Bump draws from its seed" begin
    # the state of the global generator does not reach the sample
    Random.seed!(1)
    first_sample = sample(Bump())
    Random.seed!(2)
    @test sample(Bump()) == first_sample
    @test sample(Bump(seed = 7)) == sample(Bump(seed = 7))
    @test sample(Bump(seed = 1)).v != sample(Bump(seed = 2)).v
end

@testset "Bump promotes its parameters to one type" begin
    @test Bump(a = 10.0f0) isa Bump{Float64}
    @test Bump(a = 10) isa Bump{Float64}
    @test Bump(a = 10).a === 10.0
    @test Bump(a = 10.0f0, b = 0.5f0) isa Bump{Float32}

    # every velocity of the sample of an integer steepness lies in the proposal interval `[-b, b]`
    @test all(abs.(sample(Bump(a = 10)).v) .≤ 0.5)
end
