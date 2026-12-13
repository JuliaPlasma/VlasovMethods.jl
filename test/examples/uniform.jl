# `UniformDistribution` draws from `Random.MersenneTwister(seed)` of its keyword `seed`, so that a
# sample depends on the seed alone and not on the state of the global generator.

using Random
using Test
using VlasovMethods

"The positions, velocities and weights of a sample of `example` of 1000 particles."
function sample(example)
    p = initialize!(ParticleDistribution(1, 1, 1000), example).particles
    return (x = copy(p.x), v = copy(p.v), w = copy(p.w))
end

@testset "UniformDistribution draws from its seed" begin
    # the state of the global generator does not reach the sample
    Random.seed!(1)
    first_sample = sample(UniformDistribution())
    Random.seed!(2)
    @test sample(UniformDistribution()) == first_sample
    @test sample(UniformDistribution(seed = 7)) == sample(UniformDistribution(seed = 7))
    one_sample = sample(UniformDistribution(seed = 1))
    other_sample = sample(UniformDistribution(seed = 2))
    @test one_sample.x != other_sample.x
    @test one_sample.v != other_sample.v
end
