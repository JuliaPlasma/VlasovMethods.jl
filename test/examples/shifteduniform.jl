# `ShiftedUniformDistribution` draws from `Random.MersenneTwister(seed)` of its keyword `seed`, so
# that a sample depends on the seed alone and not on the state of the global generator.

using Random
using Test
using VlasovMethods

"The positions, velocities and weights of a sample of `example` of 1000 particles."
function sample(example)
    p = initialize!(ParticleDistribution(1, 1, 1000), example).particles
    return (x = copy(p.x), v = copy(p.v), w = copy(p.w))
end

@testset "ShiftedUniformDistribution draws from its seed" begin
    # the state of the global generator does not reach the sample
    Random.seed!(1)
    first_sample = sample(ShiftedUniformDistribution())
    Random.seed!(2)
    @test sample(ShiftedUniformDistribution()) == first_sample
    @test sample(ShiftedUniformDistribution(seed = 7)) ==
          sample(ShiftedUniformDistribution(seed = 7))
    one_sample = sample(ShiftedUniformDistribution(seed = 1))
    other_sample = sample(ShiftedUniformDistribution(seed = 2))
    @test one_sample.x != other_sample.x
    @test one_sample.v != other_sample.v
end
