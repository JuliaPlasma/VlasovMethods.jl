# `SumMaxwellian` draws from `Random.MersenneTwister(seed)` of its keyword `seed`, so that a sample
# depends on the seed alone and not on the state of the global generator, and its means and
# variances are promoted to one type.

using Random
using Test
using VlasovMethods

"The velocities and weights of a sample of `example` of 1000 particles."
function sample(example)
    p = initialize!(ParticleDistribution(1, 1, 1000), example).particles
    return (v = copy(p.v), w = copy(p.w))
end

@testset "SumMaxwellian draws from its seed" begin
    # the state of the global generator does not reach the sample
    Random.seed!(1)
    first_sample = sample(SumMaxwellian())
    Random.seed!(2)
    @test sample(SumMaxwellian()) == first_sample
    @test sample(SumMaxwellian(seed = 7)) == sample(SumMaxwellian(seed = 7))
    @test sample(SumMaxwellian(seed = 1)).v != sample(SumMaxwellian(seed = 2)).v
end

@testset "SumMaxwellian promotes its means and variances to one type" begin
    params = SumMaxwellian(mean_one = 0, var_two = 2.5)
    @test params isa SumMaxwellian{Float64}
    @test params.var_two === 2.5
    @test SumMaxwellian(var_one = 1.5f0) isa SumMaxwellian{Float64}
    @test SumMaxwellian(mean_one = 0.0f0, var_one = 1.0f0, mean_two = 0.0f0, var_two = 2.0f0) isa
          SumMaxwellian{Float32}
end
