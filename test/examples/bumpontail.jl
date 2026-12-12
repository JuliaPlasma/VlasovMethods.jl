# `BumpOnTail` draws its accept–reject tests and its choices of bulk or tail from
# `Random.MersenneTwister(seed)` of its keyword `seed`, so that a sample depends on the seed alone
# and not on the state of the global generator, and its parameters are promoted to one type.

using Random
using Test
using VlasovMethods
using VlasovMethods: AcceptRejectSampling, ImportanceSampling

"The positions, velocities and weights of a sample of `example` of 1000 particles."
function sample(example, sampling)
    p = initialize!(ParticleDistribution(1, 1, 1000), example, sampling).particles
    return (x = copy(p.x), v = copy(p.v), w = copy(p.w))
end

@testset "BumpOnTail draws from its seed, $sampling" for sampling in (AcceptRejectSampling(),
    ImportanceSampling())
    # the state of the global generator does not reach the sample
    Random.seed!(1)
    first_sample = sample(BumpOnTail(), sampling)
    Random.seed!(2)
    @test sample(BumpOnTail(), sampling) == first_sample
    @test sample(BumpOnTail(seed = 7), sampling) == sample(BumpOnTail(seed = 7), sampling)
    @test sample(BumpOnTail(seed = 1), sampling).v !=
          sample(BumpOnTail(seed = 2), sampling).v
end

@testset "BumpOnTail promotes its parameters to one type" begin
    @test BumpOnTail(ε = 0.03f0) isa BumpOnTail{Float64}
    @test BumpOnTail(κ = 1) isa BumpOnTail{Float64}
    @test BumpOnTail(κ = 1).κ === 1.0
    @test BumpOnTail(ε = 0.03f0, κ = 0.3f0, α = 0.1f0, σ = 0.5f0, v₀ = 4.5f0) isa
          BumpOnTail{Float32}

    # the accept–reject sample of an integer wave number has the total weight `2π/κ`
    w = sample(BumpOnTail(κ = 1), AcceptRejectSampling()).w
    @test sum(w) ≈ 2π
end
