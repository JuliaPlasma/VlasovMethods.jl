"""
    ShiftedNormalV(domain = (-5.0, 5.0), shift = 2.0; seed = 20261107)

The normal distribution of the mean `shift` and the variance one in the first velocity component,
on positions uniform in `domain`.

`initialize!` draws the first position component uniform on `domain` and the first velocity
component from the normal distribution of the mean `shift`. Each particle has the weight `1/N`.
The other components are not written.

The draws come from `Random.MersenneTwister(seed)`, so that the same seed gives the same sample
within one Julia version. The positions and the velocities are independent draws.
"""
struct ShiftedNormalV{DT, ST} <: VlasovExample
    domain::DT      # domain for x-dist
    shift::ST       # shift for v-dist
    seed::Int
    function ShiftedNormalV(domain::DT = (-5.0, 5.0), shift::ST = 2.0;
            seed::Integer = 20261107) where {DT <: Tuple, ST}
        new{DT, ST}(domain, shift, seed)
    end
end

function initialize!(dist::ParticleDistribution, params::ShiftedNormalV, ::SamplingMethod = NoSampling())
    # number of particles
    npart = length(dist.particles)

    # random initial conditions
    rng = MersenneTwister(params.seed)
    x₀ = rand(rng, npart)    # sample uniform dist for x₀
    v₀ = randn(rng, npart)   # sample normal dist for v₀

    # shift x₀ to domain
    x₀ .*= params.domain[end] - params.domain[begin]
    x₀ .+= params.domain[begin]

    # shift the mean of v₀ to shift
    v₀ .+= params.shift

    # write to particle distribution
    dist.particles.x[1, :] .= x₀
    dist.particles.v[1, :] .= v₀
    dist.particles.w[1, :] .= 1 / npart

    return dist
end
