
"""
    NormalDistribution(domain = (0.0, 1.0); seed = 20261107)

Normal velocities on positions in `domain`.

`initialize!` draws `N` standard normal values of the first position component, shifts and scales
them into `[0, 1]` by the integer `ceil(maximum(abs, x))`, and maps that interval onto `domain`.
It then draws every velocity component from the standard normal distribution. Each particle has
the weight `1/N`. The other position components are not written.

The draws come from `Random.MersenneTwister(seed)`, so that the same seed gives the same sample
within one Julia version. The positions and the velocities are independent draws.
"""
struct NormalDistribution{DT} <: VlasovExample
    domain::DT
    seed::Int
    function NormalDistribution(domain::DT = (0.0, 1.0);
            seed::Integer = 20261107) where {DT <: Tuple}
        new{DT}(domain, seed)
    end
end

function initialize!(dist::ParticleDistribution, params::NormalDistribution, ::SamplingMethod = NoSampling())
    # number of particles
    npart = length(dist.particles)
    vsize = size(dist.particles.v)

    # random initial conditions
    rng = MersenneTwister(params.seed)
    x₀ = randn(rng, npart)
    v₀ = randn(rng, vsize)

    # shift x₀ to the interval [0,1]
    xmax = ceil(maximum(abs, x₀))
    x₀ .+= xmax
    x₀ ./= 2*xmax

    # shift x₀ to domain
    x₀ .*= params.domain[end] - params.domain[begin]
    x₀ .+= params.domain[begin]

    # write to particle distribution
    dist.particles.x[1, :] .= x₀
    dist.particles.v .= v₀
    dist.particles.w[1, :] .= 1 / npart

    return dist
end
