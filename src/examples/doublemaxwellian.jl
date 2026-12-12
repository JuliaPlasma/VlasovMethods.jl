"""
    DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 3.0, seed = 20261107)

Two normal distributions of the variance one and the means `+shift` and `-shift`, on positions
uniform in `domain`.

`initialize!` draws the first position component uniform on `domain`. The first `N ÷ 2`
particles take velocities from the normal distribution of the mean `+shift`, and the others from
the one of the mean `-shift`, in every velocity component. Each particle has the weight `1/N`.
The draws come from `Random.MersenneTwister(seed)`, so that the same seed gives the same sample
within one Julia version.
"""
struct DoubleMaxwellian{DT, ST} <: VlasovExample
    domain::DT      # domain for x-dist
    shift::ST       # shift away from 0 for both peaks of v-dist
    seed::Int
    function DoubleMaxwellian(; domain::DT = (-5.0, 5.0), shift::ST = 3.0,
            seed::Integer = 20261107) where {DT <: Tuple, ST}
        new{DT, ST}(domain, shift, seed)
    end
end

function initialize!(dist::ParticleDistribution, params::DoubleMaxwellian, ::SamplingMethod = NoSampling())
    # number of particles
    npart = length(dist.particles)
    vdim = size(dist.particles.v)[1]

    # random initial conditions
    rng = MersenneTwister(params.seed)
    x₀ = rand(rng, npart)    # sample uniform dist for x₀
    v₀ = randn(rng, vdim, Int(floor(npart / 2)))   # sample normal dist for v₀
    v₁ = randn(rng, vdim, Int(ceil(npart / 2)))   # sample normal dist for v₁

    # shift x₀ to domain
    x₀ .*= params.domain[end] - params.domain[begin]
    x₀ .+= params.domain[begin]

    # shift the means of v₀ and v₁ to +shift and -shift
    v₀ .+= params.shift
    v₁ .-= params.shift
    v = hcat(v₀, v₁)

    # write to particle distribution
    dist.particles.x[1, :] .= x₀
    dist.particles.v .= v
    dist.particles.w[1, :] .= 1 / npart

    return dist
end
