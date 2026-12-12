
"""
    UniformDistribution(xdomain = (0.0, 1.0), vdomain = (-2.0, 2.0); seed = 20261107)

The uniform distribution on `xdomain × vdomain`.

`initialize!` draws the first position component uniform on `xdomain` and every velocity
component uniform on `vdomain`, from `Random.MersenneTwister(seed)`, so that the same seed gives
the same sample within one Julia version. Each particle has the weight `1/N`.
"""
struct UniformDistribution{XT, VT} <: VlasovExample
    xdomain::XT
    vdomain::VT
    seed::Int
    function UniformDistribution(xdomain::XT = (0.0, 1.0),
            vdomain::VT = (-2.0, 2.0); seed::Integer = 20261107) where {
            XT <: Tuple, VT <: Tuple}
        new{XT, VT}(xdomain, vdomain, seed)
    end
end

function initialize!(dist::ParticleDistribution, params::UniformDistribution, ::SamplingMethod = NoSampling())
    # number of particles
    vdim, npart = size(dist.particles.v)

    # random initial conditions
    rng = MersenneTwister(params.seed)
    x₀ = rand(rng, npart)
    v₀ = rand(rng, vdim, npart)

    # shift x₀ to domain
    x₀ .*= params.xdomain[end] - params.xdomain[begin]
    x₀ .+= params.xdomain[begin]

    # shift v₀ to domain
    v₀ .*= params.vdomain[end] - params.vdomain[begin]
    v₀ .+= params.vdomain[begin]

    # write to particle distribution
    dist.particles.x[1, :] .= x₀
    dist.particles.v .= v₀
    dist.particles.w[1, :] .= 1 / npart

    return dist
end
