
"""
    ShiftedUniformDistribution(xdomain = (0.0, 1.0), vdomain = (-2.0, 2.0), shift = 2.0;
                               seed = 20261107)

The uniform distribution on `xdomain` in the position and on `vdomain` moved by `shift` in the
velocity.

`initialize!` draws the first position component uniform on `xdomain` and the first velocity
component uniform on `vdomain .+ shift`, from `Random.MersenneTwister(seed)`, so that the same
seed gives the same sample within one Julia version. Each particle has the weight `1/N`. The other
components are not written.
"""
struct ShiftedUniformDistribution{XT, VT, ST} <: VlasovExample
    xdomain::XT
    vdomain::VT
    shift::ST
    seed::Int
    function ShiftedUniformDistribution(
            xdomain::XT = (0.0, 1.0), vdomain::VT = (-2.0, 2.0),
            shift::ST = 2.0; seed::Integer = 20261107) where {XT <: Tuple, VT <: Tuple, ST}
        new{XT, VT, ST}(xdomain, vdomain, shift, seed)
    end
end

function initialize!(dist::ParticleDistribution, params::ShiftedUniformDistribution,
        ::SamplingMethod = NoSampling())
    # number of particles
    npart = length(dist.particles)

    # random initial conditions
    rng = MersenneTwister(params.seed)
    x₀ = rand(rng, npart)    # sample uniform dist for x₀
    v₀ = rand(rng, npart)    # sample uniform dist for v₀

    # shift x₀ to domain
    x₀ .*= params.xdomain[end] - params.xdomain[begin]
    x₀ .+= params.xdomain[begin]

    # shift v₀ to domain
    v₀ .*= params.vdomain[end] - params.vdomain[begin]
    v₀ .+= params.vdomain[begin]

    # shift v₀ to the interval (domain[1] + shift, domain[2] + shift)
    v₀ .+= params.shift

    # write to particle distribution
    dist.particles.x[1, :] .= x₀
    dist.particles.v[1, :] .= v₀
    dist.particles.w[1, :] .= 1 / npart

    return dist
end
