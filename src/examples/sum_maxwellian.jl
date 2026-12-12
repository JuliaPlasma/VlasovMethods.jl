"""
    SumMaxwellian(; mean_one = 0.0, var_one = 1.0, mean_two = 0.0, var_two = 2.0,
                    seed = 20261107)

The sum of two normal distributions of equal weight, of the means `mean_one` and `mean_two` and
the variances `var_one` and `var_two`, which are promoted to one type.

`initialize!` gives the first `N ÷ 2` particles velocities from the first normal distribution
and the others velocities from the second, in every velocity component, from
`Random.MersenneTwister(seed)`, so that the same seed gives the same sample within one Julia
version. Each particle has the weight `1/N`. The positions are not written.
"""
struct SumMaxwellian{T} <: VlasovExample
    mean_one::T
    var_one::T
    mean_two::T
    var_two::T
    seed::Int
    function SumMaxwellian(; mean_one = 0.0, var_one = 1.0, mean_two = 0.0, var_two = 2.0,
            seed::Integer = 20261107)
        T = promote_type(typeof(mean_one), typeof(var_one), typeof(mean_two), typeof(var_two))
        new{T}(T(mean_one), T(var_one), T(mean_two), T(var_two), seed)
    end
end

function initialize!(dist::ParticleDistribution, params::SumMaxwellian, ::SamplingMethod = NoSampling())
    # number of particles
    npart = length(dist.particles)
    vdim = size(dist.particles.v)[1]

    # random initial conditions
    rng = MersenneTwister(params.seed)
    v₀ = randn(rng, vdim, Int(floor(npart / 2)))   # sample normal dist for v₀
    v₁ = randn(rng, vdim, Int(ceil(npart / 2)))   # sample normal dist for v₁

    # adjust variance of the two distributions
    v₀ .*= sqrt(params.var_one)
    v₁ .*= sqrt(params.var_two)

    # adjust means of the two distributions
    v₀ .+= params.mean_one
    v₁ .+= params.mean_two

    v = hcat(v₀, v₁)

    # write to particle distribution
    dist.particles.v .= v
    dist.particles.w[1, :] .= 1 / npart

    return dist
end
