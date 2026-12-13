
@doc raw"""
    BumpOnTail(; ε = 0.03, κ = 0.3, α = 0.1, σ = 0.5, v₀ = 4.5, seed = 20261107)

The bump-on-tail distribution of the reduced-order experiments,

```math
f(x, v) = \bigl(1 - \varepsilon \cos(\kappa x)\bigr) \,
  \frac{1}{\sqrt{2\pi}} \left( (1 - \alpha) \, e^{-v^2/2}
  + \frac{\alpha}{\sigma} \, e^{-(v - v_0)^2 / (2\sigma^2)} \right) ,
```

on the periodic interval ``[0, 2\pi/\kappa)``: a Maxwellian bulk and a fraction `α` of particles
in a beam of the mean velocity `v₀` and the width `σ`, with a perturbation of the amplitude `ε`
and the wave number `κ` in the density. The five parameters are promoted to one type.

`initialize!` fills a 1D1V distribution, by `AcceptRejectSampling()`, the default, or by
`ImportanceSampling()`; `draw!` describes both. The proposals come from a Sobol sequence, and
every random draw of the sampling from `Random.MersenneTwister(seed)`, so that the same seed gives
the same sample within one Julia version.
"""
struct BumpOnTail{T} <: VlasovExample
    ε::T    # amplitude of perturbation
    κ::T    # wave number of perturbation
    α::T    # fraction of particles in bump
    σ::T    # standard deviation of bump
    v₀::T   # offset velocity of bump
    seed::Int

    function BumpOnTail(; ε = 0.03, κ = 0.3, α = 0.1, σ = 0.5, v₀ = 4.5,
            seed::Integer = 20261107)
        T = promote_type(typeof(ε), typeof(κ), typeof(α), typeof(σ), typeof(v₀))
        new{T}(T(ε), T(κ), T(α), T(σ), T(v₀), seed)
    end
end

# x-part of distribution function
function fₓ(x::T, params::BumpOnTail) where {T}
    @unpack κ, ε = params
    @. (1 - ε * cos(κ*x))
end

function initialize!(dist::ParticleDistribution, params::BumpOnTail,
        sampling::SamplingMethod = AcceptRejectSampling())
    rng = MersenneTwister(params.seed)
    draw!(dist, fₓ, params, sampling, rng)
end

"""
    draw!(dist, fₓ, params::BumpOnTail, ::AcceptRejectSampling, rng)

Fill the 1D1V distribution `dist` with the bump-on-tail particles of `params`, and return it. Each
position is a Sobol proposal, uniform on `[0, 2π/κ]`, accepted with the probability
`fₓ(x)/(1 + ε)`, and each particle has the weight `2π/κ/N`. Each velocity is drawn from the bulk
`N(0, 1)` by the inverse CDF, and moved into the tail, `σv + v₀`, with the probability `α`. The
accept–reject tests and the choices of bulk or tail draw from `rng`.
"""
function draw!(dist::ParticleDistribution{<:Any, 1, 1}, fₓ::Base.Callable,
        params::BumpOnTail, ::AcceptRejectSampling, rng::AbstractRNG)
    @unpack ε, κ, α, σ, v₀ = params

    # number of particles
    N = length(dist.particles)

    # Sobol sampling
    s = SobolSeq(2)
    skip(s, 2N)

    n = 1
    while n < N+1
        ###
        y = Sobol.next!(s)
        x₀ = y[1]*2π/κ  # proposal, uniform

        # accept-reject in x
        if rand(rng) > ((fₓ(x₀, params))/(1 + ε))
            continue                            # reject
        end
        dist.particles.x[1, n] = x₀                               # accept
        dist.particles.w[1, n] = 2π / κ / N

        # inverse CDF sampling in v
        vₛ = 2y[2] - 1
        dist.particles.v[1, n] = √2 * erfinv(vₛ)  # draw from bulk
        if rand(rng) > 1-α
            dist.particles.v[1, n] = dist.particles.v[1, n] * σ + v₀  # draw from tail
        end
        n = n+1
    end

    return dist
end

"""
    draw!(dist, fₓ, params::BumpOnTail, ::ImportanceSampling, rng)

Fill the 1D1V distribution `dist` with the bump-on-tail particles of `params`, and return it. Each
position is a Sobol proposal, uniform on `[0, 2π/κ]`, with the weight `fₓ(x)·2π/κ/N`. The
velocities are drawn as for `AcceptRejectSampling`, with the choices of bulk or tail from `rng`.
"""
function draw!(dist::ParticleDistribution{<:Any, 1, 1}, fₓ::Base.Callable,
        params::BumpOnTail, ::ImportanceSampling, rng::AbstractRNG)
    @unpack κ, ε, α, v₀, σ = params

    # number of particles
    N = length(dist.particles)

    # Sobol sampling
    s = SobolSeq(2)
    skip(s, 2N)

    n = 1
    while n < N+1
        ###
        y = Sobol.next!(s)
        x₀ = y[1] * 2π / κ  # proposal, uniform

        # importance sampling in x
        dist.particles.x[1, n] = x₀
        dist.particles.w[1, n] = fₓ(x₀, params) .* 2π ./ κ ./ N    # *L is equivalent to 1/(1/L) i.e. uniform proposal. f is NOT normalized!

        # inverse CDF sampling in v
        vₛ = 2y[2] - 1
        dist.particles.v[1, n] = √2 * erfinv(vₛ)  # draw from bulk
        if rand(rng) > 1-α
            dist.particles.v[1, n] = dist.particles.v[1, n]*σ + v₀  # draw from tail
        end
        n = n+1
    end

    return dist
end
