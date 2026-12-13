
@doc raw"""
    Bump(; a = 10.0, b = 0.5, seed = 20261107)

The smooth top hat of the half width `b` and the steepness `a` in the velocity,

```math
f(v) = \frac{1}{4b} \bigl( \tanh(a (v + b)) - \tanh(a (v - b)) \bigr) ,
```

which integrates to one. `initialize!` fills the velocities of a 1D1V distribution by
accept–reject sampling of proposals in ``[-b, b]``, as `draw!` describes, and does not write the
positions. The sample therefore follows ``f`` conditioned on ``[-b, b]``, without the tails of
``f`` beyond ``\pm b``. The proposals and the accept–reject tests draw from
`Random.MersenneTwister(seed)`, so that the same seed gives the same sample within one Julia
version. The two parameters are promoted to one type.
"""
struct Bump{T} <: VlasovExample
    a::T # steepness of bump
    b::T # width parameters
    seed::Int

    function Bump(; a = 10.0, b = 0.5, seed::Integer = 20261107)
        T = promote_type(typeof(a), typeof(b))
        new{T}(T(a), T(b), seed)
    end
end

# v-part of distribution function
function fᵥ(v::T, params::Bump) where {T}
    @unpack a, b = params
    @. (1/(4b) * (tanh(a * (v + b)) - tanh(a * (v - b)))) # normalised to integrate to 1.
end

function initialize!(dist::ParticleDistribution, params::Bump,
        sampling::SamplingMethod = AcceptRejectSampling())
    rng = MersenneTwister(params.seed)
    draw!(dist, fᵥ, params, sampling, rng)
end

"""
    draw!(dist, fᵥ, params::Bump, ::AcceptRejectSampling, rng)

Fill the velocities of the 1D1V distribution `dist` with the bump of `params`, and return it.
Each velocity is a uniform proposal on `[-b, b]`, accepted with the probability
`2b fᵥ(v) / 1.5`, and each particle has the weight `1/N`. The positions keep their values. The
proposals and the accept–reject tests draw from `rng`.
"""
function draw!(dist::ParticleDistribution{<:Any, 1, 1}, fᵥ::Base.Callable, params::Bump,
        ::AcceptRejectSampling, rng::AbstractRNG)
    @unpack a, b = params

    # number of particles
    N = length(dist.particles)

    n = 1
    while n < N+1
        y = (rand(rng) - 0.5) * 2 * b

        # accept-reject in v
        M = 1.5
        if rand(rng) > ((fᵥ(y, params))/(M / (2*b)))
            continue                            # reject
        end
        dist.particles.v[1, n] = y                             # accept
        dist.particles.w[1, n] = 1 / N

        n = n+1
    end

    return dist
end
