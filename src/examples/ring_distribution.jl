@doc raw"""
    RingDistribution(radius = 1.5, width = 0.3; seed = 20261107)

Two-dimensional Rosenbluth–MacDonald–Judd hollow-core ring distribution

```math
f(v) = C_{\mathrm{ring}} \exp\!\left(-\frac{(\lvert v \rvert - r_0)^2}{2\sigma^2}\right) ,
\qquad v \in \mathbb{R}^2 ,
```

with exact normalisation constant

```math
C_{\mathrm{ring}}^{-1} = 2\pi\sigma \left[
  \sigma \exp\!\left(-\frac{r_0^2}{2\sigma^2}\right)
  + r_0 \sqrt{\frac{\pi}{2}} \operatorname{erfc}\!\left(-\frac{r_0}{\sqrt{2}\,\sigma}\right)
\right] .
```

At `radius == 0`, this reduces to the normalised isotropic 2D Gaussian of variance `width^2`.

`initialize!` fills the two velocity components of a 2D `ParticleDistribution` by exact polar
sampling from `Random.MersenneTwister(seed)` and sets every weight to `1/N`. A negative or
non-finite `radius`, or a non-positive or non-finite `width`, throws an `ArgumentError`, and a
distribution whose velocities are not two components throws a `DimensionMismatch`.
"""
struct RingDistribution{T <: Real} <: VlasovExample
    radius::T
    width::T
    seed::Int

    function RingDistribution(radius::Real = 1.5, width::Real = 0.3;
            seed::Integer = 20261107)
        isfinite(radius) && radius ≥ 0 || throw(ArgumentError(
            "radius must be non-negative and finite, got $radius"))
        isfinite(width) && width > 0 || throw(ArgumentError(
            "width must be positive and finite, got $width"))
        T = float(promote_type(typeof(radius), typeof(width)))
        new{T}(T(radius), T(width), seed)
    end
end

function _ring_unit_normalization(a::T) where {T <: AbstractFloat}
    return exp(-(a * a) / T(2)) + a * sqrt(T(π) / T(2)) * erfc(-a / sqrt(T(2)))
end

function _ring_normalization(r0::Real, σ::Real)
    T = float(promote_type(typeof(r0), typeof(σ)))
    r0T, σT = T(r0), T(σ)
    return T(2) * T(π) * σT * σT * _ring_unit_normalization(r0T / σT)
end

function density(params::RingDistribution{P}, v) where {P}
    v1_raw, v2_raw = _unpack_2d_velocity(v, "density for RingDistribution")
    T = float(promote_type(P, typeof(v1_raw), typeof(v2_raw)))
    r0 = T(params.radius)
    σ = T(params.width)
    r = hypot(T(v1_raw), T(v2_raw))
    isnan(r) && return T(NaN)
    isfinite(r) || return zero(T)
    a = r0 / σ
    u = (r - r0) / σ
    if a ≥ one(T)
        z_over_a = exp(-(a * a) / T(2)) / a +
                   sqrt(T(π) / T(2)) * erfc(-a / sqrt(T(2)))
        num = exp(-(u * u) / T(2)) / (T(2) * T(π) * z_over_a)
        mr0, er0 = frexp(r0)
        mσ, eσ = frexp(σ)
        if !iszero(num)
            mnum, enum = frexp(num)
            return ldexp(mnum / (mr0 * mσ), enum - er0 - eσ)
        elseif isfinite(u)
            return exp(-(u * u) / T(2) - log(T(2) * T(π) * z_over_a) -
                       log(mr0 * mσ) - T(er0 + eσ) * log(T(2)))
        else
            return zero(T)
        end
    else
        z_unit = _ring_unit_normalization(a)
        num = exp(-(u * u) / T(2)) / (T(2) * T(π) * z_unit)
        mσ, eσ = frexp(σ)
        if !iszero(num)
            mnum, enum = frexp(num)
            return ldexp(mnum / (mσ * mσ), enum - 2 * eσ)
        elseif isfinite(u)
            return exp(-(u * u) / T(2) - log(T(2) * T(π) * z_unit) -
                       T(2) * (log(mσ) + T(eσ) * log(T(2))))
        else
            return zero(T)
        end
    end
end

# Exact radial sampler for p(r) ∝ r * exp(-(r - r0)^2 / (2σ^2)) on r >= 0.
# On [r0, ∞), r = r0 + σs decomposes into half-normal (weight r0*√(π/2)) plus Rayleigh (weight σ)
# with zero rejection. On [0, r0], s = (r0 - r)/σ ∈ [0, a] has density proportional to
# (a - s) * exp(-s^2 / 2), sampled by exact rejection from a triangle proposal for a <= 1 and a
# half-normal proposal for a > 1.
function _sample_ring_radius(rng::AbstractRNG, r0::Float64, σ::Float64)
    r0 == 0.0 && return σ * sqrt(2.0 * randexp(rng))
    a = r0 / σ
    w1 = r0 * sqrt(π / 2.0)
    w2 = σ
    wminus = if a < 1e-2
        a2 = a * a
        σ * a2 * (0.5 - a2 * (1.0 / 24.0 - a2 * (1.0 / 240.0 - a2 / 2688.0)))
    else
        r0 * sqrt(π / 2.0) * erf(a / sqrt(2.0)) + σ * expm1(-(a * a) / 2.0)
    end
    wtot = w1 + w2 + wminus
    u = rand(rng) * wtot
    if u < w1
        return r0 + σ * abs(randn(rng))
    elseif u < w1 + w2
        return r0 + σ * sqrt(2.0 * randexp(rng))
    elseif a ≤ 1.0
        while true
            s = a * (1.0 - sqrt(rand(rng)))
            if rand(rng) ≤ exp(-(s * s) / 2.0)
                return r0 - σ * s
            end
        end
    else
        while true
            s = abs(randn(rng))
            if s < a && rand(rng) ≤ 1.0 - s / a
                return r0 - σ * s
            end
        end
    end
end

function initialize!(dist::ParticleDistribution, params::RingDistribution,
        ::SamplingMethod = NoSampling())
    v = dist.particles.v
    w = dist.particles.w
    _check_velocity_dimension(v)
    T = eltype(v)
    npart = size(v, 2)
    rng = MersenneTwister(params.seed)
    r0 = Float64(params.radius)
    σ = Float64(params.width)
    @inbounds for α in 1:npart
        r = _sample_ring_radius(rng, r0, σ)
        θ = 2.0 * π * rand(rng)
        s, c = sincos(θ)
        v[1, α] = T(r * c)
        v[2, α] = T(r * s)
    end
    npart > 0 && (w[1, :] .= inv(T(npart)))
    return dist
end
