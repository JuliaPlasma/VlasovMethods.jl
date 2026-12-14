"""
    density(example::VlasovExample, v) -> Real

Evaluate the analytical velocity density of `example` at velocity `v` (a scalar in 1D or a
two-component tuple or vector in 2D).
"""
function density end

@doc raw"""
    AnisotropicBiMaxwellian(σ1², σ2²; mean = (0, 0), angle = 0, seed = 20261107)

The shifted and rotated bi-Maxwellian of principal variances `σ1²` and `σ2²`, mean velocity
`mean`, and counter-clockwise rotation angle `angle` (in radians):

```math
f(v) = \frac{1}{2 \pi \sigma_1 \sigma_2}
  \exp\left(-\frac{z_1^2}{2 \sigma_1^2} - \frac{z_2^2}{2 \sigma_2^2}\right) ,
\qquad z = R(\theta)^{\mathsf{T}}(v - \mu) ,
```

where ``R(\theta) = \begin{pmatrix}\cos\theta & -\sin\theta \\ \sin\theta & \cos\theta\end{pmatrix}``,
giving covariance ``\Sigma = R(\theta)\operatorname{diag}(\sigma_1^2, \sigma_2^2)R(\theta)^{\mathsf{T}}``
with off-diagonal component ``T_{12} = \tfrac{1}{2}(\sigma_1^2 - \sigma_2^2)\sin(2\theta)``.
At the Maxwell molecules of `γ = 0`, with `ν = 1` and weights that sum to one, the traceless
anisotropy tensor (both ``T_{11} - T_{22}`` and ``T_{12}``) decays at the rate `8`, which
`scripts/reference_forms.jl` derives from the moment equations.

`initialize!` fills the two velocity components of a `ParticleDistribution` with a sample of `f`
drawn from `Random.MersenneTwister(seed)`, one stream of `N` normal variates per principal axis
rotated by `angle` and shifted by `mean`, so that the same seed gives the same sample within one
Julia version. The positions are not touched, and the weights are set to `1/N`. Non-positive or
non-finite variances, a `mean` of length other than two or with non-finite components, or a
non-finite `angle` throw an `ArgumentError`, and an `initialize!` of a distribution whose
velocities are not two components throws a `DimensionMismatch`.
"""
struct AnisotropicBiMaxwellian{T <: Real} <: VlasovExample
    variance_one::T
    variance_two::T
    mean::NTuple{2, T}
    angle::T
    seed::Int

    function AnisotropicBiMaxwellian(variance_one::Real, variance_two::Real;
            mean = nothing, angle = nothing, seed::Integer = 20261107)
        _check_variance(variance_one, "σ1²")
        _check_variance(variance_two, "σ2²")
        T0 = promote_type(typeof(variance_one), typeof(variance_two))
        m = mean === nothing ? (zero(T0), zero(T0)) : mean
        θ = angle === nothing ? zero(T0) : angle
        m isa Union{Tuple, AbstractVector} || throw(ArgumentError(
            "mean must be a 2-component Tuple or AbstractVector of Real numbers, got $(typeof(m))"))
        length(m) == 2 || throw(ArgumentError(
            "mean must have 2 components, got $(length(m))"))
        m1, m2 = m
        (m1 isa Real && m2 isa Real) || throw(ArgumentError(
            "mean components must be Real, got ($(typeof(m1)), $(typeof(m2)))"))
        _check_mean(m1, "mean[1]")
        _check_mean(m2, "mean[2]")
        (θ isa Real && isfinite(θ)) || throw(ArgumentError("angle must be finite, got $θ"))
        T = promote_type(T0, typeof(m1), typeof(m2), typeof(θ))
        new{T}(T(variance_one), T(variance_two), (T(m1), T(m2)), T(θ), seed)
    end
end

# The 2D reference cases of `src/examples/` fill two velocity components. A distribution of one
# velocity component cannot hold them, and one of three would keep its third component at zero,
# which reads as a temperature of zero: both are refused before any draw.
@noinline function _throw_velocity_dimension(vdim)
    throw(DimensionMismatch("the 2D reference cases fill two velocity components, and this " *
                            "distribution has $vdim"))
end
function _check_velocity_dimension(v::AbstractMatrix)
    size(v, 1) == 2 || _throw_velocity_dimension(size(v, 1))
    return nothing
end

# The variances and the means of a reference case are the numbers its density is defined by: a
# variance is positive and finite, because `sqrt` of a negative one fills the sample with `NaN` and
# a non-finite one with `Inf` or `NaN`, and a mean is finite, because the draw adds it to every
# velocity component of its distribution.
function _check_variance(variance::Real, which)
    isfinite(variance) && variance > 0 ||
        throw(ArgumentError("$which must be positive and finite, got $variance"))
    return nothing
end
function _check_mean(mean::Real, which)
    isfinite(mean) ||
        throw(ArgumentError("$which must be finite, got $mean"))
    return nothing
end

function _unpack_2d_velocity(v, name::AbstractString)
    v isa Union{Tuple, AbstractVector} || throw(ArgumentError(
        "$name requires a 2-component Tuple or AbstractVector of Real velocities, got $(typeof(v))"))
    length(v) == 2 || throw(DimensionMismatch(
        "$name requires a 2D velocity, got length $(length(v))"))
    v1, v2 = v
    (v1 isa Real && v2 isa Real) || throw(ArgumentError(
        "$name requires Real velocity components, got ($(typeof(v1)), $(typeof(v2)))"))
    return v1, v2
end

function density(params::AnisotropicBiMaxwellian{P}, v) where {P}
    v1_raw, v2_raw = _unpack_2d_velocity(v, "density for AnisotropicBiMaxwellian")
    T = float(promote_type(P, typeof(v1_raw), typeof(v2_raw)))
    σ1 = sqrt(T(params.variance_one))
    σ2 = sqrt(T(params.variance_two))
    d1 = T(v1_raw) - T(params.mean[1])
    d2 = T(v2_raw) - T(params.mean[2])
    (isnan(d1) || isnan(d2)) && return T(NaN)
    (!isfinite(d1) || !isfinite(d2)) && return zero(T)
    s, c = sincos(T(params.angle))
    z1 = c * d1 + s * d2
    z2 = -s * d1 + c * d2
    u1 = z1 / σ1
    u2 = z2 / σ2
    return ((exp(-(u1 * u1 + u2 * u2) / T(2)) / (T(2) * T(π))) / σ1) / σ2
end

function initialize!(dist::ParticleDistribution, params::AnisotropicBiMaxwellian,
        ::SamplingMethod = NoSampling())
    v = dist.particles.v
    w = dist.particles.w
    _check_velocity_dimension(v)
    T = eltype(v)
    npart = size(v, 2)
    rng = MersenneTwister(params.seed)
    z1 = sqrt(float(params.variance_one)) .* randn(rng, npart)
    z2 = sqrt(float(params.variance_two)) .* randn(rng, npart)
    s, c = sincos(float(params.angle))
    u1 = float(params.mean[1])
    u2 = float(params.mean[2])
    @inbounds for k in 1:npart
        v[1, k] = T(u1 + c * z1[k] - s * z2[k])
        v[2, k] = T(u2 + s * z1[k] + c * z2[k])
    end
    npart > 0 && (w[1, :] .= inv(T(npart)))
    return dist
end
