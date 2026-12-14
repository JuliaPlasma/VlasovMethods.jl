@doc raw"""
    SkewedBimodal(weights, means, variances; seed = 20261107)
    SkewedBimodal(; weights = (0.7, 0.3), means = (-0.8, 1.8), variances = (0.55, 0.75),
                  seed = 20261107)

One-dimensional Gaussian mixture distribution

```math
f(v) = \sum_{k=1}^{K} \tilde{w}_k \, \frac{1}{\sqrt{2\pi\sigma_k^2}}
  \exp\!\left(-\frac{(v - \mu_k)^2}{2\sigma_k^2}\right) ,
\qquad \tilde{w}_k = \frac{w_k}{\sum_j w_j} ,
```

whose default parameters have non-zero bulk momentum, skewness (``\kappa_3 \ne 0``), and excess
kurtosis (``\kappa_4 \ne 0``) for testing conservative 1D Lenard–Bernstein / Dougherty collision
operators against the closed-form [`mehler_density`](@ref) solution.

`initialize!` fills the single velocity component of a 1D `ParticleDistribution` by stratified
component counts drawn from `Random.MersenneTwister(seed)` and sets every weight to `1/N`.
Empty or mismatched tuples, non-positive or non-finite weights or variances, and non-finite means
throw an `ArgumentError`.
"""
struct SkewedBimodal{K, T <: Real} <: VlasovExample
    weights::NTuple{K, T}
    means::NTuple{K, T}
    variances::NTuple{K, T}
    seed::Int

    function SkewedBimodal(weights::Tuple, means::Tuple, variances::Tuple;
            seed::Integer = 20261107)
        K = length(weights)
        K == length(means) == length(variances) || throw(ArgumentError(
            "SkewedBimodal requires equal tuple lengths for weights, means, and variances, " *
            "got $(length(weights)), $(length(means)), $(length(variances))"))
        K ≥ 1 || throw(ArgumentError(
            "SkewedBimodal requires at least one Gaussian component"))
        for k in 1:K
            wk, mk, vk = weights[k], means[k], variances[k]
            (wk isa Real && isfinite(wk) && wk > 0) || throw(ArgumentError(
                "weights[$k] must be positive and finite, got $wk"))
            (mk isa Real && isfinite(mk)) || throw(ArgumentError(
                "means[$k] must be finite, got $mk"))
            (vk isa Real && isfinite(vk) && vk > 0) || throw(ArgumentError(
                "variances[$k] must be positive and finite, got $vk"))
        end
        T = float(mapreduce(typeof, promote_type, (weights..., means..., variances...)))
        W = sum(T, weights)
        isfinite(W) && W > zero(T) || throw(ArgumentError(
            "total weight must be positive and finite, got $W"))
        w_norm = W == one(T) ? ntuple(k -> T(weights[k]), Val(K)) :
                 ntuple(k -> T(weights[k]) / W, Val(K))
        m_tup = ntuple(k -> T(means[k]), Val(K))
        v_tup = ntuple(k -> T(variances[k]), Val(K))
        new{K, T}(w_norm, m_tup, v_tup, seed)
    end
end

function SkewedBimodal(; weights = (0.7, 0.3), means = (-0.8, 1.8),
        variances = (0.55, 0.75), seed::Integer = 20261107)
    return SkewedBimodal(weights, means, variances; seed)
end

function density(params::SkewedBimodal{K, P}, v::Real) where {K, P}
    T = float(promote_type(P, typeof(v)))
    vt = T(v)
    inv_sqrt_2π = inv(sqrt(T(2) * T(π)))
    total = zero(T)
    for k in 1:K
        wk = T(params.weights[k])
        mk = T(params.means[k])
        σk = sqrt(T(params.variances[k]))
        z = (vt - mk) / σk
        total += (wk / σk) * exp(-(z * z) / T(2)) * inv_sqrt_2π
    end
    return total
end

function initialize!(dist::ParticleDistribution, params::SkewedBimodal{K},
        ::SamplingMethod = NoSampling()) where {K}
    v = dist.particles.v
    w = dist.particles.w
    size(v, 1) == 1 || throw(DimensionMismatch(
        "SkewedBimodal fills one velocity component, and this distribution has $(size(v, 1))"))
    T = eltype(v)
    npart = size(v, 2)
    rng = MersenneTwister(params.seed)
    cum_w = zero(Float64)
    start_idx = 1
    for k in 1:K
        cum_w += Float64(params.weights[k])
        end_idx = k == K ? npart : min(npart, round(Int, cum_w * npart))
        μk = Float64(params.means[k])
        σk = sqrt(Float64(params.variances[k]))
        @inbounds for α in start_idx:end_idx
            v[1, α] = T(μk + σk * randn(rng))
        end
        start_idx = end_idx + 1
    end
    npart > 0 && (w[1, :] .= inv(T(npart)))
    return dist
end
