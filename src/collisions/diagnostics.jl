# Unified 1D and 2D collision diagnostics for particle and B-spline distributions:
# weighted velocity moments and cumulants, relative entropy, discrete H-theorem increments,
# Fisher information, positivity metrics, analytical density errors, exponential decay rates,
# weighted 2D histograms, and exact Mehler-kernel and BKW benchmarks.

# ------------------------------------------------------------------------------
# Internal quadrature evaluation helpers
# ------------------------------------------------------------------------------

@inline function _spline_values_1d(sdist::SplineDistribution{DT, XD, 1}) where {DT, XD}
    q = sdist.quadrature
    return transpose(basis_values(q, 0)) * sdist.coefficients
end

@inline function _spline_values_and_deriv_1d(sdist::SplineDistribution{
        DT, XD, 1}) where {DT, XD}
    q = sdist.quadrature
    c = sdist.coefficients
    return transpose(basis_values(q, 0)) * c, transpose(basis_values(q, 1)) * c
end

@inline function _spline_values_2d(sdist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    Φ1 = basis_values(q1, 0)
    Φ2 = basis_values(q2, 0)
    return (transpose(Φ1) * sdist.coefficients) * Φ2
end

@inline function _spline_values_and_grads_2d(sdist::SplineDistribution{
        DT, XD, 2}) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    Φ1, dΦ1 = basis_values(q1, 0), basis_values(q1, 1)
    Φ2, dΦ2 = basis_values(q2, 0), basis_values(q2, 1)
    C = sdist.coefficients
    t1 = transpose(Φ1) * C
    F = t1 * Φ2
    D1 = (transpose(dΦ1) * C) * Φ2
    D2 = t1 * dΦ2
    return F, D1, D2
end

# ------------------------------------------------------------------------------
# Velocity moments (1D and 2D: raw arrays, ParticleDistribution, SplineDistribution)
# ------------------------------------------------------------------------------

"""
    velocity_moments(v::AbstractVector, w::AbstractVector) -> NamedTuple
    velocity_moments(v::AbstractMatrix, w::AbstractVector) -> NamedTuple
    velocity_moments(dist::ParticleDistribution) -> NamedTuple
    velocity_moments(sdist::SplineDistribution) -> NamedTuple

Weighted velocity moments and central cumulants in 1D or 2D, computed in the promoted
floating-point type of the inputs.

In 1D, returns `(mass, momentum, mean_velocity, energy, temperature, M3, M4, kappa3, kappa4)`
with total mass ``M = \\sum_\\alpha w_\\alpha``, bulk momentum ``P = \\sum_\\alpha w_\\alpha v_\\alpha``,
mean velocity ``u = P / M``, kinetic energy ``E = \\tfrac{1}{2} \\sum_\\alpha w_\\alpha v_\\alpha^2``,
temperature ``T = \\frac{1}{M} \\sum_\\alpha w_\\alpha c_\\alpha^2``, central moments
``M_k = \\frac{1}{M} \\sum_\\alpha w_\\alpha c_\\alpha^k`` (``c_\\alpha = v_\\alpha - u``),
and cumulants ``\\kappa_3 = M_3`` and ``\\kappa_4 = M_4 - 3 T^2``.

In 2D, returns `(mass, P1, P2, momentum, mean_velocity, energy, temperature, T11, T22, T12, M4)`
with `momentum = SVector(P1, P2)`, `mean_velocity = SVector(u1, u2)`,
``E = \\tfrac{1}{2} \\sum_\\alpha w_\\alpha |v_\\alpha|^2``,
``T_{ij} = \\frac{1}{M} \\sum_\\alpha w_\\alpha c_{i,\\alpha} c_{j,\\alpha}``,
isotropic temperature ``T = \\tfrac{1}{2}(T_{11} + T_{22})``, and
``M_4 = \\frac{1}{M} \\sum_\\alpha w_\\alpha |c_\\alpha|^4``.

For a `SplineDistribution`, moments are integrated on the distribution's quadrature grid.

# Throws

- `DimensionMismatch` on array size mismatch, non-2-row matrix input, or velocity dimension
  other than 1 or 2.
- `ArgumentError` on empty inputs, non-finite velocities or spline values, or non-positive or
  non-finite total mass.
"""
function velocity_moments(v::AbstractVector{<:Real}, w::AbstractVector{<:Real})
    Base.require_one_based_indexing(v, w)
    length(v) == length(w) || throw(DimensionMismatch(
        "velocity_moments: v has $(length(v)) particles, w has $(length(w)) weights"))
    isempty(w) && throw(ArgumentError("velocity_moments requires at least one particle"))

    T = float(promote_type(eltype(v), eltype(w)))
    mass = zero(T)
    εmass = zero(T)
    v_max = zero(T)
    @inbounds for k in eachindex(w)
        wk = T(w[k])
        mass, εmass = compensated_summation(mass, wk, εmass)
        av = abs(T(v[k]))
        if av > v_max
            v_max = av
        end
    end
    isfinite(mass) && mass > zero(T) || throw(ArgumentError(
        "total weight must be positive and finite, got $mass"))
    all(isfinite, v) || throw(ArgumentError(
        "velocity_moments requires finite velocities"))

    u = zero(T)
    εu = zero(T)
    s_v2 = zero(T)
    εv2 = zero(T)
    if v_max > zero(T)
        @inbounds for k in eachindex(w)
            wn = T(w[k]) / mass
            vk = T(v[k])
            u, εu = compensated_summation(u, wn * vk, εu)
            sv = vk / v_max
            s_v2, εv2 = compensated_summation(s_v2, wn * (sv * sv), εv2)
        end
    end
    P = mass * u
    energy = v_max > zero(T) ? ((mass / T(2)) * v_max) * (s_v2 * v_max) : zero(T)

    c_scale = zero(T)
    @inbounds for k in eachindex(w)
        ac = abs(T(v[k]) - u)
        if ac > c_scale
            c_scale = ac
        end
    end
    temp = zero(T)
    M3 = zero(T)
    M4 = zero(T)
    kappa4 = zero(T)
    if c_scale > zero(T)
        m2_s = zero(T)
        εm2 = zero(T)
        m3_s = zero(T)
        εm3 = zero(T)
        m4_s = zero(T)
        εm4 = zero(T)
        @inbounds for k in eachindex(w)
            wn = T(w[k]) / mass
            sc = (T(v[k]) - u) / c_scale
            sc2 = sc * sc
            m2_s, εm2 = compensated_summation(m2_s, wn * sc2, εm2)
            m3_s, εm3 = compensated_summation(m3_s, wn * sc2 * sc, εm3)
            m4_s, εm4 = compensated_summation(m4_s, wn * sc2 * sc2, εm4)
        end
        temp = (m2_s * c_scale) * c_scale
        M3 = ((m3_s * c_scale) * c_scale) * c_scale
        M4 = (((m4_s * c_scale) * c_scale) * c_scale) * c_scale
        kappa4_s = m4_s - T(3) * m2_s * m2_s
        kappa4 = (((kappa4_s * c_scale) * c_scale) * c_scale) * c_scale
    end
    kappa3 = M3
    return (
        mass = mass,
        momentum = P,
        mean_velocity = u,
        energy = energy,
        temperature = temp,
        M3 = M3,
        M4 = M4,
        kappa3 = kappa3,
        kappa4 = kappa4
    )
end

function velocity_moments(v::AbstractMatrix{<:Real}, w::AbstractVector{<:Real})
    Base.require_one_based_indexing(v, w)
    size(v, 1) == 2 || throw(DimensionMismatch(
        "velocity_moments for a velocity matrix requires 2 velocity rows, got $(size(v, 1))"))
    size(v, 2) == length(w) || throw(DimensionMismatch(
        "velocity_moments: v has $(size(v, 2)) particles, w has $(length(w)) weights"))
    isempty(w) && throw(ArgumentError("velocity_moments requires at least one particle"))

    T = float(promote_type(eltype(v), eltype(w)))
    mass = zero(T)
    εmass = zero(T)
    v_max = zero(T)
    @inbounds for k in eachindex(w)
        wk = T(w[k])
        mass, εmass = compensated_summation(mass, wk, εmass)
        av = max(abs(T(v[1, k])), abs(T(v[2, k])))
        if av > v_max
            v_max = av
        end
    end
    isfinite(mass) && mass > zero(T) || throw(ArgumentError(
        "total weight must be positive and finite, got $mass"))
    all(isfinite, v) || throw(ArgumentError(
        "velocity_moments requires finite velocities"))

    u1 = zero(T)
    εu1 = zero(T)
    u2 = zero(T)
    εu2 = zero(T)
    s_v2 = zero(T)
    εv2 = zero(T)
    if v_max > zero(T)
        @inbounds for k in eachindex(w)
            wn = T(w[k]) / mass
            v1 = T(v[1, k])
            v2 = T(v[2, k])
            u1, εu1 = compensated_summation(u1, wn * v1, εu1)
            u2, εu2 = compensated_summation(u2, wn * v2, εu2)
            sv1 = v1 / v_max
            sv2 = v2 / v_max
            s_v2, εv2 = compensated_summation(s_v2, wn * (sv1 * sv1 + sv2 * sv2), εv2)
        end
    end
    P1 = mass * u1
    P2 = mass * u2
    energy = v_max > zero(T) ? ((mass / T(2)) * v_max) * (s_v2 * v_max) : zero(T)

    c_scale = zero(T)
    @inbounds for k in eachindex(w)
        ac = max(abs(T(v[1, k]) - u1), abs(T(v[2, k]) - u2))
        if ac > c_scale
            c_scale = ac
        end
    end
    T11 = zero(T)
    T22 = zero(T)
    T12 = zero(T)
    M4 = zero(T)
    if c_scale > zero(T)
        m11_s = zero(T)
        ε11 = zero(T)
        m22_s = zero(T)
        ε22 = zero(T)
        m12_s = zero(T)
        ε12 = zero(T)
        m4_s = zero(T)
        εm4 = zero(T)
        @inbounds for k in eachindex(w)
            wn = T(w[k]) / mass
            sc1 = (T(v[1, k]) - u1) / c_scale
            sc2 = (T(v[2, k]) - u2) / c_scale
            sr2 = sc1 * sc1 + sc2 * sc2
            m11_s, ε11 = compensated_summation(m11_s, wn * (sc1 * sc1), ε11)
            m22_s, ε22 = compensated_summation(m22_s, wn * (sc2 * sc2), ε22)
            m12_s, ε12 = compensated_summation(m12_s, wn * (sc1 * sc2), ε12)
            m4_s, εm4 = compensated_summation(m4_s, wn * (sr2 * sr2), εm4)
        end
        T11 = (m11_s * c_scale) * c_scale
        T22 = (m22_s * c_scale) * c_scale
        T12 = (m12_s * c_scale) * c_scale
        M4 = (((m4_s * c_scale) * c_scale) * c_scale) * c_scale
    end
    return (
        mass = mass,
        P1 = P1,
        P2 = P2,
        momentum = SVector{2, T}(P1, P2),
        mean_velocity = SVector{2, T}(u1, u2),
        energy = energy,
        temperature = (T11 + T22) / T(2),
        T11 = T11,
        T22 = T22,
        T12 = T12,
        M4 = M4
    )
end

function velocity_moments(dist::ParticleDistribution{DT, XD, 1}) where {DT, XD}
    return velocity_moments(@view(dist.particles.v[1, :]), @view(dist.particles.w[1, :]))
end

function velocity_moments(dist::ParticleDistribution{DT, XD, 2}) where {DT, XD}
    return velocity_moments(dist.particles.v, @view(dist.particles.w[1, :]))
end

function velocity_moments(dist::ParticleDistribution{DT, XD, VD}) where {DT, XD, VD}
    throw(DimensionMismatch(
        "velocity_moments supports 1D and 2D velocity spaces, got vdim = $VD"))
end

function velocity_moments(sdist::SplineDistribution{DT, XD, 1}) where {DT, XD}
    q = sdist.quadrature
    x = quadrature_nodes(q)
    w = quadrature_weights(q)
    fv = _spline_values_1d(sdist)
    T = float(eltype(sdist.spline))

    f_scale = zero(T)
    v_max = zero(T)
    @inbounds for r in eachindex(x)
        f = T(fv[r])
        isfinite(f) || throw(ArgumentError(
            "velocity_moments requires finite spline values, got $f at v = $(x[r])"))
        af = abs(f)
        if af > f_scale
            f_scale = af
        end
        av = abs(T(x[r]))
        if av > v_max
            v_max = av
        end
    end
    mass_s = zero(T)
    if f_scale > zero(T)
        @inbounds for r in eachindex(x)
            mass_s += T(w[r]) * (T(fv[r]) / f_scale)
        end
    end
    mass = f_scale * mass_s
    isfinite(mass) && mass > zero(T) || throw(ArgumentError(
        "total mass must be positive and finite, got $mass"))

    u = zero(T)
    s_v2 = zero(T)
    if v_max > zero(T)
        @inbounds for r in eachindex(x)
            wn = T(w[r]) * ((T(fv[r]) / f_scale) / mass_s)
            vr = T(x[r])
            u += wn * vr
            sv = vr / v_max
            s_v2 += wn * (sv * sv)
        end
    end
    P = mass * u
    energy = v_max > zero(T) ? ((mass / T(2)) * v_max) * (s_v2 * v_max) : zero(T)

    c_scale = zero(T)
    @inbounds for r in eachindex(x)
        ac = abs(T(x[r]) - u)
        if ac > c_scale
            c_scale = ac
        end
    end
    temp = zero(T)
    M3 = zero(T)
    M4 = zero(T)
    kappa4 = zero(T)
    if c_scale > zero(T)
        m2_s = zero(T)
        m3_s = zero(T)
        m4_s = zero(T)
        @inbounds for r in eachindex(x)
            wn = T(w[r]) * ((T(fv[r]) / f_scale) / mass_s)
            sc = (T(x[r]) - u) / c_scale
            sc2 = sc * sc
            m2_s += wn * sc2
            m3_s += wn * sc2 * sc
            m4_s += wn * sc2 * sc2
        end
        temp = (m2_s * c_scale) * c_scale
        M3 = ((m3_s * c_scale) * c_scale) * c_scale
        M4 = (((m4_s * c_scale) * c_scale) * c_scale) * c_scale
        kappa4_s = m4_s - T(3) * m2_s * m2_s
        kappa4 = (((kappa4_s * c_scale) * c_scale) * c_scale) * c_scale
    end
    kappa3 = M3
    return (
        mass = mass,
        momentum = P,
        mean_velocity = u,
        energy = energy,
        temperature = temp,
        M3 = M3,
        M4 = M4,
        kappa3 = kappa3,
        kappa4 = kappa4
    )
end

function velocity_moments(sdist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    X1, X2 = quadrature_nodes(q1), quadrature_nodes(q2)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    F = _spline_values_2d(sdist)
    T = float(eltype(sdist.spline))

    f_scale = zero(T)
    v_max = zero(T)
    @inbounds for j in eachindex(X2)
        av2 = abs(T(X2[j]))
        if av2 > v_max
            v_max = av2
        end
        for i in eachindex(X1)
            f = T(F[i, j])
            isfinite(f) || throw(ArgumentError(
                "velocity_moments requires finite spline values, got $f at v = $((X1[i], X2[j]))"))
            af = abs(f)
            if af > f_scale
                f_scale = af
            end
        end
    end
    @inbounds for i in eachindex(X1)
        av1 = abs(T(X1[i]))
        if av1 > v_max
            v_max = av1
        end
    end
    mass_s = zero(T)
    if f_scale > zero(T)
        @inbounds for j in eachindex(X2)
            w2 = T(W2[j])
            for i in eachindex(X1)
                mass_s += (T(W1[i]) * w2) * (T(F[i, j]) / f_scale)
            end
        end
    end
    mass = f_scale * mass_s
    isfinite(mass) && mass > zero(T) || throw(ArgumentError(
        "total mass must be positive and finite, got $mass"))

    u1 = zero(T)
    u2 = zero(T)
    s_v2 = zero(T)
    if v_max > zero(T)
        @inbounds for j in eachindex(X2)
            v2 = T(X2[j])
            sv2 = v2 / v_max
            w2 = T(W2[j])
            for i in eachindex(X1)
                wn = (T(W1[i]) * w2) * ((T(F[i, j]) / f_scale) / mass_s)
                v1 = T(X1[i])
                sv1 = v1 / v_max
                u1 += wn * v1
                u2 += wn * v2
                s_v2 += wn * (sv1 * sv1 + sv2 * sv2)
            end
        end
    end
    P1 = mass * u1
    P2 = mass * u2
    energy = v_max > zero(T) ? ((mass / T(2)) * v_max) * (s_v2 * v_max) : zero(T)

    c_scale = zero(T)
    @inbounds for i in eachindex(X1)
        ac1 = abs(T(X1[i]) - u1)
        if ac1 > c_scale
            c_scale = ac1
        end
    end
    @inbounds for j in eachindex(X2)
        ac2 = abs(T(X2[j]) - u2)
        if ac2 > c_scale
            c_scale = ac2
        end
    end
    T11 = zero(T)
    T22 = zero(T)
    T12 = zero(T)
    M4 = zero(T)
    if c_scale > zero(T)
        m11_s = zero(T)
        m22_s = zero(T)
        m12_s = zero(T)
        m4_s = zero(T)
        @inbounds for j in eachindex(X2)
            sc2 = (T(X2[j]) - u2) / c_scale
            w2 = T(W2[j])
            for i in eachindex(X1)
                wn = (T(W1[i]) * w2) * ((T(F[i, j]) / f_scale) / mass_s)
                sc1 = (T(X1[i]) - u1) / c_scale
                sr2 = sc1 * sc1 + sc2 * sc2
                m11_s += wn * (sc1 * sc1)
                m22_s += wn * (sc2 * sc2)
                m12_s += wn * (sc1 * sc2)
                m4_s += wn * (sr2 * sr2)
            end
        end
        T11 = (m11_s * c_scale) * c_scale
        T22 = (m22_s * c_scale) * c_scale
        T12 = (m12_s * c_scale) * c_scale
        M4 = (((m4_s * c_scale) * c_scale) * c_scale) * c_scale
    end
    return (
        mass = mass,
        P1 = P1,
        P2 = P2,
        momentum = SVector{2, T}(P1, P2),
        mean_velocity = SVector{2, T}(u1, u2),
        energy = energy,
        temperature = (T11 + T22) / T(2),
        T11 = T11,
        T22 = T22,
        T12 = T12,
        M4 = M4
    )
end

function velocity_moments(sdist::SplineDistribution{DT, XD, VD}) where {DT, XD, VD}
    throw(DimensionMismatch(
        "velocity_moments supports 1D and 2D spline distributions, got vdim = $VD"))
end

# ------------------------------------------------------------------------------
# Relative entropy, discrete H-theorem residual, Fisher information,
# positivity metrics, and density errors
# ------------------------------------------------------------------------------

@doc raw"""
    relative_entropy(sdist::SplineDistribution) -> Real
    relative_entropy(sdist::SplineDistribution, eq_func) -> Real

The relative entropy (Kullback–Leibler divergence)

```math
H(f_s \mid M) = \int_\Omega f_s(v) \log\!\left(\frac{\lvert f_s(v) \rvert}{M(v)}\right) \mathrm{d}v ,
```

evaluated on the quadrature grid of `sdist` in 1D or 2D. With one argument, ``M`` is the
moment-matched Maxwellian of the same mass, mean velocity, and scalar temperature as `sdist`,
where ``H(f_s \mid M) = S_h(f_s) - S_h(M)`` vanishes identically on a Maxwellian. With two
arguments, `eq_func(v)` supplies the positive reference density at each quadrature node (taking a
scalar in 1D and a two-tuple in 2D).

# Throws

- `DomainError` when `f_s` is zero or non-finite at a quadrature node, when the reference density
  is non-positive or non-finite, or when the moment-matched mass or temperature is non-positive.
- `DimensionMismatch` when `sdist` is not 1D or 2D.
"""
function relative_entropy(sdist::SplineDistribution{DT, XD, 1}) where {DT, XD}
    q = sdist.quadrature
    x = quadrature_nodes(q)
    w = quadrature_weights(q)
    fv = _spline_values_1d(sdist)
    T = float(eltype(sdist.spline))

    f_scale = zero(T)
    @inbounds for r in eachindex(x)
        f = T(fv[r])
        _check_log_defined(f, x[r])
        af = abs(f)
        if af > f_scale
            f_scale = af
        end
    end
    mass_s = zero(T)
    εmass = zero(T)
    @inbounds for r in eachindex(x)
        mass_s, εmass = compensated_summation(mass_s, T(w[r]) * (T(fv[r]) / f_scale), εmass)
    end
    mass = f_scale * mass_s
    isfinite(mass) && mass > zero(T) || throw(DomainError(
        mass, "relative_entropy requires positive finite total mass"))

    u = zero(T)
    εu = zero(T)
    @inbounds for r in eachindex(x)
        u, εu = compensated_summation(
            u, T(w[r]) * ((T(fv[r]) / f_scale) / mass_s) *
               T(x[r]), εu)
    end
    s2 = zero(T)
    εs2 = zero(T)
    @inbounds for r in eachindex(x)
        c = T(x[r]) - u
        s2, εs2 = compensated_summation(
            s2, T(w[r]) * ((T(fv[r]) / f_scale) / mass_s) * (c * c), εs2)
    end
    temp = s2
    isfinite(temp) && temp > zero(T) || throw(DomainError(
        temp, "relative_entropy requires positive finite temperature"))

    log_pref_norm = -(log(T(2) * T(π)) + log(temp)) / T(2)
    inv_σ = inv(sqrt(temp))
    H_norm = zero(T)
    εH = zero(T)
    @inbounds for r in eachindex(x)
        fn = (T(fv[r]) / f_scale) / mass_s
        z = (T(x[r]) - u) * inv_σ
        log_M_norm = log_pref_norm - (z * z) / T(2)
        H_norm, εH = compensated_summation(
            H_norm, T(w[r]) * fn * (log(abs(fn)) - log_M_norm), εH)
    end
    return mass * H_norm
end

function relative_entropy(sdist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    X1, X2 = quadrature_nodes(q1), quadrature_nodes(q2)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    F = _spline_values_2d(sdist)
    T = float(eltype(sdist.spline))

    f_scale = zero(T)
    @inbounds for j in eachindex(X2)
        for i in eachindex(X1)
            f = T(F[i, j])
            _check_log_defined(f, (X1[i], X2[j]))
            af = abs(f)
            if af > f_scale
                f_scale = af
            end
        end
    end
    mass_s = zero(T)
    εmass = zero(T)
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        for i in eachindex(X1)
            mass_s, εmass = compensated_summation(
                mass_s, (T(W1[i]) * w2) * (T(F[i, j]) / f_scale), εmass)
        end
    end
    mass = f_scale * mass_s
    isfinite(mass) && mass > zero(T) || throw(DomainError(
        mass, "relative_entropy requires positive finite total mass"))

    u1 = zero(T)
    εu1 = zero(T)
    u2 = zero(T)
    εu2 = zero(T)
    @inbounds for j in eachindex(X2)
        v2 = T(X2[j])
        w2 = T(W2[j])
        for i in eachindex(X1)
            wn = (T(W1[i]) * w2) * ((T(F[i, j]) / f_scale) / mass_s)
            u1, εu1 = compensated_summation(u1, wn * T(X1[i]), εu1)
            u2, εu2 = compensated_summation(u2, wn * v2, εu2)
        end
    end
    s2 = zero(T)
    εs2 = zero(T)
    @inbounds for j in eachindex(X2)
        c2 = T(X2[j]) - u2
        w2 = T(W2[j])
        for i in eachindex(X1)
            c1 = T(X1[i]) - u1
            wn = (T(W1[i]) * w2) * ((T(F[i, j]) / f_scale) / mass_s)
            s2, εs2 = compensated_summation(s2, wn * (c1 * c1 + c2 * c2), εs2)
        end
    end
    temp = s2 / T(2)
    isfinite(temp) && temp > zero(T) || throw(DomainError(
        temp, "relative_entropy requires positive finite temperature"))

    log_pref_norm = -(log(T(2) * T(π)) + log(temp))
    inv_σ = inv(sqrt(temp))
    H_norm = zero(T)
    εH = zero(T)
    @inbounds for j in eachindex(X2)
        z2 = (T(X2[j]) - u2) * inv_σ
        w2 = T(W2[j])
        for i in eachindex(X1)
            fn = (T(F[i, j]) / f_scale) / mass_s
            z1 = (T(X1[i]) - u1) * inv_σ
            log_M_norm = log_pref_norm - (z1 * z1 + z2 * z2) / T(2)
            H_norm, εH = compensated_summation(
                H_norm, (T(W1[i]) * w2) * fn * (log(abs(fn)) - log_M_norm), εH)
        end
    end
    return mass * H_norm
end

function relative_entropy(sdist::SplineDistribution{DT, XD, VD}) where {DT, XD, VD}
    throw(DimensionMismatch(
        "relative_entropy supports 1D and 2D spline distributions, got vdim = $VD"))
end

function relative_entropy(sdist::SplineDistribution{DT, XD, 1}, eq_func) where {DT, XD}
    q = sdist.quadrature
    x = quadrature_nodes(q)
    w = quadrature_weights(q)
    fv = _spline_values_1d(sdist)
    T = float(eltype(sdist.spline))
    refs = [eq_func(T(xi)) for xi in x]
    @inbounds for r in eachindex(x)
        f0 = T(fv[r])
        _check_log_defined(f0, x[r])
        refs[r] isa Real || throw(ArgumentError(
            "reference density in relative_entropy must be Real, got $(typeof(refs[r]))"))
    end
    R = float(promote_type(T, _collection_eltype(refs)))

    H = zero(R)
    @inbounds for r in eachindex(x)
        f = R(fv[r])
        m = R(refs[r])
        (isfinite(m) && m > zero(R)) || throw(DomainError(
            m, "reference density in relative_entropy must be positive and finite at v = $(x[r])"))
        H += R(w[r]) * f * (log(abs(f)) - log(m))
    end
    return H
end

function relative_entropy(sdist::SplineDistribution{DT, XD, 2}, eq_func) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    X1, X2 = quadrature_nodes(q1), quadrature_nodes(q2)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    F = _spline_values_2d(sdist)
    T = float(eltype(sdist.spline))
    refs = [eq_func((T(X1[i]), T(X2[j]))) for i in eachindex(X1), j in eachindex(X2)]
    @inbounds for j in eachindex(X2)
        v2 = T(X2[j])
        for i in eachindex(X1)
            pt = (T(X1[i]), v2)
            _check_log_defined(T(F[i, j]), pt)
            refs[i, j] isa Real || throw(ArgumentError(
                "reference density in relative_entropy must be Real, got $(typeof(refs[i, j]))"))
        end
    end
    R = float(promote_type(T, _collection_eltype(refs)))

    H = zero(R)
    @inbounds for j in eachindex(X2)
        v2 = T(X2[j])
        w2 = R(W2[j])
        for i in eachindex(X1)
            pt = (T(X1[i]), v2)
            f = R(F[i, j])
            m = R(refs[i, j])
            (isfinite(m) && m > zero(R)) || throw(DomainError(
                m, "reference density in relative_entropy must be positive and finite at v = $pt"))
            H += R(W1[i]) * w2 * f * (log(abs(f)) - log(m))
        end
    end
    return H
end

function relative_entropy(sdist::SplineDistribution{DT, XD, VD}, eq_func) where {DT, XD, VD}
    throw(DimensionMismatch(
        "relative_entropy supports 1D and 2D spline distributions, got vdim = $VD"))
end

"""
    discrete_h_residual(S::AbstractVector; atol = 0) -> NamedTuple

Single-step entropy increments and monotonicity summary of an H-functional history `S`:
returns `(increments, max_increase, monotone)` where `increments[k] = S[k + 1] - S[k]`,
`max_increase = max(0, maximum(increments))` is the largest upward jump (zero when `S` is
non-increasing), and `monotone = max_increase <= atol`.

# Throws

- `ArgumentError` when `S` has fewer than two entries, contains non-finite values, or `atol` is
  negative or non-finite.
"""
function discrete_h_residual(S::AbstractVector{<:Real};
        atol::Real = zero(float(eltype(S))))
    length(S) ≥ 2 || throw(ArgumentError(
        "discrete_h_residual requires at least two entropy samples, got $(length(S))"))
    isfinite(atol) && atol ≥ 0 || throw(ArgumentError(
        "atol must be non-negative and finite, got $atol"))
    all(isfinite, S) || throw(ArgumentError(
        "discrete_h_residual requires finite entropy values"))

    T = float(eltype(S))
    n = length(S) - 1
    increments = Vector{T}(undef, n)
    idx = firstindex(S)
    max_inc = zero(T)
    @inbounds for k in 1:n
        Δ = T(S[idx + k]) - T(S[idx + k - 1])
        increments[k] = Δ
        if Δ > max_inc
            max_inc = Δ
        end
    end
    return (
        increments = increments,
        max_increase = max_inc,
        monotone = max_inc ≤ atol
    )
end

@doc raw"""
    fisher_information(sdist::SplineDistribution) -> Real

The discrete Fisher information

```math
I(f_s) = \int_\Omega \frac{\lvert \nabla_v f_s(v) \rvert^2}{\lvert f_s(v) \rvert} \, \mathrm{d}v ,
```

evaluated on the quadrature grid of `sdist` in 1D or 2D. For a Maxwellian of mass ``n`` and
temperature ``T`` in ``d`` dimensions, ``I(M) = n d / T``.

# Throws

- `DomainError` when `f_s` is zero or non-finite, or when `∇f_s` is non-finite, at any quadrature
  node.
- `DimensionMismatch` when `sdist` is not 1D or 2D.
"""
function fisher_information(sdist::SplineDistribution{DT, XD, 1}) where {DT, XD}
    q = sdist.quadrature
    x = quadrature_nodes(q)
    w = quadrature_weights(q)
    fv, dfv = _spline_values_and_deriv_1d(sdist)
    T = float(eltype(sdist.spline))

    I_val = zero(T)
    @inbounds for r in eachindex(x)
        f = T(fv[r])
        _check_log_defined(f, x[r])
        df = T(dfv[r])
        isfinite(df) || throw(DomainError(
            df, "non-finite spline derivative in fisher_information at v = $(x[r])"))
        I_val += T(w[r]) * (df * (df / abs(f)))
    end
    return I_val
end

function fisher_information(sdist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    X1, X2 = quadrature_nodes(q1), quadrature_nodes(q2)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    F, D1, D2 = _spline_values_and_grads_2d(sdist)
    T = float(eltype(sdist.spline))

    I_val = zero(T)
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        for i in eachindex(X1)
            f = T(F[i, j])
            _check_log_defined(f, (X1[i], X2[j]))
            g1 = T(D1[i, j])
            g2 = T(D2[i, j])
            (isfinite(g1) && isfinite(g2)) || throw(DomainError(
                (g1, g2),
                "non-finite spline derivative in fisher_information at v = $((X1[i], X2[j]))"))
            af = abs(f)
            I_val += T(W1[i]) * w2 * (g1 * (g1 / af) + g2 * (g2 / af))
        end
    end
    return I_val
end

function fisher_information(sdist::SplineDistribution{DT, XD, VD}) where {DT, XD, VD}
    throw(DimensionMismatch(
        "fisher_information supports 1D and 2D spline distributions, got vdim = $VD"))
end

@doc raw"""
    positivity_metrics(sdist::SplineDistribution) -> NamedTuple

Positivity diagnostics `(min_value, negative_mass_fraction)` of `sdist` evaluated on its
quadrature grid in 1D or 2D, where `min_value` is ``\min_a f_s(v_a)`` and
`negative_mass_fraction` is ``\frac{1}{M} \int_\Omega \max(-f_s(v), 0)\,\mathrm{d}v`` with total
mass ``M = \int_\Omega f_s(v)\,\mathrm{d}v``.

# Throws

- `ArgumentError` when any quadrature value is non-finite or the total mass is not positive and
  finite.
- `DimensionMismatch` when `sdist` is not 1D or 2D.
"""
function positivity_metrics(sdist::SplineDistribution{DT, XD, 1}) where {DT, XD}
    q = sdist.quadrature
    w = quadrature_weights(q)
    fv = _spline_values_1d(sdist)
    T = float(eltype(sdist.spline))

    min_val = T(Inf)
    total_mass = zero(T)
    neg_mass = zero(T)
    @inbounds for r in eachindex(w)
        f = T(fv[r])
        isfinite(f) || throw(ArgumentError(
            "positivity_metrics requires finite spline values, got $f"))
        if f < min_val
            min_val = f
        end
        wr = T(w[r])
        total_mass += wr * f
        if f < zero(T)
            neg_mass += wr * (-f)
        end
    end
    isfinite(total_mass) && total_mass > zero(T) || throw(ArgumentError(
        "positivity_metrics requires positive finite total mass, got $total_mass"))
    return (min_value = min_val, negative_mass_fraction = neg_mass / total_mass)
end

function positivity_metrics(sdist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    F = _spline_values_2d(sdist)
    T = float(eltype(sdist.spline))

    min_val = T(Inf)
    total_mass = zero(T)
    neg_mass = zero(T)
    @inbounds for j in eachindex(W2)
        w2 = T(W2[j])
        for i in eachindex(W1)
            f = T(F[i, j])
            isfinite(f) || throw(ArgumentError(
                "positivity_metrics requires finite spline values, got $f"))
            if f < min_val
                min_val = f
            end
            wij = T(W1[i]) * w2
            total_mass += wij * f
            if f < zero(T)
                neg_mass += wij * (-f)
            end
        end
    end
    isfinite(total_mass) && total_mass > zero(T) || throw(ArgumentError(
        "positivity_metrics requires positive finite total mass, got $total_mass"))
    return (min_value = min_val, negative_mass_fraction = neg_mass / total_mass)
end

function positivity_metrics(sdist::SplineDistribution{DT, XD, VD}) where {DT, XD, VD}
    throw(DimensionMismatch(
        "positivity_metrics supports 1D and 2D spline distributions, got vdim = $VD"))
end

@doc raw"""
    density_errors(sdist::SplineDistribution, reference) -> NamedTuple

The ``L^1``, ``L^2``, and ``L^\infty`` errors `(L1, L2, Linf)` of `sdist` against the analytical
density callable `reference(v)` on the quadrature grid of `sdist` in 1D or 2D (`reference` takes
a scalar in 1D and a two-tuple in 2D).

# Throws

- `ArgumentError` when any spline or reference value on the quadrature grid is non-finite.
- `DimensionMismatch` when `sdist` is not 1D or 2D.
"""
function density_errors(sdist::SplineDistribution{DT, XD, 1}, reference) where {DT, XD}
    q = sdist.quadrature
    x = quadrature_nodes(q)
    w = quadrature_weights(q)
    fv = _spline_values_1d(sdist)
    T = float(eltype(sdist.spline))
    refs = [reference(T(xi)) for xi in x]
    @inbounds for r in eachindex(x)
        refs[r] isa Real || throw(ArgumentError(
            "density_errors requires Real reference values, got $(typeof(refs[r]))"))
    end
    R = float(promote_type(T, _collection_eltype(refs)))

    l1 = zero(R)
    scale = zero(R)
    ssq = zero(R)
    linf = zero(R)
    @inbounds for r in eachindex(x)
        f = R(fv[r])
        ref = R(refs[r])
        (isfinite(f) && isfinite(ref)) || throw(ArgumentError(
            "density_errors requires finite spline and reference values at v = $(x[r])"))
        err = abs(f - ref)
        wr = R(w[r])
        l1 += wr * err
        if err > zero(R)
            if err > scale
                ratio = scale / err
                ssq = ssq * (ratio * ratio) + wr
                scale = err
            else
                ratio = err / scale
                ssq += wr * (ratio * ratio)
            end
        end
        if err > linf
            linf = err
        end
    end
    return (L1 = l1, L2 = scale * sqrt(ssq), Linf = linf)
end

function density_errors(sdist::SplineDistribution{DT, XD, 2}, reference) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    X1, X2 = quadrature_nodes(q1), quadrature_nodes(q2)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    F = _spline_values_2d(sdist)
    T = float(eltype(sdist.spline))
    refs = [reference((T(X1[i]), T(X2[j]))) for i in eachindex(X1), j in eachindex(X2)]
    @inbounds for j in eachindex(X2)
        for i in eachindex(X1)
            refs[i, j] isa Real || throw(ArgumentError(
                "density_errors requires Real reference values, got $(typeof(refs[i, j]))"))
        end
    end
    R = float(promote_type(T, _collection_eltype(refs)))

    l1 = zero(R)
    scale = zero(R)
    ssq = zero(R)
    linf = zero(R)
    @inbounds for j in eachindex(X2)
        v2 = T(X2[j])
        w2 = R(W2[j])
        for i in eachindex(X1)
            pt = (T(X1[i]), v2)
            f = R(F[i, j])
            ref = R(refs[i, j])
            (isfinite(f) && isfinite(ref)) || throw(ArgumentError(
                "density_errors requires finite spline and reference values at v = $pt"))
            err = abs(f - ref)
            wij = R(W1[i]) * w2
            l1 += wij * err
            if err > zero(R)
                if err > scale
                    ratio = scale / err
                    ssq = ssq * (ratio * ratio) + wij
                    scale = err
                else
                    ratio = err / scale
                    ssq += wij * (ratio * ratio)
                end
            end
            if err > linf
                linf = err
            end
        end
    end
    return (L1 = l1, L2 = scale * sqrt(ssq), Linf = linf)
end

function density_errors(sdist::SplineDistribution{DT, XD, VD}, reference) where {DT, XD, VD}
    throw(DimensionMismatch(
        "density_errors supports 1D and 2D spline distributions, got vdim = $VD"))
end

# ------------------------------------------------------------------------------
# Exponential decay rates
# ------------------------------------------------------------------------------

function _log_decay_rate(::Type{T}, t, g_iter, g0::T, threshold::Real) where {T}
    cutoff = T(threshold) * g0

    n = 0
    t_min = T(Inf)
    t_max = T(-Inf)
    y_sum = zero(T)
    for (ti, g) in zip(t, g_iter)
        τ = T(ti)
        if isfinite(τ) && isfinite(g) && g > zero(T) && g > cutoff
            n += 1
            if τ < t_min
                t_min = τ
            end
            if τ > t_max
                t_max = τ
            end
            y_sum += log(g)
        end
    end
    n ≥ 2 && t_max > t_min || return T(NaN)

    t_mid = t_min / T(2) + t_max / T(2)
    t_scale = max(t_max - t_mid, t_mid - t_min)
    s_sum = zero(T)
    for (ti, g) in zip(t, g_iter)
        τ = T(ti)
        if isfinite(τ) && isfinite(g) && g > zero(T) && g > cutoff
            s_sum += (τ - t_mid) / t_scale
        end
    end
    s_mean = s_sum / T(n)
    y_mean = y_sum / T(n)

    num = zero(T)
    den = zero(T)
    for (ti, g) in zip(t, g_iter)
        τ = T(ti)
        if isfinite(τ) && isfinite(g) && g > zero(T) && g > cutoff
            ds = (τ - t_mid) / t_scale - s_mean
            num += ds * (log(g) - y_mean)
            den += ds * ds
        end
    end
    den > zero(T) || return T(NaN)
    return -(num / den) / t_scale
end

"""
    decay_rate(t, series; threshold = 1e-12) -> Real

The exponential decay rate ``\\lambda`` of ``|y(t)|`` for a time series `series` at times `t`:
the negative least-squares slope of ``\\log |y_k|`` against ``t_k``, computed in the promoted
floating-point type of `t` and `series`.

Only finite samples with ``|y_k| > \\text{threshold} \\cdot |y_1|`` and ``|y_k| > 0`` enter the
fit, so samples near round-off equilibrium do not bias the slope. Returns `NaN` when fewer than
two samples pass the filter or when their times have zero spread.

# Throws

- `DimensionMismatch` when `t` and `series` do not have the same length.
- `ArgumentError` when `t` is empty or `threshold` is negative or non-finite.
"""
function decay_rate(t::AbstractVector{<:Real}, series::AbstractVector{<:Real};
        threshold::Real = 1e-12)
    length(t) == length(series) || throw(DimensionMismatch(
        "t and series must have equal lengths, got $(length(t)) and $(length(series))"))
    isempty(t) &&
        throw(ArgumentError("decay_rate requires at least one time sample"))
    isfinite(threshold) && threshold ≥ 0 || throw(ArgumentError(
        "threshold must be non-negative and finite, got $threshold"))

    T = float(promote_type(eltype(t), eltype(series)))
    g0 = abs(T(series[firstindex(series)]))
    return _log_decay_rate(T, t, (abs(T(y)) for y in series), g0, threshold)
end

"""
    anisotropy_decay_rate(t, T11, T22; threshold = 1e-12) -> Real

The exponential decay rate ``\\lambda`` of the temperature anisotropy ``|T_{11} - T_{22}|`` at the
times `t`: the negative least-squares slope of ``\\log |T_{11} - T_{22}|`` against `t`, computed
in the promoted floating-point type of the inputs.

Only finite samples with ``|T_{11}(t_k) - T_{22}(t_k)| > \\text{threshold} \\cdot |T_{11}(t_1) - T_{22}(t_1)|``
and positive anisotropy enter the fit, so samples near round-off isotropy do not bias the slope.
Returns `NaN` when fewer than two samples pass the filter or when their times have zero variance.

# Throws

- `DimensionMismatch` when `t`, `T11`, and `T22` do not have the same length.
- `ArgumentError` when the vectors are empty or `threshold` is negative or non-finite.
"""
function anisotropy_decay_rate(t::AbstractVector{<:Real}, T11::AbstractVector{<:Real},
        T22::AbstractVector{<:Real}; threshold::Real = 1e-12)
    length(t) == length(T11) == length(T22) || throw(DimensionMismatch(
        "t, T11, and T22 must have equal lengths, got $(length(t)), $(length(T11)), $(length(T22))"))
    isempty(t) &&
        throw(ArgumentError("anisotropy_decay_rate requires at least one time sample"))
    isfinite(threshold) && threshold ≥ 0 || throw(ArgumentError(
        "threshold must be non-negative and finite, got $threshold"))

    T = float(promote_type(eltype(t), eltype(T11), eltype(T22)))
    g0 = abs(T(T11[firstindex(T11)]) - T(T22[firstindex(T22)]))
    return _log_decay_rate(
        T, t, (abs(T(a) - T(b)) for (a, b) in zip(T11, T22)), g0, threshold)
end

# ------------------------------------------------------------------------------
# 2D particle histogram diagnostics
# ------------------------------------------------------------------------------

"""
    commensurate_bin_edges(extent, domain, lattice) -> StepRangeLen

Symmetric 1D histogram bin edges covering `[-domain, domain]` with bin width commensurate with a
uniform `lattice × lattice` particle grid on `[-extent, extent]^2`.

Setting the bin width to twice the initial lattice spacing ``h = 2 \\cdot \\frac{2 \\cdot \\text{extent}}{\\text{lattice} - 1}``
and using an even bin count ``n_{\\text{bins}} = 2 \\max(4, \\lceil \\text{domain} / h \\rceil)``
symmetric about zero places ``2 \\times 2`` lattice particles in each interior cell at ``t = 0``
and avoids moiré artefacts from odd bin counts on even lattices.

# Throws

- `ArgumentError` when `extent` or `domain` is not positive and finite, or when `lattice < 2`.
"""
function commensurate_bin_edges(extent::Real, domain::Real, lattice::Integer)
    isfinite(extent) && extent > 0 || throw(ArgumentError(
        "extent must be positive and finite, got $extent"))
    isfinite(domain) && domain > 0 || throw(ArgumentError(
        "domain must be positive and finite, got $domain"))
    lattice ≥ 2 || throw(ArgumentError("lattice must be at least 2, got $lattice"))

    T = float(promote_type(typeof(extent), typeof(domain)))
    dv = T(2) * T(extent) / T(lattice - 1)
    h = T(2) * dv
    half_bins = max(4, ceil(Int, T(domain) / h))
    half = T(half_bins) * h
    return range(-half, half; length = 2 * half_bins + 1)
end

"""
    weighted_histogram_2d(v, w, edges1, edges2) -> Matrix

The two-dimensional weighted particle density histogram of velocities `v` (`2 × N`) with weights
`w` (`N`) on the bin edges `edges1` and `edges2`.

Each cell ``(i, j)`` accumulates the weights of particles with finite velocity and weight inside
``[e_{1,i}, e_{1,i+1}) \\times [e_{2,j}, e_{2,j+1})`` (with the upper endpoints included in the last
bin along each axis) divided by the cell area ``(e_{1,i+1} - e_{1,i})(e_{2,j+1} - e_{2,j})``, so
the histogram integrates to the total weight of particles inside the grid.

# Throws

- `DimensionMismatch` when `v` does not have two rows or its column count differs from `length(w)`.
- `ArgumentError` when `edges1` or `edges2` has fewer than two elements, contains non-finite
  values, or is not strictly increasing.
"""
function weighted_histogram_2d(v::AbstractMatrix{<:Real}, w::AbstractVector{<:Real},
        edges1::AbstractVector{<:Real}, edges2::AbstractVector{<:Real})
    Base.require_one_based_indexing(v, w, edges1, edges2)
    size(v, 1) == 2 || throw(DimensionMismatch(
        "weighted_histogram_2d requires 2 velocity rows, got $(size(v, 1))"))
    size(v, 2) == length(w) || throw(DimensionMismatch(
        "v has $(size(v, 2)) particles, w has $(length(w)) weights"))
    length(edges1) ≥ 2 && length(edges2) ≥ 2 || throw(ArgumentError(
        "each edge vector must hold at least two edges"))
    all(isfinite, edges1) && all(isfinite, edges2) || throw(ArgumentError(
        "all bin edges must be finite"))
    all(i -> edges1[i] < edges1[i + 1], firstindex(edges1):(lastindex(edges1) - 1)) &&
    all(j -> edges2[j] < edges2[j + 1], firstindex(edges2):(lastindex(edges2) - 1)) ||
        throw(ArgumentError("bin edges must be strictly increasing"))

    T = float(promote_type(eltype(v), eltype(w), eltype(edges1), eltype(edges2)))
    n1 = length(edges1) - 1
    n2 = length(edges2) - 1
    H = zeros(T, n1, n2)
    e1_lo, e1_hi = edges1[firstindex(edges1)], edges1[lastindex(edges1)]
    e2_lo, e2_hi = edges2[firstindex(edges2)], edges2[lastindex(edges2)]

    @inbounds for k in eachindex(w)
        v1 = v[1, k]
        v2 = v[2, k]
        wk = w[k]
        isfinite(v1) && isfinite(v2) && isfinite(wk) || continue
        e1_lo ≤ v1 ≤ e1_hi && e2_lo ≤ v2 ≤ e2_hi || continue
        i = clamp(searchsortedlast(edges1, v1), 1, n1)
        j = clamp(searchsortedlast(edges2, v2), 1, n2)
        H[i, j] += T(wk)
    end
    @inbounds for j in 1:n2
        dv2 = T(edges2[j + 1]) - T(edges2[j])
        for i in 1:n1
            dv1 = T(edges1[i + 1]) - T(edges1[i])
            H[i, j] /= dv1 * dv2
        end
    end
    return H
end

# ------------------------------------------------------------------------------
# Exact analytical solutions: Mehler-kernel Dougherty & 2D BKW
# ------------------------------------------------------------------------------

@inline function _collection_eltype(c::AbstractArray)
    E = eltype(c)
    return isconcretetype(E) ? E :
           (isempty(c) ? Float64 : mapreduce(typeof, promote_type, c))
end
@inline _collection_eltype(c::Tuple) = isempty(c) ? Float64 :
                                       mapreduce(typeof, promote_type, c)

@doc raw"""
    mehler_density(v, t, weights, means, variances; ν = 1) -> Real
    mehler_density(ex::SkewedBimodal, v, t; ν = 1) -> Real

Exact solution of the 1D conservative Dougherty / Lenard–Bernstein equation
``\partial_t f = \nu \partial_v[\theta \partial_v f + (v - u) f]`` at velocity `v` and time `t`
for an initial Gaussian mixture ``f_0(v) = \sum_k \alpha_k \mathcal{N}(v; \mu_k, \sigma_k^2)``.

With conserved mixture mean ``u`` and variance ``\theta``, each component remains Gaussian with

```math
\mu_k(t) = u + e^{-\nu t}(\mu_k - u), \qquad
\sigma_k^2(t) = \theta + e^{-2\nu t}(\sigma_k^2 - \theta) ,
```

so mass, mean velocity, and variance are conserved identically while central cumulants of order
``m \ge 3`` decay as ``\kappa_m(t) = \kappa_m(0) e^{-m\nu t}``.

# Throws

- `DimensionMismatch` when `weights`, `means`, and `variances` have different lengths.
- `ArgumentError` when the collections are empty, when `v`, `t`, `ν`, or any component mean is
  non-finite, when `t < 0` or `ν < 0`, or when any weight or variance is non-positive or
  non-finite.
"""
function mehler_density(v::Real, t::Real, weights, means, variances;
        ν::Union{Nothing, Real} = nothing)
    isfinite(v) || throw(ArgumentError(
        "mehler_density requires finite velocity v, got $v"))
    isfinite(t) && t ≥ 0 || throw(ArgumentError(
        "mehler_density requires finite non-negative time t, got $t"))
    if ν !== nothing
        isfinite(ν) && ν ≥ 0 || throw(ArgumentError(
            "mehler_density requires finite non-negative collision frequency ν, got $ν"))
    end
    length(weights) == length(means) == length(variances) || throw(DimensionMismatch(
        "mehler_density requires equal lengths for weights, means, and variances, " *
        "got $(length(weights)), $(length(means)), $(length(variances))"))
    isempty(weights) && throw(ArgumentError(
        "mehler_density requires at least one Gaussian component"))

    for (α, μ, σ²) in zip(weights, means, variances)
        (α isa Real && isfinite(α) && α > 0) || throw(ArgumentError(
            "mehler_density requires positive finite weights, got $α"))
        (μ isa Real && isfinite(μ)) || throw(ArgumentError(
            "mehler_density requires finite component means, got $μ"))
        (σ² isa Real && isfinite(σ²) && σ² > 0) || throw(ArgumentError(
            "mehler_density requires positive finite component variances, got $σ²"))
    end

    T_base = promote_type(typeof(v), typeof(t),
        _collection_eltype(weights), _collection_eltype(means), _collection_eltype(variances))
    T = float(ν === nothing ? T_base : promote_type(T_base, typeof(ν)))
    νT = ν === nothing ? one(T) : T(ν)
    vt = T(v)

    w_scale = zero(T)
    for α in weights
        a = T(α)
        if a > w_scale
            w_scale = a
        end
    end
    W_scaled = zero(T)
    for α in weights
        W_scaled += T(α) / w_scale
    end
    W = w_scale * W_scaled
    isfinite(W) && W > zero(T) || throw(ArgumentError(
        "mehler_density requires positive finite total weight, got $W"))

    u = zero(T)
    for (α, μ) in zip(weights, means)
        u += ((T(α) / w_scale) / W_scaled) * T(μ)
    end

    s_θ = zero(T)
    for (μ, σ²) in zip(means, variances)
        m = max(abs(T(μ) - u), sqrt(T(σ²)))
        if m > s_θ
            s_θ = m
        end
    end
    θ_scaled = zero(T)
    for (α, μ, σ²) in zip(weights, means, variances)
        wn = (T(α) / w_scale) / W_scaled
        ds = (T(μ) - u) / s_θ
        ss = sqrt(T(σ²)) / s_θ
        θ_scaled += wn * (ss * ss + ds * ds)
    end
    σ_θ = s_θ * sqrt(θ_scaled)

    e1 = exp(-νT * T(t))
    decay2 = -T(2) * νT * T(t)
    sqrt_one_minus_e2 = sqrt(-expm1(decay2))
    inv_sqrt_2π = inv(sqrt(T(2) * T(π)))

    total = zero(T)
    for (α, μ, σ²) in zip(weights, means, variances)
        μ_t = u + e1 * (T(μ) - u)
        σ_t = hypot(sqrt_one_minus_e2 * σ_θ, e1 * sqrt(T(σ²)))
        z = (vt - μ_t) / σ_t
        ratio = T(α) / σ_t
        term = if isfinite(ratio)
            ratio * exp(-(z * z) / T(2)) * inv_sqrt_2π
        else
            exp(log(T(α)) - log(σ_t) - (z * z) / T(2)) * inv_sqrt_2π
        end
        total += term
    end
    return total
end

function mehler_density(ex::SkewedBimodal, v::Real, t::Real;
        ν::Union{Nothing, Real} = nothing)
    return mehler_density(v, t, ex.weights, ex.means, ex.variances; ν)
end

function _check_bkw_time(t::Real, t0::Real, ν::Real)
    isfinite(t) && isfinite(t0) && isfinite(ν) || throw(ArgumentError(
        "t, t0, and ν must be finite"))
    ν ≥ 0 || throw(ArgumentError("collision frequency ν must be non-negative, got $ν"))
    τ = ν * t + t0
    τ ≥ 0 ||
        throw(ArgumentError("effective BKW time ν * t + t0 must be non-negative, got $τ"))
    return τ
end

@inline function _bkw_promoted_type(T_base::Type, t0, ν)
    T1 = t0 === nothing ? T_base : promote_type(T_base, typeof(t0))
    T2 = ν === nothing ? T1 : promote_type(T1, typeof(ν))
    return float(T2)
end

"""
    bkw_fourth_moment(t; t0 = 0.2, ν = 1.0) -> Real

The exact fourth velocity moment ``M_4(t) = \\int_{\\mathbb{R}^2} |v|^4 f_{\\mathrm{BKW}}(v, t)\\,\\mathrm{d}v = 8 K(t)(2 - K(t))``
of the 2D Maxwell-molecule (``\\gamma = 0``) BKW solution at time `t`, starting from initial offset
`t0` with collision frequency `ν`, where ``K(t) = 1 - \\tfrac{1}{2} e^{-2(\\nu t + t_0)}`` via
[`bkw_parameter`](@ref).

# Throws

- `ArgumentError` when `t`, `t0`, or `ν` is not finite, when `ν < 0`, or when `ν * t + t0 < 0`.
"""
function bkw_fourth_moment(t::Real; t0::Union{Nothing, Real} = nothing,
        ν::Union{Nothing, Real} = nothing)
    T = _bkw_promoted_type(typeof(t), t0, ν)
    t0_val = t0 === nothing ? T(0.2) : t0
    ν_val = ν === nothing ? one(T) : ν
    τ = _check_bkw_time(t, t0_val, ν_val)
    K = T(bkw_parameter(T(τ)))
    return T(8) * K * (T(2) - K)
end

@doc raw"""
    bkw_density(v, t; t0 = 0.2, ν = 1.0) -> Real

Exact density of the 2D Maxwell-molecule (``\gamma = 0``) Bobylev–Krook–Wu solution at velocity
`v` and time `t` with initial offset `t0` and collision frequency `ν`:

```math
f_{\mathrm{BKW}}(v, t) = \frac{1}{2\pi K} \exp\!\left(-\frac{\lvert v \rvert^2}{2K}\right)
  \left[\frac{2K - 1}{K} + \frac{1 - K}{2 K^2} \lvert v \rvert^2\right] ,
\qquad K = 1 - \frac{1}{2} e^{-2(\nu t + t_0)} .
```

Integrates to unit mass, unit kinetic energy ``\tfrac{1}{2}\int |v|^2 f\,\mathrm{d}v = 1``, and
fourth moment [`bkw_fourth_moment`](@ref).

# Throws

- `DimensionMismatch` when `length(v) != 2`.
- `ArgumentError` when `v`, `t`, `t0`, or `ν` is non-finite, when `ν < 0`, or when `ν * t + t0 < 0`.
"""
function bkw_density(v, t::Real; t0::Union{Nothing, Real} = nothing,
        ν::Union{Nothing, Real} = nothing)
    v1_raw, v2_raw = _unpack_2d_velocity(v, "bkw_density")
    isfinite(v1_raw) && isfinite(v2_raw) || throw(ArgumentError(
        "bkw_density requires finite velocity components"))
    T = _bkw_promoted_type(promote_type(typeof(v1_raw), typeof(v2_raw), typeof(t)), t0, ν)
    t0_val = t0 === nothing ? T(0.2) : t0
    ν_val = ν === nothing ? one(T) : ν
    τ = _check_bkw_time(t, t0_val, ν_val)
    τT = T(τ)
    one_minus_K = exp(-T(2) * τT) / T(2)
    K = one(T) - one_minus_K
    A = -expm1(-T(2) * τT) / K
    B = one_minus_K / (T(2) * K * K)
    v1 = T(v1_raw)
    v2 = T(v2_raw)
    max(abs(v1), abs(v2)) > sqrt(floatmax(T)) / T(2) && return zero(T)
    r2 = v1 * v1 + v2 * v2
    return exp(-r2 / (T(2) * K)) * (A + B * r2) / (T(2) * T(π) * K)
end

@doc raw"""
    bkw_entropy(t; t0 = 0.2, ν = 1.0) -> Real

Exact H-functional ``S(t) = \int_{\mathbb{R}^2} f_{\mathrm{BKW}}(v, t) \log f_{\mathrm{BKW}}(v, t)\,\mathrm{d}v``
of the 2D Maxwell-molecule BKW solution at time `t`, initial offset `t0`, and collision frequency
`ν`:

```math
S(t) = -(1 + \log(2\pi)) + \log(1 - \beta^2) + \beta\, e^{a} E_1(a) ,
\qquad \beta = \frac{1 - K}{K} , \quad a = \frac{2K - 1}{1 - K} ,
```

which decreases monotonically from ``-(1 + \log\pi + \gamma_{\mathrm{EM}})`` at ``\nu t + t_0 = 0``
to the Maxwellian limit ``-(1 + \log(2\pi))`` as ``t \to \infty``.

# Throws

- `ArgumentError` when `t`, `t0`, or `ν` is non-finite, when `ν < 0`, or when `ν * t + t0 < 0`.
"""
function bkw_entropy(t::Real; t0::Union{Nothing, Real} = nothing,
        ν::Union{Nothing, Real} = nothing)
    T = _bkw_promoted_type(typeof(t), t0, ν)
    t0_val = t0 === nothing ? T(0.2) : t0
    ν_val = ν === nothing ? one(T) : ν
    τ = _check_bkw_time(t, t0_val, ν_val)
    τT = T(τ)
    S_M = -(one(T) + log(T(2) * T(π)))
    e = exp(-T(2) * τT) / T(2)
    iszero(e) && return S_M
    K = one(T) - e
    β = e / K
    A_num = -expm1(-T(2) * τT)
    iszero(A_num) && return S_M + log(T(2)) - T(MathConstants.eulergamma)
    A = A_num / K
    a = A_num / e
    isfinite(a) || return S_M
    if a < T(1e-3)
        ea = exp(a)
        poly = a * (one(T) - a * (T(1) / T(4) - a * (T(1) / T(18) - a / T(96))))
        term = log(β) + (A - β * expm1(a)) * log(a) +
               β * ea * (-T(MathConstants.eulergamma) + poly)
        return S_M - log(K) + term
    elseif a > T(20)
        # Laguerre continued fraction for e^a E_1(a), avoiding exp(a) overflow at large a.
        cf = zero(T)
        for m in 30:-1:1
            cf = T(m * m) / (a + T(2 * m + 1) - cf)
        end
        eaE1 = inv(a + one(T) - cf)
        return S_M + log1p(-β * β) + β * eaE1
    else
        eaE1 = exp(a) * T(expint(1, a))
        return S_M + log1p(-β * β) + β * eaE1
    end
end

# ------------------------------------------------------------------------------
# Analytical densities for 1D examples and SplineDistribution L2 initialisers
# ------------------------------------------------------------------------------

function density(::NormalDistribution, v::Real)
    T = float(typeof(v))
    vt = T(v)
    return exp(-(vt * vt) / T(2)) / sqrt(T(2) * T(π))
end

function density(::NormalDistribution, v::Union{Tuple, AbstractVector})
    all(x -> x isa Real, v) || throw(ArgumentError(
        "density for NormalDistribution requires Real velocity components"))
    T = float(_collection_eltype(v))
    d = length(v)
    r2 = zero(T)
    for x in v
        xt = T(x)
        r2 += xt * xt
    end
    return exp(-r2 / T(2)) / (T(2) * T(π))^(T(d) / T(2))
end

function density(params::ShiftedNormalV, v::Real)
    params.shift isa Real || throw(ArgumentError(
        "density for ShiftedNormalV requires a Real shift, got $(typeof(params.shift))"))
    T = float(promote_type(typeof(params.shift), typeof(v)))
    d = T(v) - T(params.shift)
    return exp(-(d * d) / T(2)) / sqrt(T(2) * T(π))
end

function density(params::DoubleMaxwellian, v::Real)
    T = float(promote_type(typeof(params.shift), typeof(v)))
    vt = T(v)
    s = T(params.shift)
    return (exp(-((vt - s)^2) / T(2)) + exp(-((vt + s)^2) / T(2))) /
           (T(2) * sqrt(T(2) * T(π)))
end

function density(params::DoubleMaxwellian, v::Union{Tuple, AbstractVector})
    all(x -> x isa Real, v) || throw(ArgumentError(
        "density for DoubleMaxwellian requires Real velocity components"))
    T = float(promote_type(typeof(params.shift), _collection_eltype(v)))
    s = T(params.shift)
    d = length(v)
    rp = zero(T)
    rm = zero(T)
    for x in v
        xt = T(x)
        rp += (xt - s)^2
        rm += (xt + s)^2
    end
    return (exp(-rp / T(2)) + exp(-rm / T(2))) / (T(2) * (T(2) * T(π))^(T(d) / T(2)))
end

const _Examples1DOnly = Union{ShiftedNormalV, SkewedBimodal}
const _Examples2DOnly = Union{
    AnisotropicBiMaxwellian, DoubleMaxwellian2D, BKWDistribution, RingDistribution}
const _ExamplesAnyDim = Union{NormalDistribution, DoubleMaxwellian}

"""
    initialize!(sdist::SplineDistribution, example::VlasovExample) -> SplineDistribution

Initialise `sdist` by ``L^2``-projecting the analytical velocity density `VlasovMethods.density(example, v)`
onto `sdist.basis` via `l2_projection!`, and return `sdist`.

Supports `NormalDistribution`, `DoubleMaxwellian`, `ShiftedNormalV`, `SkewedBimodal`,
`AnisotropicBiMaxwellian`, `DoubleMaxwellian2D`, `BKWDistribution`, and `RingDistribution`.

# Throws

- `DimensionMismatch` when the velocity dimensionality of `sdist` does not match `example`.
"""
function initialize!(sdist::SplineDistribution, example::_ExamplesAnyDim)
    l2_projection!(sdist.coefficients, sdist.quadrature, v -> density(example, v))
    return sdist
end

function initialize!(sdist::SplineDistribution{DT, XD, 1}, example::_Examples1DOnly) where {
        DT, XD}
    l2_projection!(sdist.coefficients, sdist.quadrature, v -> density(example, v))
    return sdist
end

function initialize!(
        sdist::SplineDistribution{DT, XD, VD}, example::_Examples1DOnly) where {DT, XD, VD}
    throw(DimensionMismatch(
        "$(typeof(example).name.name) requires a 1D SplineDistribution, got vdim = $VD"))
end

function initialize!(sdist::SplineDistribution{DT, XD, 2}, example::_Examples2DOnly) where {
        DT, XD}
    l2_projection!(sdist.coefficients, sdist.quadrature, v -> density(example, v))
    return sdist
end

function initialize!(
        sdist::SplineDistribution{DT, XD, VD}, example::_Examples2DOnly) where {DT, XD, VD}
    throw(DimensionMismatch(
        "$(typeof(example).name.name) requires a 2D SplineDistribution, got vdim = $VD"))
end
