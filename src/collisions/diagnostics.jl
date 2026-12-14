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
# Scale-safe (mantissa, exponent) arithmetic helpers
# ------------------------------------------------------------------------------

@inline function _diff_frexp(a::T, b::T) where {T <: AbstractFloat}
    d = a - b
    if isfinite(d)
        return frexp(d)
    end
    m, e = frexp(a / T(2) - b / T(2))
    return m, e + 1
end

@inline function _norm_frexp(s::T, e_ref::Int) where {T <: AbstractFloat}
    iszero(s) && return zero(T), 0
    isfinite(s) || return s, 0
    m, es = frexp(s)
    return m, e_ref + es
end

@inline function _add_frexp(m1::T, e1::Int, m2::T, e2::Int) where {T <: AbstractFloat}
    iszero(m1) && return m2, e2
    iszero(m2) && return m1, e1
    if e1 ≥ e2
        return _norm_frexp(m1 + ldexp(m2, e2 - e1), e1)
    else
        return _norm_frexp(ldexp(m1, e1 - e2) + m2, e2)
    end
end

@inline function _div_frexp(m1::T, e1::Int, m2::T, e2::Int) where {T <: AbstractFloat}
    iszero(m1) && return zero(T), 0
    return _norm_frexp(m1 / m2, e1 - e2)
end

@inline function _sumsq_frexp(m1::T, e1::Int, m2::T, e2::Int) where {T <: AbstractFloat}
    if iszero(m1)
        iszero(m2) && return zero(T), 0
        return _norm_frexp(m2 * m2, 2 * e2)
    elseif iszero(m2)
        return _norm_frexp(m1 * m1, 2 * e1)
    end
    e = max(e1, e2)
    s1 = ldexp(m1, e1 - e)
    s2 = ldexp(m2, e2 - e)
    return _norm_frexp(s1 * s1 + s2 * s2, 2 * e)
end

@inline function _hypot_frexp(m1::T, e1::Int, m2::T, e2::Int) where {T <: AbstractFloat}
    iszero(m1) && return abs(m2), e2
    iszero(m2) && return abs(m1), e1
    e = max(e1, e2)
    return _norm_frexp(hypot(ldexp(m1, e1 - e), ldexp(m2, e2 - e)), e)
end

@inline function _sqrt_frexp(m::T, e::Int) where {T <: AbstractFloat}
    iszero(m) && return zero(T), 0
    if iseven(e)
        return _norm_frexp(sqrt(m), e >> 1)
    else
        return _norm_frexp(sqrt(ldexp(m, 1)), (e - 1) >> 1)
    end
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
    em_max = typemin(Int)
    eP_max = typemin(Int)
    eE_max = typemin(Int)
    has_w = false
    has_P = false
    has_E = false
    @inbounds for k in eachindex(w)
        wk = T(w[k])
        isfinite(wk) || throw(ArgumentError(
            "total weight must be positive and finite, got $wk"))
        iszero(wk) && continue
        _, ew = frexp(wk)
        if !has_w || ew > em_max
            em_max = ew
            has_w = true
        end
        vk = T(v[k])
        isfinite(vk) || continue
        iszero(vk) && continue
        _, ev = frexp(vk)
        eP = ew + ev
        if !has_P || eP > eP_max
            eP_max = eP
            has_P = true
        end
        eE = ew + 2 * ev
        if !has_E || eE > eE_max
            eE_max = eE
            has_E = true
        end
    end

    sm = zero(T)
    εm = zero(T)
    if has_w
        @inbounds for k in eachindex(w)
            wk = T(w[k])
            iszero(wk) && continue
            mw, ew = frexp(wk)
            sm, εm = compensated_summation(sm, ldexp(mw, ew - em_max), εm)
        end
    end
    mm, em = has_w ? _norm_frexp(sm, em_max) : (zero(T), 0)
    mass = ldexp(mm, em)
    isfinite(mass) && mass > zero(T) || throw(ArgumentError(
        "total weight must be positive and finite, got $mass"))
    all(isfinite, v) || throw(ArgumentError(
        "velocity_moments requires finite velocities"))

    sP = zero(T)
    εP = zero(T)
    sE = zero(T)
    εE = zero(T)
    if has_P || has_E
        @inbounds for k in eachindex(w)
            wk = T(w[k])
            iszero(wk) && continue
            vk = T(v[k])
            iszero(vk) && continue
            mw, ew = frexp(wk)
            mv, ev = frexp(vk)
            if has_P
                sP, εP = compensated_summation(sP, ldexp(mw * mv, (ew + ev) - eP_max), εP)
            end
            if has_E
                sE, εE = compensated_summation(
                    sE, ldexp(mw * (mv * mv), (ew + 2 * ev) - eE_max), εE)
            end
        end
    end
    mP, eP = has_P ? _norm_frexp(sP, eP_max) : (zero(T), 0)
    mE, eE = has_E ? _norm_frexp(sE, eE_max) : (zero(T), 0)
    P = ldexp(mP, eP)
    u = iszero(mP) ? zero(T) : ldexp(mP / mm, eP - em)
    energy = iszero(mE) ? zero(T) : ldexp(mE, eE - 1)

    e2_max = typemin(Int)
    e3_max = typemin(Int)
    e4_max = typemin(Int)
    has_c = false
    @inbounds for k in eachindex(w)
        wk = T(w[k])
        iszero(wk) && continue
        mc, ec = _diff_frexp(T(v[k]), u)
        iszero(mc) && continue
        _, ew = frexp(wk)
        e2 = ew + 2 * ec
        e3 = ew + 3 * ec
        e4 = ew + 4 * ec
        if !has_c
            e2_max = e2
            e3_max = e3
            e4_max = e4
            has_c = true
        else
            e2 > e2_max && (e2_max = e2)
            e3 > e3_max && (e3_max = e3)
            e4 > e4_max && (e4_max = e4)
        end
    end

    temp = zero(T)
    M3 = zero(T)
    M4 = zero(T)
    kappa4 = zero(T)
    if has_c
        s2 = zero(T)
        ε2 = zero(T)
        s3 = zero(T)
        ε3 = zero(T)
        s4 = zero(T)
        ε4 = zero(T)
        @inbounds for k in eachindex(w)
            wk = T(w[k])
            iszero(wk) && continue
            mc, ec = _diff_frexp(T(v[k]), u)
            iszero(mc) && continue
            mw, ew = frexp(wk)
            mc2 = mc * mc
            s2, ε2 = compensated_summation(s2, ldexp(mw * mc2, (ew + 2 * ec) - e2_max), ε2)
            s3, ε3 = compensated_summation(
                s3, ldexp(mw * (mc2 * mc), (ew + 3 * ec) - e3_max), ε3)
            s4, ε4 = compensated_summation(
                s4, ldexp(mw * (mc2 * mc2), (ew + 4 * ec) - e4_max), ε4)
        end
        m2, e2 = _norm_frexp(s2, e2_max)
        m3, e3 = _norm_frexp(s3, e3_max)
        m4, e4 = _norm_frexp(s4, e4_max)
        mT, eT = _div_frexp(m2, e2, mm, em)
        mM3, eM3 = _div_frexp(m3, e3, mm, em)
        mM4, eM4 = _div_frexp(m4, e4, mm, em)
        temp = ldexp(mT, eT)
        M3 = ldexp(mM3, eM3)
        M4 = ldexp(mM4, eM4)
        m3T2, e3T2 = iszero(mT) ? (zero(T), 0) : _norm_frexp(-T(3) * (mT * mT), 2 * eT)
        mk4, ek4 = _add_frexp(mM4, eM4, m3T2, e3T2)
        kappa4 = ldexp(mk4, ek4)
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
    em_max = typemin(Int)
    eP1_max = typemin(Int)
    eP2_max = typemin(Int)
    eE_max = typemin(Int)
    has_w = false
    has_P1 = false
    has_P2 = false
    has_E = false
    @inbounds for k in eachindex(w)
        wk = T(w[k])
        isfinite(wk) || throw(ArgumentError(
            "total weight must be positive and finite, got $wk"))
        iszero(wk) && continue
        _, ew = frexp(wk)
        if !has_w || ew > em_max
            em_max = ew
            has_w = true
        end
        v1 = T(v[1, k])
        v2 = T(v[2, k])
        (isfinite(v1) && isfinite(v2)) || continue
        m1, e1 = iszero(v1) ? (zero(T), 0) : frexp(v1)
        m2, e2 = iszero(v2) ? (zero(T), 0) : frexp(v2)
        if !iszero(m1)
            eP1 = ew + e1
            if !has_P1 || eP1 > eP1_max
                eP1_max = eP1
                has_P1 = true
            end
        end
        if !iszero(m2)
            eP2 = ew + e2
            if !has_P2 || eP2 > eP2_max
                eP2_max = eP2
                has_P2 = true
            end
        end
        mv2, ev2 = _sumsq_frexp(m1, e1, m2, e2)
        if !iszero(mv2)
            eE = ew + ev2
            if !has_E || eE > eE_max
                eE_max = eE
                has_E = true
            end
        end
    end

    sm = zero(T)
    εm = zero(T)
    if has_w
        @inbounds for k in eachindex(w)
            wk = T(w[k])
            iszero(wk) && continue
            mw, ew = frexp(wk)
            sm, εm = compensated_summation(sm, ldexp(mw, ew - em_max), εm)
        end
    end
    mm, em = has_w ? _norm_frexp(sm, em_max) : (zero(T), 0)
    mass = ldexp(mm, em)
    isfinite(mass) && mass > zero(T) || throw(ArgumentError(
        "total weight must be positive and finite, got $mass"))
    all(isfinite, v) || throw(ArgumentError(
        "velocity_moments requires finite velocities"))

    sP1 = zero(T)
    εP1 = zero(T)
    sP2 = zero(T)
    εP2 = zero(T)
    sE = zero(T)
    εE = zero(T)
    if has_P1 || has_P2 || has_E
        @inbounds for k in eachindex(w)
            wk = T(w[k])
            iszero(wk) && continue
            mw, ew = frexp(wk)
            v1 = T(v[1, k])
            v2 = T(v[2, k])
            m1, e1 = iszero(v1) ? (zero(T), 0) : frexp(v1)
            m2, e2 = iszero(v2) ? (zero(T), 0) : frexp(v2)
            if has_P1 && !iszero(m1)
                sP1, εP1 = compensated_summation(
                    sP1, ldexp(mw * m1, (ew + e1) - eP1_max), εP1)
            end
            if has_P2 && !iszero(m2)
                sP2, εP2 = compensated_summation(
                    sP2, ldexp(mw * m2, (ew + e2) - eP2_max), εP2)
            end
            if has_E
                mv2, ev2 = _sumsq_frexp(m1, e1, m2, e2)
                if !iszero(mv2)
                    sE, εE = compensated_summation(
                        sE, ldexp(mw * mv2, (ew + ev2) - eE_max), εE)
                end
            end
        end
    end
    mP1, eP1 = has_P1 ? _norm_frexp(sP1, eP1_max) : (zero(T), 0)
    mP2, eP2 = has_P2 ? _norm_frexp(sP2, eP2_max) : (zero(T), 0)
    mE, eE = has_E ? _norm_frexp(sE, eE_max) : (zero(T), 0)
    P1 = ldexp(mP1, eP1)
    P2 = ldexp(mP2, eP2)
    u1 = iszero(mP1) ? zero(T) : ldexp(mP1 / mm, eP1 - em)
    u2 = iszero(mP2) ? zero(T) : ldexp(mP2 / mm, eP2 - em)
    energy = iszero(mE) ? zero(T) : ldexp(mE, eE - 1)

    e11_max = typemin(Int)
    e22_max = typemin(Int)
    e12_max = typemin(Int)
    e4_max = typemin(Int)
    has_11 = false
    has_22 = false
    has_12 = false
    has_4 = false
    @inbounds for k in eachindex(w)
        wk = T(w[k])
        iszero(wk) && continue
        _, ew = frexp(wk)
        mc1, ec1 = _diff_frexp(T(v[1, k]), u1)
        mc2, ec2 = _diff_frexp(T(v[2, k]), u2)
        if !iszero(mc1)
            e11 = ew + 2 * ec1
            if !has_11 || e11 > e11_max
                e11_max = e11
                has_11 = true
            end
        end
        if !iszero(mc2)
            e22 = ew + 2 * ec2
            if !has_22 || e22 > e22_max
                e22_max = e22
                has_22 = true
            end
        end
        if !iszero(mc1) && !iszero(mc2)
            e12 = ew + ec1 + ec2
            if !has_12 || e12 > e12_max
                e12_max = e12
                has_12 = true
            end
        end
        mr2, er2 = _sumsq_frexp(mc1, ec1, mc2, ec2)
        if !iszero(mr2)
            e4 = ew + 2 * er2
            if !has_4 || e4 > e4_max
                e4_max = e4
                has_4 = true
            end
        end
    end

    mT11, eT11 = zero(T), 0
    mT22, eT22 = zero(T), 0
    T11 = zero(T)
    T22 = zero(T)
    T12 = zero(T)
    M4 = zero(T)
    if has_11 || has_22 || has_12 || has_4
        s11 = zero(T)
        ε11 = zero(T)
        s22 = zero(T)
        ε22 = zero(T)
        s12 = zero(T)
        ε12 = zero(T)
        s4 = zero(T)
        ε4 = zero(T)
        @inbounds for k in eachindex(w)
            wk = T(w[k])
            iszero(wk) && continue
            mw, ew = frexp(wk)
            mc1, ec1 = _diff_frexp(T(v[1, k]), u1)
            mc2, ec2 = _diff_frexp(T(v[2, k]), u2)
            if has_11 && !iszero(mc1)
                s11, ε11 = compensated_summation(
                    s11, ldexp(mw * (mc1 * mc1), (ew + 2 * ec1) - e11_max), ε11)
            end
            if has_22 && !iszero(mc2)
                s22, ε22 = compensated_summation(
                    s22, ldexp(mw * (mc2 * mc2), (ew + 2 * ec2) - e22_max), ε22)
            end
            if has_12 && !iszero(mc1) && !iszero(mc2)
                s12, ε12 = compensated_summation(
                    s12, ldexp(mw * (mc1 * mc2), (ew + ec1 + ec2) - e12_max), ε12)
            end
            if has_4
                mr2, er2 = _sumsq_frexp(mc1, ec1, mc2, ec2)
                if !iszero(mr2)
                    s4, ε4 = compensated_summation(
                        s4, ldexp(mw * (mr2 * mr2), (ew + 2 * er2) - e4_max), ε4)
                end
            end
        end
        if has_11
            m11, e11 = _norm_frexp(s11, e11_max)
            mT11, eT11 = _div_frexp(m11, e11, mm, em)
            T11 = ldexp(mT11, eT11)
        end
        if has_22
            m22, e22 = _norm_frexp(s22, e22_max)
            mT22, eT22 = _div_frexp(m22, e22, mm, em)
            T22 = ldexp(mT22, eT22)
        end
        if has_12
            m12, e12 = _norm_frexp(s12, e12_max)
            mT12, eT12 = _div_frexp(m12, e12, mm, em)
            T12 = ldexp(mT12, eT12)
        end
        if has_4
            m4, e4 = _norm_frexp(s4, e4_max)
            mM4, eM4 = _div_frexp(m4, e4, mm, em)
            M4 = ldexp(mM4, eM4)
        end
    end
    mTsum, eTsum = _add_frexp(mT11, eT11, mT22, eT22)
    temp = iszero(mTsum) ? zero(T) : ldexp(mTsum, eTsum - 1)
    return (
        mass = mass,
        P1 = P1,
        P2 = P2,
        momentum = SVector{2, T}(P1, P2),
        mean_velocity = SVector{2, T}(u1, u2),
        energy = energy,
        temperature = temp,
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

    em_max = typemin(Int)
    eP_max = typemin(Int)
    eE_max = typemin(Int)
    has_w = false
    has_P = false
    has_E = false
    @inbounds for r in eachindex(x)
        fk = T(fv[r])
        isfinite(fk) || throw(ArgumentError(
            "velocity_moments requires finite spline values, got $fk at v = $(x[r])"))
        wk = T(w[r])
        iszero(wk) && continue
        iszero(fk) && continue
        _, ew = frexp(wk)
        _, ef = frexp(fk)
        ewf = ew + ef
        if !has_w || ewf > em_max
            em_max = ewf
            has_w = true
        end
        vk = T(x[r])
        iszero(vk) && continue
        _, ev = frexp(vk)
        eP = ewf + ev
        if !has_P || eP > eP_max
            eP_max = eP
            has_P = true
        end
        eE = ewf + 2 * ev
        if !has_E || eE > eE_max
            eE_max = eE
            has_E = true
        end
    end

    sm = zero(T)
    εm = zero(T)
    sP = zero(T)
    εP = zero(T)
    sE = zero(T)
    εE = zero(T)
    if has_w
        @inbounds for r in eachindex(x)
            wk = T(w[r])
            iszero(wk) && continue
            fk = T(fv[r])
            iszero(fk) && continue
            mw, ew = frexp(wk)
            mf, ef = frexp(fk)
            mwf = mw * mf
            ewf = ew + ef
            sm, εm = compensated_summation(sm, ldexp(mwf, ewf - em_max), εm)
            vk = T(x[r])
            iszero(vk) && continue
            mv, ev = frexp(vk)
            if has_P
                sP, εP = compensated_summation(sP, ldexp(mwf * mv, (ewf + ev) - eP_max), εP)
            end
            if has_E
                sE, εE = compensated_summation(
                    sE, ldexp(mwf * (mv * mv), (ewf + 2 * ev) - eE_max), εE)
            end
        end
    end
    mm, em = has_w ? _norm_frexp(sm, em_max) : (zero(T), 0)
    mass = ldexp(mm, em)
    isfinite(mass) && mass > zero(T) || throw(ArgumentError(
        "total mass must be positive and finite, got $mass"))

    mP, eP = has_P ? _norm_frexp(sP, eP_max) : (zero(T), 0)
    mE, eE = has_E ? _norm_frexp(sE, eE_max) : (zero(T), 0)
    P = ldexp(mP, eP)
    u = iszero(mP) ? zero(T) : ldexp(mP / mm, eP - em)
    energy = iszero(mE) ? zero(T) : ldexp(mE, eE - 1)

    e2_max = typemin(Int)
    e3_max = typemin(Int)
    e4_max = typemin(Int)
    has_c = false
    @inbounds for r in eachindex(x)
        wk = T(w[r])
        iszero(wk) && continue
        fk = T(fv[r])
        iszero(fk) && continue
        mc, ec = _diff_frexp(T(x[r]), u)
        iszero(mc) && continue
        _, ew = frexp(wk)
        _, ef = frexp(fk)
        ewf = ew + ef
        e2 = ewf + 2 * ec
        e3 = ewf + 3 * ec
        e4 = ewf + 4 * ec
        if !has_c
            e2_max = e2
            e3_max = e3
            e4_max = e4
            has_c = true
        else
            e2 > e2_max && (e2_max = e2)
            e3 > e3_max && (e3_max = e3)
            e4 > e4_max && (e4_max = e4)
        end
    end

    temp = zero(T)
    M3 = zero(T)
    M4 = zero(T)
    kappa4 = zero(T)
    if has_c
        s2 = zero(T)
        ε2 = zero(T)
        s3 = zero(T)
        ε3 = zero(T)
        s4 = zero(T)
        ε4 = zero(T)
        @inbounds for r in eachindex(x)
            wk = T(w[r])
            iszero(wk) && continue
            fk = T(fv[r])
            iszero(fk) && continue
            mc, ec = _diff_frexp(T(x[r]), u)
            iszero(mc) && continue
            mw, ew = frexp(wk)
            mf, ef = frexp(fk)
            mwf = mw * mf
            ewf = ew + ef
            mc2 = mc * mc
            s2, ε2 = compensated_summation(s2, ldexp(mwf * mc2, (ewf + 2 * ec) - e2_max), ε2)
            s3, ε3 = compensated_summation(
                s3, ldexp(mwf * (mc2 * mc), (ewf + 3 * ec) - e3_max), ε3)
            s4, ε4 = compensated_summation(
                s4, ldexp(mwf * (mc2 * mc2), (ewf + 4 * ec) - e4_max), ε4)
        end
        m2, e2 = _norm_frexp(s2, e2_max)
        m3, e3 = _norm_frexp(s3, e3_max)
        m4, e4 = _norm_frexp(s4, e4_max)
        mT, eT = _div_frexp(m2, e2, mm, em)
        mM3, eM3 = _div_frexp(m3, e3, mm, em)
        mM4, eM4 = _div_frexp(m4, e4, mm, em)
        temp = ldexp(mT, eT)
        M3 = ldexp(mM3, eM3)
        M4 = ldexp(mM4, eM4)
        m3T2, e3T2 = iszero(mT) ? (zero(T), 0) : _norm_frexp(-T(3) * (mT * mT), 2 * eT)
        mk4, ek4 = _add_frexp(mM4, eM4, m3T2, e3T2)
        kappa4 = ldexp(mk4, ek4)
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

    em_max = typemin(Int)
    eP1_max = typemin(Int)
    eP2_max = typemin(Int)
    eE_max = typemin(Int)
    has_w = false
    has_P1 = false
    has_P2 = false
    has_E = false
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        mw2, ew2 = iszero(w2) ? (zero(T), 0) : frexp(w2)
        v2 = T(X2[j])
        mv2_1d, ev2_1d = iszero(v2) ? (zero(T), 0) : frexp(v2)
        for i in eachindex(X1)
            fk = T(F[i, j])
            isfinite(fk) || throw(ArgumentError(
                "velocity_moments requires finite spline values, got $fk at v = $((X1[i], X2[j]))"))
            iszero(mw2) && continue
            w1 = T(W1[i])
            iszero(w1) && continue
            iszero(fk) && continue
            _, ew1 = frexp(w1)
            _, ef = frexp(fk)
            ewf = ew1 + ew2 + ef
            if !has_w || ewf > em_max
                em_max = ewf
                has_w = true
            end
            v1 = T(X1[i])
            mv1_1d, ev1_1d = iszero(v1) ? (zero(T), 0) : frexp(v1)
            if !iszero(mv1_1d)
                eP1 = ewf + ev1_1d
                if !has_P1 || eP1 > eP1_max
                    eP1_max = eP1
                    has_P1 = true
                end
            end
            if !iszero(mv2_1d)
                eP2 = ewf + ev2_1d
                if !has_P2 || eP2 > eP2_max
                    eP2_max = eP2
                    has_P2 = true
                end
            end
            mv2, ev2 = _sumsq_frexp(mv1_1d, ev1_1d, mv2_1d, ev2_1d)
            if !iszero(mv2)
                eE = ewf + ev2
                if !has_E || eE > eE_max
                    eE_max = eE
                    has_E = true
                end
            end
        end
    end

    sm = zero(T)
    εm = zero(T)
    sP1 = zero(T)
    εP1 = zero(T)
    sP2 = zero(T)
    εP2 = zero(T)
    sE = zero(T)
    εE = zero(T)
    if has_w
        @inbounds for j in eachindex(X2)
            w2 = T(W2[j])
            iszero(w2) && continue
            mw2, ew2 = frexp(w2)
            v2 = T(X2[j])
            mv2_1d, ev2_1d = iszero(v2) ? (zero(T), 0) : frexp(v2)
            for i in eachindex(X1)
                w1 = T(W1[i])
                iszero(w1) && continue
                fk = T(F[i, j])
                iszero(fk) && continue
                mw1, ew1 = frexp(w1)
                mf, ef = frexp(fk)
                mwf = (mw1 * mw2) * mf
                ewf = ew1 + ew2 + ef
                sm, εm = compensated_summation(sm, ldexp(mwf, ewf - em_max), εm)
                v1 = T(X1[i])
                mv1_1d, ev1_1d = iszero(v1) ? (zero(T), 0) : frexp(v1)
                if has_P1 && !iszero(mv1_1d)
                    sP1, εP1 = compensated_summation(
                        sP1, ldexp(mwf * mv1_1d, (ewf + ev1_1d) - eP1_max), εP1)
                end
                if has_P2 && !iszero(mv2_1d)
                    sP2, εP2 = compensated_summation(
                        sP2, ldexp(mwf * mv2_1d, (ewf + ev2_1d) - eP2_max), εP2)
                end
                if has_E
                    mv2, ev2 = _sumsq_frexp(mv1_1d, ev1_1d, mv2_1d, ev2_1d)
                    if !iszero(mv2)
                        sE, εE = compensated_summation(
                            sE, ldexp(mwf * mv2, (ewf + ev2) - eE_max), εE)
                    end
                end
            end
        end
    end
    mm, em = has_w ? _norm_frexp(sm, em_max) : (zero(T), 0)
    mass = ldexp(mm, em)
    isfinite(mass) && mass > zero(T) || throw(ArgumentError(
        "total mass must be positive and finite, got $mass"))

    mP1, eP1 = has_P1 ? _norm_frexp(sP1, eP1_max) : (zero(T), 0)
    mP2, eP2 = has_P2 ? _norm_frexp(sP2, eP2_max) : (zero(T), 0)
    mE, eE = has_E ? _norm_frexp(sE, eE_max) : (zero(T), 0)
    P1 = ldexp(mP1, eP1)
    P2 = ldexp(mP2, eP2)
    u1 = iszero(mP1) ? zero(T) : ldexp(mP1 / mm, eP1 - em)
    u2 = iszero(mP2) ? zero(T) : ldexp(mP2 / mm, eP2 - em)
    energy = iszero(mE) ? zero(T) : ldexp(mE, eE - 1)

    e11_max = typemin(Int)
    e22_max = typemin(Int)
    e12_max = typemin(Int)
    e4_max = typemin(Int)
    has_11 = false
    has_22 = false
    has_12 = false
    has_4 = false
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        iszero(w2) && continue
        _, ew2 = frexp(w2)
        mc2, ec2 = _diff_frexp(T(X2[j]), u2)
        for i in eachindex(X1)
            w1 = T(W1[i])
            iszero(w1) && continue
            fk = T(F[i, j])
            iszero(fk) && continue
            _, ew1 = frexp(w1)
            _, ef = frexp(fk)
            ewf = ew1 + ew2 + ef
            mc1, ec1 = _diff_frexp(T(X1[i]), u1)
            if !iszero(mc1)
                e11 = ewf + 2 * ec1
                if !has_11 || e11 > e11_max
                    e11_max = e11
                    has_11 = true
                end
            end
            if !iszero(mc2)
                e22 = ewf + 2 * ec2
                if !has_22 || e22 > e22_max
                    e22_max = e22
                    has_22 = true
                end
            end
            if !iszero(mc1) && !iszero(mc2)
                e12 = ewf + ec1 + ec2
                if !has_12 || e12 > e12_max
                    e12_max = e12
                    has_12 = true
                end
            end
            mr2, er2 = _sumsq_frexp(mc1, ec1, mc2, ec2)
            if !iszero(mr2)
                e4 = ewf + 2 * er2
                if !has_4 || e4 > e4_max
                    e4_max = e4
                    has_4 = true
                end
            end
        end
    end

    mT11, eT11 = zero(T), 0
    mT22, eT22 = zero(T), 0
    T11 = zero(T)
    T22 = zero(T)
    T12 = zero(T)
    M4 = zero(T)
    if has_11 || has_22 || has_12 || has_4
        s11 = zero(T)
        ε11 = zero(T)
        s22 = zero(T)
        ε22 = zero(T)
        s12 = zero(T)
        ε12 = zero(T)
        s4 = zero(T)
        ε4 = zero(T)
        @inbounds for j in eachindex(X2)
            w2 = T(W2[j])
            iszero(w2) && continue
            mw2, ew2 = frexp(w2)
            mc2, ec2 = _diff_frexp(T(X2[j]), u2)
            for i in eachindex(X1)
                w1 = T(W1[i])
                iszero(w1) && continue
                fk = T(F[i, j])
                iszero(fk) && continue
                mw1, ew1 = frexp(w1)
                mf, ef = frexp(fk)
                mwf = (mw1 * mw2) * mf
                ewf = ew1 + ew2 + ef
                mc1, ec1 = _diff_frexp(T(X1[i]), u1)
                if has_11 && !iszero(mc1)
                    s11, ε11 = compensated_summation(
                        s11, ldexp(mwf * (mc1 * mc1), (ewf + 2 * ec1) - e11_max), ε11)
                end
                if has_22 && !iszero(mc2)
                    s22, ε22 = compensated_summation(
                        s22, ldexp(mwf * (mc2 * mc2), (ewf + 2 * ec2) - e22_max), ε22)
                end
                if has_12 && !iszero(mc1) && !iszero(mc2)
                    s12, ε12 = compensated_summation(
                        s12, ldexp(mwf * (mc1 * mc2), (ewf + ec1 + ec2) - e12_max), ε12)
                end
                if has_4
                    mr2, er2 = _sumsq_frexp(mc1, ec1, mc2, ec2)
                    if !iszero(mr2)
                        s4, ε4 = compensated_summation(
                            s4, ldexp(mwf * (mr2 * mr2), (ewf + 2 * er2) - e4_max), ε4)
                    end
                end
            end
        end
        if has_11
            m11, e11 = _norm_frexp(s11, e11_max)
            mT11, eT11 = _div_frexp(m11, e11, mm, em)
            T11 = ldexp(mT11, eT11)
        end
        if has_22
            m22, e22 = _norm_frexp(s22, e22_max)
            mT22, eT22 = _div_frexp(m22, e22, mm, em)
            T22 = ldexp(mT22, eT22)
        end
        if has_12
            m12, e12 = _norm_frexp(s12, e12_max)
            mT12, eT12 = _div_frexp(m12, e12, mm, em)
            T12 = ldexp(mT12, eT12)
        end
        if has_4
            m4, e4 = _norm_frexp(s4, e4_max)
            mM4, eM4 = _div_frexp(m4, e4, mm, em)
            M4 = ldexp(mM4, eM4)
        end
    end
    mTsum, eTsum = _add_frexp(mT11, eT11, mT22, eT22)
    temp = iszero(mTsum) ? zero(T) : ldexp(mTsum, eTsum - 1)
    return (
        mass = mass,
        P1 = P1,
        P2 = P2,
        momentum = SVector{2, T}(P1, P2),
        mean_velocity = SVector{2, T}(u1, u2),
        energy = energy,
        temperature = temp,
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

    em_max = typemin(Int)
    eP_max = typemin(Int)
    has_w = false
    has_P = false
    @inbounds for r in eachindex(x)
        fk = T(fv[r])
        _check_log_defined(fk, x[r])
        wk = T(w[r])
        iszero(wk) && continue
        _, ew = frexp(wk)
        _, ef = frexp(fk)
        ewf = ew + ef
        if !has_w || ewf > em_max
            em_max = ewf
            has_w = true
        end
        vk = T(x[r])
        iszero(vk) && continue
        _, ev = frexp(vk)
        eP = ewf + ev
        if !has_P || eP > eP_max
            eP_max = eP
            has_P = true
        end
    end

    sm = zero(T)
    εm = zero(T)
    sP = zero(T)
    εP = zero(T)
    if has_w
        @inbounds for r in eachindex(x)
            wk = T(w[r])
            iszero(wk) && continue
            mw, ew = frexp(wk)
            mf, ef = frexp(T(fv[r]))
            mwf = mw * mf
            ewf = ew + ef
            sm, εm = compensated_summation(sm, ldexp(mwf, ewf - em_max), εm)
            vk = T(x[r])
            if has_P && !iszero(vk)
                mv, ev = frexp(vk)
                sP, εP = compensated_summation(sP, ldexp(mwf * mv, (ewf + ev) - eP_max), εP)
            end
        end
    end
    mm, em = has_w ? _norm_frexp(sm, em_max) : (zero(T), 0)
    mass = ldexp(mm, em)
    isfinite(mass) && mass > zero(T) || throw(DomainError(
        mass, "relative_entropy requires positive finite total mass"))

    mP, eP = has_P ? _norm_frexp(sP, eP_max) : (zero(T), 0)
    u = iszero(mP) ? zero(T) : ldexp(mP / mm, eP - em)

    e2_max = typemin(Int)
    has_c = false
    @inbounds for r in eachindex(x)
        wk = T(w[r])
        iszero(wk) && continue
        mc, ec = _diff_frexp(T(x[r]), u)
        iszero(mc) && continue
        _, ew = frexp(wk)
        _, ef = frexp(T(fv[r]))
        e2 = ew + ef + 2 * ec
        if !has_c || e2 > e2_max
            e2_max = e2
            has_c = true
        end
    end
    s2 = zero(T)
    ε2 = zero(T)
    if has_c
        @inbounds for r in eachindex(x)
            wk = T(w[r])
            iszero(wk) && continue
            mc, ec = _diff_frexp(T(x[r]), u)
            iszero(mc) && continue
            mw, ew = frexp(wk)
            mf, ef = frexp(T(fv[r]))
            s2, ε2 = compensated_summation(
                s2, ldexp((mw * mf) * (mc * mc), (ew + ef + 2 * ec) - e2_max), ε2)
        end
    end
    m2, e2 = has_c ? _norm_frexp(s2, e2_max) : (zero(T), 0)
    mT, eT = _div_frexp(m2, e2, mm, em)
    temp = ldexp(mT, eT)
    isfinite(temp) && temp > zero(T) || throw(DomainError(
        temp, "relative_entropy requires positive finite temperature"))

    log2T = log(T(2))
    log_pref_norm = -(log(T(2) * T(π)) + log(mT) + T(eT) * log2T) / T(2)
    mσ, eσ = _sqrt_frexp(mT, eT)

    eH_max = typemin(Int)
    has_H = false
    nonfinite_H = zero(T)
    has_nonfinite = false
    @inbounds for r in eachindex(x)
        wk = T(w[r])
        iszero(wk) && continue
        fk = T(fv[r])
        mf, ef = frexp(fk)
        mc, ec = _diff_frexp(T(x[r]), u)
        z = iszero(mc) ? zero(T) : ldexp(mc / mσ, ec - eσ)
        log_abs_fn = log(abs(mf) / mm) + T(ef - em) * log2T
        log_M_norm = log_pref_norm - (z * z) / T(2)
        Δlog = log_abs_fn - log_M_norm
        iszero(Δlog) && continue
        if !isfinite(Δlog)
            has_nonfinite = true
            nonfinite_H += (wk * fk) * Δlog
            continue
        end
        _, ew = frexp(wk)
        _, eΔ = frexp(Δlog)
        eH = ew + ef + eΔ
        if !has_H || eH > eH_max
            eH_max = eH
            has_H = true
        end
    end
    has_nonfinite && return nonfinite_H
    has_H || return zero(T)

    sH = zero(T)
    εH = zero(T)
    @inbounds for r in eachindex(x)
        wk = T(w[r])
        iszero(wk) && continue
        fk = T(fv[r])
        mw, ew = frexp(wk)
        mf, ef = frexp(fk)
        mc, ec = _diff_frexp(T(x[r]), u)
        z = iszero(mc) ? zero(T) : ldexp(mc / mσ, ec - eσ)
        log_abs_fn = log(abs(mf) / mm) + T(ef - em) * log2T
        log_M_norm = log_pref_norm - (z * z) / T(2)
        Δlog = log_abs_fn - log_M_norm
        iszero(Δlog) && continue
        mΔ, eΔ = frexp(Δlog)
        sH, εH = compensated_summation(
            sH, ldexp((mw * mf) * mΔ, (ew + ef + eΔ) - eH_max), εH)
    end
    mH, eH = _norm_frexp(sH, eH_max)
    return ldexp(mH, eH)
end

function relative_entropy(sdist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    X1, X2 = quadrature_nodes(q1), quadrature_nodes(q2)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    F = _spline_values_2d(sdist)
    T = float(eltype(sdist.spline))

    em_max = typemin(Int)
    eP1_max = typemin(Int)
    eP2_max = typemin(Int)
    has_w = false
    has_P1 = false
    has_P2 = false
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        mw2, ew2 = iszero(w2) ? (zero(T), 0) : frexp(w2)
        v2 = T(X2[j])
        mv2_1d, ev2_1d = iszero(v2) ? (zero(T), 0) : frexp(v2)
        for i in eachindex(X1)
            fk = T(F[i, j])
            _check_log_defined(fk, (X1[i], X2[j]))
            iszero(mw2) && continue
            w1 = T(W1[i])
            iszero(w1) && continue
            _, ew1 = frexp(w1)
            _, ef = frexp(fk)
            ewf = ew1 + ew2 + ef
            if !has_w || ewf > em_max
                em_max = ewf
                has_w = true
            end
            v1 = T(X1[i])
            if !iszero(v1)
                _, ev1 = frexp(v1)
                eP1 = ewf + ev1
                if !has_P1 || eP1 > eP1_max
                    eP1_max = eP1
                    has_P1 = true
                end
            end
            if !iszero(mv2_1d)
                eP2 = ewf + ev2_1d
                if !has_P2 || eP2 > eP2_max
                    eP2_max = eP2
                    has_P2 = true
                end
            end
        end
    end

    sm = zero(T)
    εm = zero(T)
    sP1 = zero(T)
    εP1 = zero(T)
    sP2 = zero(T)
    εP2 = zero(T)
    if has_w
        @inbounds for j in eachindex(X2)
            w2 = T(W2[j])
            iszero(w2) && continue
            mw2, ew2 = frexp(w2)
            v2 = T(X2[j])
            mv2_1d, ev2_1d = iszero(v2) ? (zero(T), 0) : frexp(v2)
            for i in eachindex(X1)
                w1 = T(W1[i])
                iszero(w1) && continue
                mw1, ew1 = frexp(w1)
                mf, ef = frexp(T(F[i, j]))
                mwf = (mw1 * mw2) * mf
                ewf = ew1 + ew2 + ef
                sm, εm = compensated_summation(sm, ldexp(mwf, ewf - em_max), εm)
                v1 = T(X1[i])
                if has_P1 && !iszero(v1)
                    mv1, ev1 = frexp(v1)
                    sP1, εP1 = compensated_summation(
                        sP1, ldexp(mwf * mv1, (ewf + ev1) - eP1_max), εP1)
                end
                if has_P2 && !iszero(mv2_1d)
                    sP2, εP2 = compensated_summation(
                        sP2, ldexp(mwf * mv2_1d, (ewf + ev2_1d) - eP2_max), εP2)
                end
            end
        end
    end
    mm, em = has_w ? _norm_frexp(sm, em_max) : (zero(T), 0)
    mass = ldexp(mm, em)
    isfinite(mass) && mass > zero(T) || throw(DomainError(
        mass, "relative_entropy requires positive finite total mass"))

    mP1, eP1 = has_P1 ? _norm_frexp(sP1, eP1_max) : (zero(T), 0)
    mP2, eP2 = has_P2 ? _norm_frexp(sP2, eP2_max) : (zero(T), 0)
    u1 = iszero(mP1) ? zero(T) : ldexp(mP1 / mm, eP1 - em)
    u2 = iszero(mP2) ? zero(T) : ldexp(mP2 / mm, eP2 - em)

    e2_max = typemin(Int)
    has_c = false
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        iszero(w2) && continue
        _, ew2 = frexp(w2)
        mc2, ec2 = _diff_frexp(T(X2[j]), u2)
        for i in eachindex(X1)
            w1 = T(W1[i])
            iszero(w1) && continue
            mc1, ec1 = _diff_frexp(T(X1[i]), u1)
            mr2, er2 = _sumsq_frexp(mc1, ec1, mc2, ec2)
            iszero(mr2) && continue
            _, ew1 = frexp(w1)
            _, ef = frexp(T(F[i, j]))
            e2 = ew1 + ew2 + ef + er2
            if !has_c || e2 > e2_max
                e2_max = e2
                has_c = true
            end
        end
    end
    s2 = zero(T)
    ε2 = zero(T)
    if has_c
        @inbounds for j in eachindex(X2)
            w2 = T(W2[j])
            iszero(w2) && continue
            mw2, ew2 = frexp(w2)
            mc2, ec2 = _diff_frexp(T(X2[j]), u2)
            for i in eachindex(X1)
                w1 = T(W1[i])
                iszero(w1) && continue
                mc1, ec1 = _diff_frexp(T(X1[i]), u1)
                mr2, er2 = _sumsq_frexp(mc1, ec1, mc2, ec2)
                iszero(mr2) && continue
                mw1, ew1 = frexp(w1)
                mf, ef = frexp(T(F[i, j]))
                s2, ε2 = compensated_summation(
                    s2, ldexp(((mw1 * mw2) * mf) * mr2, (ew1 + ew2 + ef + er2) - e2_max), ε2)
            end
        end
    end
    m2, e2 = has_c ? _norm_frexp(s2, e2_max) : (zero(T), 0)
    mT, eT = _div_frexp(m2, e2 - 1, mm, em)
    temp = ldexp(mT, eT)
    isfinite(temp) && temp > zero(T) || throw(DomainError(
        temp, "relative_entropy requires positive finite temperature"))

    log2T = log(T(2))
    log_pref_norm = -(log(T(2) * T(π)) + log(mT) + T(eT) * log2T)
    mσ, eσ = _sqrt_frexp(mT, eT)

    eH_max = typemin(Int)
    has_H = false
    nonfinite_H = zero(T)
    has_nonfinite = false
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        iszero(w2) && continue
        _, ew2 = frexp(w2)
        mc2, ec2 = _diff_frexp(T(X2[j]), u2)
        z2 = iszero(mc2) ? zero(T) : ldexp(mc2 / mσ, ec2 - eσ)
        z2_half = (z2 * z2) / T(2)
        for i in eachindex(X1)
            w1 = T(W1[i])
            iszero(w1) && continue
            fk = T(F[i, j])
            mf, ef = frexp(fk)
            mc1, ec1 = _diff_frexp(T(X1[i]), u1)
            z1 = iszero(mc1) ? zero(T) : ldexp(mc1 / mσ, ec1 - eσ)
            log_abs_fn = log(abs(mf) / mm) + T(ef - em) * log2T
            log_M_norm = log_pref_norm - (z1 * z1) / T(2) - z2_half
            Δlog = log_abs_fn - log_M_norm
            iszero(Δlog) && continue
            if !isfinite(Δlog)
                has_nonfinite = true
                nonfinite_H += (w1 * w2) * fk * Δlog
                continue
            end
            _, ew1 = frexp(w1)
            _, eΔ = frexp(Δlog)
            eH = ew1 + ew2 + ef + eΔ
            if !has_H || eH > eH_max
                eH_max = eH
                has_H = true
            end
        end
    end
    has_nonfinite && return nonfinite_H
    has_H || return zero(T)

    sH = zero(T)
    εH = zero(T)
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        iszero(w2) && continue
        mw2, ew2 = frexp(w2)
        mc2, ec2 = _diff_frexp(T(X2[j]), u2)
        z2 = iszero(mc2) ? zero(T) : ldexp(mc2 / mσ, ec2 - eσ)
        z2_half = (z2 * z2) / T(2)
        for i in eachindex(X1)
            w1 = T(W1[i])
            iszero(w1) && continue
            mw1, ew1 = frexp(w1)
            mf, ef = frexp(T(F[i, j]))
            mc1, ec1 = _diff_frexp(T(X1[i]), u1)
            z1 = iszero(mc1) ? zero(T) : ldexp(mc1 / mσ, ec1 - eσ)
            log_abs_fn = log(abs(mf) / mm) + T(ef - em) * log2T
            log_M_norm = log_pref_norm - (z1 * z1) / T(2) - z2_half
            Δlog = log_abs_fn - log_M_norm
            iszero(Δlog) && continue
            mΔ, eΔ = frexp(Δlog)
            sH, εH = compensated_summation(
                sH, ldexp(((mw1 * mw2) * mf) * mΔ, (ew1 + ew2 + ef + eΔ) - eH_max), εH)
        end
    end
    mH, eH = _norm_frexp(sH, eH_max)
    return ldexp(mH, eH)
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
    log2R = log(R(2))

    eH_max = typemin(Int)
    has_H = false
    @inbounds for r in eachindex(x)
        f = R(fv[r])
        m = R(refs[r])
        (isfinite(m) && m > zero(R)) || throw(DomainError(
            m, "reference density in relative_entropy must be positive and finite at v = $(x[r])"))
        wr = R(w[r])
        iszero(wr) && continue
        mf, ef = frexp(f)
        mref, eref = frexp(m)
        Δlog = log(abs(mf) / mref) + R(ef - eref) * log2R
        iszero(Δlog) && continue
        _, ew = frexp(wr)
        _, eΔ = frexp(Δlog)
        eH = ew + ef + eΔ
        if !has_H || eH > eH_max
            eH_max = eH
            has_H = true
        end
    end
    has_H || return zero(R)

    sH = zero(R)
    εH = zero(R)
    @inbounds for r in eachindex(x)
        wr = R(w[r])
        iszero(wr) && continue
        mw, ew = frexp(wr)
        mf, ef = frexp(R(fv[r]))
        mref, eref = frexp(R(refs[r]))
        Δlog = log(abs(mf) / mref) + R(ef - eref) * log2R
        iszero(Δlog) && continue
        mΔ, eΔ = frexp(Δlog)
        sH, εH = compensated_summation(
            sH, ldexp((mw * mf) * mΔ, (ew + ef + eΔ) - eH_max), εH)
    end
    mH, eH = _norm_frexp(sH, eH_max)
    return ldexp(mH, eH)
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
    log2R = log(R(2))

    eH_max = typemin(Int)
    has_H = false
    @inbounds for j in eachindex(X2)
        v2 = T(X2[j])
        w2 = R(W2[j])
        mw2, ew2 = iszero(w2) ? (zero(R), 0) : frexp(w2)
        for i in eachindex(X1)
            pt = (T(X1[i]), v2)
            f = R(F[i, j])
            m = R(refs[i, j])
            (isfinite(m) && m > zero(R)) || throw(DomainError(
                m, "reference density in relative_entropy must be positive and finite at v = $pt"))
            iszero(mw2) && continue
            w1 = R(W1[i])
            iszero(w1) && continue
            mf, ef = frexp(f)
            mref, eref = frexp(m)
            Δlog = log(abs(mf) / mref) + R(ef - eref) * log2R
            iszero(Δlog) && continue
            _, ew1 = frexp(w1)
            _, eΔ = frexp(Δlog)
            eH = ew1 + ew2 + ef + eΔ
            if !has_H || eH > eH_max
                eH_max = eH
                has_H = true
            end
        end
    end
    has_H || return zero(R)

    sH = zero(R)
    εH = zero(R)
    @inbounds for j in eachindex(X2)
        w2 = R(W2[j])
        iszero(w2) && continue
        mw2, ew2 = frexp(w2)
        for i in eachindex(X1)
            w1 = R(W1[i])
            iszero(w1) && continue
            mw1, ew1 = frexp(w1)
            mf, ef = frexp(R(F[i, j]))
            mref, eref = frexp(R(refs[i, j]))
            Δlog = log(abs(mf) / mref) + R(ef - eref) * log2R
            iszero(Δlog) && continue
            mΔ, eΔ = frexp(Δlog)
            sH, εH = compensated_summation(
                sH, ldexp(((mw1 * mw2) * mf) * mΔ, (ew1 + ew2 + ef + eΔ) - eH_max), εH)
        end
    end
    mH, eH = _norm_frexp(sH, eH_max)
    return ldexp(mH, eH)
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

    eI_max = typemin(Int)
    has_I = false
    @inbounds for r in eachindex(x)
        f = T(fv[r])
        _check_log_defined(f, x[r])
        df = T(dfv[r])
        isfinite(df) || throw(DomainError(
            df, "non-finite spline derivative in fisher_information at v = $(x[r])"))
        wr = T(w[r])
        iszero(wr) && continue
        iszero(df) && continue
        _, ew = frexp(wr)
        _, ef = frexp(f)
        _, edf = frexp(df)
        eI = ew + 2 * edf - ef
        if !has_I || eI > eI_max
            eI_max = eI
            has_I = true
        end
    end
    has_I || return zero(T)

    sI = zero(T)
    εI = zero(T)
    @inbounds for r in eachindex(x)
        wr = T(w[r])
        iszero(wr) && continue
        df = T(dfv[r])
        iszero(df) && continue
        mw, ew = frexp(wr)
        mf, ef = frexp(T(fv[r]))
        mdf, edf = frexp(df)
        sI, εI = compensated_summation(
            sI, ldexp(mw * ((mdf * mdf) / abs(mf)), (ew + 2 * edf - ef) - eI_max), εI)
    end
    mI, eI = _norm_frexp(sI, eI_max)
    return ldexp(mI, eI)
end

function fisher_information(sdist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    X1, X2 = quadrature_nodes(q1), quadrature_nodes(q2)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    F, D1, D2 = _spline_values_and_grads_2d(sdist)
    T = float(eltype(sdist.spline))

    eI_max = typemin(Int)
    has_I = false
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        mw2, ew2 = iszero(w2) ? (zero(T), 0) : frexp(w2)
        for i in eachindex(X1)
            f = T(F[i, j])
            _check_log_defined(f, (X1[i], X2[j]))
            g1 = T(D1[i, j])
            g2 = T(D2[i, j])
            (isfinite(g1) && isfinite(g2)) || throw(DomainError(
                (g1, g2),
                "non-finite spline derivative in fisher_information at v = $((X1[i], X2[j]))"))
            iszero(mw2) && continue
            w1 = T(W1[i])
            iszero(w1) && continue
            mg1, eg1 = iszero(g1) ? (zero(T), 0) : frexp(g1)
            mg2, eg2 = iszero(g2) ? (zero(T), 0) : frexp(g2)
            mg2_sum, eg2_sum = _sumsq_frexp(mg1, eg1, mg2, eg2)
            iszero(mg2_sum) && continue
            _, ew1 = frexp(w1)
            _, ef = frexp(f)
            eI = ew1 + ew2 + eg2_sum - ef
            if !has_I || eI > eI_max
                eI_max = eI
                has_I = true
            end
        end
    end
    has_I || return zero(T)

    sI = zero(T)
    εI = zero(T)
    @inbounds for j in eachindex(X2)
        w2 = T(W2[j])
        iszero(w2) && continue
        mw2, ew2 = frexp(w2)
        for i in eachindex(X1)
            w1 = T(W1[i])
            iszero(w1) && continue
            g1 = T(D1[i, j])
            g2 = T(D2[i, j])
            mg1, eg1 = iszero(g1) ? (zero(T), 0) : frexp(g1)
            mg2, eg2 = iszero(g2) ? (zero(T), 0) : frexp(g2)
            mg2_sum, eg2_sum = _sumsq_frexp(mg1, eg1, mg2, eg2)
            iszero(mg2_sum) && continue
            mw1, ew1 = frexp(w1)
            mf, ef = frexp(T(F[i, j]))
            sI, εI = compensated_summation(
                sI, ldexp((mw1 * mw2) * (mg2_sum / abs(mf)),
                    (ew1 + ew2 + eg2_sum - ef) - eI_max),
                εI)
        end
    end
    mI, eI = _norm_frexp(sI, eI_max)
    return ldexp(mI, eI)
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
    em_max = typemin(Int)
    eneg_max = typemin(Int)
    has_m = false
    has_neg = false
    @inbounds for r in eachindex(w)
        f = T(fv[r])
        isfinite(f) || throw(ArgumentError(
            "positivity_metrics requires finite spline values, got $f"))
        if f < min_val
            min_val = f
        end
        wr = T(w[r])
        iszero(wr) && continue
        iszero(f) && continue
        _, ew = frexp(wr)
        _, ef = frexp(f)
        ewf = ew + ef
        if !has_m || ewf > em_max
            em_max = ewf
            has_m = true
        end
        if f < zero(T) && (!has_neg || ewf > eneg_max)
            eneg_max = ewf
            has_neg = true
        end
    end

    sm = zero(T)
    εm = zero(T)
    sneg = zero(T)
    εneg = zero(T)
    if has_m
        @inbounds for r in eachindex(w)
            wr = T(w[r])
            iszero(wr) && continue
            f = T(fv[r])
            iszero(f) && continue
            mw, ew = frexp(wr)
            mf, ef = frexp(f)
            ewf = ew + ef
            sm, εm = compensated_summation(sm, ldexp(mw * mf, ewf - em_max), εm)
            if has_neg && f < zero(T)
                sneg, εneg = compensated_summation(
                    sneg, ldexp(mw * (-mf), ewf - eneg_max), εneg)
            end
        end
    end
    mm, em = has_m ? _norm_frexp(sm, em_max) : (zero(T), 0)
    total_mass = ldexp(mm, em)
    isfinite(total_mass) && total_mass > zero(T) || throw(ArgumentError(
        "positivity_metrics requires positive finite total mass, got $total_mass"))
    mneg, eneg = has_neg ? _norm_frexp(sneg, eneg_max) : (zero(T), 0)
    neg_frac = iszero(mneg) ? zero(T) : ldexp(mneg / mm, eneg - em)
    return (min_value = min_val, negative_mass_fraction = neg_frac)
end

function positivity_metrics(sdist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    q1, q2 = quadratures(sdist.quadrature)
    W1, W2 = quadrature_weights(q1), quadrature_weights(q2)
    F = _spline_values_2d(sdist)
    T = float(eltype(sdist.spline))

    min_val = T(Inf)
    em_max = typemin(Int)
    eneg_max = typemin(Int)
    has_m = false
    has_neg = false
    @inbounds for j in eachindex(W2)
        w2 = T(W2[j])
        mw2, ew2 = iszero(w2) ? (zero(T), 0) : frexp(w2)
        for i in eachindex(W1)
            f = T(F[i, j])
            isfinite(f) || throw(ArgumentError(
                "positivity_metrics requires finite spline values, got $f"))
            if f < min_val
                min_val = f
            end
            iszero(mw2) && continue
            w1 = T(W1[i])
            iszero(w1) && continue
            iszero(f) && continue
            _, ew1 = frexp(w1)
            _, ef = frexp(f)
            ewf = ew1 + ew2 + ef
            if !has_m || ewf > em_max
                em_max = ewf
                has_m = true
            end
            if f < zero(T) && (!has_neg || ewf > eneg_max)
                eneg_max = ewf
                has_neg = true
            end
        end
    end

    sm = zero(T)
    εm = zero(T)
    sneg = zero(T)
    εneg = zero(T)
    if has_m
        @inbounds for j in eachindex(W2)
            w2 = T(W2[j])
            iszero(w2) && continue
            mw2, ew2 = frexp(w2)
            for i in eachindex(W1)
                w1 = T(W1[i])
                iszero(w1) && continue
                f = T(F[i, j])
                iszero(f) && continue
                mw1, ew1 = frexp(w1)
                mf, ef = frexp(f)
                mw12 = mw1 * mw2
                ewf = ew1 + ew2 + ef
                sm, εm = compensated_summation(sm, ldexp(mw12 * mf, ewf - em_max), εm)
                if has_neg && f < zero(T)
                    sneg, εneg = compensated_summation(
                        sneg, ldexp(mw12 * (-mf), ewf - eneg_max), εneg)
                end
            end
        end
    end
    mm, em = has_m ? _norm_frexp(sm, em_max) : (zero(T), 0)
    total_mass = ldexp(mm, em)
    isfinite(total_mass) && total_mass > zero(T) || throw(ArgumentError(
        "positivity_metrics requires positive finite total mass, got $total_mass"))
    mneg, eneg = has_neg ? _norm_frexp(sneg, eneg_max) : (zero(T), 0)
    neg_frac = iszero(mneg) ? zero(T) : ldexp(mneg / mm, eneg - em)
    return (min_value = min_val, negative_mass_fraction = neg_frac)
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

    linf = zero(R)
    e1_max = typemin(Int)
    e2_max = typemin(Int)
    has_err = false
    @inbounds for r in eachindex(x)
        f = R(fv[r])
        ref = R(refs[r])
        (isfinite(f) && isfinite(ref)) || throw(ArgumentError(
            "density_errors requires finite spline and reference values at v = $(x[r])"))
        me, ee = _diff_frexp(f, ref)
        iszero(me) && continue
        err = ldexp(abs(me), ee)
        if err > linf
            linf = err
        end
        wr = R(w[r])
        iszero(wr) && continue
        _, ew = frexp(wr)
        e1 = ew + ee
        e2 = ew + 2 * ee
        if !has_err
            e1_max = e1
            e2_max = e2
            has_err = true
        else
            e1 > e1_max && (e1_max = e1)
            e2 > e2_max && (e2_max = e2)
        end
    end
    has_err || return (L1 = zero(R), L2 = zero(R), Linf = linf)

    s1 = zero(R)
    ε1 = zero(R)
    s2 = zero(R)
    ε2 = zero(R)
    @inbounds for r in eachindex(x)
        wr = R(w[r])
        iszero(wr) && continue
        me, ee = _diff_frexp(R(fv[r]), R(refs[r]))
        iszero(me) && continue
        mw, ew = frexp(wr)
        ame = abs(me)
        s1, ε1 = compensated_summation(s1, ldexp(mw * ame, (ew + ee) - e1_max), ε1)
        s2, ε2 = compensated_summation(s2, ldexp(mw * (ame * ame), (ew + 2 * ee) - e2_max), ε2)
    end
    m1, e1 = _norm_frexp(s1, e1_max)
    m2, e2 = _norm_frexp(s2, e2_max)
    mL2, eL2 = _sqrt_frexp(m2, e2)
    return (L1 = ldexp(m1, e1), L2 = ldexp(mL2, eL2), Linf = linf)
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

    linf = zero(R)
    e1_max = typemin(Int)
    e2_max = typemin(Int)
    has_err = false
    @inbounds for j in eachindex(X2)
        v2 = T(X2[j])
        w2 = R(W2[j])
        mw2, ew2 = iszero(w2) ? (zero(R), 0) : frexp(w2)
        for i in eachindex(X1)
            pt = (T(X1[i]), v2)
            f = R(F[i, j])
            ref = R(refs[i, j])
            (isfinite(f) && isfinite(ref)) || throw(ArgumentError(
                "density_errors requires finite spline and reference values at v = $pt"))
            me, ee = _diff_frexp(f, ref)
            iszero(me) && continue
            err = ldexp(abs(me), ee)
            if err > linf
                linf = err
            end
            iszero(mw2) && continue
            w1 = R(W1[i])
            iszero(w1) && continue
            _, ew1 = frexp(w1)
            ew12 = ew1 + ew2
            e1 = ew12 + ee
            e2 = ew12 + 2 * ee
            if !has_err
                e1_max = e1
                e2_max = e2
                has_err = true
            else
                e1 > e1_max && (e1_max = e1)
                e2 > e2_max && (e2_max = e2)
            end
        end
    end
    has_err || return (L1 = zero(R), L2 = zero(R), Linf = linf)

    s1 = zero(R)
    ε1 = zero(R)
    s2 = zero(R)
    ε2 = zero(R)
    @inbounds for j in eachindex(X2)
        w2 = R(W2[j])
        iszero(w2) && continue
        mw2, ew2 = frexp(w2)
        for i in eachindex(X1)
            w1 = R(W1[i])
            iszero(w1) && continue
            me, ee = _diff_frexp(R(F[i, j]), R(refs[i, j]))
            iszero(me) && continue
            mw1, ew1 = frexp(w1)
            mw12 = mw1 * mw2
            ew12 = ew1 + ew2
            ame = abs(me)
            s1, ε1 = compensated_summation(s1, ldexp(mw12 * ame, (ew12 + ee) - e1_max), ε1)
            s2, ε2 = compensated_summation(
                s2, ldexp(mw12 * (ame * ame), (ew12 + 2 * ee) - e2_max), ε2)
        end
    end
    m1, e1 = _norm_frexp(s1, e1_max)
    m2, e2 = _norm_frexp(s2, e2_max)
    mL2, eL2 = _sqrt_frexp(m2, e2)
    return (L1 = ldexp(m1, e1), L2 = ldexp(mL2, eL2), Linf = linf)
end

function density_errors(sdist::SplineDistribution{DT, XD, VD}, reference) where {DT, XD, VD}
    throw(DimensionMismatch(
        "density_errors supports 1D and 2D spline distributions, got vdim = $VD"))
end

# ------------------------------------------------------------------------------
# Exponential decay rates
# ------------------------------------------------------------------------------

@inline function _abs_frexp(::Type{T}, y) where {T <: AbstractFloat}
    yt = abs(T(y))
    isfinite(yt) || return yt, 0
    return frexp(yt)
end

@inline function _abs_diff_frexp(::Type{T}, a, b) where {T <: AbstractFloat}
    at, bt = T(a), T(b)
    (isfinite(at) && isfinite(bt)) || return T(NaN), 0
    m, e = _diff_frexp(at, bt)
    return abs(m), e
end

@inline function _passes_decay_filter(
        τ::T, m::T, e::Int, m0::T, e0::Int, thr::T) where {T <: AbstractFloat}
    (isfinite(τ) && isfinite(m) && m > zero(T)) || return false
    isfinite(m0) || return false
    (iszero(m0) || iszero(thr)) && return true
    mthr, ethr = frexp(thr)
    return ldexp(m, e - e0 - ethr) > m0 * mthr
end

function _log_decay_rate(::Type{T}, t, g_pairs, m0::T, e0::Int, threshold::Real) where {T}
    thr = T(threshold)
    log2T = log(T(2))

    n = 0
    t_min = T(Inf)
    t_max = T(-Inf)
    e_ref = 0
    y_sum = zero(T)
    for (ti, (m, e)) in zip(t, g_pairs)
        τ = T(ti)
        if _passes_decay_filter(τ, m, e, m0, e0, thr)
            n += 1
            if n == 1
                e_ref = e
            end
            if τ < t_min
                t_min = τ
            end
            if τ > t_max
                t_max = τ
            end
            y_sum += log(m) + T(e - e_ref) * log2T
        end
    end
    n ≥ 2 && t_max > t_min || return T(NaN)

    t_mid = t_min / T(2) + t_max / T(2)
    t_scale = max(t_max - t_mid, t_mid - t_min)
    s_sum = zero(T)
    for (ti, (m, e)) in zip(t, g_pairs)
        τ = T(ti)
        if _passes_decay_filter(τ, m, e, m0, e0, thr)
            s_sum += (τ - t_mid) / t_scale
        end
    end
    s_mean = s_sum / T(n)
    y_mean = y_sum / T(n)

    num = zero(T)
    den = zero(T)
    for (ti, (m, e)) in zip(t, g_pairs)
        τ = T(ti)
        if _passes_decay_filter(τ, m, e, m0, e0, thr)
            ds = (τ - t_mid) / t_scale - s_mean
            y_val = log(m) + T(e - e_ref) * log2T
            num += ds * (y_val - y_mean)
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
    m0, e0 = _abs_frexp(T, series[firstindex(series)])
    return _log_decay_rate(T, t, (_abs_frexp(T, y) for y in series), m0, e0, threshold)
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
    m0, e0 = _abs_diff_frexp(T, T11[firstindex(T11)], T22[firstindex(T22)])
    return _log_decay_rate(
        T, t, (_abs_diff_frexp(T, a, b) for (a, b) in zip(T11, T22)), m0, e0, threshold)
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

    eW_max = typemin(Int)
    for α in weights
        _, eα = frexp(T(α))
        eα > eW_max && (eW_max = eα)
    end
    sW = zero(T)
    εW = zero(T)
    for α in weights
        mα, eα = frexp(T(α))
        sW, εW = compensated_summation(sW, ldexp(mα, eα - eW_max), εW)
    end
    mW, eW = _norm_frexp(sW, eW_max)

    eu_max = typemin(Int)
    has_u = false
    for (α, μ) in zip(weights, means)
        μT = T(μ)
        iszero(μT) && continue
        _, eα = frexp(T(α))
        _, eμ = frexp(μT)
        eu = eα + eμ
        if !has_u || eu > eu_max
            eu_max = eu
            has_u = true
        end
    end
    u = zero(T)
    if has_u
        su = zero(T)
        εu = zero(T)
        for (α, μ) in zip(weights, means)
            μT = T(μ)
            iszero(μT) && continue
            mα, eα = frexp(T(α))
            mμ, eμ = frexp(μT)
            su, εu = compensated_summation(su, ldexp(mα * mμ, (eα + eμ) - eu_max), εu)
        end
        mu, eu = _norm_frexp(su, eu_max)
        u = iszero(mu) ? zero(T) : clamp(ldexp(mu / mW, eu - eW), -floatmax(T), floatmax(T))
    end

    eθ_max = typemin(Int)
    has_θ = false
    for (α, μ, σ²) in zip(weights, means, variances)
        _, eα = frexp(T(α))
        mσ2, eσ2 = frexp(T(σ²))
        md, ed = _diff_frexp(T(μ), u)
        _, es = if iszero(md)
            (mσ2, eσ2)
        else
            md2, ed2 = _norm_frexp(md * md, 2 * ed)
            _add_frexp(mσ2, eσ2, md2, ed2)
        end
        eθ = eα + es
        if !has_θ || eθ > eθ_max
            eθ_max = eθ
            has_θ = true
        end
    end
    sθ = zero(T)
    εθ = zero(T)
    for (α, μ, σ²) in zip(weights, means, variances)
        mα, eα = frexp(T(α))
        mσ2, eσ2 = frexp(T(σ²))
        md, ed = _diff_frexp(T(μ), u)
        ms, es = if iszero(md)
            (mσ2, eσ2)
        else
            md2, ed2 = _norm_frexp(md * md, 2 * ed)
            _add_frexp(mσ2, eσ2, md2, ed2)
        end
        sθ, εθ = compensated_summation(sθ, ldexp(mα * ms, (eα + es) - eθ_max), εθ)
    end
    mθ_num, eθ_num = _norm_frexp(sθ, eθ_max)
    mθ, eθ = _div_frexp(mθ_num, eθ_num, mW, eW)
    mσθ, eσθ = _sqrt_frexp(mθ, eθ)

    e1 = exp(-νT * T(t))
    one_minus_e1 = -expm1(-νT * T(t))
    decay2 = -T(2) * νT * T(t)
    sqrt_one_minus_e2 = sqrt(-expm1(decay2))
    ms_e2, es_e2 = iszero(sqrt_one_minus_e2) ? (zero(T), 0) : frexp(sqrt_one_minus_e2)
    me1, ee1 = iszero(e1) ? (zero(T), 0) : frexp(e1)
    inv_sqrt_2π = inv(sqrt(T(2) * T(π)))
    log_sqrt_2π = log(T(2) * T(π)) / T(2)
    log2T = log(T(2))

    total = zero(T)
    for (α, μ, σ²) in zip(weights, means, variances)
        μ_t = clamp(one_minus_e1 * u + e1 * T(μ), -floatmax(T), floatmax(T))
        mσ2, eσ2 = frexp(T(σ²))
        mσk, eσk = _sqrt_frexp(mσ2, eσ2)
        ma, ea = iszero(ms_e2) || iszero(mσθ) ? (zero(T), 0) :
                 _norm_frexp(ms_e2 * mσθ, es_e2 + eσθ)
        mb, eb = iszero(me1) ? (zero(T), 0) : _norm_frexp(me1 * mσk, ee1 + eσk)
        mσt, eσt = _hypot_frexp(ma, ea, mb, eb)
        mvd, evd = _diff_frexp(vt, μ_t)
        z = iszero(mvd) ? zero(T) : ldexp(mvd / mσt, evd - eσt)
        mα, eα = frexp(T(α))
        ratio = ldexp(mα / mσt, eα - eσt)
        arg = -(z * z) / T(2)
        e_arg = exp(arg)
        term = if isfinite(ratio) && !(iszero(e_arg) && eα > eσt)
            (ratio * inv_sqrt_2π) * e_arg
        else
            exp(log(mα / mσt) + T(eα - eσt) * log2T - log_sqrt_2π + arg)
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
