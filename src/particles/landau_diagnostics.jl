# Two-dimensional velocity diagnostics for homogeneous Landau collision runs: weighted velocity
# moments, temperature anisotropy decay rates, commensurate 2D weighted particle histograms, and
# the closed-form BKW fourth moment. Each takes plain arrays rather than a solver state, so offline
# post-processing of saved trajectories uses the same functions as live runs.

"""
    velocity_moments_2d(v, w) -> NamedTuple

The weighted two-dimensional velocity moments of the particle velocities `v` (`2 × N`) with
weights `w` (`N`): `(mass, P1, P2, energy, T11, T22, T12, M4)` in the promoted floating-point type
of `v` and `w`.

With total mass ``M = \\sum_\\alpha w_\\alpha``, bulk momentum ``P = \\sum_\\alpha w_\\alpha v_\\alpha``,
mean velocity ``u = P / M``, and centred velocities ``c_\\alpha = v_\\alpha - u``, the returned
fields are:

- `mass`: ``M``;
- `P1`, `P2`: the two components of ``P``;
- `energy`: the kinetic energy ``\\tfrac{1}{2} \\sum_\\alpha w_\\alpha |v_\\alpha|^2``;
- `T11`, `T22`, `T12`: the second central moments ``\\frac{1}{M} \\sum_\\alpha w_\\alpha c_{i,\\alpha} c_{j,\\alpha}``;
- `M4`: the fourth central moment ``\\frac{1}{M} \\sum_\\alpha w_\\alpha |c_\\alpha|^4``.

# Throws

- `DimensionMismatch` when `v` does not have two rows or its column count differs from `length(w)`.
- `ArgumentError` when `w` is empty or the total mass ``\\sum w_\\alpha`` is not positive and finite.
"""
function velocity_moments_2d(v::AbstractMatrix{<:Real}, w::AbstractVector{<:Real})
    Base.require_one_based_indexing(v, w)
    size(v, 1) == 2 || throw(DimensionMismatch(
        "velocity_moments_2d requires 2 velocity rows, got $(size(v, 1))"))
    size(v, 2) == length(w) || throw(DimensionMismatch(
        "v has $(size(v, 2)) particles, w has $(length(w)) weights"))
    isempty(w) && throw(ArgumentError("velocity_moments_2d requires at least one particle"))

    T = float(promote_type(eltype(v), eltype(w)))
    mass = zero(T)
    P1 = zero(T)
    P2 = zero(T)
    v2sum = zero(T)
    @inbounds for k in eachindex(w)
        wk = T(w[k])
        v1 = T(v[1, k])
        v2 = T(v[2, k])
        mass += wk
        P1 += wk * v1
        P2 += wk * v2
        v2sum += wk * (v1 * v1 + v2 * v2)
    end
    isfinite(mass) && mass > zero(T) || throw(ArgumentError(
        "total weight must be positive and finite, got $mass"))

    u1 = P1 / mass
    u2 = P2 / mass
    s11 = zero(T)
    s22 = zero(T)
    s12 = zero(T)
    s4 = zero(T)
    @inbounds for k in eachindex(w)
        wk = T(w[k])
        c1 = T(v[1, k]) - u1
        c2 = T(v[2, k]) - u2
        r2 = c1 * c1 + c2 * c2
        s11 += wk * c1 * c1
        s22 += wk * c2 * c2
        s12 += wk * c1 * c2
        s4 += wk * r2 * r2
    end
    inv_m = inv(mass)
    return (
        mass = mass,
        P1 = P1,
        P2 = P2,
        energy = v2sum / T(2),
        T11 = s11 * inv_m,
        T22 = s22 * inv_m,
        T12 = s12 * inv_m,
        M4 = s4 * inv_m
    )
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
    cutoff = T(threshold) * g0

    n = 0
    t_first = zero(T)
    has_spread = false
    t_sum = zero(T)
    y_sum = zero(T)
    @inbounds for (ti, a, b) in zip(t, T11, T22)
        τ = T(ti)
        g = abs(T(a) - T(b))
        if isfinite(τ) && isfinite(g) && g > zero(T) && g > cutoff
            n += 1
            if n == 1
                t_first = τ
            elseif τ != t_first
                has_spread = true
            end
            t_sum += τ
            y_sum += log(g)
        end
    end
    n ≥ 2 && has_spread || return T(NaN)

    t_mean = t_sum / T(n)
    y_mean = y_sum / T(n)
    num = zero(T)
    den = zero(T)
    @inbounds for (ti, a, b) in zip(t, T11, T22)
        τ = T(ti)
        g = abs(T(a) - T(b))
        if isfinite(τ) && isfinite(g) && g > zero(T) && g > cutoff
            dt = τ - t_mean
            num += dt * (log(g) - y_mean)
            den += dt * dt
        end
    end
    den > zero(T) || return T(NaN)
    return -(num / den)
end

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

"""
    bkw_fourth_moment(t; t0 = 0.2, ν = 1.0) -> Real

The exact fourth velocity moment ``M_4(t) = \\int_{\\mathbb{R}^2} |v|^4 f_{\\mathrm{BKW}}(v, t)\\,\\mathrm{d}v = 8 K(t)(2 - K(t))``
of the 2D Maxwell-molecule (``\\gamma = 0``) BKW solution at time `t`, starting from initial offset
`t0` with collision frequency `ν`, where ``K(t) = 1 - \\tfrac{1}{2} e^{-2(\\nu t + t_0)}`` via
[`bkw_parameter`](@ref).

# Throws

- `ArgumentError` when `t`, `t0`, or `ν` is not finite, when `ν < 0`, or when `ν * t + t0 < 0`.
"""
function bkw_fourth_moment(t::Real; t0::Real = oftype(float(t), 0.2),
        ν::Real = one(float(t)))
    isfinite(t) && isfinite(t0) && isfinite(ν) || throw(ArgumentError(
        "t, t0, and ν must be finite"))
    ν ≥ 0 || throw(ArgumentError("collision frequency ν must be non-negative, got $ν"))
    τ = ν * t + t0
    τ ≥ 0 ||
        throw(ArgumentError("effective BKW time ν * t + t0 must be non-negative, got $τ"))
    T = float(promote_type(typeof(t), typeof(t0), typeof(ν)))
    K = T(bkw_parameter(T(τ)))
    return T(8) * K * (T(2) - K)
end
