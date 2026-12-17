# Unified 1D and 2D collision plotting and animation methods for `VlasovMethodsMakieExt`.

const _COLLISION_PALETTE = (:steelblue, :darkorange, :purple, :crimson)
const _COLLISION_STYLES = (:solid, :dash, :dot, :dashdot)

function _collision_fmt(x::Real; digits::Int = 3)
    return string(round(Float64(x); digits))
end

function _vec_f64(v::AbstractVector{<:Real}, name::AbstractString = "vector")
    eltype(v) === Bool && throw(ArgumentError("`$name` must hold real numbers, not Bool"))
    out = Vector{Float64}(undef, length(v))
    idx = 1
    for x in v
        x isa Bool && throw(ArgumentError("`$name` must hold real numbers, not Bool"))
        out[idx] = Float64(x)
        idx += 1
    end
    return out
end

function _mat_f64(A::AbstractMatrix{<:Real}, name::AbstractString = "matrix")
    eltype(A) === Bool && throw(ArgumentError("`$name` must hold real numbers, not Bool"))
    m, n = size(A)
    out = Matrix{Float64}(undef, m, n)
    r_axes, c_axes = axes(A)
    for (j, cj) in enumerate(c_axes), (i, ri) in enumerate(r_axes)

        val = A[ri, cj]
        val isa Bool && throw(ArgumentError("`$name` must hold real numbers, not Bool"))
        out[i, j] = Float64(val)
    end
    return out
end

function _check_positive_scalar(x::Real, name::AbstractString)
    x isa Bool && throw(ArgumentError("$name must be positive and finite, got $x"))
    xf = Float64(x)
    isfinite(xf) && xf > 0 ||
        throw(ArgumentError("$name must be positive and finite, got $x"))
    return xf
end

function _check_nonneg_scalar(x::Real, name::AbstractString)
    x isa Bool && throw(ArgumentError("$name must be finite and non-negative, got $x"))
    xf = Float64(x)
    isfinite(xf) && xf ≥ 0 ||
        throw(ArgumentError("$name must be finite and non-negative, got $x"))
    return xf
end

function _check_finite_scalar(x::Real, name::AbstractString)
    x isa Bool && throw(ArgumentError("$name must be finite, got $x"))
    xf = Float64(x)
    isfinite(xf) || throw(ArgumentError("$name must be finite, got $x"))
    return xf
end

function _check_positive_int(n::Integer, name::AbstractString)
    n isa Bool && throw(ArgumentError("$name must be at least 1, got $n"))
    n ≥ 1 || throw(ArgumentError("$name must be at least 1, got $n"))
    return Int(n)
end

function _check_not_bool(v::AbstractArray, name::AbstractString)
    (eltype(v) === Bool || any(x -> x isa Bool, v)) &&
        throw(ArgumentError("`$name` must hold real numbers, not Bool"))
    return nothing
end

function _check_case(case::AbstractString)
    isempty(strip(case)) && throw(ArgumentError("case must be a non-empty string"))
    return String(case)
end

function _require_field(nt::NamedTuple, field::Symbol, context::AbstractString = "run")
    hasproperty(nt, field) || throw(ArgumentError("$context must carry `$field`"))
    val = getproperty(nt, field)
    val === nothing && throw(ArgumentError("$context.`$field` must not be nothing"))
    return val
end

function _vec_or_row_f64(arr, name::AbstractString)
    if arr isa AbstractVector{<:Real}
        return _vec_f64(arr, name)
    elseif arr isa AbstractMatrix{<:Real}
        size(arr, 1) == 1 || throw(DimensionMismatch(
            "$name must be a vector or a 1 × N matrix, got size $(size(arr))"))
        return _vec_f64(vec(arr), name)
    else
        throw(ArgumentError(
            "$name must be a real vector or 1 × N matrix, got $(typeof(arr))"))
    end
end

function _particles_2d_mat(arr, name::AbstractString)
    if arr isa AbstractMatrix{<:Real}
        size(arr, 1) == 2 || throw(DimensionMismatch(
            "2D $name must have 2 rows, got size $(size(arr))"))
        return _mat_f64(arr, name)
    elseif arr isa AbstractVector{<:Real}
        throw(DimensionMismatch("2D $name must be a 2 × N matrix, got a vector"))
    else
        throw(ArgumentError(
            "2D $name must be a real 2 × N matrix, got $(typeof(arr))"))
    end
end

@inline function _matching_span_atol(a1::Real, b1::Real, a2::Real, b2::Real)
    f1a, f1b = Float64(a1), Float64(b1)
    f2a, f2b = Float64(a2), Float64(b2)
    return 2e-6 * max(0.5 * f1b - 0.5 * f1a, 0.5 * f2b - 0.5 * f2a)
end

function _safe_padded_limits(lo::Real, hi::Real, min_pad::Real)
    lof, hif, pad0 = Float64(lo), Float64(hi), Float64(min_pad)
    span = hif - lof
    pad = isfinite(span) ? max(0.08 * span, pad0) : pad0
    y_lo = isfinite(lof - pad) && isfinite(hif - (lof - pad)) ? lof - pad : lof
    y_hi = isfinite(hif + pad) && isfinite((hif + pad) - y_lo) ? hif + pad : hif
    if !(y_hi > y_lo)
        p_lo = prevfloat(lof)
        y_lo = isfinite(p_lo) && isfinite(hif - p_lo) ? p_lo : lof
        n_hi = nextfloat(hif)
        y_hi = isfinite(n_hi) && isfinite(n_hi - y_lo) ? n_hi : hif
    end
    return y_lo, y_hi
end

function _safe_ylims!(ax, min_pad::Float64, arrays...)
    lo, hi = _finite_extrema(arrays...; default = (NaN, NaN))
    if isfinite(lo) && isfinite(hi) && isfinite(hi - lo)
        ylims!(ax, _safe_padded_limits(lo, hi, min_pad)...)
    end
    return nothing
end

function _check_grid(v::AbstractVector{<:Real}, name::AbstractString)
    length(v) ≥ 2 || throw(ArgumentError("$name must hold at least two points"))
    gv = _vec_f64(v, name)
    all(isfinite, gv) || throw(ArgumentError("$name must hold finite points"))
    for i in 1:(length(gv) - 1)
        gv[i] < gv[i + 1] || throw(ArgumentError("$name must be strictly increasing"))
    end
    return gv
end

function _extract_domain_1d(dom, name::AbstractString)
    a_raw, b_raw = if dom isa Tuple && length(dom) == 2
        dom[1], dom[2]
    elseif hasproperty(dom, :left) && hasproperty(dom, :right)
        dom.left, dom.right
    elseif (dom isa AbstractVector && length(dom) == 2) || dom isa AbstractRange
        first(dom), last(dom)
    else
        throw(ArgumentError("$name must be a 2-tuple (lo, hi) or interval, got $dom"))
    end
    (a_raw isa Real && b_raw isa Real && !(a_raw isa Bool) && !(b_raw isa Bool)) ||
        throw(ArgumentError("$name must have finite real ends"))
    a, b = Float64(a_raw), Float64(b_raw)
    isfinite(a) && isfinite(b) ||
        throw(ArgumentError("$name must have finite ends"))
    a < b || throw(ArgumentError("$name must run from its lower to its upper end"))
    return a, b
end

function _spline_domain_1d(dist::SplineDistribution{DT, XD, 1}) where {DT, XD}
    bp = breakpoints(dist.basis)
    return Float64(first(bp)), Float64(last(bp))
end

function _spline_domain_2d(dist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    b1, b2 = dist.basis.bases
    bp1, bp2 = breakpoints(b1), breakpoints(b2)
    return (Float64(first(bp1)), Float64(last(bp1))),
    (Float64(first(bp2)), Float64(last(bp2)))
end

function _resolve_domain_2d(domain, dist::SplineDistribution{DT, XD, 2}) where {DT, XD}
    if domain === nothing
        return _spline_domain_2d(dist)
    elseif domain isa Real
        dom = _check_positive_scalar(domain, "domain")
        return (-dom, dom), (-dom, dom)
    elseif domain isa Tuple && length(domain) == 2
        return _extract_domain_1d(domain[1], "domain[1]"),
        _extract_domain_1d(domain[2], "domain[2]")
    else
        throw(ArgumentError("domain must be a positive scalar or a pair of 1D domains"))
    end
end

function _weighted_histogram_1d(v::AbstractVector{<:Real}, w::AbstractVector{<:Real},
        edges::AbstractVector{<:Real})
    vf = _vec_f64(v, "v")
    wf = _vec_f64(w, "w")
    length(vf) == length(wf) || throw(DimensionMismatch(
        "v holds $(length(vf)) particles; w holds $(length(wf)) weights"))
    ed = _check_grid(edges, "edges")
    nb = length(ed) - 1
    heights = zeros(Float64, nb)
    elo, ehi = ed[1], ed[end]
    for (vk, wk) in zip(vf, wf)
        isfinite(vk) && isfinite(wk) || continue
        elo ≤ vk ≤ ehi || continue
        idx = clamp(searchsortedlast(ed, vk), 1, nb)
        heights[idx] += wk
    end
    centers = Vector{Float64}(undef, nb)
    widths = Vector{Float64}(undef, nb)
    for i in 1:nb
        dw = ed[i + 1] - ed[i]
        widths[i] = dw
        centers[i] = 0.5 * (ed[i] + ed[i + 1])
        heights[i] /= dw
    end
    return centers, widths, heights
end

function _collision_runs_tuple(runs)
    if runs isa NamedTuple
        return (runs,)
    end
    t = Tuple(runs)
    isempty(t) && throw(ArgumentError("no collision run to plot"))
    for r in t
        r isa NamedTuple ||
            throw(ArgumentError("each collision run must be a NamedTuple"))
    end
    return t
end

function _collision_label(run, idx::Int)
    return hasproperty(run, :label) ? string(getproperty(run, :label)) : "Run $idx"
end

function _collision_vdim(run::NamedTuple)
    mom = _require_field(run, :momentum, "run")
    if mom isa AbstractVector
        return 1
    elseif mom isa AbstractMatrix
        return 2
    else
        throw(ArgumentError("momentum must be a vector (1D) or a 2 × n matrix (2D)"))
    end
end

function _collision_time_span(t_vecs)
    t_lo = Inf
    t_hi = -Inf
    for tv in t_vecs
        for x in tv
            xf = Float64(x)
            if isfinite(xf)
                xf < t_lo && (t_lo = xf)
                xf > t_hi && (t_hi = xf)
            end
        end
    end
    isfinite(t_lo) && isfinite(t_hi) ||
        throw(ArgumentError("no finite time values to span"))
    t_hi > t_lo || (t_hi = t_lo + max(abs(t_lo) * 1e-6, 1.0))
    return t_lo, t_hi
end

# Scale-safe relative drift `|q - q0| / |q0|` in `Float64`, avoiding intermediate overflow at
# extreme magnitudes such as `±floatmax(Float64) / 2`.
@inline function _rel_drift_f64(q::Float64, q0::Float64)
    isfinite(q) || return NaN
    d = q - q0
    if isfinite(d)
        r = abs(d) / abs(q0)
        isfinite(r) && return r
    end
    return abs(q / q0 - 1.0)
end

# Scale-safe relative drift preserving the floating-point element type `T` for the two-argument
# `plot_conservation(t, quantities)` overload.
function _rel_drift_typed(Q::AbstractVector, Q0)
    T = float(isconcretetype(eltype(Q)) ? eltype(Q) : Float64)
    q0 = T(Q0)
    out = Vector{T}(undef, length(Q))
    idx = 1
    for q_raw in Q
        q = T(q_raw)
        if !isfinite(q)
            out[idx] = T(NaN)
        else
            d = q - q0
            r = isfinite(d) ? abs(d) / abs(q0) : T(Inf)
            out[idx] = isfinite(r) ? r : abs(q / q0 - one(T))
        end
        idx += 1
    end
    return out
end

function _collision_validate_conservation(run::NamedTuple)
    t_raw = _require_field(run, :t, "run")
    m_raw = _require_field(run, :mass, "run")
    e_raw = _require_field(run, :energy, "run")
    t = _vec_f64(t_raw, "t")
    n = length(t)
    n ≥ 2 || throw(ArgumentError("a collision run must hold at least two times, got $n"))
    m = _vec_f64(m_raw, "mass")
    e = _vec_f64(e_raw, "energy")
    length(m) == n || throw(DimensionMismatch(
        "mass holds $(length(m)) values; t holds $n"))
    length(e) == n || throw(DimensionMismatch(
        "energy holds $(length(e)) values; t holds $n"))
    vdim = _collision_vdim(run)
    if vdim == 1
        p = _vec_f64(run.momentum, "momentum")
        length(p) == n || throw(DimensionMismatch(
            "momentum holds $(length(p)) values; t holds $n"))
        p0 = p[1]
        isfinite(p0) ||
            throw(ArgumentError("initial momentum must be finite, got $p0"))
    else
        P = _mat_f64(run.momentum, "momentum")
        size(P, 1) == 2 || throw(DimensionMismatch(
            "2D momentum must have 2 rows, got $(size(P, 1))"))
        size(P, 2) == n || throw(DimensionMismatch(
            "momentum holds $(size(P, 2)) columns; t holds $n"))
        p01, p02 = P[1, 1], P[2, 1]
        isfinite(p01) && isfinite(p02) ||
            throw(ArgumentError("initial momentum must be finite, got ($p01, $p02)"))
    end
    m0 = m[1]
    e0 = e[1]
    isfinite(m0) && !iszero(m0) ||
        throw(ArgumentError("initial mass must be finite and non-zero, got $m0"))
    isfinite(e0) && !iszero(e0) ||
        throw(ArgumentError("initial energy must be finite and non-zero, got $e0"))
    return vdim
end

function _clipped_run_drifts(run::NamedTuple, floor_val::Float64)
    t_all = _vec_f64(run.t, "t")
    m = _vec_f64(run.mass, "mass")
    e = _vec_f64(run.energy, "energy")
    dm_c = _collision_clip_log([_rel_drift_f64(x, m[1]) for x in m], floor_val)
    de_c = _collision_clip_log([_rel_drift_f64(x, e[1]) for x in e], floor_val)
    dp_c = if _collision_vdim(run) == 1
        p = _vec_f64(run.momentum, "momentum")
        _collision_clip_log([abs(x - p[1]) for x in p], floor_val)
    else
        P = _mat_f64(run.momentum, "momentum")
        _collision_clip_log(
            [hypot(P[1, k] - P[1, 1], P[2, k] - P[2, 1]) for k in eachindex(t_all)],
            floor_val)
    end
    return t_all, dm_c, dp_c, de_c
end

function _collision_drifts(run::NamedTuple)
    t = _vec_f64(run.t, "t")
    m = _vec_f64(run.mass, "mass")
    e = _vec_f64(run.energy, "energy")
    m0 = m[1]
    e0 = e[1]
    dm = [_rel_drift_f64(x, m0) for x in m]
    de = [_rel_drift_f64(x, e0) for x in e]
    vdim = _collision_vdim(run)
    dp = if vdim == 1
        p = _vec_f64(run.momentum, "momentum")
        p0 = p[1]
        [abs(x - p0) for x in p]
    else
        P = _mat_f64(run.momentum, "momentum")
        p01, p02 = P[1, 1], P[2, 1]
        [hypot(P[1, k] - p01, P[2, k] - p02) for k in eachindex(t)]
    end
    tm, dmf = _finite_pairs(t, dm, "t", "mass")
    tp, dpf = _finite_pairs(t, dp, "t", "momentum")
    te, def = _finite_pairs(t, de, "t", "energy")
    return vdim, t, (tm, dmf), (tp, dpf), (te, def)
end

function _collision_drift_floor(series_list)
    min_pos = Inf
    for s in series_list
        for x in s
            xf = Float64(x)
            if isfinite(xf) && xf > 0 && xf < min_pos
                min_pos = xf
            end
        end
    end
    return isfinite(min_pos) ? max(floatmin(Float64), min_pos / 10.0) : 1e-17
end

function _collision_clip_log(v::AbstractVector{<:Real}, floor_val::Float64)
    return [isfinite(Float64(x)) ? max(Float64(x), floor_val) : NaN for x in v]
end

function _collision_log_limits(series_list, floor_val::Float64)
    lo = Inf
    hi = -Inf
    for s in series_list
        for x in s
            xf = Float64(x)
            if isfinite(xf)
                xc = max(xf, floor_val)
                xc < lo && (lo = xc)
                xc > hi && (hi = xc)
            end
        end
    end
    if !isfinite(lo) || !isfinite(hi)
        lo = floor_val
        hi = floor_val
    end
    lo_lim = max(lo * (hi ≤ lo ? 0.1 : 0.5), floatmin(Float64))
    hi_lim = min(hi * (hi ≤ lo ? 10.0 : 3.0), floatmax(Float64))
    if !(hi_lim > lo_lim)
        if lo_lim ≥ floatmax(Float64) / 10.0
            lo_lim = hi_lim / 100.0
        else
            hi_lim = min(lo_lim * 100.0, floatmax(Float64))
        end
    end
    return lo_lim, hi_lim
end

function _collision_contour_levels(fmax::Real, nlevels::Integer)
    fm = Float64(fmax)
    isfinite(fm) && fm > 0 || return Float64[]
    nl = Int(nlevels)
    nl == 1 && return [0.5 * fm]
    return collect(range(0.08 * fm, 0.92 * fm; length = nl))
end

function _finite_extrema(arrays...; default::Tuple{Float64, Float64} = (0.0, 1.0))
    lo = Inf
    hi = -Inf
    for arr in arrays
        arr === nothing && continue
        for x in arr
            xf = Float64(x)
            if isfinite(xf)
                xf < lo && (lo = xf)
                xf > hi && (hi = xf)
            end
        end
    end
    return isfinite(lo) && isfinite(hi) ? (lo, hi) : default
end

function _collision_check_time_overlap(t1::AbstractVector{<:Real},
        t2::AbstractVector{<:Real})
    lo1, hi1 = _finite_extrema(t1; default = (NaN, NaN))
    lo2, hi2 = _finite_extrema(t2; default = (NaN, NaN))
    isfinite(lo1) && isfinite(lo2) ||
        throw(ArgumentError("the two collision runs share no overlapping time interval"))
    t_start = max(lo1, lo2)
    t_end = min(hi1, hi2)
    tol = 64.0 * eps(Float64) * max(abs(t_start), abs(t_end), floatmin(Float64))
    t_end + tol ≥ t_start ||
        throw(ArgumentError("the two collision runs share no overlapping time interval"))
    return t_start, t_end, tol
end

function _collision_check_all_time_overlaps(t_vecs)
    length(t_vecs) < 2 && return nothing
    for i in 1:(length(t_vecs) - 1), j in (i + 1):length(t_vecs)

        _collision_check_time_overlap(t_vecs[i], t_vecs[j])
    end
    return nothing
end

function _linear_interp(t_src::Vector{Float64}, y_src::Vector{Float64},
        t_dst::Vector{Float64})
    n_src = length(t_src)
    out = similar(t_dst)
    j = 1
    for i in eachindex(t_dst)
        ti = t_dst[i]
        while j < n_src && t_src[j + 1] < ti
            j += 1
        end
        if j ≥ n_src || t_src[j + 1] == t_src[j]
            out[i] = y_src[min(j, n_src)]
        else
            dt = t_src[j + 1] - t_src[j]
            α = if isfinite(dt)
                dt > 0 ? clamp((ti - t_src[j]) / dt, 0.0, 1.0) : 0.0
            else
                half_dt = 0.5 * t_src[j + 1] - 0.5 * t_src[j]
                half_dt > 0 ? clamp((0.5 * ti - 0.5 * t_src[j]) / half_dt, 0.0, 1.0) : 0.0
            end
            out[i] = (1.0 - α) * y_src[j] + α * y_src[j + 1]
        end
    end
    return out
end

function _collision_interp_common(t1_raw, y1_raw, t2_raw, y2_raw)
    t1, y1 = _finite_pairs(_vec_f64(t1_raw, "t"), _vec_f64(y1_raw, "y1"), "t", "y1")
    t2, y2 = _finite_pairs(_vec_f64(t2_raw, "t"), _vec_f64(y2_raw, "y2"), "t", "y2")
    if !issorted(t1)
        p1 = sortperm(t1)
        t1, y1 = t1[p1], y1[p1]
    end
    if !issorted(t2)
        p2 = sortperm(t2)
        t2, y2 = t2[p2], y2[p2]
    end
    t_start, t_end, tol = _collision_check_time_overlap(t1, t2)
    idx1 = findall(x -> t_start - tol ≤ x ≤ t_end + tol, t1)
    if !isempty(idx1)
        t_sub = t1[idx1]
        return t_sub, y1[idx1] .- _linear_interp(t2, y2, t_sub)
    end
    idx2 = findall(x -> t_start - tol ≤ x ≤ t_end + tol, t2)
    !isempty(idx2) ||
        throw(ArgumentError("the two collision runs share no overlapping time interval"))
    t_sub = t2[idx2]
    return t_sub, _linear_interp(t1, y1, t_sub) .- y2[idx2]
end

function _eval_ref_1d(ref, vgrid::Vector{Float64})
    ref === nothing && return nothing
    if ref isa AbstractVector
        length(ref) == length(vgrid) || throw(DimensionMismatch(
            "ref holds $(length(ref)) values; expected $(length(vgrid))"))
        return _vec_f64(ref, "ref")
    elseif applicable(ref, vgrid[1])
        return [Float64(ref(v)) for v in vgrid]
    else
        throw(ArgumentError(
            "ref must be a vector of length $(length(vgrid)) or a callable f(v)"))
    end
end

function _eval_ref_2d(ref, gv1::Vector{Float64}, gv2::Vector{Float64})
    ref === nothing && return nothing
    n1, n2 = length(gv1), length(gv2)
    if ref isa AbstractMatrix
        size(ref) == (n1, n2) || throw(DimensionMismatch(
            "ref has size $(size(ref)); expected ($n1, $n2)"))
        return _mat_f64(ref, "ref")
    elseif applicable(ref, gv1[1], gv2[1])
        return [Float64(ref(v1, v2)) for v1 in gv1, v2 in gv2]
    elseif applicable(ref, (gv1[1], gv2[1]))
        return [Float64(ref((v1, v2))) for v1 in gv1, v2 in gv2]
    else
        throw(ArgumentError(
            "ref must be a matrix of size ($n1, $n2) or a callable f(v1, v2) / f((v1, v2))"))
    end
end

# ------------------------------------------------------------------------------
# Unified `plot_distribution` methods
# ------------------------------------------------------------------------------

function _maxwellian_moments(dist::ParticleDistribution{DT, 1, 1}, xdomain) where {DT}
    finite = isfinite.(dist.particles.x[1, :]) .& isfinite.(dist.particles.v[1, :]) .&
             isfinite.(dist.particles.w[1, :])
    w = dist.particles.w[1, finite]
    v = dist.particles.v[1, finite]
    W = sum(w; init = zero(DT))
    W > 0 || throw(ArgumentError("the initial distribution has no positive mass"))
    u = sum(w .* v) / W
    T = sum(w .* (v .- u) .^ 2) / W
    T > 0 || throw(ArgumentError("the initial distribution has no positive temperature"))
    return W / (last(xdomain) - first(xdomain)), u, T
end

function VlasovMethods.plot_distribution(
        f_init::ParticleDistribution{DT1, 1, 1},
        f_final::ParticleDistribution{DT2, 1, 1};
        xdomain, vdomain, nx::Integer = 100, nv::Integer = 100,
        title::AbstractString = "") where {DT1, DT2}
    iszero(length(f_init.particles)) && throw(ArgumentError("`f_init` holds no particle"))
    iszero(length(f_final.particles)) && throw(ArgumentError("`f_final` holds no particle"))
    h_init = _histogram(f_init, xdomain, vdomain, nx, nv)
    h_final = _histogram(f_final, xdomain, vdomain, nx, nv)
    n, u, T = _maxwellian_moments(f_init, xdomain)

    xedges, vedges, _ = h_init
    xc = (xedges[1:(end - 1)] .+ xedges[2:end]) ./ 2
    vc = (vedges[1:(end - 1)] .+ vedges[2:end]) ./ 2
    M = [n / sqrt(2 * DT1(π) * T) * exp(-(v - u)^2 / (2 * T)) for _ in xc, v in vc]

    fig = Figure()
    if !isempty(title)
        Label(fig[0, 1:2], String(title); fontsize = 15, font = :bold)
    end
    for (column, (_, _, F), subtitle) in zip(1:2, (h_init, h_final), ("initial", "final"))
        ax = Axis(fig[1, column]; xlabel = "x", ylabel = "v", title = subtitle)
        heatmap!(ax, xedges, vedges, F)
        contour!(ax, xc, vc, M; color = :white)
    end
    return fig
end

function VlasovMethods.plot_distribution(dist::SplineDistribution{DT, XD, 1};
        vdomain = nothing, npoints::Integer = 201, ref = nothing,
        ref_label::AbstractString = "reference",
        particles::Union{Nothing, ParticleDistribution{<:Real, <:Any, 1}} = nothing,
        nbins::Integer = 80, title::AbstractString = "") where {DT, XD}
    np = _check_positive_int(npoints, "npoints")
    np ≥ 2 || throw(ArgumentError("npoints must be at least 2, got $npoints"))
    nb = _check_positive_int(nbins, "nbins")
    va, vb = vdomain === nothing ? _spline_domain_1d(dist) :
             _extract_domain_1d(vdomain, "vdomain")
    vgrid = collect(range(va, vb; length = np))
    fvals = [Float64(dist.spline(v)) for v in vgrid]
    ref_vals = _eval_ref_1d(ref, vgrid)

    fig = Figure(size = (720, 420), fontsize = 13)
    ax = Axis(fig[1, 1]; xlabel = "v", ylabel = "f(v)", title = String(title))
    has_legend = false
    if particles !== nothing
        iszero(length(particles.particles)) &&
            throw(ArgumentError("`particles` holds no particle"))
        ed = collect(range(va, vb; length = nb + 1))
        centers, widths, heights = _weighted_histogram_1d(
            vec(particles.particles.v), vec(particles.particles.w), ed)
        barplot!(ax, centers, heights; width = widths, gap = 0,
            color = (:steelblue, 0.35), label = "particles")
        has_legend = true
    end
    lines!(ax, vgrid, fvals; color = :steelblue, linewidth = 2.0, label = "fₛ(v)")
    if any(x -> isfinite(x) && x < 0, fvals)
        hlines!(ax, [0.0]; color = :magenta, linestyle = :dash, linewidth = 1.2,
            label = "fₛ = 0")
        has_legend = true
    end
    if ref_vals !== nothing
        lines!(ax, vgrid, ref_vals; color = :darkorange, linestyle = :dot,
            linewidth = 2.0, label = String(ref_label))
        has_legend = true
    end
    xlims!(ax, va, vb)
    has_legend && axislegend(ax; position = :rt, labelsize = 11)
    return fig
end

function VlasovMethods.plot_distribution(
        f_init::SplineDistribution{DT1, XD1, 1},
        f_final::SplineDistribution{DT2, XD2, 1};
        vdomain = nothing, npoints::Integer = 201,
        ref_init = nothing, ref_final = nothing,
        ref_label::AbstractString = "eq. Maxwellian",
        subtitle_init::AbstractString = "Initial",
        subtitle_final::AbstractString = "Final",
        title::AbstractString = "") where {DT1, XD1, DT2, XD2}
    np = _check_positive_int(npoints, "npoints")
    np ≥ 2 || throw(ArgumentError("npoints must be at least 2, got $npoints"))
    va, vb = vdomain === nothing ? _spline_domain_1d(f_init) :
             _extract_domain_1d(vdomain, "vdomain")
    vgrid = collect(range(va, vb; length = np))
    fi = [Float64(f_init.spline(v)) for v in vgrid]
    ff = [Float64(f_final.spline(v)) for v in vgrid]
    ri = _eval_ref_1d(ref_init, vgrid)
    rf = _eval_ref_1d(ref_final, vgrid)
    return _plot_distribution_1d_pair(
        fi, ff, vgrid; title, subtitle_init, subtitle_final,
        ref_init = ri, ref_final = rf, ref_label)
end

function VlasovMethods.plot_distribution(
        pdist::ParticleDistribution{DT1, XD1, 1},
        sdist::SplineDistribution{DT2, XD2, 1};
        vdomain = nothing, npoints::Integer = 201, nbins::Integer = 80,
        ref = nothing, ref_label::AbstractString = "eq. Maxwellian",
        title::AbstractString = "") where {DT1, XD1, DT2, XD2}
    return VlasovMethods.plot_distribution(sdist; vdomain, npoints, ref, ref_label,
        particles = pdist, nbins, title)
end

function _plot_distribution_1d_pair(
        f_init::Vector{Float64}, f_final::Vector{Float64}, grid_v::Vector{Float64};
        title::AbstractString = "", subtitle_init::AbstractString = "Initial",
        subtitle_final::AbstractString = "Final",
        ref_init::Union{Nothing, Vector{Float64}} = nothing,
        ref_final::Union{Nothing, Vector{Float64}} = nothing,
        ref_label::AbstractString = "eq. Maxwellian")
    va, vb = grid_v[1], grid_v[end]
    fig = Figure(size = (980, 420), fontsize = 13)
    if !isempty(title)
        Label(fig[0, 1:2], String(title); fontsize = 15, font = :bold)
    end
    for (col, fvals, rvals, sub) in (
        (1, f_init, ref_init, subtitle_init), (2, f_final, ref_final, subtitle_final))
        ax = Axis(fig[1, col]; xlabel = "v", ylabel = col == 1 ? "f(v)" : "",
            title = String(sub))
        lines!(ax, grid_v, fvals; color = :steelblue, linewidth = 2.0, label = "fₛ(v)")
        has_extra = false
        if any(x -> isfinite(x) && x < 0, fvals)
            hlines!(ax, [0.0]; color = :magenta, linestyle = :dash, linewidth = 1.2,
                label = "fₛ = 0")
            has_extra = true
        end
        if rvals !== nothing
            lines!(ax, grid_v, rvals; color = :darkorange, linestyle = :dot,
                linewidth = 2.0, label = String(ref_label))
            has_extra = true
        end
        xlims!(ax, va, vb)
        has_extra && axislegend(ax; position = :rt, labelsize = 11)
    end
    return fig
end

function VlasovMethods.plot_distribution(
        f_init::AbstractVector{<:Real}, f_final::AbstractVector{<:Real},
        grid_v::AbstractVector{<:Real};
        title::AbstractString = "",
        subtitle_init::AbstractString = "Initial",
        subtitle_final::AbstractString = "Final",
        ref_init::Union{Nothing, AbstractVector{<:Real}} = nothing,
        ref_final::Union{Nothing, AbstractVector{<:Real}} = nothing,
        ref_label::AbstractString = "eq. Maxwellian")
    gv = _check_grid(grid_v, "grid_v")
    ng = length(gv)
    length(f_init) == ng || throw(DimensionMismatch(
        "f_init holds $(length(f_init)) values; expected $ng"))
    length(f_final) == ng || throw(DimensionMismatch(
        "f_final holds $(length(f_final)) values; expected $ng"))
    fi = _vec_f64(f_init, "f_init")
    ff = _vec_f64(f_final, "f_final")
    ri = ref_init === nothing ? nothing : _eval_ref_1d(ref_init, gv)
    rf = ref_final === nothing ? nothing : _eval_ref_1d(ref_final, gv)
    return _plot_distribution_1d_pair(
        fi, ff, gv; title, subtitle_init, subtitle_final,
        ref_init = ri, ref_final = rf, ref_label)
end

function _draw_2d_panel!(ax, hm_x, hm_y, hm_data, gv1, gv2, fs_mat, ref_mat,
        cmax::Float64, levels::Vector{Float64})
    hm = heatmap!(ax, hm_x, hm_y, hm_data; colormap = :viridis, colorrange = (0.0, cmax))
    if !isempty(levels)
        contour!(ax, gv1, gv2, fs_mat; levels, color = :white, linewidth = 1.3)
        if ref_mat !== nothing
            contour!(ax, gv1, gv2, ref_mat; levels, color = :orange,
                linestyle = :dot, linewidth = 1.8)
        end
    end
    fmin, fmax = _finite_extrema(fs_mat; default = (0.0, 0.0))
    if fmin < 0 < fmax
        contour!(ax, gv1, gv2, fs_mat; levels = [0.0], color = :magenta,
            linestyle = :dash, linewidth = 1.5)
    end
    return hm
end

function _add_2d_legend_and_colorbar!(fig, ax, cb_col::Int, hm, has_ref::Bool,
        ref_label::AbstractString; contour_label::AbstractString = "fₛ contours",
        labelsize::Int = 11, cb_width = nothing)
    elems = [
        LineElement(color = :white, linewidth = 1.5),
        LineElement(color = :magenta, linestyle = :dash, linewidth = 1.5)
    ]
    labels = [String(contour_label), "fₛ = 0"]
    if has_ref
        push!(elems, LineElement(color = :orange, linestyle = :dot, linewidth = 2.0))
        push!(labels, String(ref_label))
    end
    axislegend(ax, elems, labels; position = :rt,
        backgroundcolor = (:black, 0.55), labelcolor = :white, framecolor = :white,
        labelsize)
    if cb_width === nothing
        Colorbar(fig[1, cb_col], hm; label = "Density f(v₁, v₂)")
    else
        Colorbar(fig[1, cb_col], hm; label = "Density f(v₁, v₂)", width = cb_width)
    end
    return nothing
end

function VlasovMethods.plot_distribution(dist::SplineDistribution{DT, XD, 2};
        domain = nothing, npoints::Integer = 65, ref = nothing,
        ref_label::AbstractString = "reference", nlevels::Integer = 6,
        title::AbstractString = "") where {DT, XD}
    np = _check_positive_int(npoints, "npoints")
    np ≥ 2 || throw(ArgumentError("npoints must be at least 2, got $npoints"))
    nl = _check_positive_int(nlevels, "nlevels")
    (v1a, v1b), (v2a, v2b) = _resolve_domain_2d(domain, dist)
    gv1 = collect(range(v1a, v1b; length = np))
    gv2 = collect(range(v2a, v2b; length = np))
    fs = [Float64(dist.spline((v1, v2))) for v1 in gv1, v2 in gv2]
    ref_mat = _eval_ref_2d(ref, gv1, gv2)

    _, fmax_raw = _finite_extrema(fs; default = (0.0, 0.0))
    cmax = max(fmax_raw, 1e-12)
    levels = _collision_contour_levels(cmax, nl)

    fig = Figure(size = (620, 480), fontsize = 13)
    ax = Axis(fig[1, 1]; xlabel = "v₁", ylabel = "v₂", title = String(title),
        aspect = 1, limits = (v1a, v1b, v2a, v2b))
    hm = _draw_2d_panel!(ax, gv1, gv2, fs, gv1, gv2, fs, ref_mat, cmax, levels)
    _add_2d_legend_and_colorbar!(fig, ax, 2, hm, ref_mat !== nothing, ref_label)
    return fig
end

function VlasovMethods.plot_distribution(
        f_init::SplineDistribution{DT1, XD1, 2},
        f_final::SplineDistribution{DT2, XD2, 2};
        domain = nothing, npoints::Integer = 65,
        ref_init = nothing, ref_final = nothing,
        ref_label::AbstractString = "eq. Maxwellian",
        subtitle_init::AbstractString = "Initial",
        subtitle_final::AbstractString = "Final",
        nlevels::Integer = 6, title::AbstractString = "") where {DT1, XD1, DT2, XD2}
    np = _check_positive_int(npoints, "npoints")
    np ≥ 2 || throw(ArgumentError("npoints must be at least 2, got $npoints"))
    nl = _check_positive_int(nlevels, "nlevels")
    (v1a, v1b), (v2a, v2b) = _resolve_domain_2d(domain, f_init)
    gv1 = collect(range(v1a, v1b; length = np))
    gv2 = collect(range(v2a, v2b; length = np))
    fi = [Float64(f_init.spline((v1, v2))) for v1 in gv1, v2 in gv2]
    ff = [Float64(f_final.spline((v1, v2))) for v1 in gv1, v2 in gv2]
    ri = _eval_ref_2d(ref_init, gv1, gv2)
    rf = _eval_ref_2d(ref_final, gv1, gv2)

    _, fmax_raw = _finite_extrema(fi, ff; default = (0.0, 0.0))
    cmax = max(fmax_raw, 1e-12)
    levels = _collision_contour_levels(cmax, nl)

    fig = Figure(size = (1020, 470), fontsize = 13)
    if !isempty(title)
        Label(fig[0, 1:3], String(title); fontsize = 15, font = :bold)
    end
    ax1 = Axis(fig[1, 1]; xlabel = "v₁", ylabel = "v₂", title = String(subtitle_init),
        aspect = 1, limits = (v1a, v1b, v2a, v2b))
    ax2 = Axis(fig[1, 2]; xlabel = "v₁", ylabel = "v₂", title = String(subtitle_final),
        aspect = 1, limits = (v1a, v1b, v2a, v2b))
    hm = _draw_2d_panel!(ax1, gv1, gv2, fi, gv1, gv2, fi, ri, cmax, levels)
    _draw_2d_panel!(ax2, gv1, gv2, ff, gv1, gv2, ff, rf, cmax, levels)
    _add_2d_legend_and_colorbar!(
        fig, ax1, 3, hm, ri !== nothing || rf !== nothing, ref_label)
    return fig
end

function VlasovMethods.plot_distribution(
        pdist::ParticleDistribution{DT1, XD1, 2},
        sdist::SplineDistribution{DT2, XD2, 2};
        domain = nothing, npoints::Integer = 65, edges = nothing,
        ref = nothing, ref_label::AbstractString = "eq. Maxwellian",
        nlevels::Integer = 6, title::AbstractString = "") where {DT1, XD1, DT2, XD2}
    iszero(length(pdist.particles)) && throw(ArgumentError("`pdist` holds no particle"))
    np = _check_positive_int(npoints, "npoints")
    np ≥ 2 || throw(ArgumentError("npoints must be at least 2, got $npoints"))
    nl = _check_positive_int(nlevels, "nlevels")
    (v1a, v1b), (v2a, v2b) = _resolve_domain_2d(domain, sdist)
    gv1 = collect(range(v1a, v1b; length = np))
    gv2 = collect(range(v2a, v2b; length = np))
    fs = [Float64(sdist.spline((v1, v2))) for v1 in gv1, v2 in gv2]
    ref_mat = _eval_ref_2d(ref, gv1, gv2)

    ed1 = edges === nothing ? collect(range(v1a, v1b; length = 25)) :
          _check_grid(edges, "edges")
    ed2 = edges === nothing ? collect(range(v2a, v2b; length = 25)) : ed1
    H = _mat_f64(weighted_histogram_2d(
        _mat_f64(pdist.particles.v, "v"), _vec_f64(vec(pdist.particles.w), "w"), ed1, ed2))

    _, hmax = _finite_extrema(H; default = (0.0, 0.0))
    _, fmax_raw = _finite_extrema(fs; default = (0.0, 0.0))
    cmax = max(hmax, fmax_raw, 1e-12)
    levels = _collision_contour_levels(max(fmax_raw, 1e-12), nl)

    fig = Figure(size = (1020, 470), fontsize = 13)
    if !isempty(title)
        Label(fig[0, 1:3], String(title); fontsize = 15, font = :bold)
    end
    ax1 = Axis(fig[1, 1]; xlabel = "v₁", ylabel = "v₂", title = "Particles + fₛ contours",
        aspect = 1, limits = (v1a, v1b, v2a, v2b))
    ax2 = Axis(fig[1, 2]; xlabel = "v₁", ylabel = "v₂", title = "Spline fₛ",
        aspect = 1, limits = (v1a, v1b, v2a, v2b))
    hm = _draw_2d_panel!(ax1, ed1, ed2, H, gv1, gv2, fs, ref_mat, cmax, levels)
    _draw_2d_panel!(ax2, gv1, gv2, fs, gv1, gv2, fs, ref_mat, cmax, levels)
    _add_2d_legend_and_colorbar!(fig, ax1, 3, hm, ref_mat !== nothing, ref_label)
    return fig
end

function VlasovMethods.plot_distribution(
        f_init::AbstractMatrix{<:Real}, f_final::AbstractMatrix{<:Real},
        grid_v::AbstractVector{<:Real};
        domain::Real, title::AbstractString = "",
        subtitle_init::AbstractString = "Initial",
        subtitle_final::AbstractString = "Final",
        ref_init::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        ref_final::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        ref_label::AbstractString = "eq. Maxwellian",
        nlevels::Integer = 6)
    return VlasovMethods.plot_distribution(
        nothing, nothing, nothing, f_init, f_final, grid_v, nothing;
        domain, title, subtitle_init, subtitle_final, ref_init, ref_final, ref_label,
        nlevels)
end

function VlasovMethods.plot_distribution(
        v_init::Union{Nothing, AbstractMatrix{<:Real}},
        v_final::Union{Nothing, AbstractMatrix{<:Real}},
        w::Union{Nothing, AbstractVector{<:Real}},
        f_init::AbstractMatrix{<:Real}, f_final::AbstractMatrix{<:Real},
        grid_v::AbstractVector{<:Real},
        edges::Union{Nothing, AbstractVector{<:Real}} = nothing;
        domain::Real, title::AbstractString = "",
        subtitle_init::AbstractString = "Initial",
        subtitle_final::AbstractString = "Final",
        ref_init::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        ref_final::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        ref_label::AbstractString = "eq. Maxwellian",
        nlevels::Integer = 6)
    dom = _check_positive_scalar(domain, "domain")
    nl = _check_positive_int(nlevels, "nlevels")
    gv = _check_grid(grid_v, "grid_v")
    ng = length(gv)
    size(f_init) == (ng, ng) || throw(DimensionMismatch(
        "f_init has size $(size(f_init)); expected ($ng, $ng)"))
    size(f_final) == (ng, ng) || throw(DimensionMismatch(
        "f_final has size $(size(f_final)); expected ($ng, $ng)"))
    ref_init === nothing || size(ref_init) == (ng, ng) ||
        throw(DimensionMismatch(
            "ref_init has size $(size(ref_init)); expected ($ng, $ng)"))
    ref_final === nothing || size(ref_final) == (ng, ng) ||
        throw(DimensionMismatch(
            "ref_final has size $(size(ref_final)); expected ($ng, $ng)"))

    has_particles = v_init !== nothing || v_final !== nothing
    if has_particles
        w === nothing &&
            throw(ArgumentError("w must be provided when particle velocities are given"))
        edges === nothing &&
            throw(ArgumentError("edges must be provided when particle velocities are given"))
        ed = _check_grid(edges, "edges")
        wf = _vec_f64(w, "w")
    else
        w === nothing ||
            throw(ArgumentError("w was provided without particle velocities"))
        ed = edges === nothing ? nothing : _check_grid(edges, "edges")
        wf = nothing
    end

    fi = _mat_f64(f_init, "f_init")
    ff = _mat_f64(f_final, "f_final")
    ri = ref_init === nothing ? nothing : _mat_f64(ref_init, "ref_init")
    rf = ref_final === nothing ? nothing : _mat_f64(ref_final, "ref_final")

    H_init = v_init === nothing ? fi :
             _mat_f64(weighted_histogram_2d(_mat_f64(v_init, "v_init"), wf, ed, ed))
    H_final = v_final === nothing ? ff :
              _mat_f64(weighted_histogram_2d(_mat_f64(v_final, "v_final"), wf, ed, ed))
    x1_hm = v_init === nothing ? gv : ed
    x2_hm = v_final === nothing ? gv : ed

    _, hmax = _finite_extrema(H_init, H_final; default = (0.0, 0.0))
    _, fmax_raw = _finite_extrema(fi, ff; default = (0.0, 0.0))
    cmax = max(hmax, fmax_raw, 1e-12)
    levels = _collision_contour_levels(max(fmax_raw, 1e-12), nl)

    fig = Figure(size = (1020, 470), fontsize = 13)
    if !isempty(title)
        Label(fig[0, 1:3], String(title); fontsize = 15, font = :bold)
    end
    ax1 = Axis(fig[1, 1]; xlabel = "v₁", ylabel = "v₂", title = String(subtitle_init),
        aspect = 1, limits = (-dom, dom, -dom, dom))
    ax2 = Axis(fig[1, 2]; xlabel = "v₁", ylabel = "v₂", title = String(subtitle_final),
        aspect = 1, limits = (-dom, dom, -dom, dom))

    hm = _draw_2d_panel!(ax1, x1_hm, x1_hm, H_init, gv, gv, fi, ri, cmax, levels)
    _draw_2d_panel!(ax2, x2_hm, x2_hm, H_final, gv, gv, ff, rf, cmax, levels)
    _add_2d_legend_and_colorbar!(
        fig, ax1, 3, hm, ri !== nothing || rf !== nothing, ref_label)
    return fig
end

# ------------------------------------------------------------------------------
# Unified `plot_conservation` methods
# ------------------------------------------------------------------------------

function VlasovMethods.plot_conservation(t::AbstractVector{<:Real}, quantities;
        labels = ("mass", "momentum", "energy"), title::AbstractString = "")
    _check_not_bool(t, "t")
    isempty(quantities) && throw(ArgumentError("`quantities` holds no quantity"))
    length(labels) == length(quantities) || throw(_mismatch(
        "labels" => length(labels), "quantities" => length(quantities), "entries"))
    for (l, Q) in zip(labels, quantities)
        _check_not_bool(Q, string(l))
    end
    _check_lengths("t" => t, (string(l) => Q for (l, Q) in zip(labels, quantities))...)

    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "relative drift", yscale = log10,
        title = String(title))
    series = map(zip(labels, quantities)) do (label, Q)
        Q₀ = first(Q)
        isfinite(Q₀) && !iszero(Q₀) || throw(ArgumentError(
            "the initial value of `$label` is $Q₀, so its relative drift is not defined"))
        x, drift = _finite_pairs(t, _rel_drift_typed(Q, Q₀), "t", label)
        (string(label), x, _log_values(drift, label))
    end
    plotted = map(series, _log_axis(map(last, series))) do (label, x, _), (keep, y)
        _series!(ax, x[keep], y[keep]; label = label)
        y[keep]
    end
    _flat_log_limits!(ylims!, ax, plotted)
    _time_limits!(ax, t)
    axislegend(ax)
    return fig
end

function VlasovMethods.plot_conservation(runs; title::AbstractString = "")
    run_list = _collision_runs_tuple(runs)
    for r in run_list
        _collision_validate_conservation(r)
    end

    parsed = [_collision_drifts(r) for r in run_list]
    all_series = Vector{Float64}[]
    t_vecs = Vector{Float64}[]
    for (_, tv, (_, dm), (_, dp), (_, de)) in parsed
        push!(t_vecs, tv)
        push!(all_series, dm, dp, de)
    end
    floor_val = _collision_drift_floor(all_series)
    ylo, yhi = _collision_log_limits(all_series, floor_val)
    t_lo, t_hi = _collision_time_span(t_vecs)

    fig = Figure(size = (820, 420), fontsize = 13)
    ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "Drift (log₁₀)", yscale = log10,
        title = String(title), xautolimitmargin = (0.0f0, 0.0f0))

    if length(run_list) == 1
        vdim, _, (tm, dm), (tp, dp), (te, de) = parsed[1]
        plbl = vdim == 1 ? "Momentum |ΔP|" : "Momentum ‖ΔP‖₂"
        _series!(ax, te, _collision_clip_log(de, floor_val); color = :steelblue,
            linewidth = 2.0, label = "Energy |ΔE|/E₀")
        _series!(ax, tp, _collision_clip_log(dp, floor_val); color = :darkorange,
            linewidth = 1.8, linestyle = :dash, label = plbl)
        _series!(ax, tm, _collision_clip_log(dm, floor_val); color = :seagreen,
            linewidth = 1.5, linestyle = :dot, label = "Mass |ΔM|/M₀")
    else
        for (i, (r, (vdim, _, (tm, dm), (tp, dp), (te, de)))) in enumerate(zip(run_list, parsed))
            col = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))]
            lbl = _collision_label(r, i)
            plbl = vdim == 1 ? "$(lbl) momentum |ΔP|" : "$(lbl) momentum ‖ΔP‖₂"
            _series!(ax, te, _collision_clip_log(de, floor_val); color = col,
                linewidth = 1.9, label = "$(lbl) energy |ΔE|/E₀")
            _series!(ax, tp, _collision_clip_log(dp, floor_val); color = col,
                linewidth = 1.4, linestyle = :dash, label = plbl)
            _series!(ax, tm, _collision_clip_log(dm, floor_val); color = (col, 0.75),
                linewidth = 1.2, linestyle = :dot, label = "$(lbl) mass |ΔM|/M₀")
        end
    end

    xlims!(ax, t_lo, t_hi)
    ylims!(ax, ylo, yhi)
    axislegend(ax; position = :rb, labelsize = 10)
    return fig
end

# ------------------------------------------------------------------------------
# Unified `plot_entropy` methods
# ------------------------------------------------------------------------------

function VlasovMethods.plot_entropy(t::AbstractVector{<:Real}, S::AbstractVector{<:Real};
        title::AbstractString = "")
    _check_not_bool(t, "t")
    _check_not_bool(S, "S")
    _check_lengths("t" => t, "S" => S)

    fig = Figure()
    ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "S_h", title = String(title))
    tf, Sf = _finite_pairs(t, S, "t", "S")
    _series!(ax, tf, Sf)
    _time_limits!(ax, t)
    _safe_ylims!(ax, 1e-6, Sf)
    return fig
end

function _plot_relative_entropy_panel!(fig, col::Int, run_list, rel_pairs, t_lo, t_hi)
    all_H = [H for (_, H) in rel_pairs if H !== nothing]
    use_log = all(H -> all(≥(0), H), all_H)
    ax3 = Axis(fig[1, col]; xlabel = "t", ylabel = "H(f | f_eq)",
        yscale = use_log ? log10 : identity,
        title = "Relative entropy", xautolimitmargin = (0.0f0, 0.0f0))
    if use_log
        hfloor = _collision_drift_floor(all_H)
        hlo, hhi = _collision_log_limits(all_H, hfloor)
        for (i, (r, (tH, H))) in enumerate(zip(run_list, rel_pairs))
            H === nothing && continue
            col_c = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))]
            sty = _COLLISION_STYLES[mod1(i, length(_COLLISION_STYLES))]
            if length(run_list) == 1
                _series!(ax3, tH, _collision_clip_log(H, hfloor); color = col_c,
                    linewidth = 2.0)
            else
                _series!(ax3, tH, _collision_clip_log(H, hfloor); color = col_c,
                    linestyle = sty, linewidth = 2.0, label = _collision_label(r, i))
            end
        end
        ylims!(ax3, hlo, hhi)
    else
        for (i, (r, (tH, H))) in enumerate(zip(run_list, rel_pairs))
            H === nothing && continue
            col_c = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))]
            sty = _COLLISION_STYLES[mod1(i, length(_COLLISION_STYLES))]
            if length(run_list) == 1
                _series!(ax3, tH, H; color = col_c, linewidth = 2.0)
            else
                _series!(ax3, tH, H; color = col_c, linestyle = sty, linewidth = 2.0,
                    label = _collision_label(r, i))
            end
        end
        _safe_ylims!(ax3, 1e-6, all_H...)
    end
    xlims!(ax3, t_lo, t_hi)
    length(run_list) > 1 && axislegend(ax3; position = :rt, labelsize = 11)
    return nothing
end

function VlasovMethods.plot_entropy(runs; title::AbstractString = "")
    run_list = _collision_runs_tuple(runs)
    ent_pairs = Vector{Tuple{Vector{Float64}, Vector{Float64}}}(undef, length(run_list))
    rel_pairs = Vector{Tuple{
        Union{Nothing, Vector{Float64}}, Union{Nothing, Vector{Float64}}}}(
        undef, length(run_list))
    has_rel = false
    for (i, r) in enumerate(run_list)
        tv = _vec_f64(_require_field(r, :t, "run"), "t")
        n = length(tv)
        n ≥ 2 ||
            throw(ArgumentError("a collision run must hold at least two times, got $n"))
        ent_raw = _require_field(r, :entropy, "run")
        length(ent_raw) == n || throw(DimensionMismatch(
            "entropy holds $(length(ent_raw)) values; t holds $n"))
        tf, Sf = _finite_pairs(tv, _vec_f64(ent_raw, "entropy"), "t", "entropy")
        length(tf) ≥ 2 || throw(ArgumentError(
            "a collision run must hold at least two finite (t, entropy) pairs"))
        ent_pairs[i] = (tf, Sf)
        if hasproperty(r, :relative_entropy) && r.relative_entropy !== nothing
            length(r.relative_entropy) == n || throw(DimensionMismatch(
                "relative_entropy holds $(length(r.relative_entropy)) values; t holds $n"))
            tH, Hf = _finite_pairs(
                tv, _vec_f64(r.relative_entropy, "relative_entropy"), "t", "relative_entropy")
            rel_pairs[i] = (tH, Hf)
            has_rel = true
        else
            rel_pairs[i] = (nothing, nothing)
        end
    end

    _collision_check_all_time_overlaps([p[1] for p in ent_pairs])
    t_lo, t_hi = _collision_time_span([p[1] for p in ent_pairs])
    fig = Figure(size = has_rel ? (1380, 400) : (980, 400), fontsize = 13)
    ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "S_h(t)", title = String(title),
        xautolimitmargin = (0.0f0, 0.0f0))

    if length(run_list) == 1
        t, S = ent_pairs[1]
        lines!(ax1, t, S; color = :steelblue, linewidth = 2.0)
        xlims!(ax1, t_lo, t_hi)
        _safe_ylims!(ax1, 1e-6, S)

        # a step whose time or either entropy value is not finite has no increment
        tv = _vec_f64(run_list[1].t, "t")
        Sv = _vec_f64(run_list[1].entropy, "entropy")
        steps = [k
                 for k in 2:length(tv)
                 if isfinite(tv[k]) && isfinite(Sv[k - 1]) && isfinite(Sv[k])]
        dS = Sv[steps] .- Sv[steps .- 1]
        ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "ΔS_h = S_h(t_k) − S_h(t_{k−1})",
            title = "Per-step entropy change", xautolimitmargin = (0.0f0, 0.0f0))
        _series!(ax2, tv[steps], dS; color = :firebrick, linewidth = 1.6)
        hlines!(ax2, [0.0]; color = :black, linestyle = :dot, linewidth = 1.0)
        xlims!(ax2, t_lo, t_hi)
        _safe_ylims!(ax2, 1e-6, dS, 0.0)
    else
        for (i, (r, (t, S))) in enumerate(zip(run_list, ent_pairs))
            lines!(ax1, t, S;
                color = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))],
                linestyle = _COLLISION_STYLES[mod1(i, length(_COLLISION_STYLES))],
                linewidth = 2.0, label = _collision_label(r, i))
        end
        xlims!(ax1, t_lo, t_hi)
        _safe_ylims!(ax1, 1e-6, (p[2] for p in ent_pairs)...)
        axislegend(ax1; position = :rt, labelsize = 11)

        t_common, diff_S = _collision_interp_common(
            ent_pairs[1][1], ent_pairs[1][2], ent_pairs[2][1], ent_pairs[2][2])
        l1 = _collision_label(run_list[1], 1)
        l2 = _collision_label(run_list[2], 2)
        ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "S_h($(l1)) − S_h($(l2))",
            title = "Entropy difference", xautolimitmargin = (0.0f0, 0.0f0))
        _series!(ax2, t_common, diff_S; color = :purple, linewidth = 1.8)
        hlines!(ax2, [0.0]; color = :black, linestyle = :dot, linewidth = 1.0)
        c_lo, c_hi = first(t_common), last(t_common)
        xlims!(ax2, c_lo, c_hi > c_lo ? c_hi : c_lo + max(abs(c_lo) * 1e-6, 1.0))
        _safe_ylims!(ax2, 1e-6, diff_S, 0.0)
    end

    has_rel && _plot_relative_entropy_panel!(fig, 3, run_list, rel_pairs,
        _collision_time_span([p[1] for p in rel_pairs if p[1] !== nothing])...)
    return fig
end

# ------------------------------------------------------------------------------
# Unified `plot_moments` method
# ------------------------------------------------------------------------------

function _moments_run_dim(r::NamedTuple)
    has_2d = hasproperty(r, :T11) && r.T11 !== nothing &&
             hasproperty(r, :T22) && r.T22 !== nothing
    has_1d = (hasproperty(r, :kappa3) && r.kappa3 !== nothing) ||
             (hasproperty(r, :kappa4) && r.kappa4 !== nothing) ||
             (hasproperty(r, :temperature) && r.temperature !== nothing)
    has_2d && return 2
    has_1d && return 1
    throw(ArgumentError(
        "each run must provide 2D moments (T11, T22, M4) or 1D moments (kappa3, kappa4, or temperature)"))
end

function _plot_moments_1d(run_list, νf::Float64, title::AbstractString)
    has_k3 = any(r -> hasproperty(r, :kappa3) && r.kappa3 !== nothing, run_list)
    has_k4 = any(r -> hasproperty(r, :kappa4) && r.kappa4 !== nothing, run_list)
    if has_k3 || has_k4
        all(
            r -> (hasproperty(r, :kappa3) && r.kappa3 !== nothing) ||
                 (hasproperty(r, :kappa4) && r.kappa4 !== nothing),
            run_list) ||
            throw(ArgumentError(
                "all compared 1D runs must provide compatible moment fields (cumulants or temperature)"))
    end
    t_vecs = Vector{Float64}[]
    for r in run_list
        tv = _vec_f64(_require_field(r, :t, "run"), "t")
        n = length(tv)
        n ≥ 2 ||
            throw(ArgumentError("a collision run must hold at least two times, got $n"))
        push!(t_vecs, tv)
        if hasproperty(r, :kappa3) && r.kappa3 !== nothing
            length(r.kappa3) == n || throw(DimensionMismatch(
                "kappa3 holds $(length(r.kappa3)) values; t holds $n"))
        end
        if hasproperty(r, :kappa4) && r.kappa4 !== nothing
            length(r.kappa4) == n || throw(DimensionMismatch(
                "kappa4 holds $(length(r.kappa4)) values; t holds $n"))
        end
        if hasproperty(r, :temperature) && r.temperature !== nothing
            length(r.temperature) == n || throw(DimensionMismatch(
                "temperature holds $(length(r.temperature)) values; t holds $n"))
        end
    end
    _collision_check_all_time_overlaps(t_vecs)
    t_lo, t_hi = _collision_time_span(t_vecs)

    fig = Figure(size = (980, 400), fontsize = 13)
    if has_k3 || has_k4
        ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "Cumulants κ₃, κ₄",
            title = String(title), xautolimitmargin = (0.0f0, 0.0f0))
        ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "|κₘ(t)|", yscale = log10,
            title = "Cumulant decay", xautolimitmargin = (0.0f0, 0.0f0))

        abs_series = Vector{Float64}[]
        k3_data = Vector{Union{Nothing, Tuple{Vector{Float64}, Vector{Float64}}}}(
            nothing, length(run_list))
        k4_data = Vector{Union{Nothing, Tuple{Vector{Float64}, Vector{Float64}}}}(
            nothing, length(run_list))
        for (i, (r, tv)) in enumerate(zip(run_list, t_vecs))
            if hasproperty(r, :kappa3) && r.kappa3 !== nothing
                t3, y3 = _finite_pairs(tv, _vec_f64(r.kappa3, "kappa3"), "t", "kappa3")
                k3_data[i] = (t3, y3)
                push!(abs_series, abs.(y3))
            end
            if hasproperty(r, :kappa4) && r.kappa4 !== nothing
                t4, y4 = _finite_pairs(tv, _vec_f64(r.kappa4, "kappa4"), "t", "kappa4")
                k4_data[i] = (t4, y4)
                push!(abs_series, abs.(y4))
            end
        end
        cfloor = _collision_drift_floor(abs_series)
        clo, chi = _collision_log_limits(abs_series, cfloor)

        ax1_vals = Vector{Float64}[[0.0]]
        for (i, r) in enumerate(run_list)
            col = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))]
            lbl = _collision_label(r, i)
            prefix = length(run_list) == 1 ? "" : "$(lbl) "
            if k3_data[i] !== nothing
                t3, y3 = k3_data[i]
                _series!(ax1, t3, y3; color = col, linewidth = 2.0,
                    linestyle = :solid, label = "$(prefix)κ₃")
                push!(ax1_vals, y3)
                λ3 = decay_rate(t3, y3)
                tag3 = isfinite(λ3) ? " (λ = $(_collision_fmt(λ3)))" : ""
                _series!(ax2, t3, _collision_clip_log(abs.(y3), cfloor); color = col,
                    linewidth = 2.0, linestyle = :solid, label = "$(prefix)|κ₃|$(tag3)")
            end
            if k4_data[i] !== nothing
                t4, y4 = k4_data[i]
                col4 = length(run_list) == 1 ? :darkorange : col
                _series!(ax1, t4, y4; color = col4, linewidth = 2.0,
                    linestyle = :dash, label = "$(prefix)κ₄")
                push!(ax1_vals, y4)
                λ4 = decay_rate(t4, y4)
                tag4 = isfinite(λ4) ? " (λ = $(_collision_fmt(λ4)))" : ""
                _series!(ax2, t4, _collision_clip_log(abs.(y4), cfloor); color = col4,
                    linewidth = 2.0, linestyle = :dash, label = "$(prefix)|κ₄|$(tag4)")
            end
        end
        if νf > 0
            t_ref = collect(range(t_lo, t_hi; length = 200))
            if k3_data[1] !== nothing
                t0_3, y0_3 = k3_data[1][1][1], k3_data[1][2][1]
                ex3 = y0_3 .* exp.(-3.0 * νf .* (t_ref .- t0_3))
                lines!(ax1, t_ref, ex3; color = :black, linestyle = :dot, linewidth = 1.3,
                    label = "exact exp(−3ν(t − t₁))")
                push!(ax1_vals, ex3)
                if abs(y0_3) > 0
                    lines!(ax2, t_ref, _collision_clip_log(abs.(ex3), cfloor);
                        color = :black, linestyle = :dot, linewidth = 1.4,
                        label = "exact exp(−3ν(t − t₁))")
                end
            end
            if k4_data[1] !== nothing
                t0_4, y0_4 = k4_data[1][1][1], k4_data[1][2][1]
                ex4 = y0_4 .* exp.(-4.0 * νf .* (t_ref .- t0_4))
                lines!(ax1, t_ref, ex4; color = :gray35, linestyle = :dashdot,
                    linewidth = 1.3, label = "exact exp(−4ν(t − t₁))")
                push!(ax1_vals, ex4)
                if abs(y0_4) > 0
                    lines!(ax2, t_ref, _collision_clip_log(abs.(ex4), cfloor);
                        color = :gray35, linestyle = :dashdot, linewidth = 1.4,
                        label = "exact exp(−4ν(t − t₁))")
                end
            end
        end
        hlines!(ax1, [0.0]; color = :gray60, linestyle = :dot, linewidth = 1.0)
        xlims!(ax1, t_lo, t_hi)
        _safe_ylims!(ax1, 0.05, ax1_vals...)
        axislegend(ax1; position = :rt, labelsize = 10)
        xlims!(ax2, t_lo, t_hi)
        ylims!(ax2, clo, chi)
        axislegend(ax2; position = :rt, labelsize = 10)
    else
        ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "Temperature T(t)",
            title = String(title), xautolimitmargin = (0.0f0, 0.0f0))
        T_pairs = Vector{Tuple{Vector{Float64}, Vector{Float64}}}(undef, length(run_list))
        ax1_T = Vector{Float64}[]
        for (i, (r, tv)) in enumerate(zip(run_list, t_vecs))
            tT, Tf = _finite_pairs(tv, _vec_f64(r.temperature, "temperature"),
                "t", "temperature")
            T_pairs[i] = (tT, Tf)
            push!(ax1_T, Tf)
            _series!(ax1, tT, Tf;
                color = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))],
                linestyle = _COLLISION_STYLES[mod1(i, length(_COLLISION_STYLES))],
                linewidth = 2.0, label = _collision_label(r, i))
        end
        r0 = run_list[1]
        if hasproperty(r0, :T_eq) && r0.T_eq !== nothing
            Teq = _check_finite_scalar(r0.T_eq, "T_eq")
            hlines!(ax1, [Teq]; color = :gray45, linestyle = :dashdot, linewidth = 1.2,
                label = "T_eq = $(_collision_fmt(Teq))")
            push!(ax1_T, [Teq])
        end
        xlims!(ax1, t_lo, t_hi)
        _safe_ylims!(ax1, 0.02, ax1_T...)
        axislegend(ax1; position = :rt, labelsize = 10)

        if length(run_list) ≥ 2
            t_common, diff_T = _collision_interp_common(
                T_pairs[1][1], T_pairs[1][2], T_pairs[2][1], T_pairs[2][2])
            l1 = _collision_label(run_list[1], 1)
            l2 = _collision_label(run_list[2], 2)
            ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "T($(l1)) − T($(l2))",
                title = "Temperature difference", xautolimitmargin = (0.0f0, 0.0f0))
            _series!(ax2, t_common, diff_T; color = :purple, linewidth = 1.8)
            hlines!(ax2, [0.0]; color = :black, linestyle = :dot, linewidth = 1.0)
            c_lo, c_hi = first(t_common), last(t_common)
            xlims!(ax2, c_lo, c_hi > c_lo ? c_hi : c_lo + max(abs(c_lo) * 1e-6, 1.0))
            _safe_ylims!(ax2, 0.02, diff_T, 0.0)
        else
            tT, Tf = T_pairs[1]
            T_ref = hasproperty(r0, :T_eq) && r0.T_eq !== nothing ? Float64(r0.T_eq) :
                    Tf[1]
            gap = abs.(Tf .- T_ref)
            gfloor = _collision_drift_floor((gap,))
            glo, ghi = _collision_log_limits((gap,), gfloor)
            ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "|T(t) − T_ref|", yscale = log10,
                title = "Temperature relaxation", xautolimitmargin = (0.0f0, 0.0f0))
            λT = decay_rate(tT, gap)
            tagT = isfinite(λT) ? " (λ = $(_collision_fmt(λT)))" : ""
            _series!(ax2, tT, _collision_clip_log(gap, gfloor); color = :steelblue,
                linewidth = 2.0, label = "|T − T_ref|$(tagT)")
            if hasproperty(r0, :T_eq) && r0.T_eq !== nothing && νf > 0 && gap[1] > 0
                t_ref = collect(range(t_lo, t_hi; length = 200))
                lines!(ax2, t_ref,
                    _collision_clip_log(
                        gap[1] .* exp.(-2.0 * νf .* (t_ref .- tT[1])), gfloor);
                    color = :black, linestyle = :dot, linewidth = 1.5,
                    label = "exact exp(−2ν(t − t₁))")
            end
            xlims!(ax2, t_lo, t_hi)
            ylims!(ax2, glo, ghi)
            axislegend(ax2; position = :rt, labelsize = 10)
        end
    end
    return fig
end

function VlasovMethods.plot_moments(runs; case::AbstractString,
        gamma::Real = 0.0, nu::Real = 1.0, bkw_t0::Real = 0.2,
        title::AbstractString = "")
    _check_case(case)
    γf = _check_finite_scalar(gamma, "gamma")
    νf = _check_nonneg_scalar(nu, "nu")
    t0f = _check_nonneg_scalar(bkw_t0, "bkw_t0")
    run_list = _collision_runs_tuple(runs)
    dims = map(_moments_run_dim, run_list)
    allequal(dims) || throw(ArgumentError("cannot mix 1D and 2D runs in plot_moments"))

    if first(dims) == 1
        return _plot_moments_1d(run_list, νf, title)
    end

    t_vecs = Vector{Float64}[]
    T11_vecs = Vector{Float64}[]
    T22_vecs = Vector{Float64}[]
    M4_vecs = Vector{Float64}[]
    T12_vecs = Vector{Union{Nothing, Vector{Float64}}}(nothing, length(run_list))
    for (i, r) in enumerate(run_list)
        tv = _vec_f64(_require_field(r, :t, "run"), "t")
        n = length(tv)
        n ≥ 2 ||
            throw(ArgumentError("a collision run must hold at least two times, got $n"))
        length(r.T11) == n || throw(DimensionMismatch(
            "T11 holds $(length(r.T11)) values; t holds $n"))
        length(r.T22) == n || throw(DimensionMismatch(
            "T22 holds $(length(r.T22)) values; t holds $n"))
        hasproperty(r, :M4) && r.M4 !== nothing ||
            throw(ArgumentError("2D run must carry M4"))
        length(r.M4) == n || throw(DimensionMismatch(
            "M4 holds $(length(r.M4)) values; t holds $n"))
        push!(t_vecs, tv)
        push!(T11_vecs, _vec_f64(r.T11, "T11"))
        push!(T22_vecs, _vec_f64(r.T22, "T22"))
        push!(M4_vecs, _vec_f64(r.M4, "M4"))
        if hasproperty(r, :T12) && r.T12 !== nothing
            length(r.T12) == n || throw(DimensionMismatch(
                "T12 holds $(length(r.T12)) values; t holds $n"))
            T12_vecs[i] = _vec_f64(r.T12, "T12")
        end
    end

    _collision_check_all_time_overlaps(t_vecs)
    t_lo, t_hi = _collision_time_span(t_vecs)
    is_maxwell = γf == 0.0
    n0 = if hasproperty(run_list[1], :mass) && run_list[1].mass !== nothing &&
            !isempty(run_list[1].mass)
        m0 = Float64(first(run_list[1].mass))
        isfinite(m0) && m0 > 0 ? m0 : 1.0
    else
        1.0
    end
    λ_ex = 8.0 * νf * n0

    fig = Figure(size = (980, 400), fontsize = 13)

    if case == "bkw"
        ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "M₄(t)", title = String(title),
            xautolimitmargin = (0.0f0, 0.0f0))
        m4_pairs = Vector{Tuple{Vector{Float64}, Vector{Float64}}}(undef, length(run_list))
        ax1_m4 = Vector{Float64}[]
        for (i, (r, tv, m4v)) in enumerate(zip(run_list, t_vecs, M4_vecs))
            tm, ym = _finite_pairs(tv, m4v, "t", "M4")
            m4_pairs[i] = (tm, ym)
            push!(ax1_m4, ym)
            _series!(ax1, tm, ym;
                color = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))],
                linestyle = _COLLISION_STYLES[mod1(i, length(_COLLISION_STYLES))],
                linewidth = 2.0, label = _collision_label(r, i))
        end
        if is_maxwell
            t_ref = collect(range(t_lo, t_hi; length = 200))
            m4_ex = [bkw_fourth_moment(τ; t0 = t0f, ν = νf) for τ in t_ref]
            lines!(ax1, t_ref, m4_ex; color = :black, linestyle = :dot, linewidth = 1.6,
                label = "exact 8K(2−K)")
            push!(ax1_m4, m4_ex)
        end
        T_eq = 0.5 * T11_vecs[1][1] + 0.5 * T22_vecs[1][1]
        m4_eq = 8.0 * T_eq^2
        if isfinite(m4_eq)
            hlines!(ax1, [m4_eq]; color = :gray45, linestyle = :dashdot,
                linewidth = 1.2, label = "Maxwellian 8T_eq²")
            push!(ax1_m4, [m4_eq])
        end
        xlims!(ax1, t_lo, t_hi)
        _safe_ylims!(ax1, 0.05, ax1_m4...)
        axislegend(ax1; position = :rb, labelsize = 11)

        if is_maxwell
            ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "Relative error vs. exact",
                yscale = log10, title = "Fourth moment relative error",
                xautolimitmargin = (0.0f0, 0.0f0))
            err_series = Vector{Vector{Float64}}(undef, length(run_list))
            for (i, (tm, ym)) in enumerate(m4_pairs)
                ex = [bkw_fourth_moment(τ; t0 = t0f, ν = νf) for τ in tm]
                err_series[i] = [_rel_drift_f64(y, e) for (y, e) in zip(ym, ex)]
            end
            efloor = _collision_drift_floor(err_series)
            elo, ehi = _collision_log_limits(err_series, efloor)
            for (i, (r, (tm, _), err)) in enumerate(zip(run_list, m4_pairs, err_series))
                _series!(ax2, tm, _collision_clip_log(err, efloor);
                    color = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))],
                    linestyle = _COLLISION_STYLES[mod1(i, length(_COLLISION_STYLES))],
                    linewidth = 1.8, label = _collision_label(r, i))
            end
            xlims!(ax2, t_lo, t_hi)
            ylims!(ax2, elo, ehi)
            length(run_list) > 1 && axislegend(ax2; position = :rb, labelsize = 11)
        elseif length(run_list) ≥ 2
            t_common, diff_m4 = _collision_interp_common(
                m4_pairs[1][1], m4_pairs[1][2], m4_pairs[2][1], m4_pairs[2][2])
            l1 = _collision_label(run_list[1], 1)
            l2 = _collision_label(run_list[2], 2)
            ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "M₄($(l1)) − M₄($(l2))",
                title = "Fourth moment difference", xautolimitmargin = (0.0f0, 0.0f0))
            _series!(ax2, t_common, diff_m4; color = :purple, linewidth = 1.8)
            hlines!(ax2, [0.0]; color = :black, linestyle = :dot, linewidth = 1.0)
            c_lo, c_hi = first(t_common), last(t_common)
            xlims!(ax2, c_lo, c_hi > c_lo ? c_hi : c_lo + max(abs(c_lo) * 1e-6, 1.0))
            _safe_ylims!(ax2, 0.05, diff_m4, 0.0)
        else
            ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "Temperature",
                title = "Isotropic second moments", xautolimitmargin = (0.0f0, 0.0f0))
            t11, y11 = _finite_pairs(t_vecs[1], T11_vecs[1], "t", "T11")
            t22, y22 = _finite_pairs(t_vecs[1], T22_vecs[1], "t", "T22")
            _series!(ax2, t11, y11; color = :steelblue, linewidth = 2.0, label = "T₁₁")
            _series!(ax2, t22, y22; color = :darkorange, linewidth = 2.0,
                linestyle = :dash, label = "T₂₂")
            xlims!(ax2, t_lo, t_hi)
            _safe_ylims!(ax2, 0.02, y11, y22)
            axislegend(ax2; position = :rt, labelsize = 11)
        end
    elseif case == "ring"
        ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "M₄(t)", title = String(title),
            xautolimitmargin = (0.0f0, 0.0f0))
        m4_pairs = Vector{Tuple{Vector{Float64}, Vector{Float64}}}(undef, length(run_list))
        ax1_m4 = Vector{Float64}[]
        for (i, (r, tv, m4v)) in enumerate(zip(run_list, t_vecs, M4_vecs))
            tm, ym = _finite_pairs(tv, m4v, "t", "M4")
            m4_pairs[i] = (tm, ym)
            push!(ax1_m4, ym)
            _series!(ax1, tm, ym;
                color = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))],
                linestyle = _COLLISION_STYLES[mod1(i, length(_COLLISION_STYLES))],
                linewidth = 2.0, label = _collision_label(r, i))
        end
        T_eq = 0.5 * T11_vecs[1][1] + 0.5 * T22_vecs[1][1]
        m4_eq = 8.0 * T_eq^2
        use_eq = isfinite(m4_eq)
        if use_eq
            hlines!(ax1, [m4_eq]; color = :gray45, linestyle = :dashdot, linewidth = 1.2,
                label = "Maxwellian 8T_eq²")
            push!(ax1_m4, [m4_eq])
        end
        xlims!(ax1, t_lo, t_hi)
        _safe_ylims!(ax1, 0.05, ax1_m4...)
        axislegend(ax1; position = :rb, labelsize = 11)

        ref_m4 = use_eq ? m4_eq : m4_pairs[1][2][1]
        ax2 = Axis(fig[1, 2]; xlabel = "t",
            ylabel = use_eq ? "|M₄(t) − 8T_eq²|" : "|M₄(t) − M₄(t₁)|", yscale = log10,
            title = "Fourth moment relaxation", xautolimitmargin = (0.0f0, 0.0f0))
        gap_series = [[let d = y - ref_m4
                           isfinite(d) ? abs(d) : floatmax(Float64)
                       end
                       for y in ym] for (_, ym) in m4_pairs]
        gfloor = _collision_drift_floor(gap_series)
        glo, ghi = _collision_log_limits(gap_series, gfloor)
        for (i, (r, (tm, _), gap)) in enumerate(zip(run_list, m4_pairs, gap_series))
            λ_fit = decay_rate(tm, gap)
            lbl = _collision_label(r, i)
            fit_tag = isfinite(λ_fit) ? " (λ = $(_collision_fmt(λ_fit)))" : ""
            _series!(ax2, tm, _collision_clip_log(gap, gfloor);
                color = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))],
                linestyle = _COLLISION_STYLES[mod1(i, length(_COLLISION_STYLES))],
                linewidth = 2.0, label = "$(lbl)$(fit_tag)")
        end
        xlims!(ax2, t_lo, t_hi)
        ylims!(ax2, glo, ghi)
        axislegend(ax2; position = :rt, labelsize = 10)
    else
        ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "Temperature", title = String(title),
            xautolimitmargin = (0.0f0, 0.0f0))
        ax1_T = Vector{Float64}[]
        if length(run_list) == 1
            t11, y11 = _finite_pairs(t_vecs[1], T11_vecs[1], "t", "T11")
            t22, y22 = _finite_pairs(t_vecs[1], T22_vecs[1], "t", "T22")
            push!(ax1_T, y11, y22)
            _series!(ax1, t11, y11; color = :steelblue, linewidth = 2.0, label = "T₁₁")
            _series!(ax1, t22, y22; color = :darkorange, linewidth = 2.0, label = "T₂₂")
            if T12_vecs[1] !== nothing
                t12, y12 = _finite_pairs(t_vecs[1], T12_vecs[1], "t", "T12")
                push!(ax1_T, y12)
                _series!(ax1, t12, y12; color = :seagreen, linewidth = 1.6,
                    linestyle = :dash, label = "T₁₂")
            end
            T_eq = 0.5 * T11_vecs[1][1] + 0.5 * T22_vecs[1][1]
            if isfinite(T_eq)
                hlines!(ax1, [T_eq]; color = :gray45, linestyle = :dashdot,
                    linewidth = 1.2, label = "T_eq = $(_collision_fmt(T_eq))")
                push!(ax1_T, [T_eq])
            end
        else
            for (i, r) in enumerate(run_list)
                col = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))]
                lbl = _collision_label(r, i)
                t11, y11 = _finite_pairs(t_vecs[i], T11_vecs[i], "t", "T11")
                t22, y22 = _finite_pairs(t_vecs[i], T22_vecs[i], "t", "T22")
                push!(ax1_T, y11, y22)
                _series!(ax1, t11, y11; color = col, linewidth = 1.9,
                    linestyle = i == 1 ? :solid : :dash, label = "$(lbl) T₁₁")
                _series!(ax1, t22, y22; color = col, linewidth = 1.6,
                    linestyle = i == 1 ? :dot : :dashdot, label = "$(lbl) T₂₂")
                if T12_vecs[i] !== nothing
                    t12, y12 = _finite_pairs(t_vecs[i], T12_vecs[i], "t", "T12")
                    push!(ax1_T, y12)
                    _series!(ax1, t12, y12; color = (col, 0.7), linewidth = 1.3,
                        linestyle = :dash, label = "$(lbl) T₁₂")
                end
            end
        end
        if is_maxwell
            T_eq = 0.5 * T11_vecs[1][1] + 0.5 * T22_vecs[1][1]
            Δ0 = 0.5 * T11_vecs[1][1] - 0.5 * T22_vecs[1][1]
            t0_1 = t_vecs[1][1]
            if isfinite(T_eq) && isfinite(Δ0) && isfinite(t0_1)
                t_ref = collect(range(t_lo, t_hi; length = 200))
                decay = exp.(-λ_ex .* (t_ref .- t0_1))
                c_hi = T_eq .+ Δ0 .* decay
                c_lo = T_eq .- Δ0 .* decay
                lines!(ax1, t_ref, c_hi; color = :black,
                    linestyle = :solid, linewidth = 1.1,
                    label = "exact (λ = $(_collision_fmt(λ_ex; digits = 1)))")
                lines!(ax1, t_ref, c_lo; color = :black,
                    linestyle = :solid, linewidth = 1.1)
                push!(ax1_T, c_hi, c_lo)
            end
        end
        xlims!(ax1, t_lo, t_hi)
        _safe_ylims!(ax1, 0.02, ax1_T...)
        axislegend(ax1; position = :rt, labelsize = 10)

        ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "|T₁₁ − T₂₂|", yscale = log10,
            title = length(run_list) == 1 ? "Temperature anisotropy decay" :
                    "Anisotropy decay comparison",
            xautolimitmargin = (0.0f0, 0.0f0))
        gap_pairs = Vector{Tuple{Vector{Float64}, Vector{Float64}}}(undef, length(run_list))
        for i in eachindex(run_list)
            raw_gap = abs.(T11_vecs[i] .- T22_vecs[i])
            gap_pairs[i] = _finite_pairs(t_vecs[i], raw_gap, "t", "T11-T22")
        end
        all_gaps = [g for (_, g) in gap_pairs]
        t12_abs_pairs = Vector{Union{Nothing, Tuple{Vector{Float64}, Vector{Float64}}}}(
            nothing, length(run_list))
        for i in eachindex(run_list)
            if T12_vecs[i] !== nothing
                t12, y12 = _finite_pairs(t_vecs[i], abs.(T12_vecs[i]), "t", "T12")
                if any(>(0), y12)
                    t12_abs_pairs[i] = (t12, y12)
                    push!(all_gaps, y12)
                end
            end
        end
        gfloor = _collision_drift_floor(all_gaps)
        glo, ghi = _collision_log_limits(all_gaps, gfloor)
        for (i, (r, (tg, gap))) in enumerate(zip(run_list, gap_pairs))
            λ_fit = anisotropy_decay_rate(t_vecs[i], T11_vecs[i], T22_vecs[i])
            lbl = _collision_label(r, i)
            fit_tag = isfinite(λ_fit) ? " (λ = $(_collision_fmt(λ_fit)))" : ""
            col = _COLLISION_PALETTE[mod1(i, length(_COLLISION_PALETTE))]
            _series!(ax2, tg, _collision_clip_log(gap, gfloor); color = col,
                linestyle = _COLLISION_STYLES[mod1(i, length(_COLLISION_STYLES))],
                linewidth = 2.0, label = "$(lbl)$(fit_tag)")
            if t12_abs_pairs[i] !== nothing
                t12, y12 = t12_abs_pairs[i]
                _series!(ax2, t12, _collision_clip_log(y12, gfloor);
                    color = (col, 0.7), linestyle = :dot, linewidth = 1.4,
                    label = "$(lbl) |T₁₂|")
            end
        end
        if is_maxwell && !isempty(gap_pairs[1][2])
            gap0 = max(gap_pairs[1][2][1], gfloor)
            t0_1 = gap_pairs[1][1][1]
            t_ref = collect(range(t_lo, t_hi; length = 200))
            lines!(ax2, t_ref,
                max.(gap0 .* exp.(-λ_ex .* (t_ref .- t0_1)), gfloor);
                color = :black, linestyle = :dot, linewidth = 1.6,
                label = "exact exp(−$(_collision_fmt(λ_ex; digits = 1))t)")
        end
        xlims!(ax2, t_lo, t_hi)
        ylims!(ax2, glo, ghi)
        axislegend(ax2; position = :rt, labelsize = 10)
    end
    return fig
end

# ------------------------------------------------------------------------------
# Unified `animate_collision_evolution` and `animate_collision_comparison`
# ------------------------------------------------------------------------------

function _check_optional_edges(run::NamedTuple, needs_edges::Bool)
    if hasproperty(run, :edges) && run.edges !== nothing
        return _check_grid(run.edges, "edges")
    elseif needs_edges
        throw(ArgumentError("run must provide edges when frames carry particles"))
    else
        return nothing
    end
end

function _check_run_particle_flags(frame_vec, vkey::Symbol, wkey::Symbol,
        run_desc::AbstractString)
    flags = Bool[]
    for (k, fr) in enumerate(frame_vec)
        v_val, _ = _frame_has_particles(fr, vkey, wkey, k)
        push!(flags, v_val !== nothing)
    end
    allequal(flags) || throw(ArgumentError(
        "all frames of $run_desc must either carry particles or be pure-spline"))
    return first(flags)
end

function _check_matching_grids(gv1::Vector{Float64}, gv2::Vector{Float64})
    ng = length(gv1)
    length(gv2) == ng || throw(DimensionMismatch(
        "run2 grid_v has length $(length(gv2)); run1 has $ng"))
    atol = _matching_span_atol(gv1[1], gv1[end], gv2[1], gv2[end])
    all(i -> isapprox(gv1[i], gv2[i]; rtol = 1e-6, atol), 1:ng) ||
        throw(ArgumentError("run1 and run2 must share matching grid_v values"))
    return ng
end

function _validate_anim_run_2d(run::NamedTuple, needs_edges::Bool)
    _collision_validate_conservation(run)
    n = length(run.t)
    ent = _require_field(run, :entropy, "run")
    T11 = _require_field(run, :T11, "run")
    T22 = _require_field(run, :T22, "run")
    M4 = _require_field(run, :M4, "run")
    length(ent) == n || throw(DimensionMismatch(
        "entropy holds $(length(ent)) values; t holds $n"))
    length(T11) == n || throw(DimensionMismatch(
        "T11 holds $(length(T11)) values; t holds $n"))
    length(T22) == n || throw(DimensionMismatch(
        "T22 holds $(length(T22)) values; t holds $n"))
    length(M4) == n || throw(DimensionMismatch(
        "M4 holds $(length(M4)) values; t holds $n"))
    dom_raw = _require_field(run, :domain, "run")
    dom_raw isa Real || throw(ArgumentError(
        "2D domain must be a positive finite scalar, got $(typeof(dom_raw))"))
    dom = _check_positive_scalar(dom_raw, "domain")
    gv = _check_grid(_require_field(run, :grid_v, "run"), "grid_v")
    ed = _check_optional_edges(run, needs_edges)
    return dom, gv, ed
end

function _validate_anim_run_1d(run::NamedTuple, needs_edges::Bool)
    _collision_validate_conservation(run)
    n = length(run.t)
    ent = _require_field(run, :entropy, "run")
    length(ent) == n || throw(DimensionMismatch(
        "entropy holds $(length(ent)) values; t holds $n"))
    gv = _check_grid(_require_field(run, :grid_v, "run"), "grid_v")
    va, vb = if hasproperty(run, :vdomain) && run.vdomain !== nothing
        _extract_domain_1d(run.vdomain, "vdomain")
    elseif hasproperty(run, :domain) && run.domain !== nothing
        if run.domain isa Real
            d = _check_positive_scalar(run.domain, "domain")
            (-d, d)
        else
            _extract_domain_1d(run.domain, "domain")
        end
    else
        (gv[1], gv[end])
    end
    ed = _check_optional_edges(run, needs_edges)
    if hasproperty(run, :kappa3) && run.kappa3 !== nothing
        length(run.kappa3) == n || throw(DimensionMismatch(
            "kappa3 holds $(length(run.kappa3)) values; t holds $n"))
    end
    if hasproperty(run, :kappa4) && run.kappa4 !== nothing
        length(run.kappa4) == n || throw(DimensionMismatch(
            "kappa4 holds $(length(run.kappa4)) values; t holds $n"))
    end
    if hasproperty(run, :temperature) && run.temperature !== nothing
        length(run.temperature) == n || throw(DimensionMismatch(
            "temperature holds $(length(run.temperature)) values; t holds $n"))
    end
    return (va, vb), gv, ed
end

function _frame_has_particles(fr, vkey::Symbol, wkey::Symbol, k::Int)
    v_val = hasproperty(fr, vkey) ? getproperty(fr, vkey) : nothing
    w_val = hasproperty(fr, wkey) ? getproperty(fr, wkey) : nothing
    if (v_val === nothing) != (w_val === nothing)
        throw(ArgumentError("frame $k must provide both $vkey and $wkey or neither"))
    end
    return v_val, w_val
end

function _check_frame_index(idx_raw, n::Int, k::Int, name::AbstractString)
    (idx_raw isa Integer && !(idx_raw isa Bool)) ||
        throw(ArgumentError("frame $k $name must be an integer in 1:$n, got $idx_raw"))
    idx = Int(idx_raw)
    1 ≤ idx ≤ n || throw(ArgumentError(
        "frame $k $name must lie in 1:$n, got $idx"))
    return idx
end

function _animate_collision_evolution_1d(
        path::AbstractString, run::NamedTuple, frame_vec,
        νf::Float64, title::AbstractString, ref_label::AbstractString, fps::Int)
    has_particles = _check_run_particle_flags(frame_vec, :v, :w, "a single run")

    (va, vb), gv, ed = _validate_anim_run_1d(run, has_particles)
    ng = length(gv)
    n = length(run.t)

    fs_frames = Vector{Vector{Float64}}(undef, length(frame_vec))
    ref_frames = Vector{Union{Nothing, Vector{Float64}}}(undef, length(frame_vec))
    H_frames = has_particles ? Vector{Vector{Float64}}(undef, length(frame_vec)) : nothing
    centers = Float64[]
    widths = Float64[]
    indices = Vector{Int}(undef, length(frame_vec))
    t_frames = Vector{Float64}(undef, length(frame_vec))

    for (k, fr) in enumerate(frame_vec)
        indices[k] = _check_frame_index(_require_field(fr, :index, "frame $k"), n, k, "index")
        t_frames[k] = _check_finite_scalar(_require_field(fr, :t, "frame $k"), "frame $k t")
        fs_raw = _require_field(fr, :fs, "frame $k")
        length(fs_raw) == ng || throw(DimensionMismatch(
            "frame $k fs has length $(length(fs_raw)); expected $ng"))
        fs_frames[k] = _vec_f64(fs_raw, "fs")
        if has_particles
            v_val, w_val = _frame_has_particles(fr, :v, :w, k)
            vv = _vec_or_row_f64(v_val, "v")
            ww = _vec_or_row_f64(w_val, "w")
            c, wd, h = _weighted_histogram_1d(vv, ww, ed)
            k == 1 && (centers = c; widths = wd)
            H_frames[k] = h
        end
        ref_val = hasproperty(fr, :ref) ? fr.ref : nothing
        if ref_val !== nothing
            length(ref_val) == ng || throw(DimensionMismatch(
                "frame $k ref has length $(length(ref_val)); expected $ng"))
            ref_frames[k] = _vec_f64(ref_val, "ref")
        else
            ref_frames[k] = nothing
        end
    end

    f_lo, f_hi = if has_particles
        _finite_extrema(fs_frames..., H_frames..., ref_frames...; default = (0.0, 1.0))
    else
        _finite_extrema(fs_frames..., ref_frames...; default = (0.0, 1.0))
    end
    f_ylo, f_yhi = _safe_padded_limits(min(f_lo, 0.0), f_hi, 0.05)

    _, t_all, (_, dm), (_, dp), (_, de) = _collision_drifts(run)
    t_lo, t_hi = _collision_time_span((t_all,))
    floor_val = _collision_drift_floor((dm, dp, de))
    d_lo, d_hi = _collision_log_limits((dm, dp, de), floor_val)
    _, dm_c, dp_c, de_c = _clipped_run_drifts(run, floor_val)

    S_all = _vec_f64(run.entropy, "entropy")
    S_lo, S_hi = _finite_extrema(S_all; default = (-1.0, 0.0))
    S_ylo, S_yhi = _safe_padded_limits(S_lo, S_hi, 1e-6)

    k_obs = Observable(1)
    idx_obs = lift(k -> indices[k], k_obs)
    t_cur = lift(k -> t_frames[k], k_obs)
    fs_obs = lift(k -> fs_frames[k], k_obs)
    has_ref = any(!isnothing, ref_frames)
    ref_obs = has_ref ? lift(k -> something(ref_frames[k], fill(NaN, ng)), k_obs) : nothing

    fig = Figure(size = (1120, 820), fontsize = 12)
    title_prefix = isempty(title) ? _collision_label(run, 1) : String(title)
    Label(fig[0, 1:2],
        lift(t -> "$(title_prefix)  |  t = $(_collision_fmt(t; digits = 4))", t_cur);
        fontsize = 14, font = :bold)

    ax_dist = Axis(fig[1, 1]; xlabel = "v", ylabel = "f(v)",
        title = has_particles ? "1D velocity distribution & fₛ" :
                "1D spline distribution fₛ",
        limits = (va, vb, f_ylo, f_yhi))
    if has_particles
        H_obs = lift(k -> H_frames[k], k_obs)
        barplot!(ax_dist, centers, H_obs; width = widths, gap = 0,
            color = (:steelblue, 0.35), label = "particles")
    end
    lines!(ax_dist, gv, fs_obs; color = :steelblue, linewidth = 2.2, label = "fₛ(v)")
    if has_ref
        lines!(ax_dist, gv, ref_obs; color = :darkorange, linestyle = :dot,
            linewidth = 1.8, label = String(ref_label))
    end
    if any(f -> any(x -> isfinite(x) && x < 0, f), fs_frames)
        hlines!(ax_dist, [0.0]; color = :magenta, linestyle = :dash, linewidth = 1.2,
            label = "fₛ = 0")
    end
    axislegend(ax_dist; position = :rt, labelsize = 10)

    ax_cons = Axis(fig[1, 2]; xlabel = "t", ylabel = "Drift (log₁₀)", yscale = log10,
        title = "Conservation drifts", limits = (t_lo, t_hi, d_lo, d_hi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_cons, t_all, de_c; color = (:steelblue, 0.25), linewidth = 1.0)
    lines!(ax_cons, lift(i -> t_all[1:i], idx_obs), lift(i -> de_c[1:i], idx_obs);
        color = :steelblue, linewidth = 2.0, label = "|ΔE|/E₀")
    lines!(ax_cons, lift(i -> t_all[1:i], idx_obs), lift(i -> dp_c[1:i], idx_obs);
        color = :darkorange, linewidth = 1.6, linestyle = :dash, label = "|ΔP|")
    lines!(ax_cons, lift(i -> t_all[1:i], idx_obs), lift(i -> dm_c[1:i], idx_obs);
        color = :seagreen, linewidth = 1.4, linestyle = :dot, label = "|ΔM|/M₀")
    vlines!(ax_cons, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
    axislegend(ax_cons; position = :rb, labelsize = 10)

    ax_ent = Axis(fig[2, 1]; xlabel = "t", ylabel = "S_h(t)",
        title = "Discrete collision entropy",
        limits = (t_lo, t_hi, S_ylo, S_yhi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_ent, t_all, S_all; color = (:steelblue, 0.25), linewidth = 1.2)
    lines!(ax_ent, lift(i -> t_all[1:i], idx_obs), lift(i -> S_all[1:i], idx_obs);
        color = :steelblue, linewidth = 2.2)
    scatter!(ax_ent, lift(i -> [t_all[i]], idx_obs), lift(i -> [S_all[i]], idx_obs);
        color = :firebrick, markersize = 7)
    vlines!(ax_ent, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)

    has_k3 = hasproperty(run, :kappa3) && run.kappa3 !== nothing
    has_k4 = hasproperty(run, :kappa4) && run.kappa4 !== nothing
    if has_k3 || has_k4
        k3 = has_k3 ? _vec_f64(run.kappa3, "kappa3") : nothing
        k4 = has_k4 ? _vec_f64(run.kappa4, "kappa4") : nothing
        t_ref = collect(range(t_lo, t_hi; length = 200))
        ex3 = νf > 0 && k3 !== nothing ?
              k3[1] .* exp.(-3.0 * νf .* (t_ref .- t_all[1])) : nothing
        mlo, mhi = _finite_extrema(k3, k4, ex3; default = (-1.0, 1.0))
        m_ylo, m_yhi = _safe_padded_limits(mlo, mhi, 0.05)
        ax_mom = Axis(fig[2, 2]; xlabel = "t", ylabel = "Cumulants",
            title = "1D cumulant relaxation",
            limits = (t_lo, t_hi, m_ylo, m_yhi),
            xautolimitmargin = (0.0f0, 0.0f0))
        if k3 !== nothing
            lines!(ax_mom, t_all, k3; color = (:steelblue, 0.25), linewidth = 1.1)
            lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> k3[1:i], idx_obs);
                color = :steelblue, linewidth = 2.2, label = "κ₃")
        end
        if k4 !== nothing
            lines!(ax_mom, t_all, k4; color = (:darkorange, 0.25), linewidth = 1.1)
            lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> k4[1:i], idx_obs);
                color = :darkorange, linewidth = 2.2, linestyle = :dash, label = "κ₄")
        end
        if ex3 !== nothing
            lines!(ax_mom, t_ref, ex3;
                color = :black, linestyle = :dot, linewidth = 1.2, label = "exact")
        end
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rt, labelsize = 10)
    elseif hasproperty(run, :temperature) && run.temperature !== nothing
        T_all = _vec_f64(run.temperature, "temperature")
        Tlo, Thi = _finite_extrema(T_all; default = (0.0, 1.0))
        T_ylo, T_yhi = _safe_padded_limits(Tlo, Thi, 0.02)
        ax_mom = Axis(fig[2, 2]; xlabel = "t", ylabel = "Temperature",
            title = "1D temperature", limits = (t_lo, t_hi, T_ylo, T_yhi),
            xautolimitmargin = (0.0f0, 0.0f0))
        lines!(ax_mom, t_all, T_all; color = (:steelblue, 0.25), linewidth = 1.1)
        lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> T_all[1:i], idx_obs);
            color = :steelblue, linewidth = 2.2, label = "T(t)")
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rt, labelsize = 10)
    else
        E_all = _vec_f64(run.energy, "energy")
        Elo, Ehi = _finite_extrema(E_all; default = (0.0, 1.0))
        E_ylo, E_yhi = _safe_padded_limits(Elo, Ehi, 0.02)
        ax_mom = Axis(fig[2, 2]; xlabel = "t", ylabel = "Energy", title = "Energy",
            limits = (t_lo, t_hi, E_ylo, E_yhi),
            xautolimitmargin = (0.0f0, 0.0f0))
        lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> E_all[1:i], idx_obs);
            color = :steelblue, linewidth = 2.2)
    end

    record(fig, path, eachindex(frame_vec); framerate = fps) do k
        k_obs[] = k
    end
    return path
end

function VlasovMethods.animate_collision_evolution(
        path::AbstractString, run::NamedTuple, frames;
        case::AbstractString, gamma::Real = 0.0, nu::Real = 1.0, bkw_t0::Real = 0.2,
        title::AbstractString = "", ref_label::AbstractString = "eq. Maxwellian",
        framerate::Integer = 12)
    isempty(frames) && throw(ArgumentError("`frames` holds no frame"))
    _check_case(case)
    fps = _check_positive_int(framerate, "framerate")
    γf = _check_finite_scalar(gamma, "gamma")
    νf = _check_nonneg_scalar(nu, "nu")
    t0f = _check_nonneg_scalar(bkw_t0, "bkw_t0")

    vdim = _collision_vdim(run)
    frame_vec = collect(frames)
    if vdim == 1
        return _animate_collision_evolution_1d(
            path, run, frame_vec, νf, title, ref_label, fps)
    end

    has_particles = _check_run_particle_flags(frame_vec, :v, :w, "a single run")

    dom, gv, ed = _validate_anim_run_2d(run, has_particles)
    ng = length(gv)
    n = length(run.t)

    H_frames = has_particles ? Vector{Matrix{Float64}}(undef, length(frame_vec)) : nothing
    fs_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    ref_frames = Vector{Union{Nothing, Matrix{Float64}}}(undef, length(frame_vec))
    indices = Vector{Int}(undef, length(frame_vec))
    t_frames = Vector{Float64}(undef, length(frame_vec))

    for (k, fr) in enumerate(frame_vec)
        indices[k] = _check_frame_index(_require_field(fr, :index, "frame $k"), n, k, "index")
        t_frames[k] = _check_finite_scalar(_require_field(fr, :t, "frame $k"), "frame $k t")
        fs_raw = _require_field(fr, :fs, "frame $k")
        size(fs_raw) == (ng, ng) || throw(DimensionMismatch(
            "frame $k fs has size $(size(fs_raw)); expected ($ng, $ng)"))
        fs_frames[k] = _mat_f64(fs_raw, "fs")
        if has_particles
            v_val, w_val = _frame_has_particles(fr, :v, :w, k)
            H_frames[k] = _mat_f64(weighted_histogram_2d(
                _particles_2d_mat(v_val, "v"), _vec_or_row_f64(w_val, "w"), ed, ed))
        end
        ref_val = hasproperty(fr, :ref) ? fr.ref : nothing
        if ref_val !== nothing
            size(ref_val) == (ng, ng) || throw(DimensionMismatch(
                "frame $k ref has size $(size(ref_val)); expected ($ng, $ng)"))
            ref_frames[k] = _mat_f64(ref_val, "ref")
        else
            ref_frames[k] = nothing
        end
    end

    _, hmax = has_particles ? _finite_extrema(H_frames...; default = (0.0, 0.0)) :
              (0.0, 0.0)
    _, fmax_raw = _finite_extrema(fs_frames...; default = (0.0, 0.0))
    cmax = max(hmax, fmax_raw, 1e-12)
    fmax = max(fmax_raw, 1e-12)
    levels = _collision_contour_levels(fmax, 6)

    _, t_all, (_, dm), (_, dp), (_, de) = _collision_drifts(run)
    t_lo, t_hi = _collision_time_span((t_all,))
    floor_val = _collision_drift_floor((dm, dp, de))
    d_lo, d_hi = _collision_log_limits((dm, dp, de), floor_val)
    _, dm_c, dp_c, de_c = _clipped_run_drifts(run, floor_val)

    S_all = _vec_f64(run.entropy, "entropy")
    S_lo, S_hi = _finite_extrema(S_all; default = (-1.0, 0.0))
    S_ylo, S_yhi = _safe_padded_limits(S_lo, S_hi, 1e-6)
    T11_all = _vec_f64(run.T11, "T11")
    T22_all = _vec_f64(run.T22, "T22")
    M4_all = _vec_f64(run.M4, "M4")
    is_maxwell = γf == 0.0

    k_obs = Observable(1)
    idx_obs = lift(k -> indices[k], k_obs)
    t_cur = lift(k -> t_frames[k], k_obs)
    fs_obs = lift(k -> fs_frames[k], k_obs)
    hm_obs = has_particles ? lift(k -> H_frames[k], k_obs) : fs_obs
    hm_grid = has_particles ? ed : gv
    has_ref = any(!isnothing, ref_frames)
    ref_obs = has_ref ? lift(k -> something(ref_frames[k], zeros(ng, ng)), k_obs) : nothing

    fig = Figure(size = (1120, 820), fontsize = 12)
    title_prefix = isempty(title) ? _collision_label(run, 1) : String(title)
    Label(fig[0, 1:3],
        lift(t -> "$(title_prefix)  |  t = $(_collision_fmt(t; digits = 4))", t_cur);
        fontsize = 14, font = :bold)

    ax_dist = Axis(fig[1, 1]; xlabel = "v₁", ylabel = "v₂",
        title = has_particles ? "2D velocity distribution & fₛ contours" :
                "2D spline distribution fₛ",
        aspect = 1, limits = (-dom, dom, -dom, dom))
    hm = heatmap!(ax_dist, hm_grid, hm_grid, hm_obs; colormap = :viridis,
        colorrange = (0.0, cmax))
    if !isempty(levels)
        contour!(ax_dist, gv, gv, fs_obs; levels, color = :white, linewidth = 1.2)
        if ref_obs !== nothing
            contour!(ax_dist, gv, gv, ref_obs; levels, color = :orange,
                linestyle = :dot, linewidth = 1.7)
        end
    end
    contour!(ax_dist, gv, gv, fs_obs; levels = [0.0], color = :magenta,
        linestyle = :dash, linewidth = 1.5)
    _add_2d_legend_and_colorbar!(fig, ax_dist, 2, hm, has_ref, ref_label;
        contour_label = "fₛ", labelsize = 10, cb_width = 14)

    ax_cons = Axis(fig[1, 3]; xlabel = "t", ylabel = "Drift (log₁₀)", yscale = log10,
        title = "Conservation drifts", limits = (t_lo, t_hi, d_lo, d_hi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_cons, t_all, de_c; color = (:steelblue, 0.25), linewidth = 1.0)
    lines!(ax_cons, lift(i -> t_all[1:i], idx_obs), lift(i -> de_c[1:i], idx_obs);
        color = :steelblue, linewidth = 2.0, label = "|ΔE|/E₀")
    lines!(ax_cons, lift(i -> t_all[1:i], idx_obs), lift(i -> dp_c[1:i], idx_obs);
        color = :darkorange, linewidth = 1.6, linestyle = :dash, label = "‖ΔP‖₂")
    lines!(ax_cons, lift(i -> t_all[1:i], idx_obs), lift(i -> dm_c[1:i], idx_obs);
        color = :seagreen, linewidth = 1.4, linestyle = :dot, label = "|ΔM|/M₀")
    vlines!(ax_cons, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
    axislegend(ax_cons; position = :rb, labelsize = 10)

    ax_ent = Axis(fig[2, 1]; xlabel = "t", ylabel = "S_h(t)",
        title = "Discrete collision entropy",
        limits = (t_lo, t_hi, S_ylo, S_yhi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_ent, t_all, S_all; color = (:steelblue, 0.25), linewidth = 1.2)
    lines!(ax_ent, lift(i -> t_all[1:i], idx_obs), lift(i -> S_all[1:i], idx_obs);
        color = :steelblue, linewidth = 2.2)
    scatter!(ax_ent, lift(i -> [t_all[i]], idx_obs), lift(i -> [S_all[i]], idx_obs);
        color = :firebrick, markersize = 7)
    vlines!(ax_ent, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)

    if case == "bkw" || case == "ring"
        t_ref = collect(range(t_lo, t_hi; length = 200))
        show_bkw_ex = case == "bkw" && is_maxwell
        m4_ex = show_bkw_ex ? [bkw_fourth_moment(τ; t0 = t0f, ν = νf) for τ in t_ref] :
                M4_all
        T_eq = 0.5 * T11_all[1] + 0.5 * T22_all[1]
        m4_eq = 8.0 * T_eq^2
        m4_lo, m4_hi = _finite_extrema(M4_all, m4_ex; default = (0.0, 1.0))
        isfinite(m4_eq) && (m4_hi = max(m4_hi, m4_eq))
        m4_ylo, m4_yhi = _safe_padded_limits(m4_lo, m4_hi, 0.05)
        ax_mom = Axis(fig[2, 3]; xlabel = "t", ylabel = "M₄(t)",
            title = case == "bkw" ? "BKW fourth moment" : "Fourth moment M₄(t)",
            limits = (t_lo, t_hi, m4_ylo, m4_yhi),
            xautolimitmargin = (0.0f0, 0.0f0))
        if show_bkw_ex
            lines!(ax_mom, t_ref, m4_ex; color = :black, linestyle = :dot, linewidth = 1.5,
                label = "exact 8K(2−K)")
        end
        if isfinite(m4_eq)
            hlines!(ax_mom, [m4_eq]; color = :gray45, linestyle = :dashdot,
                linewidth = 1.1, label = "8T_eq²")
        end
        lines!(ax_mom, t_all, M4_all; color = (:steelblue, 0.25), linewidth = 1.2)
        lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> M4_all[1:i], idx_obs);
            color = :steelblue, linewidth = 2.2, label = "M₄(t)")
        scatter!(ax_mom, lift(i -> [t_all[i]], idx_obs), lift(i -> [M4_all[i]], idx_obs);
            color = :firebrick, markersize = 7)
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rb, labelsize = 10)
    else
        T_lo, T_hi = _finite_extrema(T11_all, T22_all; default = (0.0, 1.0))
        T_ylo, T_yhi = _safe_padded_limits(T_lo, T_hi, 0.02)
        ax_mom = Axis(fig[2, 3]; xlabel = "t", ylabel = "Temperature",
            title = "Second moments T₁₁, T₂₂",
            limits = (t_lo, t_hi, T_ylo, T_yhi),
            xautolimitmargin = (0.0f0, 0.0f0))
        if is_maxwell
            T_eq = 0.5 * T11_all[1] + 0.5 * T22_all[1]
            Δ0 = 0.5 * T11_all[1] - 0.5 * T22_all[1]
            n0 = Float64(first(run.mass))
            λ_ex = 8.0 * νf * (isfinite(n0) && n0 > 0 ? n0 : 1.0)
            t_ref = collect(range(t_lo, t_hi; length = 200))
            decay = exp.(-λ_ex .* (t_ref .- t_all[1]))
            lines!(ax_mom, t_ref, T_eq .+ Δ0 .* decay;
                color = :black, linestyle = :dot, linewidth = 1.3, label = "exact")
            lines!(ax_mom, t_ref, T_eq .- Δ0 .* decay;
                color = :black, linestyle = :dot, linewidth = 1.3)
        end
        lines!(ax_mom, t_all, T11_all; color = (:steelblue, 0.25), linewidth = 1.1)
        lines!(ax_mom, t_all, T22_all; color = (:darkorange, 0.25), linewidth = 1.1)
        lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> T11_all[1:i], idx_obs);
            color = :steelblue, linewidth = 2.2, label = "T₁₁")
        lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> T22_all[1:i], idx_obs);
            color = :darkorange, linewidth = 2.2, label = "T₂₂")
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rt, labelsize = 10)
    end

    record(fig, path, eachindex(frame_vec); framerate = fps) do k
        k_obs[] = k
    end
    return path
end

function _animate_collision_comparison_1d(
        path::AbstractString, run1::NamedTuple, run2::NamedTuple, frame_vec,
        title::AbstractString, ref_label::AbstractString, fps::Int)
    has_p1 = _check_run_particle_flags(frame_vec, :v1, :w1, "run1")
    has_p2 = _check_run_particle_flags(frame_vec, :v2, :w2, "run2")

    (va, vb), gv, ed1 = _validate_anim_run_1d(run1, has_p1)
    (va2, vb2), gv2, ed2 = _validate_anim_run_1d(run2, has_p2)
    dom_atol = _matching_span_atol(va, vb, va2, vb2)
    isapprox(va, va2; rtol = 1e-6, atol = dom_atol) &&
    isapprox(vb, vb2; rtol = 1e-6, atol = dom_atol) ||
        throw(ArgumentError(
            "run1 domain ($va, $vb) and run2 domain ($va2, $vb2) must match"))
    ng = _check_matching_grids(gv, gv2)

    t1 = _vec_f64(run1.t, "run1.t")
    t2 = _vec_f64(run2.t, "run2.t")
    _collision_check_time_overlap(t1, t2)

    n1, n2 = length(t1), length(t2)
    fs1_frames = Vector{Vector{Float64}}(undef, length(frame_vec))
    fs2_frames = Vector{Vector{Float64}}(undef, length(frame_vec))
    diff_frames = Vector{Vector{Float64}}(undef, length(frame_vec))
    ref_frames = Vector{Union{Nothing, Vector{Float64}}}(undef, length(frame_vec))
    H1_frames = has_p1 ? Vector{Vector{Float64}}(undef, length(frame_vec)) : nothing
    H2_frames = has_p2 ? Vector{Vector{Float64}}(undef, length(frame_vec)) : nothing
    c1, w1_bins, c2, w2_bins = Float64[], Float64[], Float64[], Float64[]
    i1_vec = Vector{Int}(undef, length(frame_vec))
    i2_vec = Vector{Int}(undef, length(frame_vec))
    t_frames = Vector{Float64}(undef, length(frame_vec))

    for (k, fr) in enumerate(frame_vec)
        i1_vec[k] = _check_frame_index(_require_field(fr, :idx1, "frame $k"), n1, k, "idx1")
        i2_vec[k] = _check_frame_index(_require_field(fr, :idx2, "frame $k"), n2, k, "idx2")
        t_frames[k] = _check_finite_scalar(_require_field(fr, :t, "frame $k"), "frame $k t")
        fs1_raw = _require_field(fr, :fs1, "frame $k")
        fs2_raw = _require_field(fr, :fs2, "frame $k")
        length(fs1_raw) == ng || throw(DimensionMismatch(
            "frame $k fs1 has length $(length(fs1_raw)); expected $ng"))
        length(fs2_raw) == ng || throw(DimensionMismatch(
            "frame $k fs2 has length $(length(fs2_raw)); expected $ng"))
        fs1_frames[k] = _vec_f64(fs1_raw, "fs1")
        fs2_frames[k] = _vec_f64(fs2_raw, "fs2")
        diff_frames[k] = fs1_frames[k] .- fs2_frames[k]
        if has_p1
            v1, w1 = _frame_has_particles(fr, :v1, :w1, k)
            c, wd, h = _weighted_histogram_1d(
                _vec_or_row_f64(v1, "v1"), _vec_or_row_f64(w1, "w1"), ed1)
            k == 1 && (c1 = c; w1_bins = wd)
            H1_frames[k] = h
        end
        if has_p2
            v2, w2 = _frame_has_particles(fr, :v2, :w2, k)
            c, wd, h = _weighted_histogram_1d(
                _vec_or_row_f64(v2, "v2"), _vec_or_row_f64(w2, "w2"), ed2)
            k == 1 && (c2 = c; w2_bins = wd)
            H2_frames[k] = h
        end
        ref_val = hasproperty(fr, :ref) ? fr.ref : nothing
        if ref_val !== nothing
            length(ref_val) == ng || throw(DimensionMismatch(
                "frame $k ref has length $(length(ref_val)); expected $ng"))
            ref_frames[k] = _vec_f64(ref_val, "ref")
        else
            ref_frames[k] = nothing
        end
    end

    f_lo, f_hi = _finite_extrema(fs1_frames..., fs2_frames..., ref_frames...,
        (has_p1 ? H1_frames : ())..., (has_p2 ? H2_frames : ())...; default = (0.0, 1.0))
    f_ylo, f_yhi = _safe_padded_limits(min(f_lo, 0.0), f_hi, 0.05)
    dlo, dhi = _finite_extrema(diff_frames...; default = (0.0, 0.0))
    dmax = max(abs(dlo), abs(dhi), 1e-8)

    t_lo, t_hi = _collision_time_span((t1, t2))
    _, _, (_, dm1), (_, dp1), (_, de1) = _collision_drifts(run1)
    _, _, (_, dm2), (_, dp2), (_, de2) = _collision_drifts(run2)
    floor_val = _collision_drift_floor((dm1, dp1, de1, dm2, dp2, de2))
    d_lo, d_hi = _collision_log_limits((dm1, dp1, de1, dm2, dp2, de2), floor_val)
    _, _, dp1_c, de1_c = _clipped_run_drifts(run1, floor_val)
    _, _, dp2_c, de2_c = _clipped_run_drifts(run2, floor_val)

    S1 = _vec_f64(run1.entropy, "entropy")
    S2 = _vec_f64(run2.entropy, "entropy")
    S_lo, S_hi = _finite_extrema(S1, S2; default = (-1.0, 0.0))
    S_ylo, S_yhi = _safe_padded_limits(S_lo, S_hi, 1e-6)
    l1 = _collision_label(run1, 1)
    l2 = _collision_label(run2, 2)

    k_obs = Observable(1)
    i1_obs = lift(k -> i1_vec[k], k_obs)
    i2_obs = lift(k -> i2_vec[k], k_obs)
    t_cur = lift(k -> t_frames[k], k_obs)
    fs1_obs = lift(k -> fs1_frames[k], k_obs)
    fs2_obs = lift(k -> fs2_frames[k], k_obs)
    diff_obs = lift(k -> diff_frames[k], k_obs)
    has_ref = any(!isnothing, ref_frames)
    ref_obs = has_ref ? lift(k -> something(ref_frames[k], fill(NaN, ng)), k_obs) : nothing

    fig = Figure(size = (1440, 820), fontsize = 12)
    title_prefix = isempty(title) ? "$(l1) vs. $(l2)" : String(title)
    Label(fig[0, 1:3],
        lift(t -> "$(title_prefix)  |  t = $(_collision_fmt(t; digits = 4))", t_cur);
        fontsize = 14, font = :bold)

    ax1 = Axis(fig[1, 1]; xlabel = "v", ylabel = "f(v)", title = l1,
        limits = (va, vb, f_ylo, f_yhi))
    if has_p1
        barplot!(ax1, c1, lift(k -> H1_frames[k], k_obs); width = w1_bins, gap = 0,
            color = (:steelblue, 0.35), label = "particles")
    end
    lines!(ax1, gv, fs1_obs; color = :steelblue, linewidth = 2.0, label = "fₛ")
    has_ref && lines!(ax1, gv, ref_obs; color = :darkorange, linestyle = :dot,
        linewidth = 1.6, label = String(ref_label))
    axislegend(ax1; position = :rt, labelsize = 9)

    ax2 = Axis(fig[1, 2]; xlabel = "v", ylabel = "f(v)", title = l2,
        limits = (va, vb, f_ylo, f_yhi))
    if has_p2
        barplot!(ax2, c2, lift(k -> H2_frames[k], k_obs); width = w2_bins, gap = 0,
            color = (:darkorange, 0.35), label = "particles")
    end
    lines!(ax2, gv, fs2_obs; color = :darkorange, linewidth = 2.0, label = "fₛ")
    has_ref && lines!(ax2, gv, ref_obs; color = :black, linestyle = :dot,
        linewidth = 1.6, label = String(ref_label))
    axislegend(ax2; position = :rt, labelsize = 9)

    d_ylo, d_yhi = isfinite(2.2 * dmax) ? (-1.1 * dmax, 1.1 * dmax) :
                   _safe_padded_limits(dlo, dhi, 1e-8)
    ax_diff = Axis(fig[1, 3]; xlabel = "v", ylabel = "Δfₛ",
        title = "fₛ($(l1)) − fₛ($(l2))", limits = (va, vb, d_ylo, d_yhi))
    lines!(ax_diff, gv, diff_obs; color = :purple, linewidth = 1.8)
    hlines!(ax_diff, [0.0]; color = :black, linestyle = :dot, linewidth = 1.0)

    ax_cons = Axis(fig[2, 1]; xlabel = "t", ylabel = "Drift (log₁₀)", yscale = log10,
        title = "Conservation drifts", limits = (t_lo, t_hi, d_lo, d_hi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_cons, lift(i -> t1[1:i], i1_obs), lift(i -> de1_c[1:i], i1_obs);
        color = :steelblue, linewidth = 1.9, label = "$(l1) |ΔE|/E₀")
    lines!(ax_cons, lift(i -> t2[1:i], i2_obs), lift(i -> de2_c[1:i], i2_obs);
        color = :darkorange, linewidth = 1.9, linestyle = :dash, label = "$(l2) |ΔE|/E₀")
    lines!(ax_cons, lift(i -> t1[1:i], i1_obs), lift(i -> dp1_c[1:i], i1_obs);
        color = (:steelblue, 0.7), linewidth = 1.2, linestyle = :dot, label = "$(l1) |ΔP|")
    lines!(ax_cons, lift(i -> t2[1:i], i2_obs), lift(i -> dp2_c[1:i], i2_obs);
        color = (:darkorange, 0.7), linewidth = 1.2, linestyle = :dashdot,
        label = "$(l2) |ΔP|")
    vlines!(ax_cons, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
    axislegend(ax_cons; position = :rb, labelsize = 9)

    ax_ent = Axis(fig[2, 2]; xlabel = "t", ylabel = "S_h(t)",
        title = "Discrete collision entropy",
        limits = (t_lo, t_hi, S_ylo, S_yhi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_ent, t1, S1; color = (:steelblue, 0.25), linewidth = 1.0)
    lines!(ax_ent, t2, S2; color = (:darkorange, 0.25), linewidth = 1.0)
    lines!(ax_ent, lift(i -> t1[1:i], i1_obs), lift(i -> S1[1:i], i1_obs);
        color = :steelblue, linewidth = 2.0, label = l1)
    lines!(ax_ent, lift(i -> t2[1:i], i2_obs), lift(i -> S2[1:i], i2_obs);
        color = :darkorange, linewidth = 2.0, linestyle = :dash, label = l2)
    vlines!(ax_ent, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
    axislegend(ax_ent; position = :rt, labelsize = 10)

    if hasproperty(run1, :kappa3) && run1.kappa3 !== nothing &&
       hasproperty(run2, :kappa3) && run2.kappa3 !== nothing
        k3_1 = _vec_f64(run1.kappa3, "kappa3")
        k3_2 = _vec_f64(run2.kappa3, "kappa3")
        mlo, mhi = _finite_extrema(k3_1, k3_2; default = (-1.0, 1.0))
        m_ylo, m_yhi = _safe_padded_limits(mlo, mhi, 0.05)
        ax_mom = Axis(fig[2, 3]; xlabel = "t", ylabel = "κ₃(t)",
            title = "Third cumulant comparison",
            limits = (t_lo, t_hi, m_ylo, m_yhi),
            xautolimitmargin = (0.0f0, 0.0f0))
        lines!(ax_mom, lift(i -> t1[1:i], i1_obs), lift(i -> k3_1[1:i], i1_obs);
            color = :steelblue, linewidth = 2.0, label = l1)
        lines!(ax_mom, lift(i -> t2[1:i], i2_obs), lift(i -> k3_2[1:i], i2_obs);
            color = :darkorange, linewidth = 2.0, linestyle = :dash, label = l2)
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rt, labelsize = 10)
    else
        E1 = _vec_f64(run1.energy, "energy")
        E2 = _vec_f64(run2.energy, "energy")
        Elo, Ehi = _finite_extrema(E1, E2; default = (0.0, 1.0))
        E_ylo, E_yhi = _safe_padded_limits(Elo, Ehi, 0.02)
        ax_mom = Axis(fig[2, 3]; xlabel = "t", ylabel = "Energy", title = "Energy",
            limits = (t_lo, t_hi, E_ylo, E_yhi),
            xautolimitmargin = (0.0f0, 0.0f0))
        lines!(ax_mom, lift(i -> t1[1:i], i1_obs), lift(i -> E1[1:i], i1_obs);
            color = :steelblue, linewidth = 2.0, label = l1)
        lines!(ax_mom, lift(i -> t2[1:i], i2_obs), lift(i -> E2[1:i], i2_obs);
            color = :darkorange, linewidth = 2.0, linestyle = :dash, label = l2)
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rt, labelsize = 10)
    end

    record(fig, path, eachindex(frame_vec); framerate = fps) do k
        k_obs[] = k
    end
    return path
end

function VlasovMethods.animate_collision_comparison(path::AbstractString,
        run1::NamedTuple, run2::NamedTuple, frames;
        case::AbstractString, gamma::Real = 0.0, nu::Real = 1.0, bkw_t0::Real = 0.2,
        title::AbstractString = "", ref_label::AbstractString = "eq. Maxwellian",
        framerate::Integer = 12)
    isempty(frames) && throw(ArgumentError("`frames` holds no frame"))
    _check_case(case)
    fps = _check_positive_int(framerate, "framerate")
    γf = _check_finite_scalar(gamma, "gamma")
    νf = _check_nonneg_scalar(nu, "nu")
    t0f = _check_nonneg_scalar(bkw_t0, "bkw_t0")

    vdim1 = _collision_vdim(run1)
    vdim2 = _collision_vdim(run2)
    vdim1 == vdim2 || throw(ArgumentError(
        "cannot compare a $(vdim1)D run with a $(vdim2)D run"))

    frame_vec = collect(frames)
    if vdim1 == 1
        return _animate_collision_comparison_1d(
            path, run1, run2, frame_vec, title, ref_label, fps)
    end

    has_p1 = _check_run_particle_flags(frame_vec, :v1, :w1, "run1")
    has_p2 = _check_run_particle_flags(frame_vec, :v2, :w2, "run2")

    dom, gv, ed1 = _validate_anim_run_2d(run1, has_p1)
    dom2, gv2, ed2 = _validate_anim_run_2d(run2, has_p2)
    isapprox(dom, dom2; rtol = 1e-6) ||
        throw(ArgumentError("run1 domain ($dom) and run2 domain ($dom2) must match"))
    ng = _check_matching_grids(gv, gv2)

    t1 = _vec_f64(run1.t, "run1.t")
    t2 = _vec_f64(run2.t, "run2.t")
    _collision_check_time_overlap(t1, t2)

    n1, n2 = length(t1), length(t2)
    H1_frames = has_p1 ? Vector{Matrix{Float64}}(undef, length(frame_vec)) : nothing
    H2_frames = has_p2 ? Vector{Matrix{Float64}}(undef, length(frame_vec)) : nothing
    fs1_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    fs2_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    diff_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    ref_frames = Vector{Union{Nothing, Matrix{Float64}}}(undef, length(frame_vec))
    i1_vec = Vector{Int}(undef, length(frame_vec))
    i2_vec = Vector{Int}(undef, length(frame_vec))
    t_frames = Vector{Float64}(undef, length(frame_vec))

    for (k, fr) in enumerate(frame_vec)
        i1_vec[k] = _check_frame_index(_require_field(fr, :idx1, "frame $k"), n1, k, "idx1")
        i2_vec[k] = _check_frame_index(_require_field(fr, :idx2, "frame $k"), n2, k, "idx2")
        t_frames[k] = _check_finite_scalar(_require_field(fr, :t, "frame $k"), "frame $k t")
        fs1_raw = _require_field(fr, :fs1, "frame $k")
        fs2_raw = _require_field(fr, :fs2, "frame $k")
        size(fs1_raw) == (ng, ng) || throw(DimensionMismatch(
            "frame $k fs1 has size $(size(fs1_raw)); expected ($ng, $ng)"))
        size(fs2_raw) == (ng, ng) || throw(DimensionMismatch(
            "frame $k fs2 has size $(size(fs2_raw)); expected ($ng, $ng)"))
        fs1_frames[k] = _mat_f64(fs1_raw, "fs1")
        fs2_frames[k] = _mat_f64(fs2_raw, "fs2")
        diff_frames[k] = fs1_frames[k] .- fs2_frames[k]
        if has_p1
            v1, w1 = _frame_has_particles(fr, :v1, :w1, k)
            H1_frames[k] = _mat_f64(weighted_histogram_2d(
                _particles_2d_mat(v1, "v1"), _vec_or_row_f64(w1, "w1"), ed1, ed1))
        end
        if has_p2
            v2, w2 = _frame_has_particles(fr, :v2, :w2, k)
            H2_frames[k] = _mat_f64(weighted_histogram_2d(
                _particles_2d_mat(v2, "v2"), _vec_or_row_f64(w2, "w2"), ed2, ed2))
        end
        ref_val = hasproperty(fr, :ref) ? fr.ref : nothing
        if ref_val !== nothing
            size(ref_val) == (ng, ng) || throw(DimensionMismatch(
                "frame $k ref has size $(size(ref_val)); expected ($ng, $ng)"))
            ref_frames[k] = _mat_f64(ref_val, "ref")
        else
            ref_frames[k] = nothing
        end
    end

    _, hmax1 = has_p1 ? _finite_extrema(H1_frames...; default = (0.0, 0.0)) : (0.0, 0.0)
    _, hmax2 = has_p2 ? _finite_extrema(H2_frames...; default = (0.0, 0.0)) : (0.0, 0.0)
    _, fmax_raw = _finite_extrema(fs1_frames..., fs2_frames...; default = (0.0, 0.0))
    cmax = max(hmax1, hmax2, fmax_raw, 1e-12)
    fmax = max(fmax_raw, 1e-12)
    levels = _collision_contour_levels(fmax, 6)
    dlo, dhi = _finite_extrema(diff_frames...; default = (0.0, 0.0))
    dmax = max(abs(dlo), abs(dhi), 1e-8)

    t_lo, t_hi = _collision_time_span((t1, t2))
    _, _, (_, dm1), (_, dp1), (_, de1) = _collision_drifts(run1)
    _, _, (_, dm2), (_, dp2), (_, de2) = _collision_drifts(run2)
    floor_val = _collision_drift_floor((dm1, dp1, de1, dm2, dp2, de2))
    d_lo, d_hi = _collision_log_limits((dm1, dp1, de1, dm2, dp2, de2), floor_val)
    _, _, dp1_c, de1_c = _clipped_run_drifts(run1, floor_val)
    _, _, dp2_c, de2_c = _clipped_run_drifts(run2, floor_val)

    S1 = _vec_f64(run1.entropy, "entropy")
    S2 = _vec_f64(run2.entropy, "entropy")
    S_lo, S_hi = _finite_extrema(S1, S2; default = (-1.0, 0.0))
    S_ylo, S_yhi = _safe_padded_limits(S_lo, S_hi, 1e-6)
    T11_1, T22_1, M4_1 = _vec_f64(run1.T11, "T11"), _vec_f64(run1.T22, "T22"),
    _vec_f64(run1.M4, "M4")
    T11_2, T22_2, M4_2 = _vec_f64(run2.T11, "T11"), _vec_f64(run2.T22, "T22"),
    _vec_f64(run2.M4, "M4")
    l1 = _collision_label(run1, 1)
    l2 = _collision_label(run2, 2)
    is_maxwell = γf == 0.0

    k_obs = Observable(1)
    i1_obs = lift(k -> i1_vec[k], k_obs)
    i2_obs = lift(k -> i2_vec[k], k_obs)
    t_cur = lift(k -> t_frames[k], k_obs)
    fs1_obs = lift(k -> fs1_frames[k], k_obs)
    fs2_obs = lift(k -> fs2_frames[k], k_obs)
    hm1_obs = has_p1 ? lift(k -> H1_frames[k], k_obs) : fs1_obs
    hm2_obs = has_p2 ? lift(k -> H2_frames[k], k_obs) : fs2_obs
    hm1_grid = has_p1 ? ed1 : gv
    hm2_grid = has_p2 ? ed2 : gv
    diff_obs = lift(k -> diff_frames[k], k_obs)
    has_ref = any(!isnothing, ref_frames)
    ref_obs = has_ref ? lift(k -> something(ref_frames[k], zeros(ng, ng)), k_obs) : nothing

    fig = Figure(size = (1480, 820), fontsize = 12)
    title_prefix = isempty(title) ? "$(l1) vs. $(l2)" : String(title)
    Label(fig[0, 1:5],
        lift(t -> "$(title_prefix)  |  t = $(_collision_fmt(t; digits = 4))", t_cur);
        fontsize = 14, font = :bold)

    ax1 = Axis(fig[1, 1]; xlabel = "v₁", ylabel = "v₂", title = l1,
        aspect = 1, limits = (-dom, dom, -dom, dom))
    ax2 = Axis(fig[1, 2]; xlabel = "v₁", ylabel = "v₂", title = l2,
        aspect = 1, limits = (-dom, dom, -dom, dom))
    hm = heatmap!(ax1, hm1_grid, hm1_grid, hm1_obs; colormap = :viridis,
        colorrange = (0.0, cmax))
    heatmap!(ax2, hm2_grid, hm2_grid, hm2_obs; colormap = :viridis,
        colorrange = (0.0, cmax))
    if !isempty(levels)
        contour!(ax1, gv, gv, fs1_obs; levels, color = :white, linewidth = 1.2)
        contour!(ax2, gv, gv, fs2_obs; levels, color = :white, linewidth = 1.2)
        if ref_obs !== nothing
            contour!(ax1, gv, gv, ref_obs; levels, color = :orange,
                linestyle = :dot, linewidth = 1.6)
            contour!(ax2, gv, gv, ref_obs; levels, color = :orange,
                linestyle = :dot, linewidth = 1.6)
        end
    end
    contour!(ax1, gv, gv, fs1_obs; levels = [0.0],
        color = :magenta, linestyle = :dash, linewidth = 1.4)
    contour!(ax2, gv, gv, fs2_obs; levels = [0.0],
        color = :magenta, linestyle = :dash, linewidth = 1.4)
    Colorbar(fig[1, 3], hm; label = "Density f(v₁, v₂)", width = 14)

    ax_diff = Axis(fig[1, 4]; xlabel = "v₁", ylabel = "v₂",
        title = "fₛ($(l1)) − fₛ($(l2))",
        aspect = 1, limits = (-dom, dom, -dom, dom))
    hm_d = heatmap!(ax_diff, gv, gv, diff_obs; colormap = :RdBu, colorrange = (-dmax, dmax))
    Colorbar(fig[1, 5], hm_d; label = "Δfₛ", width = 14)

    ax_cons = Axis(fig[2, 1]; xlabel = "t", ylabel = "Drift (log₁₀)", yscale = log10,
        title = "Conservation drifts", limits = (t_lo, t_hi, d_lo, d_hi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_cons, lift(i -> t1[1:i], i1_obs), lift(i -> de1_c[1:i], i1_obs);
        color = :steelblue, linewidth = 1.9, label = "$(l1) |ΔE|/E₀")
    lines!(ax_cons, lift(i -> t2[1:i], i2_obs), lift(i -> de2_c[1:i], i2_obs);
        color = :darkorange, linewidth = 1.9, linestyle = :dash, label = "$(l2) |ΔE|/E₀")
    lines!(ax_cons, lift(i -> t1[1:i], i1_obs), lift(i -> dp1_c[1:i], i1_obs);
        color = (:steelblue, 0.7), linewidth = 1.2, linestyle = :dot,
        label = "$(l1) ‖ΔP‖₂")
    lines!(ax_cons, lift(i -> t2[1:i], i2_obs), lift(i -> dp2_c[1:i], i2_obs);
        color = (:darkorange, 0.7), linewidth = 1.2, linestyle = :dashdot,
        label = "$(l2) ‖ΔP‖₂")
    vlines!(ax_cons, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
    axislegend(ax_cons; position = :rb, labelsize = 9)

    ax_ent = Axis(fig[2, 2]; xlabel = "t", ylabel = "S_h(t)",
        title = "Discrete collision entropy",
        limits = (t_lo, t_hi, S_ylo, S_yhi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_ent, t1, S1; color = (:steelblue, 0.25), linewidth = 1.0)
    lines!(ax_ent, t2, S2; color = (:darkorange, 0.25), linewidth = 1.0)
    lines!(ax_ent, lift(i -> t1[1:i], i1_obs), lift(i -> S1[1:i], i1_obs);
        color = :steelblue, linewidth = 2.0, label = l1)
    lines!(ax_ent, lift(i -> t2[1:i], i2_obs), lift(i -> S2[1:i], i2_obs);
        color = :darkorange, linewidth = 2.0, linestyle = :dash, label = l2)
    vlines!(ax_ent, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
    axislegend(ax_ent; position = :rt, labelsize = 10)

    if case == "bkw" || case == "ring"
        t_ref = collect(range(t_lo, t_hi; length = 200))
        show_bkw_ex = case == "bkw" && is_maxwell
        m4_ex = show_bkw_ex ? [bkw_fourth_moment(τ; t0 = t0f, ν = νf) for τ in t_ref] :
                M4_1
        T_eq = 0.5 * T11_1[1] + 0.5 * T22_1[1]
        m4_eq = 8.0 * T_eq^2
        m4_lo, m4_hi = _finite_extrema(M4_1, M4_2, m4_ex; default = (0.0, 1.0))
        isfinite(m4_eq) && (m4_hi = max(m4_hi, m4_eq))
        m4_ylo, m4_yhi = _safe_padded_limits(m4_lo, m4_hi, 0.05)
        ax_mom = Axis(fig[2, 4]; xlabel = "t", ylabel = "M₄(t)",
            title = case == "bkw" ? "BKW fourth moment" : "Fourth moment M₄(t)",
            limits = (t_lo, t_hi, m4_ylo, m4_yhi),
            xautolimitmargin = (0.0f0, 0.0f0))
        if show_bkw_ex
            lines!(ax_mom, t_ref, m4_ex; color = :black, linestyle = :dot, linewidth = 1.5,
                label = "exact")
        end
        lines!(ax_mom, lift(i -> t1[1:i], i1_obs), lift(i -> M4_1[1:i], i1_obs);
            color = :steelblue, linewidth = 2.0, label = l1)
        lines!(ax_mom, lift(i -> t2[1:i], i2_obs), lift(i -> M4_2[1:i], i2_obs);
            color = :darkorange, linewidth = 2.0, linestyle = :dash, label = l2)
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rb, labelsize = 10)
    else
        T_lo, T_hi = _finite_extrema(T11_1, T22_1, T11_2, T22_2; default = (0.0, 1.0))
        T_ylo, T_yhi = _safe_padded_limits(T_lo, T_hi, 0.02)
        ax_mom = Axis(fig[2, 4]; xlabel = "t", ylabel = "Temperature",
            title = "Second moments T₁₁, T₂₂",
            limits = (t_lo, t_hi, T_ylo, T_yhi),
            xautolimitmargin = (0.0f0, 0.0f0))
        lines!(ax_mom, lift(i -> t1[1:i], i1_obs), lift(i -> T11_1[1:i], i1_obs);
            color = :steelblue, linewidth = 2.0, label = "$(l1) T₁₁")
        lines!(ax_mom, lift(i -> t1[1:i], i1_obs), lift(i -> T22_1[1:i], i1_obs);
            color = :steelblue, linewidth = 1.5, linestyle = :dot, label = "$(l1) T₂₂")
        lines!(ax_mom, lift(i -> t2[1:i], i2_obs), lift(i -> T11_2[1:i], i2_obs);
            color = :darkorange, linewidth = 2.0, linestyle = :dash, label = "$(l2) T₁₁")
        lines!(ax_mom, lift(i -> t2[1:i], i2_obs), lift(i -> T22_2[1:i], i2_obs);
            color = :darkorange, linewidth = 1.5, linestyle = :dashdot,
            label = "$(l2) T₂₂")
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rt, labelsize = 9)
    end

    record(fig, path, eachindex(frame_vec); framerate = fps) do k
        k_obs[] = k
    end
    return path
end
