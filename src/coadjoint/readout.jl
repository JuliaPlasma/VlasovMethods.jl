function _validate_eval_vectors(
        ::Type{T}, x_eval::AbstractVector{<:Real}, v_eval::AbstractVector{<:Real},
        caller::AbstractString) where {T <: AbstractFloat}
    Base.require_one_based_indexing(x_eval, v_eval)
    all(isfinite, x_eval) ||
        throw(ArgumentError("$caller: x_eval contains non-finite entries"))
    all(isfinite, v_eval) ||
        throw(ArgumentError("$caller: v_eval contains non-finite entries"))
    x_e = Vector{T}(x_eval)
    v_e = Vector{T}(v_eval)
    all(isfinite, x_e) ||
        throw(ArgumentError("$caller: x_eval contains entries that overflow in $T"))
    all(isfinite, v_e) ||
        throw(ArgumentError("$caller: v_eval contains entries that overflow in $T"))
    return x_e, v_e
end

# Two-stage periodic offset in [0, L), avoiding (x - a) overflow when a and x have opposite signs.
@inline function _mod_offset(x::T, a::T, L::T) where {T <: AbstractFloat}
    return mod(mod(x, L) - mod(a, L), L)
end

# Overflow-safe shortest signed periodic displacement in [-L/2, L/2).
@inline function _wrap_signed_diff(x::T, x0::T, L::T, half_L::T) where {T <: AbstractFloat}
    d_raw = mod(mod(x, L) - mod(x0, L), L)
    return d_raw >= half_L ? d_raw - L : d_raw
end

function _wigner_vel_matrix(
        N::Int, hx::T, hv::T, hbar::T, v_eval::Vector{T}) where {T <: AbstractFloat}
    nv_e = length(v_eval)
    E_v = Matrix{Complex{T}}(undef, N, nv_e)
    inv_scale = inv(T(N) * hv)
    half_N = N ÷ 2
    inv_hbar = inv(hbar)
    @inbounds for jv in 1:nv_e
        vj = v_eval[jv]
        for idx in 1:N
            s = idx <= half_N ? idx - 1 : idx - 1 - N
            E_v[idx, jv] = inv_scale * cis(-vj * (T(s) * hx) * inv_hbar)
        end
    end
    return E_v
end

function _check_on_2N_grid(x_e::Vector{T}, a::T, b::T, L::T, hx::T, N::Int) where {T}
    h2 = T(0.5) * hx
    half_L = T(0.5) * L
    N2 = 2 * N
    tol = min(T(0.25) * h2, T(2) * eps(T) * max(L, abs(a), abs(b)))
    j2_idx = Vector{Int}(undef, length(x_e))
    @inbounds for i in eachindex(x_e)
        ξ = _mod_offset(x_e[i], a, L)
        u = ξ / h2
        q = round(Int, u)
        rem = abs(_wrap_signed_diff(ξ, T(q) * h2, L, half_L))
        rem <= tol || return nothing
        j2_idx[i] = mod(q, N2) + 1
    end
    return j2_idx
end

function _upsample_fourier_2N!(psi_out::Matrix{Complex{T}}, c2_buf::Vector{Complex{T}},
        plan_2N_b, Uk::Matrix{Complex{T}}, inv_sqrt_hx::T,
        phases::Union{Nothing, Vector{Complex{T}}} = nothing,
        phase_nyq_pos::Complex{T} = one(Complex{T})) where {T <: AbstractFloat}
    N, r = size(Uk)
    N2 = 2 * N
    half_N = N ÷ 2
    phase_nyq_neg = conj(phase_nyq_pos)
    for col in 1:r
        fill!(c2_buf, zero(Complex{T}))
        @inbounds begin
            for m in 1:half_N
                val = Uk[m, col] * inv_sqrt_hx
                c2_buf[m] = phases === nothing ? val : val * phases[m]
            end
            nyq = T(0.5) * Uk[half_N + 1, col] * inv_sqrt_hx
            c2_buf[half_N + 1] = phases === nothing ? nyq : nyq * phase_nyq_pos
            c2_buf[N2 - half_N + 1] = phases === nothing ? nyq : nyq * phase_nyq_neg
            for m in (half_N + 2):N
                val = Uk[m, col] * inv_sqrt_hx
                c2_buf[N2 - N + m] = phases === nothing ? val : val * phases[m]
            end
        end
        p_a = plan_2N_b * c2_buf
        @inbounds for j2 in 1:N2
            psi_out[j2, col] = T(2) * p_a[j2]
        end
    end
    return psi_out
end

function _wigner_from_psi2N(psi_2N::Matrix{Complex{T}}, Λ::Vector{T},
        j2_idx::Vector{Int}, E_v::Matrix{Complex{T}}) where {T}
    N2, r = size(psi_2N)
    N = N2 ÷ 2
    half_N = N ÷ 2
    nx_e = length(j2_idx)
    Corr = Matrix{Complex{T}}(undef, nx_e, N)
    @inbounds for i in 1:nx_e
        j2 = j2_idx[i]
        for idx in 1:N
            s = idx <= half_N ? idx - 1 : idx - 1 - N
            jp = mod1(j2 + s, N2)
            jm = mod1(j2 - s, N2)
            val = zero(Complex{T})
            for a_idx in 1:r
                val += Λ[a_idx] * psi_2N[jp, a_idx] * conj(psi_2N[jm, a_idx])
            end
            Corr[i, idx] = val
        end
    end
    W_c = Corr * E_v
    return real.(W_c)
end

function _eval_periodic_bspline_sparse(
        xb::PeriodicBSplineBasis{T}, xs::Vector{T}) where {T <: AbstractFloat}
    N = nbasis(xb)
    nx = length(xs)
    w = local_width(xb)
    buf = zeros(T, w)
    rows = Int[]
    cols = Int[]
    vals = T[]
    sizehint!(rows, nx * w)
    sizehint!(cols, nx * w)
    sizehint!(vals, nx * w)
    for (i, x) in enumerate(xs)
        j0 = evaluate_all!(buf, xb, x, 0)
        for (t, val) in pairs(buf)
            iszero(val) && continue
            push!(rows, i)
            push!(cols, basis_index(xb, j0 + t - 1))
            push!(vals, val)
        end
    end
    return sparse(rows, cols, vals, nx, N)
end

@doc raw"""
    wigner_distribution(d::CoadjointOrbitDistribution{T}, x_eval::AbstractVector{<:Real}, v_eval::AbstractVector{<:Real}) -> Matrix{T}

Evaluate the discrete Wigner phase-space distribution of `d` on the tensor-product grid
`(x_eval, v_eval)` in precision `T`, returning a `Matrix{T}` of size
`(length(x_eval), length(v_eval))`.

On [`CoadjointFourierBasis`](@ref), uses exact ``2N`` zero-padded FFT upsampling (with the
split Nyquist mode) when `x_eval` lies on the ``2N`` half-grid and exact split-Nyquist
trigonometric evaluation at arbitrary off-grid `x_eval`. On [`CoadjointSplineBasis`](@ref),
evaluates the periodic B-spline orbitals via `evaluate_all!`. Both paths finish with the
continuous discrete Fourier transform in `v_eval`.

Throws an `ArgumentError` if `x_eval` or `v_eval` contains any non-finite entry (or an entry
that overflows in `T`). Empty `x_eval` or `v_eval` returns an empty `Matrix{T}` of the
corresponding shape.
"""
function wigner_distribution(d::CoadjointOrbitDistribution{T, <:CoadjointFourierBasis{T}},
        x_eval::AbstractVector{<:Real}, v_eval::AbstractVector{<:Real}) where {T}
    x_e, v_e = _validate_eval_vectors(T, x_eval, v_eval, "wigner_distribution")
    nx_e, nv_e = length(x_e), length(v_e)
    (nx_e == 0 || nv_e == 0) && return Matrix{T}(undef, nx_e, nv_e)

    basis = d.basis
    N, r = size(d.U)
    N2 = 2 * N
    half_N = N ÷ 2
    a_dom, b_dom = basis.domain
    E_v = _wigner_vel_matrix(N, basis.hx, basis.hv, basis.hbar, v_e)
    Uk = fft(d.U, 1)
    inv_sqrt_hx = inv(sqrt(basis.hx))

    c2_buf = zeros(Complex{T}, N2)
    plan_2N_b = plan_ifft(c2_buf)

    j2_idx = _check_on_2N_grid(x_e, a_dom, b_dom, basis.L, basis.hx, N)
    if j2_idx !== nothing
        psi_2N = Matrix{Complex{T}}(undef, N2, r)
        _upsample_fourier_2N!(psi_2N, c2_buf, plan_2N_b, Uk, inv_sqrt_hx)
        return _wigner_from_psi2N(psi_2N, d.Λ, j2_idx, E_v)
    end

    # Arbitrary off-grid x_eval: exact shifted 2N split-Nyquist trigonometric evaluation.
    k = basis.k
    k_nyq = abs(k[half_N + 1])
    phases = Vector{Complex{T}}(undef, N)
    psi_shift = Matrix{Complex{T}}(undef, N2, r)
    Corr = Matrix{Complex{T}}(undef, nx_e, N)
    for i in 1:nx_e
        ξ = _mod_offset(x_e[i], a_dom, basis.L)
        @inbounds for m in 1:N
            phases[m] = cis(k[m] * ξ)
        end
        phase_nyq_pos = cis(k_nyq * ξ)
        _upsample_fourier_2N!(
            psi_shift, c2_buf, plan_2N_b, Uk, inv_sqrt_hx, phases, phase_nyq_pos)
        @inbounds for idx in 1:N
            s = idx <= half_N ? idx - 1 : idx - 1 - N
            jp = mod1(1 + s, N2)
            jm = mod1(1 - s, N2)
            val = zero(Complex{T})
            for col in 1:r
                val += d.Λ[col] * psi_shift[jp, col] * conj(psi_shift[jm, col])
            end
            Corr[i, idx] = val
        end
    end
    return real.(Corr * E_v)
end

function wigner_distribution(d::CoadjointOrbitDistribution{T, <:CoadjointSplineBasis{T}},
        x_eval::AbstractVector{<:Real}, v_eval::AbstractVector{<:Real}) where {T}
    x_e, v_e = _validate_eval_vectors(T, x_eval, v_eval, "wigner_distribution")
    nx_e, nv_e = length(x_e), length(v_e)
    (nx_e == 0 || nv_e == 0) && return Matrix{T}(undef, nx_e, nv_e)

    basis = d.basis
    N, r = size(d.U)
    N2 = 2 * N
    half_N = N ÷ 2
    a_dom, b_dom = basis.domain
    h2 = T(0.5) * basis.hx
    E_v = _wigner_vel_matrix(N, basis.hx, basis.hv, basis.hbar, v_e)

    j2_idx = _check_on_2N_grid(x_e, a_dom, b_dom, basis.L, basis.hx, N)
    if j2_idx !== nothing
        x_2N = T[a_dom + T(j - 1) * h2 for j in 1:N2]
        B_2N = _eval_periodic_bspline_sparse(basis.xbasis, x_2N)
        psi_2N = B_2N * d.U
        return _wigner_from_psi2N(psi_2N, d.Λ, j2_idx, E_v)
    end

    # Arbitrary off-grid x_eval: evaluate periodic B-splines directly at x_i ± s * hx / 2.
    xb = basis.xbasis
    w = local_width(xb)
    buf_p = zeros(T, w)
    buf_m = zeros(T, w)
    psi_p = Vector{Complex{T}}(undef, r)
    psi_m = Vector{Complex{T}}(undef, r)
    Corr = Matrix{Complex{T}}(undef, nx_e, N)
    C = d.U
    Λ = d.Λ
    for i in 1:nx_e
        xi = a_dom + _mod_offset(x_e[i], a_dom, basis.L)
        for idx in 1:N
            s = idx <= half_N ? idx - 1 : idx - 1 - N
            shift = T(s) * h2
            j0p = evaluate_all!(buf_p, xb, xi + shift, 0)
            j0m = evaluate_all!(buf_m, xb, xi - shift, 0)
            fill!(psi_p, zero(Complex{T}))
            fill!(psi_m, zero(Complex{T}))
            @inbounds for t in 1:w
                bp = buf_p[t]
                bm = buf_m[t]
                ip = basis_index(xb, j0p + t - 1)
                im_idx = basis_index(xb, j0m + t - 1)
                for col in 1:r
                    psi_p[col] += bp * C[ip, col]
                    psi_m[col] += bm * C[im_idx, col]
                end
            end
            val = zero(Complex{T})
            @inbounds for col in 1:r
                val += Λ[col] * psi_p[col] * conj(psi_m[col])
            end
            Corr[i, idx] = val
        end
    end
    return real.(Corr * E_v)
end

function _build_husimi_window!(G_win::Vector{T}, D_wrap::Vector{T}, x_nodes::Vector{T},
        x0::T, L::T, σ::T) where {T <: AbstractFloat}
    N = length(x_nodes)
    half_L = T(0.5) * L
    @inbounds for l in 1:N
        D_wrap[l] = _wrap_signed_diff(x_nodes[l], x0, L, half_L)
    end
    ratio = σ / L
    if ratio >= T(4)
        # By Poisson summation, exp(-2π² (σ/L)²) < 1e-136 for σ/L ≥ 4, so the periodised
        # Gaussian envelope is constant to machine precision in Float64 and Float32.
        fill!(G_win, one(T))
        return G_win
    end
    # Each image with |m| > mmax weighs below eps(T) times the nearest image, because
    # (mmax + 1/2)² - 1/4 ≥ mmax² ≥ 2 (σ/L)² log(1/eps(T)).
    mmax = max(2, ceil(Int, ratio * sqrt(T(2) * log(inv(eps(T))))) + 1)
    # Shift exponents by d_min² / (2σ²) using (|dm| - d_min)(|dm| + d_min) / (2σ²) so tiny σ
    # neither underflows every weight to zero nor produces Inf - Inf = NaN.
    d_min = T(Inf)
    @inbounds for l in 1:N
        al = abs(D_wrap[l])
        if al < d_min
            d_min = al
        end
    end
    @inbounds for l in 1:N
        d0 = D_wrap[l]
        val = zero(T)
        for m in (-mmax):mmax
            adm = abs(d0 + T(m) * L)
            diff = adm - d_min
            if iszero(diff)
                val += one(T)
            else
                val += exp(-T(0.5) * (diff / σ) * ((adm + d_min) / σ))
            end
        end
        G_win[l] = val
    end
    return G_win
end

@doc raw"""
    husimi_distribution(d::CoadjointOrbitDistribution{T}, x_eval::AbstractVector{<:Real}, v_eval::AbstractVector{<:Real}; sigma::Union{Nothing, Real} = nothing) -> Matrix{T}

Evaluate the exact unwrapped periodic Gabor (coherent-state) Husimi distribution of `d` on
`(x_eval, v_eval)` in precision `T`:

```math
H_\sigma(x_i, v_j) = \frac{1}{2\pi\hbar} \sum_{a=1}^r \Lambda_a
\bigl|\langle \phi_{x_i, v_j}^\sigma, \psi_a \rangle\bigr|^2 \ge 0 .
```

Uses the shortest periodic displacement ``d_0 = \operatorname{mod}(x_l - x_i + L/2, L) - L/2`` in
both the periodised Gaussian envelope and the plane-wave phase ``e^{-i v_j d_0 / \hbar}``,
normalised in the discrete Euclidean norm on [`CoadjointFourierBasis`](@ref) and in the
quadrature ``L^2`` norm on [`CoadjointSplineBasis`](@ref). Defaults to the isotropic width
`sigma = sqrt(d.basis.hbar)`.

Throws an `ArgumentError` if `x_eval` or `v_eval` contains any non-finite entry (or overflows
in `T`), or if `sigma` is not finite and strictly positive in `T`. Empty `x_eval` or `v_eval`
returns an empty `Matrix{T}` of the corresponding shape.
"""
function husimi_distribution(d::CoadjointOrbitDistribution{T},
        x_eval::AbstractVector{<:Real}, v_eval::AbstractVector{<:Real};
        sigma::Union{Nothing, Real} = nothing) where {T}
    x_e, v_e = _validate_eval_vectors(T, x_eval, v_eval, "husimi_distribution")
    σ = sigma === nothing ? sqrt(d.basis.hbar) : convert(T, sigma)
    isfinite(σ) && σ > zero(T) || throw(ArgumentError(
        "husimi_distribution: sigma must be finite and positive in $T, got $sigma (converted to $σ)"))
    nx_e, nv_e = length(x_e), length(v_e)
    (nx_e == 0 || nv_e == 0) && return Matrix{T}(undef, nx_e, nv_e)
    return _husimi_impl(d, x_e, v_e, σ)
end

function _husimi_core!(H_out::Matrix{T}, x_nodes::Vector{T},
        weights::Union{Nothing, Vector{T}}, Ψ::Matrix{Complex{T}},
        Λ::Vector{T}, L::T, hbar::T, x_e::Vector{T}, v_e::Vector{T},
        σ::T) where {T <: AbstractFloat}
    M, r = size(Ψ)
    nx_e, nv_e = length(x_e), length(v_e)
    G_win = Vector{T}(undef, M)
    D_wrap = Vector{T}(undef, M)
    F_i = Matrix{Complex{T}}(undef, nv_e, M)
    Z = Matrix{Complex{T}}(undef, nv_e, r)
    scale = inv(T(2) * T(π) * hbar)
    inv_hbar = inv(hbar)

    for i in 1:nx_e
        _build_husimi_window!(G_win, D_wrap, x_nodes, x_e[i], L, σ)
        if weights === nothing
            inv_nrm = inv(norm(G_win))
        else
            nrm2 = zero(T)
            @inbounds for l in 1:M
                nrm2 += weights[l] * G_win[l]^2
            end
            inv_nrm = inv(sqrt(nrm2))
        end
        @inbounds for l in 1:M
            gl = (weights === nothing ? G_win[l] : weights[l] * G_win[l]) * inv_nrm
            dl = D_wrap[l] * inv_hbar
            for j in 1:nv_e
                F_i[j, l] = gl * cis(-v_e[j] * dl)
            end
        end
        mul!(Z, F_i, Ψ)
        @inbounds for j in 1:nv_e
            s = zero(T)
            for col in 1:r
                s += Λ[col] * abs2(Z[j, col])
            end
            H_out[i, j] = scale * s
        end
    end
    return H_out
end

function _husimi_impl(d::CoadjointOrbitDistribution{T, <:CoadjointFourierBasis{T}},
        x_e::Vector{T}, v_e::Vector{T}, σ::T) where {T}
    H_out = Matrix{T}(undef, length(x_e), length(v_e))
    return _husimi_core!(
        H_out, d.basis.x, nothing, d.U, d.Λ, d.basis.L, d.basis.hbar, x_e, v_e, σ)
end

function _husimi_impl(d::CoadjointOrbitDistribution{T, <:CoadjointSplineBasis{T}},
        x_e::Vector{T}, v_e::Vector{T}, σ::T) where {T}
    H_out = Matrix{T}(undef, length(x_e), length(v_e))
    Ψ_q = d.basis.B0T * d.U
    return _husimi_core!(
        H_out, d.basis.xq, d.basis.wq, Ψ_q, d.Λ, d.basis.L, d.basis.hbar, x_e, v_e, σ)
end
