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

# ∫_{x0}^{x0+d} A₁(ξ) dξ of a uniform longitudinal vector potential A₁ ≡ A.
_peierls_integral(A::AbstractFloat, x0, d) = A * d

# Trigonometric interpolant of nodal values of A₁ on a CoadjointFourierBasis, stored as its mean
# and the periodic antiderivative of its other modes: the coefficients Â_m / (i k_m) of the modes
# 0 < k_m below Nyquist (each paired with its conjugate mode -k_m), and Â_{N/2} / k_N of the split
# Nyquist mode Â_{N/2} cos(k_N (x - a)).
struct _FourierPeierlsField{T <: AbstractFloat}
    mean::T
    a::T
    L::T
    k::Vector{T}
    c::Vector{Complex{T}}
    k_nyq::T
    c_nyq::T
end

function _FourierPeierlsField(
        basis::CoadjointFourierBasis{T}, A1::AbstractVector{T}) where {T <: AbstractFloat}
    N = basis.N
    length(A1) == N || throw(DimensionMismatch(
        "_FourierPeierlsField: A1 has length $(length(A1)), expected $N"))
    half_N = N ÷ 2
    Â = fft(Complex{T}.(A1)) ./ T(N)
    # The FFT sums before it divides by N, so it can overflow where the true coefficients are
    # finite, as for A1 = fill(floatmax(T), N); the guard rejects such fields too.
    all(isfinite, Â) || throw(ArgumentError(
        "_FourierPeierlsField: the Fourier coefficients of A1 are not finite in $T"))
    k = basis.k[2:half_N]
    c = Â[2:half_N] ./ (im .* k)
    k_nyq = abs(basis.k[half_N + 1])
    c_nyq = real(Â[half_N + 1]) / k_nyq
    # Dividing by k_m < 1 can overflow finite coefficients.
    all(isfinite, c) && isfinite(c_nyq) || throw(ArgumentError(
        "_FourierPeierlsField: the antiderivative coefficients of A1 are not finite in $T"))
    return _FourierPeierlsField{T}(
        real(Â[1]), first(basis.domain), basis.L, k, c, k_nyq, c_nyq)
end

function _peierls_antiderivative(f::_FourierPeierlsField{T}, x::T) where {T}
    ξ = _mod_offset(x, f.a, f.L)
    P = f.c_nyq * sin(f.k_nyq * ξ)
    @inbounds for m in eachindex(f.k)
        P += T(2) * real(f.c[m] * cis(f.k[m] * ξ))
    end
    return P
end

# ∫_{x0}^{x0+d} of the trigonometric interpolant: the mean times d plus the increment of the
# periodic antiderivative, exact for every interval length.
function _peierls_integral(f::_FourierPeierlsField{T}, x0::T, d::T) where {T}
    return f.mean * d +
           (_peierls_antiderivative(f, x0 + d) - _peierls_antiderivative(f, x0))
end

# Wilson-line Peierls phases exp(-(iq/ħ) ∫_{x-s hx/2}^{x+s hx/2} A₁ dξ) of the Wigner correlation,
# one row per evaluation point and one column per lag s in FFT order.
function _wigner_peierls_phases(field, x_e::Vector{T}, a::T, L::T, hx::T, hbar::T, q::T,
        N::Int) where {T <: AbstractFloat}
    half_N = N ÷ 2
    h2 = T(0.5) * hx
    Φ = Matrix{Complex{T}}(undef, length(x_e), N)
    for i in eachindex(x_e)
        xi = a + _mod_offset(x_e[i], a, L)
        for idx in 1:N
            s = idx <= half_N ? idx - 1 : idx - 1 - N
            h = T(s) * h2
            I = _peierls_integral(field, xi, h) - _peierls_integral(field, xi, -h)
            Φ[i, idx] = cis(-(q * I) / hbar)
        end
    end
    return Φ
end

function _wigner_from_psi2N(psi_2N::Matrix{Complex{T}}, Λ::Vector{T},
        j2_idx::Vector{Int}, E_v::Matrix{Complex{T}},
        Φ::Union{Nothing, Matrix{Complex{T}}} = nothing) where {T}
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
    Φ === nothing || (Corr .*= Φ)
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
that overflows in `T`), and a `DimensionMismatch` if `d.U` does not have `length(d.basis)` rows
or `d.Λ` does not have `size(d.U, 2)` entries. Empty `x_eval` or `v_eval` returns an empty
`Matrix{T}` of the corresponding shape.
"""
function wigner_distribution(d::CoadjointOrbitDistribution{T},
        x_eval::AbstractVector{<:Real}, v_eval::AbstractVector{<:Real}) where {T}
    _check_distribution_shape(d, "wigner_distribution")
    x_e, v_e = _validate_eval_vectors(T, x_eval, v_eval, "wigner_distribution")
    nx_e, nv_e = length(x_e), length(v_e)
    (nx_e == 0 || nv_e == 0) && return Matrix{T}(undef, nx_e, nv_e)
    return _wigner_impl(d.basis, d.U, d.Λ, x_e, v_e, zero(T), nothing)
end

# Wigner readout of ρ = U diag(Λ) U† with the Peierls phases of `field` (`nothing`: no phase).
function _wigner_impl(basis::CoadjointFourierBasis{T}, U::Matrix{Complex{T}},
        Λ::Vector{T}, x_e::Vector{T}, v_e::Vector{T}, q::T, field) where {T}
    nx_e = length(x_e)
    N, r = size(U)
    N2 = 2 * N
    half_N = N ÷ 2
    a_dom, b_dom = basis.domain
    E_v = _wigner_vel_matrix(N, basis.hx, basis.hv, basis.hbar, v_e)
    Φ = field === nothing ? nothing :
        _wigner_peierls_phases(field, x_e, a_dom, basis.L, basis.hx, basis.hbar, q, N)
    Uk = fft(U, 1)
    inv_sqrt_hx = inv(sqrt(basis.hx))

    c2_buf = zeros(Complex{T}, N2)
    plan_2N_b = plan_ifft(c2_buf)

    j2_idx = _check_on_2N_grid(x_e, a_dom, b_dom, basis.L, basis.hx, N)
    if j2_idx !== nothing
        psi_2N = Matrix{Complex{T}}(undef, N2, r)
        _upsample_fourier_2N!(psi_2N, c2_buf, plan_2N_b, Uk, inv_sqrt_hx)
        return _wigner_from_psi2N(psi_2N, Λ, j2_idx, E_v, Φ)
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
                val += Λ[col] * psi_shift[jp, col] * conj(psi_shift[jm, col])
            end
            Corr[i, idx] = val
        end
    end
    Φ === nothing || (Corr .*= Φ)
    return real.(Corr * E_v)
end

function _wigner_impl(basis::CoadjointSplineBasis{T}, U::Matrix{Complex{T}},
        Λ::Vector{T}, x_e::Vector{T}, v_e::Vector{T}, q::T, field) where {T}
    nx_e = length(x_e)
    N, r = size(U)
    N2 = 2 * N
    half_N = N ÷ 2
    a_dom, b_dom = basis.domain
    h2 = T(0.5) * basis.hx
    E_v = _wigner_vel_matrix(N, basis.hx, basis.hv, basis.hbar, v_e)
    Φ = field === nothing ? nothing :
        _wigner_peierls_phases(field, x_e, a_dom, basis.L, basis.hx, basis.hbar, q, N)

    j2_idx = _check_on_2N_grid(x_e, a_dom, b_dom, basis.L, basis.hx, N)
    if j2_idx !== nothing
        x_2N = T[a_dom + T(j - 1) * h2 for j in 1:N2]
        B_2N = _eval_periodic_bspline_sparse(basis.xbasis, x_2N)
        psi_2N = B_2N * U
        return _wigner_from_psi2N(psi_2N, Λ, j2_idx, E_v, Φ)
    end

    # Arbitrary off-grid x_eval: evaluate periodic B-splines directly at x_i ± s * hx / 2.
    xb = basis.xbasis
    w = local_width(xb)
    buf_p = zeros(T, w)
    buf_m = zeros(T, w)
    psi_p = Vector{Complex{T}}(undef, r)
    psi_m = Vector{Complex{T}}(undef, r)
    Corr = Matrix{Complex{T}}(undef, nx_e, N)
    C = U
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
    Φ === nothing || (Corr .*= Φ)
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
in `T`), or if `sigma` is not finite and strictly positive in `T`, and a `DimensionMismatch` if
`d.U` does not have `length(d.basis)` rows or `d.Λ` does not have `size(d.U, 2)` entries. Empty
`x_eval` or `v_eval` returns an empty `Matrix{T}` of the corresponding shape.
"""
function husimi_distribution(d::CoadjointOrbitDistribution{T},
        x_eval::AbstractVector{<:Real}, v_eval::AbstractVector{<:Real};
        sigma::Union{Nothing, Real} = nothing) where {T}
    _check_distribution_shape(d, "husimi_distribution")
    x_e, v_e = _validate_eval_vectors(T, x_eval, v_eval, "husimi_distribution")
    σ = sigma === nothing ? sqrt(d.basis.hbar) : convert(T, sigma)
    isfinite(σ) && σ > zero(T) || throw(ArgumentError(
        "husimi_distribution: sigma must be finite and positive in $T, got $sigma (converted to $σ)"))
    nx_e, nv_e = length(x_e), length(v_e)
    (nx_e == 0 || nv_e == 0) && return Matrix{T}(undef, nx_e, nv_e)
    return _husimi_impl(d.basis, d.U, d.Λ, x_e, v_e, σ, zero(T), nothing)
end

# Husimi readout with Gabor wavepackets dressed by the Peierls phase
# exp((iq/ħ) ∫_x^{x+d} A₁ dξ) of `field` along the shortest periodic displacement d to each node
# (`nothing`: undressed wavepackets).
function _husimi_core!(H_out::Matrix{T}, x_nodes::Vector{T},
        weights::Union{Nothing, Vector{T}}, Ψ::Matrix{Complex{T}},
        Λ::Vector{T}, L::T, hbar::T, x_e::Vector{T}, v_e::Vector{T},
        σ::T, a_dom::T, q::T, field) where {T <: AbstractFloat}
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
        xi = a_dom + _mod_offset(x_e[i], a_dom, L)
        @inbounds for l in 1:M
            gl = (weights === nothing ? G_win[l] : weights[l] * G_win[l]) * inv_nrm
            dl = D_wrap[l] * inv_hbar
            if field === nothing
                for j in 1:nv_e
                    F_i[j, l] = gl * cis(-v_e[j] * dl)
                end
            else
                gφ = gl * cis(-(q * _peierls_integral(field, xi, D_wrap[l])) / hbar)
                for j in 1:nv_e
                    F_i[j, l] = gφ * cis(-v_e[j] * dl)
                end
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

function _husimi_impl(basis::CoadjointFourierBasis{T}, U::Matrix{Complex{T}}, Λ::Vector{T},
        x_e::Vector{T}, v_e::Vector{T}, σ::T, q::T, field) where {T}
    H_out = Matrix{T}(undef, length(x_e), length(v_e))
    return _husimi_core!(H_out, basis.x, nothing, U, Λ, basis.L, basis.hbar, x_e, v_e, σ,
        first(basis.domain), q, field)
end

function _husimi_impl(basis::CoadjointSplineBasis{T}, U::Matrix{Complex{T}}, Λ::Vector{T},
        x_e::Vector{T}, v_e::Vector{T}, σ::T, q::T, field) where {T}
    H_out = Matrix{T}(undef, length(x_e), length(v_e))
    Ψ_q = basis.B0T * U
    return _husimi_core!(
        H_out, basis.xq, basis.wq, Ψ_q, Λ, basis.L, basis.hbar, x_e, v_e, σ,
        first(basis.domain), q, field)
end

# Internal Peierls kernels on a CoadjointFourierBasis: the Wigner and Husimi readouts of
# ρ = U diag(Λ) U† in the presence of the field A₁ given by its nodal values on `basis.x`, whose
# trigonometric interpolant enters the Wilson lines exactly. `q = 0` gives the canonical readouts.
function _peierls_wigner(basis::CoadjointFourierBasis{T}, U::Matrix{Complex{T}},
        Λ::Vector{T}, q::T, A1::Vector{T}, x::AbstractVector{<:Real},
        v::AbstractVector{<:Real}) where {T}
    x_e, v_e = _validate_eval_vectors(T, x, v, "_peierls_wigner")
    (isempty(x_e) || isempty(v_e)) && return Matrix{T}(undef, length(x_e), length(v_e))
    return _wigner_impl(basis, U, Λ, x_e, v_e, q, _FourierPeierlsField(basis, A1))
end

function _peierls_husimi(basis::CoadjointFourierBasis{T}, U::Matrix{Complex{T}},
        Λ::Vector{T}, q::T, A1::Vector{T}, x::AbstractVector{<:Real},
        v::AbstractVector{<:Real}, σ::T) where {T}
    x_e, v_e = _validate_eval_vectors(T, x, v, "_peierls_husimi")
    return _husimi_impl(basis, U, Λ, x_e, v_e, σ, q, _FourierPeierlsField(basis, A1))
end

function _validate_maxwell_eval_vector(::Type{T}, x::AbstractVector, name::AbstractString,
        caller::AbstractString) where {T <: AbstractFloat}
    isempty(x) && throw(ArgumentError("$caller: $name is empty"))
    eltype(x) !== Bool || throw(ArgumentError(
        "$caller: $name must hold real, non-Bool entries, got Bool element type"))
    for e in x
        e isa Real || throw(ArgumentError(
            "$caller: $name must hold real entries, got an entry of type $(typeof(e))"))
        isfinite(e) || throw(ArgumentError("$caller: $name contains non-finite entries"))
    end
    out = Vector{T}(undef, length(x))
    for (i, e) in enumerate(x)
        out[i] = convert(T, e)
    end
    all(isfinite, out) ||
        throw(ArgumentError("$caller: $name contains entries that overflow in $T"))
    return out
end

# Validated evaluation points and the uniform A1_bar field of a CoadjointMaxwellState readout.
function _maxwell_readout_inputs(state::CoadjointMaxwellState{T}, x::AbstractVector,
        v1::AbstractVector, caller::AbstractString) where {T}
    _check_maxwell_shape(state, caller)
    x_e = _validate_maxwell_eval_vector(T, x, "x", caller)
    v_e = _validate_maxwell_eval_vector(T, v1, "v1", caller)
    basis = state.basis
    phase = state.q * state.A1_bar * basis.L / basis.hbar
    isfinite(phase) || throw(ArgumentError(
        "$caller: q * A1_bar * L / hbar is not finite in $T for A1_bar = $(state.A1_bar)"))
    # The kernels form A1_bar * d, |d| ≤ L, before they multiply by q.
    isfinite(state.A1_bar * basis.L) || throw(ArgumentError(
        "$caller: A1_bar * L is not finite in $T for A1_bar = $(state.A1_bar)"))
    return x_e, v_e, state.A1_bar
end

function _maxwell_slice_columns(state::CoadjointMaxwellState, l::Integer,
        caller::AbstractString)
    l isa Bool && throw(ArgumentError("$caller: slice index l must not be a Bool, got $l"))
    Np2 = length(state.p2_nodes)
    1 <= l <= Np2 ||
        throw(ArgumentError("$caller: slice index l = $l is outside 1:$Np2"))
    return state.slice_ranges[l]
end

function _maxwell_sigma(::Type{T}, sigma, hbar::T, caller::AbstractString) where {T}
    sigma isa Bool && throw(ArgumentError("$caller: sigma must not be a Bool, got $sigma"))
    σ = sigma === nothing ? sqrt(hbar) : convert(T, sigma)
    isfinite(σ) && σ > zero(T) || throw(ArgumentError(
        "$caller: sigma must be finite and positive in $T, got $sigma (converted to $σ)"))
    return σ
end

@doc raw"""
    wigner_distribution(state::CoadjointMaxwellState{T}, x::AbstractVector, v1::AbstractVector) -> Matrix{T}
    wigner_distribution(state::CoadjointMaxwellState{T}, l::Integer, x::AbstractVector, v1::AbstractVector) -> Matrix{T}

Evaluate the gauge-invariant Wigner distribution of `state` in the mechanical velocity
``v_1 = p_1 - q \bar{A}_1`` on the tensor-product grid `(x, v1)`, returning a `Matrix{T}` of size
`(length(x), length(v1))`. The correlation of ``\rho`` at separation ``s`` carries the
straight-line Wilson-line (Peierls) phase

```math
\exp\Bigl(-\frac{i q}{\hbar} \int_{x - s/2}^{x + s/2} A_1(\xi) \, \mathrm{d}\xi\Bigr) ,
```

with ``A_1 \equiv \bar{A}_1`` read from `state.A1_bar`. On [`CoadjointFourierBasis`](@ref) the
readout is invariant under a large gauge transform ``\bar{A}_1 \mapsto \bar{A}_1 + 2\pi\hbar n/(qL)``,
``\psi \mapsto e^{2\pi i n x/L} \psi``, when neither the orbitals nor the transformed orbitals
have a component in the Nyquist mode. The trigonometric interpolant splits that mode into a
cosine, so a transform that moves a component onto or off the Nyquist mode changes the readout.
Apart from the phase, it evaluates as
`wigner_distribution(::CoadjointOrbitDistribution, x, v1)` on the orbitals `state.U` with weights
`state.Λ`, summed over every ``p_2`` slice; at `A1_bar = 0` it reproduces that readout.

The second method returns the contribution of slice `l` alone,
``\sum_{a \in \mathtt{slice\_ranges}[l]}``, with no division by `p2_weights[l]`, so the slices sum to
the full readout. It is ``w_l f(x, v_1, p_{2,l})``, with ``p_2`` the canonical momentum.

Converts `x` and `v1` to `T` and does not mutate `state`. Throws an `ArgumentError` if `x` or `v1`
is empty, has element type `Bool`, holds a non-real entry, or holds an entry that is not finite or
overflows in `T`; if ``q \bar{A}_1 L / \hbar`` or ``\bar{A}_1 L`` is not finite in `T`; or if `l`
is a `Bool` or lies outside `1:length(state.p2_nodes)`. Throws a `DimensionMismatch` if `state.Λ`,
`state.A2` or `state.E2` has been resized.
"""
function wigner_distribution(state::CoadjointMaxwellState{T}, x::AbstractVector,
        v1::AbstractVector) where {T}
    x_e, v_e, field = _maxwell_readout_inputs(state, x, v1, "wigner_distribution")
    return _wigner_impl(state.basis, state.U, state.Λ, x_e, v_e, state.q, field)
end

function wigner_distribution(
        state::CoadjointMaxwellState{T}, l::Integer, x::AbstractVector,
        v1::AbstractVector) where {T}
    cols = _maxwell_slice_columns(state, l, "wigner_distribution")
    x_e, v_e, field = _maxwell_readout_inputs(state, x, v1, "wigner_distribution")
    return _wigner_impl(
        state.basis, state.U[:, cols], state.Λ[cols], x_e, v_e, state.q, field)
end

@doc raw"""
    husimi_distribution(state::CoadjointMaxwellState{T}, x::AbstractVector, v1::AbstractVector; sigma::Union{Nothing, Real} = nothing) -> Matrix{T}
    husimi_distribution(state::CoadjointMaxwellState{T}, l::Integer, x::AbstractVector, v1::AbstractVector; sigma::Union{Nothing, Real} = nothing) -> Matrix{T}

Evaluate the gauge-invariant Husimi distribution of `state` in the mechanical velocity
``v_1 = p_1 - q \bar{A}_1`` on `(x, v1)`, returning a `Matrix{T}`. The Gabor wavepackets
``g_{x, v_1}`` of `husimi_distribution(::CoadjointOrbitDistribution, x, v1)` are dressed by the
Peierls phase along the unwrapped shortest periodic displacement from ``x`` to ``y``,

```math
g^A_{x, v_1}(y) = \exp\Bigl(\frac{i q}{\hbar} \int_x^y A_1(\xi) \, \mathrm{d}\xi\Bigr)
g_{x, v_1}(y) ,
```

with ``A_1 \equiv \bar{A}_1`` read from `state.A1_bar`. The readout is
``\frac{1}{2\pi\hbar} \sum_a \Lambda_a |\langle g^A_{x, v_1}, \psi_a \rangle|^2``, summed over every
``p_2`` slice, and is non-negative for `Λ ≥ 0`; at `A1_bar = 0` it reproduces the electrostatic
readout.

`sigma` is the width of the window amplitude ``\exp(-d^2 / (2\sigma^2))`` and defaults to
``\sqrt{\hbar}``. For a window that the grid resolves and that decays well inside the period,
``h_x \ll \sigma \ll L``, the Husimi kinetic energy exceeds that of the state by approximately
``\frac{\hbar^2}{4\sigma^2} M``, ``M`` the mass, which is ``\frac{\hbar}{4} M`` at the default. A
window written as ``\exp(-d^2 / (4\sigma_{\mathrm{ref}}^2))`` has
``\sigma_{\mathrm{ref}} = \sigma / \sqrt{2}`` and the shift ``\frac{\hbar^2}{8\sigma_{\mathrm{ref}}^2} M``.
A window comparable to ``L`` or wider is periodised and does not give this shift.

The second method returns the contribution of slice `l` alone,
``\sum_{a \in \mathtt{slice\_ranges}[l]}``, with no division by `p2_weights[l]`, so the slices sum to
the full readout. It is ``w_l f(x, v_1, p_{2,l})``, with ``p_2`` the canonical momentum.

Converts `x` and `v1` to `T` and does not mutate `state`. Throws the errors of
[`wigner_distribution`](@ref) for the same inputs, and an `ArgumentError` if `sigma` is a `Bool` or
not finite and strictly positive in `T`.
"""
function husimi_distribution(state::CoadjointMaxwellState{T}, x::AbstractVector,
        v1::AbstractVector; sigma::Union{Nothing, Real} = nothing) where {T}
    x_e, v_e, field = _maxwell_readout_inputs(state, x, v1, "husimi_distribution")
    σ = _maxwell_sigma(T, sigma, state.basis.hbar, "husimi_distribution")
    return _husimi_impl(state.basis, state.U, state.Λ, x_e, v_e, σ, state.q, field)
end

function husimi_distribution(
        state::CoadjointMaxwellState{T}, l::Integer, x::AbstractVector,
        v1::AbstractVector; sigma::Union{Nothing, Real} = nothing) where {T}
    cols = _maxwell_slice_columns(state, l, "husimi_distribution")
    x_e, v_e, field = _maxwell_readout_inputs(state, x, v1, "husimi_distribution")
    σ = _maxwell_sigma(T, sigma, state.basis.hbar, "husimi_distribution")
    return _husimi_impl(
        state.basis, state.U[:, cols], state.Λ[cols], x_e, v_e, σ, state.q, field)
end
