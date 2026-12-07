function _check_maxwell_2d_dims(basis::CoadjointFourierBasis2D,
        U::AbstractArray{<:Any, 3}, Λ::AbstractVector,
        Ax::AbstractMatrix, Ay::AbstractMatrix,
        Ex_perp::AbstractMatrix, Ey_perp::AbstractMatrix,
        context::AbstractString, prefix::AbstractString)
    Nx, Ny = basis.Nx, basis.Ny
    (size(U, 1) == Nx && size(U, 2) == Ny) || throw(DimensionMismatch(
        "$context: $(prefix)U has spatial size ($(size(U, 1)), $(size(U, 2))), " *
        "expected ($Nx, $Ny)"))
    R = size(U, 3)
    length(Λ) == R || throw(DimensionMismatch(
        "$context: $(prefix)Λ has length $(length(Λ)), expected $R"))
    size(Ax) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: $(prefix)Ax has size $(size(Ax)), expected ($Nx, $Ny)"))
    size(Ay) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: $(prefix)Ay has size $(size(Ay)), expected ($Nx, $Ny)"))
    size(Ex_perp) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: $(prefix)Ex_perp has size $(size(Ex_perp)), expected ($Nx, $Ny)"))
    size(Ey_perp) == (Nx, Ny) || throw(DimensionMismatch(
        "$context: $(prefix)Ey_perp has size $(size(Ey_perp)), expected ($Nx, $Ny)"))
    N_tot = length(basis)
    1 <= R <= N_tot || throw(ArgumentError(
        "$context: rank R = $R must lie in 1:$N_tot"))
    return nothing
end

function _validate_maxwell_2d_state(basis::CoadjointFourierBasis2D{T},
        U::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
        Ax::AbstractMatrix{<:Real}, Ay::AbstractMatrix{<:Real},
        Ex_perp::AbstractMatrix{<:Real}, Ey_perp::AbstractMatrix{<:Real},
        q::Real) where {T <: Union{Float32, Float64}}
    Base.require_one_based_indexing(U, Λ, Ax, Ay, Ex_perp, Ey_perp)
    _check_maxwell_2d_dims(
        basis, U, Λ, Ax, Ay, Ex_perp, Ey_perp, "CoadjointMaxwellState2D", "")
    q_T = _validate_charge_2d(T, q, "CoadjointMaxwellState2D")
    !_has_bool_numeric_entry(U) || throw(ArgumentError(
        "CoadjointMaxwellState2D: U entries must be numeric, not Bool"))
    !_has_bool_real_entry(Λ) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Λ entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ax) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ax entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ay) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ay entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ex_perp) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ex_perp entries must be real numbers, not Bool"))
    !_has_bool_real_entry(Ey_perp) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ey_perp entries must be real numbers, not Bool"))
    U_T = Array{Complex{T}, 3}(U)
    Λ_T = Vector{T}(Λ)
    Ax_T = Matrix{T}(Ax)
    Ay_T = Matrix{T}(Ay)
    Ex_T = Matrix{T}(Ex_perp)
    Ey_T = Matrix{T}(Ey_perp)
    all(isfinite, U_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: U contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Λ entries must be non-negative in $T"))
    all(isfinite, Ax_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ax contains non-finite entries in $T"))
    all(isfinite, Ay_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ay contains non-finite entries in $T"))
    all(isfinite, Ex_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ex_perp contains non-finite entries in $T"))
    all(isfinite, Ey_T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: Ey_perp contains non-finite entries in $T"))
    return q_T, U_T, Λ_T, Ax_T, Ay_T, Ex_T, Ey_T
end

@doc raw"""
    CoadjointMaxwellState2D{T <: Union{Float32, Float64}}

Exact full-2D positive phase-space density operator on a rank-``R`` coadjoint orbit of
``\mathrm{U}(N_x N_y)`` coupled to 2D Coulomb-gauge electromagnetic fields
``(A_x, A_y, E_{\perp,x}, E_{\perp,y})`` over a [`CoadjointFourierBasis2D`](@ref) in
floating-point precision `T ∈ {Float32, Float64}`:

```math
\rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger , \qquad
\Lambda = \operatorname{diag}(\Lambda_1, \dots, \Lambda_R) \ge 0 , \qquad
\nabla \cdot A = \nabla \cdot E_\perp = 0 ,
```

with ``-\Delta \phi = q(n - \bar{n})``, ``E = -\nabla\phi + E_\perp``, and
``B_z = \partial_x A_y - \partial_y A_x``.

Fields:

  - `basis::CoadjointFourierBasis2D{T}` (`const`): 2D periodic Fourier spectral basis;
  - `q::T` (`const`): particle charge (finite and nonzero, default `-one(T)`);
  - `U::Array{Complex{T}, 3}`: `Nx × Ny × R` orbital tensor;
  - `Λ::Vector{T}`: length-`R` vector of non-negative orbital weights;
  - `Ax::Matrix{T}`, `Ay::Matrix{T}`: `Nx × Ny` Coulomb-gauge vector potential components;
  - `Ex_perp::Matrix{T}`, `Ey_perp::Matrix{T}`: `Nx × Ny` solenoidal transverse electric field
    components.

    CoadjointMaxwellState2D(basis, U, Λ, Ax, Ay, Ex_perp, Ey_perp; q = -one(T))

Direct constructor copying all mutable inputs into fresh typed arrays in `T` / `Complex{T}`.
Throws `DimensionMismatch` on shape mismatches and `ArgumentError` on non-1-based arrays,
`R ∉ 1:length(basis)`, zero, `Bool`, or non-finite `q`, `Bool`, negative, or non-finite `Λ`, or
`Bool` or non-finite entries in `U`, `Ax`, `Ay`, `Ex_perp`, or `Ey_perp`. It does not check or
enforce orbital orthonormality (``U_{\mathrm{mat}}^\dagger U_{\mathrm{mat}} = I_R``) or
Coulomb-gauge solenoidality (``\nabla \cdot A = \nabla \cdot E_\perp = 0``): supply orthonormal
columns when `Λ` is to hold the spectrum of `ρ`, and supply divergence-free fields or use the
kinetic constructor with `project_coulomb = true`.

    CoadjointMaxwellState2D(basis, f0, Ax_init, Ay_init, Ex_perp_init, Ey_perp_init;
        q = -one(T), rmax = length(basis), rtol = T(1e-10),
        rescale_mass = true, project_coulomb = true)

Construct a positive rank-`R` 2D2V coadjoint-orbit Vlasov–Maxwell state from `f0(x, y, vx, vy)`
and initial fields `Ax_init`, `Ay_init`, `Ex_perp_init`, `Ey_perp_init` (each either an
`AbstractMatrix{<:Real}` of size `(Nx, Ny)` or a callable `g(x, y)` sampled on
`(basis.x[i], basis.y[j])`). When `project_coulomb = true` (default), applies the orthogonal 2D
Leray projection onto ``\nabla \cdot A = \nabla \cdot E_\perp = 0`` before applying the exact
canonical velocity shift ``(v_x, v_y) = (p_x - q A_x, p_y - q A_y)`` during positive square-root
factorisation. Negative values of `f0` are clipped to zero; an identically zero or non-positive
`f0` yields rank `1` with `Λ = [zero(T)]` and a canonical unit orbital. Keeps
`R = min(rmax, r_tol)` modes with ``\Lambda_a \ge \mathrm{rtol} \cdot \Lambda_1`` (at least one
mode) and rescales `Λ` to preserve total projected mass when `rescale_mass && R < length(basis)`.

Unscaled operator intermediates (plain-`T` FFTs, SVDs, and orbital squares `abs2(U)`) follow the
plain-`T` boundary and can overflow or underflow near `floatmax(T)` or `floatmin(T)`.
"""
mutable struct CoadjointMaxwellState2D{T <: Union{Float32, Float64}}
    const basis::CoadjointFourierBasis2D{T}
    const q::T
    U::Array{Complex{T}, 3}
    Λ::Vector{T}
    Ax::Matrix{T}
    Ay::Matrix{T}
    Ex_perp::Matrix{T}
    Ey_perp::Matrix{T}

    function CoadjointMaxwellState2D(basis::CoadjointFourierBasis2D{T},
            U::AbstractArray{<:Number, 3}, Λ::AbstractVector{<:Real},
            Ax::AbstractMatrix{<:Real}, Ay::AbstractMatrix{<:Real},
            Ex_perp::AbstractMatrix{<:Real}, Ey_perp::AbstractMatrix{<:Real};
            q::Real = -one(T)) where {T <: Union{Float32, Float64}}
        q_T, U_T, Λ_T, Ax_T, Ay_T, Ex_T, Ey_T = _validate_maxwell_2d_state(
            basis, U, Λ, Ax, Ay, Ex_perp, Ey_perp, q)
        return new{T}(basis, q_T, U_T, Λ_T, Ax_T, Ay_T, Ex_T, Ey_T)
    end
end

Base.eltype(::Type{CoadjointMaxwellState2D{T}}) where {T} = T
Base.eltype(::CoadjointMaxwellState2D{T}) where {T} = T
Base.size(st::CoadjointMaxwellState2D) = size(st.U)
Base.size(st::CoadjointMaxwellState2D, dim::Integer) = size(st.U, dim)

function _check_maxwell_2d_shape(
        st::CoadjointMaxwellState2D, context::AbstractString)
    return _check_maxwell_2d_dims(
        st.basis, st.U, st.Λ, st.Ax, st.Ay, st.Ex_perp, st.Ey_perp, context, "st.")
end

function _init_maxwell_2d_field(basis::CoadjointFourierBasis2D{T},
        vals::AbstractMatrix{<:Real}, name::AbstractString) where {T <:
                                                                   Union{Float32, Float64}}
    Base.require_one_based_indexing(vals)
    size(vals) == (basis.Nx, basis.Ny) || throw(DimensionMismatch(
        "CoadjointMaxwellState2D: $name has size $(size(vals)), expected ($(basis.Nx), $(basis.Ny))"))
    !_has_bool_real_entry(vals) || throw(ArgumentError(
        "CoadjointMaxwellState2D: $name entries must be real numbers, not Bool"))
    out = Matrix{T}(vals)
    all(isfinite, out) || throw(ArgumentError(
        "CoadjointMaxwellState2D: $name contains non-finite entries in $T"))
    return out
end

function _init_maxwell_2d_field(basis::CoadjointFourierBasis2D{T},
        vals::AbstractArray, name::AbstractString) where {T <: Union{Float32, Float64}}
    ndims(vals) == 2 || throw(DimensionMismatch(
        "CoadjointMaxwellState2D: $name must be a 2D matrix of size ($(basis.Nx), $(basis.Ny)), " *
        "got $(ndims(vals))D array of size $(size(vals))"))
    throw(ArgumentError(
        "CoadjointMaxwellState2D: $name must have real entries, got $(typeof(vals))"))
end

function _init_maxwell_2d_field(basis::CoadjointFourierBasis2D{T},
        g, name::AbstractString) where {T <: Union{Float32, Float64}}
    applicable(g, basis.x[1], basis.y[1]) || throw(ArgumentError(
        "CoadjointMaxwellState2D: $name must be an AbstractMatrix{<:Real} or callable g(x, y), " *
        "got $(typeof(g))"))
    Nx, Ny = basis.Nx, basis.Ny
    out = Matrix{T}(undef, Nx, Ny)
    for j in 1:Ny
        yj = basis.y[j]
        for i in 1:Nx
            xi = basis.x[i]
            raw = g(xi, yj)
            !(raw isa Bool) || throw(ArgumentError(
                "CoadjointMaxwellState2D: $name returned Bool $raw at ($xi, $yj)"))
            v = convert(T, raw)
            isfinite(v) || throw(ArgumentError(
                "CoadjointMaxwellState2D: $name returned non-finite value $raw at ($xi, $yj)"))
            out[i, j] = v
        end
    end
    return out
end

function _leray_project_2d(basis::CoadjointFourierBasis2D{T},
        vx::Matrix{T}, vy::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    vhx = Matrix{Complex{T}}(vx)
    vhy = Matrix{Complex{T}}(vy)
    fft!(vhx)
    fft!(vhy)
    Pxx, Pxy, Pyy = basis.Pxx, basis.Pxy, basis.Pyy
    @inbounds for j in 1:Ny, i in 1:Nx

        ax = vhx[i, j]
        ay = vhy[i, j]
        vhx[i, j] = Pxx[i, j] * ax + Pxy[i, j] * ay
        vhy[i, j] = Pxy[i, j] * ax + Pyy[i, j] * ay
    end
    ifft!(vhx)
    ifft!(vhy)
    return real.(vhx), real.(vhy)
end

function _div_2d_max(basis::CoadjointFourierBasis2D{T},
        vx::Matrix{T}, vy::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    vhx = Matrix{Complex{T}}(vx)
    vhy = Matrix{Complex{T}}(vy)
    fft!(vhx)
    fft!(vhy)
    kx_d1, ky_d1 = basis.kx_d1, basis.ky_d1
    @inbounds for j in 1:Ny
        kyj = ky_d1[j]
        for i in 1:Nx
            s = kx_d1[i] * vhx[i, j] + kyj * vhy[i, j]
            vhx[i, j] = Complex{T}(-imag(s), real(s))
        end
    end
    ifft!(vhx)
    dmax = zero(T)
    @inbounds for x in vhx
        dmax = max(dmax, abs(real(x)))
    end
    return dmax
end

function _build_maxwell_positive_factor_2d(basis::CoadjointFourierBasis2D{T}, f0,
        q_T::T, Ax::Matrix{T}, Ay::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    N_tot = Nx * Ny
    x, y = basis.x, basis.y
    px_grid, py_grid = basis.vx, basis.vy

    # Exact index-based DFT phases matching FFTW convention on arbitrarily translated grids.
    cx = Matrix{Complex{T}}(undef, Nx, Nx)
    @inbounds for m in 1:Nx
        m0 = m - 1
        for i in 1:Nx
            r = mod(m0 * (i - 1), Nx)
            cx[i, m] = cispi(T(2 * r) / T(Nx))
        end
    end
    cy = Matrix{Complex{T}}(undef, Ny, Ny)
    @inbounds for n in 1:Ny
        n0 = n - 1
        for j in 1:Ny
            r = mod(n0 * (j - 1), Ny)
            cy[j, n] = cispi(T(2 * r) / T(Ny))
        end
    end

    sqrt_vol = (sqrt(basis.hx) * sqrt(basis.hy)) * (sqrt(basis.hvx) * sqrt(basis.hvy))
    A = zeros(Complex{T}, N_tot, N_tot)
    @inbounds for n in 1:Ny
        pyn = py_grid[n]
        for m in 1:Nx
            pxm = px_grid[m]
            col = m + (n - 1) * Nx
            for j in 1:Ny
                yj = y[j]
                cy_jn = cy[j, n]
                row_off = (j - 1) * Nx
                for i in 1:Nx
                    vx = pxm - q_T * Ax[i, j]
                    vy = pyn - q_T * Ay[i, j]
                    isfinite(vx) && isfinite(vy) || throw(ArgumentError(
                        "CoadjointMaxwellState2D: canonical velocity p - q * A overflowed in $T"))
                    f_raw = f0(x[i], yj, vx, vy)
                    !(f_raw isa Bool) || throw(ArgumentError(
                        "CoadjointMaxwellState2D: f0 must return a real number, got Bool $f_raw"))
                    fv = convert(T, f_raw)
                    isfinite(fv) || throw(ArgumentError(
                        "CoadjointMaxwellState2D: f0 returned non-finite value $f_raw " *
                        "at ($(x[i]), $yj, $vx, $vy)"))
                    if fv > zero(T)
                        A[row_off + i, col] = (sqrt_vol * sqrt(fv)) * (cx[i, m] * cy_jn)
                    end
                end
            end
        end
    end
    return A
end

function CoadjointMaxwellState2D(basis::CoadjointFourierBasis2D{T}, f0,
        Ax_init, Ay_init, Ex_perp_init, Ey_perp_init;
        q::Real = -one(T), rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true,
        project_coulomb::Bool = true) where {T <: Union{Float32, Float64}}
    N_tot = length(basis)
    !(rmax isa Bool) && 1 <= rmax <= N_tot || throw(ArgumentError(
        "CoadjointMaxwellState2D: rmax = $rmax must be an integer in 1:$N_tot"))
    !(rtol isa Bool) || throw(ArgumentError(
        "CoadjointMaxwellState2D: rtol must be a real number, got Bool $rtol"))
    rtol_T = convert(T, rtol)
    isfinite(rtol_T) && rtol_T >= zero(T) || throw(ArgumentError(
        "CoadjointMaxwellState2D: rtol must be finite and ≥ 0 in $T, got $rtol"))
    q_T = _validate_charge_2d(T, q, "CoadjointMaxwellState2D")

    Ax = _init_maxwell_2d_field(basis, Ax_init, "Ax_init")
    Ay = _init_maxwell_2d_field(basis, Ay_init, "Ay_init")
    Ex_perp = _init_maxwell_2d_field(basis, Ex_perp_init, "Ex_perp_init")
    Ey_perp = _init_maxwell_2d_field(basis, Ey_perp_init, "Ey_perp_init")

    if project_coulomb
        Ax, Ay = _leray_project_2d(basis, Ax, Ay)
        Ex_perp, Ey_perp = _leray_project_2d(basis, Ex_perp, Ey_perp)
        (all(isfinite, Ax) && all(isfinite, Ay) &&
         all(isfinite, Ex_perp) && all(isfinite, Ey_perp)) ||
            throw(ArgumentError(
                "CoadjointMaxwellState2D: Coulomb-gauge Leray projection produced non-finite entries in $T"))
    end

    A = _build_maxwell_positive_factor_2d(basis, f0, q_T, Ax, Ay)
    F = svd!(A)
    Λ_all = Vector{T}(F.S .^ 2)

    if iszero(Λ_all[1])
        return CoadjointMaxwellState2D(
            basis, _canonical_unit_orbital_2d(basis), zeros(T, 1),
            Ax, Ay, Ex_perp, Ey_perp; q = q_T)
    end

    thresh = rtol_T * Λ_all[1]
    r_tol = max(1, count(>=(thresh), Λ_all))
    R = min(Int(rmax), r_tol)
    U_sel = reshape(Matrix{Complex{T}}(F.U[:, 1:R]), basis.Nx, basis.Ny, R)
    Λ_sel = Vector{T}(Λ_all[1:R])
    if rescale_mass && R < N_tot
        Λ_sel .*= sum(Λ_all) / sum(Λ_sel)
    end
    return CoadjointMaxwellState2D(basis, U_sel, Λ_sel, Ax, Ay, Ex_perp, Ey_perp; q = q_T)
end

# Exact overflow/underflow-safe phase -(w * τ * energy) / hbar via IEEE 754 exponent arithmetic.
@noinline function _exact_phase_2d(
        w::T, τ::T, energy::T, hbar::T) where {T <: Union{Float32, Float64}}
    (isfinite(w) && isfinite(τ) && isfinite(energy) && isfinite(hbar)) || return T(NaN)
    (iszero(w) || iszero(τ) || iszero(energy)) && return zero(T)
    m_w, e_w = frexp(w)
    m_t, e_t = frexp(τ)
    m_e, e_e = frexp(energy)
    m_h, e_h = frexp(hbar)
    return ldexp(-(((m_w * m_t) * m_e) / m_h), e_w + e_t + e_e - e_h)
end

@noinline function _exact_potential_phase_2d(
        w::T, τ::T, q::T, ϕ::T, hbar::T) where {T <: Union{Float32, Float64}}
    (isfinite(w) && isfinite(τ) && isfinite(q) && isfinite(ϕ) && isfinite(hbar)) ||
        return T(NaN)
    (iszero(w) || iszero(τ) || iszero(q) || iszero(ϕ)) && return zero(T)
    m_w, e_w = frexp(w)
    m_t, e_t = frexp(τ)
    m_q, e_q = frexp(q)
    m_p, e_p = frexp(ϕ)
    m_h, e_h = frexp(hbar)
    return ldexp(-((((m_w * m_t) * m_q) * m_p) / m_h), e_w + e_t + e_q + e_p - e_h)
end

@inline function _peierls_gauge_phase_2d(
        q::T, Λ_val::T, hbar::T) where {T <: Union{Float32, Float64}}
    iszero(Λ_val) && return zero(T)
    s = q / hbar
    θ = (isfinite(s) && abs(s) >= floatmin(T)) ? s * Λ_val :
        _exact_phase_2d(one(T), -q, Λ_val, hbar)
    if !isfinite(θ)
        θ = _exact_phase_2d(one(T), -q, Λ_val, hbar)
    end
    return θ
end

@noinline function _exact_mul3(a::T, b::T, c::T) where {T <: Union{Float32, Float64}}
    (isfinite(a) && isfinite(b) && isfinite(c)) || return T(NaN)
    (iszero(a) || iszero(b) || iszero(c)) && return zero(T)
    ma, ea = frexp(a)
    mb, eb = frexp(b)
    mc, ec = frexp(c)
    return ldexp((ma * mb) * mc, ea + eb + ec)
end

@noinline function _exact_half_mul3(a::T, b::T, c::T) where {T <: Union{Float32, Float64}}
    (isfinite(a) && isfinite(b) && isfinite(c)) || return T(NaN)
    (iszero(a) || iszero(b) || iszero(c)) && return zero(T)
    ma, ea = frexp(a)
    mb, eb = frexp(b)
    mc, ec = frexp(c)
    return ldexp((ma * mb) * mc, ea + eb + ec - 1)
end

@inline function _scaled_mul_complex(
        q::T, g::T, z::Complex{T}) where {T <: Union{Float32, Float64}}
    qg = q * g
    if isfinite(qg) && abs(qg) >= floatmin(T)
        res = qg * z
        isfinite(res) && return res
    end
    return Complex{T}(_exact_mul3(q, g, real(z)), _exact_mul3(q, g, imag(z)))
end

@noinline function _exact_j0_scale(
        q::T, s::T, L::T, h::T) where {T <: Union{Float32, Float64}}
    (isfinite(q) && isfinite(s) && isfinite(L) && isfinite(h)) || return T(NaN)
    (iszero(q) || iszero(s)) && return zero(T)
    mq, eq = frexp(q)
    ms, es = frexp(s)
    mL, eL = frexp(L)
    mh, eh = frexp(h)
    return ldexp((mq * ms) / (mL * mh), eq + es - eL - eh)
end

@noinline function _exact_mul_div(
        q::T, x::T, k::T) where {T <: Union{Float32, Float64}}
    (isfinite(q) && isfinite(x) && isfinite(k)) || return T(NaN)
    (iszero(q) || iszero(x)) && return zero(T)
    mq, eq = frexp(q)
    mx, ex = frexp(x)
    mk, ek = frexp(k)
    return ldexp((mq * mx) / mk, eq + ex - ek)
end

@inline function _scaled_im_q_div_k(
        q::T, k::T, dn::Complex{T}) where {T <: Union{Float32, Float64}}
    qk = q / k
    if isfinite(qk) && abs(qk) >= floatmin(T)
        re = -qk * imag(dn)
        im_v = qk * real(dn)
        if isfinite(re) && isfinite(im_v)
            return Complex{T}(re, im_v)
        end
    end
    return Complex{T}(-_exact_mul_div(q, imag(dn), k), _exact_mul_div(q, real(dn), k))
end

function _peierls_decompose_x_2d(basis::CoadjointFourierBasis2D{T}, q::T,
        Ax::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    Ax_hat_x = Matrix{Complex{T}}(Ax)
    fft!(Ax_hat_x, 1)
    Ax_bar = Vector{T}(undef, Ny)
    invNx = inv(T(Nx))
    kx_d1 = basis.kx_d1
    @inbounds for j in 1:Ny
        Ax_bar[j] = real(Ax_hat_x[1, j]) * invNx
        Ax_hat_x[1, j] = zero(Complex{T})
        for i in 2:Nx
            ki = kx_d1[i]
            if iszero(ki)
                Ax_hat_x[i, j] = zero(Complex{T})
            else
                val = Ax_hat_x[i, j]
                # val / (im * ki) = (imag(val) - im * real(val)) / ki
                Ax_hat_x[i, j] = Complex{T}(imag(val) / ki, -real(val) / ki)
            end
        end
    end
    ifft!(Ax_hat_x, 1)
    hbar = basis.hbar
    @inbounds for j in 1:Ny, i in 1:Nx

        Ax_hat_x[i, j] = cis(_peierls_gauge_phase_2d(q, real(Ax_hat_x[i, j]), hbar))
    end
    return Ax_bar, Ax_hat_x
end

function _peierls_decompose_y_2d(basis::CoadjointFourierBasis2D{T}, q::T,
        Ay::Matrix{T}) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    Ay_hat_y = Matrix{Complex{T}}(Ay)
    fft!(Ay_hat_y, 2)
    Ay_bar = Vector{T}(undef, Nx)
    invNy = inv(T(Ny))
    ky_d1 = basis.ky_d1
    @inbounds for i in 1:Nx
        Ay_bar[i] = real(Ay_hat_y[i, 1]) * invNy
        Ay_hat_y[i, 1] = zero(Complex{T})
        for j in 2:Ny
            kj = ky_d1[j]
            if iszero(kj)
                Ay_hat_y[i, j] = zero(Complex{T})
            else
                val = Ay_hat_y[i, j]
                Ay_hat_y[i, j] = Complex{T}(imag(val) / kj, -real(val) / kj)
            end
        end
    end
    ifft!(Ay_hat_y, 2)
    hbar = basis.hbar
    @inbounds for j in 1:Ny, i in 1:Nx

        Ay_hat_y[i, j] = cis(_peierls_gauge_phase_2d(q, real(Ay_hat_y[i, j]), hbar))
    end
    return Ay_bar, Ay_hat_y
end

function _maxwell_2d_density_poisson(st::CoadjointMaxwellState2D{T}) where {T <:
                                                                            Union{Float32,
        Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    Nx, Ny, R = size(U)
    inv_hxhy = inv(basis.hx * basis.hy)

    n = Matrix{T}(undef, Nx, Ny)
    n_c = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[i, j, a])
        end
        nij = s * inv_hxhy
        n[i, j] = nij
        n_c[i, j] = Complex{T}(nij)
    end
    fft!(n_c)
    ϕ_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        ph = _scaled_mul_complex(q, basis.G_hat[i, j], n_c[i, j])
        ϕ_hat[i, j] = ph
        n_c[i, j] = ph
    end
    ifft!(n_c)
    ϕ = real.(n_c)
    return n, ϕ, ϕ_hat
end

@doc raw"""
    coadjoint_maxwell_fields(st::CoadjointMaxwellState2D{T})

Evaluate the 2D2V Coulomb-gauge electromagnetic fields and spatial density of `st` in precision
`T`, returning `(; n, ϕ, Ex, Ey, Bz, Ax, Ay, Ex_perp, Ey_perp)` where every field is a fresh
`Matrix{T}` of size `(Nx, Ny)`:

  - `n`: spatial density ``n(x_i, y_j) = (h_x h_y)^{-1} \sum_a \Lambda_a |U_{i,j,a}|^2``;
  - `ϕ`: zero-mean 2D periodic Poisson potential solving ``-\Delta \phi = q(n - \bar{n})``;
  - `Ex`, `Ey`: total electric field ``E = -\nabla \phi + E_\perp`` (using `basis.kx_d1`,
    `basis.ky_d1`);
  - `Bz`: scalar magnetic field ``B_z = \partial_x A_y - \partial_y A_x`` (using `basis.kx_d1`,
    `basis.ky_d1`);
  - `Ax`, `Ay`, `Ex_perp`, `Ey_perp`: independent copies of the state's Coulomb-gauge fields.

Throws `DimensionMismatch` or `ArgumentError` if any mutable field of `st` has been rebound to an
incompatible shape. Unscaled plain-`T` FFTs, density sums, and derivative products can overflow or
underflow near `floatmax(T)` or `floatmin(T)`.
"""
function coadjoint_maxwell_fields(
        st::CoadjointMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_2d_shape(st, "coadjoint_maxwell_fields")
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    n, ϕ, ϕ_hat = _maxwell_2d_density_poisson(st)

    Ex_l_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    Ey_l_hat = Matrix{Complex{T}}(undef, Nx, Ny)
    kx_d1, ky_d1 = basis.kx_d1, basis.ky_d1
    @inbounds for j in 1:Ny
        kyj = ky_d1[j]
        for i in 1:Nx
            ph = ϕ_hat[i, j]
            # -im * k * ph = (k * imag(ph), -k * real(ph))
            kxi = kx_d1[i]
            Ex_l_hat[i, j] = Complex{T}(kxi * imag(ph), -kxi * real(ph))
            Ey_l_hat[i, j] = Complex{T}(kyj * imag(ph), -kyj * real(ph))
        end
    end
    ifft!(Ex_l_hat)
    ifft!(Ey_l_hat)
    Ex = Matrix{T}(undef, Nx, Ny)
    Ey = Matrix{T}(undef, Nx, Ny)
    @inbounds for j in 1:Ny, i in 1:Nx

        Ex[i, j] = real(Ex_l_hat[i, j]) + st.Ex_perp[i, j]
        Ey[i, j] = real(Ey_l_hat[i, j]) + st.Ey_perp[i, j]
    end

    Ahx = Matrix{Complex{T}}(st.Ax)
    Ahy = Matrix{Complex{T}}(st.Ay)
    fft!(Ahx)
    fft!(Ahy)
    @inbounds for j in 1:Ny
        kyj = ky_d1[j]
        for i in 1:Nx
            s = kx_d1[i] * Ahy[i, j] - kyj * Ahx[i, j]
            Ahx[i, j] = Complex{T}(-imag(s), real(s))
        end
    end
    ifft!(Ahx)
    Bz = real.(Ahx)

    return (; n, ϕ, Ex, Ey, Bz, Ax = copy(st.Ax), Ay = copy(st.Ay),
        Ex_perp = copy(st.Ex_perp), Ey_perp = copy(st.Ey_perp))
end

@doc raw"""
    coadjoint_maxwell_invariants(st::CoadjointMaxwellState2D{T})

Compute the exact 2D2V operator and electromagnetic invariants of `st` in precision `T`, returning
a `NamedTuple` with fields `mass`, `energy_kinetic_x`, `energy_kinetic_y`, `energy_E_long`,
`energy_E_perp`, `energy_B`, `energy`, `purity_casimir`, `cubic_casimir`, `gauss_error`,
`div_A_error`, `div_E_perp_error`, and `max_orthonormality_error`, each of type `T`:

  - exact Peierls gauge-covariant kinetic energies `energy_kinetic_x`, `energy_kinetic_y`;
  - exact 2D periodic Poisson electrostatic energy
    `energy_E_long = T(0.5) * q * hx * hy * dot(n, ϕ)` and transverse electric energy
    `energy_E_perp = T(0.5) * hx * hy * (sum(abs2, Ex_perp) + sum(abs2, Ey_perp))`;
  - Nyquist-consistent magnetic energy
    ``E_B = \frac{h_x h_y}{2 N_x N_y} \sum_{i,j} k_{i,j}^2 (|\hat{A}_{x,i,j}|^2 + |\hat{A}_{y,i,j}|^2)``
    using the full `basis.k2`, matching the exact quadratic form conserved by the electromagnetic
    rotation substep;
  - exact additivity `energy == energy_kinetic_x + energy_kinetic_y + energy_E_long + energy_E_perp + energy_B`;
  - scaled `purity_casimir = Tr((G_ov Λ)^2) / (8π^2 ħ^2)` and
    `cubic_casimir = Tr((G_ov Λ)^3) / (48π^4 ħ^4)` via `frexp`/`ldexp`;
  - discrete Gauss residual `gauss_error = max|-Δ ϕ - q (n - n_bar)|`, Coulomb-gauge divergence
    residuals `div_A_error`, `div_E_perp_error`, and orbital overlap residual
    `max_orthonormality_error = max_{a,b} |(U_mat' * U_mat - I_R)[a, b]|`.

Throws `DimensionMismatch` or `ArgumentError` if any mutable field of `st` has been rebound to an
incompatible shape. Unscaled plain-`T` FFTs, density sums, and field squares can overflow or
underflow near `floatmax(T)` or `floatmin(T)`.
"""
function coadjoint_maxwell_invariants(
        st::CoadjointMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_2d_shape(st, "coadjoint_maxwell_invariants")
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    Nx, Ny, R = size(U)
    hxy = basis.hx * basis.hy
    invN = inv(T(Nx) * T(Ny))

    n, ϕ, ϕ_hat = _maxwell_2d_density_poisson(st)
    @inbounds for j in 1:Ny, i in 1:Nx

        ϕ_hat[i, j] = basis.k2[i, j] * ϕ_hat[i, j]
    end
    ifft!(ϕ_hat)

    mass = hxy * sum(n)
    n_bar = (mass / basis.Lx) / basis.Ly

    gauss_error = zero(T)
    @inbounds for j in 1:Ny, i in 1:Nx

        gauss_error = max(gauss_error, abs(real(ϕ_hat[i, j]) - q * (n[i, j] - n_bar)))
    end

    # Exact Peierls gauge-covariant kinetic energies along x and y
    Ax_bar, Gx = _peierls_decompose_x_2d(basis, q, st.Ax)
    Ay_bar, Gy = _peierls_decompose_y_2d(basis, q, st.Ay)
    invNx = inv(T(Nx))
    invNy = inv(T(Ny))
    energy_kinetic_x = zero(T)
    energy_kinetic_y = zero(T)
    Ux_tilde = Matrix{Complex{T}}(undef, Nx, Ny)
    Uy_tilde = Matrix{Complex{T}}(undef, Nx, Ny)
    plan_fx = plan_fft!(Ux_tilde, 1)
    plan_fy = plan_fft!(Uy_tilde, 2)
    vx_grid, vy_grid = basis.vx, basis.vy
    for a in 1:R
        la = Λ[a]
        iszero(la) && continue
        @inbounds for j in 1:Ny, i in 1:Nx

            u_ija = U[i, j, a]
            Ux_tilde[i, j] = conj(Gx[i, j]) * u_ija
            Uy_tilde[i, j] = conj(Gy[i, j]) * u_ija
        end
        mul!(Ux_tilde, plan_fx, Ux_tilde)
        mul!(Uy_tilde, plan_fy, Uy_tilde)
        wx = (T(0.5) * la) * invNx
        wy = (T(0.5) * la) * invNy
        @inbounds for j in 1:Ny
            qAxb = q * Ax_bar[j]
            vyj = vy_grid[j]
            for i in 1:Nx
                vx = vx_grid[i] - qAxb
                vy = vyj - q * Ay_bar[i]
                energy_kinetic_x += wx * (vx * vx) * abs2(Ux_tilde[i, j])
                energy_kinetic_y += wy * (vy * vy) * abs2(Uy_tilde[i, j])
            end
        end
    end

    # Field energies (energy_B includes Nyquist modes via full basis.k2)
    dnϕ = dot(n, ϕ)
    q_hxy = T(0.5) * (q * hxy)
    el = (isfinite(q_hxy) && abs(q_hxy) >= floatmin(T)) ? q_hxy * dnϕ :
         _exact_half_mul3(q, hxy, dnϕ)
    energy_E_long = isfinite(el) ? el : _exact_half_mul3(q, hxy, dnϕ)
    energy_E_perp = T(0.5) * hxy * (sum(abs2, st.Ex_perp) + sum(abs2, st.Ey_perp))
    Ahx = Matrix{Complex{T}}(st.Ax)
    Ahy = Matrix{Complex{T}}(st.Ay)
    fft!(Ahx)
    fft!(Ahy)
    eb_sum = zero(T)
    k2 = basis.k2
    @inbounds for j in 1:Ny, i in 1:Nx

        eb_sum += k2[i, j] * (abs2(Ahx[i, j]) + abs2(Ahy[i, j]))
    end
    energy_B = (T(0.5) * (hxy * invN)) * eb_sum
    energy = energy_kinetic_x + energy_kinetic_y + energy_E_long + energy_E_perp + energy_B

    U_mat = reshape(U, Nx * Ny, R)
    G_ov = Matrix{Complex{T}}(adjoint(U_mat) * U_mat)
    purity_casimir, cubic_casimir = _casimirs_2d(G_ov, Λ, basis.hbar)
    max_orthonormality_error = _max_gram_error(G_ov)
    div_A_error = _div_2d_max(basis, st.Ax, st.Ay)
    div_E_perp_error = _div_2d_max(basis, st.Ex_perp, st.Ey_perp)

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_E_long, energy_E_perp,
        energy_B, energy, purity_casimir, cubic_casimir, gauss_error, div_A_error,
        div_E_perp_error, max_orthonormality_error)
end

struct _MaxwellFourier2DWorkspaceData{
    T <: Union{Float32, Float64}, PFX, PBX, PFY, PBY, PF2, PB2, PFX2, PBX2, PFY2, PBY2
}
    U_tmp::Array{Complex{T}, 3}
    n0::Matrix{T}
    Ax_bar::Vector{T}
    Ay_bar::Vector{T}
    Jx0::Vector{T}
    Jy0::Vector{T}
    G_phase::Matrix{Complex{T}}
    buf1::Matrix{Complex{T}}
    buf2::Matrix{Complex{T}}
    buf3::Matrix{Complex{T}}
    buf4::Matrix{Complex{T}}
    hat1::Matrix{Complex{T}}
    hat2::Matrix{Complex{T}}
    hat3::Matrix{Complex{T}}
    hat4::Matrix{Complex{T}}
    U_backup::Array{Complex{T}, 3}
    Ax_backup::Matrix{T}
    Ay_backup::Matrix{T}
    Ex_perp_backup::Matrix{T}
    Ey_perp_backup::Matrix{T}
    plan_fx_U::PFX
    plan_bx_U::PBX
    plan_fy_U::PFY
    plan_by_U::PBY
    plan_f2::PF2
    plan_b2::PB2
    plan_fx_2d::PFX2
    plan_bx_2d::PBX2
    plan_fy_2d::PFY2
    plan_by_2d::PBY2
end

function _build_maxwell_2d_workspace_data(
        basis::CoadjointFourierBasis2D{T}, R::Int) where {T <: Union{Float32, Float64}}
    Nx, Ny = basis.Nx, basis.Ny
    U_tmp = zeros(Complex{T}, Nx, Ny, R)
    n0 = Matrix{T}(undef, Nx, Ny)
    Ax_bar = Vector{T}(undef, Ny)
    Ay_bar = Vector{T}(undef, Nx)
    Jx0 = Vector{T}(undef, Ny)
    Jy0 = Vector{T}(undef, Nx)
    G_phase = zeros(Complex{T}, Nx, Ny)
    buf1 = zeros(Complex{T}, Nx, Ny)
    buf2 = zeros(Complex{T}, Nx, Ny)
    buf3 = zeros(Complex{T}, Nx, Ny)
    buf4 = zeros(Complex{T}, Nx, Ny)
    hat1 = zeros(Complex{T}, Nx, Ny)
    hat2 = zeros(Complex{T}, Nx, Ny)
    hat3 = zeros(Complex{T}, Nx, Ny)
    hat4 = zeros(Complex{T}, Nx, Ny)
    U_backup = Array{Complex{T}, 3}(undef, Nx, Ny, R)
    Ax_backup = Matrix{T}(undef, Nx, Ny)
    Ay_backup = Matrix{T}(undef, Nx, Ny)
    Ex_perp_backup = Matrix{T}(undef, Nx, Ny)
    Ey_perp_backup = Matrix{T}(undef, Nx, Ny)

    plan_fx_U = plan_fft!(U_tmp, 1)
    plan_bx_U = plan_ifft!(U_tmp, 1)
    plan_fy_U = plan_fft!(U_tmp, 2)
    plan_by_U = plan_ifft!(U_tmp, 2)
    plan_f2 = plan_fft(buf1)
    plan_b2 = plan_ifft(hat1)
    plan_fx_2d = plan_fft(buf1, 1)
    plan_bx_2d = plan_ifft(hat1, 1)
    plan_fy_2d = plan_fft(buf1, 2)
    plan_by_2d = plan_ifft(hat1, 2)

    return _MaxwellFourier2DWorkspaceData(
        U_tmp, n0, Ax_bar, Ay_bar, Jx0, Jy0, G_phase,
        buf1, buf2, buf3, buf4, hat1, hat2, hat3, hat4,
        U_backup, Ax_backup, Ay_backup, Ex_perp_backup, Ey_perp_backup,
        plan_fx_U, plan_bx_U, plan_fy_U, plan_by_U,
        plan_f2, plan_b2, plan_fx_2d, plan_bx_2d, plan_fy_2d, plan_by_2d)
end

function CoadjointMaxwellWorkspace(
        st::CoadjointMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    _check_maxwell_2d_shape(st, "CoadjointMaxwellWorkspace")
    R = size(st.U, 3)
    data = _build_maxwell_2d_workspace_data(st.basis, R)
    return CoadjointMaxwellWorkspace(st.basis, st.q, R, data)
end

function _check_maxwell_workspace_2d(st::CoadjointMaxwellState2D{TS},
        ws::CoadjointMaxwellWorkspace{TW},
        context::AbstractString = "coadjoint_maxwell_step!") where {TS, TW}
    _check_maxwell_2d_shape(st, context)
    if !(ws.basis isa CoadjointFourierBasis2D) ||
       !(ws.data isa _MaxwellFourier2DWorkspaceData)
        throw(ArgumentError(
            "$context: workspace basis kind ($(nameof(typeof(ws.basis)))) does not match " *
            "state basis kind (CoadjointFourierBasis2D)"))
    end
    TS === TW || throw(ArgumentError(
        "$context: workspace element type $TW does not match state element type $TS"))
    (ws.basis.Nx == st.basis.Nx && ws.basis.Ny == st.basis.Ny) || throw(ArgumentError(
        "$context: workspace grid size ($(ws.basis.Nx), $(ws.basis.Ny)) does not match " *
        "state grid size ($(st.basis.Nx), $(st.basis.Ny))"))
    ws.basis.x_domain == st.basis.x_domain || throw(ArgumentError(
        "$context: workspace x_domain $(ws.basis.x_domain) does not match " *
        "state x_domain $(st.basis.x_domain)"))
    ws.basis.y_domain == st.basis.y_domain || throw(ArgumentError(
        "$context: workspace y_domain $(ws.basis.y_domain) does not match " *
        "state y_domain $(st.basis.y_domain)"))
    ws.basis.hbar == st.basis.hbar || throw(ArgumentError(
        "$context: workspace hbar $(ws.basis.hbar) does not match " *
        "state hbar $(st.basis.hbar)"))
    ws.q == st.q || throw(ArgumentError(
        "$context: workspace charge q = $(ws.q) does not match state charge q = $(st.q)"))
    R = size(st.U, 3)
    ws.n_cols == R || throw(ArgumentError(
        "$context: workspace rank $(ws.n_cols) does not match state rank $R"))
    return nothing
end

function _check_maxwell_2d_state_finite(
        st::CoadjointMaxwellState2D{T}, context::AbstractString) where {T}
    all(isfinite, st.U) || throw(ArgumentError(
        "$context: st.U contains non-finite entries"))
    all(isfinite, st.Λ) || throw(ArgumentError(
        "$context: st.Λ contains non-finite entries"))
    all(>=(zero(T)), st.Λ) || throw(ArgumentError(
        "$context: st.Λ entries must be non-negative"))
    all(isfinite, st.Ax) || throw(ArgumentError(
        "$context: st.Ax contains non-finite entries"))
    all(isfinite, st.Ay) || throw(ArgumentError(
        "$context: st.Ay contains non-finite entries"))
    all(isfinite, st.Ex_perp) || throw(ArgumentError(
        "$context: st.Ex_perp contains non-finite entries"))
    all(isfinite, st.Ey_perp) || throw(ArgumentError(
        "$context: st.Ey_perp contains non-finite entries"))
    return nothing
end

function _maxwell_2d_plasma_freq2(
        st::CoadjointMaxwellState2D{T}) where {T <: Union{Float32, Float64}}
    mass_Λ = zero(T)
    @inbounds for lc in st.Λ
        mass_Λ += lc
    end
    iszero(mass_Λ) && return zero(T)
    isfinite(mass_Λ) || _throw_maxwell_overflow("2D plasma frequency squared", T)
    m_q, e_q = frexp(abs(st.q))
    m_m, e_m = frexp(mass_Λ)
    m_lx, e_lx = frexp(st.basis.Lx)
    m_ly, e_ly = frexp(st.basis.Ly)
    ωp2 = ldexp(((m_q * m_q) * m_m) / (m_lx * m_ly), 2 * e_q + e_m - e_lx - e_ly)
    isfinite(ωp2) || _throw_maxwell_overflow("2D plasma frequency squared", T)
    return ωp2
end

# Exact 2D electromagnetic + diamagnetic plasma rotation Φ_EM(τ) using full basis.k2.
function _maxwell_2d_step_EM!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    Nx, Ny = basis.Nx, basis.Ny
    Ax, Ay = st.Ax, st.Ay
    Ex_perp, Ey_perp = st.Ex_perp, st.Ey_perp
    buf1, buf2, buf3, buf4 = data.buf1, data.buf2, data.buf3, data.buf4
    hat1, hat2, hat3, hat4 = data.hat1, data.hat2, data.hat3, data.hat4

    @inbounds for j in 1:Ny, i in 1:Nx

        buf1[i, j] = Complex{T}(Ax[i, j])
        buf2[i, j] = Complex{T}(Ay[i, j])
        buf3[i, j] = Complex{T}(Ex_perp[i, j])
        buf4[i, j] = Complex{T}(Ey_perp[i, j])
    end
    mul!(hat1, data.plan_f2, buf1)
    mul!(hat2, data.plan_f2, buf2)
    mul!(hat3, data.plan_f2, buf3)
    mul!(hat4, data.plan_f2, buf4)

    ωp2_use = diamagnetic ? ωp2 : zero(T)
    ωp_use = sqrt(ωp2_use)
    k2 = basis.k2
    @inbounds for j in 1:Ny, i in 1:Nx

        k2_ij = k2[i, j]
        ω2 = k2_ij + ωp2_use
        ax0 = hat1[i, j]
        ay0 = hat2[i, j]
        ex0 = hat3[i, j]
        ey0 = hat4[i, j]
        if iszero(ω2)
            hat1[i, j] = ax0 - τ_sub * ex0
            hat2[i, j] = ay0 - τ_sub * ey0
        else
            ω = isfinite(ω2) ? sqrt(ω2) : hypot(sqrt(k2_ij), ωp_use)
            θ = ω * τ_sub
            isfinite(θ) || _throw_maxwell_phase_overflow("2D EM", T)
            s, c = sincos(θ)
            s_div_ω = s / ω
            ω_s = ω * s
            hat1[i, j] = c * ax0 - s_div_ω * ex0
            hat3[i, j] = ω_s * ax0 + c * ex0
            hat2[i, j] = c * ay0 - s_div_ω * ey0
            hat4[i, j] = ω_s * ay0 + c * ey0
        end
    end

    mul!(buf1, data.plan_b2, hat1)
    mul!(buf2, data.plan_b2, hat2)
    mul!(buf3, data.plan_b2, hat3)
    mul!(buf4, data.plan_b2, hat4)
    @inbounds for j in 1:Ny, i in 1:Nx

        ax_new = real(buf1[i, j])
        ay_new = real(buf2[i, j])
        ex_new = real(buf3[i, j])
        ey_new = real(buf4[i, j])
        (isfinite(ax_new) && isfinite(ay_new) && isfinite(ex_new) && isfinite(ey_new)) ||
            _throw_maxwell_overflow("2D EM update", T)
        Ax[i, j] = ax_new
        Ay[i, j] = ay_new
        Ex_perp[i, j] = ex_new
        Ey_perp[i, j] = ey_new
    end
    return nothing
end

# Exact 2D electrostatic potential kick Φ_phi(τ).
function _maxwell_2d_step_phi!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    q = st.q
    hbar = basis.hbar
    Nx, Ny, R = size(U)
    inv_hxhy = inv(basis.hx * basis.hy)

    buf1 = data.buf1
    hat1 = data.hat1
    hat2 = data.hat2
    G_phase = data.G_phase
    @inbounds for j in 1:Ny, i in 1:Nx

        s = zero(T)
        for a in 1:R
            s += Λ[a] * abs2(U[i, j, a])
        end
        buf1[i, j] = Complex{T}(s * inv_hxhy)
    end
    mul!(hat1, data.plan_f2, buf1)
    G_hat = basis.G_hat
    @inbounds for j in 1:Ny, i in 1:Nx

        hat2[i, j] = _scaled_mul_complex(q, G_hat[i, j], hat1[i, j])
    end
    mul!(buf1, data.plan_b2, hat2)

    prod_tq = τ_sub * q
    s_scale = prod_tq / hbar
    fast_scale = isfinite(prod_tq) && isfinite(s_scale) &&
                 (iszero(τ_sub) ||
                  (abs(prod_tq) >= floatmin(T) && abs(s_scale) >= floatmin(T)))

    @inbounds for j in 1:Ny, i in 1:Nx

        ϕij = real(buf1[i, j])
        isfinite(ϕij) || _throw_maxwell_phase_overflow("2D Fourier potential kick", T)
        if iszero(ϕij)
            G_phase[i, j] = one(Complex{T})
        else
            θ = fast_scale ? -(s_scale * ϕij) :
                _exact_potential_phase_2d(one(T), τ_sub, q, ϕij, hbar)
            if !isfinite(θ)
                θ = _exact_potential_phase_2d(one(T), τ_sub, q, ϕij, hbar)
            end
            isfinite(θ) || _throw_maxwell_phase_overflow("2D Fourier potential kick", T)
            G_phase[i, j] = cis(θ)
        end
    end
    @inbounds for a in 1:R, j in 1:Ny, i in 1:Nx
        U[i, j, a] *= G_phase[i, j]
    end
    return nothing
end

# Exact 1D Peierls gauge-covariant x-kinetic flow + Leray-projected exact continuity current Φ_x(τ).
function _maxwell_2d_step_x!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    Ax = st.Ax
    Ex_perp = st.Ex_perp
    Ey_perp = st.Ey_perp
    q = st.q
    hbar = basis.hbar
    Nx, Ny, R = size(U)
    inv_hxhy = inv(basis.hx * basis.hy)
    invNx = inv(T(Nx))

    U_tmp = data.U_tmp
    n0 = data.n0
    Ax_bar = data.Ax_bar
    Jx0 = data.Jx0
    G_phase = data.G_phase
    buf1, buf2, buf3 = data.buf1, data.buf2, data.buf3
    hat1, hat2, hat3 = data.hat1, data.hat2, data.hat3

    # 1. Peierls gauge decomposition along x: Ax(x, y) = Ax_bar(y) + ∂_x Λ_x(x, y)
    @inbounds for j in 1:Ny, i in 1:Nx

        buf1[i, j] = Complex{T}(Ax[i, j])
    end
    mul!(hat1, data.plan_fx_2d, buf1)
    kx_d1 = basis.kx_d1
    @inbounds for j in 1:Ny
        Ax_bar[j] = real(hat1[1, j]) * invNx
        hat2[1, j] = zero(Complex{T})
        for i in 2:Nx
            ki = kx_d1[i]
            if iszero(ki)
                hat2[i, j] = zero(Complex{T})
            else
                val = hat1[i, j]
                hat2[i, j] = Complex{T}(imag(val) / ki, -real(val) / ki)
            end
        end
    end
    mul!(buf2, data.plan_bx_2d, hat2)
    @inbounds for j in 1:Ny, i in 1:Nx

        λx = real(buf2[i, j])
        θ_g = _peierls_gauge_phase_2d(q, λx, hbar)
        isfinite(θ_g) || _throw_maxwell_phase_overflow("2D Peierls gauge x", T)
        G_phase[i, j] = cis(θ_g)
    end

    # 2. Pre-step density n0 and gauge-transformed orbitals U_tmp = conj(Gx) * U
    @inbounds for j in 1:Ny, i in 1:Nx

        g_conj = conj(G_phase[i, j])
        s = zero(T)
        for a in 1:R
            u = U[i, j, a]
            s += Λ[a] * abs2(u)
            U_tmp[i, j, a] = g_conj * u
        end
        n0[i, j] = s * inv_hxhy
    end

    # 3. 1D FFT along x, exact k_x = 0 current Jx0(y), and kinetic phase advance
    mul!(U_tmp, data.plan_fx_U, U_tmp)
    vx_grid = basis.vx
    s_scale = τ_sub / hbar
    fast_scale = isfinite(s_scale) && (iszero(τ_sub) || abs(s_scale) >= floatmin(T))
    denom_J0 = basis.Lx * basis.hy
    fac_J0 = q / denom_J0
    fast_J0 = isfinite(denom_J0) && abs(denom_J0) >= floatmin(T) &&
              isfinite(fac_J0) && abs(fac_J0) >= floatmin(T)

    @inbounds for j in 1:Ny
        qAxb = q * Ax_bar[j]
        sj = zero(T)
        for i in 1:Nx
            v1 = vx_grid[i] - qAxb
            isfinite(v1) || _throw_maxwell_phase_overflow("2D Fourier kinetic x", T)
            iszero(v1) && continue
            t1 = (v1 * T(0.5)) * v1
            if iszero(t1)
                s_ij = zero(T)
                for a in 1:R
                    s_ij += Λ[a] * abs2(U_tmp[i, j, a])
                end
                sj += v1 * s_ij
            else
                θ = fast_scale ? -(s_scale * t1) : _exact_phase_2d(one(T), τ_sub, t1, hbar)
                if !isfinite(θ)
                    θ = _exact_phase_2d(one(T), τ_sub, t1, hbar)
                end
                isfinite(θ) || _throw_maxwell_phase_overflow("2D Fourier kinetic x", T)
                p = cis(θ)
                s_ij = zero(T)
                for a in 1:R
                    u = U_tmp[i, j, a]
                    s_ij += Λ[a] * abs2(u)
                    U_tmp[i, j, a] = u * p
                end
                sj += v1 * s_ij
            end
        end
        j0 = fast_J0 ? fac_J0 * sj : _exact_j0_scale(q, sj, basis.Lx, basis.hy)
        Jx0[j] = isfinite(j0) ? j0 : _exact_j0_scale(q, sj, basis.Lx, basis.hy)
    end

    # 4. Inverse 1D FFT along x, post-step density n1, and restore gauge U = Gx * U_tmp
    mul!(U_tmp, data.plan_bx_U, U_tmp)
    @inbounds for j in 1:Ny, i in 1:Nx

        g_ij = G_phase[i, j]
        s = zero(T)
        for a in 1:R
            u = U_tmp[i, j, a]
            s += Λ[a] * abs2(u)
            U[i, j, a] = g_ij * u
        end
        n1_ij = s * inv_hxhy
        isfinite(n1_ij) || _throw_maxwell_overflow("2D Fourier post-step density x", T)
        buf1[i, j] = Complex{T}(n1_ij - n0[i, j])
    end

    # 5. Exact closed-form time-integrated current ΔQx from ∂_x ΔQx + q(n1 - n0) = 0
    mul!(hat1, data.plan_fx_2d, buf1)
    @inbounds for j in 1:Ny
        dc_val = τ_sub * Jx0[j]
        isfinite(dc_val) || _throw_maxwell_overflow("2D Fourier current x DC", T)
        hat2[1, j] = Complex{T}(dc_val)
        for i in 2:Nx
            ki = kx_d1[i]
            if iszero(ki)
                hat2[i, j] = zero(Complex{T})
            else
                hat2[i, j] = _scaled_im_q_div_k(q, ki, hat1[i, j])
            end
        end
    end
    mul!(buf2, data.plan_bx_2d, hat2)

    τ_ωp2 = diamagnetic ? τ_sub * ωp2 : zero(T)
    isfinite(τ_ωp2) || _throw_maxwell_overflow("2D Fourier diamagnetic x", T)
    @inbounds for j in 1:Ny, i in 1:Nx

        dqx = real(buf2[i, j])
        if diamagnetic
            dqx += τ_ωp2 * Ax[i, j]
        end
        isfinite(dqx) || _throw_maxwell_overflow("2D Fourier current x", T)
        buf1[i, j] = Complex{T}(dqx)
    end

    # 6. Leray projection of (ΔQx, 0) onto ∇·E_perp = 0
    mul!(hat1, data.plan_f2, buf1)
    Pxx, Pxy = basis.Pxx, basis.Pxy
    @inbounds for j in 1:Ny, i in 1:Nx

        h1 = hat1[i, j]
        hat2[i, j] = Pxx[i, j] * h1
        hat3[i, j] = Pxy[i, j] * h1
    end
    mul!(buf2, data.plan_b2, hat2)
    mul!(buf3, data.plan_b2, hat3)
    @inbounds for j in 1:Ny, i in 1:Nx

        ex_new = Ex_perp[i, j] - real(buf2[i, j])
        ey_new = Ey_perp[i, j] - real(buf3[i, j])
        (isfinite(ex_new) && isfinite(ey_new)) ||
            _throw_maxwell_overflow("2D Fourier E_perp update x", T)
        Ex_perp[i, j] = ex_new
        Ey_perp[i, j] = ey_new
    end
    return nothing
end

# Exact 1D Peierls gauge-covariant y-kinetic flow + Leray-projected exact continuity current Φ_y(τ).
function _maxwell_2d_step_y!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    Ay = st.Ay
    Ex_perp = st.Ex_perp
    Ey_perp = st.Ey_perp
    q = st.q
    hbar = basis.hbar
    Nx, Ny, R = size(U)
    inv_hxhy = inv(basis.hx * basis.hy)
    invNy = inv(T(Ny))

    U_tmp = data.U_tmp
    n0 = data.n0
    Ay_bar = data.Ay_bar
    Jy0 = data.Jy0
    G_phase = data.G_phase
    buf1, buf2, buf3 = data.buf1, data.buf2, data.buf3
    hat1, hat2, hat3 = data.hat1, data.hat2, data.hat3

    # 1. Peierls gauge decomposition along y: Ay(x, y) = Ay_bar(x) + ∂_y Λ_y(x, y)
    @inbounds for j in 1:Ny, i in 1:Nx

        buf1[i, j] = Complex{T}(Ay[i, j])
    end
    mul!(hat1, data.plan_fy_2d, buf1)
    ky_d1 = basis.ky_d1
    @inbounds for i in 1:Nx
        Ay_bar[i] = real(hat1[i, 1]) * invNy
        hat2[i, 1] = zero(Complex{T})
        for j in 2:Ny
            kj = ky_d1[j]
            if iszero(kj)
                hat2[i, j] = zero(Complex{T})
            else
                val = hat1[i, j]
                hat2[i, j] = Complex{T}(imag(val) / kj, -real(val) / kj)
            end
        end
    end
    mul!(buf2, data.plan_by_2d, hat2)
    @inbounds for j in 1:Ny, i in 1:Nx

        λy = real(buf2[i, j])
        θ_g = _peierls_gauge_phase_2d(q, λy, hbar)
        isfinite(θ_g) || _throw_maxwell_phase_overflow("2D Peierls gauge y", T)
        G_phase[i, j] = cis(θ_g)
    end

    # 2. Pre-step density n0 and gauge-transformed orbitals U_tmp = conj(Gy) * U
    @inbounds for j in 1:Ny, i in 1:Nx

        g_conj = conj(G_phase[i, j])
        s = zero(T)
        for a in 1:R
            u = U[i, j, a]
            s += Λ[a] * abs2(u)
            U_tmp[i, j, a] = g_conj * u
        end
        n0[i, j] = s * inv_hxhy
    end

    # 3. 1D FFT along y, exact k_y = 0 current Jy0(x), and kinetic phase advance
    mul!(U_tmp, data.plan_fy_U, U_tmp)
    vy_grid = basis.vy
    s_scale = τ_sub / hbar
    fast_scale = isfinite(s_scale) && (iszero(τ_sub) || abs(s_scale) >= floatmin(T))
    denom_J0 = basis.hx * basis.Ly
    fac_J0 = q / denom_J0
    fast_J0 = isfinite(denom_J0) && abs(denom_J0) >= floatmin(T) &&
              isfinite(fac_J0) && abs(fac_J0) >= floatmin(T)

    @inbounds for i in 1:Nx
        qAyb = q * Ay_bar[i]
        si = zero(T)
        for j in 1:Ny
            v2 = vy_grid[j] - qAyb
            isfinite(v2) || _throw_maxwell_phase_overflow("2D Fourier kinetic y", T)
            iszero(v2) && continue
            t2 = (v2 * T(0.5)) * v2
            if iszero(t2)
                s_ij = zero(T)
                for a in 1:R
                    s_ij += Λ[a] * abs2(U_tmp[i, j, a])
                end
                si += v2 * s_ij
            else
                θ = fast_scale ? -(s_scale * t2) : _exact_phase_2d(one(T), τ_sub, t2, hbar)
                if !isfinite(θ)
                    θ = _exact_phase_2d(one(T), τ_sub, t2, hbar)
                end
                isfinite(θ) || _throw_maxwell_phase_overflow("2D Fourier kinetic y", T)
                p = cis(θ)
                s_ij = zero(T)
                for a in 1:R
                    u = U_tmp[i, j, a]
                    s_ij += Λ[a] * abs2(u)
                    U_tmp[i, j, a] = u * p
                end
                si += v2 * s_ij
            end
        end
        j0 = fast_J0 ? fac_J0 * si : _exact_j0_scale(q, si, basis.hx, basis.Ly)
        Jy0[i] = isfinite(j0) ? j0 : _exact_j0_scale(q, si, basis.hx, basis.Ly)
    end

    # 4. Inverse 1D FFT along y, post-step density n1, and restore gauge U = Gy * U_tmp
    mul!(U_tmp, data.plan_by_U, U_tmp)
    @inbounds for j in 1:Ny, i in 1:Nx

        g_ij = G_phase[i, j]
        s = zero(T)
        for a in 1:R
            u = U_tmp[i, j, a]
            s += Λ[a] * abs2(u)
            U[i, j, a] = g_ij * u
        end
        n1_ij = s * inv_hxhy
        isfinite(n1_ij) || _throw_maxwell_overflow("2D Fourier post-step density y", T)
        buf1[i, j] = Complex{T}(n1_ij - n0[i, j])
    end

    # 5. Exact closed-form time-integrated current ΔQy from ∂_y ΔQy + q(n1 - n0) = 0
    mul!(hat1, data.plan_fy_2d, buf1)
    @inbounds for i in 1:Nx
        dc_val = τ_sub * Jy0[i]
        isfinite(dc_val) || _throw_maxwell_overflow("2D Fourier current y DC", T)
        hat2[i, 1] = Complex{T}(dc_val)
        for j in 2:Ny
            kj = ky_d1[j]
            if iszero(kj)
                hat2[i, j] = zero(Complex{T})
            else
                hat2[i, j] = _scaled_im_q_div_k(q, kj, hat1[i, j])
            end
        end
    end
    mul!(buf2, data.plan_by_2d, hat2)

    τ_ωp2 = diamagnetic ? τ_sub * ωp2 : zero(T)
    isfinite(τ_ωp2) || _throw_maxwell_overflow("2D Fourier diamagnetic y", T)
    @inbounds for j in 1:Ny, i in 1:Nx

        dqy = real(buf2[i, j])
        if diamagnetic
            dqy += τ_ωp2 * Ay[i, j]
        end
        isfinite(dqy) || _throw_maxwell_overflow("2D Fourier current y", T)
        buf1[i, j] = Complex{T}(dqy)
    end

    # 6. Leray projection of (0, ΔQy) onto ∇·E_perp = 0
    mul!(hat1, data.plan_f2, buf1)
    Pxy, Pyy = basis.Pxy, basis.Pyy
    @inbounds for j in 1:Ny, i in 1:Nx

        h1 = hat1[i, j]
        hat2[i, j] = Pxy[i, j] * h1
        hat3[i, j] = Pyy[i, j] * h1
    end
    mul!(buf2, data.plan_b2, hat2)
    mul!(buf3, data.plan_b2, hat3)
    @inbounds for j in 1:Ny, i in 1:Nx

        ex_new = Ex_perp[i, j] - real(buf2[i, j])
        ey_new = Ey_perp[i, j] - real(buf3[i, j])
        (isfinite(ex_new) && isfinite(ey_new)) ||
            _throw_maxwell_overflow("2D Fourier E_perp update y", T)
        Ex_perp[i, j] = ex_new
        Ey_perp[i, j] = ey_new
    end
    return nothing
end

# Symmetric 4-piece Peierls–Coulomb Strang substep:
# Φ_EM(τ/2) ∘ Φ_phi(τ/2) ∘ Φ_x(τ/2) ∘ Φ_y(τ) ∘ Φ_x(τ/2) ∘ Φ_phi(τ/2) ∘ Φ_EM(τ/2).
function _maxwell_2d_strang_substep!(st::CoadjointMaxwellState2D{T},
        data::_MaxwellFourier2DWorkspaceData{T},
        τ_sub::T, ωp2::T, diamagnetic::Bool) where {T <: Union{Float32, Float64}}
    isfinite(τ_sub) || _throw_maxwell_overflow("2D substep", T)
    half_τ = T(0.5) * τ_sub
    _maxwell_2d_step_EM!(st, data, half_τ, ωp2, diamagnetic)
    _maxwell_2d_step_phi!(st, data, half_τ)
    _maxwell_2d_step_x!(st, data, half_τ, ωp2, diamagnetic)
    _maxwell_2d_step_y!(st, data, τ_sub, ωp2, diamagnetic)
    _maxwell_2d_step_x!(st, data, half_τ, ωp2, diamagnetic)
    _maxwell_2d_step_phi!(st, data, half_τ)
    _maxwell_2d_step_EM!(st, data, half_τ, ωp2, diamagnetic)
    return nothing
end

function _coadjoint_maxwell_step_2d_impl!(st::CoadjointMaxwellState2D{T},
        method::CoadjointMaxwellSplitting,
        ws::CoadjointMaxwellWorkspace{T, CoadjointFourierBasis2D{T}},
        τ_T::T) where {T <: Union{Float32, Float64}}
    data = ws.data
    dia = method.diamagnetic
    copyto!(data.U_backup, st.U)
    copyto!(data.Ax_backup, st.Ax)
    copyto!(data.Ay_backup, st.Ay)
    copyto!(data.Ex_perp_backup, st.Ex_perp)
    copyto!(data.Ey_perp_backup, st.Ey_perp)
    try
        ωp2 = dia ? _maxwell_2d_plasma_freq2(st) : zero(T)
        if method.order == 2
            _maxwell_2d_strang_substep!(st, data, τ_T, ωp2, dia)
        else
            w1, w0 = _yoshida_weights(T)
            _maxwell_2d_strang_substep!(st, data, w1 * τ_T, ωp2, dia)
            _maxwell_2d_strang_substep!(st, data, w0 * τ_T, ωp2, dia)
            _maxwell_2d_strang_substep!(st, data, w1 * τ_T, ωp2, dia)
        end
        all(isfinite, st.U) || _throw_maxwell_overflow("2D Fourier orbital update", T)
    catch
        copyto!(st.U, data.U_backup)
        copyto!(st.Ax, data.Ax_backup)
        copyto!(st.Ay, data.Ay_backup)
        copyto!(st.Ex_perp, data.Ex_perp_backup)
        copyto!(st.Ey_perp, data.Ey_perp_backup)
        rethrow()
    end
    return st
end

@doc raw"""
    coadjoint_maxwell_step!(st::CoadjointMaxwellState2D, method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace, τ::Real) -> st
    coadjoint_maxwell_step!(st::CoadjointMaxwellState2D, method::CoadjointMaxwellSplitting, τ::Real) -> st

Advance the 2D2V coadjoint-orbit Vlasov–Maxwell state `st` in place by one step of length `τ`
using the 4-piece exact-Lie–Poisson Peierls–Coulomb splitting
``\mathcal{H} = \mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}} + \mathcal{H}_\phi + \mathcal{H}_x^{\mathrm{dia}} + \mathcal{H}_y^{\mathrm{dia}}``
(`method.order ∈ (2, 4)`, `method.diamagnetic ∈ (true, false)`) and preallocated workspace `ws`,
returning `st`. The three-argument convenience form allocates a temporary
[`CoadjointMaxwellWorkspace`](@ref).

Before any write, validates state array shapes, workspace compatibility (basis kind, element type,
grid size, domains, `hbar`, charge `q`, and rank), finiteness and non-`Bool` type of `τ`,
finiteness of `method.tol` in `T = eltype(st)`, finiteness of `st.U`, `st.Λ`, `st.Ax`, `st.Ay`,
`st.Ex_perp`, `st.Ey_perp`, and non-negativity of `st.Λ`. Throws `DimensionMismatch` on array
shape mismatches and `ArgumentError` on all other invalid inputs. A zero step (`τ == 0`) returns
`st` unchanged; negative `τ` steps backward in time.

Recomputes ``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y)`` dynamically from `st.Λ` on each step,
uses the full `basis.k2` (including Nyquist modes) in ``\Phi_{\mathrm{EM}}``, and Leray-projects
the exact discrete continuity currents ``(\Delta Q_x, 0)`` and ``(0, \Delta Q_y)`` onto
``\nabla \cdot E_\perp = 0``. If any phase evaluation, field update, or orbital transform
overflows, rolls back all five mutable fields (`U`, `Ax`, `Ay`, `Ex_perp`, `Ey_perp`) to their
exact pre-step values and throws `ErrorException`. Unscaled operator intermediates (plain-`T` FFTs,
density sums, and field squares) follow the plain-`T` boundary near `floatmax(T)` or `floatmin(T)`.
"""
function coadjoint_maxwell_step!(st::CoadjointMaxwellState2D{T},
        method::CoadjointMaxwellSplitting, ws::CoadjointMaxwellWorkspace,
        τ::Real) where {T <: Union{Float32, Float64}}
    _check_maxwell_workspace_2d(st, ws, "coadjoint_maxwell_step!")
    !(τ isa Bool) || throw(ArgumentError(
        "coadjoint_maxwell_step!: step τ must be a real number, got Bool $τ"))
    τ_T = _finite_step(τ, T)
    _resolve_coadjoint_tol(method.tol, T, "coadjoint_maxwell_step!")
    _check_maxwell_2d_state_finite(st, "coadjoint_maxwell_step!")
    iszero(τ_T) && return st
    return _coadjoint_maxwell_step_2d_impl!(st, method, ws, τ_T)
end

function coadjoint_maxwell_step!(
        st::CoadjointMaxwellState2D, method::CoadjointMaxwellSplitting, τ::Real)
    return coadjoint_maxwell_step!(st, method, CoadjointMaxwellWorkspace(st), τ)
end
