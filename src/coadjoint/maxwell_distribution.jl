function _validate_maxwell_scalars(
        ::Type{T}, q::Real, A1_bar::Real, E1_bar::Real) where {T <: AbstractFloat}
    q_T = convert(T, q)
    isfinite(q_T) && !iszero(q_T) || throw(ArgumentError(
        "CoadjointMaxwellState: q must be finite and nonzero in $T, got $q (converted to $q_T)"))
    A1_T = convert(T, A1_bar)
    isfinite(A1_T) || throw(ArgumentError(
        "CoadjointMaxwellState: A1_bar must be finite in $T, got $A1_bar"))
    E1_T = convert(T, E1_bar)
    isfinite(E1_T) || throw(ArgumentError(
        "CoadjointMaxwellState: E1_bar must be finite in $T, got $E1_bar"))
    return q_T, A1_T, E1_T
end

function _validate_maxwell_state(basis::AbstractCoadjointBasis{T},
        U::AbstractMatrix{<:Number}, Λ::AbstractVector{<:Real},
        p2_nodes::AbstractVector{<:Real}, p2_weights::AbstractVector{<:Real},
        slice_ranges::AbstractVector{<:AbstractUnitRange{<:Integer}},
        A2::AbstractVector{<:Real}, E2::AbstractVector{<:Real},
        q::Real, A1_bar::Real, E1_bar::Real) where {T <: AbstractFloat}
    Base.require_one_based_indexing(U, Λ, p2_nodes, p2_weights, slice_ranges, A2, E2)
    N = length(basis)
    size(U, 1) == N || throw(DimensionMismatch(
        "CoadjointMaxwellState: U has $(size(U, 1)) rows, expected $N"))
    R_tot = size(U, 2)
    length(Λ) == R_tot || throw(DimensionMismatch(
        "CoadjointMaxwellState: Λ has length $(length(Λ)), expected $R_tot"))
    Np2 = length(p2_nodes)
    length(p2_weights) == Np2 || throw(DimensionMismatch(
        "CoadjointMaxwellState: p2_weights has length $(length(p2_weights)), expected $Np2"))
    length(slice_ranges) == Np2 || throw(DimensionMismatch(
        "CoadjointMaxwellState: slice_ranges has length $(length(slice_ranges)), expected $Np2"))
    length(A2) == N || throw(DimensionMismatch(
        "CoadjointMaxwellState: A2 has length $(length(A2)), expected $N"))
    length(E2) == N || throw(DimensionMismatch(
        "CoadjointMaxwellState: E2 has length $(length(E2)), expected $N"))

    Np2 >= 1 || throw(ArgumentError(
        "CoadjointMaxwellState: requires Np2 ≥ 1, got Np2 = $Np2"))
    R_tot >= 1 || throw(ArgumentError(
        "CoadjointMaxwellState: total rank R_tot = $R_tot must be ≥ 1"))

    q_T, A1_T, E1_T = _validate_maxwell_scalars(T, q, A1_bar, E1_bar)

    sr = UnitRange{Int}[Int(first(rng)):Int(last(rng)) for rng in slice_ranges]
    expected_start = 1
    for (l, rng) in enumerate(sr)
        r_l = length(rng)
        1 <= r_l <= N || throw(ArgumentError(
            "CoadjointMaxwellState: slice_ranges[$l] = $rng must have length in 1:$N, got $r_l"))
        first(rng) == expected_start || throw(ArgumentError(
            "CoadjointMaxwellState: slice_ranges must be contiguous starting at 1; " *
            "slice_ranges[$l] = $rng expected start $expected_start"))
        expected_start = last(rng) + 1
    end
    expected_start - 1 == R_tot || throw(ArgumentError(
        "CoadjointMaxwellState: slice_ranges cover $(expected_start - 1) columns, expected $R_tot"))

    U_T = Matrix{Complex{T}}(U)
    Λ_T = Vector{T}(Λ)
    p2n_T = Vector{T}(p2_nodes)
    p2w_T = Vector{T}(p2_weights)
    A2_T = Vector{T}(A2)
    E2_T = Vector{T}(E2)

    all(isfinite, U_T) || throw(ArgumentError(
        "CoadjointMaxwellState: U contains non-finite entries in Complex{$T}"))
    all(isfinite, Λ_T) || throw(ArgumentError(
        "CoadjointMaxwellState: Λ contains non-finite entries in $T"))
    all(>=(zero(T)), Λ_T) || throw(ArgumentError(
        "CoadjointMaxwellState: Λ entries must be non-negative in $T"))
    all(isfinite, p2n_T) || throw(ArgumentError(
        "CoadjointMaxwellState: p2_nodes contains non-finite entries in $T"))
    all(isfinite, p2w_T) && all(>(zero(T)), p2w_T) || throw(ArgumentError(
        "CoadjointMaxwellState: p2_weights entries must be finite and positive in $T"))
    all(isfinite, A2_T) || throw(ArgumentError(
        "CoadjointMaxwellState: A2 contains non-finite entries in $T"))
    all(isfinite, E2_T) || throw(ArgumentError(
        "CoadjointMaxwellState: E2 contains non-finite entries in $T"))

    p2_col = Vector{T}(undef, R_tot)
    @inbounds for (l, rng) in enumerate(sr)
        p2_col[rng] .= p2n_T[l]
    end
    return q_T, p2n_T, p2w_T, U_T, Λ_T, p2_col, sr, A1_T, E1_T, A2_T, E2_T
end

@doc raw"""
    CoadjointMaxwellState{T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}}

Block-diagonal coadjoint-orbit state for 1D2V Coulomb-gauge Vlasov–Maxwell in canonical
transverse momentum ``p_2 = v_2 + q A_2(x, t)``,

```math
\rho = \bigoplus_{\ell=1}^{N_{p_2}} U_\ell \Lambda_\ell U_\ell^\dagger ,
```

coupled to the uniform longitudinal pair ``(\bar{A}_1, \bar{E}_1)`` and transverse field pair
``(A_2, E_2)`` with ``B_3 = \partial_x A_2`` and ``-\partial_x^2 \phi = q(n - \bar{n})``.

Fields:

  - `basis::BT` (`const`): spatial [`CoadjointFourierBasis`](@ref) or [`CoadjointSplineBasis`](@ref);
  - `q::T` (`const`): particle charge (nonzero, finite; defaults to `-one(T)`);
  - `p2_nodes::Vector{T}` (`const`): length-``N_{p_2}`` canonical-``p_2`` quadrature nodes;
  - `p2_weights::Vector{T}` (`const`): length-``N_{p_2}`` positive quadrature weights;
  - `U::Matrix{Complex{T}}`: ``N \times R_{\mathrm{tot}}`` horizontally concatenated orbital blocks;
  - `Λ::Vector{T}`: length-``R_{\mathrm{tot}}`` vector of non-negative orbital weights;
  - `p2_col::Vector{T}` (`const`): length-``R_{\mathrm{tot}}`` column-to-``p_2`` map;
  - `slice_ranges::Vector{UnitRange{Int}}` (`const`): contiguous column ranges per ``p_2`` slice;
  - `A1_bar::T`, `E1_bar::T`: uniform longitudinal vector potential and electric field;
  - `A2::Vector{T}`, `E2::Vector{T}`: length-``N`` transverse fields (nodal on Fourier, B-spline
    coefficients on Spline).

The `const` vector fields `p2_nodes`, `p2_weights`, `p2_col`, and `slice_ranges` are read-only
structural metadata (with `p2_col` cached from `p2_nodes` and `slice_ranges`) and must not be
mutated in place after construction. `U`, `Λ`, `A2`, and `E2` may be updated in place or rebound
to arrays of the same shape; [`coadjoint_maxwell_fields`](@ref) and
[`coadjoint_maxwell_invariants`](@ref) throw `DimensionMismatch` for any other shape.

    CoadjointMaxwellState(basis, U, Λ, p2_nodes, p2_weights, slice_ranges, A2, E2;
        q = -one(T), A1_bar = zero(T), E1_bar = zero(T))

Direct constructor converting all mutable inputs to fresh arrays in `T` / `Complex{T}` and
deriving `p2_col` from `(p2_nodes, slice_ranges)`. Throws `DimensionMismatch` on shape
mismatches and `ArgumentError` on non-1-based arrays, invalid `slice_ranges`, zero or
non-finite `q`, negative `Λ`, non-positive `p2_weights`, or any non-finite entry. It does not
check or enforce the orthonormality of the slice blocks: supply ``U_\ell^\dagger U_\ell = I`` on a
Fourier basis or ``U_\ell^\dagger M U_\ell = I`` on a spline basis when `Λ` is to hold the
spectrum of each slice.

    CoadjointMaxwellState(basis, f0, p2_domain, Np2, A2_init, E2_init;
        q = -one(T), A1_bar = zero(T), E1_bar = zero(T),
        rmax = length(basis), rtol = T(1e-10), rescale_mass = true)

Construct a positive coadjoint-orbit 1D2V Vlasov–Maxwell state from `f0(x, v1, v2)` on `Np2`
midpoint nodes in `p2_domain = (p2_lo, p2_hi)` and initial transverse fields `A2_init`,
`E2_init` (each either an `AbstractVector{<:Real}` of length `length(basis)` or a callable
`g(x)` sampled on Fourier nodes or ``L^2``-projected onto B-splines). Each slice applies the
exact canonical shift ``v_2 = p_{2,\ell} - q A_2(x)``, clips negative `f0` values to zero, and
truncates to `r_l = min(rmax, r_tol)` modes with optional mass rescaling. An identically zero or
non-positive slice keeps rank `1` with `Λ_l = [zero(T)]` and a canonical unit orthonormal
orbital.
"""
mutable struct CoadjointMaxwellState{T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}}
    const basis::BT
    const q::T
    const p2_nodes::Vector{T}
    const p2_weights::Vector{T}
    U::Matrix{Complex{T}}
    Λ::Vector{T}
    const p2_col::Vector{T}
    const slice_ranges::Vector{UnitRange{Int}}
    A1_bar::T
    E1_bar::T
    A2::Vector{T}
    E2::Vector{T}

    function CoadjointMaxwellState(basis::BT, U::AbstractMatrix{<:Number},
            Λ::AbstractVector{<:Real}, p2_nodes::AbstractVector{<:Real},
            p2_weights::AbstractVector{<:Real},
            slice_ranges::AbstractVector{<:AbstractUnitRange{<:Integer}},
            A2::AbstractVector{<:Real}, E2::AbstractVector{<:Real};
            q::Real = -one(T), A1_bar::Real = zero(T),
            E1_bar::Real = zero(T)) where {
            T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}}
        q_T, p2n_T, p2w_T, U_T, Λ_T, p2_col, sr, A1_T,
        E1_T, A2_T, E2_T = _validate_maxwell_state(
            basis, U, Λ, p2_nodes, p2_weights, slice_ranges, A2, E2, q, A1_bar, E1_bar)
        return new{T, BT}(
            basis, q_T, p2n_T, p2w_T, U_T, Λ_T, p2_col, sr, A1_T, E1_T, A2_T, E2_T)
    end
end

Base.eltype(::CoadjointMaxwellState{T}) where {T} = T
Base.size(st::CoadjointMaxwellState) = size(st.U)
Base.size(st::CoadjointMaxwellState, dim::Integer) = size(st.U, dim)

function _check_maxwell_shape(st::CoadjointMaxwellState, context::AbstractString)
    N = length(st.basis)
    R_tot = length(st.p2_col)
    size(st.U) == (N, R_tot) || throw(DimensionMismatch(
        "$context: st.U has size $(size(st.U)), expected ($N, $R_tot)"))
    length(st.Λ) == R_tot || throw(DimensionMismatch(
        "$context: st.Λ has length $(length(st.Λ)), expected $R_tot"))
    length(st.A2) == N || throw(DimensionMismatch(
        "$context: st.A2 has length $(length(st.A2)), expected $N"))
    length(st.E2) == N || throw(DimensionMismatch(
        "$context: st.E2 has length $(length(st.E2)), expected $N"))
    return nothing
end

_ldexp_val(x::T, e::Int) where {T <: AbstractFloat} = ldexp(x, e)
function _ldexp_val(z::Complex{T}, e::Int) where {T <: AbstractFloat}
    Complex{T}(ldexp(real(z), e), ldexp(imag(z), e))
end

function _scaled_abs2(c::T, x::T) where {T <: AbstractFloat}
    if isfinite(c) && isfinite(x)
        (iszero(c) || iszero(x)) && return zero(T)
        mc, ec = frexp(c)
        mx, ex = frexp(x)
        return ldexp(mc * (mx * mx), ec + 2 * ex)
    end
    return c * (x * x)
end

_abs_inf(x::Real) = abs(x)
_abs_inf(z::Complex) = max(abs(real(z)), abs(imag(z)))

function _scaled_sum_abs2(c::T, v::AbstractVector{<:Number};
        exp_shift::Int = 0) where {T <: AbstractFloat}
    peak = zero(T)
    @inbounds for vi in v
        peak = max(peak, _abs_inf(vi))
    end
    if isfinite(c) && isfinite(peak)
        (iszero(c) || iszero(peak)) && return zero(T)
        e_p = exponent(peak)
        s = zero(T)
        @inbounds for vi in v
            s += abs2(_ldexp_val(vi, -e_p))
        end
        mc, ec = frexp(c)
        ms, es = frexp(s)
        return ldexp(mc * ms, ec + es + 2 * e_p + exp_shift)
    end
    return c * (peak * peak)
end

function _solve_M_circulant(basis::CoadjointSplineBasis{T},
        b_load::Vector{T}; hx_scaled::Bool = false) where {T <: AbstractFloat}
    b_max = zero(T)
    @inbounds for bi in b_load
        b_max = max(b_max, abs(bi))
    end
    iszero(b_max) && return zeros(T, basis.N)
    e_hx = exponent(basis.hx)
    M_eig_s = Complex{T}[_ldexp_val(m, -e_hx) for m in basis.M_eig]
    if isfinite(b_max)
        e_b = exponent(b_max)
        b_s = Complex{T}[Complex{T}(ldexp(bi, -e_b)) for bi in b_load]
        c_s = real.(ifft(fft(b_s) ./ M_eig_s))
        shift = hx_scaled ? e_b : (e_b - e_hx)
        return ldexp.(c_s, shift)
    end
    c = real.(ifft(fft(Complex{T}.(b_load)) ./ M_eig_s))
    return hx_scaled ? c : ldexp.(c, -e_hx)
end

function _spline_quad_load_and_solve(basis::CoadjointSplineBasis{T},
        q_vals::Vector{T}, factor::T = one(T);
        exp_shift::Int = 0) where {T <: AbstractFloat}
    Nq = length(q_vals)
    q_max = zero(T)
    @inbounds for qi in q_vals
        q_max = max(q_max, abs(qi))
    end
    iszero(q_max) && return zeros(T, basis.N)
    if isfinite(q_max)
        e_hx = exponent(basis.hx)
        e_q = exponent(q_max)
        mf, ef = frexp(factor)
        w_s = Vector{T}(undef, Nq)
        @inbounds for i in 1:Nq
            w_s[i] = ldexp(basis.wq[i], -e_hx) * (mf * ldexp(q_vals[i], -e_q))
        end
        b_load_s = basis.B0 * w_s
        c_s = _solve_M_circulant(basis, b_load_s; hx_scaled = true)
        return ldexp.(c_s, e_q + ef + exp_shift)
    end
    w_raw = T[basis.wq[i] * (factor * ldexp(q_vals[i], exp_shift)) for i in 1:Nq]
    return _solve_M_circulant(basis, basis.B0 * w_raw)
end

function _init_maxwell_field(basis::AbstractCoadjointBasis{T},
        vals::AbstractVector{<:Real}, name::AbstractString) where {T <: AbstractFloat}
    Base.require_one_based_indexing(vals)
    N = length(basis)
    length(vals) == N || throw(DimensionMismatch(
        "CoadjointMaxwellState: $name has length $(length(vals)), expected $N"))
    out = Vector{T}(vals)
    all(isfinite, out) || throw(ArgumentError(
        "CoadjointMaxwellState: $name contains non-finite entries in $T"))
    return out
end

function _init_maxwell_field(basis::AbstractCoadjointBasis{T},
        vals::AbstractArray, name::AbstractString) where {T <: AbstractFloat}
    ndims(vals) == 1 || throw(DimensionMismatch(
        "CoadjointMaxwellState: $name must be a 1D vector of length $(length(basis)), got $(ndims(vals))D array of size $(size(vals))"))
    throw(ArgumentError(
        "CoadjointMaxwellState: $name must have real entries, got $(typeof(vals))"))
end

function _init_maxwell_field(basis::AbstractCoadjointBasis{T},
        g, name::AbstractString) where {T <: AbstractFloat}
    applicable(g, first(basis.domain)) || throw(ArgumentError(
        "CoadjointMaxwellState: $name must be an AbstractVector{<:Real} or callable g(x), got $(typeof(g))"))
    return _init_maxwell_field_callable(basis, g, name)
end

function _init_maxwell_field_callable(basis::CoadjointFourierBasis{T},
        g, name::AbstractString) where {T <: AbstractFloat}
    N = basis.N
    out = Vector{T}(undef, N)
    for j in 1:N
        xj = basis.x[j]
        raw = g(xj)
        v = convert(T, raw)
        isfinite(v) || throw(ArgumentError(
            "CoadjointMaxwellState: $name returned non-finite value $raw at $xj"))
        out[j] = v
    end
    return out
end

function _init_maxwell_field_callable(basis::CoadjointSplineBasis{T},
        g, name::AbstractString) where {T <: AbstractFloat}
    Nq = length(basis.xq)
    g_q = Vector{T}(undef, Nq)
    for q_idx in 1:Nq
        xq = basis.xq[q_idx]
        raw = g(xq)
        v = convert(T, raw)
        isfinite(v) || throw(ArgumentError(
            "CoadjointMaxwellState: $name returned non-finite value $raw at $xq"))
        g_q[q_idx] = v
    end
    c = _spline_quad_load_and_solve(basis, g_q)
    all(isfinite, c) || throw(ArgumentError(
        "CoadjointMaxwellState: $name L² projection produced non-finite entries in $T"))
    return c
end

function _build_maxwell_positive_factor(basis::CoadjointFourierBasis{T}, f0,
        p2l::T, w_l::T, q::T, A2::Vector{T}) where {T <: AbstractFloat}
    N = basis.N
    a = first(basis.domain)
    x = basis.x
    k = basis.k
    v = basis.v
    sqrt_vol = sqrt(basis.hx) * sqrt(basis.hv) * sqrt(w_l)
    A = zeros(Complex{T}, N, N)
    for m in 1:N
        vm = v[m]
        km = k[m]
        for j in 1:N
            v2 = p2l - q * A2[j]
            isfinite(v2) || throw(ArgumentError(
                "CoadjointMaxwellState: canonical velocity p2 - q * A2 overflowed in $T"))
            f_raw = f0(x[j], vm, v2)
            fv = convert(T, f_raw)
            isfinite(fv) || throw(ArgumentError(
                "CoadjointMaxwellState: f0 returned non-finite value $f_raw at ($(x[j]), $vm, $v2)"))
            if fv > zero(T)
                A[j, m] = (sqrt_vol * sqrt(fv)) * cis(km * (x[j] - a))
            end
        end
    end
    return A
end

function _build_maxwell_positive_factor(basis::CoadjointSplineBasis{T}, f0,
        p2l::T, w_l::T, q::T, A2_q::Vector{T}) where {T <: AbstractFloat}
    N = basis.N
    Nq = length(basis.xq)
    a = first(basis.domain)
    xq = basis.xq
    wq = basis.wq
    k = basis.k
    v = basis.v
    sqrt_hvw = sqrt(basis.hv) * sqrt(w_l)
    Phi_w = zeros(Complex{T}, Nq, N)
    for m in 1:N
        vm = v[m]
        km = k[m]
        for q_idx in 1:Nq
            v2 = p2l - q * A2_q[q_idx]
            isfinite(v2) || throw(ArgumentError(
                "CoadjointMaxwellState: canonical velocity p2 - q * A2 overflowed in $T"))
            f_raw = f0(xq[q_idx], vm, v2)
            fv = convert(T, f_raw)
            isfinite(fv) || throw(ArgumentError(
                "CoadjointMaxwellState: f0 returned non-finite value $f_raw at ($(xq[q_idx]), $vm, $v2)"))
            if fv > zero(T)
                Phi_w[q_idx, m] = ((wq[q_idx] * sqrt_hvw) * sqrt(fv)) *
                                  cis(km * (xq[q_idx] - a))
            end
        end
    end
    G = basis.B0 * Phi_w
    return _apply_M_pow(basis, G, T(-0.5))
end

function CoadjointMaxwellState(basis::AbstractCoadjointBasis{T}, f0,
        p2_domain::Tuple{Real, Real}, Np2::Integer, A2_init, E2_init;
        q::Real = -one(T), A1_bar::Real = zero(T), E1_bar::Real = zero(T),
        rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true) where {T <: AbstractFloat}
    N = length(basis)
    q_T, A1_T, E1_T = _validate_maxwell_scalars(T, q, A1_bar, E1_bar)
    Np2 >= 1 || throw(ArgumentError(
        "CoadjointMaxwellState: requires Np2 ≥ 1, got Np2 = $Np2"))
    Np2_int = Int(Np2)
    p2_lo = convert(T, p2_domain[1])
    p2_hi = convert(T, p2_domain[2])
    p2_width = p2_hi - p2_lo
    isfinite(p2_lo) && isfinite(p2_hi) && isfinite(p2_width) && p2_width > zero(T) ||
        throw(ArgumentError(
            "CoadjointMaxwellState: p2_domain must be finite with p2_hi > p2_lo in $T, got ($p2_lo, $p2_hi)"))
    hp2 = p2_width / T(Np2_int)
    isfinite(hp2) && hp2 > zero(T) || throw(ArgumentError(
        "CoadjointMaxwellState: p2 grid spacing hp2 = $hp2 must be finite and positive in $T"))
    p2_nodes = T[p2_lo + (T(l) - T(0.5)) * hp2 for l in 1:Np2_int]
    all(isfinite, p2_nodes) &&
    (Np2_int < 2 || all(l -> p2_nodes[l] > p2_nodes[l - 1], 2:Np2_int)) ||
        throw(ArgumentError(
            "CoadjointMaxwellState: p2_nodes collapse in $T for p2_domain ($p2_lo, $p2_hi) and Np2 = $Np2_int"))
    p2_weights = fill(hp2, Np2_int)

    1 <= rmax <= N || throw(ArgumentError(
        "CoadjointMaxwellState: rmax = $rmax must lie in 1:$N"))
    rtol_T = convert(T, rtol)
    isfinite(rtol_T) && rtol_T >= zero(T) || throw(ArgumentError(
        "CoadjointMaxwellState: rtol must be finite and ≥ 0 in $T, got $rtol"))

    A2 = _init_maxwell_field(basis, A2_init, "A2_init")
    E2 = _init_maxwell_field(basis, E2_init, "E2_init")
    A2_eval = basis isa CoadjointSplineBasis ? Vector{T}(basis.B0T * A2) : A2

    U_slices = Vector{Matrix{Complex{T}}}(undef, Np2_int)
    Λ_slices = Vector{Vector{T}}(undef, Np2_int)
    slice_ranges = Vector{UnitRange{Int}}(undef, Np2_int)
    col_offset = 0
    for l in 1:Np2_int
        U_raw = _build_maxwell_positive_factor(
            basis, f0, p2_nodes[l], p2_weights[l], q_T, A2_eval)
        F = svd!(U_raw)
        Λ_all = Vector{T}(F.S .^ 2)
        if iszero(Λ_all[1])
            U_l = _canonical_unit_orbital(basis)
            Λ_l = zeros(T, 1)
        else
            thresh = rtol_T * Λ_all[1]
            r_tol = max(1, count(>=(thresh), Λ_all))
            r_l = min(Int(rmax), r_tol)
            U_l = _unwhiten_orbitals(basis, Matrix{Complex{T}}(F.U[:, 1:r_l]))
            Λ_l = Vector{T}(Λ_all[1:r_l])
            if rescale_mass && r_l < N
                Λ_l .*= sum(Λ_all) / sum(Λ_l)
            end
        end
        r_cur = size(U_l, 2)
        U_slices[l] = U_l
        Λ_slices[l] = Λ_l
        slice_ranges[l] = (col_offset + 1):(col_offset + r_cur)
        col_offset += r_cur
    end

    U = Matrix{Complex{T}}(undef, N, col_offset)
    Λ = Vector{T}(undef, col_offset)
    for l in 1:Np2_int
        rng = slice_ranges[l]
        U[:, rng] .= U_slices[l]
        Λ[rng] .= Λ_slices[l]
    end
    return CoadjointMaxwellState(
        basis, U, Λ, p2_nodes, p2_weights, slice_ranges, A2, E2;
        q = q_T, A1_bar = A1_T, E1_bar = E1_T)
end

function _max_gram_error(G_ov::Matrix{Complex{T}}) where {T <: AbstractFloat}
    return maximum(
        I -> abs(G_ov[I] - (I[1] == I[2] ? one(Complex{T}) : zero(Complex{T}))),
        CartesianIndices(G_ov))
end

# Scaled real non-negative purity Casimir Tr((G_ov * Diagonal(Λ))^2) / (4π ħ w) for Hermitian G_ov.
function _purity_casimir(G_ov::Matrix{Complex{T}}, Λ::AbstractVector{T},
        hbar::T, w::T) where {T <: AbstractFloat}
    mh, eh = frexp(hbar)
    mw, ew = frexp(w)
    denom_m = (T(4) * T(π)) * mh * mw
    denom_e = eh + ew
    r = length(Λ)
    acc = zero(T)
    @inbounds for b in 1:r
        lb = Λ[b]
        iszero(lb) && continue
        mb, eb = frexp(lb)
        for a in 1:r
            la = Λ[a]
            iszero(la) && continue
            gab = abs(G_ov[a, b])
            iszero(gab) && continue
            if isfinite(gab) && isfinite(la) && isfinite(lb)
                ma, ea = frexp(la)
                mg, eg = frexp(gab)
                acc += ldexp(
                    ((ma * mb) / denom_m) * (mg * mg), ea + eb + 2 * eg - denom_e)
            elseif isnan(gab) || isnan(la) || isnan(lb)
                acc += T(NaN)
            else
                acc += T(Inf)
            end
        end
    end
    return acc
end

function _slice_invariants(st::CoadjointMaxwellState{T},
        U_right::Matrix{Complex{T}}) where {T <: AbstractFloat}
    U = st.U
    Λ = st.Λ
    hbar = st.basis.hbar
    purity_casimir = zero(T)
    momentum_y_canonical = zero(T)
    max_orthonormality_error = zero(T)
    for (l, rng) in enumerate(st.slice_ranges)
        U_l = view(U, :, rng)
        UR_l = view(U_right, :, rng)
        Λ_l = view(Λ, rng)
        G_ov_l = Matrix{Complex{T}}(adjoint(U_l) * UR_l)
        purity_casimir += _purity_casimir(G_ov_l, Λ_l, hbar, st.p2_weights[l])
        slice_mass = zero(T)
        @inbounds for a in eachindex(Λ_l)
            slice_mass += real(G_ov_l[a, a]) * Λ_l[a]
        end
        momentum_y_canonical += st.p2_nodes[l] * slice_mass
        max_orthonormality_error = max(max_orthonormality_error, _max_gram_error(G_ov_l))
    end
    return purity_casimir, momentum_y_canonical, max_orthonormality_error
end

function _coadjoint_maxwell_fourier_core(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}}) where {T}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    N, R_tot = size(U)

    n = Vector{T}(undef, N)
    n_c = Vector{Complex{T}}(undef, N)
    @inbounds for j in 1:N
        s = zero(T)
        for c in 1:R_tot
            s += Λ[c] * abs2(U[j, c])
        end
        nj = s / basis.hx
        n[j] = nj
        n_c[j] = Complex{T}(nj)
    end

    n_hat = fft(n_c)
    ϕ_hat = (st.q .* n_hat) .* basis.G_hat
    ϕ = real.(ifft(ϕ_hat))
    E1 = real.(ifft((-im .* basis.k) .* ϕ_hat)) .+ st.E1_bar
    a_max = zero(T)
    @inbounds for ai in st.A2
        a_max = max(a_max, abs(ai))
    end
    if iszero(a_max)
        kA2_s = zeros(Complex{T}, N)
        B3 = zeros(T, N)
        e_b3 = 0
    elseif isfinite(a_max)
        e_a = exponent(a_max)
        k_max = zero(T)
        @inbounds for km in basis.k
            k_max = max(k_max, abs(km))
        end
        e_k = exponent(k_max)
        A2_s = Complex{T}[Complex{T}(ldexp(ai, -e_a)) for ai in st.A2]
        A2_hat_s = fft(A2_s)
        kA2_s = Complex{T}[ldexp(basis.k[m], -e_k) * A2_hat_s[m] for m in 1:N]
        B3_s = real.(ifft(im .* kA2_s))
        e_b3 = e_a + e_k
        B3 = ldexp.(B3_s, e_b3)
    else
        A2_hat = fft(Complex{T}.(st.A2))
        kA2_s = Complex{T}[basis.k[m] * A2_hat[m] for m in 1:N]
        B3 = real.(ifft(im .* kA2_s))
        e_b3 = 0
    end
    return n, ϕ_hat, ϕ, E1, kA2_s, e_b3, B3
end

function _coadjoint_maxwell_spline_core(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}}) where {T}
    basis = st.basis
    C = st.U
    Λ = st.Λ
    N, R_tot = size(C)
    Nq = length(basis.xq)

    Ψ_q = Matrix{Complex{T}}(undef, Nq, R_tot)
    mul!(Ψ_q, basis.B0T, C)
    A2_q = Vector{T}(basis.B0T * st.A2)

    n_q = Vector{T}(undef, Nq)
    n_max = zero(T)
    @inbounds for q_idx in 1:Nq
        s = zero(T)
        for c in 1:R_tot
            s += Λ[c] * abs2(Ψ_q[q_idx, c])
        end
        n_q[q_idx] = s
        n_max = max(n_max, abs(s))
    end

    if iszero(n_max)
        return Ψ_q, A2_q, true, zeros(T, N), 0, zero(T),
        zeros(T, N), 0, zeros(T, N), zeros(T, N)
    elseif isfinite(n_max)
        e_hx = exponent(basis.hx)
        e_n = exponent(n_max)
        w_s = Vector{T}(undef, Nq)
        @inbounds for q_idx in 1:Nq
            w_s[q_idx] = ldexp(basis.wq[q_idx], -e_hx) * ldexp(n_q[q_idx], -e_n)
        end
        b_load_s = Vector{T}(undef, N)
        mul!(b_load_s, basis.B0, w_s)
        mass_s = sum(b_load_s)
        mass = ldexp(mass_s, e_hx + e_n)
        n_bar_s = mass_s / ldexp(basis.L, -e_hx)
        mq, eq = frexp(st.q)
        rhs_s = Vector{T}(undef, N)
        buf_fft = Vector{Complex{T}}(undef, N)
        @inbounds for i in 1:N
            ri = mq * (b_load_s[i] - n_bar_s * ldexp(basis.m_int[i], -e_hx))
            rhs_s[i] = ri
            buf_fft[i] = Complex{T}(ri)
        end
        e_rhs = eq + e_hx + e_n
        f_rhs = fft(buf_fft)
        @inbounds for i in 1:N
            f_rhs[i] *= ldexp(basis.K_pinv_eig[i], -e_hx)
        end
        ϕ_s = real.(ifft(f_rhs))
        ϕ_hat = ldexp.(ϕ_s, e_rhs + e_hx)
        return Ψ_q, A2_q, true, b_load_s, e_n, mass, rhs_s, e_rhs, ϕ_s, ϕ_hat
    end

    w_n = Vector{T}(undef, Nq)
    @inbounds for q_idx in 1:Nq
        w_n[q_idx] = basis.wq[q_idx] * n_q[q_idx]
    end
    b_load = Vector{T}(undef, N)
    mul!(b_load, basis.B0, w_n)
    mass = sum(b_load)
    n_bar = mass / basis.L
    rhs_pois = Vector{T}(undef, N)
    buf_fft = Vector{Complex{T}}(undef, N)
    @inbounds for i in 1:N
        ri = st.q * (b_load[i] - n_bar * basis.m_int[i])
        rhs_pois[i] = ri
        buf_fft[i] = Complex{T}(ri)
    end
    f_rhs = fft(buf_fft)
    f_rhs .*= basis.K_pinv_eig
    ϕ_hat = real.(ifft(f_rhs))
    return Ψ_q, A2_q, false, b_load, 0, mass, rhs_pois, 0, ϕ_hat, ϕ_hat
end

@doc raw"""
    coadjoint_maxwell_fields(st::CoadjointMaxwellState{T})

Evaluate the electromagnetic fields and moments of `st` in precision `T`, returning
`(; n, ϕ, E1, E2, B3, J2)` where every field is a `Vector{T}` of length `length(st.basis)`.

On [`CoadjointFourierBasis`](@ref), returns nodal density `n`, zero-mean periodic Poisson
potential `ϕ` solving ``-\partial_x^2 \phi = q(n - \bar{n})``, longitudinal electric field
``E_1 = -\partial_x \phi + \bar{E}_1``, copied transverse field `E2`, magnetic field
``B_3 = \partial_x A_2``, and nodal transverse current density `J2`. The Fourier Nyquist mode of
``\phi`` and ``A_2`` contributes nothing to the nodal `E1` and `B3`, while `energy_E1`,
`energy_B3`, `gauss_error`, and `momentum_y_physical` of [`coadjoint_maxwell_invariants`](@ref)
include it. On
[`CoadjointSplineBasis`](@ref), returns ``L^2``-projected B-spline coefficients for `n` and `J2`,
Galerkin Poisson potential coefficients `ϕ`, copied `E2`, and nodal `E1` and `B3` evaluated at
the uniform nodes ``x_j = a + (j - 1) h_x`` via `evaluate_all!`.
"""
function coadjoint_maxwell_fields(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}}) where {T}
    _check_maxwell_shape(st, "coadjoint_maxwell_fields")
    basis = st.basis
    U = st.U
    Λ = st.Λ
    p2_col = st.p2_col
    N, R_tot = size(U)
    n, _, ϕ, E1, _, _, B3 = _coadjoint_maxwell_fourier_core(st)

    mq, eq = frexp(st.q)
    mh, eh = frexp(basis.hx)
    qh_mant = mq / mh
    e_qh = eq - eh
    J2 = Vector{T}(undef, N)
    @inbounds for j in 1:N
        qA2j = st.q * st.A2[j]
        s = zero(T)
        for c in 1:R_tot
            s += (Λ[c] * abs2(U[j, c])) * (p2_col[c] - qA2j)
        end
        ms, es = frexp(s)
        J2[j] = ldexp(qh_mant * ms, e_qh + es)
    end
    E2 = copy(st.E2)
    return (; n, ϕ, E1, E2, B3, J2)
end

function coadjoint_maxwell_fields(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}}) where {T}
    _check_maxwell_shape(st, "coadjoint_maxwell_fields")
    basis = st.basis
    Λ = st.Λ
    p2_col = st.p2_col
    N, R_tot = size(st.U)
    Nq = length(basis.xq)

    Ψ_q, A2_q, is_scaled, b_load, e_n, _, _, _, _,
    ϕ_hat = _coadjoint_maxwell_spline_core(st)
    n = is_scaled ?
        ldexp.(_solve_M_circulant(basis, b_load; hx_scaled = true), e_n) :
        _solve_M_circulant(basis, b_load)

    λ_max = zero(T)
    @inbounds for lc in Λ
        λ_max = max(λ_max, abs(lc))
    end
    if iszero(λ_max)
        J2 = zeros(T, N)
    else
        if isfinite(λ_max)
            e_Λ = exponent(λ_max)
            Λ_eff = T[ldexp(lc, -e_Λ) for lc in Λ]
        else
            e_Λ = 0
            Λ_eff = Λ
        end
        j2_q = Vector{T}(undef, Nq)
        @inbounds for q_idx in 1:Nq
            qA2q = st.q * A2_q[q_idx]
            s = zero(T)
            for c in 1:R_tot
                s += (Λ_eff[c] * abs2(Ψ_q[q_idx, c])) * (p2_col[c] - qA2q)
            end
            j2_q[q_idx] = s
        end
        J2 = _spline_quad_load_and_solve(basis, j2_q, st.q; exp_shift = e_Λ)
    end

    xb = basis.xbasis
    w = local_width(xb)
    buf = zeros(T, w)
    a = first(basis.domain)
    hx = basis.hx
    E1 = Vector{T}(undef, N)
    B3 = Vector{T}(undef, N)
    @inbounds for j in 1:N
        xj = a + T(j - 1) * hx
        j0 = evaluate_all!(buf, xb, xj, 1)
        dϕ = zero(T)
        dA2 = zero(T)
        for t in 1:w
            bt = buf[t]
            idx = basis_index(xb, j0 + t - 1)
            dϕ += bt * ϕ_hat[idx]
            dA2 += bt * st.A2[idx]
        end
        E1[j] = -dϕ + st.E1_bar
        B3[j] = dA2
    end
    E2 = copy(st.E2)
    return (; n, ϕ = ϕ_hat, E1, E2, B3, J2)
end

# Exact spectral pairing (hx / N) ∑_m Re(conj(k_m ϕ̂_m) (k_m Â_{2,m})) = ⟨-∂_x² ϕ, A_2⟩,
# which equals -∫ E1 B3 dx on non-Nyquist modes and includes the Fourier Nyquist mode.
function _fourier_em_momentum_y(basis::CoadjointFourierBasis{T},
        ϕ_hat::Vector{Complex{T}}, kA2_s::Vector{Complex{T}},
        e_b3::Int) where {T <: AbstractFloat}
    N = basis.N
    ϕ_max = zero(T)
    ka2_max = zero(T)
    @inbounds for m in 1:N
        ϕ_max = max(ϕ_max, _abs_inf(ϕ_hat[m]))
        ka2_max = max(ka2_max, _abs_inf(kA2_s[m]))
    end
    if isfinite(ϕ_max) && isfinite(ka2_max)
        iszero(ϕ_max) && return zero(T)
        e_ϕ = exponent(ϕ_max)
        s = zero(T)
        @inbounds for m in 1:N
            kϕ_m = basis.k[m] * _ldexp_val(ϕ_hat[m], -e_ϕ)
            s += real(conj(kϕ_m) * kA2_s[m])
        end
        mh, eh = frexp(basis.hx)
        mN, e_N = frexp(T(N))
        ms, es = frexp(s)
        return ldexp((mh / mN) * ms, eh - e_N + es + e_ϕ + e_b3)
    end
    s = zero(T)
    @inbounds for m in 1:N
        s += real(conj(basis.k[m] * ϕ_hat[m]) * kA2_s[m])
    end
    return (basis.hx / T(N)) * s
end

@doc raw"""
    coadjoint_maxwell_invariants(st::CoadjointMaxwellState{T})

Compute the exact operator invariants of `st` in precision `T`, returning a `NamedTuple` with
fields `mass`, `energy_kinetic_x`, `energy_kinetic_y`, `energy_E1`, `energy_E2`, `energy_B3`,
`energy`, `purity_casimir`, `momentum_x`, `momentum_y_canonical`, `momentum_y_physical`,
`gauss_error`, and `max_orthonormality_error`, each of type `T`.

Satisfies `energy == energy_kinetic_x + energy_kinetic_y + energy_E1 + energy_E2 + energy_B3`,
exact discrete Poisson Gauss's law residual `gauss_error`, and overflow-safe
``\sum_\ell \operatorname{Tr}((G_{\mathrm{ov},\ell}\operatorname{diag}(\Lambda_\ell))^2) / (4\pi\hbar w_\ell)``
evaluation of `purity_casimir`.
"""
function coadjoint_maxwell_invariants(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}}) where {T}
    _check_maxwell_shape(st, "coadjoint_maxwell_invariants")
    basis = st.basis
    U = st.U
    Λ = st.Λ
    p2_col = st.p2_col
    N, R_tot = size(U)
    invN = inv(T(N))

    n, ϕ_hat, ϕ, _, kA2_s, e_b3, B3 = _coadjoint_maxwell_fourier_core(st)

    mass = basis.hx * sum(n)
    n_bar = mass / basis.L

    # Discrete Poisson Gauss's law residual: max|-∂_x^2 ϕ - q (n - n_bar)|
    neg_d2ϕ = real.(ifft(Complex{T}[basis.k[m] * (basis.k[m] * ϕ_hat[m]) for m in 1:N]))
    gauss_error = zero(T)
    @inbounds for j in 1:N
        r_j = abs(neg_d2ϕ[j] - st.q * (n[j] - n_bar))
        gauss_error = max(gauss_error, r_j)
    end

    # Field energies
    energy_E1 = T(0.5) * st.q * basis.hx * dot(n, ϕ) +
                _scaled_abs2(T(0.5) * basis.L, st.E1_bar)
    energy_E2 = _scaled_sum_abs2(T(0.5) * basis.hx, st.E2)
    mh, eh = frexp(basis.hx)
    mN, e_N = frexp(T(N))
    energy_B3 = _scaled_sum_abs2(
        (mh / mN) * T(0.5), kA2_s; exp_shift = eh - e_N + 2 * e_b3)

    # Longitudinal kinetic energy and momentum with -q * A1_bar shift
    Uk = fft(U, 1)
    qA1 = st.q * st.A1_bar
    energy_kinetic_x = zero(T)
    P_kin_x = zero(T)
    @inbounds for c in 1:R_tot
        lc = Λ[c] * invN
        for m in 1:N
            a2 = abs2(Uk[m, c])
            vm = basis.v[m] - qA1
            energy_kinetic_x += _scaled_abs2((T(0.5) * lc) * a2, vm)
            P_kin_x += lc * vm * a2
        end
    end

    # Transverse kinetic energy and momentum with v2 = p2_col - q * A2
    energy_kinetic_y = zero(T)
    P_kin_y = zero(T)
    @inbounds for j in 1:N
        qA2j = st.q * st.A2[j]
        for c in 1:R_tot
            w_jc = Λ[c] * abs2(U[j, c])
            v2 = p2_col[c] - qA2j
            P_kin_y += w_jc * v2
            energy_kinetic_y += _scaled_abs2(T(0.5) * w_jc, v2)
        end
    end

    # Slicewise purity Casimir, canonical p2 momentum, and orthonormality error
    purity_casimir, momentum_y_canonical, max_orthonormality_error = _slice_invariants(st, U)

    momentum_x = P_kin_x + basis.hx * dot(st.E2, B3)
    momentum_y_physical = P_kin_y + _fourier_em_momentum_y(basis, ϕ_hat, kA2_s, e_b3)
    energy = energy_kinetic_x + energy_kinetic_y + energy_E1 + energy_E2 + energy_B3

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_E1, energy_E2, energy_B3,
        energy, purity_casimir, momentum_x, momentum_y_canonical, momentum_y_physical,
        gauss_error, max_orthonormality_error)
end

function _spline_kinetic_x(basis::CoadjointSplineBasis{T},
        C::Matrix{Complex{T}}, Ψ_q::Matrix{Complex{T}},
        Λ::Vector{T}, q::T, A1_bar::T) where {T <: AbstractFloat}
    _, R_tot = size(C)
    Nq = length(basis.xq)
    e_hx = exponent(basis.hx)
    B1T = SparseMatrixCSC(transpose(basis_values(basis.quadrature, 1)))
    B1T_s = SparseMatrixCSC(B1T.m, B1T.n, copy(B1T.colptr), copy(B1T.rowval),
        ldexp.(nonzeros(B1T), e_hx))

    wq_s = T[ldexp(basis.wq[q_idx], -e_hx) for q_idx in 1:Nq]
    eh = exponent(basis.hbar)
    hbar_s = ldexp(basis.hbar, -eh)
    eq = exponent(q)
    q_s = ldexp(q, -eq)
    a1_finite = isfinite(A1_bar)
    qA1 = q * A1_bar

    energy_kinetic_x = zero(T)
    P_kin_x = zero(T)
    @inbounds for c in 1:R_tot
        lc = Λ[c]
        c_max = zero(T)
        for i in axes(C, 1)
            c_max = max(c_max, _abs_inf(C[i, c]))
        end
        if isfinite(c_max) && a1_finite && isfinite(lc)
            iszero(c_max) && continue
            ec = exponent(c_max)
            c_col = Complex{T}[_ldexp_val(C[i, c], -ec) for i in axes(C, 1)]
            ψ_col = basis.B0T * c_col
            ψp_col = B1T_s * c_col
            p_max = zero(T)
            ψ_max = zero(T)
            for q_idx in 1:Nq
                p_max = max(p_max, _abs_inf(ψp_col[q_idx]))
                ψ_max = max(ψ_max, _abs_inf(ψ_col[q_idx]))
            end
            has_t1 = !iszero(p_max)
            has_t2 = !iszero(A1_bar)
            if !has_t1 && !has_t2
                continue
            end
            ep = has_t1 ? exponent(p_max) : 0
            eψ_loc = exponent(ψ_max)
            eψ = ec + eψ_loc
            e1 = eh + ec - e_hx + ep
            ea1 = has_t2 ? exponent(A1_bar) : 0
            qa1_s = has_t2 ? q_s * ldexp(A1_bar, -ea1) : zero(T)
            e2 = eq + ea1 + eψ
            e_z = if has_t1 && has_t2
                max(e1, e2)
            elseif has_t1
                e1
            else
                e2
            end
            shift1 = e1 - e_z
            shift2 = e2 - e_z
            s_e = zero(T)
            s_p = zero(T)
            for q_idx in 1:Nq
                ψ_s = _ldexp_val(ψ_col[q_idx], -eψ_loc)
                zq_s = zero(Complex{T})
                if has_t1
                    p_s = _ldexp_val(ψp_col[q_idx], -ep)
                    zq_s += _ldexp_val(
                        Complex{T}(hbar_s * imag(p_s), -hbar_s * real(p_s)), shift1)
                end
                if has_t2
                    zq_s -= _ldexp_val(qa1_s * ψ_s, shift2)
                end
                s_e += wq_s[q_idx] * abs2(zq_s)
                s_p += wq_s[q_idx] * real(conj(ψ_s) * zq_s)
            end
            ml, el = frexp(lc)
            me, ee = frexp(s_e)
            energy_kinetic_x += ldexp((T(0.5) * ml) * me, el + ee + e_hx + 2 * e_z)
            mp, ep_sum = frexp(s_p)
            P_kin_x += ldexp(ml * mp, el + ep_sum + e_hx + eψ + e_z)
        else
            ψp_col = B1T * C[:, c]
            s_e = zero(T)
            s_p = zero(T)
            for q_idx in 1:Nq
                ψq = Ψ_q[q_idx, c]
                pq = ψp_col[q_idx]
                zq = Complex{T}(basis.hbar * imag(pq), -basis.hbar * real(pq)) - qA1 * ψq
                s_e += basis.wq[q_idx] * abs2(zq)
                s_p += basis.wq[q_idx] * real(conj(ψq) * zq)
            end
            energy_kinetic_x += (T(0.5) * lc) * s_e
            P_kin_x += lc * s_p
        end
    end
    return energy_kinetic_x, P_kin_x
end

function coadjoint_maxwell_invariants(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}}) where {T}
    _check_maxwell_shape(st, "coadjoint_maxwell_invariants")
    basis = st.basis
    C = st.U
    Λ = st.Λ
    p2_col = st.p2_col
    _, R_tot = size(C)
    Nq = length(basis.xq)

    Ψ_q, A2_q, is_scaled, _, _, mass, rhs_s, e_rhs,
    ϕ_s, ϕ_hat = _coadjoint_maxwell_spline_core(st)

    if is_scaled
        e_hx = exponent(basis.hx)
        K_s = SparseMatrixCSC(basis.K.m, basis.K.n, copy(basis.K.colptr),
            copy(basis.K.rowval), ldexp.(nonzeros(basis.K), e_hx))
        gauss_error = ldexp(norm(K_s * ϕ_s - rhs_s, Inf), e_rhs)
        e1_pot = ldexp(T(0.5) * dot(ϕ_s, rhs_s), 2 * e_rhs + e_hx)
    else
        gauss_error = norm(basis.K * ϕ_hat - rhs_s, Inf)
        e1_pot = T(0.5) * dot(ϕ_hat, rhs_s)
    end

    # Field energies
    energy_E1 = e1_pot + _scaled_abs2(T(0.5) * basis.L, st.E1_bar)
    energy_E2 = T(0.5) * dot(st.E2, basis.M * st.E2)
    KA2 = basis.K * st.A2
    energy_B3 = T(0.5) * dot(st.A2, KA2)

    # Longitudinal kinetic energy and momentum on quadrature nodes with -q * A1_bar shift
    energy_kinetic_x, P_kin_x = _spline_kinetic_x(basis, C, Ψ_q, Λ, st.q, st.A1_bar)
    MC = basis.M * C

    # Transverse kinetic energy and momentum with v2 = p2_col - q * A2_q
    energy_kinetic_y = zero(T)
    P_kin_y = zero(T)
    @inbounds for q_idx in 1:Nq
        wq_q = basis.wq[q_idx]
        qA2q = st.q * A2_q[q_idx]
        for c in 1:R_tot
            w_qc = wq_q * Λ[c] * abs2(Ψ_q[q_idx, c])
            v2 = p2_col[c] - qA2q
            P_kin_y += w_qc * v2
            energy_kinetic_y += _scaled_abs2(T(0.5) * w_qc, v2)
        end
    end

    # Slicewise purity Casimir, canonical p2 momentum, and M-orthonormality error
    purity_casimir, momentum_y_canonical, max_orthonormality_error = _slice_invariants(st, MC)

    momentum_x = P_kin_x + dot(st.E2, basis.D * st.A2)
    momentum_y_physical = P_kin_y + dot(ϕ_hat, KA2)
    energy = energy_kinetic_x + energy_kinetic_y + energy_E1 + energy_E2 + energy_B3

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_E1, energy_E2, energy_B3,
        energy, purity_casimir, momentum_x, momentum_y_canonical, momentum_y_physical,
        gauss_error, max_orthonormality_error)
end
