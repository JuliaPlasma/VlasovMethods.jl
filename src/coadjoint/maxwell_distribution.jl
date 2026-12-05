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

    CoadjointMaxwellState(basis, U, Λ, p2_nodes, p2_weights, slice_ranges, A2, E2;
        q = -one(T), A1_bar = zero(T), E1_bar = zero(T))

Direct constructor converting all mutable inputs to fresh arrays in `T` / `Complex{T}` and
deriving `p2_col` from `(p2_nodes, slice_ranges)`. Throws `DimensionMismatch` on shape
mismatches and `ArgumentError` on non-1-based arrays, invalid `slice_ranges`, zero or
non-finite `q`, negative `Λ`, non-positive `p2_weights`, or any non-finite entry.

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
        g, name::AbstractString) where {T <: AbstractFloat}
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
    b_load = basis.B0 * (basis.wq .* g_q)
    c = real.(ifft(fft(Complex{T}.(b_load)) ./ basis.M_eig))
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
    r = size(G_ov, 1)
    err = zero(T)
    @inbounds for b in 1:r
        for a in 1:r
            diff = a == b ? G_ov[a, b] - one(Complex{T}) : G_ov[a, b]
            d = abs(diff)
            if d > err
                err = d
            end
        end
    end
    return err
end

function _coadjoint_maxwell_fourier_core(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}}) where {T}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    N, R_tot = size(U)
    inv_hx = inv(basis.hx)

    n = Vector{T}(undef, N)
    n_c = Vector{Complex{T}}(undef, N)
    @inbounds for j in 1:N
        s = zero(T)
        for c in 1:R_tot
            s += Λ[c] * abs2(U[j, c])
        end
        nj = s * inv_hx
        n[j] = nj
        n_c[j] = Complex{T}(nj)
    end

    n_hat = fft(n_c)
    ϕ_hat = (st.q .* n_hat) .* basis.G_hat
    ϕ = real.(ifft(ϕ_hat))
    E1 = real.(ifft((-im .* basis.k) .* ϕ_hat)) .+ st.E1_bar
    A2_hat = fft(Complex{T}.(st.A2))
    B3 = real.(ifft((im .* basis.k) .* A2_hat))
    return n, ϕ_hat, ϕ, E1, A2_hat, B3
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

    w_n = Vector{T}(undef, Nq)
    @inbounds for q_idx in 1:Nq
        s = zero(T)
        for c in 1:R_tot
            s += Λ[c] * abs2(Ψ_q[q_idx, c])
        end
        w_n[q_idx] = basis.wq[q_idx] * s
    end

    b_load = Vector{T}(undef, N)
    mul!(b_load, basis.B0, w_n)
    n_bar = sum(b_load) / basis.L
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
    return Ψ_q, A2_q, b_load, rhs_pois, ϕ_hat
end

@doc raw"""
    coadjoint_maxwell_fields(st::CoadjointMaxwellState{T})

Evaluate the electromagnetic fields and moments of `st` in precision `T`, returning
`(; n, ϕ, E1, E2, B3, J2)` where every field is a `Vector{T}` of length `length(st.basis)`.

On [`CoadjointFourierBasis`](@ref), returns nodal density `n`, zero-mean periodic Poisson
potential `ϕ` solving ``-\partial_x^2 \phi = q(n - \bar{n})``, longitudinal electric field
``E_1 = -\partial_x \phi + \bar{E}_1``, copied transverse field `E2`, magnetic field
``B_3 = \partial_x A_2``, and nodal transverse current density `J2`. On
[`CoadjointSplineBasis`](@ref), returns ``L^2``-projected B-spline coefficients for `n` and `J2`,
Galerkin Poisson potential coefficients `ϕ`, copied `E2`, and nodal `E1` and `B3` evaluated at
the uniform nodes ``x_j = a + (j - 1) h_x`` via `evaluate_all!`.
"""
function coadjoint_maxwell_fields(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}}) where {T}
    basis = st.basis
    U = st.U
    Λ = st.Λ
    p2_col = st.p2_col
    N, R_tot = size(U)
    n, _, ϕ, E1, _, B3 = _coadjoint_maxwell_fourier_core(st)

    q_inv_hx = st.q * inv(basis.hx)
    J2 = Vector{T}(undef, N)
    @inbounds for j in 1:N
        qA2j = st.q * st.A2[j]
        s = zero(T)
        for c in 1:R_tot
            s += Λ[c] * (p2_col[c] - qA2j) * abs2(U[j, c])
        end
        J2[j] = q_inv_hx * s
    end
    E2 = copy(st.E2)
    return (; n, ϕ, E1, E2, B3, J2)
end

function coadjoint_maxwell_fields(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}}) where {T}
    basis = st.basis
    Λ = st.Λ
    p2_col = st.p2_col
    N, R_tot = size(st.U)
    Nq = length(basis.xq)

    Ψ_q, A2_q, b_load, _, ϕ_hat = _coadjoint_maxwell_spline_core(st)

    w_j2 = Vector{T}(undef, Nq)
    @inbounds for q_idx in 1:Nq
        qA2q = st.q * A2_q[q_idx]
        s = zero(T)
        for c in 1:R_tot
            s += Λ[c] * (p2_col[c] - qA2q) * abs2(Ψ_q[q_idx, c])
        end
        w_j2[q_idx] = basis.wq[q_idx] * (st.q * s)
    end
    J2_load = basis.B0 * w_j2
    n = real.(ifft(fft(Complex{T}.(b_load)) ./ basis.M_eig))
    J2 = real.(ifft(fft(Complex{T}.(J2_load)) ./ basis.M_eig))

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
    basis = st.basis
    U = st.U
    Λ = st.Λ
    p2_col = st.p2_col
    N, R_tot = size(U)
    invN = inv(T(N))

    n, ϕ_hat, ϕ, E1, A2_hat, B3 = _coadjoint_maxwell_fourier_core(st)

    mass = basis.hx * sum(n)
    n_bar = mass / basis.L

    # Discrete Poisson Gauss's law residual: max|-∂_x^2 ϕ - q (n - n_bar)|
    neg_d2ϕ = real.(ifft(Complex{T}[basis.k[m] * (basis.k[m] * ϕ_hat[m]) for m in 1:N]))
    gauss_error = zero(T)
    @inbounds for j in 1:N
        r_j = abs(neg_d2ϕ[j] - st.q * (n[j] - n_bar))
        if r_j > gauss_error
            gauss_error = r_j
        end
    end

    # Field energies
    energy_E1 = T(0.5) * st.q * basis.hx * dot(n, ϕ) + T(0.5) * basis.L * st.E1_bar^2
    energy_E2 = T(0.5) * basis.hx * dot(st.E2, st.E2)
    eb3_sum = zero(T)
    @inbounds for m in 1:N
        eb3_sum += abs2(basis.k[m] * A2_hat[m])
    end
    energy_B3 = T(0.5) * basis.hx * invN * eb3_sum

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
            energy_kinetic_x += lc * (T(0.5) * vm) * vm * a2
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
            energy_kinetic_y += w_jc * (T(0.5) * v2) * v2
        end
    end

    # Slicewise purity Casimir, canonical p2 momentum, and orthonormality error
    purity_casimir = zero(T)
    momentum_y_canonical = zero(T)
    max_orthonormality_error = zero(T)
    for (l, rng) in enumerate(st.slice_ranges)
        U_l = view(U, :, rng)
        Λ_l = st.Λ[rng]
        G_ov_l = Matrix{Complex{T}}(adjoint(U_l) * U_l)
        Λ_w = Λ_l .* inv(sqrt(st.p2_weights[l]))
        purity_casimir += _purity_casimir(G_ov_l, Λ_w, basis.hbar)
        momentum_y_canonical += st.p2_nodes[l] * sum(Λ_l)
        err_l = _max_gram_error(G_ov_l)
        if err_l > max_orthonormality_error
            max_orthonormality_error = err_l
        end
    end

    momentum_x = P_kin_x + basis.hx * dot(st.E2, B3)
    momentum_y_physical = P_kin_y - basis.hx * dot(E1, B3)
    energy = energy_kinetic_x + energy_kinetic_y + energy_E1 + energy_E2 + energy_B3

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_E1, energy_E2, energy_B3,
        energy, purity_casimir, momentum_x, momentum_y_canonical, momentum_y_physical,
        gauss_error, max_orthonormality_error)
end

function coadjoint_maxwell_invariants(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}}) where {T}
    basis = st.basis
    C = st.U
    Λ = st.Λ
    p2_col = st.p2_col
    _, R_tot = size(C)
    Nq = length(basis.xq)

    Ψ_q, A2_q, b_load, rhs_pois, ϕ_hat = _coadjoint_maxwell_spline_core(st)

    mass = sum(b_load)
    gauss_error = norm(basis.K * ϕ_hat - rhs_pois, Inf)

    # Field energies
    energy_E1 = T(0.5) * dot(ϕ_hat, rhs_pois) + T(0.5) * basis.L * st.E1_bar^2
    energy_E2 = T(0.5) * dot(st.E2, basis.M * st.E2)
    KA2 = basis.K * st.A2
    energy_B3 = T(0.5) * dot(st.A2, KA2)

    # Longitudinal kinetic energy and momentum with -q * A1_bar shift
    C_h = basis.hbar .* C
    KC_h = basis.K * C_h
    DC_h = basis.D * C_h
    MC = basis.M * C
    qA1 = st.q * st.A1_bar
    energy_kinetic_x = zero(T)
    P_kin_x = zero(T)
    @inbounds for c in 1:R_tot
        lc = Λ[c]
        p_c = real(-im * dot(view(C, :, c), view(DC_h, :, c)))
        m_c = real(dot(view(C, :, c), view(MC, :, c)))
        k_c = real(dot(view(C_h, :, c), view(KC_h, :, c)))
        P_kin_x += lc * (p_c - qA1 * m_c)
        energy_kinetic_x += lc * (T(0.5) * k_c - qA1 * p_c + (T(0.5) * qA1) * (qA1 * m_c))
    end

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
            energy_kinetic_y += w_qc * (T(0.5) * v2) * v2
        end
    end

    # Slicewise purity Casimir, canonical p2 momentum, and M-orthonormality error
    purity_casimir = zero(T)
    momentum_y_canonical = zero(T)
    max_orthonormality_error = zero(T)
    for (l, rng) in enumerate(st.slice_ranges)
        C_l = view(C, :, rng)
        MC_l = view(MC, :, rng)
        Λ_l = st.Λ[rng]
        G_ov_l = Matrix{Complex{T}}(adjoint(C_l) * MC_l)
        Λ_w = Λ_l .* inv(sqrt(st.p2_weights[l]))
        purity_casimir += _purity_casimir(G_ov_l, Λ_w, basis.hbar)
        momentum_y_canonical += st.p2_nodes[l] * sum(Λ_l)
        err_l = _max_gram_error(G_ov_l)
        if err_l > max_orthonormality_error
            max_orthonormality_error = err_l
        end
    end

    momentum_x = P_kin_x + dot(st.E2, basis.D * st.A2)
    momentum_y_physical = P_kin_y + dot(ϕ_hat, KA2)
    energy = energy_kinetic_x + energy_kinetic_y + energy_E1 + energy_E2 + energy_B3

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_E1, energy_E2, energy_B3,
        energy, purity_casimir, momentum_x, momentum_y_canonical, momentum_y_physical,
        gauss_error, max_orthonormality_error)
end
