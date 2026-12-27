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

function _check_maxwell_basis(basis::AbstractCoadjointBasis)
    basis isa Union{CoadjointFourierBasis, CoadjointSplineBasis} || throw(ArgumentError(
        "CoadjointMaxwellState supports CoadjointFourierBasis and CoadjointSplineBasis; " *
        "got $(typeof(basis))"))
    return nothing
end

function _validate_maxwell_state(basis::AbstractCoadjointBasis{T},
        U::AbstractMatrix{<:Number}, Λ::AbstractVector{<:Real},
        p2_nodes::AbstractVector{<:Real}, p2_weights::AbstractVector{<:Real},
        slice_ranges::AbstractVector{<:AbstractUnitRange{<:Integer}},
        A2::AbstractVector{<:Real}, E2::AbstractVector{<:Real},
        q::Real, A1_bar::Real, E1_bar::Real) where {T <: AbstractFloat}
    _check_maxwell_basis(basis)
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
  - `U::Matrix{Complex{T}}` (`const`): ``N \times R_{\mathrm{tot}}`` horizontally concatenated
    orbital blocks;
  - `Λ::Vector{T}` (`const`): length-``R_{\mathrm{tot}}`` vector of non-negative orbital weights;
  - `p2_col::Vector{T}` (`const`): length-``R_{\mathrm{tot}}`` column-to-``p_2`` map;
  - `slice_ranges::Vector{UnitRange{Int}}` (`const`): contiguous column ranges per ``p_2`` slice;
  - `A1_bar::T`, `E1_bar::T`: uniform longitudinal vector potential and electric field;
  - `A2::Vector{T}`, `E2::Vector{T}` (`const`): length-``N`` transverse fields (nodal on Fourier,
    B-spline coefficients on Spline);
  - `losses` (`const`): the shares `(; rank, clipped, outside)` of `f0`, each of type `T`, that the
    constructor dropped, as [`CoadjointOrbitDistribution`](@ref) defines them.

The `const` vector fields `p2_nodes`, `p2_weights`, `p2_col`, and `slice_ranges` are read-only
structural metadata (with `p2_col` cached from `p2_nodes` and `slice_ranges`) and must not be
mutated in place after construction. `U`, `Λ`, `A2`, and `E2` cannot be rebound and are updated
in place; [`coadjoint_maxwell_fields`](@ref) and [`coadjoint_maxwell_invariants`](@ref) throw
`DimensionMismatch` if `Λ`, `A2`, or `E2` has been resized.

    CoadjointMaxwellState(basis, U, Λ, p2_nodes, p2_weights, slice_ranges, A2, E2;
        q = -one(T), A1_bar = zero(T), E1_bar = zero(T),
        losses = (; rank = 0, clipped = 0, outside = 0))

Direct constructor converting all mutable inputs to fresh arrays in `T` / `Complex{T}` and
deriving `p2_col` from `(p2_nodes, slice_ranges)`. Throws `DimensionMismatch` on shape
mismatches and `ArgumentError` on an unsupported `basis`, non-1-based arrays, invalid
`slice_ranges`, zero or non-finite `q`, negative `Λ`, non-positive `p2_weights`, or any
non-finite entry. It does not
check or enforce the orthonormality of the slice blocks: supply ``U_\ell^\dagger U_\ell = I`` on a
Fourier basis or ``U_\ell^\dagger M U_\ell = I`` on a spline basis when `Λ` is to hold the
spectrum of each slice.

    CoadjointMaxwellState(basis, f0, p2_domain, Np2, A2_init, E2_init;
        q = -one(T), A1_bar = zero(T), E1_bar = zero(T),
        rmax = length(basis), rtol = T(1e-10), rescale_mass = true)

Construct a positive coadjoint-orbit 1D2V Vlasov–Maxwell state from `f0(x, v1, v2)` on `Np2`
midpoint nodes in `p2_domain = (p2_lo, p2_hi)` and initial transverse fields `A2_init`,
`E2_init` (each either an `AbstractVector{<:Real}` of length `length(basis)` or a callable
`g(x)` sampled on Fourier nodes or ``L^2``-projected onto B-splines). `f0` takes the kinetic
velocity: each slice applies the exact shifts ``v_1 = p_1 - q \bar{A}_1``, with `A1_bar` for
``\bar{A}_1``, and ``v_2 = p_{2,\ell} - q A_2(x)``. Along ``v_1``, `f0` is sampled on the shifted
lattice ``[\min(\mathrm{basis.v}) - q \bar{A}_1, \max(\mathrm{basis.v}) - q \bar{A}_1]`` and mass
outside this window is dropped. It clips negative `f0` values to zero, and
truncates to `r_l = min(rmax, r_tol)` modes with optional mass rescaling. An identically zero or
non-positive slice keeps rank `1` with `Λ_l = [zero(T)]` and a canonical unit orthonormal
orbital. Throws `ArgumentError` for an unsupported `basis`, where `f0` returns a non-finite
value on the lattice, or where ``p - q A`` overflows in `T`.

In `losses`, `rank` compares the sums over all slices, and `outside` also counts the part of `f0`
that `p2_domain` cuts: it samples one more period of the ``v_1`` lattice and one more width of
`p2_domain` on each side. The constructor logs a warning for a loss above its bound.
"""
mutable struct CoadjointMaxwellState{T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}}
    const basis::BT
    const q::T
    const p2_nodes::Vector{T}
    const p2_weights::Vector{T}
    const U::Matrix{Complex{T}}
    const Λ::Vector{T}
    const p2_col::Vector{T}
    const slice_ranges::Vector{UnitRange{Int}}
    A1_bar::T
    E1_bar::T
    const A2::Vector{T}
    const E2::Vector{T}
    const losses::_CoadjointLosses{T}

    function CoadjointMaxwellState(basis::BT, U::AbstractMatrix{<:Number},
            Λ::AbstractVector{<:Real}, p2_nodes::AbstractVector{<:Real},
            p2_weights::AbstractVector{<:Real},
            slice_ranges::AbstractVector{<:AbstractUnitRange{<:Integer}},
            A2::AbstractVector{<:Real}, E2::AbstractVector{<:Real};
            q::Real = -one(T), A1_bar::Real = zero(T),
            E1_bar::Real = zero(T), losses::NamedTuple = _no_losses(T)) where {
            T <: AbstractFloat, BT <: AbstractCoadjointBasis{T}}
        q_T, p2n_T, p2w_T, U_T, Λ_T, p2_col, sr, A1_T,
        E1_T, A2_T, E2_T = _validate_maxwell_state(
            basis, U, Λ, p2_nodes, p2_weights, slice_ranges, A2, E2, q, A1_bar, E1_bar)
        losses_T = _validate_losses(T, losses, "CoadjointMaxwellState")
        return new{T, BT}(
            basis, q_T, p2n_T, p2w_T, U_T, Λ_T, p2_col, sr, A1_T, E1_T, A2_T, E2_T, losses_T)
    end
end

Base.eltype(::CoadjointMaxwellState{T}) where {T} = T
Base.size(st::CoadjointMaxwellState) = size(st.U)
Base.size(st::CoadjointMaxwellState, dim::Integer) = size(st.U, dim)

function _check_maxwell_shape(st::CoadjointMaxwellState, context::AbstractString)
    N = length(st.basis)
    R_tot = length(st.p2_col)
    length(st.Λ) == R_tot || throw(DimensionMismatch(
        "$context: st.Λ has length $(length(st.Λ)), expected $R_tot"))
    length(st.A2) == N || throw(DimensionMismatch(
        "$context: st.A2 has length $(length(st.A2)), expected $N"))
    length(st.E2) == N || throw(DimensionMismatch(
        "$context: st.E2 has length $(length(st.E2)), expected $N"))
    return nothing
end

# Solve the circulant mass system M c = b of a uniform periodic B-spline basis.
function _solve_M_circulant(basis::CoadjointSplineBasis{T}, b::Vector{T}) where {T}
    return real.(ifft(fft(Complex{T}.(b)) ./ basis.M_eig))
end

# L² projection onto the B-splines of values `q_vals` on the quadrature nodes.
function _spline_quad_load_and_solve(
        basis::CoadjointSplineBasis{T}, q_vals::Vector{T}) where {T}
    return _solve_M_circulant(basis, basis.B0 * (basis.wq .* q_vals))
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

# f0 at the position x and the kinetic velocity v = p - q A, with `qA1` and `qA2` the values of q A
function _kinetic_f0_value(
        f0, x::T, p1::T, p2::T, qA1::T, qA2::T) where {T <: AbstractFloat}
    v1 = p1 - qA1
    v2 = p2 - qA2
    isfinite(v1) && isfinite(v2) || throw(ArgumentError(
        "CoadjointMaxwellState: kinetic velocity p - q * A overflowed in $T"))
    f_raw = f0(x, v1, v2)
    fv = convert(T, f_raw)
    isfinite(fv) || throw(ArgumentError(
        "CoadjointMaxwellState: f0 returned non-finite value $f_raw at ($x, $v1, $v2)"))
    return fv
end

# `F` makes Julia specialise on f0, which this function only passes on.
function _build_maxwell_positive_factor(basis::CoadjointFourierBasis{T}, f0::F,
        p2l::T, w_l::T, q::T, A1_bar::T, A2::Vector{T}) where {T <: AbstractFloat, F}
    N = basis.N
    a = first(basis.domain)
    x = basis.x
    k = basis.k
    v = basis.v
    sqrt_vol = sqrt(basis.hx) * sqrt(basis.hv) * sqrt(w_l)
    A = zeros(Complex{T}, N, N)
    for m in 1:N
        km = k[m]
        for j in 1:N
            fv = _kinetic_f0_value(f0, x[j], v[m], p2l, q * A1_bar, q * A2[j])
            if fv > zero(T)
                A[j, m] = (sqrt_vol * sqrt(fv)) * cis(km * (x[j] - a))
            end
        end
    end
    return A
end

function _build_maxwell_positive_factor(basis::CoadjointSplineBasis{T}, f0::F,
        p2l::T, w_l::T, q::T, A1_bar::T, A2_q::Vector{T}) where {T <: AbstractFloat, F}
    N = basis.N
    Nq = length(basis.xq)
    a = first(basis.domain)
    xq = basis.xq
    wq = basis.wq
    k = basis.k
    v = basis.v
    sqrt_hvw = sqrt(basis.hv) * sqrt(w_l)
    # G = B0 * Phi_w, one velocity column at a time: column m of the Nq × N quadrature
    # block Phi_w lives only in phi_w, so the block is never stored whole.
    G = Matrix{Complex{T}}(undef, N, N)
    phi_w = Vector{Complex{T}}(undef, Nq)
    for m in 1:N
        km = k[m]
        for q_idx in 1:Nq
            fv = _kinetic_f0_value(f0, xq[q_idx], v[m], p2l, q * A1_bar, q * A2_q[q_idx])
            phi_w[q_idx] = fv > zero(T) ?
                           ((wq[q_idx] * sqrt_hvw) * sqrt(fv)) * cis(km * (xq[q_idx] - a)) :
                           zero(Complex{T})
        end
        mul!(view(G, :, m), basis.B0, phi_w)
    end
    return _apply_M_pow(basis, G, T(-0.5))
end

function CoadjointMaxwellState(basis::AbstractCoadjointBasis{T}, f0,
        p2_domain::Tuple{Real, Real}, Np2::Integer, A2_init, E2_init;
        q::Real = -one(T), A1_bar::Real = zero(T), E1_bar::Real = zero(T),
        rmax::Integer = length(basis), rtol::Real = T(1e-10),
        rescale_mass::Bool = true) where {T <: AbstractFloat}
    _check_maxwell_basis(basis)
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
    kept = total = zero(T)
    for l in 1:Np2_int
        U_raw = _build_maxwell_positive_factor(
            basis, f0, p2_nodes[l], p2_weights[l], q_T, A1_T, A2_eval)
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
            kept += sum(Λ_l)
            total += sum(Λ_all)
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
    x, w = _sampling_positions(basis)
    lattice = _lattice_losses(
        T, (j, p) -> w[j] * f0(x[j], p[1] - q_T * A1_T, p[2] - q_T * A2_eval[j]),
        eachindex(x), (basis.v, p2_nodes), (T(N) * basis.hv, p2_width))
    losses = _report_losses(T, "CoadjointMaxwellState", kept, total, lattice)
    return CoadjointMaxwellState(
        basis, U, Λ, p2_nodes, p2_weights, slice_ranges, A2, E2;
        q = q_T, A1_bar = A1_T, E1_bar = E1_T, losses)
end

function _max_gram_error(G_ov::Matrix{Complex{T}}) where {T <: AbstractFloat}
    return maximum(
        I -> abs(G_ov[I] - (I[1] == I[2] ? one(Complex{T}) : zero(Complex{T}))),
        CartesianIndices(G_ov))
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
        Λ_l = Λ[rng]
        G_ov_l = Matrix{Complex{T}}(adjoint(U_l) * UR_l)
        # Tr((G_ov_l Λ_l)²) / (4π ħ w_l)
        purity_casimir += _purity_casimir(G_ov_l, Λ_l, hbar * st.p2_weights[l])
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
    N = basis.N
    n = Vector{T}(undef, N)
    ϕ = Vector{T}(undef, N)
    n_hat = Vector{Complex{T}}(undef, N)
    ϕ_hat = Vector{Complex{T}}(undef, N)
    _coadjoint_density_potential!(
        n, ϕ, Vector{Complex{T}}(undef, N), n_hat, ϕ_hat, basis, st.U, st.Λ)
    ϕ .*= st.q
    ϕ_hat .*= st.q
    E1 = real.(ifft((-im .* basis.k) .* ϕ_hat)) .+ st.E1_bar
    kA2 = basis.k .* fft(Complex{T}.(st.A2))
    B3 = real.(ifft(im .* kA2))
    return n, ϕ_hat, ϕ, E1, kA2, B3
end

function _coadjoint_maxwell_spline_core(
        st::CoadjointMaxwellState{T, <:CoadjointSplineBasis{T}}) where {T}
    basis = st.basis
    N = basis.N
    Nq = length(basis.xq)
    Ψ_q = Matrix{Complex{T}}(undef, Nq, size(st.U, 2))
    b_load = Vector{T}(undef, N)
    rhs_pois = Vector{T}(undef, N)
    ϕ = Vector{T}(undef, N)
    _coadjoint_density_potential!(Ψ_q, Vector{T}(undef, Nq), b_load, rhs_pois, ϕ,
        Vector{Complex{T}}(undef, N), basis, st.U, st.Λ)
    rhs_pois .*= st.q
    ϕ .*= st.q
    A2_q = Vector{T}(basis.B0T * st.A2)
    return Ψ_q, A2_q, b_load, rhs_pois, ϕ
end

@doc raw"""
    coadjoint_maxwell_fields(st::CoadjointMaxwellState{T})

Evaluate the electromagnetic fields and moments of `st` in precision `T`, returning
`(; n, ϕ, E1, E2, B3, J2)` where every field is a `Vector{T}` of length `length(st.basis)`.

On [`CoadjointFourierBasis`](@ref), returns nodal density `n`, zero-mean periodic Poisson
potential `ϕ` solving ``-\partial_x^2 \phi = q(n - \bar{n})``, longitudinal electric field
``E_1 = -\partial_x \phi + \bar{E}_1``, copied transverse field `E2`, magnetic field
``B_3 = \partial_x A_2``, and nodal transverse current density `J2`. The derivative of the
Fourier Nyquist mode of ``\phi`` and ``A_2`` vanishes at every node, so this mode contributes
nothing to the nodal `E1` and `B3`; [`coadjoint_maxwell_invariants`](@ref) includes it with its
full weight. On [`CoadjointSplineBasis`](@ref), returns ``L^2``-projected B-spline coefficients
for `n` and `J2`, Galerkin Poisson potential coefficients `ϕ`, copied `E2`, and nodal `E1` and
`B3` evaluated at the uniform nodes ``x_j = a + (j - 1) h_x`` via `evaluate_all!`.

Evaluates in plain `T` arithmetic and does not rescale intermediate quantities, so a state whose
orbitals, weights, or fields approach `floatmin(T)` or `floatmax(T)` can underflow or overflow.
"""
function coadjoint_maxwell_fields(
        st::CoadjointMaxwellState{T, <:CoadjointFourierBasis{T}}) where {T}
    _check_maxwell_shape(st, "coadjoint_maxwell_fields")
    basis = st.basis
    U = st.U
    Λ = st.Λ
    p2_col = st.p2_col
    N, R_tot = size(U)
    n, _, ϕ, E1, _, B3 = _coadjoint_maxwell_fourier_core(st)

    q_hx = st.q / basis.hx
    J2 = Vector{T}(undef, N)
    @inbounds for j in 1:N
        qA2j = st.q * st.A2[j]
        s = zero(T)
        for c in 1:R_tot
            s += (Λ[c] * abs2(U[j, c])) * (p2_col[c] - qA2j)
        end
        J2[j] = q_hx * s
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

    Ψ_q, A2_q, b_load, _, ϕ_hat = _coadjoint_maxwell_spline_core(st)
    n = _solve_M_circulant(basis, b_load)

    j2_q = Vector{T}(undef, Nq)
    @inbounds for q_idx in 1:Nq
        qA2q = st.q * A2_q[q_idx]
        s = zero(T)
        for c in 1:R_tot
            s += (Λ[c] * abs2(Ψ_q[q_idx, c])) * (p2_col[c] - qA2q)
        end
        j2_q[q_idx] = st.q * s
    end
    J2 = _spline_quad_load_and_solve(basis, j2_q)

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
        ϕ_hat::Vector{Complex{T}}, kA2::Vector{Complex{T}}) where {T <: AbstractFloat}
    s = zero(T)
    @inbounds for m in 1:(basis.N)
        s += real(conj(basis.k[m] * ϕ_hat[m]) * kA2[m])
    end
    return (basis.hx / T(basis.N)) * s
end

@doc raw"""
    coadjoint_maxwell_invariants(st::CoadjointMaxwellState{T})

Compute the exact operator invariants of `st` in precision `T`, returning a `NamedTuple` with
fields `mass`, `energy_kinetic_x`, `energy_kinetic_y`, `energy_E1`, `energy_E2`, `energy_B3`,
`energy`, `purity_casimir`, `momentum_x`, `momentum_y_canonical`, `momentum_y_physical`, and
`max_orthonormality_error`, each of type `T`.

Satisfies `energy == energy_kinetic_x + energy_kinetic_y + energy_E1 + energy_E2 + energy_B3`,
and returns `purity_casimir`
``= \sum_\ell \operatorname{Tr}((G_{\mathrm{ov},\ell}\operatorname{diag}(\Lambda_\ell))^2) / (4\pi\hbar w_\ell)``.

On [`CoadjointFourierBasis`](@ref), each Fourier mode ``m`` of the transverse pair, the Nyquist
mode included, contributes
``\frac{h_x}{2N}\left(|\hat{E}_{2,m}|^2 + k_m^2 |\hat{A}_{2,m}|^2\right)`` to
`energy_E2 + energy_B3`, with ``k_m`` from `basis.k`. This is the quadratic form that an exact
rotation of each mode ``(\hat{A}_{2,m}, \hat{E}_{2,m})`` at frequency ``|k_m|`` conserves.
`energy_E1` and `momentum_y_physical` use the same `basis.k` and `basis.G_hat`, so
they include the Nyquist mode too; it contributes nothing to `momentum_x`. The nodal `E1` and `B3`
of [`coadjoint_maxwell_fields`](@ref) cannot represent the Nyquist mode, so `energy_B3` can exceed
``\frac{h_x}{2}\sum_j B_{3,j}^2``.

Evaluates in plain `T` arithmetic and does not rescale intermediate quantities, so a state whose
orbitals, weights, or fields approach `floatmin(T)` or `floatmax(T)` can underflow or overflow.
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

    n, ϕ_hat, ϕ, _, kA2, B3 = _coadjoint_maxwell_fourier_core(st)

    mass = basis.hx * sum(n)

    # Field energies
    energy_E1 = T(0.5) * st.q * basis.hx * dot(n, ϕ) + T(0.5) * basis.L * st.E1_bar^2
    energy_E2 = T(0.5) * basis.hx * sum(abs2, st.E2)
    energy_B3 = T(0.5) * (basis.hx * invN) * sum(abs2, kA2)

    # Longitudinal kinetic energy and momentum with -q * A1_bar shift
    Uk = fft(U, 1)
    qA1 = st.q * st.A1_bar
    energy_kinetic_x = zero(T)
    P_kin_x = zero(T)
    @inbounds for c in 1:R_tot
        lc = Λ[c] * invN
        for m in 1:N
            w_mc = lc * abs2(Uk[m, c])
            vm = basis.v[m] - qA1
            energy_kinetic_x += (T(0.5) * w_mc) * (vm * vm)
            P_kin_x += w_mc * vm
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
            energy_kinetic_y += (T(0.5) * w_jc) * (v2 * v2)
        end
    end

    # Slicewise purity Casimir, canonical p2 momentum, and orthonormality error
    purity_casimir, momentum_y_canonical, max_orthonormality_error = _slice_invariants(st, U)

    momentum_x = P_kin_x + basis.hx * dot(st.E2, B3)
    momentum_y_physical = P_kin_y + _fourier_em_momentum_y(basis, ϕ_hat, kA2)
    energy = energy_kinetic_x + energy_kinetic_y + energy_E1 + energy_E2 + energy_B3

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_E1, energy_E2, energy_B3,
        energy, purity_casimir, momentum_x, momentum_y_canonical, momentum_y_physical,
        max_orthonormality_error)
end

function _spline_kinetic_x(basis::CoadjointSplineBasis{T},
        C::Matrix{Complex{T}}, Ψ_q::Matrix{Complex{T}},
        Λ::Vector{T}, q::T, A1_bar::T) where {T <: AbstractFloat}
    _, R_tot = size(C)
    Nq = length(basis.xq)
    B1T = SparseMatrixCSC(transpose(basis_values(basis.quadrature, 1)))
    Ψp_q = B1T * C
    qA1 = q * A1_bar

    # z = -iħ ∂_x ψ - q A1_bar ψ on the quadrature nodes
    energy_kinetic_x = zero(T)
    P_kin_x = zero(T)
    @inbounds for c in 1:R_tot
        s_e = zero(T)
        s_p = zero(T)
        for q_idx in 1:Nq
            ψq = Ψ_q[q_idx, c]
            pq = Ψp_q[q_idx, c]
            zq = Complex{T}(basis.hbar * imag(pq), -basis.hbar * real(pq)) - qA1 * ψq
            s_e += basis.wq[q_idx] * abs2(zq)
            s_p += basis.wq[q_idx] * real(conj(ψq) * zq)
        end
        energy_kinetic_x += (T(0.5) * Λ[c]) * s_e
        P_kin_x += Λ[c] * s_p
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

    Ψ_q, A2_q, b_load, rhs_pois, ϕ_hat = _coadjoint_maxwell_spline_core(st)
    mass = sum(b_load)

    # Field energies
    energy_E1 = T(0.5) * dot(ϕ_hat, rhs_pois) + T(0.5) * basis.L * st.E1_bar^2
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
            energy_kinetic_y += (T(0.5) * w_qc) * (v2 * v2)
        end
    end

    # Slicewise purity Casimir, canonical p2 momentum, and M-orthonormality error
    purity_casimir, momentum_y_canonical, max_orthonormality_error = _slice_invariants(st, MC)

    momentum_x = P_kin_x + dot(st.E2, basis.D * st.A2)
    momentum_y_physical = P_kin_y + dot(ϕ_hat, KA2)
    energy = energy_kinetic_x + energy_kinetic_y + energy_E1 + energy_E2 + energy_B3

    return (; mass, energy_kinetic_x, energy_kinetic_y, energy_E1, energy_E2, energy_B3,
        energy, purity_casimir, momentum_x, momentum_y_canonical, momentum_y_physical,
        max_orthonormality_error)
end
