@doc raw"""
    LowRankParityDistribution(dist::TensorSplineDistribution, rank::Tuple{Integer, Integer};
                              background = nothing)

Factorise the coefficients `F = dist.coefficients` on [`SplineFactorSpace`](@ref)`(dist)` at the
ranks `rank = (r⁺, r⁻)`, in the ``L^2`` inner products of the space, with
``M_x = U_x^\mathsf{T} U_x`` and ``M_v = U_v^\mathsf{T} U_v``. On a uniform velocity mesh of a
symmetric interval the reversal of the `nv` velocity coefficients is the reflection
``v \mapsto -v`` ([`VlasovMethods.reflect_v`](@ref)), so the parity of a coefficient vector is
that of its spline. `background = nothing` takes the x-mean of the even part of the
coefficients, ``f_{0,j} = \frac{1}{n_x} \sum_i (F_{ij} + F_{i, n_v + 1 - j}) / 2``, the
x-mean of ``f`` on the uniform periodic x-mesh; a given vector is converted to the element type
`T` of `dist` and replaced by ``(f_0 + \mathrm{reverse}(f_0)) / 2``. With
`(f⁺, f⁻) = `[`parity_split`](@ref)`(F, f0)`:

 1. the first columns of `plus.V` are an ``M_v``-orthonormal basis ``V_m`` of the ``L^2``
    projections of ``\{1, v^2\}``, then follow the leading right singular vectors of
    ``U_x (f^+ - f^+ M_v V_m V_m^\mathsf{T}) U_v^\mathsf{T}``, mapped by ``U_v^{-1}``,
    `r⁺ - 2` of them;
 2. `plus.X, plus.S = orthonormalize_x(space, f⁺ Mv V)`, so `plus.S` is upper triangular;
 3. `minus` is built the same way from ``f^-``, with the fixed mode ``v`` and `r⁻` columns.

Each basis comes from the Householder QR in the subspace of its parity: with `E` the sparse map
that copies `nh` half coefficients onto the rows `j` and `nv + 1 - j` with the sign of the parity,
`nh = cld(nv, 2)` for the even and `fld(nv, 2)` for the odd subspace (the middle row of an odd
`nv` belongs to the even one), and ``U_e`` the upper Cholesky factor of the subspace's mass
matrix ``E^\mathsf{T} M_v E``, the basis is ``E U_e^{-1} \tilde{Q}`` for the QR
``U_e B = \tilde{Q} R`` of the half rows `B` of the parity parts of the columns. So every column
of `plus.V` is even and of `minus.V` odd bit for bit, the bases are orthonormal in ``M_v``, and
the completion columns have their parity too. With full ranks,
`(min(nx, cld(nv, 2)), min(nx, fld(nv, 2)))` for `nx ≥ cld(nv, 2)`, the factors reproduce `F`
to round-off; at lower ranks they keep the density, the momentum and the kinetic-energy
coefficients `F Mv c` of `F` for the coefficients `c` of `1`, `v` and `v²`. The factorisation
forms dense `nx × nv` arrays, so it serves the start of a run, tests and diagnostics.

Throws an `ArgumentError` for a velocity basis that [`VlasovMethods.reflect_v`](@ref) refuses,
one that is not the clamped basis of a uniform mesh of a symmetric interval ``[-a, a]``; for a
background that is a matrix or neither `nothing` nor a vector, that is not even
(``10 \, \mathrm{eps}(T) \max |f_0|``), or that holds a `NaN` or an `Inf` in `T`; for
coefficients that hold a `NaN` or an `Inf`; and for `r⁺` outside `2:min(nx, cld(nv, 2))` or `r⁻`
outside `1:min(nx, fld(nv, 2))`. Throws a `DimensionMismatch` for a background of another length
than `nv`.
"""
function LowRankParityDistribution(
        dist::TensorSplineDistribution{T}, rank::Tuple{Integer, Integer};
        background = nothing) where {T}
    space = SplineFactorSpace(dist)
    nx, nv = size(space)
    F = dist.coefficients
    # the guard of the reflection: the clamped basis of a uniform mesh of [-a, a]
    reflect_v(space, zeros(T, nv))
    # the centred indices of the coefficients, symmetric by construction, as the velocities of
    # the shared checks of the background and the coefficients
    s = T.((1:nv) .- (nv + 1) / 2)
    f0 = _parity_checks(F, s, background, "the low-rank parity distribution",
        "the coefficients")
    _check_parity_ranks(rank, nx, nv)

    fp, fm = parity_split(F, f0)
    plus = _parity_factors(space, fp, +1, rank[1])
    minus = _parity_factors(space, fm, -1, rank[2])
    return LowRankParityDistribution(f0, plus, minus)
end

"""
    TensorSplineDistribution(Y::LowRankParityDistribution)

The [`TensorSplineDistribution`](@ref) of the coefficients
[`parity_merge`](@ref)`(Y.f0, X⁺ S⁺ V⁺ᵀ, X⁻ S⁻ V⁻ᵀ)` on the bases of the
[`SplineFactorSpace`](@ref) of `Y`. It forms the `nx × nv` array, so it serves tests and
diagnostics.
"""
function TensorSplineDistribution(Y::LowRankParityDistribution{
        T, <:SplineFactorSpace}) where {T}
    p, m = Y.plus, Y.minus
    space = p.space
    return TensorSplineDistribution(space.xbasis, space.vbasis,
        parity_merge(Y.f0, p.X * p.S * p.V', m.X * m.S * m.V'))
end

# The sparse map E (nv × nh) of the subspace of one parity, +1 even and -1 odd: E u copies u onto
# the rows j and nv + 1 - j with the sign of the parity. The middle row of an odd nv belongs to
# the even subspace alone.
function _half_map(::Type{T}, nv, parity) where {T}
    nh = parity > 0 ? cld(nv, 2) : fld(nv, 2)
    rows, cols, vals = Int[], Int[], T[]
    for j in 1:nh
        push!(rows, j)
        push!(cols, j)
        push!(vals, one(T))
        if nv + 1 - j != j
            push!(rows, nv + 1 - j)
            push!(cols, j)
            push!(vals, T(parity))
        end
    end
    return sparse(rows, cols, vals, nv, nh)
end

# An Mv-orthonormal basis [Vfix Vnew] of span [Vfix, A] in the subspace of the given parity, of at
# most the dimension of that subspace: V = E Q with Q = Ue⁻¹ Q̃ from the Householder QR of
# Ue [Vfix_h A_h], Ue the upper Cholesky factor of the subspace's mass matrix Eᵀ Mv E, and A_h the
# half rows of the parity part of A. `Vfix` is Mv-orthonormal, of that parity, and kept as it is
# in the leading columns. The space holds E and Ue, both sparse, so no nv × nv array forms and
# nothing is factorised here.
function _parity_basis(space::SplineFactorSpace{T}, Vfix::AbstractMatrix{T},
        A::AbstractMatrix{T}, parity) where {T}
    nv = size(space)[2]
    E, U = _half_factors(space, parity)
    nh = size(E, 2)
    m = size(Vfix, 2)
    B = hcat(Vfix[1:nh, :], (A[1:nh, :] .+ parity .* A[nv:-1:(nv + 1 - nh), :]) ./ 2)
    n = min(nh, size(B, 2))
    Q = UpperTriangular(U) \ Matrix(qr(U * B).Q)[:, 1:n]
    Q[:, 1:m] .= Vfix[1:nh, :]
    return E * Q
end

# the Mv-orthonormal fixed modes, from the L² projections of {1, v²} for the even part and of v
# for the odd part
function _parity_fixed_modes(space::SplineFactorSpace{T}, parity) where {T}
    q = space.vquadrature
    v = Vector{T}(quadrature_nodes(q))
    G = parity > 0 ? hcat(one.(v), v .^ 2) : reshape(v, :, 1)
    b = Matrix{T}(basis_values(q, 0) * (Vector{T}(quadrature_weights(q)) .* G))
    A = _mass_solve!(space.Uv, b)
    return _parity_basis(space, zeros(T, size(A, 1), 0), A, parity)
end

# the factors of the part f of the given parity at the rank r: the fixed modes, then the basis
# that the parity QR makes of the r - m leading right singular vectors of the part of f outside
# them in L², which completes the parity subspace where the singular values vanish
function _parity_factors(space::SplineFactorSpace, f, parity, r)
    (; Mv, Ux, Uv) = space
    Vm = _parity_fixed_modes(space, parity)
    m = size(Vm, 2)
    g = f - (f * (Mv * Vm)) * Vm'
    W = UpperTriangular(Uv) \ svd((Ux * g) * Uv').V[:, 1:(r - m)]
    V = _parity_basis(space, Vm, W, parity)
    X, S = orthonormalize_x(space, f * (Mv * V))
    return LowRankDistribution(space, X, S, V; nfixed = m)
end

# The truncation of f = K Vᵀ that keeps K[:, 1:m] V[:, 1:m]ᵀ, as the method for a grid space does,
# in the L² norm of the space: with V orthonormal in Mv, the L² norm of K Vᵀ is ‖Ux K‖_F, the rest
# is truncated by the SVD of Ux K⊥, and `tol` is relative to ‖Ux K‖_F. The last value is the norm
# of the dropped singular values.
function _truncate_keeping_moments(space::SplineFactorSpace, K::AbstractMatrix{T},
        V::AbstractMatrix{T}, nfixed; tol, minrank, rank) where {T}
    Ux = space.Ux
    ν = norm(Ux * K)
    isfinite(ν) || return nothing
    m = nfixed
    K⊥ = K[:, (m + 1):end]
    F = svd(Ux * K⊥)
    n = length(F.S)
    lo, hi = min(minrank - m, n), min(rank - m, n)
    # the whole tail is at most ‖f‖, so a tol ≥ 1 keeps the least rank; tol ν can be Inf ⋅ 0
    r = tol ≥ 1 ? lo : clamp(_least_rank(F.S, tol * ν), lo, hi)
    Q₁ = F.V[:, 1:r]
    X, S = orthonormalize_x(space, hcat(K[:, 1:m], K⊥ * Q₁))
    return X, S, hcat(V[:, 1:m], V[:, (m + 1):end] * Q₁), norm(view(F.S, (r + 1):n))
end

# Unweighted moment dual vectors `M` (`{1, v²}` for even, `{v}` for odd) and Gaussian-weighted
# macro basis `Ψ` (`w(v){1, v²}` for even, `w(v){v}` for odd) in the spline coefficient basis,
# written whole into the `nv × 2` or `nv × 1` arrays `M` and `Ψ`.
function _weighted_moment_bases!(M, Ψ, space::SplineFactorSpace{T}, parity, σ::T) where {T}
    q = space.vquadrature
    v = Vector{T}(quadrature_nodes(q))
    wv = Vector{T}(quadrature_weights(q))
    B0 = basis_values(q, 0)
    w = exp.(-(v .^ 2) ./ (2 * σ^2))
    if parity > 0
        G_M = hcat(one.(v), v .^ 2)
        G_Ψ = hcat(w, (v .^ 2) .* w)
    else
        G_M = reshape(v, :, 1)
        G_Ψ = reshape(v .* w, :, 1)
    end
    _mass_solve!(space.Uv, mul!(M, B0, wv .* G_M))
    _mass_solve!(space.Uv, mul!(Ψ, B0, wv .* G_Ψ))
    return _parity_part!(M, parity), _parity_part!(Ψ, parity)
end

# the rows j and nv + 1 - j of A replaced by (A[j] + parity A[nv + 1 - j]) / 2 and its mirror, the
# part of the given parity, in place
function _parity_part!(A, parity)
    n = size(A, 1)
    for c in axes(A, 2), j in 1:cld(n, 2)

        a, b = A[j, c], A[n + 1 - j, c]
        A[j, c] = (a + parity * b) / 2
        A[n + 1 - j, c] = (b + parity * a) / 2
    end
    return A
end

# The closed space of a spline state: the Mx-orthonormal basis of [X̂ 1 G X̂], with 1 the
# coefficients of the constant (the periodic basis is a partition of unity) and G X̂ the potentials
# of the columns of X̂ as densities, in the convention of the spline model.
function _closed_space(space::SplineFactorSpace{T}, X̂,
        w::SplineLowRankFields1D1V{T}) where {T}
    nx = size(space)[1]
    GX̂ = similar(X̂)
    ϕ = Vector{T}(undef, nx)
    for c in axes(X̂, 2)
        GX̂[:, c] .= _spline_density_potential!(ϕ, X̂[:, c], w)
    end
    return _basis_x(space, hcat(X̂, ones(T, nx), GX̂))
end

# The velocity range of the spline field: Mv⁻¹ times the five families q1, r1 (the term ϕ ⊗ 1)
# and p2, q2, r2 (the term 1 ⊗ v²/2) of the v-integrals of the averaged form, with the test
# functions ψⱼ and the factor V. For any x factor K and potential ϕ, the rows of the field of
# K Vᵀ lie in the span of these columns. They are written into an nv × 5 size(V, 2) array of the
# store of `w`, one block per family, in the order q1, r1, p2, q2, r2.
function _velocity_range!(w::SplineLowRankFields1D1V, V)
    nq, k = size(w.Ψ0, 1), size(V, 2)
    f0 = mul!(_buffer!(w, :velocity_range_f0, nq, k), w.Ψ0, V)
    f1 = mul!(_buffer!(w, :velocity_range_f1, nq, k), w.Ψ1, V)
    R = _buffer!(w, :velocity_range, size(V, 1), 5k)
    for (b, I) in enumerate(_v_integrals!(w, w.Ψ0, w.Ψ1, f0, f1))
        R[:, ((b - 1) * k + 1):(b * k)] .= I
    end
    return _mass_solve!(w.space.Uv, R)
end

# the potential of 1 ⊗ f0 + K Vᵀ
function _parity_potential(field::SplineLowRankFields1D1V{T}, f0, K, V) where {T}
    nx = size(K, 1)
    return _potential!(Vector{T}(undef, nx), hcat(ones(T, nx), K), hcat(f0, V), field)
end
