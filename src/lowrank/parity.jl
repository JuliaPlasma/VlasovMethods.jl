@doc raw"""
    LowRankParityDistribution{T, ST}

A 1D1V distribution function on a velocity grid symmetric about 0 in the parity form

```math
f = 1 \otimes f_0 + f^+ + f^- , \qquad
f^+ = X^+ S^+ (V^+)^\mathsf{T} , \qquad f^- = X^- S^- (V^-)^\mathsf{T} ,
```

a `DistributionFunction{T, 1, 1}`, the state of [`LowRankParitySplitting`](@ref) and
[`LowRankParityMidpoint`](@ref). Its fields:

  - `f0`, the even background, a `Vector{T}` over the `nv` velocity nodes;
  - `plus`, the [`LowRankDistribution`](@ref) of the even part ``f^+``: every column of `V` is
    even; on construction and after a `truncation = :unweighted` step, `nfixed = 2` and the
    first two columns of `V` span ``\{1, v^2\}``, whereas a `truncation = :weighted` step
    stores `nfixed = 0` (the leading columns hold the orthonormalised Gaussian-weighted macro
    modes rather than ``\{1, v^2\}``);
  - `minus`, the [`LowRankDistribution`](@ref) of the odd part ``f^-``: every column of `V` is
    odd; on construction and after a `truncation = :unweighted` step, `nfixed = 1` and the
    first column of `V` is ``\pm v / \|v\|``, whereas a `truncation = :weighted` step stores
    `nfixed = 0` (the leading column holds the orthonormalised Gaussian-weighted macro mode
    rather than ``v``).

The parity of a column holds bit for bit: `V[j, :] == V[nv + 1 - j, :]` in `plus` and
`V[j, :] == -V[nv + 1 - j, :]` in `minus`. `size(Y)` is `(nx, nv)` and `eltype(Y)` is `T`. On a
[`SplineFactorSpace`](@ref), the state of the factorisation of a
[`TensorSplineDistribution`](@ref), `f0` and the columns of `V` are coefficient vectors of the
`nv` velocity splines, and the fixed modes span the ``L^2`` projections of ``\{1, v^2\}`` and
``v``.

    LowRankParityDistribution(dist::GridDistribution, rank::Tuple{Integer, Integer};
                              background = nothing)

Factorise the node values `f = dist.values` on [`GridFactorSpace`](@ref)`(dist)` at the ranks
`rank = (r⁺, r⁻)`. `background = nothing` takes the x-mean of the even part of `f`,
``f_{0,j} = \frac{1}{n_x} \sum_i (f_{ij} + f_{i, n_v + 1 - j}) / 2``; a given vector is
replaced by ``(f_0 + \mathrm{reverse}(f_0)) / 2``. With
`(f⁺, f⁻) = `[`parity_split`](@ref)`(f, f0)` and ``h_x``, ``h_v`` the steps of the grid:

 1. the first columns of `plus.V` are the weighted orthonormal basis ``V_m`` of
    ``\{1, v^2\}``, then follow the leading right singular vectors of
    ``\sqrt{h_x h_v} (f^+ - h_v f^+ V_m V_m^\mathsf{T})``, `r⁺ - 2` of them, so that the
    vectors of vanishing singular values complete the even basis to `r⁺` columns;
 2. `plus.X, plus.S = orthonormalize_x(space, h_v f⁺ V)`, so `plus.S` is upper triangular;
 3. `minus` is built the same way from ``f^-``, with the fixed mode ``v`` and `r⁻` columns.

Each basis comes from the weighted Householder QR on the half grid of its parity: the rows
``j \le \lceil n_v / 2 \rceil`` with the weight ``2 h_v``, ``h_v`` on the middle row of an odd
`nv`, for an even basis, and the rows ``j \le \lfloor n_v / 2 \rfloor`` with the weight
``2 h_v`` for an odd basis, mirrored onto the other half. So the completion columns have their
parity too. With full ranks, `(min(nx, cld(nv, 2)), min(nx, fld(nv, 2)))` for `nx ≥ cld(nv, 2)`,
the factors reproduce `f` to round-off; at lower ranks they keep the density, the momentum and
the kinetic energy of `f` at every x node.

Throws an `ArgumentError` for a v-grid that is not symmetric,
``|v_j + v_{n_v + 1 - j}| > 10 \, \mathrm{eps}(T) \max(|v_1|, |v_{n_v}|)`` for some ``j``; for a
background that is a matrix or neither `nothing` nor a vector, that is not even
(``10 \, \mathrm{eps}(T) \max |f_0|``), or that holds a `NaN` or an `Inf`; for values that hold
a `NaN` or an `Inf`; and for `r⁺` outside `2:min(nx, cld(nv, 2))` or `r⁻` outside
`1:min(nx, fld(nv, 2))`. Throws a `DimensionMismatch` for a background of another length than `nv`.
The velocity-grid, values, and background checks run before the rank checks.
"""
struct LowRankParityDistribution{T, ST <: AbstractFactorSpace{T}} <:
       DistributionFunction{T, 1, 1}
    f0::Vector{T}
    plus::LowRankDistribution{T, ST}
    minus::LowRankDistribution{T, ST}
end

function LowRankParityDistribution(
        dist::GridDistribution{T}, rank::Tuple{Integer, Integer};
        background = nothing) where {T}
    space = GridFactorSpace(dist)
    nx, nv = size(space)
    values = dist.values
    f0 = _parity_checks(values, space.v, background, "the low-rank parity distribution",
        "the values")
    _check_parity_ranks(rank, nx, nv)

    fp, fm = parity_split(values, f0)
    plus = _parity_factors(space, fp, +1, rank[1])
    minus = _parity_factors(space, fm, -1, rank[2])
    return LowRankParityDistribution(f0, plus, minus)
end

# the ranks (r⁺, r⁻) of the two parts, at most the dimensions of the x-space and of the even and
# the odd subspace of the velocity space
function _check_parity_ranks(rank, nx, nv)
    r⁺max, r⁻max = min(nx, cld(nv, 2)), min(nx, fld(nv, 2))
    2 ≤ rank[1] ≤ r⁺max || throw(ArgumentError(
        "the rank $(rank[1]) of f⁺ is not in 2:$r⁺max for nx = $nx and nv = $nv"))
    1 ≤ rank[2] ≤ r⁻max || throw(ArgumentError(
        "the rank $(rank[2]) of f⁻ is not in 1:$r⁻max for nx = $nx and nv = $nv"))
    return nothing
end

# The docstring of `invariants` is in `src/lowrank/integrator.jl`. The state is K Wᵀ with
# K = [1 X⁺S⁺ X⁻S⁻] and W = [f0 V⁺ V⁻]; the constant has the coefficients 1 in the spline basis too.
function invariants(field::Union{LowRankFields1D1V, SplineLowRankFields1D1V},
        Y::LowRankParityDistribution{T}) where {T}
    p, m = Y.plus, Y.minus
    _check_field_workspace(p.space, field, "invariants")
    K = hcat(ones(T, size(Y)[1]), p.X * p.S, m.X * m.S)
    return (; _factored_invariants(field, p.space, K, hcat(Y.f0, p.V, m.V))...,
        discarded = hypot(p.discarded, m.discarded))
end

Base.eltype(::LowRankParityDistribution{T}) where {T} = T
Base.size(Y::LowRankParityDistribution) = size(Y.plus)

"""
    GridDistribution(Y::LowRankParityDistribution)

The [`GridDistribution`](@ref) of the values
[`parity_merge`](@ref)`(Y.f0, X⁺ S⁺ V⁺ᵀ, X⁻ S⁻ V⁻ᵀ)` on the grid of the [`GridFactorSpace`](@ref)
of `Y`. It forms the `nx × nv` array, so it serves tests and diagnostics.
"""
function GridDistribution(Y::LowRankParityDistribution{T, <:GridFactorSpace}) where {T}
    p, m = Y.plus, Y.minus
    space = p.space
    return GridDistribution(space.x, space.v,
        parity_merge(Y.f0, p.X * p.S * p.V', m.X * m.S * m.V'))
end

# An orthonormal basis [Vfix Vnew] of span [Vfix, A] in the subspace of the given parity, +1 even
# and -1 odd, of at most the dimension of that subspace: the parity part of A, weighted on the
# half grid so that the sum over the half grid is the rectangle rule of the whole grid, by the
# Householder QR, mirrored onto the other half. `Vfix` is orthonormal, of that parity, and kept
# as it is in the leading columns.
function _parity_basis(space::GridFactorSpace, Vfix::AbstractMatrix{T},
        A::AbstractMatrix{T}, parity) where {T}
    nv, hv = length(space.v), step(space.v)
    nh = parity > 0 ? cld(nv, 2) : fld(nv, 2)
    m, k = size(Vfix, 2), size(Vfix, 2) + size(A, 2)
    s = [sqrt(hv * (2j == nv + 1 ? one(T) : T(2))) for j in 1:nh]
    C = Matrix{T}(undef, nh, k)
    for j in 1:nh
        for c in 1:m
            C[j, c] = s[j] * Vfix[j, c]
        end
        for c in axes(A, 2)
            C[j, m + c] = s[j] * (A[j, c] + parity * A[nv + 1 - j, c]) / 2
        end
    end
    n = min(nh, k)
    V = zeros(T, nv, n)
    V[:, 1:m] .= Vfix
    Q = Matrix(qr(C).Q)
    for c in (m + 1):n, j in 1:nh

        V[j, c] = Q[j, c] / s[j]
    end
    return _mirror!(V, parity)
end

# Rows nv + 1 - j of V set to the parity times rows j ≤ nv/2. A product `V Q` of a basis of one
# parity has that parity in exact arithmetic, and its rows j and nv + 1 - j round alike only where
# the BLAS sums them alike; the copy makes the parity exact. The middle row of an odd basis on an
# odd nv is zero in every input, and so in every product.
function _mirror!(V, parity)
    nv = size(V, 1)
    for j in 1:fld(nv, 2)
        V[nv + 1 - j, :] .= parity .* view(V, j, :)
    end
    return V
end

# the weighted orthonormal fixed modes: {1, v²} for the even part, v for the odd part
function _parity_fixed_modes(space::GridFactorSpace{T}, parity) where {T}
    v = collect(space.v)
    A = parity > 0 ? hcat(ones(T, length(v)), v .^ 2) : reshape(v, :, 1)
    return _parity_basis(space, zeros(T, length(v), 0), A, parity)
end

# the factors of the part f of the given parity at the rank r: the fixed modes, then the basis that
# the half-grid QR makes of the r - m leading right singular vectors of the part of f outside
# them, which completes the parity subspace where the singular values vanish
function _parity_factors(space::GridFactorSpace, f, parity, r)
    hx, hv = step(space.x), step(space.v)
    Vm = _parity_fixed_modes(space, parity)
    m = size(Vm, 2)
    g = f - (hv .* (f * Vm)) * Vm'
    V = _parity_basis(space, Vm, svd(sqrt(hx * hv) .* g).V[:, 1:(r - m)] ./ sqrt(hv), parity)
    X, S = orthonormalize_x(space, hv .* (f * V))
    return LowRankDistribution(space, X, S, V; nfixed = m)
end

@doc raw"""
    _truncate_keeping_moments(space, K, V, nfixed; tol, minrank, rank)

The truncation of ``f = K V^\mathsf{T}``, with `V` orthonormal in the weighted product of
`space` and its first `m = nfixed` columns the fixed modes, that keeps the projection
``K_{:, 1:m} V_{:, 1:m}^\mathsf{T}`` of ``f`` onto ``L^2_x \otimes \mathrm{span}\, V_{:, 1:m}``
exactly. The rest ``K_\perp V_\perp^\mathsf{T}`` is truncated by the weighted SVD
``\sqrt{h_x} K_\perp = U \Sigma Q^\mathsf{T}`` to ``r_1 - m`` columns, with
`r₁ = clamp(r*, minrank, rank)`, capped at `m` plus the number of singular values, and `r*` the
least `r ≥ m` with ``(\sum_{j > r - m} \sigma_j^2)^{1/2} \le`` `tol` ``\|f\|``,
``\|f\| = \sqrt{h_x} \|K\|_F``: `tol` is relative to the norm of `f`. The whole tail is at most
``\|f\|``, so a `tol ≥ 1`, `Inf` included, gives `r₁ = minrank` with the same cap.

Returns `(X, S, V′, δ)`: `X, S = orthonormalize_x(space, [K[:, 1:m]  K⊥ Q₁])`, so `S` is upper
triangular, `V′ = [V[:, 1:m]  V⊥ Q₁]`, and `δ` the norm of the dropped singular values, which is
``\|f - X S V'^\mathsf{T}\|``. So ``X S V'^\mathsf{T} h_v V_{:, 1:m} = K_{:, 1:m}`` to round-off.
Returns `nothing` when ``\|f\|`` is not finite: when `K` holds a `NaN` or an `Inf`, or when its
entries are finite and its norm overflows.
"""
function _truncate_keeping_moments(space::GridFactorSpace, K::AbstractMatrix{T},
        V::AbstractMatrix{T}, nfixed; tol, minrank, rank) where {T}
    hx = step(space.x)
    ν = sqrt(hx) * norm(K)
    isfinite(ν) || return nothing
    m = nfixed
    K⊥ = K[:, (m + 1):end]
    F = svd(sqrt(hx) .* K⊥)
    n = length(F.S)
    lo, hi = min(minrank - m, n), min(rank - m, n)
    # the whole tail is at most ‖f‖, so a tol ≥ 1 keeps the least rank; tol ν can be Inf ⋅ 0
    r = tol ≥ 1 ? lo : clamp(_least_rank(F.S, tol * ν), lo, hi)
    Q₁ = F.V[:, 1:r]
    X, S = orthonormalize_x(space, hcat(K[:, 1:m], K⊥ * Q₁))
    return X, S, hcat(V[:, 1:m], V[:, (m + 1):end] * Q₁), norm(view(F.S, (r + 1):n))
end

# Unweighted moment dual vectors `M` (`{1, v²}` for even, `{v}` for odd) and Gaussian-weighted
# macro basis `Ψ` (`w(v){1, v²}` for even, `w(v){v}` for odd) with `w(v) = exp(-v² / (2 σ²))`,
# written whole into the `nv × 2` or `nv × 1` arrays `M` and `Ψ`.
function _weighted_moment_bases!(M, Ψ, space::GridFactorSpace{T}, parity, σ::T) where {T}
    v = space.v
    for j in eachindex(v)
        vj = T(v[j])
        wj = exp(-(vj^2) / (2 * σ^2))
        if parity > 0
            M[j, 1], M[j, 2] = one(T), vj^2
            Ψ[j, 1], Ψ[j, 2] = wj, (vj^2) * wj
        else
            M[j, 1], Ψ[j, 1] = vj, vj * wj
        end
    end
    return M, Ψ
end

# Weighted macro-micro truncation of `f = K Vᵀ` (with `V` orthonormal in the velocity inner
# product of `space` and of the given `parity`) to at most `rank` columns, preserving the
# velocity moments `f M_v M` (`{1, v²}` for even, `{v}` for odd) identically via the oblique
# projection `f_mac = (f M_v M) (Mᵀ M_v Ψ)⁻¹ Ψᵀ` onto the Gaussian-weighted macro basis `Ψ`.
# The micro remainder `f_mic = f - f_mac` has vanishing `{1, v²}` or `{v}` moments identically,
# so truncating `f_mic` by its unweighted L² SVD preserves those moments without leaving
# uncancelled polynomial residuals at the velocity walls. Returns `(X, S, V′, δ)`, with `δ` the
# norm of the dropped singular values of `f_mic`, the unweighted L² norm of the discarded part, or
# `nothing` when the norm is not finite.
function _truncate_weighted_moments(space::AbstractFactorSpace{T}, K::AbstractMatrix{T},
        V::AbstractMatrix{T}, parity; tol, minrank, rank, sigma::T) where {T}
    nv, m = size(V, 1), parity > 0 ? 2 : 1
    arrays = (Matrix{T}(undef, nv, m), Matrix{T}(undef, nv, m), Matrix{T}(undef, nv, m),
        Matrix{T}(undef, m, m), Vector{Int}(undef, m))
    return _truncate_weighted_moments(
        space, K, V, parity, arrays; tol, minrank, rank, sigma)
end

# The truncation above with the moment bases `M` and `Ψ`, the scratch of the inner product of the
# space, the Gram matrix `G` and the pivots of its LU factor in the five given `arrays`, each
# written whole in the call before it is read, so that no value outlives the call.
function _truncate_weighted_moments(space::AbstractFactorSpace{T}, K::AbstractMatrix{T},
        V::AbstractMatrix{T}, parity, arrays; tol, minrank, rank, sigma::T) where {T}
    ν = space isa GridFactorSpace ? sqrt(step(space.x)) * norm(K) : norm(space.Ux * K)
    isfinite(ν) || return nothing
    M, Ψ, MvM, G, ipiv = arrays
    _weighted_moment_bases!(M, Ψ, space, parity, sigma)
    m = size(M, 2)

    W_mac = _parity_basis(space, zeros(T, size(V, 1), 0), Ψ, parity)
    W = _parity_basis(space, W_mac, V, parity)
    K_W = K * inner_v(space, V, W)

    WtM = inner_v(space, W, M)
    _inner_v!(G, space, Ψ, M, MvM)
    F_G = lu!(LinearAlgebra.LU(G, ipiv, 0), G; check = false)
    issuccess(F_G) || return nothing
    C_Ψ = inner_v(space, W, Ψ)
    K_mac_W = ((K_W * WtM) / F_G) * transpose(C_Ψ)
    all(isfinite, K_mac_W) || return nothing
    K_mic_W = K_W .- K_mac_W

    F = space isa GridFactorSpace ? svd(sqrt(step(space.x)) .* K_mic_W) :
        svd(space.Ux * K_mic_W)
    n = length(F.S)
    lo, hi = min(minrank - m, n), min(rank - m, n)
    r_mic = tol ≥ 1 ? lo : clamp(_least_rank(F.S, tol * ν), lo, hi)
    Q_mic = F.V[:, 1:r_mic]
    K_trunc_W = K_mac_W .+ (K_mic_W * Q_mic) * transpose(Q_mic)

    V_new = _parity_basis(space, W_mac, W * Q_mic, parity)
    K_new = K_trunc_W * inner_v(space, W, V_new)
    X, S = orthonormalize_x(space, K_new)
    return X, S, _mirror!(V_new, parity), norm(view(F.S, (r_mic + 1):n))
end

# Dispatch truncation of a parity part according to `method.truncation` (`:unweighted` or
# `:weighted`), returning `(X, S, V′, nfixed, δ)`, with `δ` the norm of the dropped singular
# values, or `nothing` when the norm is not finite.
function _truncate_parity_part(space::AbstractFactorSpace{T}, K::AbstractMatrix{T},
        V::AbstractMatrix{T}, parity::Int, method; tol, minrank, rank) where {T}
    m = parity > 0 ? 2 : 1
    if method.truncation === :weighted
        σ = _weight_sigma(method, T)
        t = _truncate_weighted_moments(space, K, V, parity; tol, minrank, rank, sigma = σ)
        t === nothing && return nothing
        X, S, V′, δ = t
        return X, S, V′, 0, δ
    end
    t = _truncate_keeping_moments(space, K, V, m; tol, minrank, rank)
    t === nothing && return nothing
    X, S, V′, δ = t
    return X, S, _mirror!(V′, parity), m, δ
end

# The truncation above, whose `:weighted` form takes its moment bases, Gram matrix and pivots from
# the store of the field workspace `field`, under keys that no other caller uses. Each of these
# arrays is written whole in the call before it is read, and the factors returned are new arrays.
function _truncate_parity_part(space::AbstractFactorSpace{T}, K::AbstractMatrix{T},
        V::AbstractMatrix{T}, parity::Int, method, field; tol, minrank, rank) where {T}
    method.truncation === :weighted ||
        return _truncate_parity_part(space, K, V, parity, method; tol, minrank, rank)
    σ = _weight_sigma(method, T)
    nv, m = size(V, 1), parity > 0 ? 2 : 1
    arrays = (_buffer!(field, :moment_M, nv, m), _buffer!(field, :moment_Ψ, nv, m),
        _buffer!(field, :moment_MvM, nv, m), _buffer!(field, :moment_G, m, m),
        _pivots!(field, :moment_G, m))
    t = _truncate_weighted_moments(
        space, K, V, parity, arrays; tol, minrank, rank, sigma = σ)
    t === nothing && return nothing
    X, S, V′, δ = t
    return X, S, V′, 0, δ
end

"""
    _closed_space(space, X̂, G)
    _closed_space(space, X̂, field)

The x-basis, orthonormal in the weighted product of `space`, of the span of `[X̂ 1 G X̂]`, with
`1` the constant: the spatial trial space of the S-step of [`LowRankParitySplitting`](@ref). It
has `size(X̂, 2) + 1 + size(X̂, 2)` columns, or `nx`, the whole x-space, when that number is `nx`
or more. The second form takes `G` from the field: the Green's matrix of a
[`LowRankFields1D1V`](@ref) on a [`GridFactorSpace`](@ref); on a [`SplineFactorSpace`](@ref),
`G X̂` holds the potentials of the columns of `X̂` as densities, from the
[`SplineLowRankFields1D1V`](@ref), and the basis is orthonormal in ``M_x``.
"""
function _closed_space(space::GridFactorSpace{T}, X̂, G) where {T}
    return _basis(hcat(X̂, ones(T, length(space.x)), G * X̂), step(space.x))
end

# the closed space of the grid field, with its Green's matrix
function _closed_space(space::GridFactorSpace, X̂, field::LowRankFields1D1V)
    return _closed_space(space, X̂, field.G)
end

# Implicit midpoint substep `y = y₀ + τ R((y₀ + y)/2)` for `LowRankParitySplitting`, delegating
# to `_parity_midpoint` with `abs_floor = 4 * eps(T) * norm(y₀)`.
function _midpoint(R, y₀, τ, name; tol = 4096 * eps(eltype(y₀)), max_iterations = 10)
    T = eltype(y₀)
    return _parity_midpoint(R, y₀, τ;
        tol, max_iterations,
        abs_floor = _parity_roundoff_floor(T, y₀),
        subject = "the $name-substep midpoint of LowRankParitySplitting")
end

# Implicit midpoint substep `y = y₀ + τ R((y₀ + y)/2)` solved by matrix-free Newton–GMRES with
# the exact affine Jacobian–vector product `w ↦ w - (τ / 2) R_lin(w)`. Non-finite inputs or
# Euler predictors return without throwing so truncation sets `status = false`; finite inputs
# whose residual scale `max(norm(y₀), norm(τ * R(y₀)))` or `tol * scale` overflows throw an
# `ErrorException`, as does any solve that does not return `GeometricSolvers.SUCCESS`. The
# residual tolerance `tol * scale` carries the round-off floor of the fixed-point path,
# `4 * eps(T) * norm(y₀)`, so that `tol = 0` converges to round-off.
function _midpoint_gmres(R, R_lin, y₀, τ, name; tol, max_iterations)
    all(isfinite, y₀) || return copy(y₀)
    T = eltype(y₀)
    τ_T = T(τ)
    tol_T = T(tol)
    r₀ = R(y₀)
    pred = y₀ .+ τ_T .* r₀
    all(isfinite, pred) || return pred
    scale = max(norm(y₀), norm(τ_T .* r₀))
    f_abstol = tol_T * scale + _parity_roundoff_floor(T, y₀)
    isfinite(scale) && isfinite(f_abstol) || error(
        "the $name-substep Newton–GMRES solve of LowRankParitySplitting has non-finite residual " *
        "scale (scale = $scale, f_abstol = $f_abstol)")
    sz = size(y₀)
    x₀ = vec(y₀)
    # the midpoint (y₀ + y)/2 of each residual, in the form y₀/2 + y/2 of the fixed-point path
    y½ = similar(y₀)
    function residual!(r, x, p)
        @. y½ = y₀ / 2 + $reshape(x, sz) / 2
        r .= x .- x₀ .- τ_T .* vec(R(y½))
        return r
    end
    function jvp!(Jv, x, w, p)
        W = reshape(w, sz)
        Jv .= w .- (τ_T / 2) .* vec(R_lin(W))
        return Jv
    end
    solver = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, restart = 30, forcing = GeometricSolvers.FixedForcing(T(1e-3))),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(T;
        f_abstol, f_reltol = 0, x_reltol = 0, rate_test = false, max_iterations)
    x, status = GeometricSolvers.solve(
        GeometricSolvers.NonlinearProblem(residual!), copy(x₀), solver; options)
    status.code === GeometricSolvers.SUCCESS || error(
        "the $name-substep Newton–GMRES solve of LowRankParitySplitting returned " *
        "$(status.code), with ‖F‖ = $(status.fnorm) after $(status.iterations) iterations")
    return reshape(x, sz)
end

# The periodic shifts S_t V and (S_q k) ∘ (S_t V), q, t ∈ {-1, 0, 1}, with k the kinetic energy
# of the grid field at the nodes: the columns whose span holds the rows of the bracket term
# P(X Vᵀ, ϕ ⊗ 1 + 1 ⊗ k) for any X and ϕ. They are written into an nv × 12 size(V, 2) array of
# the store of `field`, in blocks for t ∈ -1:1 and, in each, q ∈ -1:1 and then S_t V alone.
function _velocity_range!(field::LowRankFields1D1V{T}, V) where {T}
    kinetic = field.kinetic
    nv, k = size(V)
    R = _buffer!(field, :velocity_range, nv, 12k)
    b = 0
    for t in -1:1, q in -1:2

        for c in 1:k, j in 1:nv

            s = V[_wrap(j - t, nv), c]
            R[j, b + c] = q == 2 ? s : kinetic[_wrap(j - q, nv)] * s
        end
        b += k
    end
    return R
end

# the potential of 1 ⊗ f0 + K Vᵀ
function _parity_potential(field::LowRankFields1D1V{T}, f0, K, V) where {T}
    nx = size(K, 1)
    return _potential!(Vector{T}(undef, nx), hcat(ones(T, nx), K), hcat(f0, V), field)
end

# The potential of 1 ⊗ f0 + K Vᵀ into ϕ, on either field workspace: that of the stacked factors
# [1 K] and [f0 V], in arrays of the store of `field`, so that the density is one product over the
# r + 1 columns, as in `_parity_potential`.
function _parity_potential!(ϕ, field, f0, K, V)
    nx, r = size(K)
    Ks = _buffer!(field, :potential_K, nx, r + 1)
    Vs = _buffer!(field, :potential_V, length(f0), r + 1)
    Ks[:, 1] .= one(eltype(Ks))
    Ks[:, 2:end] .= K
    Vs[:, 1] .= f0
    Vs[:, 2:end] .= V
    return _potential!(ϕ, Ks, Vs, field)
end

# The f⁻ rate K_inc = F(g) M V of `_parity_fminus_substep!`, g = 1 ⊗ f0 + f⁺ for the even part
# `plus`: the last size(V, 2) columns of the K-field of the stacked factors [1 X⁺S⁺ 0] and
# [f0 V⁺ V] at the potential of those factors, into an array of the store of `field`.
function _fminus_block!(field, f0, plus, V)
    T = eltype(V)
    nx, r⁺ = size(plus.X)
    nv, n = size(V)
    k = r⁺ + 1 + n
    Kg = _buffer!(field, :fminus_K, nx, k)
    Kg[:, 1] .= one(T)
    mul!(view(Kg, :, 2:(r⁺ + 1)), plus.X, plus.S)
    Kg[:, (r⁺ + 2):k] .= zero(T)
    Vg = _buffer!(field, :fminus_V, nv, k)
    Vg[:, 1] .= f0
    Vg[:, 2:(r⁺ + 1)] .= plus.V
    Vg[:, (r⁺ + 2):k] .= V
    ϕ = _potential!(_buffer!(field, :fminus_ϕ, nx), Kg, Vg, field)
    return _kfield!(_buffer!(field, :fminus_rate, nx, n), Kg, Vg, field, ϕ, (r⁺ + 2):k)
end

# The right-hand sides R and R_lin of the three midpoint substeps of `_parity_fplus_step!`, on the
# frozen odd part X⁻ S⁻ V⁻ᵀ and with the potential ϕ of 1 ⊗ f0 + f⁺ in R and of the direction W
# alone in R_lin, the potential-only field: the blocks of the fields on stacked factors whose
# leading r⁻ columns hold f⁻. Every array is of the store of `field`, so a result stays valid
# until the next call of R or R_lin of any of the three substeps.

# the K-step: the last r₀ columns of the K-field on [X⁻S⁻ 0] and [V⁻ V₀], ϕ of K V₀ᵀ
function _parity_kstep_rates(field, f0, X⁻, S⁻, V⁻, V₀)
    T = eltype(V₀)
    nx, nv, r⁻, r₀ = size(X⁻, 1), size(V⁻, 1), size(S⁻, 1), size(V₀, 2)
    tail = (r⁻ + 1):(r⁻ + r₀)
    Kc = _buffer!(field, :kstep_K, nx, r⁻ + r₀)
    mul!(view(Kc, :, 1:r⁻), X⁻, S⁻)
    Kc[:, tail] .= zero(T)
    Vc = _buffer!(field, :kstep_V, nv, r⁻ + r₀)
    Vc[:, 1:r⁻] .= V⁻
    Vc[:, tail] .= V₀
    K̇ = _buffer!(field, :kstep_rate, nx, r₀)
    ϕ = _buffer!(field, :fplus_ϕ, nx)
    R(K) = _kfield!(K̇, Kc, Vc, field, _parity_potential!(ϕ, field, f0, K, V₀), tail)
    R_lin(W) = _kfield_potential!(K̇, Kc, Vc, field, _potential!(ϕ, W, V₀, field), tail)
    return R, R_lin
end

# the L-step: the last r₀ columns of the L-field on [X⁻ X₀] and [V⁻S⁻ᵀ 0], ϕ of X₀ Lᵀ
function _parity_lstep_rates(field, f0, X⁻, S⁻, V⁻, X₀)
    T = eltype(X₀)
    nx, nv, r⁻, r₀ = size(X⁻, 1), size(V⁻, 1), size(S⁻, 1), size(X₀, 2)
    tail = (r⁻ + 1):(r⁻ + r₀)
    Xc = _buffer!(field, :lstep_X, nx, r⁻ + r₀)
    Xc[:, 1:r⁻] .= X⁻
    Xc[:, tail] .= X₀
    Lc = _buffer!(field, :lstep_L, nv, r⁻ + r₀)
    mul!(view(Lc, :, 1:r⁻), V⁻, S⁻')
    Lc[:, tail] .= zero(T)
    L̇ = _buffer!(field, :lstep_rate, nv, r₀)
    ϕ = _buffer!(field, :fplus_ϕ, nx)
    R(L) = _lfield!(L̇, Xc, Lc, field, _parity_potential!(ϕ, field, f0, X₀, L), tail)
    R_lin(W) = _lfield_potential!(L̇, Xc, Lc, field, _potential!(ϕ, X₀, W, field), tail)
    return R, R_lin
end

# the S-step on Xa and V̂: the block of the S-field on [X⁻ Xa 0], blockdiag(S⁻, 0) and [V⁻ V̂ 0],
# padded with zero columns to one rank, ϕ of Xa S V̂ᵀ
function _parity_sstep_rates(field, f0, X⁻, S⁻, V⁻, Xa, V̂)
    T = eltype(Xa)
    nx, nv, r⁻ = size(X⁻, 1), size(V⁻, 1), size(S⁻, 1)
    na, nb = size(Xa, 2), size(V̂, 2)
    n = max(na, nb)
    rows, cols = (r⁻ + 1):(r⁻ + na), (r⁻ + 1):(r⁻ + nb)
    Xs = _buffer!(field, :sstep_X, nx, r⁻ + n)
    Xs[:, 1:r⁻] .= X⁻
    Xs[:, rows] .= Xa
    Xs[:, (r⁻ + na + 1):end] .= zero(T)
    Vs = _buffer!(field, :sstep_V, nv, r⁻ + n)
    Vs[:, 1:r⁻] .= V⁻
    Vs[:, cols] .= V̂
    Vs[:, (r⁻ + nb + 1):end] .= zero(T)
    Ss = fill!(_buffer!(field, :sstep_S, r⁻ + n, r⁻ + n), zero(T))
    Ss[1:r⁻, 1:r⁻] .= S⁻
    Ṡ = _buffer!(field, :sstep_rate, na, nb)
    XaS = _buffer!(field, :sstep_XaS, nx, nb)
    ϕ = _buffer!(field, :fplus_ϕ, nx)
    function R(S)
        p = _parity_potential!(ϕ, field, f0, mul!(XaS, Xa, S), V̂)
        return _sfield!(Ṡ, Xs, Ss, Vs, field, p, rows, cols)
    end
    function R_lin(W)
        p = _potential!(ϕ, mul!(XaS, Xa, W), V̂, field)
        return _sfield_potential!(Ṡ, Xs, Ss, Vs, field, p, rows, cols)
    end
    return R, R_lin
end

# the state of a part whose core or whose truncated matrix is not finite: a NaN core of the same
# rank on the same bases, and NaN for the norm of the discarded part
function _set_nan!(p::LowRankDistribution{T}) where {T}
    p.S = fill(T(NaN), size(p.S))
    p.discarded = T(NaN)
    return p
end

# The f⁻ substep of length τ: f⁻ + τ F(g), g = 1 ⊗ f0 + f⁺, on V, the odd orthonormal basis of
# [V⁻ R] with R the velocity range of [f0 V⁺] in `field`, the fixed mode first, then the
# truncation that keeps the fixed mode. The rows of F(g) are odd and lie in span R, so
# F(g) = K_inc Vᵀ with K_inc = F(g) M V, M the velocity inner product of the space, and the sum is
# exact on V. When the norm of the truncated K is not finite, the truncation returns nothing and
# the substep leaves a NaN core. The substep adds the norm of its discarded part to
# `minus.discarded`, NaN for a NaN core, because a step has two of them.
function _parity_fminus_substep!(Y::LowRankParityDistribution{T}, method, field, τ) where {T}
    plus, minus = Y.plus, Y.minus
    space = minus.space
    nx, nv = size(space)
    r⁺, r⁻ = size(plus.S, 1), size(minus.S, 1)
    X⁻, S⁻, V⁻ = minus.X, minus.S, minus.V
    Vg = _buffer!(field, :fminus_Vg, nv, r⁺ + 1)
    Vg[:, 1] .= Y.f0
    Vg[:, 2:end] .= plus.V
    range = _velocity_range!(field, Vg)
    # [V⁻ R] under :weighted and [V⁻[:, 2:end] R] under :unweighted, which keeps V⁻[:, 1]
    weighted = method.truncation === :weighted
    l = weighted ? r⁻ : r⁻ - 1
    A = _buffer!(field, :fminus_A, nv, l + size(range, 2))
    A[:, 1:l] .= view(V⁻, :, (r⁻ - l + 1):r⁻)
    A[:, (l + 1):end] .= range
    V = _parity_basis(space, weighted ? _parity_fixed_modes(space, -1) : V⁻[:, 1:1], A, -1)
    Kinc = _fminus_block!(field, Y.f0, plus, V)

    n = size(V, 2)
    C = _inner_v!(_buffer!(field, :fminus_C, r⁻, n), space, V⁻, V,
        _buffer!(field, :fminus_MvV, nv, n))
    K = mul!(_buffer!(field, :fminus_core, nx, n), X⁻,
        mul!(_buffer!(field, :fminus_SC, r⁻, n), S⁻, C))
    K .+= τ .* Kinc
    t = _truncate_parity_part(space, K, V, -1, method, field;
        tol = T(method.tol[2]), minrank = method.minrank[2], rank = method.rank[2])
    if t === nothing
        _set_nan!(minus)
        return Y
    end
    X, S, V′, nfixed, δ = t
    minus.X, minus.S, minus.V, minus.nfixed = X, S, V′, nfixed
    minus.discarded += δ
    return Y
end

# The f⁺ step of length τ with f⁻ frozen: the augmented BUG step of ḟ⁺ = F_ϕ(f⁻), ϕ the potential
# of 1 ⊗ f0 + f⁺, with the S-step on the closed space and every substep an implicit midpoint step,
# then the truncation that keeps the fixed modes. The cross terms of f⁻ and the bases of f⁺ are
# the blocks of the fields on stacked factors. When the norm of the truncated Xa S₁ is not finite,
# the truncation returns nothing and the step leaves a NaN core. A midpoint that does not
# converge throws before any write.
function _parity_fplus_step!(Y::LowRankParityDistribution{T}, method, field, τ) where {T}
    plus, minus = Y.plus, Y.minus
    space = plus.space
    f0 = Y.f0
    X₀, S₀, V₀ = plus.X, plus.S, plus.V
    X⁻, S⁻, V⁻ = minus.X, minus.S, minus.V
    stol = _stage2_tol(method, T)
    max_iterations = method.max_iterations
    gmres = method.stage2_solver === :gmres

    function solve_midpoint(R, R_lin, y₀, name)
        if gmres
            return _midpoint_gmres(R, R_lin, y₀, τ, name; tol = stol, max_iterations)
        end
        return _midpoint(R, y₀, τ, name; tol = stol, max_iterations)
    end

    # the K-step from X₀ S₀ and the L-step from V₀ S₀ᵀ
    kstep, kstep_lin = _parity_kstep_rates(field, f0, X⁻, S⁻, V⁻, V₀)
    K₁ = solve_midpoint(kstep, kstep_lin, X₀ * S₀, "K")
    lstep, lstep_lin = _parity_lstep_rates(field, f0, X⁻, S⁻, V⁻, X₀)
    L₁ = solve_midpoint(lstep, lstep_lin, V₀ * S₀', "L")

    X̂ = _basis_x(space, hcat(K₁, X₀))
    V̂ = if method.truncation === :weighted
        _parity_basis(space, _parity_fixed_modes(space, +1), hcat(V₀, L₁), +1)
    else
        _parity_basis(space, V₀[:, 1:2], hcat(V₀[:, 3:end], L₁), +1)
    end
    Xa = _closed_space(space, X̂, field)

    # the S-step on Xa and V̂
    sstep, sstep_lin = _parity_sstep_rates(field, f0, X⁻, S⁻, V⁻, Xa, V̂)
    Ŝ₀ = inner_x(space, Xa, X₀) * S₀ * inner_v(space, V₀, V̂)
    S₁ = solve_midpoint(sstep, sstep_lin, Ŝ₀, "S")
    t = _truncate_parity_part(space, Xa * S₁, V̂, +1, method, field;
        tol = T(method.tol[1]), minrank = method.minrank[1], rank = method.rank[1])
    if t === nothing
        _set_nan!(plus)
        return Y
    end
    plus.X, plus.S, plus.V, plus.nfixed, plus.discarded = t
    return Y
end

@doc raw"""
    LowRankParitySplitting(rank::Tuple{Integer, Integer};
                           tol = (0, 0), minrank = rank,
                           truncation::Symbol = :unweighted,
                           weight_sigma::Real = 2,
                           stage2_solver::Symbol = :fixedpoint,
                           solver_tol::Union{Nothing, Real} = nothing,
                           max_iterations::Integer = 10)

The low-rank parity splitting of 1D1V Vlasov–Poisson, a method for [`lowrank_step!`](@ref) on a
[`LowRankParityDistribution`](@ref) ``f = 1 \otimes f_0 + f^+ + f^-``. `rank`, `minrank` and
`tol` hold the largest ranks, the least ranks and the relative truncation tolerances of
``f^+`` (first) and ``f^-`` (second). With the default `minrank = rank` the ranks stay fixed.

`truncation` selects how velocity moments are kept through truncation:

  - `:unweighted` (the default): orthogonal projection onto the unweighted polynomials
    ``\{1, v^2\}`` (even) and ``\{v\}`` (odd), keeping `nfixed = 2` and `1`;
  - `:weighted`: macro-micro oblique projection onto the Gaussian-weighted modes
    ``w(v)\{1, v^2\}`` (even) and ``w(v)\{v\}`` (odd) with ``w(v) = \exp(-v^2 / (2\sigma^2))``
    and ``\sigma`` = `weight_sigma`, keeping exact density, kinetic energy and momentum without
    leaving uncancelled polynomial residuals near the velocity boundaries (`nfixed = 0`).

`stage2_solver` selects the implicit-midpoint solver for the three Stage-2 (`K`, `L` and `S`)
substeps of ``f^+``:

  - `:fixedpoint` (the default): iterated fixed-point midpoint iteration with at most
    `max_iterations` updates and relative tolerance `solver_tol` (default `4096 * eps(T)` in the
    state's element type `T`);
  - `:gmres`: GeometricSolvers' `Newton` with matrix-free `GMRES` (`maxiter = 100`,
    `restart = 30`, `FixedForcing(1e-3)`) and exact affine potential-only `JVPFunction`s, with at
    most `max_iterations` Newton iterations and tolerance `solver_tol` (default `64 * eps(T)` in
    `T`).

Throws an `ArgumentError` unless `rank[1] ≥ 2`, `rank[2] ≥ 1`, `2 ≤ minrank[1] ≤ rank[1]`,
`1 ≤ minrank[2] ≤ rank[2]`, each `tol` is finite and `≥ 0`, `truncation` is `:unweighted` or
`:weighted`, `weight_sigma` is finite and `> 0`, `stage2_solver` is `:fixedpoint` or `:gmres`,
`solver_tol` is `nothing` or finite and `≥ 0`, and `0 ≤ max_iterations ≤ typemax(Int32)`.
"""
struct LowRankParitySplitting{TT <: Real, ST <: Union{Nothing, Real}, WT <: Real}
    rank::NTuple{2, Int}
    minrank::NTuple{2, Int}
    tol::NTuple{2, TT}
    truncation::Symbol
    weight_sigma::WT
    stage2_solver::Symbol
    solver_tol::ST
    max_iterations::Int

    function LowRankParitySplitting(rank::Tuple{Integer, Integer};
            tol::Tuple{Real, Real} = (0, 0), minrank::Tuple{Integer, Integer} = rank,
            truncation::Symbol = :unweighted,
            weight_sigma::Real = 2,
            stage2_solver::Symbol = :fixedpoint,
            solver_tol::Union{Nothing, Real} = nothing,
            max_iterations::Integer = 10)
        rank[1] ≥ 2 && rank[2] ≥ 1 || throw(ArgumentError(
            "LowRankParitySplitting takes a rank ≥ 2 of f⁺ and ≥ 1 of f⁻; got rank = $rank"))
        2 ≤ minrank[1] ≤ rank[1] && 1 ≤ minrank[2] ≤ rank[2] || throw(ArgumentError(
            "LowRankParitySplitting takes 2 ≤ minrank[1] ≤ rank[1] and 1 ≤ minrank[2] ≤ " *
            "rank[2]; got minrank = $minrank for rank = $rank"))
        all(t -> isfinite(t) && t ≥ 0, tol) || throw(ArgumentError(
            "LowRankParitySplitting takes finite tolerances tol ≥ 0; got tol = $tol"))
        truncation === :unweighted || truncation === :weighted ||
            throw(ArgumentError(
                "truncation of LowRankParitySplitting must be :unweighted or :weighted; got " *
                "$(repr(truncation))"))
        isfinite(weight_sigma) && weight_sigma > 0 || throw(ArgumentError(
            "LowRankParitySplitting takes finite weight_sigma > 0; got weight_sigma = " *
            "$weight_sigma"))
        stage2_solver === :fixedpoint || stage2_solver === :gmres ||
            throw(ArgumentError(
                "stage2_solver of LowRankParitySplitting must be :fixedpoint or :gmres; got " *
                "$(repr(stage2_solver))"))
        solver_tol === nothing || (isfinite(solver_tol) && solver_tol ≥ 0) ||
            throw(ArgumentError(
                "LowRankParitySplitting takes solver_tol === nothing or finite solver_tol ≥ 0; " *
                "got solver_tol = $solver_tol"))
        0 ≤ max_iterations ≤ typemax(Int32) || throw(ArgumentError(
            "LowRankParitySplitting takes 0 ≤ max_iterations ≤ typemax(Int32); " *
            "got max_iterations = $max_iterations"))
        tt = promote(tol...)
        new{typeof(tt[1]), typeof(solver_tol), typeof(weight_sigma)}(
            Int.(rank), Int.(minrank), tt, truncation, weight_sigma,
            stage2_solver, solver_tol, Int(max_iterations))
    end
end

# Resolve `weight_sigma` in the state's element type `T`, refusing non-finite or non-positive
# converted values (such as a Float64 value overflowing or underflowing Float32).
function _weight_sigma(method, ::Type{T}) where {T}
    σ = T(method.weight_sigma)
    isfinite(σ) && σ > zero(T) || throw(ArgumentError(
        "weight_sigma of $(nameof(typeof(method))) is not finite and positive in the element " *
        "type $T; got weight_sigma = $(method.weight_sigma)"))
    return σ
end

# Resolve the Stage-2 midpoint solver tolerance in the state's element type `T`, refusing
# non-finite or negative converted values (such as a Float64 tolerance overflowing Float32).
function _stage2_tol(method::LowRankParitySplitting, ::Type{T}) where {T}
    if method.solver_tol === nothing
        return method.stage2_solver === :fixedpoint ? 4096 * eps(T) : 64 * eps(T)
    end
    stol = T(method.solver_tol)
    isfinite(stol) && stol ≥ zero(T) || throw(ArgumentError(
        "the Stage-2 tolerance solver_tol of LowRankParitySplitting is not finite and " *
        "non-negative in the element type $T; got solver_tol = $(method.solver_tol)"))
    return stol
end

@doc raw"""
    lowrank_step!(Y::LowRankParityDistribution,
                  method::LowRankParitySplitting,
                  field::Union{LowRankFields1D1V, SplineLowRankFields1D1V}, t, τ)

Advance `Y` by one step of length `τ` of the low-rank parity splitting, in place, and return
`Y`. On a state of a [`GridFactorSpace`](@ref), `field` is the [`LowRankFields1D1V`](@ref) of
the grid of `Y` with the [`PeriodicVelocityClosure`](@ref); on a state of a
[`SplineFactorSpace`](@ref), the spline state below, it is the
[`SplineLowRankFields1D1V`](@ref) of the space of `Y`. A mismatched built-in workspace (wrong
kind, element type, or grid or spline space) throws an `ArgumentError` before checking `τ` or
`iszero(τ)` and before any write; another field type has no method. With ``P(f, h)`` the
bracket term of the grid model,
``F_\phi(a) = P(a, \phi \otimes 1 + 1 \otimes v^2/2)``, ``\phi(g) = G h_v \sum_j g_{\cdot j}``,
``F(g) = F_{\phi(g)}(g)`` and ``F_0 = 1 \otimes f_0``, the step is

 1. the ``f^-`` substep of ``\tau/2``: with ``g = F_0 + f^+`` and `V` the odd orthonormal
    basis of ``V^-`` and of the periodic shifts ``S_t V_g`` and ``(S_q k) \circ (S_t V_g)``,
    ``q, t \in \{-1, 0, 1\}``, of ``V_g = [f_0 \; V^+]``, the fixed mode first, whose span holds
    the rows of ``F(g)``: ``f^- \leftarrow f^- + (\tau/2) K_\mathrm{inc} V^\mathsf{T}`` with
    ``K_\mathrm{inc} = h_v F(g) V``, exact, then the truncation that keeps the fixed mode, with
    `tol[2]`, `minrank[2]` and `rank[2]`;
 2. the ``f^+`` step of ``\tau`` with ``f^-`` frozen, an augmented BUG step of
    ``\dot{f}^+ = F_{\phi(F_0 + f^+)}(f^-)``: the K-step
    ``\dot{K} = h_v F_{\phi(F_0 + K V_0^\mathsf{T})}(f^-) V_0`` and the L-step
    ``\dot{L} = h_x F_{\phi(F_0 + X_0 L^\mathsf{T})}(f^-)^\mathsf{T} X_0``; `X̂` the
    orthonormal basis of ``[K(\tau) \; X_0]`` and `V̂` the even one of ``[V_0 \; L(\tau)]``, the
    fixed modes first; the closed space `Xa` of `[X̂ 1 G X̂]` ([`_closed_space`](@ref)); the
    Galerkin S-step ``\dot{S} = h_x h_v X_a^\mathsf{T} F_{\phi(F_0 + X_a S \hat{V}^\mathsf{T})}(f^-)
    \hat{V}`` from ``(h_x X_a^\mathsf{T} X_0) S_0 (h_v V_0^\mathsf{T} \hat{V})``; and the
    truncation that keeps the fixed modes, with `tol[1]`, `minrank[1]` and `rank[1]`;
 3. the ``f^-`` substep of ``\tau/2`` again.

On a spline state the factors are coefficient vectors, and the step is the same with the
``L^2`` inner products of the space in place of the weights: ``M_v`` in place of ``h_v`` and
``M_x`` in place of ``h_x``. ``F_\phi(a) = M_x^{-1} [\bar T(\Phi_{ij}, \phi \otimes 1 +
1 \otimes k_0, a)] M_v^{-1}`` is the field of the spline Galerkin model at the potential
``\phi``, of [`VlasovPoisson`](@ref) on a [`TensorSplineDistribution`](@ref), on the factors,
where ``k_0(v) = v^2/2`` under [`UnshiftedKineticEnergy`](@ref) or ``k_0(v) = (v^2 - V^2)/2``
under [`ShiftedKineticEnergy`](@ref) on ``[-V, V]``; the parity bases are those of the
factorisation of a [`TensorSplineDistribution`](@ref); the velocity range of step 1 is
``M_v^{-1}`` times the v-integrals of the two terms of ``\phi \otimes 1 + 1 \otimes k_0``
against the test functions ``\psi_j`` and the factor ``V_g``, five families; and `G X̂` holds
the potentials of the columns of `X̂` as densities.

Each substep of 2 is an implicit midpoint step ``y = y_0 + \tau R((y_0 + y)/2)``, solved
according to `method.stage2_solver` with tolerance `stol` (`method.solver_tol` in `T`, defaulting
to `4096 * eps(T)` for `:fixedpoint` and `64 * eps(T)` for `:gmres`) and iteration limit
`method.max_iterations`:

  - `:fixedpoint` (the default): fixed-point iterates ``y_{k+1} = y_0 + \tau R((y_0 + y_k)/2)``
    from ``y_1 = y_0 + \tau R(y_0)``: from ``k = 2`` on, ``y_k`` is taken once its residual
    ``r_k = \|y_{k+1} - y_k\|_F`` is at most
    ``\mathrm{stol} \, \|y_k - y_0\|_F + 4 \, \mathrm{eps}(T) \|y_0\|_F``. Any iterate holding a
    non-finite entry is returned immediately without throwing so truncation reports it through the
    step status. On the grid the right-hand side depends on the state only through the density,
    whose rate does not depend on the potential, so two iterations solve the substep exactly and
    the step takes ``y_2``. On the clamped spline basis the density rate depends on the potential
    through the values of ``f^-`` at ``\pm V``, and the iteration takes more steps where they are
    not small. A substep whose finite iterates either fail to meet the tolerance by
    `max_iterations` or overflow ``r_k = \|y_{k+1} - y_k\|_F`` throws an `ErrorException` whose
    message names the substep, `K`, `L` or `S`, and ``r / \|y - y_0\|_F`` (`Inf` on difference
    overflow); the throw leaves `Y` as it was.
  - `:gmres`: `GeometricSolvers.Newton` with matrix-free `GMRES` (`maxiter = 100`, `restart = 30`,
    `FixedForcing(1e-3)`) and the exact affine potential-only `JVPFunction`
    ``w \mapsto w - (\tau/2) R_\mathrm{lin}(w)``, stopping only on the absolute residual test
    ``\|F\|_2 \le \mathrm{stol} \cdot \max(\|y_0\|_F, \|\tau R(y_0)\|_F)`` (`f_reltol = 0`,
    `x_reltol = 0`, `rate_test = false`). A non-finite ``y_0`` or Euler predictor
    ``y_0 + \tau R(y_0)`` returns without throwing so truncation reports it through the step
    status; a finite state whose scale or tolerance product overflows, or any solve that does not
    return `GeometricSolvers.SUCCESS`, throws an `ErrorException` naming the substep (`K`, `L` or
    `S`), status code, residual norm and iteration count, and leaves `Y` as it was.

Under `truncation = :unweighted` (the default), the truncation is
[`_truncate_keeping_moments`](@ref): it keeps the projection of
``f^+`` onto ``L^2_x \otimes \mathrm{span}\{1, v^2\}`` and of ``f^-`` onto
``L^2_x \otimes \mathrm{span}\{v\}``, keeping `nfixed` at 2 and 1. Under
`truncation = :weighted`, truncation splits off the oblique projection onto the Gaussian-weighted
modes ``w(v)\{1, v^2\}`` and ``w(v)\{v\}`` with ``w(v) = \exp(-v^2 / (2\sigma^2))`` and
``\sigma`` = `weight_sigma`, keeping `nfixed = 0`. Both modes keep the density, the kinetic
energy and the momentum at every x node, an upper triangular `S`, and the parity of every column
of `V` bit for bit.

The energy ``H = h_x h_v \sum f v^2/2 + (h_x/2) \rho^\mathsf{T} G \rho`` depends on ``f^+``
alone, and on it only through its moments on the fixed modes ``\{1, v^2\}``: the density
``\rho`` and ``\kappa = h_v \sum_j f_{\cdot j} v_j^2/2``. Step 1 does not change ``f^+``. The
K-step and the L-step only make the bases, and the S-step starts from ``f^+`` exactly, because
the span of `X̂` holds ``X_0`` and that of `V̂` holds ``V_0``. ``H`` is quadratic and `V̂` holds
the fixed modes, so the midpoint S-step loses
``\tau h_x ((G \rho)^\mathsf{T} (I - \Pi_x) \dot{\rho} + 1^\mathsf{T} (I - \Pi_x) \dot{\kappa})``,
with ``\rho``, ``\dot{\rho}`` and ``\dot{\kappa}`` at its midpoint and ``\Pi_x`` the orthogonal
projection onto the span of `Xa`. On the grid ``\dot{\rho}`` does not depend on the state, and
the column of ``K(\tau)`` on the fixed mode 1 puts it in the span of `X̂`. The midpoint of the
S-step has the density of the midpoint of the K-step, so it has its potential, and the column of
``K(\tau)`` on ``v^2`` puts ``\dot{\kappa}`` at that midpoint in the span of `X̂`, which in
general does not hold it at the ends of the step. So both terms vanish, and the truncation
keeps ``\rho`` and ``\kappa``. The closed space `Xa` makes both terms vanish with the column on
the fixed mode 1 alone, a second, sufficient argument: the constant clears the second term, and
that column keeps ``\rho`` in the span of `X̂` and the constant, so `G X̂` and the constant hold
``G \rho`` and clear the first. So the step keeps ``H`` to round-off on the grid, with no
projection or correction, and it keeps the mass. On a spline state the energy is that of the
spline model in the workspace's gauge (``H`` under [`UnshiftedKineticEnergy`](@ref) or
``\tilde{H} = H - (V^2/2) M`` under [`ShiftedKineticEnergy`](@ref)), which depends on ``f^+``
alone through ``\rho`` and ``\kappa`` too, and the step projects and corrects nothing either;
but on the clamped basis ``\dot{\rho}`` depends on the state, so the argument above is the
grid's. The step does not keep the mass of a spline state:
as in the spline model, the averaged bracket moves it by the boundary flux at ``\pm V`` where
``f`` does not vanish there, and the fixed mode ``v`` of ``f^-`` does not vanish at ``\pm V``.
It evaluates the fields on the factors and does not
reconstruct ``f``; the sizes of its temporaries depend on the augmented ranks, and at the ranks
`(cld(nv, 2), fld(nv, 2))` some of them are ``n_x \times n_v``.

`τ` is converted to the element type `T` of `Y`, and a `τ` that is not finite in `T` throws the
`ArgumentError` of the generic [`lowrank_step!`](@ref) before any write; `τ = 0` returns `Y`
unchanged, with no truncation, and `τ < 0` steps back. A grid `field` with another closure than
the periodic one, a rank of `method` above `min(nx, cld(nv, 2))` for ``f^+`` or
`min(nx, fld(nv, 2))` for ``f^-``, a state whose rank of ``f^+`` or ``f^-`` is below
`minrank[1]` or `minrank[2]`, a `solver_tol` that is not finite and non-negative in `T`, a
`weight_sigma` that is not finite and positive in `T`, and, under `truncation = :unweighted`, a
state whose `(Y.plus.nfixed, Y.minus.nfixed)` is not `(2, 1)` (such as one left by a
`truncation = :weighted` step) throw an `ArgumentError` before `iszero(τ)` and before any write. A step of `τ ≠ 0`
truncates a state above `rank` down. A substep whose core is not finite does not throw: it
skips its truncation and writes a core of `NaN` at the input rank of its part, with the input
`X` and `V`, so `all(isfinite, Y.plus.S) && all(isfinite, Y.minus.S)` is the status. The core
is the matrix that the truncation reads, and a core whose norm is not finite takes the same
path: one with a `NaN` or `Inf` entry, and one whose entries are finite and whose norm
overflows.

`Y.plus.discarded` is the ``L^2`` norm of the part that the truncation of ``f^+`` drops, and
`Y.minus.discarded` the sum of the two norms of the truncations of ``f^-``, an upper bound of the
norm of the sum of the two parts. Either is `NaN` where a truncation of its part is skipped.
"""
function lowrank_step!(Y::LowRankParityDistribution{T},
        method::LowRankParitySplitting,
        field::Union{LowRankFields1D1V, SplineLowRankFields1D1V}, t, τ) where {T}
    _check_field_workspace(Y.plus.space, field, "LowRankParitySplitting")
    τ = _finite_step(τ, T)
    if field isa LowRankFields1D1V
        field.closure isa PeriodicVelocityClosure || throw(ArgumentError(
            "LowRankParitySplitting runs on the periodic velocity closure; got a field with " *
            "$(typeof(field.closure))"))
    end
    return _parity_step!(Y, method, field, τ)
end

# The step of `lowrank_step!` on either space from a τ in the element type of Y: the checks of the
# ranks, Stage-2 tolerance, `weight_sigma` and (for `:unweighted`) `nfixed` before any write, then
# the three substeps. Each substep assigns new factors and `discarded` to its part, so a later one
# that throws finds Y moved: the step keeps the old values of both parts and puts them back before
# it rethrows, and so leaves Y as it was.
function _parity_step!(
        Y::LowRankParityDistribution{T}, method::LowRankParitySplitting, field, τ) where {T}
    nx, nv = size(Y)
    _check_parity_ranks(method.rank, nx, nv)
    r⁺, r⁻ = size(Y.plus.S, 1), size(Y.minus.S, 1)
    r⁺ ≥ method.minrank[1] || throw(ArgumentError(
        "the rank $r⁺ of f⁺ is below minrank[1] = $(method.minrank[1]) of the method"))
    r⁻ ≥ method.minrank[2] || throw(ArgumentError(
        "the rank $r⁻ of f⁻ is below minrank[2] = $(method.minrank[2]) of the method"))
    _stage2_tol(method, T)
    _weight_sigma(method, T)
    if method.truncation === :unweighted &&
       (Y.plus.nfixed != 2 || Y.minus.nfixed != 1)
        throw(ArgumentError(
            "truncation = :unweighted of LowRankParitySplitting needs a state with " *
            "nfixed = (2, 1); got ($(Y.plus.nfixed), $(Y.minus.nfixed)). " *
            "Step it with truncation = :weighted or LowRankParityMidpoint."))
    end
    iszero(τ) && return Y
    plus, minus = Y.plus, Y.minus
    plus₀ = (plus.X, plus.S, plus.V, plus.nfixed, plus.discarded)
    minus₀ = (minus.X, minus.S, minus.V, minus.nfixed, minus.discarded)
    try
        minus.discarded = zero(T)
        _parity_fminus_substep!(Y, method, field, τ / 2)
        _parity_fplus_step!(Y, method, field, τ)
        _parity_fminus_substep!(Y, method, field, τ / 2)
    catch
        plus.X, plus.S, plus.V, plus.nfixed, plus.discarded = plus₀
        minus.X, minus.S, minus.V, minus.nfixed, minus.discarded = minus₀
        rethrow()
    end
    return Y
end
