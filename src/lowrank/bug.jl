"""
    BUG()

The fixed-rank basis-update & Galerkin integrator of Ceruti & Lubich 2022
(doi 10.1007/s10543-021-00873-0), a reference method of dynamical low rank. One step of length
`τ` from `X₀ S₀ V₀ᵀ`, with ``F`` the full-order field, the right-hand side of
[`_grid_1d1v_rhs!`](@ref) on a grid and of [`_spline_1d1v_rhs!`](@ref) on a spline space, and
``M_x``, ``M_v`` the matrices of the inner products of the factor space, ``h_x I`` and
``h_v I`` on a [`GridFactorSpace`](@ref) and the mass matrices on a
[`SplineFactorSpace`](@ref):

 1. the K-step ``\\dot{K} = F(K V_0^\\mathsf{T}) M_v V_0`` from `X₀ S₀` and the L-step
    ``\\dot{L} = F(X_0 L^\\mathsf{T})^\\mathsf{T} M_x X_0`` from `V₀ S₀ᵀ`, both over `τ`;
 2. `X₁` and `V₁`, the orthonormal bases of `K(τ)` and `L(τ)` in the inner products of the
    space;
 3. the S-step ``\\dot{S} = X_1^\\mathsf{T} M_x F(X_1 S V_1^\\mathsf{T}) M_v V_1`` over `τ` from
    `(X₁ᵀ Mx X₀) S₀ (V₀ᵀ Mv V₁)`.

The rank stays that of the input. [`lowrank_step!`](@ref) takes the step.
"""
struct BUG end

"""
    AugmentedBUG()
    AugmentedBUG(tol; rmin = 1, rmax)

The augmented basis-update & Galerkin integrator of Ceruti, Kusch & Lubich 2022
(doi 10.1007/s10543-021-00907-7), a reference method of dynamical low rank. One step of length
`τ` from `X₀ S₀ V₀ᵀ` takes the K- and L-steps of [`BUG`](@ref), then

 1. `X̂` and `V̂`, the orthonormal bases of `[K(τ) X₀]` and `[L(τ) V₀]` in the inner products
    of the space, of `min(2r, nx)` and `min(2r, nv)` columns;
 2. the S-step on `X̂` and `V̂` over `τ` from `(X̂ᵀ Mx X₀) S₀ (V₀ᵀ Mv V̂)`;
 3. the SVD `Ŝ(τ) = P Σ Qᵀ` and the truncation `X₁ = X̂ P₁`, `S₁ = Diagonal(σ₁, …, σ_{r₁})`,
    `V₁ = V̂ Q₁` to the first `r₁` singular vectors, so `S₁` is diagonal and non-increasing.

`AugmentedBUG()` truncates to the rank `r` of the step's input. `AugmentedBUG(tol; rmin, rmax)`
truncates to `r₁ = clamp(r*, rmin, min(rmax, k))`, with `k` the number of singular values of
`Ŝ(τ)` and `r*` the least `r` with ``(\\sum_{j > r} \\sigma_j^2)^{1/2} \\le`` `tol`: `tol` is an
absolute tolerance in the norm ``\\operatorname{tr}(A^\\mathsf{T} M_x A M_v)^{1/2}`` of the
inner products of the space, with ``M_x`` and ``M_v`` as in [`BUG`](@ref): the weighted
Frobenius norm on a grid and the ``L^2`` norm of the spline on a spline space, which is the
Frobenius norm of `S` for orthonormal bases. A step of this method throws an `ArgumentError`
before any write when the rank of its input lies outside `rmin:rmax`.

Throws an `ArgumentError` unless `tol` is a finite real `≥ 0` and `rmin` and `rmax` are integers
with `1 ≤ rmin ≤ rmax`.
[`lowrank_step!`](@ref) takes the step.
"""
struct AugmentedBUG{TT <: Union{Nothing, Real}}
    tol::TT
    rmin::Int
    rmax::Int

    AugmentedBUG() = new{Nothing}(nothing, 1, typemax(Int))

    function AugmentedBUG(tol; rmin = 1, rmax)
        tol isa Real && isfinite(tol) && tol ≥ 0 ||
            throw(ArgumentError("the tolerance of AugmentedBUG is a finite real ≥ 0; got $tol"))
        rmin isa Integer && rmax isa Integer && 1 ≤ rmin ≤ rmax || throw(ArgumentError(
            "AugmentedBUG takes integers 1 ≤ rmin ≤ rmax; got rmin = $rmin and rmax = $rmax"))
        new{typeof(tol)}(tol, rmin, rmax)
    end
end

"""
    MidpointBUG()

The midpoint basis-update & Galerkin integrator, "Midpoint BUG (4r)" of Ceruti, Einkemmer,
Kusch & Lubich 2024 (doi 10.1007/s10543-024-01032-x; arXiv 2402.08607v1, §3), a reference
method of dynamical low rank, truncated to the rank `r` of its input. One step of length `τ`
from `Y₀ = X₀ S₀ V₀ᵀ`:

 1. the step of [`AugmentedBUG`](@ref) over `τ/2`, without its truncation, gives `Û`, `Ŝ½`,
    `V̂` and `Ŷ½ = Û Ŝ½ V̂ᵀ`;
 2. `Ū` and `V̄`, the orthonormal bases of `[Û, τ F(Ŷ½) Mv V̂]` and `[V̂, τ F(Ŷ½)ᵀ Mx Û]` in
    the inner products of the space, of up to `4r` columns, and the Galerkin step
    ``\\dot{S} = \\bar{U}^\\mathsf{T} M_x F(\\bar{U} S \\bar{V}^\\mathsf{T}) M_v \\bar{V}`` over
    `τ` from `(Ūᵀ Mx X₀) S₀ (V₀ᵀ Mv V̄)`, with ``F``, ``M_x`` and ``M_v`` as in [`BUG`](@ref);
 3. the SVD of `S̄(τ)` and the truncation to `r`, as in [`AugmentedBUG`](@ref).

[`lowrank_step!`](@ref) takes the step.
"""
struct MidpointBUG end

const BUGMethod = Union{BUG, AugmentedBUG, MidpointBUG}

# Q / √h of the Householder QR of √h A: h QᵀQ = I with min(size(A)...) columns. A matrix of more
# columns than rows gets the full Q of its grid direction, which `orthonormalize_x` refuses. The
# blocked QR runs in place on √h A, and Q is applied in place to the identity, as `qr` and
# `Matrix` of its Q do it, so the result is that of `Matrix(qr(√h A).Q) / √h`.
function _basis(A, h)
    F = qr!(sqrt(h) .* A)
    Q = lmul!(F.Q, Matrix{eltype(F)}(I, size(F, 1), min(size(F)...)))
    return Q ./= sqrt(h)
end

# The orthonormal basis of the columns of A in the x or the v inner product of the space, with
# min(size(A)...) columns: a matrix of more columns than rows gets the full basis of its
# direction, which `orthonormalize_x` and `orthonormalize_v` refuse. The entries are not checked.
function _basis_x(space::GridFactorSpace, A)
    _check_rows(A, size(space)[1], "x")
    return _basis(A, step(space.x))
end

function _basis_v(space::GridFactorSpace, A)
    _check_rows(A, size(space)[2], "v")
    return _basis(A, step(space.v))
end

function _basis_x(space::SplineFactorSpace, A)
    first(_cholesky_qr(A, space.Ux, size(space)[1], "x"))
end

function _basis_v(space::SplineFactorSpace, A)
    first(_cholesky_qr(A, space.Uv, size(space)[2], "v"))
end

# A with zero columns up to n, in the array `key` of the RK4 workspace `ws`, or A itself when it
# has n columns
function _padded!(ws, key, A, n)
    size(A, 2) == n && return A
    P = _step_buffer!(ws, key, size(A, 1), n)
    P[:, axes(A, 2)] .= A
    P[:, (size(A, 2) + 1):n] .= zero(eltype(A))
    return P
end

# [A B] in the array `key` of the RK4 workspace `ws`
function _hcat!(ws, key, A, B)
    H = _step_buffer!(ws, key, size(A, 1), size(A, 2) + size(B, 2))
    H[:, axes(A, 2)] .= A
    H[:, (size(A, 2) + 1):end] .= B
    return H
end

# The core (Pᵀ Mx X) S (Vᵀ Mv Q) of the start of an S-step, with Mx and Mv the matrices of the
# inner products of the space, in arrays of the RK4 workspace `ws`, and the three products in the
# order that `*` takes for three matrices.
function _projected_core(space, P, X, S, V, Q, ws)
    A = _inner_x!(_step_buffer!(ws, :PX, size(P, 2), size(X, 2)), space, P, X,
        _step_buffer!(ws, :MxX, size(X)...))
    C = _inner_v!(_step_buffer!(ws, :VQ, size(V, 2), size(Q, 2)), space, V, Q,
        _step_buffer!(ws, :MvQ, size(Q)...))
    n, m = size(A)
    k, l = size(C)
    out = _step_buffer!(ws, :core, n, l)
    if m * k * l + n * m * l < n * m * k + n * k * l
        return mul!(out, A, mul!(_step_buffer!(ws, :SC, m, l), S, C))
    end
    return mul!(out, mul!(_step_buffer!(ws, :AS, n, k), A, S), C)
end

# The S-step over [t, t + τ] from the p × q core S₀ on X of p and V of q columns. The S-field of
# the workspace takes a square core, so the narrower factor and S₀ get zero columns and rows up
# to n = max(p, q): for finite entries they add exact zeros to the field and stay zero, and a new
# array of the p × q block is returned. The fields are autonomous, so the substeps do not read the
# time. `ws` is the RK4 workspace of the step, the field `w` itself, whose store holds the stages
# and the padded arrays across steps.
function _sstep(X, S₀, V, w, t, τ, ws)
    p, q = size(S₀)
    n = max(p, q)
    Xn, Vn = _padded!(ws, :Xn, X, n), _padded!(ws, :Vn, V, n)
    Sn = fill!(_step_buffer!(ws, :Sn, n, n), zero(eltype(S₀)))
    Sn[1:p, 1:q] .= S₀
    S₁ = _rk4!((Ṡ, S, s) -> _sfield!(Ṡ, Xn, S, Vn, w), _step_buffer!(ws, :S₁, n, n), Sn, t,
        τ, _rk4_stages!(ws, Sn))
    return S₁[1:p, 1:q]
end

# the K-step from X S and the L-step from V Sᵀ, over [t, t + τ], into the arrays `:K` and `:L` of
# the RK4 workspace `ws`, which are distinct also when K and L have one shape
function _klsteps(X, S, V, w, t, τ, ws)
    K₀ = mul!(_step_buffer!(ws, :K₀, size(X, 1), size(S, 2)), X, S)
    L₀ = mul!(_step_buffer!(ws, :L₀, size(V, 1), size(S, 1)), V, S')
    K = _rk4!((K̇, K, s) -> _kfield!(K̇, K, V, w), _step_buffer!(ws, :K, size(K₀)...), K₀, t,
        τ, _rk4_stages!(ws, K₀))
    L = _rk4!((L̇, L, s) -> _lfield!(L̇, X, L, w), _step_buffer!(ws, :L, size(L₀)...), L₀, t,
        τ, _rk4_stages!(ws, L₀))
    return K, L
end

# the augmented BUG step, untruncated
function _augmented(X, S, V, w, space, t, τ, ws)
    K, L = _klsteps(X, S, V, w, t, τ, ws)
    X̂, V̂ = _basis_x(space, _hcat!(ws, :KX, K, X)), _basis_v(space, _hcat!(ws, :LV, L, V))
    Ŝ₀ = _projected_core(space, X̂, X, S, V, V̂, ws)
    return X̂, _sstep(X̂, Ŝ₀, V̂, w, t, τ, ws), V̂
end

# the least r with ‖σ[r+1:end]‖ ≤ tol; r = k gives the empty tail, so one exists for tol ≥ 0
function _least_rank(σ, tol)
    tol ≥ 0 ||
        throw(ArgumentError("the tolerance of the truncation is a real ≥ 0; got $tol"))
    first(r for r in 0:length(σ) if norm(view(σ, (r + 1):length(σ))) ≤ tol)
end

_truncation_rank(::Union{AugmentedBUG{Nothing}, MidpointBUG}, σ, r) = min(r, length(σ))
function _truncation_rank(m::AugmentedBUG{<:Real}, σ, r)
    clamp(_least_rank(σ, m.tol), m.rmin, min(m.rmax, length(σ)))
end

# The SVD of Ŝ and the truncation to the rank of `method`. `svd` throws for a non-finite matrix,
# so a non-finite Ŝ skips the SVD: the step installs the first r columns of the bases and an
# r × r core of NaN, a state of the input's rank whose status `all(isfinite, S)` is false. The last
# value is the norm of the dropped singular values, the L² norm of the discarded part because the
# bases are orthonormal, and NaN for a non-finite Ŝ.
function _truncate(method, X̂, Ŝ, V̂, r)
    T = eltype(Ŝ)
    all(isfinite, Ŝ) || return X̂[:, 1:r], fill(T(NaN), r, r), V̂[:, 1:r], T(NaN)
    F = svd(Ŝ)
    r₁ = _truncation_rank(method, F.S, r)
    return X̂ * view(F.U, :, 1:r₁), Matrix(Diagonal(F.S[1:r₁])), V̂ * F.V[:, 1:r₁],
    norm(view(F.S, (r₁ + 1):length(F.S)))
end

# The steps take the RK4 stages, the products and the padded arrays from the store of the field
# workspace `w`, across steps; every factor that a step returns is a new array. The fourth value is
# the norm of the discarded part, zero for BUG(), which does not truncate.
function _bug_step(::BUG, X, S, V, w, space, t, τ)
    K, L = _klsteps(X, S, V, w, t, τ, w)
    X₁, V₁ = _basis_x(space, K), _basis_v(space, L)
    S₀ = _projected_core(space, X₁, X, S, V, V₁, w)
    return X₁, _sstep(X₁, S₀, V₁, w, t, τ, w), V₁, zero(eltype(S))
end

function _bug_step(method::AugmentedBUG, X, S, V, w, space, t, τ)
    return _truncate(method, _augmented(X, S, V, w, space, t, τ, w)..., size(S, 1))
end

function _bug_step(method::MidpointBUG, X, S, V, w, space, t, τ)
    Û, Ŝ½, V̂ = _augmented(X, S, V, w, space, t, τ / 2, w)
    K½ = mul!(_buffer!(w, :K½, size(Û, 1), size(Ŝ½, 2)), Û, Ŝ½)
    L½ = mul!(_buffer!(w, :L½, size(V̂, 1), size(Ŝ½, 1)), V̂, Ŝ½')
    FV = _kfield!(_buffer!(w, :FV, size(K½)...), K½, V̂, w)       # F(Ŷ½) Mv V̂
    FU = _lfield!(_buffer!(w, :FU, size(L½)...), Û, L½, w)       # F(Ŷ½)ᵀ Mx Û
    Ū = _basis_x(space, _hcat!(w, :ÛFV, Û, FV .*= τ))
    V̄ = _basis_v(space, _hcat!(w, :V̂FU, V̂, FU .*= τ))
    S̄₀ = _projected_core(space, Ū, X, S, V, V̄, w)
    return _truncate(method, Ū, _sstep(Ū, S̄₀, V̄, w, t, τ, w), V̄, size(S, 1))
end

function _check_rank_bounds(m::AugmentedBUG{<:Real}, r)
    m.rmin ≤ r ≤ m.rmax || throw(ArgumentError(
        "the rank $r of the state is not in rmin:rmax = $(m.rmin):$(m.rmax) of the method"))
    return nothing
end

"""
    lowrank_step!(Y, method::Union{BUG, AugmentedBUG, MidpointBUG}, field, t, τ)

The step of [`BUG`](@ref), [`AugmentedBUG`](@ref) or [`MidpointBUG`](@ref) on the
[`LowRankDistribution`](@ref) `Y` of element type `T`. On a [`GridFactorSpace`](@ref), `field`
is the workspace [`VlasovMethods.LowRankFields1D1V`](@ref) of the grid of `Y`; on a
[`SplineFactorSpace`](@ref), it is the workspace [`VlasovMethods.SplineLowRankFields1D1V`](@ref)
of the spline space of `Y`. Its K-, L- and S-fields evaluate the full-order field on the factors,
without the `nx × nv` array, and the bases and the inner products of the step are those of
`Y.space`. Before checking `τ` or the rank bounds and before any write, the step throws an
`ArgumentError` if `field` does not match `Y.space` in workspace kind, element type, or grid or
spline space. The fields are autonomous, so `t` is not read. Each K-, L-, S-
and Galerkin substep is one step of the classical RK4 tableau over its interval. The contract
of every step, the conversion of `t` and `τ` and the refusal of a non-finite `τ`, is that of the
generic [`lowrank_step!`](@ref).

`τ = 0` keeps `X S Vᵀ` to round-off, except for `AugmentedBUG(tol; rmin, rmax)`, whose truncation
still applies and changes `X S Vᵀ` by up to `tol` in the norm of the space. The step counts
every column of `V` in the rank, the fixed modes of `Y` included, and sets `nfixed = 0`, because
no reference method keeps the fixed modes in the span of `V`. It sets `Y.discarded` to the norm
of the singular values that its truncation drops, which is the norm of the change that the
truncation makes to `X S Vᵀ` in the norm of the space, and to zero for `BUG()`.

An S-step or a Galerkin step that leaves a non-finite value does not throw. `BUG()` keeps its
factors of rank `r`, non-finite as they come; the augmented and the midpoint BUG skip the
truncation and install the first `r` columns of the augmented bases and an `r × r` core of `NaN`,
with `r` the rank of the input, and set `Y.discarded` to `NaN`. The status that a caller tests is `all(isfinite, Y.S)`.
"""
function lowrank_step!(Y::LowRankDistribution{T}, method::BUGMethod,
        field::Union{LowRankFields1D1V, SplineLowRankFields1D1V}, t, τ::Real) where {T}
    _check_field_workspace(Y.space, field, "BUG")
    h = _finite_step(τ, T)
    _check_rank_bounds(method, size(Y.S, 1))
    Y.X, Y.S, Y.V, Y.discarded = _bug_step(method, Y.X, Y.S, Y.V, field, Y.space, T(t), h)
    Y.nfixed = 0
    return Y
end

# the columns of the stored factors of a run: the largest rank that the method can reach
_stored_rank(m::AugmentedBUG{<:Real}, Y) = min(m.rmax, size(Y)...)
