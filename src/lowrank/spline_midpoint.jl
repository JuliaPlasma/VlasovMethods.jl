# The implicit-midpoint substeps of the projector splitting on a state of a SplineFactorSpace:
# methods of the separable fields, the caches, the substep fields and their products of
# `projector_splitting_midpoint.jl` for the workspace SplineLowRankFields1D1V, so that the substep,
# solve and composition code there runs a spline state unchanged.
#
# For a test family t = t_x ⊗ t_v, a factor f = Σ_α f_x,α ⊗ f_v,α and one term a ⊗ b of a
# separable gradient h, with a and b coefficient vectors of the x and the v basis, the cyclic
# average of the form of the spline Galerkin model is
#   3 B̄ = P (q − r)ᵀ + Q (r − p)ᵀ + R (p − q)ᵀ,
# with P = ∫ t h' f, Q = ∫ t h f', R = ∫ t' h f in x and p, q, r in v. `_x_integrals!`,
# `_v_integrals!` and `_averaged_terms!` of `spline_fields.jl` evaluate the same form at the one
# gradient ϕ ⊗ 1 + 1 ⊗ k₀, whose constant parts leave five products; neither part of a general
# h is constant, so each term here has all six.

# the integrals P = ∫ t a' f, Q = ∫ t a f' and R = ∫ t' a f of one axis, by the quadrature of
# the weights wq, with t0, t1 the values and derivatives of the test family at the nodes, f0, f1
# those of the factor and h0, h1 those of the part a of the term
function _form_integrals(wq, t0, t1, f0, f1, h0, h1)
    wh0, wh1 = wq .* h0, wq .* h1
    return (t0' * (wh1 .* f0), t0' * (wh0 .* f1), t1' * (wh0 .* f0))
end

# the three products of 3 B̄ of the term a ⊗ b, with x the tables (t0, t1, f0, f1) of the x axis
# and v those of the v axis
function _term_products(w, x, v, (a, b))
    P, Q, R = _form_integrals(w.wx, x..., w.Φ0 * a, w.Φ1 * a)
    p, q, r = _form_integrals(w.wv, v..., w.Ψ0 * b, w.Ψ1 * b)
    return ((P, q .- r), (Q, r .- p), (R, p .- q))
end

# the products of 3 B̄ of the sum of the terms of h
_products(w, x, v, terms) = [ab for term in terms for ab in _term_products(w, x, v, term)]

# the products of the K-, the S- and the L-field: the test family φᵢ ⊗ v_γ and the factor K Vᵀ,
# the family x_α ⊗ v_β and the factor X S Vᵀ, and the family x_γ ⊗ ψⱼ and the factor X Lᵀ, whose
# products are transposed, so that the field is nv × r
function _kproducts(K, V, w, terms)
    V0, V1 = w.Ψ0 * V, w.Ψ1 * V
    return _products(w, (w.Φ0, w.Φ1, w.Φ0 * K, w.Φ1 * K), (V0, V1, V0, V1), terms)
end

function _sproducts(X, S, V, w, terms)
    X0, X1 = w.Φ0 * X, w.Φ1 * X
    V0, V1 = w.Ψ0 * V, w.Ψ1 * V
    return _products(w, (X0, X1, X0 * S, X1 * S), (V0, V1, V0, V1), terms)
end

function _lproducts(X, L, w, terms)
    X0, X1 = w.Φ0 * X, w.Φ1 * X
    return map(reverse,
        _products(w, (X0, X1, X0, X1), (w.Ψ0, w.Ψ1, w.Ψ0 * L, w.Ψ1 * L), terms))
end

# the fields of the sums of products: K̇ = Mx⁻¹ B̄, Ṡ = −B̄ with the minus sign of the backward
# S-substep, and L̇ = Mv⁻¹ B̄ᵀ
_spline_kfield_of!(K̇, w, products) = _mass_solve!(w.space.Ux, _sum_products!(K̇, products))
_spline_sfield_of!(Ṡ, w, products) = rmul!(_sum_products!(Ṡ, products), -1)
_spline_lfield_of!(L̇, w, products) = _mass_solve!(w.space.Uv, _sum_products!(L̇, products))

@doc raw"""
    _separable_kfield!(K̇, K, V, w::SplineLowRankFields1D1V, a₁, b₁, a₂, b₂)

Write the K-field of the spline Galerkin model of the workspace `w` at the separable gradient
``h = a_1 \otimes b_1 + a_2 \otimes b_2`` into `K̇` and return it.
`_separable_sfield!(Ṡ, X, S, V, w, a₁, b₁, a₂, b₂)` and
`_separable_lfield!(L̇, X, L, w, a₁, b₁, a₂, b₂)` for the workspace, which this docstring
documents too, write the S- and the L-field into their first argument and return it:

```math
\dot{K} = \dot F_h(K V^\mathsf{T}) M_v V , \qquad
\dot{S} = -X^\mathsf{T} M_x \dot F_h(X S V^\mathsf{T}) M_v V , \qquad
\dot{L} = \dot F_h(X L^\mathsf{T})^\mathsf{T} M_x X ,
```

with ``\dot F_h(F) = M_x^{-1} \bar B_h(F) M_v^{-1}`` and
``\bar B_h(F)_{ij} = \bar T(\varphi_i \psi_j, h, f)`` the cyclic average
[`_averaged_form`](@ref) of the field of [`SplineLowRankFields1D1V`](@ref) at the gradient
``h``. The S-field carries the minus sign of the backward S-step of the projector splitting.
On this workspace `a₁` and `a₂` are coefficient vectors of length `nx` in the x basis and `b₁`
and `b₂` coefficient vectors of length `nv` in the v basis; on the grid workspace
[`LowRankFields1D1V`](@ref) the same arguments are node values. `K` is `nx × r`, `X` is
`nx × r`, `V` and `L` are `nv × r`, and `S` is `r × r`, `Matrix`es of the element type `T` of
`w`. Neither part of ``h`` need be constant, so each term of ``h`` enters with the six products
``3 \bar B = P (q - r)^\mathsf{T} + Q (r - p)^\mathsf{T} + R (p - q)^\mathsf{T}`` of the
one-dimensional quadratures ``P = \int \varphi h' f``, ``Q = \int \varphi h f'``,
``R = \int \varphi' h f`` in x and ``p, q, r`` in v. The field is evaluated on the factors,
without the ``n_x \times n_v`` array, at a cost of ``O((n_x + n_v) r^2)`` per term. The sizes
and the entries are not checked.
"""
function _separable_kfield!(K̇, K, V, w::SplineLowRankFields1D1V, a₁, b₁, a₂, b₂)
    return _spline_kfield_of!(K̇, w, _kproducts(K, V, w, ((a₁, b₁), (a₂, b₂))))
end

function _separable_sfield!(Ṡ, X, S, V, w::SplineLowRankFields1D1V, a₁, b₁, a₂, b₂)
    return _spline_sfield_of!(Ṡ, w, _sproducts(X, S, V, w, ((a₁, b₁), (a₂, b₂))))
end

function _separable_lfield!(L̇, X, L, w::SplineLowRankFields1D1V, a₁, b₁, a₂, b₂)
    return _spline_lfield_of!(L̇, w, _lproducts(X, L, w, ((a₁, b₁), (a₂, b₂))))
end

# The gradient Ĥ = ϕ ⊗ 1 + 1 ⊗ c_k of each substep in coefficients, projected or plain, with
# P_V b = V Vᵀ Mv b and P_X a = X Xᵀ Mx a: 1 is the vector of ones in either basis, a partition of
# unity, and c_k the L² projection of the kinetic energy k₀ = (v² − s)/2 of the gauge of w,
# exact on a clamped basis of degree ≥ 2
function _project_v(V, b, w::SplineLowRankFields1D1V, projected)
    return projected ? V * (V' * (w.space.Mv * b)) : b
end
function _project_x(X, a, w::SplineLowRankFields1D1V, projected)
    return projected ? X * (X' * (w.space.Mx * a)) : a
end

_kinetic_coefficients(w) = _mass_solve!(w.space.Uv, w.Ψ0' * (w.wv .* w.k0))

function _potential_of(K, V, w::SplineLowRankFields1D1V{T}) where {T}
    _potential!(Vector{T}(undef, size(w.space)[1]), K, V, w)
end
function _potential_of(X, S, V, w::SplineLowRankFields1D1V{T}) where {T}
    _potential!(Vector{T}(undef, size(w.space)[1]), X, S, V, w)
end

# The parts of the gradient that the state of a substep does not change, computed once per
# substep: for the K-substep Q 1 and Q c_k in v, for the S-substep those and Q 1 in x, and for
# the L-substep Q 1 in x and c_k
function _kcache(V, w::SplineLowRankFields1D1V{T}, projected) where {T}
    return (_project_v(V, ones(T, size(w.space)[2]), w, projected),
        _project_v(V, _kinetic_coefficients(w), w, projected))
end
function _scache(X, V, w::SplineLowRankFields1D1V{T}, projected) where {T}
    return (_kcache(V, w, projected)...,
        _project_x(X, ones(T, size(w.space)[1]), w, projected))
end
function _lcache(X, w::SplineLowRankFields1D1V{T}, projected) where {T}
    return (
        _project_x(X, ones(T, size(w.space)[1]), w, projected), _kinetic_coefficients(w))
end

@doc raw"""
    _midpoint_kfield!(K̇, K, V, w::SplineLowRankFields1D1V, projected, c = _kcache(V, w, projected))

The fields ``F`` of the K-, S- and L-substep of [`ImplicitMidpointSubsteps`](@ref) on the
spline workspace, and their products ``dF(y) W``, with the arguments, the caches `c` and the
contract of the methods for the grid workspace: `_midpoint_kfield!`, `_midpoint_kproduct!`,
`_midpoint_sfield!`, `_midpoint_sproduct!`, `_midpoint_lfield!` and `_midpoint_lproduct!`,
which this docstring documents too. The fields are those of [`_separable_kfield!`](@ref) and its
S- and L-twins for the workspace at the gradient ``Q \hat H`` of the state of the substep, in
coefficients: the energy ``H_s`` of the spline model in the gauge of `w` has the gradient
``M_x \hat H M_v`` with

```math
\hat H = \phi \otimes 1 + 1 \otimes c_k , \qquad
c_k = M_v^{-1} \Big( \int \psi_j \frac{v^2 - s}{2} \, dv \Big)_j ,
```

``\phi`` the potential of `K Vᵀ`, `X S Vᵀ` or `X Lᵀ` from [`_potential!`](@ref), ``1`` the
coefficient vector of ones of either basis and ``c_k`` the ``L^2`` projection of the kinetic
energy ``k_0 = (v^2 - s)/2`` of the gauge of [`SplineLowRankFields1D1V`](@ref).
``Q`` is ``P_V``, ``P_X P_V`` and ``P_X`` for the K-, S- and L-substep with `projected = true`,
with the projections ``P_V b = V V^\mathsf{T} M_v b`` and ``P_X a = X X^\mathsf{T} M_x a`` in
the mass matrices of the space, and the identity with `projected = false`. ``F`` is quadratic in
the state, so ``dF(y) W = B(W, Q \hat H(y)) + B(y, Q h_\mathrm{lin}(W))`` with
``h_\mathrm{lin}(W) = \phi(W) \otimes 1`` is exact. `c` holds the projected parts of the
gradient that the state of the substep does not change.
"""
function _midpoint_kfield!(K̇, K, V, w::SplineLowRankFields1D1V{T}, projected,
        c = _kcache(V, w, projected)) where {T}
    return _separable_kfield!(
        K̇, K, V, w, _potential_of(K, V, w), c[1], ones(T, size(w.space)[1]), c[2])
end

function _midpoint_kproduct!(K̇w, K, W, V, w::SplineLowRankFields1D1V{T}, projected,
        c = _kcache(V, w, projected)) where {T}
    ϕ, ϕw = _potential_of(K, V, w), _potential_of(W, V, w)
    a₂ = ones(T, size(w.space)[1])
    products = _kproducts(W, V, w, ((ϕ, c[1]), (a₂, c[2])))
    linear = _kproducts(K, V, w, ((ϕw, c[1]),))
    return _spline_kfield_of!(K̇w, w, vcat(products, linear))
end

function _midpoint_sfield!(Ṡ, X, S, V, w::SplineLowRankFields1D1V, projected,
        c = _scache(X, V, w, projected))
    ϕ = _project_x(X, _potential_of(X, S, V, w), w, projected)
    return _separable_sfield!(Ṡ, X, S, V, w, ϕ, c[1], c[3], c[2])
end

function _midpoint_sproduct!(Ṡw, X, S, W, V, w::SplineLowRankFields1D1V, projected,
        c = _scache(X, V, w, projected))
    ϕ = _project_x(X, _potential_of(X, S, V, w), w, projected)
    ϕw = _project_x(X, _potential_of(X, W, V, w), w, projected)
    products = _sproducts(X, W, V, w, ((ϕ, c[1]), (c[3], c[2])))
    linear = _sproducts(X, S, V, w, ((ϕw, c[1]),))
    return _spline_sfield_of!(Ṡw, w, vcat(products, linear))
end

function _midpoint_lfield!(L̇, X, L, w::SplineLowRankFields1D1V{T}, projected,
        c = _lcache(X, w, projected)) where {T}
    ϕ = _project_x(X, _potential_of(X, L, w), w, projected)
    return _separable_lfield!(L̇, X, L, w, ϕ, ones(T, size(w.space)[2]), c[1], c[2])
end

function _midpoint_lproduct!(L̇w, X, L, W, w::SplineLowRankFields1D1V{T}, projected,
        c = _lcache(X, w, projected)) where {T}
    ϕ = _project_x(X, _potential_of(X, L, w), w, projected)
    ϕw = _project_x(X, _potential_of(X, W, w), w, projected)
    b₁ = ones(T, size(w.space)[2])
    products = _lproducts(X, W, w, ((ϕ, b₁), (c[1], c[2])))
    linear = _lproducts(X, L, w, ((ϕw, b₁),))
    return _spline_lfield_of!(L̇w, w, vcat(products, linear))
end
