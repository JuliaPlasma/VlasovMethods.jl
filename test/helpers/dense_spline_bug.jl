# The three BUG integrators transcribed from their papers on the formed spline coefficients
# `F = X S Vᵀ`, the oracle of `test/lowrank/spline_bug.jl`. The field is the full-order right-hand
# side `Ḟ(F)` of the spline Galerkin model, `_spline_1d1v_rhs!`, applied to the formed `F` and
# projected onto the other factor with the dense mass matrices; the orthonormal bases are
# `U⁻¹ Q̃` of the dense Householder QR `U A = Q̃ R` with the dense Cholesky factor `U` of
# `M = UᵀU`; each substep is one step of the classical RK4 tableau.
#
#   - BUG: Ceruti & Lubich 2022, doi 10.1007/s10543-021-00873-0, arXiv 2010.02022 §3.1;
#   - augmented BUG: Ceruti, Kusch & Lubich 2022, doi 10.1007/s10543-021-00907-7,
#     arXiv 2104.05247 §2.1;
#   - midpoint BUG (4r): Ceruti, Einkemmer, Kusch & Lubich 2024, doi 10.1007/s10543-024-01032-x,
#     arXiv 2402.08607v1 §3, eqs. (10)–(13), truncated to the rank of its input.
#
# `d` is a named tuple `(model, Mx, Mv, Ux, Uv)`: the `VlasovPoisson` model of a
# `TensorSplineDistribution` on the bases of the state, and the dense mass matrices and their
# upper Cholesky factors.

using LinearAlgebra: Diagonal, UpperTriangular, norm, qr, svd
using VlasovMethods: VlasovMethods

# Ḟ(F), the coefficients of the full-order field of the coefficient matrix F
dense_spline_rhs(d, F) = VlasovMethods._spline_1d1v_rhs!(similar(F), d.model, F)

dense_spline_kfield(d, K, V) = dense_spline_rhs(d, K * V') * (d.Mv * V)
dense_spline_lfield(d, X, L) = dense_spline_rhs(d, X * L')' * (d.Mx * X)
dense_spline_sfield(d, X, S, V) = X' * d.Mx * dense_spline_rhs(d, X * S * V') * d.Mv * V

# one step of the classical RK4 tableau, b = (1, 2, 2, 1)/6
function dense_spline_rk4(g, y, τ)
    k1 = g(y)
    k2 = g(y .+ (τ / 2) .* k1)
    k3 = g(y .+ (τ / 2) .* k2)
    k4 = g(y .+ τ .* k3)
    return y .+ (τ / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

# U⁻¹ Q̃ of the Householder QR U A = Q̃ R: QᵀM Q = I for M = UᵀU, min(size(A)...) columns
dense_spline_basis(A, U) = UpperTriangular(U) \ Matrix(qr(U * A).Q)

# fixed-rank BUG
function dense_spline_bug(d, X, S, V, τ)
    K = dense_spline_rk4(K -> dense_spline_kfield(d, K, V), X * S, τ)
    L = dense_spline_rk4(L -> dense_spline_lfield(d, X, L), V * S', τ)
    X₁, V₁ = dense_spline_basis(K, d.Ux), dense_spline_basis(L, d.Uv)
    S₀ = (X₁' * d.Mx * X) * S * (V' * d.Mv * V₁)
    return X₁, dense_spline_rk4(S -> dense_spline_sfield(d, X₁, S, V₁), S₀, τ), V₁
end

# the augmented BUG step, untruncated
function dense_spline_augmented(d, X, S, V, τ)
    K = dense_spline_rk4(K -> dense_spline_kfield(d, K, V), X * S, τ)
    L = dense_spline_rk4(L -> dense_spline_lfield(d, X, L), V * S', τ)
    X̂, V̂ = dense_spline_basis(hcat(K, X), d.Ux), dense_spline_basis(hcat(L, V), d.Uv)
    Ŝ₀ = (X̂' * d.Mx * X) * S * (V' * d.Mv * V̂)
    return X̂, dense_spline_rk4(S -> dense_spline_sfield(d, X̂, S, V̂), Ŝ₀, τ), V̂
end

# the least r with ‖σ[r+1:end]‖ ≤ tol, clamped to [rmin, min(rmax, length(σ))]
function dense_spline_rank(σ, tol, rmin, rmax)
    k = length(σ)
    r = findfirst(r -> norm(σ[(r + 1):k]) ≤ tol, 0:k) - 1
    return clamp(r, rmin, min(rmax, k))
end

function dense_spline_truncate(X̂, Ŝ, V̂, r₁)
    F = svd(Ŝ)
    return X̂ * F.U[:, 1:r₁], Matrix(Diagonal(F.S[1:r₁])), V̂ * F.V[:, 1:r₁]
end

# the augmented BUG, truncated to the rank of its input (`tol === nothing`) or by `tol`
function dense_spline_augmented_bug(d, X, S, V, τ; tol = nothing, rmin = 1,
        rmax = size(S, 1))
    X̂, Ŝ, V̂ = dense_spline_augmented(d, X, S, V, τ)
    σ = svd(Ŝ).S
    r₁ = tol === nothing ? min(size(S, 1), length(σ)) :
         dense_spline_rank(σ, tol, rmin, rmax)
    return dense_spline_truncate(X̂, Ŝ, V̂, r₁)
end

# the midpoint BUG (4r)
function dense_spline_midpoint_bug(d, X, S, V, τ)
    Û, Ŝ½, V̂ = dense_spline_augmented(d, X, S, V, τ / 2)
    Ḟ½ = dense_spline_rhs(d, Û * Ŝ½ * V̂')
    FV, FU = Ḟ½ * (d.Mv * V̂), Ḟ½' * (d.Mx * Û)
    Ū = dense_spline_basis(hcat(Û, τ .* FV), d.Ux)
    V̄ = dense_spline_basis(hcat(V̂, τ .* FU), d.Uv)
    S̄₀ = (Ū' * d.Mx * X) * S * (V' * d.Mv * V̄)
    S̄ = dense_spline_rk4(S -> dense_spline_sfield(d, Ū, S, V̄), S̄₀, τ)
    return dense_spline_truncate(Ū, S̄, V̄, min(size(S, 1), minimum(size(S̄))))
end
