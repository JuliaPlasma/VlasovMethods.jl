# The low-rank parity splitting on a spline state transcribed on the formed coefficient matrices,
# the oracle of `test/lowrank/spline_parity.jl`, and the dense full-order parity splitting. The
# field `F_ϕ(a) = Mx⁻¹ [T̄(Φᵢⱼ, ϕ ⊗ 1 + 1 ⊗ v²/2, a)] Mv⁻¹` is S1a's averaged bracket of the spline
# Galerkin model at a given potential `ϕ`, and `ϕ(g)` is the model's potential of the coefficients
# `g`; the mass matrices and their upper Cholesky factors are dense. Each implicit midpoint step
# iterates its fixed point `y = y₀ + τ R((y₀ + y)/2)` until the change of an iterate is at most
# `4 eps(T) ‖y₀‖`, at most 200 times.
#
# The low-rank step `dense_spline_parity_step` forms every part: the f⁻ substep adds
# `(τ/2) F(g)`, `g = 1 ⊗ f0 + f⁺`, to the formed f⁻, and each truncation keeps the projection onto
# the fixed modes and the leading singular triplets of the rest in the L² norm, which are the
# same in any basis. The f⁺ step builds its bases as the algorithm does: `X̂` and `Xa` by the
# Householder QR of `Ux A`, `V̂` in the even subspace by the half map and the Cholesky factor of
# the subspace's mass matrix, the fixed modes first.
#
# `d` is the named tuple of `dense_spline_parity_data(model)`, for the `VlasovPoisson` model of a
# `TensorSplineDistribution` on the bases of the state.

using LinearAlgebra: Diagonal, Symmetric, UpperTriangular, cholesky, norm, qr, svd
using SimpleSplines: basis_values, mass_matrix, quadrature_nodes, quadrature_weights
using VlasovMethods: VlasovMethods

# the dense mass matrices, their upper Cholesky factors, and the Mv-orthonormal fixed modes
# {1, v²} (`plus`) and v (`minus`), from the L² projections of the three functions
function dense_spline_parity_data(model)
    dist = model.distribution
    T = eltype(dist.coefficients)
    nx, nv = size(dist.coefficients)
    xq, vq = dist.xquadrature, dist.vquadrature
    Mx, Mv = Matrix{T}(mass_matrix(xq)), Matrix{T}(mass_matrix(vq))
    Ux, Uv = Matrix(cholesky(Symmetric(Mx)).U), Matrix(cholesky(Symmetric(Mv)).U)
    v, w = Vector{T}(quadrature_nodes(vq)), Vector{T}(quadrature_weights(vq))
    project(g) = Mv \ (basis_values(vq, 0) * (w .* g.(v)))
    plus = dense_spline_basis(hcat(project(one), project(abs2)), Uv)
    minus = dense_spline_basis(reshape(project(identity), :, 1), Uv)
    return (; model, T, nx, nv, Mx, Mv, Ux, Uv, plus, minus)
end

# U⁻¹ Q̃ of the Householder QR U A = Q̃ R: QᵀM Q = I for M = UᵀU, min(size(A)...) columns
dense_spline_basis(A, U) = UpperTriangular(U) \ Matrix(qr(U * A).Q)

dense_spline_phi(d, g) = VlasovMethods._spline_potential(d.model, g)
function dense_spline_field(d, a, ϕ)
    dist = d.model.distribution
    h = VlasovMethods._hamiltonian_values(dist, ϕ, true)
    r = VlasovMethods._averaged_bracket(dist, d.model.work, h, a)
    return VlasovMethods._tensor_mass_solve(dist.xquadrature, dist.vquadrature, r)
end

function dense_spline_midpoint(R, y₀, τ)
    T = eltype(y₀)
    y = y₀ .+ τ .* R(y₀)
    for _ in 1:200
        ynext = y₀ .+ τ .* R((y₀ .+ y) ./ 2)
        change = norm(ynext .- y)
        y = ynext
        change ≤ 4 * eps(T) * norm(y₀) && break
    end
    return y
end

# the Mv-orthonormal basis [Vfix Vnew] of span [Vfix, A] in the subspace of one parity, +1 even
# and -1 odd: V = E Q with E (nv × nh) the copy of the half rows onto the mirrored rows with the
# sign of the parity, and Q = Ue⁻¹ Q̃ from the Householder QR of Ue [Vfix_h A_h], Ue the Cholesky
# factor of Eᵀ Mv E and A_h the half rows of the parity part of A
function dense_spline_parity_basis(d, Vfix, A, parity)
    T, nv = d.T, d.nv
    nh = parity > 0 ? cld(nv, 2) : fld(nv, 2)
    E = zeros(T, nv, nh)
    for j in 1:nh
        E[j, j] = one(T)
        nv + 1 - j == j || (E[nv + 1 - j, j] = T(parity))
    end
    Ue = cholesky(Symmetric(E' * d.Mv * E)).U
    B = hcat(Vfix[1:nh, :], (A[1:nh, :] .+ parity .* A[nv:-1:(nv + 1 - nh), :]) ./ 2)
    n = min(nh, size(B, 2))
    Q = Ue \ Matrix(qr(Ue * B).Q)[:, 1:n]
    Q[:, 1:size(Vfix, 2)] .= Vfix[1:nh, :]
    return E * Q
end

# the truncation of the formed f that keeps its projection onto the span of the Mv-orthonormal
# fixed modes Vm and the leading r - m singular triplets of the rest in L²: the SVD of
# Ux (f - f Mv Vm Vmᵀ) Uvᵀ
function dense_spline_truncate(d, f, Vm, r)
    fixed = f * d.Mv * Vm * Vm'
    F = svd(d.Ux * (f - fixed) * d.Uv')
    k = 1:(r - size(Vm, 2))
    rest = F.U[:, k] * Diagonal(F.S[k]) * F.V[:, k]'
    return fixed + (UpperTriangular(d.Ux) \ rest) / UpperTriangular(d.Uv)'
end

# the f⁻ substep: f⁻ + s F(g), g = 1 ⊗ f0 + f⁺, truncated to the rank r⁻ with the fixed mode v
function dense_spline_fminus(d, f0, fp, fm, s, r⁻)
    g = ones(d.T, d.nx) * f0' .+ fp
    return dense_spline_truncate(
        d, fm .+ s .* dense_spline_field(d, g, dense_spline_phi(d, g)),
        d.minus, r⁻)
end

# the f⁺ step with f⁻ frozen from the factors X₀, S₀, V₀ of f⁺: the K- and L-steps, the bases X̂
# and V̂, the closed space Xa of [X̂ 1 G X̂], the S-step, and the truncation to the rank r⁺ with
# the fixed modes {1, v²}
function dense_spline_fplus(d, f0, X₀, S₀, V₀, fm, τ, r⁺)
    T, nx = d.T, d.nx
    F0 = ones(T, nx) * f0'
    F(ϕ) = dense_spline_field(d, fm, ϕ)
    K₁ = dense_spline_midpoint(K -> F(dense_spline_phi(d, F0 .+ K * V₀')) * (d.Mv * V₀),
        X₀ * S₀, τ)
    L₁ = dense_spline_midpoint(L -> F(dense_spline_phi(d, F0 .+ X₀ * L'))' * (d.Mx * X₀),
        V₀ * S₀', τ)
    X̂ = dense_spline_basis(hcat(K₁, X₀), d.Ux)
    V̂ = dense_spline_parity_basis(d, V₀[:, 1:2], hcat(V₀[:, 3:end], L₁), +1)
    # the potential of the density X̂[:, c]: the coefficients X̂[:, c] bᵀ with ιvᵀ b = 1, for the
    # integrals ιv = Mv 1 of the v basis functions, a partition of unity
    ιv = vec(sum(d.Mv; dims = 1))
    b = ιv ./ sum(abs2, ιv)
    GX̂ = reduce(hcat, [dense_spline_phi(d, X̂[:, c] * b') for c in axes(X̂, 2)])
    Xa = dense_spline_basis(hcat(X̂, ones(T, nx), GX̂), d.Ux)
    Ŝ₀ = (Xa' * d.Mx * X₀) * S₀ * (V₀' * d.Mv * V̂)
    S₁ = dense_spline_midpoint(
        S -> Xa' * d.Mx * F(dense_spline_phi(d, F0 .+ Xa * S * V̂')) * d.Mv * V̂, Ŝ₀, τ)
    return dense_spline_truncate(d, Xa * S₁ * V̂', d.plus, r⁺)
end

# one step of the low-rank parity splitting from the parity state Y at the ranks of Y: the formed
# (f⁺, f⁻) after it
function dense_spline_parity_step(d, Y, τ)
    p, m = Y.plus, Y.minus
    r⁺, r⁻ = size(p.S, 1), size(m.S, 1)
    fp = p.X * p.S * p.V'
    fm = dense_spline_fminus(d, Y.f0, fp, m.X * m.S * m.V', τ / 2, r⁻)
    fp = dense_spline_fplus(d, Y.f0, p.X, p.S, p.V, fm, τ, r⁺)
    return fp, dense_spline_fminus(d, Y.f0, fp, fm, τ / 2, r⁻)
end

# one step of the dense full-order parity splitting: f⁻ by τ/2, the implicit midpoint step of f⁺
# by τ with f⁻ frozen, f⁻ by τ/2; no truncation
function dense_spline_full_parity_step(d, f0, fp, fm, τ)
    F0 = ones(d.T, d.nx) * f0'
    fminus(fp, fm) = (
        g = F0 .+ fp; fm .+ (τ / 2) .* dense_spline_field(d, g, dense_spline_phi(d, g)))
    fm = fminus(fp, fm)
    fp = dense_spline_midpoint(y -> dense_spline_field(d, fm, dense_spline_phi(d, F0 .+ y)), fp, τ)
    return fp, fminus(fp, fm)
end
