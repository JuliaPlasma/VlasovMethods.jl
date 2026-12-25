# The reference code path of the kernels of the low-rank steps, which the steps must match to
# round-off: `_parity_basis` on a spline space factorises the half mass matrix Eᵀ Mv E on every
# call, `_rk4!` allocates its stages, its stage inputs and its result, the residual of
# `_midpoint_gmres` forms its midpoint by broadcast, and the K-, L- and S-fields and the
# potentials of `LowRankFields1D1V` and `SplineLowRankFields1D1V` allocate their scratch on every
# call. The steps of BUG, AugmentedBUG, MidpointBUG and ProjectorSplitting, the f⁻ substep and the
# f⁺ step of LowRankParitySplitting and the fixed-point midpoint `_parity_midpoint` have reference
# forms too, with new arrays for their stages, products, stacked factors and iterates, and with
# whole fields on stacked factors. `with_reference_path(f)` adds each kernel and each step as a
# more specific method of the package's function, runs `f` in the latest world, and deletes the
# methods again, so a step that runs inside `f` takes the reference code. `REFERENCE_CALLS`
# counts the calls of each kernel, the field entry points under `:fields`, the steps and the
# parity substeps under `:steps` and the fixed-point midpoints under `:parity_midpoint`, so that a
# test can show that the step reached them.

using LinearAlgebra: Diagonal, UpperTriangular, dot, issuccess, ldiv!, lu, mul!, norm, qr,
                     rmul!,
                     svd
using PoissonSolvers: PoissonSolvers
using Random: Xoshiro, randn
using SimpleSplines: SimpleSplines
using Test: @test
using VlasovMethods: VlasovMethods

const REFERENCE_CALLS = Dict(
    :parity_basis => 0, :rk4 => 0, :midpoint_gmres => 0, :fields => 0,
    :steps => 0, :parity_midpoint => 0)

# The step and the reference compile apart, so FMA contraction and the order of a sum may differ
# between them by a few ulp. `agree` compares two arrays of the same size to `bound * eps(T)` in
# norm, by default `8 * eps(T)`. Round-off of size ε turns the singular vector of a weight σ by
# about ε / σ, so after a truncation by a singular value decomposition the factors of weak
# directions are not determined to round-off; the state X S Vᵀ is the quantity to compare there.
function agree(a::AbstractArray{T}, b::AbstractArray{T};
        bound = 8) where {T <: AbstractFloat}
    return size(a) == size(b) && isapprox(a, b; rtol = bound * eps(T))
end

# one step of the classical RK4 tableau, b = (1, 2, 2, 1)/6, with a new array for each stage,
# each stage input and the result
function reference_rk4(rhs!, y, t, τ)
    k1 = rhs!(similar(y), y, t)
    k2 = rhs!(similar(y), y .+ (τ / 2) .* k1, t + τ / 2)
    k3 = rhs!(similar(y), y .+ (τ / 2) .* k2, t + τ / 2)
    k4 = rhs!(similar(y), y .+ τ .* k3, t + τ)
    return y .+ (τ / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

# the parity basis with the half map and the Cholesky factor of Eᵀ Mv E built in the call
function reference_parity_basis(space, Vfix::AbstractMatrix{T}, A::AbstractMatrix{T},
        parity) where {T}
    nv = size(space)[2]
    E = VlasovMethods._half_map(T, nv, parity)
    nh = size(E, 2)
    m = size(Vfix, 2)
    B = hcat(Vfix[1:nh, :], (A[1:nh, :] .+ parity .* A[nv:-1:(nv + 1 - nh), :]) ./ 2)
    n = min(nh, size(B, 2))
    U = VlasovMethods._upper_cholesky(E' * (space.Mv * E))
    Q = UpperTriangular(U) \ Matrix(qr(U * B).Q)[:, 1:n]
    Q[:, 1:m] .= Vfix[1:nh, :]
    return E * Q
end

# the Newton–GMRES midpoint solve with the midpoint formed by broadcast in every residual
function reference_midpoint_gmres(R, R_lin, y₀, τ, name; tol, max_iterations)
    GS = VlasovMethods.GeometricSolvers
    all(isfinite, y₀) || return copy(y₀)
    T = eltype(y₀)
    τ_T = T(τ)
    tol_T = T(tol)
    r₀ = R(y₀)
    pred = y₀ .+ τ_T .* r₀
    all(isfinite, pred) || return pred
    scale = max(norm(y₀), norm(τ_T .* r₀))
    f_abstol = tol_T * scale + VlasovMethods._parity_roundoff_floor(T, y₀)
    isfinite(scale) && isfinite(f_abstol) || error("non-finite residual scale")
    sz = size(y₀)
    x₀ = vec(y₀)
    function residual!(r, x, p)
        ym = reshape(x, sz)
        r .= x .- x₀ .- τ_T .* vec(R(y₀ ./ 2 .+ ym ./ 2))
        return r
    end
    function jvp!(Jv, x, w, p)
        W = reshape(w, sz)
        Jv .= w .- (τ_T / 2) .* vec(R_lin(W))
        return Jv
    end
    solver = GS.Newton(;
        linsolve = GS.GMRES(; maxiter = 100, restart = 30, forcing = GS.FixedForcing(1e-3)),
        jacobian = GS.JVPFunction(jvp!))
    options = GS.Options(T;
        f_abstol, f_reltol = 0, x_reltol = 0, rate_test = false, max_iterations)
    x, status = GS.solve(GS.NonlinearProblem(residual!), copy(x₀), solver; options)
    status.code === GS.SUCCESS ||
        error("the reference midpoint solve returned $(status.code)")
    return reshape(x, sz)
end

# The fields and the potentials of the grid workspace, each with a new array for its scratch, its
# potential and its density on every call.
const RVM = VlasovMethods

function reference_velocity_sum(V, w::RVM.LowRankFields1D1V)
    RVM._bounded(w) || return vec(sum(V; dims = 1))
    return vec(sum(view(V, 2:(w.arakawa.nv - 1), :); dims = 1))
end

function reference_green!(ϕ, Y, u, w::RVM.LowRankFields1D1V)
    ρ = Y * u
    ρ .*= w.arakawa.hv
    return mul!(ϕ, w.G, ρ)
end

function reference_potential!(ϕ::Vector{T}, K::Matrix{T}, V::Matrix{T},
        w::RVM.LowRankFields1D1V{T}) where {T}
    nx, nv = w.arakawa.nx, w.arakawa.nv
    length(ϕ) == size(K, 1) == nx && size(V, 1) == nv && size(K, 2) == size(V, 2) ||
        throw(DimensionMismatch(
            "_potential! on a $nx × $nv grid takes ϕ of length $nx, K of $nx rows and V of " *
            "$nv rows, with as many columns each; got ϕ of length $(length(ϕ)), K of size " *
            "$(size(K)) and V of size $(size(V))"))
    RVM._check_alias("_potential!", "ϕ", ϕ, (K = K, V = V))
    return reference_green!(ϕ, K, reference_velocity_sum(V, w), w)
end

function reference_potential!(ϕ::Vector{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::RVM.LowRankFields1D1V{T}) where {T}
    nx, nv = w.arakawa.nx, w.arakawa.nv
    r = size(X, 2)
    length(ϕ) == nx && size(X) == (nx, r) && size(V) == (nv, r) && size(S) == (r, r) ||
        throw(DimensionMismatch(
            "_potential! on a $nx × $nv grid takes ϕ of length $nx, X of $nx rows, V of " *
            "$nv rows and S of size r × r, with r the columns of X and V; got ϕ of length " *
            "$(length(ϕ)), X of size $(size(X)), S of size $(size(S)) and V of size " *
            "$(size(V))"))
    RVM._check_alias("_potential!", "ϕ", ϕ, (X = X, S = S, V = V))
    return reference_green!(ϕ, X, S * reference_velocity_sum(V, w), w)
end

function reference_kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::RVM.LowRankFields1D1V{T}) where {T}
    RVM._check_kfield(K̇, K, V, w)
    ϕ = reference_potential!(Vector{T}(undef, w.arakawa.nx), K, V, w)
    return reference_kfield!(K̇, K, V, w, ϕ)
end

# periodic row shift Y[mod1(i + s, n), :], independent of `RVM._shifted_matrix!`
reference_shift(Y, s) = s == 0 ? Y : circshift(Y, (-s, 0))

function reference_kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::RVM.LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_kfield(K̇, K, V, w, ϕ)
    RVM._check_alias("_kfield!", "K̇", K̇, (K = K, V = V, ϕ = ϕ))
    RVM._bounded(w) && return reference_bounded_kfield!(K̇, K, V, w, ϕ)
    isempty(K̇) && return K̇
    (; arakawa, kinetic) = w
    A = arakawa.A
    r = size(K, 2)
    ϕ̃, k̃ = similar(ϕ), similar(kinetic)
    M0, Mk = Matrix{T}(undef, r, r), Matrix{T}(undef, r, r)
    tmp = similar(K)

    fill!(K̇, zero(T))
    for ev in -1:1
        Vs = reference_shift(V, ev)
        mul!(M0, Vs', V)
        for ex in -1:1
            Ks = reference_shift(K, ex)
            RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev))
            mul!(tmp, Ks, M0)
            K̇ .+= ϕ̃ .* tmp
            RVM._stencil_sum!(k̃, kinetic, RVM._k_coefficients(A, ex, ev))
            mul!(Mk, Vs', k̃ .* V)
            mul!(K̇, Ks, Mk, true, true)
        end
    end
    return rmul!(K̇, arakawa.factor * arakawa.hv)
end

function reference_lfield!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
        w::RVM.LowRankFields1D1V{T}) where {T}
    RVM._check_lfield(L̇, X, L, w)
    ϕ = reference_potential!(Vector{T}(undef, w.arakawa.nx), X, L, w)
    return reference_lfield!(L̇, X, L, w, ϕ)
end

function reference_lfield!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
        w::RVM.LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_lfield(L̇, X, L, w, ϕ)
    RVM._check_alias("_lfield!", "L̇", L̇, (X = X, L = L, ϕ = ϕ))
    RVM._bounded(w) && return reference_bounded_lfield!(L̇, X, L, w, ϕ)
    isempty(L̇) && return L̇
    (; arakawa, kinetic) = w
    A = arakawa.A
    r = size(L, 2)
    ϕ̃, k̃ = similar(ϕ), similar(kinetic)
    Nϕ, N0 = Matrix{T}(undef, r, r), Matrix{T}(undef, r, r)
    tmp = similar(L)

    fill!(L̇, zero(T))
    for ex in -1:1
        Xs = reference_shift(X, ex)
        mul!(N0, Xs', X)
        for ev in -1:1
            Ls = reference_shift(L, ev)
            RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev))
            mul!(Nϕ, Xs', ϕ̃ .* X)
            mul!(L̇, Ls, Nϕ, true, true)
            RVM._stencil_sum!(k̃, kinetic, RVM._k_coefficients(A, ex, ev))
            mul!(tmp, Ls, N0)
            L̇ .+= k̃ .* tmp
        end
    end
    return rmul!(L̇, arakawa.factor * arakawa.hx)
end

function reference_sfield!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::RVM.LowRankFields1D1V{T}) where {T}
    RVM._check_sfield(Ṡ, X, S, V, w)
    ϕ = reference_potential!(Vector{T}(undef, w.arakawa.nx), X, S, V, w)
    return reference_sfield!(Ṡ, X, S, V, w, ϕ)
end

function reference_sfield!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::RVM.LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_sfield(Ṡ, X, S, V, w, ϕ)
    RVM._check_alias("_sfield!", "Ṡ", Ṡ, (X = X, S = S, V = V, ϕ = ϕ))
    RVM._bounded(w) && return reference_bounded_sfield!(Ṡ, X, S, V, w, ϕ)
    isempty(Ṡ) && return Ṡ
    (; arakawa, kinetic) = w
    A = arakawa.A
    ϕ̃, k̃ = similar(ϕ), similar(kinetic)
    Nϕ, N0, Mk, B = similar(S), similar(S), similar(S), similar(S)
    M0s = ntuple(idx -> mul!(similar(S), reference_shift(V, idx - 2)', V), 3)

    fill!(Ṡ, zero(T))
    for ex in -1:1
        Xs = reference_shift(X, ex)
        mul!(N0, Xs', X)
        for (idx, ev) in enumerate(-1:1)
            RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev))
            mul!(Nϕ, Xs', ϕ̃ .* X)
            mul!(B, S, M0s[idx])
            mul!(Ṡ, Nϕ', B, true, true)
            Vs = reference_shift(V, ev)
            RVM._stencil_sum!(k̃, kinetic, RVM._k_coefficients(A, ex, ev))
            mul!(Mk, Vs', k̃ .* V)
            mul!(B, S, Mk)
            mul!(Ṡ, N0', B, true, true)
        end
    end
    return rmul!(Ṡ, arakawa.factor * arakawa.hx * arakawa.hv)
end

# Scalar periodic shifted Gram and apply helpers for the bounded and potential-only references.
reference_interior(n, s) = max(1, 1 - s):min(n, n - s)

# M[a, b] = Σ_i Y[i + s, a] Y[i, b], periodic in i
function reference_shifted_gram!(M, Y, s)
    n = size(Y, 1)
    for b in axes(M, 2), a in axes(M, 1)

        m = zero(eltype(M))
        s < 0 && (m += Y[n, a] * Y[1, b])
        for i in reference_interior(n, s)
            m += Y[i + s, a] * Y[i, b]
        end
        s > 0 && (m += Y[1, a] * Y[n, b])
        M[a, b] = m
    end
    return M
end

# M[a, b] = Σ_i Y[i + s, a] u[i] Y[i, b], periodic in i
function reference_shifted_gram!(M, Y, s, u)
    n = size(Y, 1)
    for b in axes(M, 2), a in axes(M, 1)

        m = zero(eltype(M))
        s < 0 && (m += Y[n, a] * u[1] * Y[1, b])
        for i in reference_interior(n, s)
            m += Y[i + s, a] * u[i] * Y[i, b]
        end
        s > 0 && (m += Y[1, a] * u[n] * Y[n, b])
        M[a, b] = m
    end
    return M
end

# out[i, b] += Σ_a Y[i + s, a] (p[i] P[a, b] + Q[a, b]), periodic in i
function reference_shifted_apply!(out, Y, s, p, P, Q)
    n = size(Y, 1)
    for b in axes(out, 2), a in axes(Y, 2)

        pab, qab = P[a, b], Q[a, b]
        s < 0 && (out[1, b] += Y[n, a] * (p[1] * pab + qab))
        for i in reference_interior(n, s)
            out[i, b] += Y[i + s, a] * (p[i] * pab + qab)
        end
        s > 0 && (out[n, b] += Y[1, a] * (p[n] * pab + qab))
    end
    return out
end

# The bounded reference fields restrict their velocity sums to the unknowns j = 2 … nv-1 by these
# loops over a range of rows, with no wrap: the j in 2:(n - 1) with j + s and j + t in 2:(n - 1)
reference_unknowns(n, s, t = 0) = max(2, 2 - s, 2 - t):min(n - 1, n - 1 - s, n - 1 - t)

# M[a, b] = Σ_{j ∈ js} Y[j + s, a] Y[j, b]
function reference_cut_gram!(M, Y, s, js)
    for b in axes(M, 2), a in axes(M, 1)

        m = zero(eltype(M))
        for j in js
            m += Y[j + s, a] * Y[j, b]
        end
        M[a, b] = m
    end
    return M
end

# M[a, b] = Σ_{j ∈ js} Y[j + s, a] u[j] Y[j, b]
function reference_cut_gram!(M, Y, s, js, u)
    for b in axes(M, 2), a in axes(M, 1)

        m = zero(eltype(M))
        for j in js
            m += Y[j + s, a] * u[j] * Y[j, b]
        end
        M[a, b] = m
    end
    return M
end

# out[j, b] += Σ_a Y[j + s, a] P[a, b], for j ∈ js
function reference_cut_apply!(out, Y, s, js, P)
    for b in axes(out, 2), a in axes(Y, 2)

        pab = P[a, b]
        for j in js
            out[j, b] += Y[j + s, a] * pab
        end
    end
    return out
end

# out[j, b] += Σ_a Y[j + s, a] u[j] P[a, b], for j ∈ js
function reference_cut_apply!(out, Y, s, js, u, P)
    for b in axes(out, 2), a in axes(Y, 2)

        pab = P[a, b]
        for j in js
            out[j, b] += Y[j + s, a] * u[j] * pab
        end
    end
    return out
end

function reference_bounded_kfield!(K̇, K, V, w, ϕ)
    (; arakawa, kinetic) = w
    A, nv = arakawa.A, arakawa.nv
    r = size(K, 2)
    T = eltype(K̇)
    ϕ̃, k̃ = similar(ϕ), similar(kinetic)
    M, Mk, Z = Matrix{T}(undef, r, r), Matrix{T}(undef, r, r), zeros(T, r, r)

    fill!(K̇, zero(T))
    for ex in -1:1, ev in -1:1

        RVM._stencil_sum!(k̃, kinetic, RVM._k_coefficients(A, ex, ev))
        reference_cut_gram!(Mk, V, ev, reference_unknowns(nv, ev), k̃)
        for dv in -1:1
            RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev, dv))
            reference_cut_gram!(M, V, ev, reference_unknowns(nv, ev, dv))
            reference_shifted_apply!(K̇, K, ex, ϕ̃, M, dv == 0 ? Mk : Z)
        end
    end
    return rmul!(K̇, arakawa.factor * arakawa.hv)
end

function reference_bounded_lfield!(L̇, X, L, w, ϕ)
    (; arakawa, kinetic) = w
    A, nv = arakawa.A, arakawa.nv
    r = size(L, 2)
    T = eltype(L̇)
    ϕ̃, k̃ = similar(ϕ), similar(kinetic)
    Nϕ, N0 = Matrix{T}(undef, r, r), Matrix{T}(undef, r, r)

    fill!(L̇, zero(T))
    for ex in -1:1, ev in -1:1

        RVM._stencil_sum!(k̃, kinetic, RVM._k_coefficients(A, ex, ev))
        reference_shifted_gram!(N0, X, ex)
        reference_cut_apply!(L̇, L, ev, reference_unknowns(nv, ev), k̃, N0)
        for dv in -1:1
            RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev, dv))
            reference_shifted_gram!(Nϕ, X, ex, ϕ̃)
            reference_cut_apply!(L̇, L, ev, reference_unknowns(nv, ev, dv), Nϕ)
        end
    end
    return rmul!(L̇, arakawa.factor * arakawa.hx)
end

function reference_bounded_sfield!(Ṡ, X, S, V, w, ϕ)
    (; arakawa, kinetic) = w
    A, nv = arakawa.A, arakawa.nv
    ϕ̃, k̃ = similar(ϕ), similar(kinetic)
    Nϕ, N0, M, Mk, B = similar(S), similar(S), similar(S), similar(S), similar(S)

    fill!(Ṡ, zero(eltype(Ṡ)))
    for ex in -1:1, ev in -1:1

        RVM._stencil_sum!(k̃, kinetic, RVM._k_coefficients(A, ex, ev))
        reference_shifted_gram!(N0, X, ex)
        reference_cut_gram!(Mk, V, ev, reference_unknowns(nv, ev), k̃)
        mul!(B, S, Mk)
        mul!(Ṡ, N0', B, true, true)
        for dv in -1:1
            RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev, dv))
            reference_shifted_gram!(Nϕ, X, ex, ϕ̃)
            reference_cut_gram!(M, V, ev, reference_unknowns(nv, ev, dv))
            mul!(B, S, M)
            mul!(Ṡ, Nϕ', B, true, true)
        end
    end
    return rmul!(Ṡ, arakawa.factor * arakawa.hx * arakawa.hv)
end

function reference_kfield_potential!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::RVM.LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_kfield(K̇, K, V, w, ϕ)
    RVM._check_alias("_kfield_potential!", "K̇", K̇, (K = K, V = V, ϕ = ϕ))
    RVM._bounded(w) && throw(ArgumentError(
        "_kfield_potential! requires PeriodicVelocityClosure; got $(typeof(w.closure))"))
    (; arakawa) = w
    A = arakawa.A
    nx, r = size(K)
    ϕ̃ = similar(ϕ)
    M0 = Matrix{T}(undef, r, r)

    fill!(K̇, zero(T))
    for ex in -1:1, ev in -1:1

        RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev))
        reference_shifted_gram!(M0, V, ev)
        for b in axes(K̇, 2), a in axes(K, 2)

            mab = M0[a, b]
            for i in 1:nx
                K̇[i, b] += K[RVM._wrap(i + ex, nx), a] * ϕ̃[i] * mab
            end
        end
    end
    return rmul!(K̇, arakawa.factor * arakawa.hv)
end

function reference_lfield_potential!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
        w::RVM.LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_lfield(L̇, X, L, w, ϕ)
    RVM._check_alias("_lfield_potential!", "L̇", L̇, (X = X, L = L, ϕ = ϕ))
    RVM._bounded(w) && throw(ArgumentError(
        "_lfield_potential! requires PeriodicVelocityClosure; got $(typeof(w.closure))"))
    (; arakawa) = w
    A = arakawa.A
    nv, r = size(L)
    ϕ̃ = similar(ϕ)
    Nϕ = Matrix{T}(undef, r, r)

    fill!(L̇, zero(T))
    for ex in -1:1, ev in -1:1

        RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev))
        reference_shifted_gram!(Nϕ, X, ex, ϕ̃)
        for b in axes(L̇, 2), a in axes(L, 2)

            nab = Nϕ[a, b]
            for j in 1:nv
                L̇[j, b] += L[RVM._wrap(j + ev, nv), a] * nab
            end
        end
    end
    return rmul!(L̇, arakawa.factor * arakawa.hx)
end

function reference_sfield_potential!(
        Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::RVM.LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_sfield(Ṡ, X, S, V, w, ϕ)
    RVM._check_alias("_sfield_potential!", "Ṡ", Ṡ, (X = X, S = S, V = V, ϕ = ϕ))
    RVM._bounded(w) && throw(ArgumentError(
        "_sfield_potential! requires PeriodicVelocityClosure; got $(typeof(w.closure))"))
    (; arakawa) = w
    A = arakawa.A
    ϕ̃ = similar(ϕ)
    Nϕ, M0, B = similar(S), similar(S), similar(S)

    fill!(Ṡ, zero(T))
    for ex in -1:1, ev in -1:1

        RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev))
        reference_shifted_gram!(Nϕ, X, ex, ϕ̃)
        reference_shifted_gram!(M0, V, ev)
        mul!(B, S, M0)
        mul!(Ṡ, Nϕ', B, true, true)
    end
    return rmul!(Ṡ, arakawa.factor * arakawa.hx * arakawa.hv)
end

# The fields and the potentials of the spline workspace, each with new arrays for the factors at
# the quadrature nodes, the integrals, the terms of the average and the load vector on every call.
function reference_x_integrals(w, a0, a1, f0, f1, ϕ)
    wx = w.wx
    wϕ0, wϕ1 = wx .* (w.Φ0 * ϕ), wx .* (w.Φ1 * ϕ)
    P1 = a0' * (wϕ1 .* f0)
    Q1 = a0' * (wϕ0 .* f1)
    R1 = a1' * (wϕ0 .* f0)
    Q2 = a0' * (wx .* f1)
    R2 = a1' * (wx .* f0)
    return (P1, Q1, R1, Q2, R2)
end

function reference_averaged_terms((P1, Q1, R1, Q2, R2), (q1, r1, p2, q2, r2))
    return ((P1, q1 .- r1), (Q1, r1), (R1, .-q1), (Q2, r2 .- p2), (R2, p2 .- q2))
end

function reference_x_integrals_potential(w, a0, a1, f0, f1, ϕ)
    wx = w.wx
    wϕ0, wϕ1 = wx .* (w.Φ0 * ϕ), wx .* (w.Φ1 * ϕ)
    P1 = a0' * (wϕ1 .* f0)
    Q1 = a0' * (wϕ0 .* f1)
    R1 = a1' * (wϕ0 .* f0)
    return (P1, Q1, R1)
end

function reference_v_integrals_potential(w, a0, a1, f0, f1)
    wv = w.wv
    q1 = a0' * (wv .* f1)
    r1 = a1' * (wv .* f0)
    return (q1, r1)
end

function reference_averaged_terms_potential((P1, Q1, R1), (q1, r1))
    return ((P1, q1 .- r1), (Q1, r1), (R1, .-q1))
end

function reference_spline_density_potential!(ϕ, ρ, w)
    ι = w.ιx
    L = sum(ι)
    b = w.space.Mx * ρ
    b .-= (sum(b) / L) .* ι
    PoissonSolvers.solve!(ϕ, w.solver, b)
    ϕ .-= dot(ι, ϕ) / L
    return ϕ
end

function reference_potential!(ϕ::Vector{T}, K::Matrix{T}, V::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}) where {T}
    nx, nv = size(w.space)
    length(ϕ) == size(K, 1) == nx && size(V, 1) == nv && size(K, 2) == size(V, 2) ||
        throw(DimensionMismatch(
            "_potential! on a spline space of $nx × $nv functions takes ϕ of length $nx, K " *
            "of $nx rows and V of $nv rows, with as many columns each; got ϕ of length " *
            "$(length(ϕ)), K of size $(size(K)) and V of size $(size(V))"))
    RVM._check_alias("_potential!", "ϕ", ϕ, (K = K, V = V))
    return reference_spline_density_potential!(ϕ, K * (V' * w.ιv), w)
end

function reference_potential!(ϕ::Vector{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}) where {T}
    nx, nv = size(w.space)
    r = size(X, 2)
    length(ϕ) == nx && size(X) == (nx, r) && size(V) == (nv, r) && size(S) == (r, r) ||
        throw(DimensionMismatch(
            "_potential! on a spline space of $nx × $nv functions takes ϕ of length $nx, X of " *
            "$nx rows, V of $nv rows and S of size r × r, with r the columns of X and V; got " *
            "ϕ of length $(length(ϕ)), X of size $(size(X)), S of size $(size(S)) and V of " *
            "size $(size(V))"))
    RVM._check_alias("_potential!", "ϕ", ϕ, (X = X, S = S, V = V))
    return reference_spline_density_potential!(ϕ, X * (S * (V' * w.ιv)), w)
end

function reference_kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}) where {T}
    RVM._check_spline_kfield(K̇, K, V, w)
    ϕ = reference_potential!(Vector{T}(undef, size(w.space)[1]), K, V, w)
    return reference_kfield!(K̇, K, V, w, ϕ)
end

function reference_kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_spline_kfield(K̇, K, V, w, ϕ)
    RVM._check_alias("_kfield!", "K̇", K̇, (K = K, V = V, ϕ = ϕ))
    V0, V1 = w.Ψ0 * V, w.Ψ1 * V
    x = reference_x_integrals(w, w.Φ0, w.Φ1, w.Φ0 * K, w.Φ1 * K, ϕ)
    v = RVM._v_integrals(w, V0, V1, V0, V1)
    RVM._sum_products!(K̇, reference_averaged_terms(x, v))
    return RVM._mass_solve!(w.space.Ux, K̇)
end

function reference_lfield!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}) where {T}
    RVM._check_spline_lfield(L̇, X, L, w)
    ϕ = reference_potential!(Vector{T}(undef, size(w.space)[1]), X, L, w)
    return reference_lfield!(L̇, X, L, w, ϕ)
end

function reference_lfield!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_spline_lfield(L̇, X, L, w, ϕ)
    RVM._check_alias("_lfield!", "L̇", L̇, (X = X, L = L, ϕ = ϕ))
    X0, X1 = w.Φ0 * X, w.Φ1 * X
    x = reference_x_integrals(w, X0, X1, X0, X1, ϕ)
    v = RVM._v_integrals(w, w.Ψ0, w.Ψ1, w.Ψ0 * L, w.Ψ1 * L)
    RVM._sum_products!(L̇, map(reverse, reference_averaged_terms(x, v)))
    return RVM._mass_solve!(w.space.Uv, L̇)
end

function reference_sfield!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}) where {T}
    RVM._check_spline_sfield(Ṡ, X, S, V, w)
    ϕ = reference_potential!(Vector{T}(undef, size(w.space)[1]), X, S, V, w)
    return reference_sfield!(Ṡ, X, S, V, w, ϕ)
end

function reference_sfield!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_spline_sfield(Ṡ, X, S, V, w, ϕ)
    RVM._check_alias("_sfield!", "Ṡ", Ṡ, (X = X, S = S, V = V, ϕ = ϕ))
    X0, X1 = w.Φ0 * X, w.Φ1 * X
    V0, V1 = w.Ψ0 * V, w.Ψ1 * V
    x = reference_x_integrals(w, X0, X1, X0 * S, X1 * S, ϕ)
    v = RVM._v_integrals(w, V0, V1, V0, V1)
    return RVM._sum_products!(Ṡ, reference_averaged_terms(x, v))
end

function reference_lowrank_potential(
        X, S, V, w::RVM.SplineLowRankFields1D1V{T}, t) where {T}
    reference_potential!(Vector{T}(undef, size(w.space)[1]), X, S, V, w)
end
function reference_lowrank_potential(X, L, w::RVM.SplineLowRankFields1D1V{T}, t) where {T}
    reference_potential!(Vector{T}(undef, size(w.space)[1]), X, L, w)
end

function reference_kfield_potential!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_spline_kfield(K̇, K, V, w, ϕ)
    RVM._check_alias("_kfield_potential!", "K̇", K̇, (K = K, V = V, ϕ = ϕ))
    V0, V1 = w.Ψ0 * V, w.Ψ1 * V
    x = reference_x_integrals_potential(w, w.Φ0, w.Φ1, w.Φ0 * K, w.Φ1 * K, ϕ)
    v = reference_v_integrals_potential(w, V0, V1, V0, V1)
    RVM._sum_products!(K̇, reference_averaged_terms_potential(x, v))
    return RVM._mass_solve!(w.space.Ux, K̇)
end

function reference_lfield_potential!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_spline_lfield(L̇, X, L, w, ϕ)
    RVM._check_alias("_lfield_potential!", "L̇", L̇, (X = X, L = L, ϕ = ϕ))
    X0, X1 = w.Φ0 * X, w.Φ1 * X
    x = reference_x_integrals_potential(w, X0, X1, X0, X1, ϕ)
    v = reference_v_integrals_potential(w, w.Ψ0, w.Ψ1, w.Ψ0 * L, w.Ψ1 * L)
    RVM._sum_products!(L̇, map(reverse, reference_averaged_terms_potential(x, v)))
    return RVM._mass_solve!(w.space.Uv, L̇)
end

function reference_sfield_potential!(
        Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
        w::RVM.SplineLowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_spline_sfield(Ṡ, X, S, V, w, ϕ)
    RVM._check_alias("_sfield_potential!", "Ṡ", Ṡ, (X = X, S = S, V = V, ϕ = ϕ))
    X0, X1 = w.Φ0 * X, w.Φ1 * X
    V0, V1 = w.Ψ0 * V, w.Ψ1 * V
    x = reference_x_integrals_potential(w, X0, X1, X0 * S, X1 * S, ϕ)
    v = reference_v_integrals_potential(w, V0, V1, V0, V1)
    return RVM._sum_products!(Ṡ, reference_averaged_terms_potential(x, v))
end

# The step functions of the low-rank steps with a new array for every stage, product, padded or
# stacked factor, slice and copy, and the parity steps with whole fields on stacked factors. Each
# calls the kernels above through the package's functions, so the reference kernels serve them
# and their counts hold.

reference_basis(A, h) = Matrix(qr(sqrt(h) .* A).Q) ./ sqrt(h)
reference_basis_x(space::RVM.GridFactorSpace, A) = reference_basis(A, step(space.x))
reference_basis_v(space::RVM.GridFactorSpace, A) = reference_basis(A, step(space.v))
reference_basis_x(space::RVM.SplineFactorSpace, A) = RVM._basis_x(space, A)
reference_basis_v(space::RVM.SplineFactorSpace, A) = RVM._basis_v(space, A)
reference_pad(A, n) = hcat(A, zeros(eltype(A), size(A, 1), n - size(A, 2)))

function reference_sstep(X, S₀, V, w, t, τ, ws)
    p, q = size(S₀)
    n = max(p, q)
    Xn, Vn = reference_pad(X, n), reference_pad(V, n)
    Sn = zeros(eltype(S₀), n, n)
    Sn[1:p, 1:q] .= S₀
    S₁ = RVM._rk4!((Ṡ, S, s) -> RVM._sfield!(Ṡ, Xn, S, Vn, w), similar(Sn), Sn, t, τ,
        RVM._rk4_stages!(ws, Sn))
    return S₁[1:p, 1:q]
end

function reference_klsteps(X, S, V, w, t, τ, ws)
    K₀, L₀ = X * S, V * S'
    K = RVM._rk4!((K̇, K, s) -> RVM._kfield!(K̇, K, V, w), similar(K₀), K₀, t, τ,
        RVM._rk4_stages!(ws, K₀))
    L = RVM._rk4!((L̇, L, s) -> RVM._lfield!(L̇, X, L, w), similar(L₀), L₀, t, τ,
        RVM._rk4_stages!(ws, L₀))
    return K, L
end

function reference_augmented(X, S, V, w, space, t, τ, ws)
    K, L = reference_klsteps(X, S, V, w, t, τ, ws)
    X̂, V̂ = reference_basis_x(space, hcat(K, X)), reference_basis_v(space, hcat(L, V))
    Ŝ₀ = RVM.inner_x(space, X̂, X) * S * RVM.inner_v(space, V, V̂)
    return X̂, reference_sstep(X̂, Ŝ₀, V̂, w, t, τ, ws), V̂
end

function reference_truncate(method, X̂, Ŝ, V̂, r)
    T = eltype(Ŝ)
    all(isfinite, Ŝ) || return X̂[:, 1:r], fill(T(NaN), r, r), V̂[:, 1:r], T(NaN)
    F = svd(Ŝ)
    r₁ = RVM._truncation_rank(method, F.S, r)
    return X̂ * F.U[:, 1:r₁], Matrix(Diagonal(F.S[1:r₁])), V̂ * F.V[:, 1:r₁],
    norm(F.S[(r₁ + 1):end])
end

function reference_bug_step(::RVM.BUG, X, S, V, w, space, t, τ)
    ws = RVM._rk4_workspace(eltype(S))
    K, L = reference_klsteps(X, S, V, w, t, τ, ws)
    X₁, V₁ = reference_basis_x(space, K), reference_basis_v(space, L)
    S₀ = RVM.inner_x(space, X₁, X) * S * RVM.inner_v(space, V, V₁)
    return X₁, reference_sstep(X₁, S₀, V₁, w, t, τ, ws), V₁, zero(eltype(S))
end

function reference_bug_step(method::RVM.AugmentedBUG, X, S, V, w, space, t, τ)
    ws = RVM._rk4_workspace(eltype(S))
    return reference_truncate(
        method, reference_augmented(X, S, V, w, space, t, τ, ws)..., size(S, 1))
end

function reference_bug_step(method::RVM.MidpointBUG, X, S, V, w, space, t, τ)
    ws = RVM._rk4_workspace(eltype(S))
    Û, Ŝ½, V̂ = reference_augmented(X, S, V, w, space, t, τ / 2, ws)
    K½, L½ = Û * Ŝ½, V̂ * Ŝ½'
    FV = RVM._kfield!(similar(K½), K½, V̂, w)
    FU = RVM._lfield!(similar(L½), Û, L½, w)
    Ū = reference_basis_x(space, hcat(Û, τ .* FV))
    V̄ = reference_basis_v(space, hcat(V̂, τ .* FU))
    S̄₀ = RVM.inner_x(space, Ū, X) * S * RVM.inner_v(space, V, V̄)
    return reference_truncate(
        method, Ū, reference_sstep(Ū, S̄₀, V̄, w, t, τ, ws), V̄, size(S, 1))
end

function reference_backward_sstep(X, S, V, field, t, τ, ws)
    RVM._rk4!((Ṡ, S, s) -> (RVM._lowrank_sfield!(Ṡ, X, S, V, field, s); Ṡ .= .-Ṡ),
        similar(S), S, t, τ, RVM._rk4_stages!(ws, S))
end

function reference_kstep(K, V, field, t, τ, ws)
    RVM._rk4!((K̇, K, s) -> RVM._lowrank_kfield!(K̇, K, V, field, s), similar(K), K, t, τ,
        RVM._rk4_stages!(ws, K))
end

function reference_lstep(X, L, field, t, τ, ws)
    RVM._rk4!((L̇, L, s) -> RVM._lowrank_lfield!(L̇, X, L, field, s), similar(L), L, t, τ,
        RVM._rk4_stages!(ws, L))
end

function reference_lstep(X, L, field, t, τ, ϕ, ws)
    RVM._rk4!((L̇, L, s) -> RVM._lowrank_lfield!(L̇, X, L, field, s, ϕ), similar(L), L, t, τ,
        RVM._rk4_stages!(ws, L))
end

function reference_projector_step!(Y, ::RVM.ProjectorSplitting{:lie}, field, t, τ)
    RVM._check_field_workspace(Y.space, field, "ProjectorSplitting")
    T = eltype(Y)
    τ = RVM._finite_step(τ, T)
    t = T(t)
    ws = RVM._rk4_workspace(T)
    K = reference_kstep(Y.X * Y.S, Y.V, field, t, τ, ws)
    X, S₁ = RVM.orthonormalize_x(Y.space, K)
    S₂ = reference_backward_sstep(X, S₁, Y.V, field, t, τ, ws)
    L = reference_lstep(X, Y.V * S₂', field, t, τ, ws)
    V, R = RVM.orthonormalize_v(Y.space, L)
    Y.X, Y.S, Y.V, Y.nfixed = X, permutedims(R), V, 0
    return Y
end

function reference_projector_step!(Y, ::RVM.ProjectorSplitting{:strang}, field, t, τ)
    RVM._check_field_workspace(Y.space, field, "ProjectorSplitting")
    T = eltype(Y)
    τ = RVM._finite_step(τ, T)
    t = T(t)
    τ½ = τ / 2
    t½ = t + τ½
    V₀ = Y.V
    ws = RVM._rk4_workspace(T)
    K₁ = reference_kstep(Y.X * Y.S, V₀, field, t, τ½, ws)
    X₁, S₁ = RVM.orthonormalize_x(Y.space, K₁)
    S₂ = reference_backward_sstep(X₁, S₁, V₀, field, t, τ½, ws)
    L₀ = V₀ * S₂'
    ϕ₀ = RVM._lowrank_potential(X₁, S₂, V₀, field, t)
    L½ = reference_lstep(X₁, L₀, field, t, τ½, ϕ₀, ws)
    ϕ½ = RVM._lowrank_potential(X₁, L½, field, t½)
    L₁ = reference_lstep(X₁, L₀, field, t, τ, ϕ½, ws)
    V₁, R = RVM.orthonormalize_v(Y.space, L₁)
    S₃ = reference_backward_sstep(X₁, permutedims(R), V₁, field, t½, τ½, ws)
    K₂ = reference_kstep(X₁ * S₃, V₁, field, t½, τ½, ws)
    X₂, S₄ = RVM.orthonormalize_x(Y.space, K₂)
    Y.X, Y.S, Y.V, Y.nfixed = X₂, S₄, V₁, 0
    return Y
end

function reference_velocity_range(field::RVM.LowRankFields1D1V, V)
    kinetic = field.kinetic
    return reduce(hcat,
        [q == 2 ? circshift(V, (t, 0)) : circshift(kinetic, q) .* circshift(V, (t, 0))
         for t in -1:1 for q in -1:2])
end

function reference_velocity_range(w::RVM.SplineLowRankFields1D1V, V)
    return RVM._mass_solve!(w.space.Uv,
        reduce(hcat, RVM._v_integrals(w, w.Ψ0, w.Ψ1, w.Ψ0 * V, w.Ψ1 * V)))
end

function reference_weighted_moment_bases(space::RVM.GridFactorSpace{T}, parity, σ::T) where {T}
    v = collect(T, space.v)
    w = exp.(-(v .^ 2) ./ (2 * σ^2))
    if parity > 0
        M = hcat(ones(T, length(v)), v .^ 2)
        Ψ = hcat(w, (v .^ 2) .* w)
    else
        M = reshape(v, :, 1)
        Ψ = reshape(v .* w, :, 1)
    end
    return M, Ψ
end

function reference_weighted_moment_bases(
        space::RVM.SplineFactorSpace{T}, parity, σ::T) where {T}
    q = space.vquadrature
    v = Vector{T}(SimpleSplines.quadrature_nodes(q))
    wv = Vector{T}(SimpleSplines.quadrature_weights(q))
    B0 = SimpleSplines.basis_values(q, 0)
    w = exp.(-(v .^ 2) ./ (2 * σ^2))
    if parity > 0
        G_M = hcat(one.(v), v .^ 2)
        G_Ψ = hcat(w, (v .^ 2) .* w)
    else
        G_M = reshape(v, :, 1)
        G_Ψ = reshape(v .* w, :, 1)
    end
    M = RVM._mass_solve!(space.Uv, Matrix{T}(B0 * (wv .* G_M)))
    Ψ = RVM._mass_solve!(space.Uv, Matrix{T}(B0 * (wv .* G_Ψ)))
    M .= (M .+ parity .* M[end:-1:1, :]) ./ 2
    Ψ .= (Ψ .+ parity .* Ψ[end:-1:1, :]) ./ 2
    return M, Ψ
end

function reference_truncate_weighted_moments(space::RVM.AbstractFactorSpace{T},
        K::AbstractMatrix{T}, V::AbstractMatrix{T}, parity; tol, minrank, rank,
        sigma::T) where {T}
    inner_v = RVM.inner_v
    ν = space isa RVM.GridFactorSpace ? sqrt(step(space.x)) * norm(K) : norm(space.Ux * K)
    isfinite(ν) || return nothing
    M, Ψ = reference_weighted_moment_bases(space, parity, sigma)
    m = size(M, 2)

    W_mac = RVM._parity_basis(space, zeros(T, size(V, 1), 0), Ψ, parity)
    W = RVM._parity_basis(space, W_mac, V, parity)
    K_W = K * inner_v(space, V, W)

    WtM = inner_v(space, W, M)
    G = inner_v(space, Ψ, M)
    F_G = lu(G; check = false)
    issuccess(F_G) || return nothing
    C_Ψ = inner_v(space, W, Ψ)
    K_mac_W = ((K_W * WtM) / F_G) * transpose(C_Ψ)
    all(isfinite, K_mac_W) || return nothing
    K_mic_W = K_W .- K_mac_W

    F = space isa RVM.GridFactorSpace ? svd(sqrt(step(space.x)) .* K_mic_W) :
        svd(space.Ux * K_mic_W)
    n = length(F.S)
    lo, hi = min(minrank - m, n), min(rank - m, n)
    r_mic = tol ≥ 1 ? lo : clamp(RVM._least_rank(F.S, tol * ν), lo, hi)
    Q_mic = F.V[:, 1:r_mic]
    K_trunc_W = K_mac_W .+ (K_mic_W * Q_mic) * transpose(Q_mic)

    V_new = RVM._parity_basis(space, W_mac, W * Q_mic, parity)
    K_new = K_trunc_W * inner_v(space, W, V_new)
    X, S = RVM.orthonormalize_x(space, K_new)
    return X, S, RVM._mirror!(V_new, parity)
end

function reference_truncate_parity_part(space::RVM.AbstractFactorSpace{T},
        K::AbstractMatrix{T}, V::AbstractMatrix{T}, parity::Int, method; tol, minrank,
        rank) where {T}
    m = parity > 0 ? 2 : 1
    if method.truncation === :weighted
        σ = RVM._weight_sigma(method, T)
        t = reference_truncate_weighted_moments(
            space, K, V, parity; tol, minrank, rank, sigma = σ)
        t === nothing && return nothing
        X, S, V′ = t
        return X, S, V′, 0
    end
    t = RVM._truncate_keeping_moments(space, K, V, m; tol, minrank, rank)
    t === nothing && return nothing
    X, S, V′ = t
    return X, S, RVM._mirror!(V′, parity), m
end

function reference_closed_space(space::RVM.GridFactorSpace{T}, X̂, field) where {T}
    return reference_basis(hcat(X̂, ones(T, length(space.x)), field.G * X̂), step(space.x))
end
reference_closed_space(space::RVM.SplineFactorSpace, X̂, w) = RVM._closed_space(space, X̂, w)

function reference_fminus_substep!(
        Y::RVM.LowRankParityDistribution{T}, method, field, τ) where {T}
    plus, minus = Y.plus, Y.minus
    space = minus.space
    nx = size(space)[1]
    r⁺ = size(plus.S, 1)
    X⁻, S⁻, V⁻ = minus.X, minus.S, minus.V
    Vg = hcat(Y.f0, plus.V)
    V = if method.truncation === :weighted
        RVM._parity_basis(space, RVM._parity_fixed_modes(space, -1),
            hcat(V⁻, reference_velocity_range(field, Vg)), -1)
    else
        RVM._parity_basis(space, V⁻[:, 1:1],
            hcat(V⁻[:, 2:end], reference_velocity_range(field, Vg)), -1)
    end
    Kg = hcat(ones(T, nx), plus.X * plus.S, zeros(T, nx, size(V, 2)))
    K̇ = RVM._kfield!(similar(Kg), Kg, hcat(Vg, V), field)
    Kinc = K̇[:, (r⁺ + 2):end]

    K = X⁻ * (S⁻ * RVM.inner_v(space, V⁻, V)) .+ τ .* Kinc
    t = reference_truncate_parity_part(space, K, V, -1, method;
        tol = T(method.tol[2]), minrank = method.minrank[2], rank = method.rank[2])
    if t === nothing
        minus.S = fill(T(NaN), size(S⁻))
        return Y
    end
    X, S, V′, nfixed = t
    minus.X, minus.S, minus.V, minus.nfixed = X, S, V′, nfixed
    return Y
end

function reference_fplus_step!(Y::RVM.LowRankParityDistribution{T}, method, field, τ) where {T}
    plus, minus = Y.plus, Y.minus
    space = plus.space
    nx, nv = size(space)
    f0 = Y.f0
    X₀, S₀, V₀ = plus.X, plus.S, plus.V
    X⁻, S⁻, V⁻ = minus.X, minus.S, minus.V
    r₀, r⁻ = size(S₀, 1), size(S⁻, 1)
    tail(r) = (r⁻ + 1):(r⁻ + r)
    stol = RVM._stage2_tol(method, T)
    max_iterations = method.max_iterations
    gmres = method.stage2_solver === :gmres
    ϕ_lin = gmres ? Vector{T}(undef, nx) : Vector{T}()

    function solve_midpoint(R, R_lin, y₀, name)
        if gmres
            return RVM._midpoint_gmres(R, R_lin, y₀, τ, name; tol = stol, max_iterations)
        end
        return RVM._midpoint(R, y₀, τ, name; tol = stol, max_iterations)
    end

    Kc, Vc = hcat(X⁻ * S⁻, zeros(T, nx, r₀)), hcat(V⁻, V₀)
    K̇ = similar(Kc)
    function kstep(K)
        ϕ = RVM._parity_potential(field, f0, K, V₀)
        return RVM._kfield!(K̇, Kc, Vc, field, ϕ)[:, tail(r₀)]
    end
    function kstep_lin(W)
        RVM._potential!(ϕ_lin, W, V₀, field)
        return RVM._kfield_potential!(K̇, Kc, Vc, field, ϕ_lin)[:, tail(r₀)]
    end
    K₁ = solve_midpoint(kstep, kstep_lin, X₀ * S₀, "K")

    Xc, Lc = hcat(X⁻, X₀), hcat(V⁻ * S⁻', zeros(T, nv, r₀))
    L̇ = similar(Lc)
    function lstep(L)
        ϕ = RVM._parity_potential(field, f0, X₀, L)
        return RVM._lfield!(L̇, Xc, Lc, field, ϕ)[:, tail(r₀)]
    end
    function lstep_lin(W)
        RVM._potential!(ϕ_lin, X₀, W, field)
        return RVM._lfield_potential!(L̇, Xc, Lc, field, ϕ_lin)[:, tail(r₀)]
    end
    L₁ = solve_midpoint(lstep, lstep_lin, V₀ * S₀', "L")

    X̂ = reference_basis_x(space, hcat(K₁, X₀))
    V̂ = if method.truncation === :weighted
        RVM._parity_basis(space, RVM._parity_fixed_modes(space, +1), hcat(V₀, L₁), +1)
    else
        RVM._parity_basis(space, V₀[:, 1:2], hcat(V₀[:, 3:end], L₁), +1)
    end
    Xa = reference_closed_space(space, X̂, field)

    na, nb = size(Xa, 2), size(V̂, 2)
    n = max(na, nb)
    Xs, Vs = hcat(X⁻, reference_pad(Xa, n)), hcat(V⁻, reference_pad(V̂, n))
    Ss = zeros(T, r⁻ + n, r⁻ + n)
    Ss[1:r⁻, 1:r⁻] .= S⁻
    Ṡ = similar(Ss)
    function sstep(S)
        ϕ = RVM._parity_potential(field, f0, Xa * S, V̂)
        return RVM._sfield!(Ṡ, Xs, Ss, Vs, field, ϕ)[tail(na), tail(nb)]
    end
    function sstep_lin(W)
        RVM._potential!(ϕ_lin, Xa * W, V̂, field)
        return RVM._sfield_potential!(Ṡ, Xs, Ss, Vs, field, ϕ_lin)[tail(na), tail(nb)]
    end
    Ŝ₀ = RVM.inner_x(space, Xa, X₀) * S₀ * RVM.inner_v(space, V₀, V̂)
    S₁ = solve_midpoint(sstep, sstep_lin, Ŝ₀, "S")
    t = reference_truncate_parity_part(space, Xa * S₁, V̂, +1, method;
        tol = T(method.tol[1]), minrank = method.minrank[1], rank = method.rank[1])
    if t === nothing
        plus.S = fill(T(NaN), size(S₀))
        return Y
    end
    X, S, V′, nfixed = t
    plus.X, plus.S, plus.V, plus.nfixed = X, S, V′, nfixed
    return Y
end

# the fixed-point midpoint iteration with a new array for every midpoint and iterate
function reference_parity_midpoint(R, y₀, τ; tol, max_iterations, abs_floor, subject,
        origin_label = "y₀")
    max_iterations ≥ 0 || throw(ArgumentError(
        "_parity_midpoint requires max_iterations ≥ 0, got $(max_iterations)"))
    T = real(eltype(y₀))
    τ_T = oftype(zero(T), τ)
    tol_T = oftype(zero(T), tol)
    floor_T = oftype(zero(T), abs_floor)
    r₀ = R(y₀)
    y1 = y₀ .+ τ_T .* r₀
    all(isfinite, y1) || return y1
    if max_iterations == 0
        r0 = norm(τ_T .* r₀)
        isfinite(r0) && r0 ≤ floor_T && return copy(y₀)
        throw(ErrorException(
            "$subject did not converge in 0 iterations: ‖r‖/‖y − $(origin_label)‖ = Inf"))
    end
    y = y₀ .+ τ_T .* R(y₀ ./ 2 .+ y1 ./ 2)
    all(isfinite, y) || return y
    if max_iterations == 1
        _, ratio, converged = RVM._parity_midpoint_check(y1, y, y₀, tol_T, floor_T)
        converged && return y1
        throw(ErrorException(
            "$subject did not converge in 1 iterations: ‖r‖/‖y − $(origin_label)‖ = $ratio"))
    end
    ratio = T(NaN)
    for _ in 2:max_iterations
        ynext = y₀ .+ τ_T .* R(y₀ ./ 2 .+ y ./ 2)
        all(isfinite, ynext) || return ynext
        r, ratio, converged = RVM._parity_midpoint_check(y, ynext, y₀, tol_T, floor_T)
        converged && return y
        isfinite(r) || break
        y = ynext
    end
    throw(ErrorException(
        "$subject did not converge in $max_iterations iterations: " *
        "‖r‖/‖y − $(origin_label)‖ = $ratio"))
end

# The workspaces of the two closures and the two gauges: a parametric type more specific than the
# `LowRankFields1D1V{T}` and `SplineLowRankFields1D1V{T}` of the package's methods, so that the
# reference methods take precedence over them and their deletion leaves those methods in place.
const ReferenceGrid{T} = RVM.LowRankFields1D1V{T, <:AbstractMatrix{T},
    <:Union{RVM.PeriodicVelocityClosure, RVM.BoundedVelocityClosure}}
const ReferenceSpline{T} = RVM.SplineLowRankFields1D1V{T, <:RVM.SplineFactorSpace{T},
    <:PoissonSolvers.PoissonSolverSpline{T}, <:AbstractMatrix{T},
    <:Union{RVM.UnshiftedKineticEnergy, RVM.ShiftedKineticEnergy}}

# the functions of the reference fields, whose methods `with_reference_path` adds and deletes
const FIELD_FUNCTIONS = (RVM._kfield!, RVM._lfield!, RVM._sfield!, RVM._potential!,
    RVM._kfield_potential!, RVM._lfield_potential!, RVM._sfield_potential!,
    RVM._lowrank_potential, RVM._spline_density_potential!)

# the functions of the reference steps, whose methods `with_reference_path` adds and deletes
const STEP_FUNCTIONS = (RVM._bug_step, RVM.lowrank_step!, RVM._parity_fminus_substep!,
    RVM._parity_fplus_step!, RVM._parity_midpoint)

# the methods of the kernels and of the steps, those of the keyword calls of `_midpoint_gmres` and
# `_parity_midpoint` included
function kernel_methods()
    kw = Tuple{NamedTuple, typeof(VlasovMethods._midpoint_gmres), Vararg{Any}}
    kw_midpoint = Tuple{NamedTuple, typeof(VlasovMethods._parity_midpoint), Vararg{Any}}
    return Set([collect(methods(VlasovMethods._rk4!));
                collect(methods(VlasovMethods._parity_basis));
                collect(methods(VlasovMethods._midpoint_gmres));
                collect(methods(Core.kwcall, kw));
                collect(methods(Core.kwcall, kw_midpoint));
                reduce(vcat, collect.(methods.(FIELD_FUNCTIONS)));
                reduce(vcat, collect.(methods.(STEP_FUNCTIONS)))])
end

# the reference methods of the steps, each step counted in `REFERENCE_CALLS[:steps]` and each
# fixed-point midpoint in `REFERENCE_CALLS[:parity_midpoint]`
function add_reference_steps()
    for W in (ReferenceGrid, ReferenceSpline)
        for M in (RVM.BUG, RVM.AugmentedBUG, RVM.MidpointBUG)
            @eval function RVM._bug_step(method::$M, X::Matrix{T}, S::Matrix{T},
                    V::Matrix{T}, w::$W{T}, space, t::T, τ::T) where {T}
                REFERENCE_CALLS[:steps] += 1
                return reference_bug_step(method, X, S, V, w, space, t, τ)
            end
        end
        @eval begin
            function RVM.lowrank_step!(Y::RVM.LowRankDistribution{T},
                    method::RVM.ProjectorSplitting{:lie, Nothing}, field::$W{T}, t,
                    τ) where {T}
                REFERENCE_CALLS[:steps] += 1
                return reference_projector_step!(Y, method, field, t, τ)
            end
            function RVM.lowrank_step!(Y::RVM.LowRankDistribution{T},
                    method::RVM.ProjectorSplitting{:strang, Nothing}, field::$W{T}, t,
                    τ) where {T}
                REFERENCE_CALLS[:steps] += 1
                return reference_projector_step!(Y, method, field, t, τ)
            end
            function RVM._parity_fminus_substep!(Y::RVM.LowRankParityDistribution{T},
                    method::RVM.LowRankParitySplitting, field::$W{T}, τ::T) where {T}
                REFERENCE_CALLS[:steps] += 1
                return reference_fminus_substep!(Y, method, field, τ)
            end
            function RVM._parity_fplus_step!(Y::RVM.LowRankParityDistribution{T},
                    method::RVM.LowRankParitySplitting, field::$W{T}, τ::T) where {T}
                REFERENCE_CALLS[:steps] += 1
                return reference_fplus_step!(Y, method, field, τ)
            end
        end
    end
    @eval function RVM._parity_midpoint(R, y₀::Matrix{T}, τ::Real; tol, max_iterations,
            abs_floor, subject, origin_label = "y₀") where {T}
        REFERENCE_CALLS[:parity_midpoint] += 1
        return reference_parity_midpoint(R, y₀, τ; tol, max_iterations, abs_floor, subject,
            origin_label)
    end
    return nothing
end

# the reference methods of the field entry points of both workspaces, each counted in
# `REFERENCE_CALLS[:fields]`
function add_reference_fields()
    for W in (ReferenceGrid, ReferenceSpline)
        @eval begin
            function RVM._kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
                    w::$W{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_kfield!(K̇, K, V, w)
            end
            function RVM._kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T}, w::$W{T},
                    ϕ::Vector{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_kfield!(K̇, K, V, w, ϕ)
            end
            function RVM._lfield!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
                    w::$W{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_lfield!(L̇, X, L, w)
            end
            function RVM._lfield!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T}, w::$W{T},
                    ϕ::Vector{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_lfield!(L̇, X, L, w, ϕ)
            end
            function RVM._sfield!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
                    w::$W{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_sfield!(Ṡ, X, S, V, w)
            end
            function RVM._sfield!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
                    w::$W{T}, ϕ::Vector{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_sfield!(Ṡ, X, S, V, w, ϕ)
            end
            function RVM._potential!(ϕ::Vector{T}, K::Matrix{T}, V::Matrix{T},
                    w::$W{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_potential!(ϕ, K, V, w)
            end
            function RVM._potential!(
                    ϕ::Vector{T}, X::Matrix{T}, S::Matrix{T}, V::Matrix{T},
                    w::$W{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_potential!(ϕ, X, S, V, w)
            end
            function RVM._kfield_potential!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
                    w::$W{T}, ϕ::Vector{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_kfield_potential!(K̇, K, V, w, ϕ)
            end
            function RVM._lfield_potential!(L̇::Matrix{T}, X::Matrix{T}, L::Matrix{T},
                    w::$W{T}, ϕ::Vector{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_lfield_potential!(L̇, X, L, w, ϕ)
            end
            function RVM._sfield_potential!(Ṡ::Matrix{T}, X::Matrix{T}, S::Matrix{T},
                    V::Matrix{T}, w::$W{T}, ϕ::Vector{T}) where {T}
                REFERENCE_CALLS[:fields] += 1
                return reference_sfield_potential!(Ṡ, X, S, V, w, ϕ)
            end
        end
    end
    @eval begin
        function RVM._lowrank_potential(X, S, V, w::ReferenceSpline{T}, t) where {T}
            REFERENCE_CALLS[:fields] += 1
            return reference_lowrank_potential(X, S, V, w, t)
        end
        function RVM._lowrank_potential(X, L, w::ReferenceSpline{T}, t) where {T}
            REFERENCE_CALLS[:fields] += 1
            return reference_lowrank_potential(X, L, w, t)
        end
        function RVM._spline_density_potential!(ϕ::Vector{T}, ρ::Vector{T},
                w::ReferenceSpline{T}) where {T}
            REFERENCE_CALLS[:fields] += 1
            return reference_spline_density_potential!(ϕ, ρ, w)
        end
    end
    return nothing
end

function with_reference_path(f)
    before = kernel_methods()
    try
        @eval function VlasovMethods._rk4!(rhs!, y₁::Matrix{T}, y::Matrix{T}, t::T, τ::T,
                stages) where {T}
            REFERENCE_CALLS[:rk4] += 1
            # a new array, as the reference allocates it, and not `y₁`: a step that hands
            # `_rk4!` an array that another live result or a later substep reads differs from it
            return reference_rk4(rhs!, y, t, τ)
        end
        @eval function VlasovMethods._parity_basis(
                space::VlasovMethods.SplineFactorSpace{T}, Vfix::Matrix{T}, A::Matrix{T},
                parity::Int) where {T}
            REFERENCE_CALLS[:parity_basis] += 1
            return reference_parity_basis(space, Vfix, A, parity)
        end
        @eval function VlasovMethods._midpoint_gmres(R, R_lin, y₀::Matrix{T}, τ::T,
                name::String; tol, max_iterations) where {T}
            REFERENCE_CALLS[:midpoint_gmres] += 1
            return reference_midpoint_gmres(R, R_lin, y₀, τ, name; tol, max_iterations)
        end
        add_reference_fields()
        add_reference_steps()
        return Base.invokelatest(f)
    finally
        foreach(Base.delete_method, setdiff(Base.invokelatest(kernel_methods), before))
    end
end

# a state with a momentum of 6.28 that is not symmetric under (x, v) → (-x, -v)
function asymmetric(T)
    (x, v) -> (1 + T(0.3) * cos(x / 2) + T(0.1) * sin(x)) *
              (exp(-(v - T(0.5))^2 / 2) + T(0.2) * v^2 * exp(-v^2 / 2) * sin(x / 2)) /
              sqrt(T(2π))
end

# a copy of a parity state, whose parts have discarded nothing
function undiscarded_copy(Y)
    part(p) = RVM.LowRankDistribution(
        p.space, copy(p.X), copy(p.S), copy(p.V); nfixed = p.nfixed)
    return RVM.LowRankParityDistribution(copy(Y.f0), part(Y.plus), part(Y.minus))
end

# `discarded` of the parts after steps of LowRankParitySplitting of length τ from Y at its ranks.
# The expected values are the norms `l2` of the differences between each substep and the same
# substep without a bound of the rank, from one state; f⁻ is truncated in two substeps, and its
# value is the sum of the two norms. A difference of two dense matrices has the round-off
# eps(T) ‖f‖, which sets the tolerance.
function check_parity_discarded(Y, field, τ, l2; truncation)
    T = eltype(Y)
    ranks = (size(Y.plus.S, 1), size(Y.minus.S, 1))
    nx, nv = size(Y)
    method = RVM.LowRankParitySplitting(ranks; truncation)
    whole = RVM.LowRankParitySplitting(
        (min(nx, cld(nv, 2)), min(nx, fld(nv, 2))); truncation, minrank = ranks)
    values(p) = p.X * p.S * p.V'
    norm_f = l2(Y.f0' .+ values(Y.plus) .+ values(Y.minus))
    close(a, b) = abs(a - b) ≤ (T === Float64 ? 1e-9 : 1e-2) * b

    Z = undiscarded_copy(Y)
    function cut(substep!, part, h)
        U = undiscarded_copy(Z)
        substep!(U, whole, field, h)
        substep!(Z, method, field, h)
        return l2(values(getfield(Z, part)) - values(getfield(U, part)))
    end
    first⁻ = cut(RVM._parity_fminus_substep!, :minus, τ / 2)
    f⁺ = cut(RVM._parity_fplus_step!, :plus, τ)
    second⁻ = cut(RVM._parity_fminus_substep!, :minus, τ / 2)
    @test min(first⁻, second⁻, f⁺) > norm_f / 1000

    Y = undiscarded_copy(Y)
    RVM.lowrank_step!(Y, method, field, 0, τ)
    @test Y.plus.discarded isa T && Y.minus.discarded isa T
    @test close(Y.plus.discarded, f⁺)
    @test close(Y.minus.discarded, first⁻ + second⁻)
    @test RVM.invariants(field, Y).discarded == hypot(Y.plus.discarded, Y.minus.discarded)

    # the second step reports its own part alone
    alone = undiscarded_copy(Y)
    RVM.lowrank_step!(Y, method, field, 0, τ)
    RVM.lowrank_step!(alone, method, field, 0, τ)
    @test (Y.plus.discarded, Y.minus.discarded) ==
          (alone.plus.discarded, alone.minus.discarded)

    # a step of length zero and a step that throws after the first truncation of f⁻ leave both
    kept = (Y.plus.discarded, Y.minus.discarded)
    RVM.lowrank_step!(Y, method, field, 0, 0)
    @test (Y.plus.discarded, Y.minus.discarded) == kept
    refused = RVM.LowRankParitySplitting(
        ranks; truncation, stage2_solver = :gmres, max_iterations = 0)
    @test_throws r"^the K-substep Newton–GMRES solve of LowRankParitySplitting returned MAXITERS" RVM.lowrank_step!(
        Y, refused, field, 0, τ)
    @test (Y.plus.discarded, Y.minus.discarded) == kept

    # a core that is not finite gives NaN
    for part in (:plus, :minus)
        Z = undiscarded_copy(Y)
        getfield(Z, part).S[1, 1] = T(NaN)
        RVM.lowrank_step!(Z, method, field, 0, τ)
        @test isnan(getfield(Z, part).discarded)
        @test isnan(RVM.invariants(field, Z).discarded)
    end
end

@isdefined(min_allocated) || include(joinpath(@__DIR__, "allocations.jl"))

# the f⁻ block and the six closures of the f⁺ step on the parity state Y, with the closed space
# and the even basis of an augmented K- and L-step
function parity_blocks(Y, field)
    T = eltype(Y)
    space = Y.plus.space
    f0 = Y.f0
    X₀, S₀, V₀ = Y.plus.X, Y.plus.S, Y.plus.V
    X⁻, S⁻, V⁻ = Y.minus.X, Y.minus.S, Y.minus.V
    V = RVM._parity_basis(space, V⁻[:, 1:1],
        hcat(V⁻[:, 2:end],
            copy(RVM._velocity_range!(field, hcat(f0, Y.plus.V)))), -1)
    K = X₀ * S₀ .+ T(0.1) .* T.(randn(Xoshiro(5), size(X₀)))
    L = V₀ * S₀' .+ T(0.1) .* T.(randn(Xoshiro(6), size(V₀)))
    X̂ = RVM._basis_x(space, hcat(K, X₀))
    V̂ = RVM._parity_basis(space, V₀[:, 1:2], hcat(V₀[:, 3:end], L), +1)
    Xa = RVM._closed_space(space, X̂, field)
    S = RVM.inner_x(space, Xa, X₀) * S₀ * RVM.inner_v(space, V₀, V̂)
    W = T.(randn(Xoshiro(7), size(S)))
    return (; f0, X₀, S₀, V₀, X⁻, S⁻, V⁻, V, K, L, Xa, V̂, S, W,
        k = RVM._parity_kstep_rates(field, f0, X⁻, S⁻, V⁻, V₀),
        l = RVM._parity_lstep_rates(field, f0, X⁻, S⁻, V⁻, X₀),
        s = RVM._parity_sstep_rates(field, f0, X⁻, S⁻, V⁻, Xa, V̂))
end

# The f⁻ block and the closures of the f⁺ step against the columns of the whole fields of the
# reference path on the stacked factors, at the potentials of `_parity_potential`, and their bytes
# once warm: each of the seven evaluations allocates nothing. The comparisons allow `256 * eps(T)`
# in norm: an entry of a field is a sum of nx or nv terms that cancel, so its round-off relative
# to the result exceeds the few ulp of its terms. A relative perturbation of size eps(T) of every
# entry of the arguments moves a field by at most 57 eps(T), in Float64 and Float32
# (`scripts/lowrank_reference_roundoff.jl`), and the bound is the smallest power of two that is at
# least four times this.
function check_parity_blocks(Y, field)
    T = eltype(Y)
    nx, nv = size(Y)
    r⁺, r⁻, r₀ = size(Y.plus.S, 1), size(Y.minus.S, 1), size(Y.plus.V, 2)
    # the stacked factors of the K-, L- and S-steps and of the f⁻ block start as NaN, so that a
    # zero tail or padding that the code leaves unwritten fails every time; the S-step pads to
    # the larger rank of Xa and V̂, which a first call gives
    fill!(RVM._buffer!(field, :kstep_K, nx, r⁻ + r₀), T(NaN))
    fill!(RVM._buffer!(field, :lstep_L, nv, r⁻ + r₀), T(NaN))
    a = parity_blocks(Y, field)
    n = max(size(a.Xa, 2), size(a.V̂, 2))
    fill!(RVM._buffer!(field, :sstep_X, nx, r⁻ + n), T(NaN))
    fill!(RVM._buffer!(field, :sstep_V, nv, r⁻ + n), T(NaN))
    b = parity_blocks(Y, field)
    (; f0, X₀, V₀, X⁻, S⁻, V⁻, V, K, L, Xa, V̂, S, W) = b
    tail(r) = (r⁻ + 1):(r⁻ + r)

    # the f⁻ block: the columns (r⁺ + 2):end of the K-field on [1 X⁺S⁺ 0] and [f0 V⁺ V]
    Kg = hcat(ones(T, nx), Y.plus.X * Y.plus.S, zeros(T, nx, size(V, 2)))
    Vg = hcat(f0, Y.plus.V, V)
    whole = reference_kfield!(similar(Kg), Kg, Vg, field)
    fill!(RVM._buffer!(field, :fminus_K, nx, size(Kg, 2)), T(NaN))
    block = RVM._fminus_block!(field, f0, Y.plus, V)
    @test eltype(block) === T && size(block) == (nx, size(V, 2))
    @test agree(block, whole[:, (r⁺ + 2):end]; bound = 256)
    @test !agree(block, whole[:, (r⁺ + 1):(end - 1)]; bound = 256)

    # the closures: the columns tail(r₀) of the whole fields
    Kc, Vc = hcat(X⁻ * S⁻, zeros(T, nx, r₀)), hcat(V⁻, V₀)
    ϕ = RVM._parity_potential(field, f0, K, V₀)
    @test agree(b.k[1](K), reference_kfield!(similar(Kc), Kc, Vc, field, ϕ)[:, tail(r₀)];
        bound = 256)
    ϕ = reference_potential!(Vector{T}(undef, nx), K, V₀, field)
    @test agree(b.k[2](K),
        reference_kfield_potential!(similar(Kc), Kc, Vc, field, ϕ)[:, tail(r₀)]; bound = 256)
    Xc, Lc = hcat(X⁻, X₀), hcat(V⁻ * S⁻', zeros(T, nv, r₀))
    ϕ = RVM._parity_potential(field, f0, X₀, L)
    @test agree(b.l[1](L), reference_lfield!(similar(Lc), Xc, Lc, field, ϕ)[:, tail(r₀)];
        bound = 256)
    ϕ = reference_potential!(Vector{T}(undef, nx), X₀, L, field)
    @test agree(b.l[2](L),
        reference_lfield_potential!(similar(Lc), Xc, Lc, field, ϕ)[:, tail(r₀)]; bound = 256)
    na, nb = size(Xa, 2), size(V̂, 2)
    n = max(na, nb)
    Xs, Vs = hcat(X⁻, reference_pad(Xa, n)), hcat(V⁻, reference_pad(V̂, n))
    Ss = zeros(T, r⁻ + n, r⁻ + n)
    Ss[1:r⁻, 1:r⁻] .= S⁻
    ϕ = RVM._parity_potential(field, f0, Xa * S, V̂)
    @test agree(b.s[1](S),
        reference_sfield!(similar(Ss), Xs, Ss, Vs, field, ϕ)[tail(na), tail(nb)]; bound = 256)
    ϕ = reference_potential!(Vector{T}(undef, nx), Xa * W, V̂, field)
    @test agree(b.s[2](W),
        reference_sfield_potential!(similar(Ss), Xs, Ss, Vs, field, ϕ)[tail(na), tail(nb)];
        bound = 256)

    @test min_allocated(RVM._fminus_block!, field, f0, Y.plus, V) == 0
    @test min_allocated(b.k[1], K) == min_allocated(b.k[2], K) == 0
    @test min_allocated(b.l[1], L) == min_allocated(b.l[2], L) == 0
    @test min_allocated(b.s[1], S) == min_allocated(b.s[2], W) == 0
    # the barrier counts an allocation
    @test min_allocated(copy, K) > 0
    return nothing
end
