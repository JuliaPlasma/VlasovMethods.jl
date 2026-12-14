# The reference code path of the kernels of the low-rank steps, which the steps must match to a
# few ulp: `_parity_basis` on a spline space factorises the half mass matrix Eᵀ Mv E on every
# call, `_rk4!` allocates its stages, its stage inputs and its result, the residual of
# `_midpoint_gmres` forms its midpoint by broadcast, and the K-, L- and S-fields and the
# potentials of `LowRankFields1D1V` and `SplineLowRankFields1D1V` allocate their scratch on every
# call. `with_reference_path(f)` adds each kernel as a more specific method of the package's
# function, runs `f` in the latest world, and deletes the methods again, so a step that runs
# inside `f` takes the reference kernels and every other line of the package's step.
# `REFERENCE_CALLS` counts the calls of each kernel, the field entry points under `:fields`, so
# that a test can show that the step reached them.

using LinearAlgebra: UpperTriangular, dot, ldiv!, mul!, norm, qr, rmul!
using PoissonSolvers: PoissonSolvers
using VlasovMethods: VlasovMethods

const REFERENCE_CALLS = Dict(
    :parity_basis => 0, :rk4 => 0, :midpoint_gmres => 0, :fields => 0)

# The step and the reference compile apart, so FMA contraction and the order of a sum may differ
# between them by a few ulp. `agree` compares two tuples of factors entry by entry: an array to
# `8 * eps(T)` in norm, an integer exactly.
agree(a::Tuple, b::Tuple) = length(a) == length(b) && all(map(agree, a, b))
agree(a::Integer, b::Integer) = a == b
function agree(a::AbstractArray{T}, b::AbstractArray{T}) where {T <: AbstractFloat}
    return size(a) == size(b) && isapprox(a, b; rtol = 8 * eps(T))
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

function reference_kfield!(K̇::Matrix{T}, K::Matrix{T}, V::Matrix{T},
        w::RVM.LowRankFields1D1V{T}, ϕ::Vector{T}) where {T}
    RVM._check_kfield(K̇, K, V, w, ϕ)
    RVM._check_alias("_kfield!", "K̇", K̇, (K = K, V = V, ϕ = ϕ))
    RVM._bounded(w) && return reference_bounded_kfield!(K̇, K, V, w, ϕ)
    (; arakawa, kinetic) = w
    A = arakawa.A
    r = size(K, 2)
    ϕ̃, k̃ = similar(ϕ), similar(kinetic)
    M0, Mk = Matrix{T}(undef, r, r), Matrix{T}(undef, r, r)

    fill!(K̇, zero(T))
    for ex in -1:1, ev in -1:1

        RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev))
        RVM._stencil_sum!(k̃, kinetic, RVM._k_coefficients(A, ex, ev))
        RVM._shifted_gram!(M0, V, ev)
        RVM._shifted_gram!(Mk, V, ev, k̃)
        RVM._shifted_apply!(K̇, K, ex, ϕ̃, M0, Mk)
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
    (; arakawa, kinetic) = w
    A = arakawa.A
    r = size(L, 2)
    ϕ̃, k̃ = similar(ϕ), similar(kinetic)
    Nϕ, N0 = Matrix{T}(undef, r, r), Matrix{T}(undef, r, r)

    fill!(L̇, zero(T))
    for ex in -1:1, ev in -1:1

        RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev))
        RVM._stencil_sum!(k̃, kinetic, RVM._k_coefficients(A, ex, ev))
        RVM._shifted_gram!(Nϕ, X, ex, ϕ̃)
        RVM._shifted_gram!(N0, X, ex)
        RVM._shifted_apply!(L̇, L, ev, k̃, N0, Nϕ)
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
    (; arakawa, kinetic) = w
    A = arakawa.A
    ϕ̃, k̃ = similar(ϕ), similar(kinetic)
    Nϕ, N0, M0, Mk = similar(S), similar(S), similar(S), similar(S)
    B = similar(S)

    fill!(Ṡ, zero(T))
    for ex in -1:1, ev in -1:1

        RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev))
        RVM._stencil_sum!(k̃, kinetic, RVM._k_coefficients(A, ex, ev))
        RVM._shifted_gram!(Nϕ, X, ex, ϕ̃)
        RVM._shifted_gram!(N0, X, ex)
        RVM._shifted_gram!(M0, V, ev)
        RVM._shifted_gram!(Mk, V, ev, k̃)
        mul!(B, S, M0)
        mul!(Ṡ, Nϕ', B, true, true)
        mul!(B, S, Mk)
        mul!(Ṡ, N0', B, true, true)
    end
    return rmul!(Ṡ, arakawa.factor * arakawa.hx * arakawa.hv)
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
            RVM._shifted_apply!(K̇, K, ex, ϕ̃, M, dv == 0 ? Mk : Z)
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
        RVM._shifted_gram!(N0, X, ex)
        reference_cut_apply!(L̇, L, ev, reference_unknowns(nv, ev), k̃, N0)
        for dv in -1:1
            RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev, dv))
            RVM._shifted_gram!(Nϕ, X, ex, ϕ̃)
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
        RVM._shifted_gram!(N0, X, ex)
        reference_cut_gram!(Mk, V, ev, reference_unknowns(nv, ev), k̃)
        mul!(B, S, Mk)
        mul!(Ṡ, N0', B, true, true)
        for dv in -1:1
            RVM._stencil_sum!(ϕ̃, ϕ, RVM._ϕ_coefficients(A, ex, ev, dv))
            RVM._shifted_gram!(Nϕ, X, ex, ϕ̃)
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
        RVM._shifted_gram!(M0, V, ev)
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
        RVM._shifted_gram!(Nϕ, X, ex, ϕ̃)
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
        RVM._shifted_gram!(Nϕ, X, ex, ϕ̃)
        RVM._shifted_gram!(M0, V, ev)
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

# the methods of the kernels, those of the keyword call of `_midpoint_gmres` included
function kernel_methods()
    kw = Tuple{NamedTuple, typeof(VlasovMethods._midpoint_gmres), Vararg{Any}}
    return Set([collect(methods(VlasovMethods._rk4!));
                collect(methods(VlasovMethods._parity_basis));
                collect(methods(VlasovMethods._midpoint_gmres));
                collect(methods(Core.kwcall, kw));
                reduce(vcat, collect.(methods.(FIELD_FUNCTIONS)))])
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
        return Base.invokelatest(f)
    finally
        foreach(Base.delete_method, setdiff(Base.invokelatest(kernel_methods), before))
    end
end
