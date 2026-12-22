# Coupled implicit-midpoint dynamical low-rank parity integrator (`LowRankParityMidpoint`)
# for 1D1V Vlasov–Poisson on `GridFactorSpace` (`LowRankFields1D1V`, `PeriodicVelocityClosure`)
# and `SplineFactorSpace` (`SplineLowRankFields1D1V`, `UnshiftedKineticEnergy` and
# `ShiftedKineticEnergy`).

# Half-velocity packing for velocity-even column matrices `L` of size `(nv, r)`.
function _pack_even_cols(L::AbstractMatrix{T}) where {T}
    nh = cld(size(L, 1), 2)
    return Matrix{T}(view(L, 1:nh, :))
end

function _unpack_even_cols(H::AbstractMatrix{T}, nv::Int) where {T}
    nh, r = size(H)
    L = Matrix{T}(undef, nv, r)
    for c in 1:r, j in 1:nh

        val = H[j, c]
        L[j, c] = val
        L[nv + 1 - j, c] = val
    end
    return L
end

# ---------------------------------------------------------------------------------------------
# Coupled K- and L-field block evaluators on stacked factors (grid and spline)
# ---------------------------------------------------------------------------------------------

function _kfield_even_to_odd(K_p::Matrix{T}, V_p::Matrix{T}, V_m::Matrix{T}, f0::Vector{T},
        ϕ::Vector{T}, field) where {T}
    nx = size(K_p, 1)
    r_p, r_m = size(V_p, 2), size(V_m, 2)
    Kg = hcat(ones(T, nx), K_p, zeros(T, nx, r_m))
    Vg = hcat(f0, V_p, V_m)
    K̇ = similar(Kg)
    _kfield!(K̇, Kg, Vg, field, ϕ)
    return K̇[:, (r_p + 2):(r_p + 1 + r_m)]
end

function _kfield_even_to_odd_lin_state(W_p::Matrix{T}, V_p::Matrix{T}, V_m::Matrix{T},
        ϕ::Vector{T}, field) where {T}
    nx = size(W_p, 1)
    r_p, r_m = size(V_p, 2), size(V_m, 2)
    Kw = hcat(W_p, zeros(T, nx, r_m))
    Vw = hcat(V_p, V_m)
    K̇ = similar(Kw)
    _kfield!(K̇, Kw, Vw, field, ϕ)
    return K̇[:, (r_p + 1):(r_p + r_m)]
end

function _kfield_even_to_odd_lin_phi(K_p::Matrix{T}, V_p::Matrix{T}, V_m::Matrix{T},
        f0::Vector{T}, δϕ::Vector{T}, field) where {T}
    nx = size(K_p, 1)
    r_p, r_m = size(V_p, 2), size(V_m, 2)
    Kg = hcat(ones(T, nx), K_p, zeros(T, nx, r_m))
    Vg = hcat(f0, V_p, V_m)
    K̇ = similar(Kg)
    _kfield_potential!(K̇, Kg, Vg, field, δϕ)
    return K̇[:, (r_p + 2):(r_p + 1 + r_m)]
end

function _kfield_odd_to_even(K_m::Matrix{T}, V_m::Matrix{T}, V_p::Matrix{T},
        ϕ::Vector{T}, field) where {T}
    nx = size(K_m, 1)
    r_m, r_p = size(V_m, 2), size(V_p, 2)
    Kc = hcat(K_m, zeros(T, nx, r_p))
    Vc = hcat(V_m, V_p)
    K̇ = similar(Kc)
    _kfield!(K̇, Kc, Vc, field, ϕ)
    return K̇[:, (r_m + 1):(r_m + r_p)]
end

function _kfield_odd_to_even_lin_phi(K_m::Matrix{T}, V_m::Matrix{T}, V_p::Matrix{T},
        δϕ::Vector{T}, field) where {T}
    nx = size(K_m, 1)
    r_m, r_p = size(V_m, 2), size(V_p, 2)
    Kc = hcat(K_m, zeros(T, nx, r_p))
    Vc = hcat(V_m, V_p)
    K̇ = similar(Kc)
    _kfield_potential!(K̇, Kc, Vc, field, δϕ)
    return K̇[:, (r_m + 1):(r_m + r_p)]
end

function _lfield_even_to_odd(X_p::Matrix{T}, L_p::Matrix{T}, X_m::Matrix{T}, f0::Vector{T},
        ϕ::Vector{T}, field) where {T}
    nx, nv = size(X_p, 1), size(L_p, 1)
    r_p, r_m = size(X_p, 2), size(X_m, 2)
    Xg = hcat(ones(T, nx), X_p, X_m)
    Lg = hcat(f0, L_p, zeros(T, nv, r_m))
    L̇ = similar(Lg)
    _lfield!(L̇, Xg, Lg, field, ϕ)
    return L̇[:, (r_p + 2):(r_p + 1 + r_m)]
end

function _lfield_even_to_odd_lin_state(X_p::Matrix{T}, W_p::Matrix{T}, X_m::Matrix{T},
        ϕ::Vector{T}, field) where {T}
    nv = size(W_p, 1)
    r_p, r_m = size(X_p, 2), size(X_m, 2)
    Xw = hcat(X_p, X_m)
    Lw = hcat(W_p, zeros(T, nv, r_m))
    L̇ = similar(Lw)
    _lfield!(L̇, Xw, Lw, field, ϕ)
    return L̇[:, (r_p + 1):(r_p + r_m)]
end

function _lfield_even_to_odd_lin_phi(X_p::Matrix{T}, L_p::Matrix{T}, X_m::Matrix{T},
        f0::Vector{T}, δϕ::Vector{T}, field) where {T}
    nx, nv = size(X_p, 1), size(L_p, 1)
    r_p, r_m = size(X_p, 2), size(X_m, 2)
    Xg = hcat(ones(T, nx), X_p, X_m)
    Lg = hcat(f0, L_p, zeros(T, nv, r_m))
    L̇ = similar(Lg)
    _lfield_potential!(L̇, Xg, Lg, field, δϕ)
    return L̇[:, (r_p + 2):(r_p + 1 + r_m)]
end

function _lfield_odd_to_even(X_m::Matrix{T}, L_m::Matrix{T}, X_p::Matrix{T},
        ϕ::Vector{T}, field) where {T}
    nv = size(L_m, 1)
    r_m, r_p = size(X_m, 2), size(X_p, 2)
    Xc = hcat(X_m, X_p)
    Lc = hcat(L_m, zeros(T, nv, r_p))
    L̇ = similar(Lc)
    _lfield!(L̇, Xc, Lc, field, ϕ)
    return L̇[:, (r_m + 1):(r_m + r_p)]
end

function _lfield_odd_to_even_lin_phi(X_m::Matrix{T}, L_m::Matrix{T}, X_p::Matrix{T},
        δϕ::Vector{T}, field) where {T}
    nv = size(L_m, 1)
    r_m, r_p = size(X_m, 2), size(X_p, 2)
    Xc = hcat(X_m, X_p)
    Lc = hcat(L_m, zeros(T, nv, r_p))
    L̇ = similar(Lc)
    _lfield_potential!(L̇, Xc, Lc, field, δϕ)
    return L̇[:, (r_m + 1):(r_m + r_p)]
end

# ---------------------------------------------------------------------------------------------
# Precomputed rectangular S-step operators (zero square padding; cached potential matrices)
# ---------------------------------------------------------------------------------------------

# Periodic shift of rows of `Y` by `+s`: `out[i, a] = Y[_wrap(i + s, n), a]`.
function _shift_rows(Y::AbstractMatrix{T}, s::Int) where {T}
    n, r = size(Y)
    out = Matrix{T}(undef, n, r)
    for c in 1:r, i in 1:n

        out[i, c] = Y[_wrap(i + s, n), c]
    end
    return out
end

# Precomputed rectangular grid S-field block from source `(X_src, V_src)` to test
# `(X_test, V_test)` under `PeriodicVelocityClosure`:
#   - `N0[ex + 2] = X_src_shifted[ex]ᵀ X_test` (3 matrices, independent of `S` and `ϕ`)
#   - `Mk_ex[ex + 2] = Σ_{ev} M_k(ex, ev)` (3 matrices, independent of `S` and `ϕ`)
#   - `M0[ev + 2] = V_src_shifted[ev]ᵀ V_test` (3 matrices, independent of `S` and `ϕ`)
# For a fixed `ϕ`, summing `Nϕ_sum[ev + 2] = Σ_{ex} X_src_shifted[ex]ᵀ (ϕ̃(ex, ev) .* X_test)`
# yields 3 matrices of size `(p_src, p_test)`, so each S-field evaluation uses only 6 small
# rectangular GEMMs (3 potential + 3 kinetic) with zero square padding.
struct _GridParitySBlock{T, AT}
    arakawa::AT
    scale::T
    Xs_shift::NTuple{3, Matrix{T}}
    Xt::Matrix{T}
    N0::NTuple{3, Matrix{T}}
    Mk_ex::NTuple{3, Matrix{T}}
    M0::NTuple{3, Matrix{T}}
end

function _GridParitySBlock(X_src::Matrix{T}, V_src::Matrix{T}, X_test::Matrix{T},
        V_test::Matrix{T}, w::LowRankFields1D1V{T}) where {T}
    (; arakawa, kinetic) = w
    A = arakawa.A
    Xs_shift = ntuple(k -> _shift_rows(X_src, k - 2), 3)
    Vs_shift = ntuple(k -> _shift_rows(V_src, k - 2), 3)
    N0 = ntuple(k -> transpose(Xs_shift[k]) * X_test, 3)
    M0 = ntuple(k -> transpose(Vs_shift[k]) * V_test, 3)
    k̃ = similar(kinetic)
    Mk_ex = ntuple(3) do kx
        ex = kx - 2
        acc = zeros(T, size(V_src, 2), size(V_test, 2))
        for kv in 1:3
            ev = kv - 2
            _stencil_sum!(k̃, kinetic, _k_coefficients(A, ex, ev))
            mul!(acc, transpose(Vs_shift[kv]), k̃ .* V_test, one(T), one(T))
        end
        acc
    end
    scale = arakawa.factor * arakawa.hx * arakawa.hv
    return _GridParitySBlock(arakawa, scale, Xs_shift, X_test, N0, Mk_ex, M0)
end

function _grid_sblock_potential_matrices(blk::_GridParitySBlock{T}, ϕ::Vector{T}) where {T}
    A = blk.arakawa.A
    ϕ̃ = similar(ϕ)
    wXt = similar(blk.Xt)
    return ntuple(3) do kv
        ev = kv - 2
        acc = zeros(T, size(blk.Xs_shift[1], 2), size(blk.Xt, 2))
        for kx in 1:3
            ex = kx - 2
            _stencil_sum!(ϕ̃, ϕ, _ϕ_coefficients(A, ex, ev))
            wXt .= ϕ̃ .* blk.Xt
            mul!(acc, transpose(blk.Xs_shift[kx]), wXt, one(T), one(T))
        end
        acc
    end
end

function _grid_sblock_apply(blk::_GridParitySBlock{T}, S_src::Matrix{T},
        Nϕ_sum::NTuple{3, Matrix{T}}; include_kinetic::Bool = true) where {T}
    p_t, q_t = size(blk.Xt, 2), size(blk.M0[1], 2)
    p_s = size(S_src, 1)
    Ṡ = zeros(T, p_t, q_t)
    B = Matrix{T}(undef, p_s, q_t)
    for k in 1:3
        mul!(B, S_src, blk.M0[k])
        mul!(Ṡ, transpose(Nϕ_sum[k]), B, one(T), one(T))
    end
    if include_kinetic
        for k in 1:3
            mul!(B, S_src, blk.Mk_ex[k])
            mul!(Ṡ, transpose(blk.N0[k]), B, one(T), one(T))
        end
    end
    return rmul!(Ṡ, blk.scale)
end

# Precomputed rectangular spline S-field block from source `(X_src, V_src)` to test
# `(X_test, V_test)`: precomputes all 1D velocity integrals and kinetic x-integrals once per
# step, and caches the 3 potential x-integrals `(X_P1, X_Q1, X_R1)` for a fixed `ϕ`.
struct _SplineParitySBlock{T, WT <: SplineLowRankFields1D1V{T}}
    w::WT
    Xt0::Matrix{T}
    Xt1::Matrix{T}
    Xs0::Matrix{T}
    Xs1::Matrix{T}
    X_Q2::Matrix{T}
    X_R2::Matrix{T}
    V_P1::Matrix{T}
    V_Q1::Matrix{T}
    V_R1::Matrix{T}
    V_Q2::Matrix{T}
    V_R2::Matrix{T}
end

function _SplineParitySBlock(X_src::Matrix{T}, V_src::Matrix{T}, X_test::Matrix{T},
        V_test::Matrix{T}, w::SplineLowRankFields1D1V{T}) where {T}
    Xt0, Xt1 = w.Φ0 * X_test, w.Φ1 * X_test
    Xs0, Xs1 = w.Φ0 * X_src, w.Φ1 * X_src
    Vt0, Vt1 = w.Ψ0 * V_test, w.Ψ1 * V_test
    Vs0, Vs1 = w.Ψ0 * V_src, w.Ψ1 * V_src
    q1, r1, p2, q2, r2 = _v_integrals(w, Vt0, Vt1, Vs0, Vs1)
    X_Q2 = transpose(Xt0) * (w.wx .* Xs1)
    X_R2 = transpose(Xt1) * (w.wx .* Xs0)
    return _SplineParitySBlock(w, Xt0, Xt1, Xs0, Xs1, X_Q2, X_R2,
        q1 .- r1, r1, .-q1, r2 .- p2, p2 .- q2)
end

function _spline_sblock_potential_matrices(blk::_SplineParitySBlock{T}, ϕ::Vector{T}) where {T}
    w = blk.w
    wϕ0 = w.wx .* (w.Φ0 * ϕ)
    wϕ1 = w.wx .* (w.Φ1 * ϕ)
    X_P1 = transpose(blk.Xt0) * (wϕ1 .* blk.Xs0)
    X_Q1 = transpose(blk.Xt0) * (wϕ0 .* blk.Xs1)
    X_R1 = transpose(blk.Xt1) * (wϕ0 .* blk.Xs0)
    return (X_P1, X_Q1, X_R1)
end

function _spline_sblock_apply(blk::_SplineParitySBlock{T}, S_src::Matrix{T},
        (X_P1, X_Q1, X_R1)::NTuple{3, Matrix{T}}; include_kinetic::Bool = true) where {T}
    p_t, q_t = size(blk.Xt0, 2), size(blk.V_P1, 1)
    q_s = size(S_src, 2)
    Ṡ = zeros(T, p_t, q_t)
    tmp = Matrix{T}(undef, p_t, q_s)
    mul!(tmp, X_P1, S_src)
    mul!(Ṡ, tmp, transpose(blk.V_P1), one(T), one(T))
    mul!(tmp, X_Q1, S_src)
    mul!(Ṡ, tmp, transpose(blk.V_Q1), one(T), one(T))
    mul!(tmp, X_R1, S_src)
    mul!(Ṡ, tmp, transpose(blk.V_R1), one(T), one(T))
    if include_kinetic
        mul!(tmp, blk.X_Q2, S_src)
        mul!(Ṡ, tmp, transpose(blk.V_Q2), one(T), one(T))
        mul!(tmp, blk.X_R2, S_src)
        mul!(Ṡ, tmp, transpose(blk.V_R2), one(T), one(T))
    end
    return rmul!(Ṡ, inv(T(3)))
end

function _parity_sblock(X_src, V_src, X_test, V_test, w::LowRankFields1D1V)
    return _GridParitySBlock(X_src, V_src, X_test, V_test, w)
end

function _parity_sblock(X_src, V_src, X_test, V_test, w::SplineLowRankFields1D1V)
    return _SplineParitySBlock(X_src, V_src, X_test, V_test, w)
end

_sblock_pot(blk::_GridParitySBlock, ϕ) = _grid_sblock_potential_matrices(blk, ϕ)
_sblock_pot(blk::_SplineParitySBlock, ϕ) = _spline_sblock_potential_matrices(blk, ϕ)

function _sblock_apply(blk::_GridParitySBlock, S_src, pot; include_kinetic::Bool = true)
    return _grid_sblock_apply(blk, S_src, pot; include_kinetic)
end

function _sblock_apply(blk::_SplineParitySBlock, S_src, pot; include_kinetic::Bool = true)
    return _spline_sblock_apply(blk, S_src, pot; include_kinetic)
end

# ---------------------------------------------------------------------------------------------
# Newton–GMRES driver for Schur-eliminated coupled midpoint substeps
# ---------------------------------------------------------------------------------------------

function _coupled_schur_solve(residual!, jvp!, x₀::Vector{T}, scale::T, name::String;
        tol::T, max_iterations::Int, abs_floor::T = zero(T)) where {T}
    all(isfinite, x₀) || return copy(x₀), false
    r₀ = similar(x₀)
    residual!(r₀, x₀, nothing)
    all(isfinite, r₀) || return fill(T(NaN), length(x₀)), false
    eff_scale = max(scale, norm(r₀))
    f_abstol = tol * eff_scale + abs_floor
    isfinite(eff_scale) && isfinite(f_abstol) || error(
        "the $name-substep Newton–GMRES solve of LowRankParityMidpoint has non-finite " *
        "residual scale (scale = $eff_scale, f_abstol = $f_abstol)")
    solver = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, restart = 30, forcing = GeometricSolvers.FixedForcing(T(1e-3))),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(T;
        f_abstol, f_reltol = 0, x_reltol = 0, rate_test = false, max_iterations)
    x, status = GeometricSolvers.solve(
        GeometricSolvers.NonlinearProblem(residual!), copy(x₀), solver; options)
    status.code === GeometricSolvers.SUCCESS || error(
        "the $name-substep Newton–GMRES solve of LowRankParityMidpoint returned " *
        "$(status.code), with ‖F‖ = $(status.fnorm) after $(status.iterations) iterations")
    return x, true
end

# ---------------------------------------------------------------------------------------------
# LowRankParityMidpoint type and step
# ---------------------------------------------------------------------------------------------

@doc raw"""
    LowRankParityMidpoint(rank::Tuple{Integer, Integer};
                          tol = (0, 0), minrank = rank,
                          truncation::Symbol = :weighted,
                          weight_sigma::Real = 2,
                          solver_tol::Union{Nothing, Real} = nothing,
                          kl_solver_tol::Union{Nothing, Real} = nothing,
                          max_iterations::Integer = 20)

The CFL-free coupled implicit-midpoint dynamical low-rank parity integrator of 1D1V
Vlasov–Poisson, a method for [`lowrank_step!`](@ref) on a
[`LowRankParityDistribution`](@ref) ``f = 1 \otimes f_0 + f^+ + f^-``. `rank`, `minrank` and
`tol` hold the largest ranks, the least ranks and the relative truncation tolerances of
``f^+`` (first) and ``f^-`` (second). With the default `minrank = rank` the ranks stay fixed.

Unlike [`LowRankParitySplitting`](@ref), the K-, L- and S-substeps couple ``f^+`` and ``f^-``
implicitly at the midpoint and eliminate the odd midpoint variable algebraically (Schur
reduction) onto the even variable alone, removing the parity-splitting CFL restriction and
preserving both the quadratic energy (``H`` or ``\tilde{H}``) and the ``L^2`` Casimir
``\mathcal{C}_2`` to solver tolerance on the augmented S-step.

`truncation` selects how velocity moments are kept through truncation:

  - `:weighted` (the default): macro-micro oblique projection onto the Gaussian-weighted modes
    ``w(v)\{1, v^2\}`` (even) and ``w(v)\{v\}`` (odd) with ``w(v) = \exp(-v^2 / (2\sigma^2))``
    and ``\sigma`` = `weight_sigma`, keeping exact density, kinetic energy and momentum without
    leaving uncancelled polynomial residuals near the velocity boundaries (`nfixed = 0`);
  - `:unweighted`: orthogonal projection onto the unweighted polynomials ``\{1, v^2\}`` (even)
    and ``\{v\}`` (odd), keeping `nfixed = 2` and `1`.

`solver_tol` sets the Newton–GMRES residual tolerance for the S-step (default `64 * eps(T)` in
the state's element type `T`), `kl_solver_tol` sets the tolerance for the K- and L-basis
predictors (default `sqrt(eps(T))`), and `max_iterations` caps the Newton iterations per
substep.

Throws an `ArgumentError` unless `rank[1] ≥ 2`, `rank[2] ≥ 1`, `2 ≤ minrank[1] ≤ rank[1]`,
`1 ≤ minrank[2] ≤ rank[2]`, each `tol` is finite and `≥ 0`, `truncation` is `:weighted` or
`:unweighted`, `weight_sigma` is finite and `> 0`, `solver_tol` and `kl_solver_tol` are
`nothing` or finite and `≥ 0`, and `0 ≤ max_iterations ≤ typemax(Int32)`.
"""
struct LowRankParityMidpoint{TT <: Real, ST <: Union{Nothing, Real},
    KT <: Union{Nothing, Real}, WT <: Real}
    rank::NTuple{2, Int}
    minrank::NTuple{2, Int}
    tol::NTuple{2, TT}
    truncation::Symbol
    weight_sigma::WT
    solver_tol::ST
    kl_solver_tol::KT
    max_iterations::Int

    function LowRankParityMidpoint(rank::Tuple{Integer, Integer};
            tol::Tuple{Real, Real} = (0, 0), minrank::Tuple{Integer, Integer} = rank,
            truncation::Symbol = :weighted,
            weight_sigma::Real = 2,
            solver_tol::Union{Nothing, Real} = nothing,
            kl_solver_tol::Union{Nothing, Real} = nothing,
            max_iterations::Integer = 20)
        rank[1] ≥ 2 && rank[2] ≥ 1 || throw(ArgumentError(
            "LowRankParityMidpoint takes a rank ≥ 2 of f⁺ and ≥ 1 of f⁻; got rank = $rank"))
        2 ≤ minrank[1] ≤ rank[1] && 1 ≤ minrank[2] ≤ rank[2] || throw(ArgumentError(
            "LowRankParityMidpoint takes 2 ≤ minrank[1] ≤ rank[1] and 1 ≤ minrank[2] ≤ " *
            "rank[2]; got minrank = $minrank for rank = $rank"))
        all(t -> isfinite(t) && t ≥ 0, tol) || throw(ArgumentError(
            "LowRankParityMidpoint takes finite tolerances tol ≥ 0; got tol = $tol"))
        truncation === :weighted || truncation === :unweighted ||
            throw(ArgumentError(
                "truncation of LowRankParityMidpoint must be :weighted or :unweighted; got " *
                "$(repr(truncation))"))
        isfinite(weight_sigma) && weight_sigma > 0 || throw(ArgumentError(
            "LowRankParityMidpoint takes finite weight_sigma > 0; got weight_sigma = " *
            "$weight_sigma"))
        solver_tol === nothing || (isfinite(solver_tol) && solver_tol ≥ 0) ||
            throw(ArgumentError(
                "LowRankParityMidpoint takes solver_tol === nothing or finite solver_tol ≥ 0; " *
                "got solver_tol = $solver_tol"))
        kl_solver_tol === nothing || (isfinite(kl_solver_tol) && kl_solver_tol ≥ 0) ||
            throw(ArgumentError(
                "LowRankParityMidpoint takes kl_solver_tol === nothing or finite " *
                "kl_solver_tol ≥ 0; got kl_solver_tol = $kl_solver_tol"))
        0 ≤ max_iterations ≤ typemax(Int32) || throw(ArgumentError(
            "LowRankParityMidpoint takes 0 ≤ max_iterations ≤ typemax(Int32); " *
            "got max_iterations = $max_iterations"))
        tt = promote(tol...)
        new{typeof(tt[1]), typeof(solver_tol), typeof(kl_solver_tol), typeof(weight_sigma)}(
            Int.(rank), Int.(minrank), tt, truncation, weight_sigma,
            solver_tol, kl_solver_tol, Int(max_iterations))
    end
end

function _midpoint_s_tol(method::LowRankParityMidpoint, ::Type{T}) where {T}
    if method.solver_tol === nothing
        return 64 * eps(T)
    end
    stol = T(method.solver_tol)
    isfinite(stol) && stol ≥ zero(T) || throw(ArgumentError(
        "solver_tol of LowRankParityMidpoint is not finite and non-negative in the element " *
        "type $T; got solver_tol = $(method.solver_tol)"))
    return stol
end

function _midpoint_kl_tol(method::LowRankParityMidpoint, ::Type{T}) where {T}
    if method.kl_solver_tol === nothing
        return sqrt(eps(T))
    end
    ktol = T(method.kl_solver_tol)
    isfinite(ktol) && ktol ≥ zero(T) || throw(ArgumentError(
        "kl_solver_tol of LowRankParityMidpoint is not finite and non-negative in the " *
        "element type $T; got kl_solver_tol = $(method.kl_solver_tol)"))
    return ktol
end

@doc raw"""
    lowrank_step!(Y::LowRankParityDistribution,
                  method::LowRankParityMidpoint,
                  field::Union{LowRankFields1D1V, SplineLowRankFields1D1V}, t, τ)

Advance `Y` by one step of length `τ` of [`LowRankParityMidpoint`](@ref), in place, and return
`Y`. On a [`GridFactorSpace`](@ref), `field` is a [`LowRankFields1D1V`](@ref) with
[`PeriodicVelocityClosure`](@ref); on a [`SplineFactorSpace`](@ref), `field` is a
[`SplineLowRankFields1D1V`](@ref) under [`UnshiftedKineticEnergy`](@ref) or
[`ShiftedKineticEnergy`](@ref).

One step of length `τ` performs:

 1. coupled implicit-midpoint K-step on ``(K^+, K^-)`` with ``(V_0^+, V_0^-)`` frozen, solved
    by Schur elimination onto ``\bar{K}^+``;
 2. coupled implicit-midpoint L-step on ``(L^+, L^-)`` with ``(X_0^+, X_0^-)`` frozen, solved
    by Schur elimination onto the half-velocity even columns of ``\bar{L}^+``;
 3. augmented bases ``X_a^+ = \operatorname{orth}([X_0^+, K_1^+, 1, G \hat{X}^+])``,
    ``\hat{X}^- = \operatorname{orth}([X_0^-, K_1^-])``,
    ``\hat{V}^+ = \operatorname{orth}_{\mathrm{even}}([1, v^2, f_0, V_0^+, L_1^+])``,
    ``\hat{V}^- = \operatorname{orth}_{\mathrm{odd}}([v, V_0^-, L_1^-])``;
 4. coupled implicit-midpoint Galerkin S-step on ``(X_a^+, \hat{V}^+)`` and
    ``(\hat{X}^-, \hat{V}^-)``, solved by Schur elimination onto ``\bar{S}^+`` using precomputed
    rectangular block operators without square padding;
 5. moment-preserving truncation of ``f^+`` and ``f^-`` (`:weighted` or `:unweighted`).

Because ``h(\bar{g}) \in X_a^+ \otimes \hat{V}^+`` and ``1 \otimes f_0 \in X_a^+ \otimes
\hat{V}^+``, the S-step conserves both the quadratic energy (``H`` or ``\tilde{H}``) and the
``L^2`` Casimir ``\mathcal{C}_2`` to the S-step solver tolerance. Truncation preserves the
density, kinetic energy and momentum at every spatial node, so total energy (and grid mass) stays
conserved across steps. The truncation does not keep the ``L^2`` norm and can increase it, and the
S-step does not keep the momentum.

Workspace, `τ`, closure, rank and tolerance checks run before `iszero(τ)` and before any write.
A step of `τ = 0` returns `Y` unchanged with no truncation. A non-finite input state or initial
residual sets both cores to `NaN` without throwing, while Newton–GMRES non-convergence on
finite inputs throws an `ErrorException` and leaves `Y` unchanged.
"""
function lowrank_step!(Y::LowRankParityDistribution{T},
        method::LowRankParityMidpoint,
        field::Union{LowRankFields1D1V, SplineLowRankFields1D1V}, t, τ) where {T}
    _check_field_workspace(Y.plus.space, field, "LowRankParityMidpoint")
    τ = _finite_step(τ, T)
    if field isa LowRankFields1D1V
        field.closure isa PeriodicVelocityClosure || throw(ArgumentError(
            "LowRankParityMidpoint runs on the periodic velocity closure; got a field with " *
            "$(typeof(field.closure))"))
    end
    return _parity_midpoint_step!(Y, method, field, τ)
end

function _parity_midpoint_step!(
        Y::LowRankParityDistribution{T}, method::LowRankParityMidpoint, field, τ) where {T}
    nx, nv = size(Y)
    _check_parity_ranks(method.rank, nx, nv)
    r⁺, r⁻ = size(Y.plus.S, 1), size(Y.minus.S, 1)
    r⁺ ≥ method.minrank[1] || throw(ArgumentError(
        "the rank $r⁺ of f⁺ is below minrank[1] = $(method.minrank[1]) of the method"))
    r⁻ ≥ method.minrank[2] || throw(ArgumentError(
        "the rank $r⁻ of f⁻ is below minrank[2] = $(method.minrank[2]) of the method"))
    stol = _midpoint_s_tol(method, T)
    ktol = _midpoint_kl_tol(method, T)
    _weight_sigma(method, T)
    iszero(τ) && return Y

    plus, minus = Y.plus, Y.minus
    space = plus.space
    nh = cld(nv, 2)
    f0 = Y.f0
    X0p, S0p, V0p = plus.X, plus.S, plus.V
    X0m, S0m, V0m = minus.X, minus.S, minus.V
    max_iterations = method.max_iterations

    if !(all(isfinite, f0) && all(isfinite, X0p) && all(isfinite, S0p) &&
         all(isfinite, V0p) &&
         all(isfinite, X0m) && all(isfinite, S0m) && all(isfinite, V0m))
        plus.S = fill(T(NaN), size(S0p))
        minus.S = fill(T(NaN), size(S0m))
        return Y
    end

    # --- 1. Coupled K-step (Schur-eliminated on K̄⁺) ---
    K0p = X0p * S0p
    K0m = X0m * S0m
    ϕ_lin = Vector{T}(undef, nx)
    scale_K = max(norm(K0p), norm(K0m))
    f0_col = reshape(f0, nv, 1)
    bg_K = sqrt(T(nx) * max(inner_v(space, f0_col, f0_col)[1], zero(T)))

    xk_cache = fill(T(NaN), nx * r⁺)
    Kp_cache = similar(K0p)
    ϕk_cache = Vector{T}(undef, nx)
    Km_cache = similar(K0m)

    function k_res!(r, x, p)
        Kp = reshape(x, nx, r⁺)
        ϕ = _parity_potential(field, f0, Kp, V0p)
        Km = K0m .+ (τ / 2) .* _kfield_even_to_odd(Kp, V0p, V0m, f0, ϕ, field)
        R = 2 .* (Kp .- K0p) .- τ .* _kfield_odd_to_even(Km, V0m, V0p, ϕ, field)
        r .= vec(R)
        return r
    end
    function k_jvp!(Jv, x, w, p)
        if x != xk_cache
            xk_cache .= x
            Kp_cache .= reshape(x, nx, r⁺)
            ϕk_cache .= _parity_potential(field, f0, Kp_cache, V0p)
            Km_cache .= K0m .+
                        (τ / 2) .*
                        _kfield_even_to_odd(Kp_cache, V0p, V0m, f0, ϕk_cache, field)
        end
        Wp = reshape(w, nx, r⁺)
        _potential!(ϕ_lin, Wp, V0p, field)
        δKm = (τ / 2) .* (_kfield_even_to_odd_lin_state(Wp, V0p, V0m, ϕk_cache, field) .+
               _kfield_even_to_odd_lin_phi(Kp_cache, V0p, V0m, f0, ϕ_lin, field))
        JR = 2 .* Wp .-
             τ .* (_kfield_odd_to_even_lin_phi(Km_cache, V0m, V0p, ϕ_lin, field) .+
              _kfield_odd_to_even(δKm, V0m, V0p, ϕk_cache, field))
        Jv .= vec(JR)
        return Jv
    end

    xk, ok_k = _coupled_schur_solve(k_res!, k_jvp!, vec(K0p), scale_K, "K";
        tol = ktol, max_iterations, abs_floor = 4 * eps(T) * bg_K)
    if !ok_k
        plus.S = fill(T(NaN), size(S0p))
        minus.S = fill(T(NaN), size(S0m))
        return Y
    end
    Kbar_p = reshape(xk, nx, r⁺)
    ϕk = _parity_potential(field, f0, Kbar_p, V0p)
    K1p = 2 .* Kbar_p .- K0p
    K1m = K0m .+ τ .* _kfield_even_to_odd(Kbar_p, V0p, V0m, f0, ϕk, field)

    # --- 2. Coupled L-step (Schur-eliminated on half-velocity even L̄⁺) ---
    L0p = V0p * transpose(S0p)
    L0m = V0m * transpose(S0m)
    scale_L = max(norm(L0p), norm(L0m))
    ones_x = ones(T, nx, 1)
    bg_L = norm(f0) * sqrt(max(inner_x(space, ones_x, ones_x)[1], zero(T)))

    xl_cache = fill(T(NaN), nh * r⁺)
    Lp_cache = similar(L0p)
    ϕl_cache = Vector{T}(undef, nx)
    Lm_cache = similar(L0m)

    function l_res!(r, x, p)
        Lp = _unpack_even_cols(reshape(x, nh, r⁺), nv)
        ϕ = _parity_potential(field, f0, X0p, Lp)
        Lm = L0m .+ (τ / 2) .* _lfield_even_to_odd(X0p, Lp, X0m, f0, ϕ, field)
        R = 2 .* (Lp .- L0p) .- τ .* _lfield_odd_to_even(X0m, Lm, X0p, ϕ, field)
        r .= vec(view(R, 1:nh, :))
        return r
    end
    function l_jvp!(Jv, x, w, p)
        if x != xl_cache
            xl_cache .= x
            Lp_cache .= _unpack_even_cols(reshape(x, nh, r⁺), nv)
            ϕl_cache .= _parity_potential(field, f0, X0p, Lp_cache)
            Lm_cache .= L0m .+
                        (τ / 2) .*
                        _lfield_even_to_odd(X0p, Lp_cache, X0m, f0, ϕl_cache, field)
        end
        Wp = _unpack_even_cols(reshape(w, nh, r⁺), nv)
        _potential!(ϕ_lin, X0p, Wp, field)
        δLm = (τ / 2) .* (_lfield_even_to_odd_lin_state(X0p, Wp, X0m, ϕl_cache, field) .+
               _lfield_even_to_odd_lin_phi(X0p, Lp_cache, X0m, f0, ϕ_lin, field))
        JR = 2 .* Wp .-
             τ .* (_lfield_odd_to_even_lin_phi(X0m, Lm_cache, X0p, ϕ_lin, field) .+
              _lfield_odd_to_even(X0m, δLm, X0p, ϕl_cache, field))
        Jv .= vec(view(JR, 1:nh, :))
        return Jv
    end

    xl, ok_l = _coupled_schur_solve(
        l_res!, l_jvp!, vec(_pack_even_cols(L0p)), scale_L, "L";
        tol = ktol, max_iterations, abs_floor = 4 * eps(T) * bg_L)
    if !ok_l
        plus.S = fill(T(NaN), size(S0p))
        minus.S = fill(T(NaN), size(S0m))
        return Y
    end
    Lbar_p = _unpack_even_cols(reshape(xl, nh, r⁺), nv)
    ϕl = _parity_potential(field, f0, X0p, Lbar_p)
    L1p = 2 .* Lbar_p .- L0p
    L1m = L0m .+ τ .* _lfield_even_to_odd(X0p, Lbar_p, X0m, f0, ϕl, field)

    # --- 3. Augmented bases with closed space Xa⁺ and {1, v², f0} in V̂⁺ for exact H and C₂ ---
    X̂p = _basis_x(space, hcat(X0p, K1p))
    Xap = _closed_space(space, X̂p, field)
    X̂m = _basis_x(space, hcat(X0m, K1m))

    Vfix_p = _parity_fixed_modes(space, +1)
    Vfix_m = _parity_fixed_modes(space, -1)
    V̂p = _parity_basis(space, Vfix_p, hcat(f0, V0p, L1p), +1)
    V̂m = _parity_basis(space, Vfix_m, hcat(V0m, L1m), -1)

    # --- 4. Coupled Schur-eliminated S-step with precomputed rectangular block operators ---
    pp, qp = size(Xap, 2), size(V̂p, 2)
    S0p_hat = inner_x(space, Xap, X0p) * S0p * inner_v(space, V0p, V̂p)
    S0m_hat = inner_x(space, X̂m, X0m) * S0m * inner_v(space, V0m, V̂m)
    S_f0 = inner_x(space, Xap, ones_x) * inner_v(space, f0_col, V̂p)
    scale_S = max(norm(S0p_hat), norm(S0m_hat))
    bg_S = norm(S_f0)

    blk_e2o = _parity_sblock(Xap, V̂p, X̂m, V̂m, field)
    blk_o2e = _parity_sblock(X̂m, V̂m, Xap, V̂p, field)

    xs_cache = fill(T(NaN), pp * qp)
    Sp_cache = similar(S0p_hat)
    Sm_cache = similar(S0m_hat)
    pot_e2o_cache = Ref(_sblock_pot(blk_e2o, zeros(T, nx)))
    pot_o2e_cache = Ref(_sblock_pot(blk_o2e, zeros(T, nx)))

    function s_res!(r, x, p)
        Sp = reshape(x, pp, qp)
        ϕ = _parity_potential(field, f0, Xap * Sp, V̂p)
        pot_e2o = _sblock_pot(blk_e2o, ϕ)
        pot_o2e = _sblock_pot(blk_o2e, ϕ)
        Sm = S0m_hat .+ (τ / 2) .* _sblock_apply(blk_e2o, Sp .+ S_f0, pot_e2o)
        R = 2 .* (Sp .- S0p_hat) .- τ .* _sblock_apply(blk_o2e, Sm, pot_o2e)
        r .= vec(R)
        return r
    end
    function s_jvp!(Jv, x, w, p)
        if x != xs_cache
            xs_cache .= x
            Sp_cache .= reshape(x, pp, qp)
            ϕ = _parity_potential(field, f0, Xap * Sp_cache, V̂p)
            pot_e2o_cache[] = _sblock_pot(blk_e2o, ϕ)
            pot_o2e_cache[] = _sblock_pot(blk_o2e, ϕ)
            Sm_cache .= S0m_hat .+
                        (τ / 2) .* _sblock_apply(blk_e2o, Sp_cache .+ S_f0, pot_e2o_cache[])
        end
        Wp = reshape(w, pp, qp)
        _potential!(ϕ_lin, Xap * Wp, V̂p, field)
        pot_e2o_lin = _sblock_pot(blk_e2o, ϕ_lin)
        pot_o2e_lin = _sblock_pot(blk_o2e, ϕ_lin)
        δSm = (τ / 2) .* (_sblock_apply(blk_e2o, Wp, pot_e2o_cache[]) .+
               _sblock_apply(blk_e2o, Sp_cache .+ S_f0, pot_e2o_lin;
            include_kinetic = false))
        JR = 2 .* Wp .-
             τ .* (_sblock_apply(blk_o2e, Sm_cache, pot_o2e_lin;
            include_kinetic = false) .+
              _sblock_apply(blk_o2e, δSm, pot_o2e_cache[]))
        Jv .= vec(JR)
        return Jv
    end

    xs, ok_s = _coupled_schur_solve(s_res!, s_jvp!, vec(S0p_hat), scale_S, "S";
        tol = stol, max_iterations, abs_floor = 4 * eps(T) * bg_S)
    if !ok_s
        plus.S = fill(T(NaN), size(S0p))
        minus.S = fill(T(NaN), size(S0m))
        return Y
    end
    Sbar_p = reshape(xs, pp, qp)
    ϕs = _parity_potential(field, f0, Xap * Sbar_p, V̂p)
    S1p = 2 .* Sbar_p .- S0p_hat
    S1m = S0m_hat .+ τ .* _sblock_apply(blk_e2o, Sbar_p .+ S_f0, _sblock_pot(blk_e2o, ϕs))

    # --- 5. Moment-preserving truncation of f⁺ and f⁻ ---
    tp = _truncate_parity_part(space, Xap * S1p, V̂p, +1, method;
        tol = T(method.tol[1]), minrank = method.minrank[1], rank = method.rank[1])
    tm = _truncate_parity_part(space, X̂m * S1m, V̂m, -1, method;
        tol = T(method.tol[2]), minrank = method.minrank[2], rank = method.rank[2])
    if tp === nothing || tm === nothing
        plus.S = fill(T(NaN), size(S0p))
        minus.S = fill(T(NaN), size(S0m))
        return Y
    end
    plus.X, plus.S, plus.V, plus.nfixed = tp
    minus.X, minus.S, minus.V, minus.nfixed = tm
    return Y
end
