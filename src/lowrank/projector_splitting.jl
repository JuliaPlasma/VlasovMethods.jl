# The interface through which a step reads its field: the K-, S- and L-right-hand sides of a
# factored state at the time t, and for the Strang composition the potential of a factored state
# and the L-right-hand side at a given, frozen potential. The S-right-hand side carries the plus
# sign of `_sfield!`, `Ṡ = Xᵀ Wx F(X S Vᵀ, t) Wv V` with the weights of the inner products of the
# space, `Wx = hx I` and `Wv = hv I` on a grid and the mass matrices `Mx` and `Mv` on a spline
# space; the step integrates it backward. A field of another kind joins the step by methods of
# these functions. The fields of `LowRankFields1D1V` are autonomous, so their methods ignore t.

_lowrank_kfield!(K̇, K, V, w::LowRankFields1D1V, t) = _kfield!(K̇, K, V, w)
_lowrank_sfield!(Ṡ, X, S, V, w::LowRankFields1D1V, t) = _sfield!(Ṡ, X, S, V, w)
_lowrank_lfield!(L̇, X, L, w::LowRankFields1D1V, t) = _lfield!(L̇, X, L, w)
_lowrank_lfield!(L̇, X, L, w::LowRankFields1D1V, t, ϕ) = _lfield!(L̇, X, L, w, ϕ)

# the potential of f = X S Vᵀ, and of f = X Lᵀ
function _lowrank_potential(X, S, V, w::LowRankFields1D1V{T}, t) where {T}
    _potential!(Vector{T}(undef, w.arakawa.nx), X, S, V, w)
end
function _lowrank_potential(X, L, w::LowRankFields1D1V{T}, t) where {T}
    _potential!(Vector{T}(undef, w.arakawa.nx), X, L, w)
end

"""
    ProjectorSplitting(composition; substeps = nothing)

The projector-splitting integrator of dynamical low rank (Lubich and Oseledets 2014,
doi:10.1007/s10543-013-0454-0), a method for [`lowrank_step!`](@ref). `composition` is `:lie`, the
first-order K–S–L splitting, or `:strang`, the second-order splitting with the prediction of the
midpoint potential of Einkemmer and Lubich 2018 (doi:10.1137/18m116383x, Algorithm 1). The two
compositions are instances of two different types. Each substep is one step of the classical RK4
tableau over the substep's interval.

The keyword `substeps` is stored in the field `substeps`, whose type is the second type parameter
`B` of `ProjectorSplitting{C, B}`. Its default `nothing` is the RK4 substeps above; an
[`ImplicitMidpointSubsteps`](@ref) makes each substep an implicit-midpoint step, with the
compositions of its own [`lowrank_step!`](@ref) method.

Throws an `ArgumentError` for any other `composition`, a `String` included, and for `substeps`
other than `nothing` and an `ImplicitMidpointSubsteps`.
"""
struct ProjectorSplitting{C, B}
    substeps::B

    function ProjectorSplitting(composition; substeps = nothing)
        composition === :lie || composition === :strang ||
            throw(ArgumentError(
                "the composition of a projector splitting is :lie or :strang; got " *
                repr(composition)))
        substeps === nothing || substeps isa ImplicitMidpointSubsteps ||
            throw(ArgumentError(
                "the substeps of a projector splitting are nothing or ImplicitMidpointSubsteps; " *
                "got " * repr(substeps)))
        new{composition, typeof(substeps)}(substeps)
    end
end

# The substeps of the projector splitting, each one RK4 step over [t, t + τ] into the array that
# `_step_buffer!` gives for `:S`, `:K` or `:L` on the RK4 workspace `ws` of the step, which holds
# the stages too; the backward S-substep integrates Ṡ = −Xᵀ Wx F(X S Vᵀ, s) Wv V.
function _backward_sstep(X, S, V, field, t, τ, ws)
    _rk4!((Ṡ, S, s) -> (_lowrank_sfield!(Ṡ, X, S, V, field, s); Ṡ .= .-Ṡ),
        _step_buffer!(ws, :S, size(S)...), S, t, τ, _rk4_stages!(ws, S))
end

function _kstep(K, V, field, t, τ, ws)
    _rk4!(
        (K̇, K, s) -> _lowrank_kfield!(K̇, K, V, field, s), _step_buffer!(ws, :K, size(K)...),
        K, t, τ, _rk4_stages!(ws, K))
end

function _lstep(X, L, field, t, τ, ws)
    _rk4!(
        (L̇, L, s) -> _lowrank_lfield!(L̇, X, L, field, s), _step_buffer!(ws, :L, size(L)...),
        L, t, τ, _rk4_stages!(ws, L))
end

function _lstep(X, L, field, t, τ, ϕ, ws)
    _rk4!((L̇, L, s) -> _lowrank_lfield!(L̇, X, L, field, s, ϕ),
        _step_buffer!(ws, :L, size(L)...), L, t, τ, _rk4_stages!(ws, L))
end

# The RK4 workspace of a projector step: the store of a built-in field workspace, kept across
# steps, or a new one per step for a field of another kind.
function _projector_workspace(field::Union{LowRankFields1D1V, SplineLowRankFields1D1V}, ::Type)
    field
end
_projector_workspace(field, ::Type{T}) where {T} = _rk4_workspace(T)

@doc raw"""
    lowrank_step!(Y::LowRankDistribution, method::ProjectorSplitting{C, Nothing},
                  field, t, τ)

Advance the low-rank state `Y` by one step of length `τ` from the time `t`, in place, and return
`Y`. `field` is the right-hand side, such as the [`LowRankFields1D1V`](@ref) of the state's grid.
With ``F`` the full-order right-hand side and ``W_x`` and ``W_v`` the weights of the inner
products of `Y.space`, ``h_x I`` and ``h_v I`` on a grid and the mass matrices ``M_x`` and
``M_v`` on a [`SplineFactorSpace`](@ref), the substeps are those of Lubich and Oseledets 2014:

```math
\dot{K} = F(K V^\mathsf{T}) W_v V , \qquad
\dot{S} = -X^\mathsf{T} W_x F(X S V^\mathsf{T}) W_v V , \qquad
\dot{L} = F(X L^\mathsf{T})^\mathsf{T} W_x X ,
```

each one RK4 step. After a K-substep, `X, S = orthonormalize_x(Y.space, K)`; after an L-substep,
`V, R = orthonormalize_v(Y.space, L)` and `S = Rᵀ`, so `X` and `V` are orthonormal in the
weighted products of the space, ``X^\mathsf{T} W_x X = I`` and ``V^\mathsf{T} W_v V = I``.

  - `:lie` runs the K-substep over ``[t, t + τ]`` from ``K = X S``, the backward S-substep over
    ``[t, t + τ]``, and the L-substep over ``[t, t + τ]`` from ``L = V S^\mathsf{T}``.
  - `:strang` runs Algorithm 1 of Einkemmer and Lubich 2018: the K- and the backward S-substep
    over ``[t, t + τ/2]``; the potential ``\phi^0`` of ``X S V^\mathsf{T}`` with the `X` and `S`
    of these two substeps and the `V` of the start; an L-substep over
    ``[t, t + τ/2]`` at the frozen ``\phi^0``, which predicts ``L^{1/2}``; the potential
    ``\phi^{1/2}`` of ``X (L^{1/2})^\mathsf{T}``; the L-substep over ``[t, t + τ]`` at the frozen
    ``\phi^{1/2}``; and the backward S- and the K-substep over ``[t + τ/2, t + τ]``. The K- and
    S-substeps take the self-consistent field.

The step needs no inverse of `S`, so a rank-deficient `S`, the zero state included, is taken. It
forms no ``n_x \times n_v`` array, writes only `Y` and the `scratch` and `buffers` of a built-in
workspace `field`, whose `buffers` hold the RK4 stages across steps, assigns new factors to `Y`,
and sets `Y.nfixed = 0`: the splitting does not keep fixed velocity modes in the leading columns
of `V`. It truncates nothing and sets `Y.discarded` to zero.

`τ` is a signed step; `τ = 0` leaves `X S Vᵀ` unchanged up to round-off, while the factors can
change. A non-finite entry of `Y` propagates. For a built-in workspace
([`LowRankFields1D1V`](@ref) or [`SplineLowRankFields1D1V`](@ref)), the step checks that `field`
matches `Y.space` in workspace kind, element type, and grid or spline space before checking `τ`
and before any write, throwing an `ArgumentError` on mismatch. The contract of every step, the
conversion of `t` and `τ` and the refusal of a non-finite `τ`, is that of the generic
[`lowrank_step!`](@ref).

A field of another kind joins the step through the methods `_lowrank_kfield!(K̇, K, V, field, t)`,
`_lowrank_sfield!(Ṡ, X, S, V, field, t)` (with the plus sign, ``X^\mathsf{T} W_x F W_v V``) and
`_lowrank_lfield!(L̇, X, L, field, t)`, and for `:strang` also
`_lowrank_potential(X, S, V, field, t)`, `_lowrank_potential(X, L, field, t)` and
`_lowrank_lfield!(L̇, X, L, field, t, ϕ)`; its step takes a new RK4 workspace.
"""
function lowrank_step!(
        Y::LowRankDistribution, method::ProjectorSplitting{:lie}, field, t, τ)
    _check_field_workspace(Y.space, field, "ProjectorSplitting")
    T = eltype(Y)
    τ = _finite_step(τ, T)
    t = T(t)
    ws = _projector_workspace(field, T)
    K₀ = mul!(_step_buffer!(ws, :K₀, size(Y.X, 1), size(Y.S, 2)), Y.X, Y.S)
    K = _kstep(K₀, Y.V, field, t, τ, ws)
    X, S₁ = orthonormalize_x(Y.space, K)
    S₂ = _backward_sstep(X, S₁, Y.V, field, t, τ, ws)
    L₀ = mul!(_step_buffer!(ws, :L₀, size(Y.V, 1), size(S₂, 1)), Y.V, S₂')
    L = _lstep(X, L₀, field, t, τ, ws)
    V, R = orthonormalize_v(Y.space, L)
    Y.X, Y.S, Y.V, Y.nfixed, Y.discarded = X, permutedims(R), V, 0, zero(T)
    return Y
end

function lowrank_step!(
        Y::LowRankDistribution, method::ProjectorSplitting{:strang}, field, t, τ)
    _check_field_workspace(Y.space, field, "ProjectorSplitting")
    T = eltype(Y)
    τ = _finite_step(τ, T)
    t = T(t)
    τ½ = τ / 2
    t½ = t + τ½
    V₀ = Y.V
    ws = _projector_workspace(field, T)
    K₀ = mul!(_step_buffer!(ws, :K₀, size(Y.X, 1), size(Y.S, 2)), Y.X, Y.S)
    K₁ = _kstep(K₀, V₀, field, t, τ½, ws)
    X₁, S₁ = orthonormalize_x(Y.space, K₁)
    S₂ = _backward_sstep(X₁, S₁, V₀, field, t, τ½, ws)
    L₀ = mul!(_step_buffer!(ws, :L₀, size(V₀, 1), size(S₂, 1)), V₀, S₂')
    ϕ₀ = _lowrank_potential(X₁, S₂, V₀, field, t)
    # the predictor L½ is read only by ϕ½, before L₁ takes its array
    L½ = _lstep(X₁, L₀, field, t, τ½, ϕ₀, ws)
    ϕ½ = _lowrank_potential(X₁, L½, field, t½)
    L₁ = _lstep(X₁, L₀, field, t, τ, ϕ½, ws)
    V₁, R = orthonormalize_v(Y.space, L₁)
    S₃ = _backward_sstep(X₁, permutedims(R), V₁, field, t½, τ½, ws)
    K₂ = _kstep(
        mul!(_step_buffer!(ws, :K₀, size(X₁, 1), size(S₃, 2)), X₁, S₃), V₁, field, t½,
        τ½, ws)
    X₂, S₄ = orthonormalize_x(Y.space, K₂)
    Y.X, Y.S, Y.V, Y.nfixed, Y.discarded = X₂, S₄, V₁, 0, zero(T)
    return Y
end
