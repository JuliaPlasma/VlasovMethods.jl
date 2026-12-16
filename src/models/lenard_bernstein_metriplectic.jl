# The default nonlinear solver of the metriplectic Lenard–Bernstein implicit midpoint step:
# Type-II Anderson acceleration of depth 4 over undamped Picard, falling back to damped
# Anderson acceleration of depth 8 with relaxed Pollock–Rebholz filters on stiff tail steps.
const _MLB_DEFAULT_METHOD = GeometricSolvers.Fallback(
    GeometricSolvers.Anderson(4),
    GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 8;
        c_s = 0.01, M_alpha = 1e4))

# The residual of the fixed-point solve of one step, `x - vn - Δt·dv((x + vn)/2)`: `f!` writes its
# negation, so the sign flips once, and `GeometricSolvers.Picard` steps `x ← x - ω F(x)`.
# It reads the step's data from `params`, so that one solver serves every step. A trial point at
# which the vector field throws a `DomainError` (a particle outside the velocity domain, an invalid
# value of the projected distribution) gets a `NaN` residual, and the `Ref` `params.domain_error`
# keeps that error. A line search or a trust region of `GeometricSolvers` rejects such a trial as
# a failed step; `Picard`, `Anderson` and `Broyden` stop with `GeometricSolvers.NONFINITE`, and a
# `Fallback` then runs its next member. Every other exception propagates.
function _mlb_residual!(y, x, params)
    try
        f!(y, x, params.vn, params, params.Δt, params.mlb)
    catch e
        e isa DomainError || rethrow()
        params.domain_error[] = e
        fill!(y, NaN)
        return y
    end
    y .*= -1
    return y
end

# Pure fixed-point methods with `Static` globalization read no Jacobian or JVP; supplying this
# stub lets `GeometricSolvers.init` skip ForwardDiff buffer preparation.
function _mlb_no_jacobian!(j, x, params)
    throw(ArgumentError("the fixed-point solve of the metriplectic Lenard–Bernstein step " *
                        "evaluates no Jacobian"))
end

function _mlb_options(::Type{T}, abstol, reltol, maxiters) where {T}
    GeometricSolvers.Options(T;
        f_abstol = abstol,
        f_reltol = reltol,
        x_abstol = zero(T),
        x_reltol = zero(T),
        max_iterations = maxiters,
        max_stalls = 10,
        rate_test = false,
        roundoff = false)
end

function _mlb_problem(method)
    if _needs_jacobian(method)
        return GeometricSolvers.NonlinearProblem(_mlb_residual!)
    else
        return GeometricSolvers.NonlinearProblem(_mlb_residual!, _mlb_no_jacobian!)
    end
end

function _mlb_solver(x::Vector{T}, method, options) where {T}
    GeometricSolvers.init(_mlb_problem(method), x, method, nothing; options = options)
end

# The cached `GeometricSolvers` solver of a model for iterates of length `n` and element type `T`,
# built once for `_MLB_DEFAULT_METHOD`, and the `Ref` that its residual writes a `DomainError`
# into. `solve!!` takes `options` directly on each step, so a change of `abstol`, `reltol` or
# `maxiters` reuses the workspace without rebuilding it.
struct MLBPicard{T, ST}
    solver::ST
    domain_error::Base.RefValue{Union{Nothing, DomainError}}
end

function MLBPicard{T}(n) where {T}
    options = _mlb_options(T, zero(T), zero(T), 1)
    solver = _mlb_solver(zeros(T, n), _MLB_DEFAULT_METHOD, options)
    MLBPicard{T, typeof(solver)}(solver, Ref{Union{Nothing, DomainError}}(nothing))
end

# The particles, spline and work arrays of a metriplectic Lenard–Bernstein operator in `VD`
# velocity dimensions and element type `T`. Every array is concrete and typed in `T` so that
# `CacheDict` lookup stays inferable and vector-field evaluations allocate nothing.
struct MLBCache{T, PT <: ParticleDistribution, ST <: SplineDistribution{T},
    VT, RT, GT, BT, WT, MWT} <: EntropyCache{T}
    pdist::PT
    sdist::ST

    v::VT
    J::Vector{T}
    dS::VT

    rhs::RT
    g::GT
    values::BT
    ders::BT
    Jc::RT
    work::WT
    mwork::MWT

    function MLBCache{T}(
            pdist::ParticleDistribution, sdist::SplineDistribution{T, <:Any, 1}) where {T}
        M = length(sdist)
        N = size(pdist.particles.v, 2)

        v = zeros(T, N)
        J = zeros(T, M)
        dS = zeros(T, N)

        rhs = zeros(T, M)
        g = zeros(T, length(quadrature_nodes(sdist.quadrature)))
        values = _local_buffers(sdist.basis, T)
        ders = _local_buffers(sdist.basis, T)
        Jc = zeros(T, M)

        new{T, typeof(pdist), typeof(sdist), Vector{T}, Vector{T}, Vector{T},
            typeof(values), Nothing, Nothing}(
            pdist, sdist, v, J, dS, rhs, g, values, ders, Jc, nothing, nothing)
    end

    function MLBCache{T}(
            pdist::ParticleDistribution, sdist::SplineDistribution{T, <:Any, VD}) where {
            T, VD}
        M = length(sdist)
        N = size(pdist.particles.v, 2)
        q = sdist.quadrature

        v = zeros(T, VD, N)
        J = zeros(T, M)
        dS = zeros(T, VD, N)

        rhs = zeros(T, size(sdist))
        g = zeros(T, quadrature_grid_size(q)...)
        values = _local_buffers(sdist.basis, T)
        ders = _local_buffers(sdist.basis, T)
        Jc = zeros(T, size(sdist))
        work = contract_workspace(q, T)
        mwork = mass_workspace(mass_operator(sdist), T)

        new{T, typeof(pdist), typeof(sdist), Matrix{T}, Array{T, VD}, Array{T, VD},
            typeof(values), typeof(work), typeof(mwork)}(
            pdist, sdist, v, J, dS, rhs, g, values, ders, Jc, work, mwork)
    end
end

function MLBCache(pdist::ParticleDistribution{T}, sdist::SplineDistribution{T}) where {T}
    MLBCache{T}(pdist, sdist)
end

Base.eltype(::Type{<:MLBCache{T}}) where {T} = T

function Cache(AT, c::MLBCache)
    MLBCache{AT}(c.pdist, similar(AT, c.sdist))
end

function CacheType(
        AT, c::MLBCache{<:Any, PT, <:SplineDistribution{<:Any, <:Any, 1}}) where {PT}
    MLBCache{AT, PT, similar_type(AT, c.sdist), Vector{AT}, Vector{AT}, Vector{AT},
        Vector{AT}, Nothing, Nothing}
end

function CacheType(
        AT, c::MLBCache{<:Any, PT, <:SplineDistribution{<:Any, <:Any, VD}}) where {PT, VD}
    MLBCache{AT, PT, similar_type(AT, c.sdist), Matrix{AT}, Array{AT, VD}, Array{AT, VD},
        NTuple{VD, Vector{AT}},
        SimpleSplines.ContractWorkspace{AT, SimpleSplines.KroneckerMassWorkspace{AT, VD}},
        SimpleSplines.KroneckerMassWorkspace{AT, VD}}
end

# The solver of a new model, for the element type and the count of its particles.
function _mlb_picard(pdist::ParticleDistribution{T}) where {T}
    MLBPicard{T}(size(pdist.particles.v, 2))
end

@doc raw"""
    LenardBernsteinBracket

The metric bracket of [`MetriplecticLenardBernstein`](@ref): [`DoughertyBracket`](@ref) or
[`JeyakumarBracket`](@ref). Both conserve momentum ``\sum_\gamma w_\gamma v_\gamma`` and kinetic
energy ``\frac{1}{2}\sum_\gamma w_\gamma |v_\gamma|^2`` in arbitrary velocity dimension ``d \ge 1``
for any entropy gradient, and their right-hand sides differ by the factor ``n_h / \theta_h`` in
every term, so they share their equilibria.
"""
abstract type LenardBernsteinBracket end

@doc raw"""
    DoughertyBracket()

The covariant ``d``-dimensional Gram-determinant Dougherty metric bracket. Its semi-discrete
particle equation of motion is

```math
\dot{v}_\gamma = \nu \left[ -\theta_h \, \frac{S_\gamma}{w_\gamma}
  + \frac{\theta_h}{n_h} \sum_\beta S_\beta
  + \frac{v_\gamma - u_h}{d \, n_h} \sum_\beta (v_\beta - u_h) \cdot S_\beta \right] ,
```

with ``S_\gamma = \partial S_h / \partial v_\gamma \in \mathbb{R}^d``, the moments
``n_h = \sum_\beta w_\beta``, ``u_h = \sum_\beta w_\beta v_\beta / n_h``, and scalar temperature
``\theta_h = \frac{1}{d \, n_h} \sum_\beta w_\beta |v_\beta - u_h|^2``, and the weight ``w_\gamma``
of each particle. In ``d = 1`` this coincides identically with `eq:semidiscrete_equations_of_motion`
of the metriplectic Lenard–Bernstein manuscript. The default bracket of
[`MetriplecticLenardBernstein`](@ref).
"""
struct DoughertyBracket <: LenardBernsteinBracket end

@doc raw"""
    JeyakumarBracket()

The bracket of [`DoughertyBracket`](@ref) scaled by ``n_h / \theta_h``:

```math
\dot{v}_\gamma = \nu \left[ -n_h \, \frac{S_\gamma}{w_\gamma}
  + \sum_\beta S_\beta
  + \frac{v_\gamma - u_h}{d \, \theta_h} \sum_\beta (v_\beta - u_h) \cdot S_\beta \right] ,
```

in the notation of [`DoughertyBracket`](@ref).
"""
struct JeyakumarBracket <: LenardBernsteinBracket end

@doc raw"""
    MetriplecticLenardBernstein(distribution, entropy; ν = 1.0, bracket = DoughertyBracket())

The metriplectic Lenard–Bernstein collision operator on the particles of `distribution` in
arbitrary velocity dimension ``d \ge 1``, with the entropy `entropy`, the collision frequency `ν`
and the metric bracket `bracket`, a [`LenardBernsteinBracket`](@ref). Throws an `ArgumentError`
when `distribution` and the distribution of `entropy` differ in their position or velocity
dimensions.

The right-hand side of either bracket throws a `DomainError` when the velocities have no spread
that the precision resolves: when
``\theta_h = \frac{1}{d n_h}\sum_\gamma w_\gamma |v_\gamma - u_h|^2 \le \epsilon \, \varepsilon_h``
with ``\varepsilon_h = \frac{1}{n_h}\sum_\gamma w_\gamma |v_\gamma|^2`` and the machine epsilon
``\epsilon`` of the element type, as for one particle or all particles at one velocity.

The vector field `collisional_vectorfield!` takes every velocity dimension. The time stepper
[`Picard_iterate_over_particles!`](@ref) steps a model of velocity dimension 1 only.
"""
struct MetriplecticLenardBernstein{
    D, XD, VD, DT <: DistributionFunction{<:Any, XD, VD}, ET <: Entropy, CT <: CacheDict,
    PST <: MLBPicard, BT <: LenardBernsteinBracket} <: CollisionOperator
    distribution::DT
    entropy::ET
    ν::D

    cache::CT
    picard::PST
    bracket::BT

    function MetriplecticLenardBernstein(
            dist::DistributionFunction{<:Any, XD, VD}, ent::Entropy; ν::D = 1.0,
            bracket::LenardBernsteinBracket = DoughertyBracket()) where {
            D, XD, VD}
        sdist = ent.distribution
        (xdim(sdist), vdim(sdist)) == (XD, VD) ||
            _throw_mlb_dimension_mismatch((XD, VD), (xdim(sdist), vdim(sdist)))
        cache = CacheDict(MLBCache(dist, sdist))
        picard = _mlb_picard(dist)
        new{D, XD, VD, typeof(dist), typeof(ent), typeof(cache), typeof(picard),
            typeof(bracket)}(dist, ent, ν, cache, picard, bracket)
    end
end

@noinline function _throw_mlb_dimension_mismatch((XD, VD), (sXD, sVD))
    throw(ArgumentError("MetriplecticLenardBernstein: the particle distribution has " *
                        "$(XD) position and $(VD) velocity dimensions, the distribution of " *
                        "the entropy $(sXD) and $(sVD)"))
end

@noinline function _throw_dS_size_mismatch(name, got, expected)
    throw(DimensionMismatch("compute_dS!: $(name) has size $(got), expected $(expected)"))
end

@noinline function _throw_dS_alias(name)
    throw(ArgumentError("compute_dS!: output `dS` must not alias input `$(name)`"))
end

# The name of an argument, `:dS`, or of an evaluation buffer of one axis, `(:vals, k)`.
_dS_slot(name::Symbol) = string(name)
_dS_slot((name, k)::Tuple{Symbol, Int}) = "$(name)[$(k)]"

@noinline function _throw_dS_workspace_alias(name, other)
    throw(ArgumentError(
        "compute_dS!: workspace `$(_dS_slot(name))` must not alias `$(_dS_slot(other))`"))
end

# Throws where the workspace `x`, named `name`, shares memory with `dS`, `v` or `J`.
function _check_dS_workspace(x, name, dS, v, J)
    Base.mightalias(x, dS) && _throw_dS_workspace_alias(name, :dS)
    Base.mightalias(x, v) && _throw_dS_workspace_alias(name, :v)
    Base.mightalias(x, J) && _throw_dS_workspace_alias(name, :J)
    return nothing
end

@doc raw"""
    compute_dS!(dS, buf, J, v, sdist::SplineDistribution{<:Any, XD, 1}, pdist)
    compute_dS!(dS, vals, ders, J, v, sdist::SplineDistribution{<:Any, XD, VD}, pdist)

``\partial S_h / \partial v_{c,\alpha} = w_\alpha \sum_k \mathbb{L}_k \, \partial_{v_c}\varphi_k(v_\alpha)``,
the entropy gradient with respect to particle velocities in one or several velocity dimensions.

The weight ``w_\alpha`` is read from row 1 of `pdist.particles.w`. The evaluation buffers have
the local width of the spline basis along each velocity axis so that a call allocates nothing.
Throws a `DimensionMismatch` on wrong array or buffer sizes, and an `ArgumentError` on
non-1-based indexing, when `dS` aliases `v` or `J`, or when an evaluation buffer aliases `dS`,
`v`, `J` or another evaluation buffer, before writing to `dS`.
"""
function compute_dS!(
        dS::AbstractVector, buf::AbstractVector, J::AbstractVector,
        v::AbstractVector, sdist::SplineDistribution{<:Any, XD, 1},
        pdist::ParticleDistribution) where {XD}
    b = sdist.basis
    M = nbasis(b)
    w = pdist.particles.w
    N = size(w, 2)
    size(v) == (N,) || _throw_dS_size_mismatch(:v, size(v), (N,))
    size(dS) == (N,) || _throw_dS_size_mismatch(:dS, size(dS), (N,))
    size(J) == (M,) || _throw_dS_size_mismatch(:J, size(J), (M,))
    lw = local_width(b)
    size(buf) == (lw,) || _throw_dS_size_mismatch(:buf, size(buf), (lw,))
    Base.require_one_based_indexing(dS, buf, J, v)
    Base.mightalias(dS, v) && _throw_dS_alias(:v)
    Base.mightalias(dS, J) && _throw_dS_alias(:J)
    _check_dS_workspace(buf, :buf, dS, v, J)
    PT = typeof(eps(zero(eltype(dS))))

    fill!(dS, zero(eltype(dS)))
    for i in eachindex(dS, v)
        j₀ = evaluate_all!(buf, b, v[i], 1)
        wᵢ = PT(w[1, i])
        acc = zero(eltype(dS))
        for t in eachindex(buf)
            j = basis_index(b, j₀ + t - 1)
            1 ≤ j ≤ M || continue
            acc += J[j] * buf[t]
        end
        dS[i] = wᵢ * acc
    end
    return dS
end

function compute_dS!(
        dS::AbstractMatrix, vals::NTuple{VD, AbstractVector},
        ders::NTuple{VD, AbstractVector}, J::AbstractVector,
        v::AbstractMatrix, sdist::SplineDistribution{<:Any, XD, VD},
        pdist::ParticleDistribution) where {XD, VD}
    B = sdist.basis
    bs = bases(B)
    M = nbasis(B)
    w = pdist.particles.w
    N = size(w, 2)
    size(v) == (VD, N) || _throw_dS_size_mismatch(:v, size(v), (VD, N))
    size(dS) == (VD, N) || _throw_dS_size_mismatch(:dS, size(dS), (VD, N))
    size(J) == (M,) || _throw_dS_size_mismatch(:J, size(J), (M,))
    for k in 1:VD
        lw = local_width(bs[k])
        size(vals[k]) == (lw,) || _throw_dS_size_mismatch(:vals, size(vals[k]), (lw,))
        size(ders[k]) == (lw,) || _throw_dS_size_mismatch(:ders, size(ders[k]), (lw,))
        Base.require_one_based_indexing(vals[k], ders[k])
    end
    Base.require_one_based_indexing(dS, J, v)
    Base.mightalias(dS, v) && _throw_dS_alias(:v)
    Base.mightalias(dS, J) && _throw_dS_alias(:J)
    for k in 1:VD
        _check_dS_workspace(vals[k], (:vals, k), dS, v, J)
        _check_dS_workspace(ders[k], (:ders, k), dS, v, J)
        for j in 1:VD
            Base.mightalias(vals[k], ders[j]) &&
                _throw_dS_workspace_alias((:vals, k), (:ders, j))
            j > k || continue
            Base.mightalias(vals[k], vals[j]) &&
                _throw_dS_workspace_alias((:vals, k), (:vals, j))
            Base.mightalias(ders[k], ders[j]) &&
                _throw_dS_workspace_alias((:ders, k), (:ders, j))
        end
    end
    lin = LinearIndices(B)
    PT = typeof(eps(zero(eltype(dS))))

    fill!(dS, zero(eltype(dS)))
    for α in axes(v, 2)
        wα = PT(w[1, α])
        j₀ = ntuple(k -> evaluate_all!(vals[k], bs[k], v[k, α], 0), Val(VD))
        for k in 1:VD
            evaluate_all!(ders[k], bs[k], v[k, α], 1)
        end
        for t in CartesianIndices(ntuple(k -> length(vals[k]), Val(VD)))
            idx = ntuple(k -> basis_index(bs[k], j₀[k] + t[k] - 1), Val(VD))
            inrange = true
            for k in 1:VD
                inrange &= (1 ≤ idx[k] ≤ size(B, k))
            end
            inrange || continue
            Jval = J[lin[idx...]]
            for c in 1:VD
                prod_val = ders[c][t[c]]
                for k in 1:VD
                    k == c && continue
                    prod_val *= vals[k][t[k]]
                end
                dS[c, α] += wα * Jval * prod_val
            end
        end
    end
    return dS
end

# Two-pass weighted particle moments `(n, u, δu, ε, θ)` with compensated mean correction
# `δu = (1/n) Σ w_α (v_α - u)` and centred scalar temperature
# `θ = (1 / (d * n)) Σ w_α |(v_α - u) - δu|²`. Subtracting `δu` from `(v_α - u)` eliminates both
# catastrophic cancellation in `ε - |u|²` and the `O(eps(|u|))` residual mean of `v - u` when
# `|u| ≫ √θ`.
function compute_moments(v::AbstractVector{ST}, pdist::ParticleDistribution,
        ::MetriplecticLenardBernstein{<:Any, <:Any, 1}) where {ST}
    w = pdist.particles.w
    PT = typeof(eps(zero(ST)))
    n = zero(PT)
    u = zero(ST)
    for α in eachindex(v)
        wα = PT(w[1, α])
        n += wα
        u += wα * v[α]
    end
    u /= n

    δu = zero(ST)
    for α in eachindex(v)
        δu += PT(w[1, α]) * (v[α] - u)
    end
    δu /= n

    ε = zero(ST)
    θ = zero(ST)
    for α in eachindex(v)
        wα = PT(w[1, α])
        vα = v[α]
        cα = (vα - u) - δu
        ε += wα * (vα * vα)
        θ += wα * (cα * cα)
    end
    ε /= n
    θ /= n

    return n, u, δu, ε, θ
end

function compute_moments(v::AbstractMatrix{ST}, pdist::ParticleDistribution,
        ::MetriplecticLenardBernstein{<:Any, <:Any, VD}) where {ST, VD}
    w = pdist.particles.w
    PT = typeof(eps(zero(ST)))
    n = zero(PT)
    u = zero(SVector{VD, ST})
    for α in axes(v, 2)
        wα = PT(w[1, α])
        vα = SVector{VD, ST}(ntuple(c -> v[c, α], Val(VD)))
        n += wα
        u += wα * vα
    end
    u /= n

    δu = zero(SVector{VD, ST})
    for α in axes(v, 2)
        wα = PT(w[1, α])
        vα = SVector{VD, ST}(ntuple(c -> v[c, α], Val(VD)))
        δu += wα * (vα - u)
    end
    δu /= n

    ε = zero(ST)
    θ = zero(ST)
    for α in axes(v, 2)
        wα = PT(w[1, α])
        vα = SVector{VD, ST}(ntuple(c -> v[c, α], Val(VD)))
        cα = (vα - u) - δu
        v2 = zero(ST)
        c2 = zero(ST)
        for c in 1:VD
            v2 += vα[c] * vα[c]
            c2 += cα[c] * cα[c]
        end
        ε += wα * v2
        θ += wα * c2
    end
    ε /= n
    θ /= (VD * n)

    return n, u, δu, ε, θ
end

# The right-hand side of the covariant d-dimensional bracket, without the collision frequency:
# the equation of motion of the bracket's docstring divided by `ν`.
function bracket_rhs!(v̇::AbstractVector, v::AbstractVector, w, n, u, δu, θ, dS,
        dS_sum, dS_c_sum, ::DoughertyBracket)
    PT = typeof(eps(zero(eltype(v))))
    θ_over_n = θ / n
    for α in eachindex(v̇, v, dS)
        wα = PT(w[1, α])
        cα = (v[α] - u) - δu
        v̇[α] = -θ * (dS[α] / wα) + θ_over_n * dS_sum + (cα / n) * dS_c_sum
    end
    return v̇
end

function bracket_rhs!(v̇::AbstractVector, v::AbstractVector, w, n, u, δu, θ, dS,
        dS_sum, dS_c_sum, ::JeyakumarBracket)
    PT = typeof(eps(zero(eltype(v))))
    for α in eachindex(v̇, v, dS)
        wα = PT(w[1, α])
        cα = (v[α] - u) - δu
        v̇[α] = -n * (dS[α] / wα) + dS_sum + (cα / θ) * dS_c_sum
    end
    return v̇
end

function bracket_rhs!(v̇::AbstractMatrix, v::AbstractMatrix, w, n, u::SVector{VD},
        δu::SVector{VD}, θ, dS, dS_sum::SVector{VD}, dS_c_sum, ::DoughertyBracket) where {VD}
    PT = typeof(eps(zero(eltype(v))))
    θ_over_n = θ / n
    dn = VD * n
    for α in axes(v, 2)
        wα = PT(w[1, α])
        for c in 1:VD
            cα = (v[c, α] - u[c]) - δu[c]
            v̇[c, α] = -θ * (dS[c, α] / wα) + θ_over_n * dS_sum[c] +
                      (cα / dn) * dS_c_sum
        end
    end
    return v̇
end

function bracket_rhs!(v̇::AbstractMatrix, v::AbstractMatrix, w, n, u::SVector{VD},
        δu::SVector{VD}, θ, dS, dS_sum::SVector{VD}, dS_c_sum, ::JeyakumarBracket) where {VD}
    PT = typeof(eps(zero(eltype(v))))
    dθ = VD * θ
    for α in axes(v, 2)
        wα = PT(w[1, α])
        for c in 1:VD
            cα = (v[c, α] - u[c]) - δu[c]
            v̇[c, α] = -n * (dS[c, α] / wα) + dS_sum[c] +
                      (cα / dθ) * dS_c_sum
        end
    end
    return v̇
end

# Throws where the velocities have no spread that the precision resolves: where the two-pass
# scalar temperature `θ = (1/(d n)) Σ w |v - u|²` is at most `eps(T) * ε`. An overflow of `v²`
# that makes `θ` and `ε` both infinite, or an underflow that makes both zero, throws too. A `NaN`
# fails the comparison and propagates.
function _check_velocity_spread(θ, ε)
    θ ≤ eps(typeof(θ)) * ε && throw(DomainError(θ,
        "the velocities have no spread that the precision resolves, so the temperature θ_h " *
        "of the metriplectic Lenard–Bernstein bracket is not positive"))
    return nothing
end

@noinline function _throw_mlb_size_mismatch(name, got, expected)
    throw(DimensionMismatch("metriplectic_rhs!: $(name) has size $(got), expected $(expected)"))
end

@noinline function _throw_mlb_empty(sz)
    throw(DomainError(sz, "metriplectic_rhs!: velocity array must not be empty"))
end

@noinline function _throw_mlb_alias(name)
    throw(ArgumentError("metriplectic_rhs!: output `v̇` must not alias input `$(name)`"))
end

function _check_metriplectic_dims(
        v̇, v, dS, mlb::MetriplecticLenardBernstein{<:Any, <:Any, VD}) where {VD}
    size(v̇) == size(v) || _throw_mlb_size_mismatch(:v̇, size(v̇), size(v))
    size(dS) == size(v) || _throw_mlb_size_mismatch(:dS, size(dS), size(v))
    isempty(v) && _throw_mlb_empty(size(v))
    N = size(mlb.distribution.particles.v, 2)
    expected = VD == 1 ? (N,) : (VD, N)
    size(v) == expected || _throw_mlb_size_mismatch(:v, size(v), expected)
    Base.require_one_based_indexing(v̇, v, dS)
    Base.mightalias(v̇, v) && _throw_mlb_alias(:v)
    Base.mightalias(v̇, dS) && _throw_mlb_alias(:dS)
    return nothing
end

# The velocity field `ν 𝕃 dS` of the model's bracket at the velocities `v`, for the entropy
# gradient `dS`, written into `v̇`.
function metriplectic_rhs!(v̇::AbstractVector, v::AbstractVector{ST}, dS::AbstractVector,
        mlb::MetriplecticLenardBernstein{<:Any, <:Any, 1}) where {ST}
    _check_metriplectic_dims(v̇, v, dS, mlb)
    w = mlb.distribution.particles.w

    n, u, δu, ε, θ = compute_moments(v, mlb.distribution, mlb)
    _check_velocity_spread(θ, ε)

    dS_sum = zero(eltype(dS))
    dS_c_sum = zero(promote_type(ST, eltype(dS)))
    for α in eachindex(v, dS)
        sα = dS[α]
        dS_sum += sα
        dS_c_sum += ((v[α] - u) - δu) * sα
    end

    bracket_rhs!(v̇, v, w, n, u, δu, θ, dS, dS_sum, dS_c_sum, mlb.bracket)

    # Scale by the collision frequency, as every other collision model here does.
    v̇ .*= mlb.ν
    return v̇
end

function metriplectic_rhs!(v̇::AbstractMatrix, v::AbstractMatrix{ST}, dS::AbstractMatrix,
        mlb::MetriplecticLenardBernstein{<:Any, <:Any, VD}) where {ST, VD}
    _check_metriplectic_dims(v̇, v, dS, mlb)
    w = mlb.distribution.particles.w

    n, u, δu, ε, θ = compute_moments(v, mlb.distribution, mlb)
    _check_velocity_spread(θ, ε)

    DT = eltype(dS)
    dS_sum = zero(SVector{VD, DT})
    dS_c_sum = zero(promote_type(ST, DT))
    for α in axes(v, 2)
        sα = SVector{VD, DT}(ntuple(c -> dS[c, α], Val(VD)))
        dS_sum += sα
        for c in 1:VD
            dS_c_sum += ((v[c, α] - u[c]) - δu[c]) * sα[c]
        end
    end

    bracket_rhs!(v̇, v, w, n, u, δu, θ, dS, dS_sum, dS_c_sum, mlb.bracket)

    v̇ .*= mlb.ν
    return v̇
end

# Arrays of a shape that no method above takes, such as a matrix for a 1D model or a vector for a
# 2D model, throw the `DimensionMismatch` of the dimension check in place of a `MethodError`.
function metriplectic_rhs!(v̇::AbstractArray, v::AbstractArray, dS::AbstractArray,
        mlb::MetriplecticLenardBernstein)
    _check_metriplectic_dims(v̇, v, dS, mlb)
end

@noinline function _throw_vf_cache_alias()
    throw(ArgumentError(
        "collisional_vectorfield!: output `v̇` must not alias the entropy gradient `dS` of the cache"))
end

function collisional_vectorfield!(v̇::AbstractArray, v::AbstractArray{ST},
        mlb::MetriplecticLenardBernstein{<:Any, <:Any, 1}) where {ST}
    _check_vectorfield_dims(v̇, v, mlb)
    cache = mlb.cache[ST]
    Base.mightalias(v̇, cache.dS) && _throw_vf_cache_alias()
    sdist = cache.sdist

    _projection!(cache.rhs, cache.values, v, mlb.distribution, sdist)
    compute_J!(cache.J, sdist, cache)
    compute_dS!(cache.dS, cache.values, cache.J, v, sdist, mlb.distribution)
    metriplectic_rhs!(v̇, v, cache.dS, mlb)
    return v̇
end

function collisional_vectorfield!(v̇::AbstractArray, v::AbstractArray{ST},
        mlb::MetriplecticLenardBernstein{<:Any, <:Any, VD}) where {ST, VD}
    _check_vectorfield_dims(v̇, v, mlb)
    cache = mlb.cache[ST]
    Base.mightalias(v̇, cache.dS) && _throw_vf_cache_alias()
    sdist = cache.sdist

    _projection!(cache.rhs, cache.values, cache.mwork, v, mlb.distribution, sdist)
    compute_J!(cache.J, sdist, cache)
    compute_dS!(cache.dS, cache.values, cache.ders, cache.J, v, sdist, mlb.distribution)
    metriplectic_rhs!(v̇, v, cache.dS, mlb)
    return v̇
end

function f!(f::AbstractArray{T}, vn::AbstractArray{T}, vp, params,
        Δt, mlb::MetriplecticLenardBernstein) where {T}
    v_midpoint = mlb.cache[T].v
    v_midpoint .= (vn .+ vp) ./ 2

    collisional_vectorfield!(f, v_midpoint, mlb)

    f .*= Δt
    f .-= (vn .- vp)

    return nothing
end

# The guess of the first three steps: a midpoint extrapolation of the vector field from
# `(t - Δt, vn)` to `t`, written into `v`. It allocates. The `EquationProblem` constructor of
# `GeometricEquations` sets the first type parameter of the problem with `eval`, so the
# assertion `::GeometricEquations.ODEProblem` states it, and the `extrapolate!` call dispatches
# statically.
function _mlb_startup_guess!(v, vn, t, Δt, params, mlb)
    problemGNI = GeometricEquations.ODEProblem(
        (v̇, t, v, params) -> collisional_vectorfield!(v̇, v, mlb),
        (t, t+Δt), Δt, vn; parameters = params)::GeometricEquations.ODEProblem
    extrapolate!(t - Δt, vn, t, v, problemGNI, MidpointExtrapolation(5))
end

"""
    Picard_iterate_over_particles!(v, vn, vn_minus_one, dv_history, ti, t, Δt, abstol, reltol,
        mlb::MetriplecticLenardBernstein; maxiters = 1000, method = _MLB_DEFAULT_METHOD)

Solve one implicit-midpoint step of the metriplectic Lenard–Bernstein model from the velocities
`vn` with `GeometricSolvers`, write the solved velocities into `v` and return `v`.

`ti` counts the steps from 1, and `t` is the time of the guess. From the fourth step on, the
guess is the Hermite extrapolation from `vn_minus_one` and `vn` with the derivatives in the
columns 2 and 1 of `dv_history`. The first three steps (`ti < 4`) take the guess from a
midpoint extrapolation of the vector field instead. On convergence `v` takes the fixed-point
update `vn + Δt v̇((vn + v_k)/2)` at the accepted iterate `v_k`, as in
[`Picard_iterate_Landau_nls!`](@ref), so that `v` belongs to the vector field of its own step.
The update is one undamped Picard step past `v_k`, so the stopping test bounds the residual at
`v_k` and not at `v`: the residual at `v` is, to first order, `Δt/2` times the Jacobian of the
vector field applied to the residual at `v_k`, and in a stiff step it can exceed `abstol`.
After the solve, column 2 of `dv_history` takes column 1, and column 1 the vector field at `v`.
`abstol` and `reltol` are the `f_abstol` and `f_reltol` of the `GeometricSolvers.Options`
stopping test (with `x_abstol = x_reltol = 0`, `rate_test = false` and `roundoff = false`).
`maxiters` is the step budget: the solve evaluates the residual at the guess and takes
`maxiters - 1` outer iterations, its `max_iterations`. A `Fallback` of `m` members runs each
member from the guess with `fld(maxiters - 1, m)` iterations, so a larger `maxiters` never gives
a member fewer; the default `method` has two members, so the default `maxiters` gives each 499.

`method` is any `GeometricSolvers` nonlinear method. The default is
`GeometricSolvers.Fallback(GeometricSolvers.Anderson(4), GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 8; c_s = 0.01, M_alpha = 1e4))`.
The model `mlb` keeps the preallocated solver workspace for the default method and the element
type of its particles, and the cache of `mlb` for the element type of `vn` keeps the work arrays
of the vector field. A step with `ti ≥ 4` and the default method allocates nothing when `vn` has
the element type of the particles of `mlb`; the guess of the first three steps allocates, and a
custom `method` or a `vn` of another element type builds a solver on each call.

A solve that does not return `GeometricSolvers.SUCCESS` throws an `ErrorException` with the
return code, the residual and the iteration count. An exception of the model, such as the
`DomainError` of a particle that leaves the velocity domain, reaches the caller unchanged, with
one exception: the residual at a trial point where the model throws a `DomainError` is `NaN`.
A globalization of `GeometricSolvers` (a line search, the dogleg, Levenberg–Marquardt) then
shortens the step; `Picard`, `Anderson` and `Broyden` stop with `GeometricSolvers.NONFINITE`,
and a `Fallback`, such as the default `method`, then runs its next member. A solve that does not
return `GeometricSolvers.SUCCESS` after such a trial throws the last `DomainError` of its trials
in place of the `ErrorException`. The field at the returned `v` is evaluated without this, so a
`v` outside the domain throws the `DomainError` of the model.

Throws a `DimensionMismatch` when `v` and `vn` differ in length, when `vn` or `vn_minus_one` has
another length than the particle count of `mlb`, or when `dv_history` does not have one row per
particle and two columns. Throws an `ArgumentError` when `v` shares memory with `vn`,
`vn_minus_one` or `dv_history`, or when `vn` or `vn_minus_one` shares memory with `dv_history`.
Each check runs before the step writes to any argument.
"""
function Picard_iterate_over_particles!(v::AbstractArray{ST}, vn::AbstractArray{ST},
        vn_minus_one::AbstractArray{ST}, dv_history, ti, t, Δt, abstol, reltol,
        mlb::MetriplecticLenardBernstein; maxiters::Int = 1000,
        method = _MLB_DEFAULT_METHOD) where {ST}
    length(v) == length(vn) || throw(DimensionMismatch(
        "the output `v` has $(length(v)) entries and `vn` has $(length(vn))"))
    N = size(mlb.distribution.particles.v, 2)
    length(vn) == N || throw(DimensionMismatch(
        "`vn` has $(length(vn)) entries and the model has $(N) particles"))
    length(vn_minus_one) == N || throw(DimensionMismatch(
        "`vn_minus_one` has $(length(vn_minus_one)) entries and the model has $(N) particles"))
    size(dv_history) == (N, 2) || throw(DimensionMismatch(
        "`dv_history` has size $(size(dv_history)) and the model has $(N) particles"))
    Base.mightalias(v, vn) && throw(ArgumentError("the output `v` shares memory with `vn`"))
    Base.mightalias(v, vn_minus_one) &&
        throw(ArgumentError("the output `v` shares memory with `vn_minus_one`"))
    Base.mightalias(v, dv_history) &&
        throw(ArgumentError("the output `v` shares memory with `dv_history`"))
    Base.mightalias(vn, dv_history) &&
        throw(ArgumentError("`vn` shares memory with `dv_history`"))
    Base.mightalias(vn_minus_one, dv_history) &&
        throw(ArgumentError("`vn_minus_one` shares memory with `dv_history`"))

    cached = method === _MLB_DEFAULT_METHOD && mlb.picard isa MLBPicard{ST}
    domain_error = cached ? mlb.picard.domain_error :
                   Ref{Union{Nothing, DomainError}}(nothing)
    domain_error[] = nothing
    params = (dist = mlb.distribution, ent = mlb.entropy, vn = vn, Δt = Δt, mlb = mlb,
        domain_error = domain_error)

    # use Hermite extrapolation to get an initial guess
    if ti ≥ 4
        extrapolate!(t - 2Δt, vn_minus_one, view(dv_history, :, 2), t - Δt, vn,
            view(dv_history, :, 1), t, v, HermiteExtrapolation())
    else
        _mlb_startup_guess!(v, vn, t, Δt, params, mlb)
    end

    options = _mlb_options(ST, abstol, reltol, _member_iterations(method, maxiters))
    xsol, status = if cached
        _run_solve!(mlb.picard.solver, v, params, options)
    else
        _run_solve!(_mlb_solver(zeros(ST, N), method, options), v, params, options)
    end

    # A failed solve that met a trial outside the domain raises the last `DomainError` it met.
    if status.code !== GeometricSolvers.SUCCESS
        domain_error[] === nothing || throw(domain_error[])
        error("the Picard solve of the metriplectic Lenard–Bernstein step did not converge " *
              "($(status.code)): residual = $(status.fnorm), iterations = $(status.iterations)")
    end

    # Accept the fixed-point update `vn + Δt v̇((vn + v_k)/2)` at the accepted iterate `v_k`, as
    # the Landau solvers do; column 1 of `dv_history` holds the midpoint field until it takes the
    # field at `v`.
    v_midpoint = mlb.cache[ST].v
    v_midpoint .= (vn .+ xsol) ./ 2
    @views dv_history[:, 2] .= dv_history[:, 1]
    v̇_midpoint = view(dv_history, :, 1)
    collisional_vectorfield!(v̇_midpoint, v_midpoint, mlb)
    v .= vn .+ Δt .* v̇_midpoint
    collisional_vectorfield!(v̇_midpoint, v, mlb)

    return v
end

"""
    Picard_iterate_over_particles(dv, vn, vn_minus_one, dv_history, ti, t, Δt, m, β, abstol,
        reltol, mlb::MetriplecticLenardBernstein; maxiters = 1000, method = nothing)

The step of [`Picard_iterate_over_particles!`](@ref) into a new vector, which it returns.
When `method` is `nothing`, it uses `GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = β), m)`
for `m ≥ 1` and `GeometricSolvers.Picard(; damping = β)` for `m == 0`. `dv` is ignored.
"""
function Picard_iterate_over_particles(dv::AbstractArray{ST}, vn::AbstractArray{ST},
        vn_minus_one::AbstractArray{ST}, dv_history, ti, t, Δt, m, β,
        abstol, reltol, mlb::MetriplecticLenardBernstein;
        maxiters::Int = 1000, method = nothing) where {ST}
    chosen = if method !== nothing
        method
    elseif m == 0
        GeometricSolvers.Picard(; damping = β)
    else
        GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = β), m)
    end
    Picard_iterate_over_particles!(similar(vn), vn, vn_minus_one, dv_history, ti, t, Δt,
        abstol, reltol, mlb; maxiters = maxiters, method = chosen)
end
