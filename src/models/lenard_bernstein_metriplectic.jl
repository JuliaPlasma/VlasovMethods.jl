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
    m::VT
    ∇̄S::VT
    f::VT

    rhs::RT
    g::GT
    values::BT
    ders::BT
    Jc::RT
    work::WT
    mwork::MWT

    x0::Vector{T}
    last_x::Vector{T}

    function MLBCache{T}(
            pdist::ParticleDistribution, sdist::SplineDistribution{T, <:Any, 1}) where {T}
        M = length(sdist)
        N = size(pdist.particles.v, 2)

        v = zeros(T, N)
        J = zeros(T, M)
        dS = zeros(T, N)
        m = zeros(T, N)
        ∇̄S = zeros(T, N)
        f = zeros(T, N)

        rhs = zeros(T, M)
        g = zeros(T, length(quadrature_nodes(sdist.quadrature)))
        values = _local_buffers(sdist.basis, T)
        ders = _local_buffers(sdist.basis, T)
        Jc = zeros(T, M)

        new{T, typeof(pdist), typeof(sdist), Vector{T}, Vector{T}, Vector{T},
            typeof(values), Nothing, Nothing}(
            pdist, sdist, v, J, dS, m, ∇̄S, f, rhs, g, values, ders, Jc, nothing, nothing,
            Vector{T}(undef, N), Vector{T}(undef, N))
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
        m = zeros(T, VD, N)
        ∇̄S = zeros(T, VD, N)
        f = zeros(T, VD, N)

        rhs = zeros(T, size(sdist))
        g = zeros(T, quadrature_grid_size(q)...)
        values = _local_buffers(sdist.basis, T)
        ders = _local_buffers(sdist.basis, T)
        Jc = zeros(T, size(sdist))
        work = contract_workspace(q, T)
        mwork = mass_workspace(mass_operator(sdist), T)

        new{T, typeof(pdist), typeof(sdist), Matrix{T}, Array{T, VD}, Array{T, VD},
            typeof(values), typeof(work), typeof(mwork)}(
            pdist, sdist, v, J, dS, m, ∇̄S, f, rhs, g, values, ders, Jc, work, mwork,
            Vector{T}(undef, VD * N), Vector{T}(undef, VD * N))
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
    MetriplecticLenardBernstein(distribution, entropy; ν = one(eltype(distribution)),
        bracket = DoughertyBracket())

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

The vector field `collisional_vectorfield!`, [`discrete_gradient_step!`](@ref), and
[`CollisionIntegrator`](@ref) (with [`MidpointScheme`](@ref) or
[`DiscreteGradientScheme`](@ref)) support arbitrary velocity dimensions ``d \ge 1``.
"""
struct MetriplecticLenardBernstein{
    D, XD, VD, DT <: DistributionFunction{<:Any, XD, VD}, ET <: Entropy, CT <: CacheDict,
    ST, BT <: LenardBernsteinBracket} <: CollisionOperator
    distribution::DT
    entropy::ET
    ν::D

    cache::CT
    solver::ST
    bracket::BT

    function MetriplecticLenardBernstein(
            dist::ParticleDistribution{<:Any, XD, VD}, ent::Entropy; ν::D = one(eltype(dist)),
            bracket::LenardBernsteinBracket = DoughertyBracket()) where {
            D, XD, VD}
        sdist = ent.distribution
        (xdim(sdist), vdim(sdist)) == (XD, VD) ||
            _throw_mlb_dimension_mismatch((XD, VD), (xdim(sdist), vdim(sdist)))
        cache = CacheDict(MLBCache(dist, sdist))
        solver = _dg_solver(eltype(dist.particles.v), length(dist.particles.v))
        new{D, XD, VD, typeof(dist), typeof(ent), typeof(cache), typeof(solver),
            typeof(bracket)}(dist, ent, ν, cache, solver, bracket)
    end

    function MetriplecticLenardBernstein(
            dist::DT, ent::ET, ν::D, cache::CT, solver::ST,
            bracket::BT) where {D, XD, VD, DT <: DistributionFunction{<:Any, XD, VD},
            ET <: Entropy, CT <: CacheDict, ST, BT <: LenardBernsteinBracket}
        new{D, XD, VD, DT, ET, CT, ST, BT}(dist, ent, ν, cache, solver, bracket)
    end
end

const _ParticleMLB{VD} = MetriplecticLenardBernstein{
    <:Any, <:Any, VD, <:ParticleDistribution}
const _AnyParticleMLB = MetriplecticLenardBernstein{
    <:Any, <:Any, <:Any, <:ParticleDistribution}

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

# Throws where the workspace `x`, named `name`, shares memory with `dS`, `v`, `J` or `w`.
function _check_dS_workspace(x, name, dS, v, J, w)
    Base.mightalias(x, dS) && _throw_dS_workspace_alias(name, :dS)
    Base.mightalias(x, v) && _throw_dS_workspace_alias(name, :v)
    Base.mightalias(x, J) && _throw_dS_workspace_alias(name, :J)
    Base.mightalias(x, w) && _throw_dS_workspace_alias(name, :w)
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
non-1-based indexing, when `dS` aliases `v`, `J`, or the particle weights `w`, or when an
evaluation buffer aliases `dS`, `v`, `J`, `w`, or another evaluation buffer, before writing to
`dS`.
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
    Base.mightalias(dS, w) && _throw_dS_alias(:w)
    _check_dS_workspace(buf, :buf, dS, v, J, w)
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
    Base.mightalias(dS, w) && _throw_dS_alias(:w)
    for k in 1:VD
        _check_dS_workspace(vals[k], (:vals, k), dS, v, J, w)
        _check_dS_workspace(ders[k], (:ders, k), dS, v, J, w)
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
        ::_ParticleMLB{1}) where {ST}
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
        ::_ParticleMLB{VD}) where {ST, VD}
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
        v̇, v, dS, mlb::_ParticleMLB{VD}) where {VD}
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

# The bracket action `𝕃 dS` of the model's bracket at velocities `v` for the entropy gradient `dS`,
# without the collision frequency `ν`, written into `v̇`.
function _metriplectic_bracket!(
        v̇::AbstractVector, v::AbstractVector{ST}, dS::AbstractVector,
        mlb::_ParticleMLB{1}) where {ST}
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
    return v̇
end

function _metriplectic_bracket!(
        v̇::AbstractMatrix, v::AbstractMatrix{ST}, dS::AbstractMatrix,
        mlb::_ParticleMLB{VD}) where {ST, VD}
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
    return v̇
end

function _metriplectic_bracket!(v̇::AbstractArray, v::AbstractArray, dS::AbstractArray,
        mlb::_AnyParticleMLB)
    _check_metriplectic_dims(v̇, v, dS, mlb)
end

function apply_bracket!(v̇::AbstractArray, v::AbstractArray, dS::AbstractArray,
        mlb::_AnyParticleMLB)
    return _metriplectic_bracket!(v̇, v, dS, mlb)
end

# The velocity field `ν 𝕃 dS` of the model's bracket at the velocities `v`, for the entropy
# gradient `dS`, written into `v̇`.
function metriplectic_rhs!(v̇::AbstractArray, v::AbstractArray, dS::AbstractArray,
        mlb::_AnyParticleMLB)
    _metriplectic_bracket!(v̇, v, dS, mlb)
    # Scale by the collision frequency, as every other collision model here does.
    v̇ .*= mlb.ν
    return v̇
end

@noinline function _throw_mlb_grad_alias(fn::Symbol, out::Symbol, inp::Symbol)
    throw(ArgumentError("$(fn): output `$(out)` must not alias input `$(inp)`"))
end

function _check_mlb_state_size(
        name::Symbol, a, mlb::_ParticleMLB{VD}) where {VD}
    N = size(mlb.distribution.particles.v, 2)
    expected = VD == 1 ? (N,) : (VD, N)
    size(a) == expected || _throw_dg_size_mismatch(name, size(a), expected)
    return nothing
end

_supports_discrete_gradient(::_AnyParticleMLB) = true
function _check_dg_size(name, a, mlb::_AnyParticleMLB)
    _check_mlb_state_size(name, a, mlb)
end
_dg_node_buffer(mlb::_AnyParticleMLB, ::Type{T}) where {T} = mlb.cache[T].v
_dg_grad_buffer(mlb::_AnyParticleMLB, ::Type{T}) where {T} = mlb.cache[T].dS
_model_dg_solver(mlb::_AnyParticleMLB) = mlb.solver
function _check_step_model(mlb::_AnyParticleMLB)
    _check_weights(view(mlb.distribution.particles.w, 1, :))
end

function entropy_value(v::AbstractArray{T},
        mlb::_ParticleMLB{1}) where {T}
    _check_mlb_state_size(:v, v, mlb)
    Base.require_one_based_indexing(v)
    cache = mlb.cache[T]
    _projection!(cache.rhs, cache.values, v, mlb.distribution, cache.sdist)
    return _collision_entropy!(cache.values, CollisionEntropy(cache.sdist))
end

function entropy_value(v::AbstractArray{T},
        mlb::_ParticleMLB{VD}) where {T, VD}
    _check_mlb_state_size(:v, v, mlb)
    Base.require_one_based_indexing(v)
    cache = mlb.cache[T]
    _projection!(cache.rhs, cache.values, cache.mwork, v, mlb.distribution, cache.sdist)
    return _collision_entropy!(cache.values, CollisionEntropy(cache.sdist))
end

function entropy_gradient!(∇S::AbstractArray, v::AbstractArray{T},
        mlb::_ParticleMLB{1}) where {T}
    _check_mlb_state_size(:v, v, mlb)
    _check_mlb_state_size(:∇S, ∇S, mlb)
    Base.require_one_based_indexing(∇S, v)
    Base.mightalias(∇S, v) && _throw_mlb_grad_alias(:entropy_gradient!, :∇S, :v)
    cache = mlb.cache[T]
    sdist = cache.sdist
    _projection!(cache.rhs, cache.values, v, mlb.distribution, sdist)
    compute_J!(cache.J, sdist, cache)
    compute_dS!(∇S, cache.values, cache.J, v, sdist, mlb.distribution)
    return ∇S
end

function entropy_gradient!(∇S::AbstractArray, v::AbstractArray{T},
        mlb::_ParticleMLB{VD}) where {T, VD}
    _check_mlb_state_size(:v, v, mlb)
    _check_mlb_state_size(:∇S, ∇S, mlb)
    Base.require_one_based_indexing(∇S, v)
    Base.mightalias(∇S, v) && _throw_mlb_grad_alias(:entropy_gradient!, :∇S, :v)
    cache = mlb.cache[T]
    sdist = cache.sdist
    _projection!(cache.rhs, cache.values, cache.mwork, v, mlb.distribution, sdist)
    compute_J!(cache.J, sdist, cache)
    compute_dS!(∇S, cache.values, cache.ders, cache.J, v, sdist, mlb.distribution)
    return ∇S
end

function _validate_accepted_state!(v::AbstractArray{T},
        mlb::_ParticleMLB{1}) where {T}
    cache = mlb.cache[T]
    _projection!(cache.rhs, cache.values, v, mlb.distribution, cache.sdist)
    return nothing
end

function _validate_accepted_state!(v::AbstractArray{T},
        mlb::_ParticleMLB{VD}) where {T, VD}
    cache = mlb.cache[T]
    _projection!(cache.rhs, cache.values, cache.mwork, v, mlb.distribution, cache.sdist)
    return nothing
end

@noinline function _throw_vf_cache_alias()
    throw(ArgumentError(
        "collisional_vectorfield!: output `v̇` must not alias the entropy gradient `dS` of the cache"))
end

@noinline function _throw_vf_cache_buffer_alias(arg::Symbol, buf::Symbol)
    throw(ArgumentError(
        "collisional_vectorfield!: `$(arg)` must not alias cache buffer `$(buf)`"))
end

function _check_vf_local_alias(v̇, v, buf::AbstractVector, name::Symbol)
    Base.mightalias(v̇, buf) && _throw_vf_cache_buffer_alias(:v̇, name)
    Base.mightalias(v, buf) && _throw_vf_cache_buffer_alias(:v, name)
    return nothing
end

function _check_vf_local_alias(v̇, v, bufs::NTuple{VD, AbstractVector},
        name::Symbol) where {VD}
    for k in 1:VD
        Base.mightalias(v̇, bufs[k]) && _throw_vf_cache_buffer_alias(:v̇, name)
        Base.mightalias(v, bufs[k]) && _throw_vf_cache_buffer_alias(:v, name)
    end
    return nothing
end

function _check_vf_cache_alias(v̇, v, cache::MLBCache)
    Base.mightalias(v̇, cache.dS) && _throw_vf_cache_alias()
    Base.mightalias(v, cache.dS) && _throw_vf_cache_buffer_alias(:v, :dS)
    Base.mightalias(v̇, cache.rhs) && _throw_vf_cache_buffer_alias(:v̇, :rhs)
    Base.mightalias(v, cache.rhs) && _throw_vf_cache_buffer_alias(:v, :rhs)
    Base.mightalias(v̇, cache.J) && _throw_vf_cache_buffer_alias(:v̇, :J)
    Base.mightalias(v, cache.J) && _throw_vf_cache_buffer_alias(:v, :J)
    Base.mightalias(v̇, cache.g) && _throw_vf_cache_buffer_alias(:v̇, :g)
    Base.mightalias(v, cache.g) && _throw_vf_cache_buffer_alias(:v, :g)
    Base.mightalias(v̇, cache.Jc) && _throw_vf_cache_buffer_alias(:v̇, :Jc)
    Base.mightalias(v, cache.Jc) && _throw_vf_cache_buffer_alias(:v, :Jc)
    Base.mightalias(v̇, cache.sdist.coefficients) &&
        _throw_vf_cache_buffer_alias(:v̇, :coefficients)
    Base.mightalias(v, cache.sdist.coefficients) &&
        _throw_vf_cache_buffer_alias(:v, :coefficients)
    _check_vf_local_alias(v̇, v, cache.values, :values)
    _check_vf_local_alias(v̇, v, cache.ders, :ders)
    return nothing
end

function collisional_vectorfield!(v̇::AbstractArray, v::AbstractArray{ST},
        mlb::_ParticleMLB{1}) where {ST}
    _check_vectorfield_dims(v̇, v, mlb)
    cache = mlb.cache[ST]
    _check_vf_cache_alias(v̇, v, cache)
    sdist = cache.sdist

    _projection!(cache.rhs, cache.values, v, mlb.distribution, sdist)
    compute_J!(cache.J, sdist, cache)
    compute_dS!(cache.dS, cache.values, cache.J, v, sdist, mlb.distribution)
    metriplectic_rhs!(v̇, v, cache.dS, mlb)
    return v̇
end

function collisional_vectorfield!(v̇::AbstractArray, v::AbstractArray{ST},
        mlb::_ParticleMLB{VD}) where {ST, VD}
    _check_vectorfield_dims(v̇, v, mlb)
    cache = mlb.cache[ST]
    _check_vf_cache_alias(v̇, v, cache)
    sdist = cache.sdist

    _projection!(cache.rhs, cache.values, cache.mwork, v, mlb.distribution, sdist)
    compute_J!(cache.J, sdist, cache)
    compute_dS!(cache.dS, cache.values, cache.ders, cache.J, v, sdist, mlb.distribution)
    metriplectic_rhs!(v̇, v, cache.dS, mlb)
    return v̇
end
