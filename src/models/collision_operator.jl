
abstract type CollisionOperator <: VlasovModel end

distribution(model::CollisionOperator) = model.distribution
entropy(model::CollisionOperator) = model.entropy

# The particles, spline and work arrays of a non-metriplectic Lenard–Bernstein right-hand side in
# the element type `T` of a state: `rhs`, the load vector of the projection, and `values`, the
# basis functions that are non-zero at one point, which the projection and each point evaluation
# of the spline use in turn. A cache belongs to one task: two tasks that evaluate at once on one
# cache share its buffers.
struct LenardBernsteinCache{
    T, PT <: ParticleDistribution, ST <: SplineDistribution{T}, VT} <: Cache{T}
    pdist::PT
    sdist::ST

    rhs::Vector{T}
    values::VT

    function LenardBernsteinCache{T}(pdist, sdist) where {T}
        values = _local_buffers(sdist.basis, T)
        new{T, typeof(pdist), typeof(sdist), typeof(values)}(
            pdist, sdist, zeros(T, nbasis(sdist.basis)), values)
    end
end

function LenardBernsteinCache(
        pdist::ParticleDistribution{T}, sdist::SplineDistribution{T}) where {T}
    LenardBernsteinCache{T}(pdist, sdist)
end

@collision_cache LenardBernsteinCache buffers

@noinline function _throw_vf_size_mismatch(name, got, expected)
    throw(DimensionMismatch("collisional_vectorfield!: $(name) has size $(got), expected $(expected)"))
end

@noinline function _throw_vf_empty(sz)
    throw(DomainError(sz, "collisional_vectorfield!: velocity array must not be empty"))
end

@noinline function _throw_vf_alias()
    throw(ArgumentError("collisional_vectorfield!: output `v̇` must not alias input `v`"))
end

@noinline function _throw_vf_unsupported_vdim(model)
    throw(ArgumentError(
        "collisional_vectorfield!: $(nameof(typeof(model))) supports only 1D velocity " *
        "spaces, got VD = $(vdim(model.distribution))"))
end

# Validate output and input shapes, indexing, and aliasing before any projection or mutation of `v̇`.
function _check_vectorfield_dims(v̇, v, model::CollisionOperator)
    size(v̇) == size(v) || _throw_vf_size_mismatch(:v̇, size(v̇), size(v))
    isempty(v) && _throw_vf_empty(size(v))
    VD = vdim(model.distribution)
    N = size(model.distribution.particles.v, 2)
    expected = VD == 1 ? (N,) : (VD, N)
    size(v) == expected || _throw_vf_size_mismatch(:v, size(v), expected)
    Base.require_one_based_indexing(v̇, v)
    Base.mightalias(v̇, v) && _throw_vf_alias()
    return nothing
end

# ODEProblem right-hand-side adapter for `GeometricIntegrator`, dispatching to the unified
# 3-argument `collisional_vectorfield!`.
function _collision_ode_rhs!(v̇, t, q, params)
    return collisional_vectorfield!(v̇, q, params.model)
end

# Mutable state array of a collision operator: a 1D view of row 1 for 1V particle distributions
# and the `VD × N` velocity matrix for multi-dimensional particle distributions.
_state_array(dist::ParticleDistribution{<:Any, <:Any, 1}) = view(dist.particles.v, 1, :)
_state_array(dist::ParticleDistribution) = dist.particles.v
state_array(model::CollisionOperator) = _state_array(model.distribution)

@noinline function _throw_weight(i, wi)
    throw(ArgumentError("the weight of particle $i is $wi; the collision bracket divides by " *
                        "the weights, which must be positive and finite"))
end
function _check_weights(w)
    i = findfirst(x -> !(isfinite(x) && x > 0), w)
    isnothing(i) || _throw_weight(i, w[i])
    return nothing
end

@noinline function _throw_dg_size_mismatch(name, got, expected)
    throw(DimensionMismatch("$name has size $got, expected $expected"))
end

# Generic dispatch hooks for metriplectic discrete-gradient and midpoint collision stepping.
_supports_discrete_gradient(::CollisionOperator) = false
_validate_accepted_state!(state, ::CollisionOperator) = nothing
_check_step_model(::CollisionOperator) = nothing
_model_dg_solver(::CollisionOperator) = nothing
function _check_dg_size(name, a, model::CollisionOperator)
    expected = size(state_array(model))
    size(a) == expected || _throw_dg_size_mismatch(name, size(a), expected)
    return nothing
end
