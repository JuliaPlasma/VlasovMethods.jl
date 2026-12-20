struct CollisionEntropy{XD, VD, DT <: DistributionFunction{<:Any, XD, VD}} <: Entropy
    distribution::DT

    function CollisionEntropy(dist::DistributionFunction{<:Any, XD, VD}) where {XD, VD}
        new{XD, VD, typeof(dist)}(dist)
    end
end

distribution(ent::CollisionEntropy) = ent.distribution

# `_collision_entropy_sum!` has one method per velocity dimensionality, because the two
# quadratures report their grid differently and must not be conflated: a `SplineQuadrature`
# returns the nodes as a plain vector, a `TensorProductQuadrature` as a tuple of per-axis
# vectors. Splatting the former into `Iterators.product` produces one point of as many
# components as there are nodes.
@doc raw"""
    (ent::CollisionEntropy)()

The discrete entropy

```math
S_h = \int_\Omega f_s \, \log |f_s| \, dv = \frac{1}{2} \int_\Omega f_s \, \log (f_s^2) \, dv ,
```

`eq:disc_entropy` of the Landau and Lenard-Bernstein metriplectic manuscripts, evaluated on the
Gauß-Legendre grid the spline basis already carries, in any number of velocity dimensions.

``S_h`` is the H-functional of the manuscripts' ``S = \int f \log f``: it decreases under the
collision operators. ``\log |f_s|`` equals ``\log (f_s)`` where ``f_s > 0``, and stays
defined where the ``L^2`` projection of a particle distribution undershoots below zero. A node
where ``f_s`` is zero or not finite throws a `DomainError`, because ``\log |f_s|`` is undefined
there.

The spline is evaluated at each node into one buffer per velocity axis, which holds the values
of the basis functions that are nonzero at a point and which a call allocates once. The buffers
take the type of the spline's point evaluation, the promotion that SimpleSplines gives to the
basis, the coefficients and the node, so that the value equals the sum of the point
evaluations `sdist.spline(v)` at the nodes.
"""
function (ent::CollisionEntropy)()
    sdist = ent.distribution
    # SimpleSplines gives the type of the point evaluation by a rule that is not public, so the
    # type is read from one evaluation at a node.
    R = typeof(sdist.spline(_first_node(ent)))
    return _collision_entropy_sum!(_local_buffers(sdist.basis, R), ent)
end

function _first_node(ent::CollisionEntropy{XD, 1}) where {XD}
    first(quadrature_nodes(ent.distribution.quadrature))
end
function _first_node(ent::CollisionEntropy)
    map(first, quadrature_nodes(ent.distribution.quadrature))
end

# The element types of the nodes, one per velocity axis.
function _node_types(ent::CollisionEntropy{XD, 1}) where {XD}
    (eltype(quadrature_nodes(ent.distribution.quadrature)),)
end
function _node_types(ent::CollisionEntropy)
    map(eltype, quadrature_nodes(ent.distribution.quadrature))
end

# S_h of `ent` with the buffers `values` of a model's cache, which the `entropy_value` of a
# particle model passes, so that it allocates nothing. The cache's buffers serve where they, the
# coefficients and the nodes, which the quadrature gives in the type of the basis, have one
# element type, which is then the type of the point evaluation too. Otherwise, as for a
# `Float32` state on a `Float64` basis, the entropy takes buffers of its own.
function _collision_entropy!(values, ent::CollisionEntropy)
    sdist = ent.distribution
    T = eltype(sdist)
    one_type = values isa _buffer_type(T, typeof(sdist.basis)) &&
               all(==(T), _node_types(ent))
    one_type || return ent()
    return _collision_entropy_sum!(values, ent)
end

# S_h of `ent`, with the spline evaluated into `values`, the per-axis buffers of
# `_local_buffers` in the type of the point evaluation.
function _collision_entropy_sum!(values, ent::CollisionEntropy{XD, 1}) where {XD}
    sdist = ent.distribution
    q = sdist.quadrature
    fs = sdist.spline
    x = quadrature_nodes(q)
    w = quadrature_weights(q)

    S = zero(promote_type(eltype(sdist), eltype(w), eltype(values)))
    for r in eachindex(x)
        f = _spline_point_value!(values, fs.basis, fs.coefficients, x[r])
        _check_log_defined(f, x[r])
        S += w[r] * f * log(abs(f))
    end
    return S
end

function _collision_entropy_sum!(values, ent::CollisionEntropy{XD, VD}) where {XD, VD}
    sdist = ent.distribution
    q = sdist.quadrature
    fs = sdist.spline
    X = quadrature_nodes(q)
    W = quadrature_weights(q)

    S = zero(promote_type(eltype(sdist), map(eltype, W)..., eltype(first(values))))
    for idx in CartesianIndices(map(length, X))
        pt = ntuple(k -> X[k][idx[k]], VD)
        f = evaluate!(values, fs.basis, fs.coefficients, pt)
        _check_log_defined(f, pt)
        S += prod(ntuple(k -> W[k][idx[k]], VD)) * f * log(abs(f))
    end
    return S
end

# log|f| is -Inf where f is zero and undefined where f is not finite; every other value, a
# negative one included, has a finite logarithm. `CollisionEntropy` and `compute_J!` sample
# log|f_s| at the quadrature nodes and refuse such a node.
function _check_log_defined(f, v)
    (f != 0 && isfinite(f)) || throw(DomainError(f,
        "the projected distribution is zero or not finite at v = $(v), so " *
        "log|f_s| is undefined there"))
    return nothing
end

# The value at `x` of the spline `c` on the basis `b`, with the buffer `values`: the sum of
# `SimpleSplines._evaluate_block!` in the same order, so the same value to the last bit, without
# the buffer that the point evaluation allocates. On a `Dirichlet` or `Neumann` basis the block
# of an end cell reaches past the basis, and those terms are skipped.
#
# `_spline_value!` rounds the node to the float type of `values` first, as `compute_J!` samples
# the spline with a cache's buffers. `_spline_point_value!` takes the node as it is, in buffers of
# the type of the point evaluation, and converts each term as `_evaluate_block!` does, so it
# equals the point evaluation of the spline at `x` also where the basis and the coefficients
# differ in type.
function _spline_value!(values, b, c, x)
    PT = typeof(eps(zero(eltype(values))))
    j₀ = evaluate_all!(values, b, PT(x), 0)
    s = zero(eltype(values))
    for t in eachindex(values)
        j = basis_index(b, j₀ + t - 1)
        1 ≤ j ≤ nbasis(b) || continue
        s += values[t] * c[j]
    end
    return s
end

function _spline_point_value!(values, b, c, x)
    j₀ = evaluate_all!(values, b, x, 0)
    s = zero(eltype(values))
    for t in eachindex(values)
        j = basis_index(b, j₀ + t - 1)
        1 ≤ j ≤ nbasis(b) || continue
        s += convert(eltype(values), values[t] * c[j])
    end
    return s
end

# Caches that hold the `compute_J!` quadrature buffers (`sdist`, `g`, `values`, and `rhs` in 1D or
# `Jc`/`work` in `VD > 1`). Subtyping `EntropyCache` lets `compute_J!` reject caches that lack
# those buffers at dispatch instead of throwing `FieldError` mid-call.
abstract type EntropyCache{T} <: Cache{T} end

@noinline function _throw_foreign_cache_quadrature(f::Symbol)
    throw(ArgumentError("$(f): `sdist` does not share the quadrature of the cache's spline " *
                        "distribution"))
end

@noinline function _throw_compute_J_size_mismatch(got, expected)
    throw(DimensionMismatch("compute_J!: J has size $(got), expected $(expected)"))
end

@doc raw"""
    compute_J!(J, sdist, cache::EntropyCache)

The vector
``\mathbb{L}_k = \sum_i \mathbb{M}^{-1}_{ik} \int \varphi_i \, (1 + \log |f_s|) \, dv`` of
`eq:defn_Lk` of the Landau and Lenard-Bernstein metriplectic manuscripts, which is the ``L^2``
projection of ``1 + \log |f_s|`` onto the spline basis of `sdist`, in one or several velocity
dimensions.

``\log |f_s| = \frac{1}{2} \log (f_s^2)`` stays defined where the ``L^2`` projection of a particle
distribution undershoots below zero. A quadrature node where ``f_s`` is zero or not finite throws
a `DomainError`.

Uses the work arrays of `cache` so that a call allocates nothing. Throws an `ArgumentError` when
`sdist` does not share the quadrature of `cache.sdist` or when `J` is not 1-based indexed, and a
`DimensionMismatch` when `size(J) != (nbasis(sdist.basis),)`.
"""
function compute_J!(
        J::AbstractArray, sdist::SplineDistribution{T, XD, 1}, cache::EntropyCache) where {
        T, XD}
    sdist.quadrature === cache.sdist.quadrature ||
        _throw_foreign_cache_quadrature(:compute_J!)
    expected = (nbasis(sdist.basis),)
    size(J) == expected || _throw_compute_J_size_mismatch(size(J), expected)
    Base.require_one_based_indexing(J)
    q = sdist.quadrature
    fs = sdist.spline
    x = quadrature_nodes(q)
    w = quadrature_weights(q)
    g = cache.g
    values = cache.values
    PT = typeof(eps(zero(T)))

    for r in eachindex(x, w)
        f = _spline_value!(values, fs.basis, fs.coefficients, x[r])
        _check_log_defined(f, x[r])
        g[r] = PT(w[r]) * (one(f) + log(abs(f)))
    end

    mul!(cache.rhs, basis_values(q, 0), g)
    mass_solve!(J, mass_operator(sdist), cache.rhs)
    return J
end

function compute_J!(
        J::AbstractArray, sdist::SplineDistribution{T, XD, VD}, cache::EntropyCache) where {
        T, XD, VD}
    sdist.quadrature === cache.sdist.quadrature ||
        _throw_foreign_cache_quadrature(:compute_J!)
    expected = (length(cache.Jc),)
    size(J) == expected || _throw_compute_J_size_mismatch(size(J), expected)
    Base.require_one_based_indexing(J)
    q = sdist.quadrature
    fs = sdist.spline
    X = quadrature_nodes(q)
    g = cache.g
    values = cache.values
    PT = typeof(eps(zero(T)))

    for (r, pt) in enumerate(Iterators.product(X...))
        f = evaluate!(values, fs.basis, fs.coefficients, map(PT, pt))
        _check_log_defined(f, pt)
        g[r] = one(f) + log(abs(f))
    end

    l2_projection!(cache.Jc, q, g, cache.work)
    copyto!(J, cache.Jc)
    return J
end
