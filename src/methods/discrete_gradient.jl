"""
    DiscreteGradient

The discrete gradients ``\\bar{\\nabla} S(v^0, v^1)`` of the entropy that
[`discrete_gradient_step!`](@ref) takes, each a method of `discrete_gradient!`. A discrete
gradient is defined by the two conditions of the Landau manuscript's `eq:disc_grad_props`:
``S(v^1) - S(v^0) = (v^1 - v^0) \\cdot \\bar{\\nabla} S(v^0, v^1)`` and
``\\bar{\\nabla} S(v, v) = \\nabla S(v)``. The package implements two of them: the
[`GonzalezGradient`](@ref), the manuscript's, and the [`AVFGradient`](@ref).
"""
abstract type DiscreteGradient end

@doc raw"""
    GonzalezGradient()

The Gonzalez discrete gradient, the Landau manuscript's choice in `eq:disc_grad_props`:

```math
\bar{\nabla} S(v^0, v^1) = \nabla S(\bar{v})
  + \frac{S(v^1) - S(v^0) - \Delta v \cdot \nabla S(\bar{v})}{|\Delta v|^2} \, \Delta v ,
\qquad \bar{v} = \frac{v^0 + v^1}{2} , \quad \Delta v = v^1 - v^0 ,
```

with the dot product and the norm over all entries of the state. It satisfies
``S(v^1) - S(v^0) = \Delta v \cdot \bar{\nabla} S`` to rounding. Where the computed
``|\Delta v|^2`` is zero it is ``\nabla S(\bar{v})``, without a division.
"""
struct GonzalezGradient <: DiscreteGradient end

@noinline function _throw_dg_alias(out::Symbol, inp::Symbol)
    throw(ArgumentError("discrete_gradient!: output `$(out)` must not alias input `$(inp)`"))
end

@noinline function _throw_dg_cache_alias(buf::Symbol, inp::Symbol)
    throw(ArgumentError("discrete_gradient!: cache buffer `$(buf)` must not alias input `$(inp)`"))
end

@noinline function _throw_dg_narrowing(outT, inT)
    throw(ArgumentError(
        "discrete_gradient!: output `∇̄S` of element type $(outT) cannot hold $(inT) values without narrowing"))
end

"""
    discrete_gradient!(∇̄S, v0, v1, model::CollisionOperator, ::GonzalezGradient)

The [`GonzalezGradient`](@ref) of the entropy `S_h` of a metriplectic `CollisionOperator`
`model` (such as [`PairwiseLandau`](@ref), particle or pure B-spline 1D/2D
[`MetriplecticLenardBernstein`](@ref), or pure B-spline 2D [`Landau`](@ref)) between the
states `v0` and `v1`, written into `∇̄S`. At `v1 == v0` it is `entropy_gradient!` at `v0`, bit
for bit. A call evaluates `∇S_h` at the midpoint and, where `v1 ≠ v0`, `S_h` at `v1` and `v0`
via `entropy_value`, which evaluates the spline into the buffers of the model's cache. A call
allocates nothing, for particle and pure B-spline models alike. Throws `DimensionMismatch` on
wrong shapes and `ArgumentError` on non-1-based indexing, a narrowing output element type, or
aliasing with inputs or model cache buffers.
"""
function discrete_gradient!(∇̄S::AbstractArray, v0::AbstractArray{T0},
        v1::AbstractArray{T1}, model::CollisionOperator, ::GonzalezGradient) where {T0, T1}
    return _gonzalez_gradient!(∇̄S, v0, v1, model, nothing)
end

# S_h(v0) of the Gonzalez gradient: evaluated where `S0` is `nothing`; else read from the `Ref`
# `S0`, which takes the value at its first evaluation, so that the residuals of one step, whose
# `v0` is the step's fixed `vⁿ`, evaluate S_h(vⁿ) at most once. A value of another type than the
# `Ref`'s, such as an entropy wider than the state, is not kept, so that it is not rounded.
_entropy_at_start(::Nothing, v0, model) = entropy_value(v0, model)
function _entropy_at_start(S0::Ref{Union{Nothing, T}}, v0::AbstractArray{T}, model) where {T}
    s = S0[]
    s === nothing || return s
    s = entropy_value(v0, model)
    s isa T && (S0[] = s)
    return s
end

# The Gonzalez gradient of `discrete_gradient!`, with S_h(v0) from `_entropy_at_start(S0, …)`.
function _gonzalez_gradient!(∇̄S::AbstractArray, v0::AbstractArray{T0},
        v1::AbstractArray{T1}, model::CollisionOperator, S0) where {T0, T1}
    T = promote_type(T0, T1)
    PT = typeof(eps(zero(T)))
    _check_dg_size(:∇̄S, ∇̄S, model)
    _check_dg_size(:v0, v0, model)
    _check_dg_size(:v1, v1, model)
    Base.require_one_based_indexing(∇̄S, v0, v1)
    promote_type(eltype(∇̄S), T) === eltype(∇̄S) || _throw_dg_narrowing(eltype(∇̄S), T)
    Base.mightalias(∇̄S, v0) && _throw_dg_alias(:∇̄S, :v0)
    Base.mightalias(∇̄S, v1) && _throw_dg_alias(:∇̄S, :v1)
    v̄ = _dg_node_buffer(model, T)
    Base.mightalias(∇̄S, v̄) && _throw_dg_alias(:∇̄S, :cache_v)
    Base.mightalias(v̄, v0) && _throw_dg_cache_alias(:cache_v, :v0)
    Base.mightalias(v̄, v1) && _throw_dg_cache_alias(:cache_v, :v1)
    v̄ .= (v0 .+ v1) ./ 2
    entropy_gradient!(∇̄S, v̄, model)

    scale = zero(T)
    for i in eachindex(v0, v1)
        a = abs(v1[i] - v0[i])
        if isnan(a) || a > scale
            scale = a
        end
    end
    scale < nextfloat(zero(PT)) && return ∇̄S

    n2_scaled = zero(T)
    Δv∇S = zero(T)
    for i in eachindex(v0, v1, ∇̄S)
        Δ = v1[i] - v0[i]
        Δs = Δ / scale
        n2_scaled += Δs * Δs
        Δv∇S += Δ * ∇̄S[i]
    end

    S1 = entropy_value(v1, model)
    c_scaled = ((S1 - _entropy_at_start(S0, v0, model) - Δv∇S) / n2_scaled) / scale
    for i in eachindex(v0, v1, ∇̄S)
        ∇̄S[i] += c_scaled * ((v1[i] - v0[i]) / scale)
    end
    return ∇̄S
end

# The `n`-point Gauß–Legendre rule on `[0, 1]`: the nodes in increasing order and the weights,
# in `Float64`, by Newton's method on the Legendre polynomial, which converges in a few
# iterations from the asymptotic position of each root.
function _gauss_legendre_rule(n::Int)
    ξ = zeros(Float64, n)
    ω = zeros(Float64, n)
    for i in 1:((n + 1) ÷ 2)
        z = cos(Float64(π) * (i - 0.25) / (n + 0.5))
        dP = one(Float64)
        for _ in 1:100
            P1, P2 = one(Float64), zero(Float64)
            for j in 1:n
                P3 = P2
                P2 = P1
                P1 = ((2j - 1) * z * P2 - (j - 1) * P3) / j
            end
            dP = n * (z * P1 - P2) / (z * z - 1)
            z1 = z
            z = z1 - P1 / dP
            # The last Newton step is the rounding of the root, so the stop is a few ulp of `z`.
            abs(z - z1) ≤ 4 * eps(z) && break
        end
        ξ[i] = -z
        ξ[n + 1 - i] = z
        ω[i] = 2 / ((1 - z * z) * dP * dP)
        ω[n + 1 - i] = ω[i]
    end
    return (ξ .+ 1) ./ 2, ω ./ 2
end

@doc raw"""
    AVFGradient(nq::Integer = 5)

The averaged-vector-field discrete gradient: the mean of the entropy gradient along the segment
between the two velocities,

```math
\bar{\nabla} S_h(v^0, v^1) = \int_0^1 \nabla S_h\big( (1 - \tau) \, v^0 + \tau \, v^1 \big) \,
  d\tau ,
```

taken by the `nq`-point Gauß–Legendre rule on ``[0, 1]``,

```math
\bar{\nabla} S_h(v^0, v^1) = \sum_{i = 1}^{nq} \omega_i \,
  \nabla S_h\big( v^0 + \tau_i \, \Delta v \big) , \qquad \Delta v = v^1 - v^0 ,
```

with the nodes ``\tau_i`` in increasing order and symmetric about ``1/2`` and the weights
``\omega_i > 0`` summing to one. The rule integrates ``\tau^k`` exactly for ``k \le 2nq - 1``,
because Gauß–Legendre of `nq` nodes is exact for polynomials of degree ``2nq - 1``; the
constructor computes it in `Float64` by Newton's method on the Legendre polynomial, once per
rule, and converts a node and a weight to the element type of the velocities at each use.

The identity ``S_h(v^1) - S_h(v^0) = \Delta v \cdot \bar{\nabla} S_h`` of the Landau
manuscript's `eq:disc_grad_props` holds to the quadrature error and not to rounding, because
``S_h`` is not a polynomial in the velocities, and the rounding of the sum does not bound that
error. The other condition, ``\bar{\nabla} S_h(v, v) = \nabla S_h(v)``, holds bit for bit: at
``v^1 = v^0`` a call evaluates ``\nabla S_h`` once, at ``v^0``. At `nq = 1` the single node is
``1/2``, so the rule is the midpoint gradient ``\nabla S_h \big( (v^0 + v^1)/2 \big)``.

# Cost

A call takes `nq` evaluations of ``\nabla S_h`` (one at ``v^1 = v^0``) and no ``S_h``, where the
[`GonzalezGradient`](@ref) takes one ``\nabla S_h`` and two ``S_h`` (one ``\nabla S_h`` at
``v^1 = v^0``); one `apply_bracket!` ([`apply_G!`](@ref) of `O(N²)` for [`PairwiseLandau`](@ref)
or the `O(N)` metric bracket of [`MetriplecticLenardBernstein`](@ref)) follows either in the step.
A call allocates nothing after a warm call: the node velocities go into the model's cache node
buffer, the accumulated gradient into `∇̄S`, and the gradient of each later node into the
model's cache gradient buffer.

# Errors

An `nq` below 1 throws an `ArgumentError` that names it, before any node is computed; `nq` that is
not an integer has no method.
"""
struct AVFGradient <: DiscreteGradient
    nq::Int
    nodes::Vector{Float64}
    weights::Vector{Float64}

    function AVFGradient(nq::Integer = 5)
        nq ≥ 1 || throw(ArgumentError("nq must be at least 1, got $nq"))
        nodes, weights = _gauss_legendre_rule(Int(nq))
        return new(Int(nq), nodes, weights)
    end
end

@doc raw"""
    discrete_gradient!(∇̄S, v0, v1, model::CollisionOperator, ::AVFGradient)

The [`AVFGradient`](@ref) of the entropy `S_h` of a metriplectic `CollisionOperator` `model`
between the states `v0` and `v1`, written into `∇̄S`: the `nq`-point Gauß–Legendre rule of
`∇S_h` along the segment, with each node and weight converted to the primal floating-point type
of `promote_type(eltype(v0), eltype(v1))`. At `v1 == v0` (with matching element types) it is
`entropy_gradient!` at `v0`, bit for bit. A call evaluates no `S_h` and allocates nothing after
a warm call. Throws `DimensionMismatch` on wrong shapes and `ArgumentError` on non-1-based
indexing, a narrowing output element type, or aliasing with inputs or model cache buffers.
"""
function discrete_gradient!(∇̄S::AbstractArray, v0::AbstractArray{T0},
        v1::AbstractArray{T1}, model::CollisionOperator, rule::AVFGradient) where {T0, T1}
    T = promote_type(T0, T1)
    PT = typeof(eps(zero(T)))
    _check_dg_size(:∇̄S, ∇̄S, model)
    _check_dg_size(:v0, v0, model)
    _check_dg_size(:v1, v1, model)
    Base.require_one_based_indexing(∇̄S, v0, v1)
    promote_type(eltype(∇̄S), T) === eltype(∇̄S) || _throw_dg_narrowing(eltype(∇̄S), T)
    Base.mightalias(∇̄S, v0) && _throw_dg_alias(:∇̄S, :v0)
    Base.mightalias(∇̄S, v1) && _throw_dg_alias(:∇̄S, :v1)
    vnode = _dg_node_buffer(model, T)
    tmp = _dg_grad_buffer(model, T)
    Base.mightalias(∇̄S, vnode) && _throw_dg_alias(:∇̄S, :cache_v)
    Base.mightalias(∇̄S, tmp) && _throw_dg_alias(:∇̄S, :cache_grad)
    Base.mightalias(vnode, v0) && _throw_dg_cache_alias(:cache_v, :v0)
    Base.mightalias(vnode, v1) && _throw_dg_cache_alias(:cache_v, :v1)
    Base.mightalias(tmp, v0) && _throw_dg_cache_alias(:cache_grad, :v0)
    Base.mightalias(tmp, v1) && _throw_dg_cache_alias(:cache_grad, :v1)
    T0 === T1 && v0 == v1 && return entropy_gradient!(∇̄S, v0, model)
    τ = rule.nodes
    ω = rule.weights
    vnode .= v0 .+ PT(τ[1]) .* (v1 .- v0)
    entropy_gradient!(∇̄S, vnode, model)
    ∇̄S .*= PT(ω[1])
    for i in 2:length(τ)
        vnode .= v0 .+ PT(τ[i]) .* (v1 .- v0)
        entropy_gradient!(tmp, vnode, model)
        ∇̄S .+= PT(ω[i]) .* tmp
    end
    return ∇̄S
end

_allows_dg_jacobian(::CollisionOperator) = false
_default_dg_gradient(::CollisionOperator) = GonzalezGradient()
_default_dg_method(::CollisionOperator) = _LANDAU_DEFAULT_METHOD
function _is_default_dg_method(model::CollisionOperator, method)
    (method == _default_dg_method(model))
end
_validate_initial_state!(state, ::CollisionOperator) = nothing
_spline_step_scale_exponent(vn, ::CollisionOperator) = 0
_spline_is_deg2(::CollisionOperator) = false
_spline_scaled_vn(vn, ::CollisionOperator, ::Type{T}) where {T} = vn
_spline_phi_w(::CollisionOperator, ::Type{T}) where {T} = nothing
_spline_entropy_shift(e::Int, ::CollisionOperator, ::Type{T}) where {T} = zero(T)
_validate_unscaled_spline_state!(state, ::CollisionOperator) = nothing
_spline_prev_work(state_prev, ::CollisionOperator, ::Type{T}) where {T} = state_prev

# Prepare a possibly exponent-rescaled nonlinear solve for `vn`. For pure B-spline models at
# extreme scales (`abs(exponent(max|vn|)) > 32` with homogeneous mobility), scales `vn` by
# `2^-e` into the model's `scaled_vn` cache buffer, rescales `h` for degree-2 operators and
# `abstol` for the scaled residual (falling back to `one(T)` if `ldexp(abstol, -e)` overflows),
# and returns the Dirichlet primal entropy shift and `Φw`. On normal scales (`e == 0`) or
# non-spline models, validates `vn` in place and returns `(0, vn, h, options, zero(T), Φw)`.
function _prepare_scaled_step(
        vn::AbstractArray{T}, model::CollisionOperator, h::T, abstol, reltol,
        options) where {T}
    e = _spline_step_scale_exponent(vn, model)
    if e != 0
        _validate_unscaled_spline_state!(vn, model)
        scaled_vn = _spline_scaled_vn(vn, model, T)
        @inbounds for idx in eachindex(scaled_vn, vn)
            scaled_vn[idx] = ldexp(vn[idx], -e)
        end
        _validate_initial_state!(scaled_vn, model)
        solve_vn = scaled_vn
        h_g = _spline_is_deg2(model) ? ldexp(h, e) : h
        abstol_g = ldexp(T(abstol), -e)
        use_abstol_g = isfinite(abstol_g) ? abstol_g : one(T)
        solve_options = _collision_options(
            T, use_abstol_g, T(reltol), options.max_iterations, options.norm)
        entropy_shift = _spline_entropy_shift(e, model, T)
    else
        _validate_initial_state!(vn, model)
        solve_vn = vn
        h_g = h
        solve_options = options
        entropy_shift = zero(T)
    end
    Φw = _spline_phi_w(model, T)
    return e, solve_vn, h_g, solve_options, entropy_shift, Φw
end

@inline function _solve_entropy_shift(p::P, ::Type{PT}) where {P, PT}
    return hasfield(P, :entropy_shift) ? p.entropy_shift : zero(PT)
end

@inline function _solve_phi_w(p::P) where {P}
    return hasfield(P, :Φw) ? p.Φw : nothing
end

# The holder of the step's S_h(vⁿ): a `Ref` of the state's element type for the Gonzalez
# gradient, and `nothing` for a gradient that evaluates no S_h.
_entropy_at_start_ref(::DiscreteGradient, vn, model) = nothing
function _entropy_at_start_ref(::GonzalezGradient, vn, model)
    return Ref{Union{Nothing, eltype(vn)}}(nothing)
end

@inline function _solve_entropy_at_start(p::P) where {P}
    return hasfield(P, :S0) ? p.S0 : nothing
end

# The discrete gradient of a residual, with the step's S_h(vⁿ) for the Gonzalez gradient.
function _dg_gradient!(∇̄S, v0, v1, model, gradient::DiscreteGradient, S0)
    return discrete_gradient!(∇̄S, v0, v1, model, gradient)
end
function _dg_gradient!(∇̄S, v0, v1, model, ::GonzalezGradient, S0)
    return _gonzalez_gradient!(∇̄S, v0, v1, model, S0)
end

@inline function _add_entropy_shift!(∇S::AbstractArray, shift, Φw::AbstractVector)
    iszero(shift) && return ∇S
    k = 0
    @inbounds for idx in eachindex(∇S)
        k += 1
        ∇S[idx] += shift * Φw[k]
    end
    return ∇S
end

@inline _add_entropy_shift!(∇S::AbstractArray, shift, ::Nothing) = ∇S

function _apply_dg_rhs!(f, m, ∇̄S, ν, model::CollisionOperator)
    apply_bracket!(f, m, ∇̄S, model)
    f .*= ν
    return f
end

function _dg_no_jacobian!(j, x, p)
    throw(ArgumentError("the fixed-point solve of the discrete gradient step evaluates no Jacobian"))
end

# The residual `F(x) = x - (vn + h * f_dg(vn, x))` of one discrete-gradient step on the
# flattened state vector `x`. Writes `x` into `m`, evaluates the discrete gradient (the Gonzalez
# one with the `S0` of `p`, where `p` has one), converts `m` in place to the midpoint
# `(vn + x)/2`, and applies `_apply_dg_rhs!`. When `ST !== eltype(vn)` (e.g.
# `ForwardDiff.Dual` during a Newton Jacobian evaluation), uses the model's `cache[ST]` work
# arrays without mutating the primal `evals`, `last_res`, or `last_x` trackers.
function _dg_residual!(y::AbstractVector{ST}, x::AbstractVector{ST}, p) where {ST}
    T = eltype(p.vn)
    shift = _solve_entropy_shift(p, T)
    Φw = _solve_phi_w(p)
    S0 = _solve_entropy_at_start(p)
    if ST === T
        copyto!(p.m, x)
        if p.catch_domain_error
            try
                _dg_gradient!(p.∇̄S, p.vn, p.m, p.model, p.gradient, S0)
                _add_entropy_shift!(p.∇̄S, shift, Φw)
                p.m .= (p.vn .+ p.m) ./ 2
                _apply_dg_rhs!(p.f, p.m, p.∇̄S, p.ν, p.model)
            catch e
                e isa DomainError || rethrow()
                p.domain_error[] = e
                fill!(y, T(NaN))
                p.evals[] += 1
                p.last_res[] = T(NaN)
                copyto!(p.last_x, x)
                return y
            end
        else
            _dg_gradient!(p.∇̄S, p.vn, p.m, p.model, p.gradient, S0)
            _add_entropy_shift!(p.∇̄S, shift, Φw)
            p.m .= (p.vn .+ p.m) ./ 2
            _apply_dg_rhs!(p.f, p.m, p.∇̄S, p.ν, p.model)
        end
        res = zero(T)
        k = 0
        @inbounds for idx in eachindex(p.vn, p.f)
            k += 1
            r = x[k] - (p.vn[idx] + p.h * p.f[idx])
            y[k] = r
            a = abs(r)
            if isnan(a) || a > res
                res = a
            end
        end
        p.evals[] += 1
        p.last_res[] = res
        copyto!(p.last_x, x)
        return y
    else
        cache = p.model.cache[ST]
        m_d = cache.m
        ∇̄S_d = cache.∇̄S
        f_d = cache.f
        copyto!(m_d, x)
        if p.catch_domain_error
            try
                _dg_gradient!(∇̄S_d, p.vn, m_d, p.model, p.gradient, S0)
                _add_entropy_shift!(∇̄S_d, shift, Φw)
                m_d .= (p.vn .+ m_d) ./ 2
                _apply_dg_rhs!(f_d, m_d, ∇̄S_d, p.ν, p.model)
            catch e
                e isa DomainError || rethrow()
                p.domain_error[] = e
                fill!(y, ST(NaN))
                return y
            end
        else
            _dg_gradient!(∇̄S_d, p.vn, m_d, p.model, p.gradient, S0)
            _add_entropy_shift!(∇̄S_d, shift, Φw)
            m_d .= (p.vn .+ m_d) ./ 2
            _apply_dg_rhs!(f_d, m_d, ∇̄S_d, p.ν, p.model)
        end
        k = 0
        @inbounds for idx in eachindex(p.vn, f_d)
            k += 1
            y[k] = x[k] - (p.vn[idx] + p.h * f_d[idx])
        end
        return y
    end
end

function _dg_problem(method = _LANDAU_DEFAULT_METHOD)
    if _needs_jacobian(method)
        return GeometricSolvers.NonlinearProblem(_dg_residual!)
    else
        return GeometricSolvers.NonlinearProblem(_dg_residual!, _dg_no_jacobian!)
    end
end

function _dg_solver(::Type{T}, n::Int, method = _LANDAU_DEFAULT_METHOD) where {T}
    n == 0 && return nothing
    options = _collision_options(T, one(T), zero(T), 1, GeometricSolvers.MaxNorm())
    GeometricSolvers.init(
        _dg_problem(method), zeros(T, n), method, nothing; options = options)
end

# Core discrete-gradient nonlinear solve shared by `discrete_gradient_step!` and
# `step!(::CollisionIntegrator{<:Any, <:DiscreteGradientScheme})`. Computes the accepted state
# into `m` and validates it before writing `vn`; on failure leaves `vn` untouched. The `S0` of
# the residual's parameters holds S_h of the solve's `vn` for the Gonzalez gradient, from its
# first evaluation on, for every residual and every member of a fallback.
function _dg_solve_step!(vn, m, ∇̄S, f, x0, last_x, solver, options,
        model::CollisionOperator, gradient::DiscreteGradient, h::T, abstol,
        reltol = zero(T), domain_error = Ref{Union{Nothing, DomainError}}(nothing)) where {T}
    e, solve_vn, h_g, solve_options, entropy_shift, Φw = _prepare_scaled_step(
        vn, model, h, abstol, reltol, options)
    catch_de = _catch_trial_domain_error(model)
    domain_error[] = nothing
    ν = T(model.ν)
    evals = Ref(0)
    last_res = Ref(zero(T))
    solve_params = (
        vn = solve_vn,
        m = m,
        ∇̄S = ∇̄S,
        f = f,
        model = model,
        gradient = gradient,
        h = h_g,
        ν = ν,
        catch_domain_error = catch_de,
        domain_error = domain_error,
        evals = evals,
        last_res = last_res,
        last_x = last_x,
        entropy_shift = entropy_shift,
        Φw = Φw,
        S0 = _entropy_at_start_ref(gradient, solve_vn, model))

    copyto!(x0, solve_vn)
    xsol, status = _run_solve!(solver, x0, solve_params, solve_options)

    if status.code === GeometricSolvers.SUCCESS
        if xsol != last_x
            scratch = Base.mightalias(x0, xsol) ? similar(xsol) : x0
            _dg_residual!(scratch, xsol, solve_params)
        end
        # The accepted state is validated before the distribution takes it: the `AVFGradient`'s
        # nodes lie strictly inside the segment, and the state they accept can leave the valid
        # domain where none of them does.
        m .= solve_vn .+ h_g .* f
        if e != 0
            _validate_accepted_state!(m, model)
            @inbounds for idx in eachindex(m)
                m[idx] = ldexp(m[idx], e)
            end
            _validate_unscaled_spline_state!(m, model)
            last_res[] = ldexp(last_res[], e)
        else
            _validate_accepted_state!(m, model)
        end
        return (iterations = evals[], residual = last_res[])
    end

    if status.code === GeometricSolvers.NONFINITE && catch_de && domain_error[] !== nothing
        throw(domain_error[])
    end
    e != 0 && (last_res[] = ldexp(last_res[], e))
    error("the discrete gradient iteration did not converge in $(evals[]) evaluations ",
        "($(status.code)): the last residual is $(last_res[]), above ",
        _tolerance_description(abstol, reltol))
end

@doc raw"""
    discrete_gradient_step!(model::CollisionOperator, Δt; abstol, max_iters = 100,
        gradient = _default_dg_gradient(model), method = nothing)

Take one step of the discrete gradient scheme

```math
\frac{z^{n+1} - z^n}{\Delta t} = \nu \, \mathbb{G}\!\left( \frac{z^n + z^{n+1}}{2} \right)
  \bar{\nabla} S_h(z^n, z^{n+1}) ,
```

for any metriplectic `CollisionOperator` implementing `state_array`, `entropy_value`,
`entropy_gradient!`, and `apply_bracket!` (such as [`PairwiseLandau`](@ref), particle or pure
B-spline 1D/2D [`MetriplecticLenardBernstein`](@ref), and pure B-spline 2D [`Landau`](@ref)),
with the metric bracket evaluated at the midpoint and the discrete gradient `gradient`; write
the accepted state into `state_array(model)` and return `(iterations = …, residual = …)`.

From ``z_0 = z^n``, the `GeometricSolvers` nonlinear solver drives the residual
``r(z) = z - (z^n + \Delta t \, f(z))`` below ``\|r\|_\infty \le`` `abstol` under
`GeometricSolvers.MaxNorm()`. On convergence the state takes the fixed-point update
``z^n + \Delta t \, f(z_k)`` at the accepted iterate ``z_k``, and the step returns
`iterations`, the number of evaluations of ``f``, and `residual` ``= \|r_k\|_\infty``.

For particle models, `gradient` defaults to [`GonzalezGradient`](@ref) and `method` (when
`nothing`, the default) selects a Jacobian-free `GeometricSolvers` nonlinear method
(`GeometricSolvers.Fallback(GeometricSolvers.Anderson(4), GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 6; c_s = 0.01, M_alpha = 1e4))`);
a Jacobian-requiring method such as `Newton` is refused with an `ArgumentError` before any
evaluation. For pure B-spline models, `gradient` defaults to [`AVFGradient`](@ref)`(5)` and
`method` defaults to a `GeometricSolvers.Newton` fallback (`LUFactorization` with `Backtracking`
then `Static` for ``M \le 128``, and Kronecker frozen-stiffness preconditioned `GMRES` with a
damped-`Static`-to-`Backtracking` `Switch` and `Backtracking` fallback for larger ``M``).

# Structure

The accepted state conserves momentum ``\sum_\alpha w_\alpha v_\alpha`` to rounding and kinetic
energy ``\frac{1}{2}\sum_\alpha w_\alpha |v_\alpha|^2`` up to the step residual bound
``(\Delta t / 2) \, \text{abstol} \sum_\alpha w_\alpha \|f_\alpha\|_1`` plus round-off.
The discrete gradient gives ``S_h(v^{n+1}) - S_h(v^n) = (v^{n+1} - v^n) \cdot \bar{\nabla} S_h``
(`eq:disc_grad_props`), and so the discrete H-theorem: ``S_h`` does not increase, because the
metric bracket is negative semi-definite and ``\Delta t > 0``. The H-theorem holds for the
fixed point of the iteration; the accepted state differs from the accepted iterate by the
residual, of at most `abstol`.

# The discrete gradients

The keyword `gradient` takes either rule. [`GonzalezGradient`](@ref), the default for particle
models, satisfies the identity ``S_h(v^{n+1}) - S_h(v^n) = (v^{n+1} - v^n) \cdot \bar{\nabla} S_h``
to rounding, because it corrects the midpoint gradient by the two entropies and the
displacement.
[`AVFGradient`](@ref) averages the entropy gradient along the segment with an `nq`-point
Gauß–Legendre rule, and takes that identity to the quadrature error and not to rounding, because
``S_h`` is not a polynomial in the velocities. The conservation holds for both rules, because it
comes from the midpoint bracket and the weights. The H-theorem holds for
[`GonzalezGradient`](@ref) to rounding, and for [`AVFGradient`](@ref) to the quadrature error of
its identity.

# Tolerance

The residual stalls at the rounding of one evaluation, and `abstol` must lie above that floor,
or the step runs to `max_iters` and throws. On the fixture of `test/helpers/pairwise_landau.jl`
(144 particles on ``[-4, 4]^2``, `γ = -3`), the residuals of the 20th to the 30th evaluation lie
between `1.1e-15` and `1.6e-14` in `Float64` and between `3.6e-7` and `1.5e-5` in `Float32`, for
`Δt` from `5e-5` to `8e-3`; for `γ = 0` at `Δt = 5e-5`, between `1.1e-14` and `5.3e-14` in
`Float64` and up to `8.1e-5` in `Float32`. The iteration contracts by a factor of about 100 per
evaluation at `Δt = 2e-3` and `γ = -3`, and more slowly for `γ = 0`. The manuscript's stall "at
about ``10^{-11}``" is the same floor in the relative increment
``\|v_{k+1} - v_k\| / \|v_{k+1} - v^n\|``.

For [`GonzalezGradient`](@ref), the floor grows as the step's displacement ``|\Delta v|`` falls:
the correction ``(S_h(v^{n+1}) - S_h(v^n) - \Delta v \cdot \nabla S_h)/|\Delta v|^2`` divides the
rounding of the two entropies, of order ``\varepsilon |S_h|``, by ``|\Delta v|``. Near
equilibrium this floor can exceed `abstol`, and the step then throws. The
[`AVFGradient`](@ref) evaluates no ``S_h``, so this mechanism does not apply to it.

# Errors

`model` must support discrete gradient stepping, `Δt` (converted to the element type of the
state) and `abstol` must be finite and positive, and `max_iters` at least 1, or an
`ArgumentError` that names the argument is thrown before any evaluation. Particle weights must
be positive and finite. `max_iters` is the step budget: a `Fallback` of `m` members runs each
member from ``v^n`` with `fld(max_iters - 1, m)` iterations. On non-convergence an
`ErrorException` is thrown naming the status code, evaluation count, and last residual. The
accepted state is validated before the stored state is overwritten; on any error the stored
state is untouched.

# Cost

With the default `method`, a step reuses the model's preallocated solver workspace and cache work
arrays (`m`, `∇̄S`, `f`, `x0`, `last_x`) and validates the accepted state: a warm step of a
particle model with [`AVFGradient`](@ref) or [`GonzalezGradient`](@ref) allocates at most
1 KiB. A custom `method` builds a fresh solver without mutating the cached one. With
[`GonzalezGradient`](@ref), the evaluations of ``f`` of a step, in every member of a `Fallback`
and in a Jacobian, evaluate ``S_h(z^n)`` at most once where `entropy_value` returns the element
type of the state, and ``S_h`` at the iterate once per evaluation of ``f`` at an iterate other
than ``z^n``.
"""
function discrete_gradient_step!(model::CollisionOperator, Δt; abstol,
        max_iters::Integer = 100, gradient::DiscreteGradient = _default_dg_gradient(model),
        method = nothing)
    _supports_discrete_gradient(model) || throw(ArgumentError(
        "$(nameof(typeof(model))) does not support discrete gradient stepping"))
    vn = state_array(model)
    T = eltype(vn)
    h = T(Δt)
    isfinite(h) && h > 0 ||
        throw(ArgumentError("Δt must be finite and positive in $T, got $Δt"))
    isfinite(abstol) && abstol > 0 ||
        throw(ArgumentError("abstol must be finite and positive, got $abstol"))
    max_iters ≥ 1 || throw(ArgumentError("max_iters must be at least 1, got $max_iters"))
    max_iters ≤ typemax(Int) ||
        throw(ArgumentError("max_iters exceeds typemax(Int), got $max_iters"))
    if method !== nothing && !_allows_dg_jacobian(model) && _needs_jacobian(method)
        throw(ArgumentError(
            "the fixed-point solve of the discrete gradient step evaluates no Jacobian, and " *
            "$(nameof(typeof(method))) needs one"))
    end
    _check_step_model(model)

    cache = model.cache[T]
    m = cache.m
    ∇̄S = cache.∇̄S
    f = cache.f

    # An empty state array has no valid distribution: raise the model's `DomainError` before
    # building a length-0 solver.
    if isempty(vn)
        discrete_gradient!(∇̄S, vn, vn, model, gradient)
    end

    cached_solver = _model_dg_solver(model)
    if method === nothing
        if cached_solver !== nothing && cached_solver.x isa Vector{T}
            solver = cached_solver
            options = _collision_options(
                T, abstol, zero(T), _member_iterations(cached_solver.method, max_iters),
                GeometricSolvers.MaxNorm())
        else
            resolved_method = _default_dg_method(model)
            solver = _dg_solver(T, length(vn), resolved_method)
            options = _collision_options(
                T, abstol, zero(T), _member_iterations(resolved_method, max_iters),
                GeometricSolvers.MaxNorm())
        end
    else
        options = _collision_options(
            T, abstol, zero(T), _member_iterations(method, max_iters),
            GeometricSolvers.MaxNorm())
        solver = if cached_solver !== nothing && cached_solver.x isa Vector{T} &&
                    (method == cached_solver.method || _is_default_dg_method(model, method))
            cached_solver
        else
            _dg_solver(T, length(vn), method)
        end
    end
    res = _dg_solve_step!(
        vn, m, ∇̄S, f, cache.x0, cache.last_x, solver, options,
        model, gradient, h, abstol)
    vn .= m
    return res
end
