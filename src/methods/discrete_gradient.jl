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

_dg_node_buffer(::CollisionOperator, ::Type) = nothing
_dg_grad_buffer(::CollisionOperator, ::Type) = nothing
_dg_cache(::CollisionOperator, ::Type) = nothing

# Zero-allocation 1D/N-D array views using public `reshape`/`view` without heap-allocating
# `Array` headers on `Matrix` or `Vector` arguments.
@inline _dg_as_vec(a::AbstractVector) = a
@inline function _dg_as_vec(a::AbstractArray{<:Any, N}) where {N}
    return reshape(view(a, ntuple(_ -> Colon(), Val(N))...), (length(a),))
end
@inline _dg_as_shape(a::AbstractVector, sz::Tuple{Int}) = a
@inline function _dg_as_shape(a::AbstractVector, sz::NTuple{N, Int}) where {N}
    return reshape(view(a, :), sz)
end

@inline function _dg_all_primal_finite(a::AbstractArray)
    @inbounds for i in eachindex(a)
        isfinite(a[i]) || return false
    end
    return true
end

@inline function _dg_primal_equal(v0::AbstractArray, v1::AbstractArray, ::Type{PT}) where {PT}
    thresh = nextfloat(zero(PT))
    @inbounds for i in eachindex(v0, v1)
        abs(v1[i] - v0[i]) < thresh || return false
    end
    return true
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

@doc raw"""
    discrete_gradient!(∇̄S, v0, v1, model::CollisionOperator, rule::AbstractDiscreteGradient)

Evaluate the discrete gradient `rule` (such as [`GonzalezGradient`](@ref),
[`MeanValueGradient`](@ref), or [`AVFGradient`](@ref)) of the entropy `S_h` of a metriplectic
`CollisionOperator` `model` (such as [`PairwiseLandau`](@ref), particle or pure B-spline 1D/2D
[`MetriplecticLenardBernstein`](@ref), or pure B-spline 2D [`Landau`](@ref)) between the
states `v0` and `v1`, written into `∇̄S`.

Delegates to `GeometricIntegrators`'s vector `discrete_gradient!` through zero-allocation
array views and the model's preallocated `DiscreteGradientCache`, so warm calls allocate
nothing for both particle and pure B-spline models. Validates inputs before delegating: throws
`DimensionMismatch` on wrong shapes, `ArgumentError` on non-1-based indexing, a narrowing
output element type, or aliasing with inputs or model cache buffers (`cache_v`, `cache_grad`),
and delegates empty states or non-finite primal inputs to `entropy_gradient!` so the model's
`DomainError` is raised.
"""
function GeometricIntegratorsBase.discrete_gradient!(∇̄S::AbstractArray,
        v0::AbstractArray{T0}, v1::AbstractArray{T1}, model::CollisionOperator,
        rule::AbstractDiscreteGradient) where {T0, T1}
    return _model_discrete_gradient!(∇̄S, v0, v1, model, rule, nothing)
end

# Disambiguate 5-argument vector calls against GeometricIntegrators's
# `discrete_gradient!(::AbstractVector, ::AbstractVector, ::AbstractVector, H, dg::Rule)`.
function GeometricIntegratorsBase.discrete_gradient!(
        ∇̄S::AbstractVector, v0::AbstractVector, v1::AbstractVector,
        model::CollisionOperator, rule::GonzalezGradient)
    return _model_discrete_gradient!(∇̄S, v0, v1, model, rule, nothing)
end
function GeometricIntegratorsBase.discrete_gradient!(
        ∇̄S::AbstractVector, v0::AbstractVector, v1::AbstractVector,
        model::CollisionOperator, rule::MeanValueGradient)
    return _model_discrete_gradient!(∇̄S, v0, v1, model, rule, nothing)
end
function GeometricIntegratorsBase.discrete_gradient!(
        ∇̄S::AbstractVector, v0::AbstractVector, v1::AbstractVector,
        model::CollisionOperator, rule::GeometricIntegrators.ItohAbeGradient)
    return _model_discrete_gradient!(∇̄S, v0, v1, model, rule, nothing)
end

function _model_discrete_gradient!(∇̄S::AbstractArray, v0::AbstractArray{T0},
        v1::AbstractArray{T1}, model::CollisionOperator, rule::AbstractDiscreteGradient,
        S0) where {T0, T1}
    T = promote_type(T0, T1)
    ST = float(T)
    PT = typeof(eps(zero(ST)))
    _check_dg_size(:∇̄S, ∇̄S, model)
    _check_dg_size(:v0, v0, model)
    _check_dg_size(:v1, v1, model)
    Base.require_one_based_indexing(∇̄S, v0, v1)
    promote_type(eltype(∇̄S), ST) === eltype(∇̄S) || _throw_dg_narrowing(eltype(∇̄S), ST)
    Base.mightalias(∇̄S, v0) && _throw_dg_alias(:∇̄S, :v0)
    Base.mightalias(∇̄S, v1) && _throw_dg_alias(:∇̄S, :v1)
    vbuf = _dg_node_buffer(model, ST)
    if vbuf !== nothing
        Base.mightalias(∇̄S, vbuf) && _throw_dg_alias(:∇̄S, :cache_v)
        Base.mightalias(vbuf, v0) && _throw_dg_cache_alias(:cache_v, :v0)
        Base.mightalias(vbuf, v1) && _throw_dg_cache_alias(:cache_v, :v1)
    end
    gbuf = _dg_grad_buffer(model, ST)
    if gbuf !== nothing
        Base.mightalias(∇̄S, gbuf) && _throw_dg_alias(:∇̄S, :cache_grad)
        Base.mightalias(gbuf, v0) && _throw_dg_cache_alias(:cache_grad, :v0)
        Base.mightalias(gbuf, v1) && _throw_dg_cache_alias(:cache_grad, :v1)
    end

    # Empty states and non-finite primal entries delegate directly to `entropy_gradient!` so
    # the model's `DomainError` is raised instead of returning untouched or `NaN`-filled.
    if isempty(v0) || !_dg_all_primal_finite(v0)
        return entropy_gradient!(∇̄S, v0, model)
    end
    if !_dg_all_primal_finite(v1)
        return entropy_gradient!(∇̄S, v1, model)
    end
    T0 === T1 && v0 == v1 && return entropy_gradient!(∇̄S, v0, model)

    sz = size(v0)
    ∇̄v = _dg_as_vec(∇̄S)
    v0v = _dg_as_vec(v0)
    v1v = _dg_as_vec(v1)
    dg_cache = _dg_cache(model, ST)

    H_cb = z -> entropy_value(_dg_as_shape(z, sz), model)
    ∇H_cb! = (g, z) -> begin
        entropy_gradient!(_dg_as_shape(g, sz), _dg_as_shape(z, sz), model)
        return g
    end

    if rule isa GonzalezGradient && S0 !== nothing && !_dg_primal_equal(v0, v1, PT)
        h0 = _entropy_at_start(S0, v0, model)
        discrete_gradient!(∇̄v, v0v, v1v, H_cb, ∇H_cb!, rule; H0 = h0, cache = dg_cache)
    else
        discrete_gradient!(∇̄v, v0v, v1v, H_cb, ∇H_cb!, rule; cache = dg_cache)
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
_entropy_at_start_ref(::AbstractDiscreteGradient, vn, model) = nothing
function _entropy_at_start_ref(::GonzalezGradient, vn, model)
    return Ref{Union{Nothing, eltype(vn)}}(nothing)
end

@inline function _solve_entropy_at_start(p::P) where {P}
    return hasfield(P, :S0) ? p.S0 : nothing
end

# The discrete gradient of a residual, with the step's S_h(vⁿ) for the Gonzalez gradient.
function _dg_gradient!(∇̄S, v0, v1, model, gradient::AbstractDiscreteGradient, S0)
    return discrete_gradient!(∇̄S, v0, v1, model, gradient)
end
function _dg_gradient!(∇̄S, v0, v1, model, gradient::GonzalezGradient, S0)
    return _model_discrete_gradient!(∇̄S, v0, v1, model, gradient, S0)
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
        model::CollisionOperator, gradient::AbstractDiscreteGradient, h::T, abstol,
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

The keyword `gradient` accepts any `GeometricIntegratorsBase.AbstractDiscreteGradient` rule.
[`GonzalezGradient`](@ref), the default for particle models, satisfies the identity
``S_h(v^{n+1}) - S_h(v^n) = (v^{n+1} - v^n) \cdot \bar{\nabla} S_h`` to rounding, because it
corrects the midpoint gradient by the two entropies and the displacement.
[`MeanValueGradient`](@ref) (and its alias [`AVFGradient`](@ref)) averages the entropy gradient
along the segment with a quadrature rule on ``[0, 1]``, and takes that identity to the
quadrature error and not to rounding, because ``S_h`` is not a polynomial in the velocities.
The conservation holds for both rules, because it comes from the midpoint bracket and the
weights. The H-theorem holds for [`GonzalezGradient`](@ref) to rounding, and for
[`MeanValueGradient`](@ref) / [`AVFGradient`](@ref) to the quadrature error of its identity.

# Tolerance

The residual stalls at the round-off floor of one evaluation, which scales with `eps(T)` and
depends on the step size `Δt` and, for Landau models, the kernel exponent `γ`; `abstol` must lie
above that floor, or the step runs to `max_iters` and throws.

For [`GonzalezGradient`](@ref), the floor grows as the step's displacement ``|\Delta v|`` falls:
the correction ``(S_h(v^{n+1}) - S_h(v^n) - \Delta v \cdot \nabla S_h)/|\Delta v|^2`` divides the
rounding of the two entropies, of order ``\varepsilon |S_h|``, by ``|\Delta v|``. Near
equilibrium this floor can exceed `abstol`, and the step then throws. The
[`AVFGradient`](@ref) evaluates no ``S_h``, so this mechanism does not apply to it.

# Errors

`model` must support discrete gradient stepping, `Δt` and `abstol` (converted to the element
type of the state) must be finite and positive, and `max_iters` at least 1, or an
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
        max_iters::Integer = 100,
        gradient::AbstractDiscreteGradient = _default_dg_gradient(model),
        method = nothing)
    _supports_discrete_gradient(model) || throw(ArgumentError(
        "$(nameof(typeof(model))) does not support discrete gradient stepping"))
    vn = state_array(model)
    T = eltype(vn)
    h = T(Δt)
    isfinite(h) && h > 0 ||
        throw(ArgumentError("Δt must be finite and positive in $T, got $Δt"))
    tol = T(abstol)
    isfinite(tol) && tol > 0 ||
        throw(ArgumentError("abstol must be finite and positive in $T, got $abstol"))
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
                T, tol, zero(T), _member_iterations(cached_solver.method, max_iters),
                GeometricSolvers.MaxNorm())
        else
            resolved_method = _default_dg_method(model)
            solver = _dg_solver(T, length(vn), resolved_method)
            options = _collision_options(
                T, tol, zero(T), _member_iterations(resolved_method, max_iters),
                GeometricSolvers.MaxNorm())
        end
    else
        options = _collision_options(
            T, tol, zero(T), _member_iterations(method, max_iters),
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
        model, gradient, h, tol)
    vn .= m
    return res
end
