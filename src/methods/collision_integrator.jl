"""
    CollisionScheme

Abstract supertype of the time-stepping schemes accepted by [`CollisionIntegrator`](@ref):
[`MidpointScheme`](@ref) and [`DiscreteGradientScheme`](@ref).
"""
abstract type CollisionScheme end

"""
    MidpointScheme()

Implicit midpoint collision stepping scheme for [`CollisionIntegrator`](@ref). Solves
``v^{n+1} - v^n = \\Delta t \\, f\\big((v^n + v^{n+1})/2\\big)`` using `GeometricSolvers`,
with optional startup midpoint extrapolation (steps 1–3) and cubic Hermite extrapolation from
step 4 onward.
"""
struct MidpointScheme <: CollisionScheme end

"""
    DiscreteGradientScheme(gradient::AbstractDiscreteGradient = GonzalezGradient())

Discrete-gradient collision stepping scheme for [`CollisionIntegrator`](@ref). Advances a
metriplectic collision operator via
``(v^{n+1} - v^n)/\\Delta t = \\nu \\, \\mathbb{G}((v^n + v^{n+1})/2) \\, \\bar{\\nabla} S_h(v^n, v^{n+1})``
using the discrete gradient rule `gradient` ([`GonzalezGradient`](@ref),
[`MeanValueGradient`](@ref), or [`AVFGradient`](@ref)).
"""
struct DiscreteGradientScheme{GT <: AbstractDiscreteGradient} <: CollisionScheme
    gradient::GT
end
DiscreteGradientScheme() = DiscreteGradientScheme(GonzalezGradient())

Base.:(==)(a::DiscreteGradientScheme, b::DiscreteGradientScheme) = a.gradient == b.gradient
function Base.isequal(a::DiscreteGradientScheme, b::DiscreteGradientScheme)
    return isequal(a.gradient, b.gradient)
end
function Base.hash(a::DiscreteGradientScheme, h::UInt)
    return hash(a.gradient, hash(:DiscreteGradientScheme, h))
end

# Model- and scheme-specific dispatch traits for `CollisionIntegrator`.
function _default_scheme(::PairwiseLandau, gradient::Nothing)
    DiscreteGradientScheme(GonzalezGradient())
end
function _default_scheme(::_ParticleLandau, ::AbstractDiscreteGradient)
    throw(ArgumentError("CollisionIntegrator: Landau uses MidpointScheme and does not accept a discrete gradient"))
end
_default_scheme(::CollisionOperator, ::Nothing) = MidpointScheme()
function _default_scheme(model::CollisionOperator, gradient::AbstractDiscreteGradient)
    _supports_discrete_gradient(model) || throw(ArgumentError(
        "CollisionIntegrator: $(nameof(typeof(model))) does not support DiscreteGradientScheme"))
    return DiscreteGradientScheme(gradient)
end

_default_method(::_AnyParticleMLB, ::MidpointScheme) = _MLB_DEFAULT_METHOD
_default_method(::CollisionOperator, ::CollisionScheme) = _LANDAU_DEFAULT_METHOD

_default_max_iters(::_AnyParticleMLB, ::MidpointScheme) = 1000
_default_max_iters(::CollisionOperator, ::CollisionScheme) = 100

_default_solver_norm(::_AnyParticleMLB) = GeometricSolvers.L2Norm()
_default_solver_norm(::CollisionOperator) = GeometricSolvers.MaxNorm()

_allows_jacobian(::_AnyParticleMLB, ::MidpointScheme) = true
_allows_jacobian(::CollisionOperator, ::CollisionScheme) = false

_catch_trial_domain_error(::_AnyParticleMLB) = true
_catch_trial_domain_error(::CollisionOperator) = false

_endpoint_rhs_history(::_AnyParticleMLB) = true
_endpoint_rhs_history(::CollisionOperator) = false

_default_extrapolate(::CollisionOperator, ::MidpointScheme) = true
_default_extrapolate(::CollisionOperator, ::DiscreteGradientScheme) = false

function _validate_accepted_state!(v::AbstractArray{T},
        model::Union{LenardBernstein, ConservativeLenardBernstein,
            RescaledConservativeLenardBernstein}) where {T}
    (; sdist, rhs, values) = model.cache[T]
    _projection!(rhs, values, v, model.distribution, sdist)
    return nothing
end

function _midpoint_no_jacobian!(j, x, params)
    throw(ArgumentError("the fixed-point solve of the collision midpoint step evaluates no Jacobian"))
end

function _residual_norm(y, ::GeometricSolvers.L2Norm)
    return norm(y)
end

function _residual_norm(y, ::GeometricSolvers.MaxNorm)
    T = eltype(y)
    res = zero(T)
    @inbounds for i in eachindex(y)
        a = abs(y[i])
        if isnan(a) || a > res
            res = a
        end
    end
    return res
end

function _eval_midpoint_rhs!(v̇, v_mid, p)
    T = eltype(p.vn)
    shift = _solve_entropy_shift(p, T)
    if iszero(shift)
        return collisional_vectorfield!(v̇, v_mid, p.model)
    end
    ST = eltype(v_mid)
    cache = p.model.cache[ST]
    _spline_entropy_gradient_core!(cache.dS, v_mid, cache)
    _add_entropy_shift!(cache.dS, shift, _solve_phi_w(p))
    return _apply_dg_rhs!(v̇, v_mid, cache.dS, p.model.ν, p.model)
end

# Midpoint residual `F(x) = x - (vn + h * f((x + vn)/2))` on the flattened state vector `x`.
# When `eltype(x)` differs from the primal element type (e.g. `ForwardDiff.Dual` during a
# Jacobian evaluation), the midpoint is formed in `model.cache[ST].v` and `y` is written
# directly without mutating the primal `last_x` or `last_res` trackers.
function _midpoint_residual!(y::AbstractVector{ST}, x::AbstractVector{ST}, p) where {ST}
    T = eltype(p.vn)
    v_mid = ST === T ? p.v_mid : p.model.cache[ST].v
    k_mid = 0
    @inbounds for idx in eachindex(v_mid, p.vn)
        k_mid += 1
        v_mid[idx] = (x[k_mid] + p.vn[idx]) / 2
    end

    if ST === T
        if p.catch_domain_error
            try
                _eval_midpoint_rhs!(p.v̇_mid, v_mid, p)
            catch e
                e isa DomainError || rethrow()
                p.domain_error[] = e
                fill!(y, T(NaN))
                k = p.evals[]
                p.evals[] = k + 1
                p.last_res[] = T(NaN)
                copyto!(p.last_x, x)
                return y
            end
        else
            _eval_midpoint_rhs!(p.v̇_mid, v_mid, p)
        end

        k_idx = 0
        @inbounds for idx in eachindex(p.vn, p.v̇_mid)
            k_idx += 1
            y[k_idx] = x[k_idx] - (p.vn[idx] + p.h * p.v̇_mid[idx])
        end
        res = _residual_norm(y, p.norm)
        k = p.evals[]
        p.evals[] = k + 1
        p.last_res[] = res
        copyto!(p.last_x, x)
        @debug "Collision midpoint residual" iteration=k residual=res
        return y
    else
        y_mat = reshape(y, size(p.vn))
        if p.catch_domain_error
            try
                _eval_midpoint_rhs!(y_mat, v_mid, p)
            catch e
                e isa DomainError || rethrow()
                p.domain_error[] = e
                fill!(y, ST(NaN))
                return y
            end
        else
            _eval_midpoint_rhs!(y_mat, v_mid, p)
        end
        k_idx = 0
        @inbounds for idx in eachindex(p.vn)
            k_idx += 1
            y[k_idx] = x[k_idx] - (p.vn[idx] + p.h * y[k_idx])
        end
        return y
    end
end

function _midpoint_problem(method)
    if _needs_jacobian(method)
        return GeometricSolvers.NonlinearProblem(_midpoint_residual!)
    else
        return GeometricSolvers.NonlinearProblem(_midpoint_residual!, _midpoint_no_jacobian!)
    end
end

function _midpoint_solver(::Type{T}, n::Int, method, options) where {T}
    GeometricSolvers.init(
        _midpoint_problem(method), zeros(T, n), method, nothing; options = options)
end

# Startup guess of steps 1–3 for `MidpointScheme`: midpoint extrapolation of the vector field
# from `(t, vn)` to `t + h`, written into `v`. The `EquationProblem` constructor of
# `GeometricEquations` sets its first type parameter with `eval`, so the `::ODEProblem`
# assertion keeps `extrapolate!` statically dispatched.
function _collision_startup_guess!(v, vn, t, h, rhs!::F) where {F}
    tp, hp = promote(t, h)
    prob = GeometricEquations.ODEProblem(
        (v̇, t, x, _) -> rhs!(v̇, x),
        (tp, tp + hp), hp, copy(vn))::GeometricEquations.ODEProblem
    extrapolate!(tp, vn, tp + hp, v, prob, MidpointExtrapolation(5))
    return v
end

function _collision_startup_guess!(v, vn, t, h, model::CollisionOperator)
    return _collision_startup_guess!(
        v, vn, t, h, (v̇, x) -> collisional_vectorfield!(v̇, x, model))
end

function _collision_startup_guess!(v, vn, t, h, p::NamedTuple)
    return _collision_startup_guess!(v, vn, t, h, (v̇, x) -> _eval_midpoint_rhs!(v̇, x, p))
end

"""
    CollisionIntegrator(model::CollisionOperator, Δt;
        scheme = nothing, abstol = nothing, reltol = 0, max_iters = nothing,
        method = nothing, gradient = nothing, extrapolate = nothing)

Unified time integrator for collision operators, dispatching across [`MidpointScheme`](@ref)
and [`DiscreteGradientScheme`](@ref) for particle and pure B-spline
[`MetriplecticLenardBernstein`](@ref) (1D and 2D), particle and pure B-spline
[`Landau`](@ref), and [`PairwiseLandau`](@ref). It also steps the non-metriplectic
[`LenardBernstein`](@ref), [`ConservativeLenardBernstein`](@ref) and
[`RescaledConservativeLenardBernstein`](@ref) with [`MidpointScheme`](@ref).

Owns its own nonlinear solver workspace, working arrays (`state_work`, `rhs_work`, `guess`,
`x0`, `last_x`), and history buffers (`state_prev`, `rhs_history`). Advance one step with
[`step!`](@ref) or multiple steps with [`run!`](@ref).

# Defaults

- `scheme`: `DiscreteGradientScheme(GonzalezGradient())` for `PairwiseLandau`,
  `DiscreteGradientScheme(AVFGradient(5))` for pure B-spline `MetriplecticLenardBernstein` and
  `Landau`, `MidpointScheme()` for particle `Landau`, particle `MetriplecticLenardBernstein` and
  the three non-metriplectic Lenard–Bernstein operators (or `DiscreteGradientScheme(gradient)`
  when `gradient` is supplied and the model supports it).
- `abstol`: `1024 * eps(T)` in the state element type `T`.
- `reltol`: `zero(T)`.
- `max_iters`: `1000` for particle `MetriplecticLenardBernstein` with `MidpointScheme()`, `100`
  otherwise.
- `method`: Anderson(4) with damped Anderson fallback (`_MLB_DEFAULT_METHOD` for particle
  `MetriplecticLenardBernstein` midpoint, `_LANDAU_DEFAULT_METHOD` for other particle models),
  and a `GeometricSolvers.Newton` fallback (`LUFactorization` for `M ≤ 128`, Kronecker
  frozen-stiffness preconditioned `GMRES` for larger `M`) for pure B-spline models.
- `extrapolate`: `true` for particle models under `MidpointScheme()` (startup midpoint
  extrapolation on steps 1–3, cubic Hermite extrapolation from step 4 onward), `false` for
  `DiscreteGradientScheme` and pure B-spline models.

# Errors

Throws `ArgumentError` before allocating a solver if `Δt` is non-positive or non-finite in the
state element type `T`, if `abstol` or `reltol` is negative, non-finite in `T`, or positive
while underflowing to zero in `T`, if both tolerances are zero in `T`, if `max_iters < 1` or
`max_iters > typemax(Int)`, if `scheme`/`gradient`/`extrapolate` options conflict, or if a
Jacobian-requiring `method` is passed to a fixed-point scheme. Throws `DomainError` if the
model's state array is empty.
"""
mutable struct CollisionIntegrator{
    MT <: CollisionOperator,
    SCT <: CollisionScheme,
    T <: AbstractFloat,
    AT <: AbstractArray{T},
    SOLT,
    OPT,
    MMT
} <: VlasovMethod
    const model::MT
    const scheme::SCT
    const Δt::T
    const abstol::T
    const reltol::T
    const max_iters::Int
    const method::MMT
    const extrapolate::Bool
    const state_prev::AT
    const rhs_history::Tuple{AT, AT}
    const rhs_history_exp::MVector{2, Int}
    const state_work::AT
    const rhs_work::AT
    const guess::AT
    const x0::Vector{T}
    const last_x::Vector{T}
    const solver::SOLT
    const options::OPT
    const domain_error::Base.RefValue{Union{Nothing, DomainError}}
    step_count::Int
    t::T
end

function CollisionIntegrator(model::CollisionOperator, Δt::Real;
        scheme::Union{Nothing, CollisionScheme} = nothing,
        abstol::Union{Nothing, Real} = nothing,
        reltol::Real = 0,
        max_iters::Union{Nothing, Integer} = nothing,
        method = nothing,
        gradient::Union{Nothing, AbstractDiscreteGradient} = nothing,
        extrapolate::Union{Nothing, Bool} = nothing)
    resolved_scheme = if scheme === nothing
        _default_scheme(model, gradient)
    elseif scheme isa DiscreteGradientScheme
        gradient === nothing || throw(ArgumentError(
            "CollisionIntegrator: pass `gradient` either inside DiscreteGradientScheme(gradient) " *
            "or as the `gradient` keyword, not both"))
        _supports_discrete_gradient(model) || throw(ArgumentError(
            "CollisionIntegrator: $(nameof(typeof(model))) does not support DiscreteGradientScheme"))
        scheme
    else
        gradient === nothing || throw(ArgumentError(
            "CollisionIntegrator: MidpointScheme does not use a discrete gradient"))
        scheme
    end

    resolved_extrapolate = if extrapolate === nothing
        _default_extrapolate(model, resolved_scheme)
    else
        if resolved_scheme isa DiscreteGradientScheme && extrapolate
            throw(ArgumentError(
                "CollisionIntegrator: DiscreteGradientScheme does not support extrapolation"))
        end
        extrapolate
    end

    vn = state_array(model)
    T = eltype(vn)
    h = T(Δt)
    isfinite(h) && h > 0 || throw(ArgumentError(
        "CollisionIntegrator: Δt must be finite and positive in $T, got $Δt"))

    raw_abstol = abstol === nothing ? 1024 * eps(T) : abstol
    isfinite(raw_abstol) && raw_abstol ≥ 0 || throw(ArgumentError(
        "CollisionIntegrator: abstol must be finite and non-negative, got $raw_abstol"))
    isfinite(reltol) && reltol ≥ 0 || throw(ArgumentError(
        "CollisionIntegrator: reltol must be finite and non-negative, got $reltol"))
    abstol_T = T(raw_abstol)
    reltol_T = T(reltol)
    isfinite(abstol_T) || throw(ArgumentError(
        "CollisionIntegrator: abstol must be finite in $T, got $raw_abstol"))
    isfinite(reltol_T) || throw(ArgumentError(
        "CollisionIntegrator: reltol must be finite in $T, got $reltol"))
    (raw_abstol == 0 || abstol_T > 0) || throw(ArgumentError(
        "CollisionIntegrator: abstol = $raw_abstol underflows to zero in $T"))
    (reltol == 0 || reltol_T > 0) || throw(ArgumentError(
        "CollisionIntegrator: reltol = $reltol underflows to zero in $T"))
    (abstol_T > 0 || reltol_T > 0) || throw(ArgumentError(
        "CollisionIntegrator: abstol must be positive in $T when reltol is zero, got abstol = $raw_abstol"))

    if max_iters !== nothing
        max_iters ≥ 1 || throw(ArgumentError(
            "CollisionIntegrator: max_iters must be at least 1, got $max_iters"))
        max_iters ≤ typemax(Int) || throw(ArgumentError(
            "CollisionIntegrator: max_iters exceeds typemax(Int), got $max_iters"))
    end
    resolved_max_iters = max_iters === nothing ?
                         _default_max_iters(model, resolved_scheme) : Int(max_iters)

    resolved_method = method === nothing ? _default_method(model, resolved_scheme) : method
    !_allows_jacobian(model, resolved_scheme) && _needs_jacobian(resolved_method) &&
        throw(ArgumentError(
            "CollisionIntegrator: the fixed-point solve evaluates no Jacobian, and " *
            "$(nameof(typeof(resolved_method))) needs one"))

    isempty(vn) && throw(DomainError(size(vn),
        "CollisionIntegrator: state array must not be empty"))
    _check_step_model(model)

    norm_choice = resolved_scheme isa DiscreteGradientScheme ?
                  GeometricSolvers.MaxNorm() : _default_solver_norm(model)
    options = _collision_options(
        T, abstol_T, reltol_T, _member_iterations(resolved_method, resolved_max_iters),
        norm_choice)

    n = length(vn)
    solver = if resolved_scheme isa DiscreteGradientScheme
        _dg_solver(T, n, resolved_method)
    else
        _midpoint_solver(T, n, resolved_method, options)
    end

    state_prev = copy(vn)
    rhs_history = (zero(state_prev), zero(state_prev))
    rhs_history_exp = MVector{2, Int}(typemin(Int), typemin(Int))
    state_work = zero(state_prev)
    rhs_work = zero(state_prev)
    guess = zero(state_prev)
    x0 = Vector{T}(undef, n)
    last_x = Vector{T}(undef, n)
    domain_error = Ref{Union{Nothing, DomainError}}(nothing)

    return CollisionIntegrator{typeof(model), typeof(resolved_scheme), T,
        typeof(state_prev), typeof(solver), typeof(options), typeof(resolved_method)}(
        model, resolved_scheme, h, abstol_T, reltol_T, resolved_max_iters, resolved_method,
        resolved_extrapolate, state_prev, rhs_history, rhs_history_exp, state_work, rhs_work,
        guess, x0, last_x, solver, options, domain_error, 0, zero(T))
end

"""
    step!(integrator::CollisionIntegrator) -> NamedTuple{(:iterations, :residual)}

Advance `integrator` by one step of size `integrator.Δt`, updating `state_array(integrator.model)`
and the integrator's step counter, time, and history buffers in place.

Throws `ErrorException` naming the solver status code, evaluation count, and last residual on
non-convergence, or rethrows the model's `DomainError` when an iterate or accepted state leaves
the valid domain. On any error the stored state, history buffers, `step_count`, and `t` remain
unchanged.
"""
function step!(integrator::CollisionIntegrator{
        MT, <:DiscreteGradientScheme, T}) where {MT, T}
    model = integrator.model
    _check_step_model(model)
    vn = state_array(model)
    h = integrator.Δt
    res = _dg_solve_step!(
        vn, integrator.state_work, integrator.guess, integrator.rhs_work,
        integrator.x0, integrator.last_x, integrator.solver, integrator.options,
        model, integrator.scheme.gradient, h, integrator.abstol, integrator.reltol,
        integrator.domain_error)
    copyto!(integrator.state_prev, vn)
    copyto!(vn, integrator.state_work)
    integrator.step_count += 1
    integrator.t += h
    return res
end

function step!(integrator::CollisionIntegrator{MT, MidpointScheme, T}) where {MT, T}
    model = integrator.model
    _check_step_model(model)
    vn = state_array(model)
    h = integrator.Δt
    e, solve_vn, h_g, solve_options, entropy_shift, Φw = _prepare_scaled_step(
        vn, model, h, integrator.abstol, integrator.reltol, integrator.options)
    t = integrator.t
    ti = integrator.step_count + 1
    guess = integrator.guess

    catch_de = _catch_trial_domain_error(model)
    integrator.domain_error[] = nothing
    evals = Ref(0)
    last_res = Ref(zero(T))
    solve_params = (
        vn = solve_vn,
        v_mid = integrator.state_work,
        v̇_mid = integrator.rhs_work,
        model = model,
        h = h_g,
        norm = integrator.options.norm,
        catch_domain_error = catch_de,
        domain_error = integrator.domain_error,
        evals = evals,
        last_res = last_res,
        last_x = integrator.last_x,
        entropy_shift = entropy_shift,
        Φw = Φw)

    if integrator.extrapolate
        if ti ≥ 4
            e₁ = integrator.rhs_history_exp[1]
            e₂ = integrator.rhs_history_exp[2]
            if e != 0 || e₁ != typemin(Int) || e₂ != typemin(Int)
                # Normalized `(0, 1, 2)` Hermite extrapolation in `solve_vn` coordinates.
                # Each slot `k` with `eₖ != typemin(Int)` already stores `2^(-eₖ) * h * sₖ`,
                # while an unscaled slot (`typemin(Int)`) stores `sₖ` directly.
                s₁ = integrator.rhs_history[1]
                s₂ = integrator.rhs_history[2]
                ẋ₁ = integrator.state_work
                ẋ₂ = integrator.rhs_work
                @inbounds for idx in eachindex(ẋ₁, ẋ₂, s₁, s₂)
                    d1 = e₁ == typemin(Int) ? ldexp(h * s₁[idx], -e) :
                         ldexp(s₁[idx], e₁ - e)
                    d2 = e₂ == typemin(Int) ? ldexp(h * s₂[idx], -e) :
                         ldexp(s₂[idx], e₂ - e)
                    ẋ₁[idx] = (T(3) * d1 - d2) / T(2)
                    ẋ₂[idx] = (d1 + d2) / T(2)
                end
                if e != 0
                    x_prev = _spline_prev_work(integrator.state_prev, model, T)
                    @inbounds for idx in eachindex(x_prev, integrator.state_prev)
                        x_prev[idx] = ldexp(integrator.state_prev[idx], -e)
                    end
                else
                    x_prev = integrator.state_prev
                end
                extrapolate!(zero(T), x_prev, ẋ₂, one(T), solve_vn, ẋ₁, T(2), guess,
                    HermiteExtrapolation())
            elseif _endpoint_rhs_history(model)
                extrapolate!(t - h, integrator.state_prev, integrator.rhs_history[2],
                    t, vn, integrator.rhs_history[1], t + h, guess,
                    HermiteExtrapolation())
            else
                # `rhs_history` holds the midpoint vector fields `s₁` of `[t - h, t]` and `s₂`
                # of `[t - 2h, t - h]`. Linear extrapolation gives endpoint derivatives
                # `(3s₁ - s₂)/2` at `t` and `(s₁ + s₂)/2` at `t - h`, written into `state_work`
                # and `rhs_work` which the residual overwrites before reading.
                s₁ = integrator.rhs_history[1]
                s₂ = integrator.rhs_history[2]
                ẋ₁ = integrator.state_work
                ẋ₂ = integrator.rhs_work
                @. ẋ₁ = (3 * s₁ - s₂) / 2
                @. ẋ₂ = (s₁ + s₂) / 2
                extrapolate!(t - h, integrator.state_prev, ẋ₂, t, vn, ẋ₁, t + h, guess,
                    HermiteExtrapolation())
            end
        else
            t_start = e == 0 ? t : zero(T)
            _collision_startup_guess!(guess, solve_vn, t_start, h_g, solve_params)
        end
    else
        copyto!(guess, solve_vn)
    end

    copyto!(integrator.x0, guess)
    xsol, status = _run_solve!(integrator.solver, integrator.x0, solve_params, solve_options)

    if status.code !== GeometricSolvers.SUCCESS
        if catch_de && integrator.domain_error[] !== nothing
            throw(integrator.domain_error[])
        end
        e != 0 && (last_res[] = ldexp(last_res[], e))
        error(
            "the collision midpoint iteration did not converge in $(evals[]) evaluations ",
            "($(status.code)): the last residual is $(last_res[]), above ",
            _tolerance_description(integrator.abstol, integrator.reltol))
    end

    if xsol != integrator.last_x
        scratch = Base.mightalias(integrator.x0, xsol) ? similar(xsol) : integrator.x0
        _midpoint_residual!(scratch, xsol, solve_params)
    end

    # Compute and validate the accepted state before mutating `vn` or history buffers.
    integrator.state_work .= solve_vn .+ h_g .* integrator.rhs_work
    if e != 0
        _validate_accepted_state!(integrator.state_work, model)
        @inbounds for idx in eachindex(integrator.state_work)
            integrator.state_work[idx] = ldexp(integrator.state_work[idx], e)
        end
        _validate_unscaled_spline_state!(integrator.state_work, model)
        @inbounds for idx in eachindex(integrator.rhs_work)
            integrator.rhs_work[idx] = h_g * integrator.rhs_work[idx]
        end
        last_res[] = ldexp(last_res[], e)
    else
        if _endpoint_rhs_history(model)
            collisional_vectorfield!(integrator.rhs_work, integrator.state_work, model)
        else
            _validate_accepted_state!(integrator.state_work, model)
        end
    end

    copyto!(integrator.state_prev, vn)
    copyto!(vn, integrator.state_work)
    copyto!(integrator.rhs_history[2], integrator.rhs_history[1])
    copyto!(integrator.rhs_history[1], integrator.rhs_work)
    integrator.rhs_history_exp[2] = integrator.rhs_history_exp[1]
    integrator.rhs_history_exp[1] = e != 0 ? e : typemin(Int)
    integrator.step_count += 1
    integrator.t += h
    return (iterations = evals[], residual = last_res[])
end

"""
    run!(integrator::CollisionIntegrator, nsteps::Integer)
    run!(integrator::CollisionIntegrator, h5file::AbstractString, nsteps::Integer)
    run!(integrator::CollisionIntegrator, h5file::AbstractString; nsteps::Integer)

Advance `integrator` by `nsteps` steps using [`step!`](@ref) and return
`integrator.model.distribution`. When `h5file` is given, write every state (including the
initial state) to dataset `z` and the corresponding times to dataset `t`, closing the file on
return or error.

`nsteps == 0` returns cleanly without mutating state or calling the nonlinear solver.
`nsteps < 0` throws an `ArgumentError`.
"""
function run!(integrator::CollisionIntegrator, nsteps::Integer)
    nsteps ≥ 0 || throw(ArgumentError("run!: nsteps must be non-negative, got $nsteps"))
    for _ in 1:nsteps
        step!(integrator)
    end
    return integrator.model.distribution
end

function run!(integrator::CollisionIntegrator, h5file::AbstractString, nsteps::Integer)
    nsteps ≥ 0 || throw(ArgumentError("run!: nsteps must be non-negative, got $nsteps"))
    nsteps < typemax(Int) || throw(ArgumentError(
        "run!: nsteps must be less than typemax(Int), got $nsteps"))
    nsteps_int = Int(nsteps)
    state = state_array(integrator.model)
    T = eltype(state)
    sz = size(state)
    nt = Base.Checked.checked_add(nsteps_int, 1)
    colons = ntuple(_ -> Colon(), Val(ndims(state)))

    h5 = h5open(h5file, "w")
    try
        h5z = create_dataset(
            h5, "z", T, ((sz..., nt), (sz..., -1)), chunk = (sz..., 1))
        h5t = create_dataset(h5, "t", T, ((nt,), (-1,)), chunk = (1,))
        h5z[colons..., 1] = collect(state)
        h5t[1] = integrator.t
        for n in 1:nsteps_int
            step!(integrator)
            h5z[colons..., n + 1] = collect(state)
            h5t[n + 1] = integrator.t
        end
    finally
        close(h5)
    end
    return integrator.model.distribution
end

function run!(integrator::CollisionIntegrator, h5file::AbstractString; nsteps::Integer)
    return run!(integrator, h5file, nsteps)
end

# Opt-in `GeometricIntegratorsBase.AbstractGeometricIntegrator` adapter for
# `CollisionIntegrator`, keeping `CollisionIntegrator <: VlasovMethod` separate from the
# `AbstractGeometricIntegrator` protocol.
struct _CollisionAdapterMethod{SCT <: CollisionScheme} <:
       GeometricIntegratorsBase.GeometricMethod
    scheme::SCT
end

function GeometricIntegratorsBase.default_extrapolation(::_CollisionAdapterMethod)
    GeometricIntegratorsBase.NoExtrapolation()
end

function _collision_adapter_noop!(v̇, t, q, params)
    fill!(v̇, zero(eltype(v̇)))
    return v̇
end

struct _CollisionIntegratorSnapshot{T <: AbstractFloat, AT <: AbstractArray{T}}
    state_prev::AT
    rhs_history::Tuple{AT, AT}
    rhs_history_exp::Tuple{Int, Int}
    step_count::Int
    t::T
end

function _short_scalar_str(x::Integer)
    return typemin(Int128) ≤ x ≤ typemax(Int128) ? string(x) :
           "$(typeof(x)) (out of Int128 range)"
end

function _short_scalar_str(x)
    s = repr(x)
    return ncodeunits(s) ≤ 48 ? s : "$(typeof(x)) (truncated)"
end

function _check_adapter_step_count(
        t0::T, t1::T, Δt::T, expected_n::Union{Nothing, Int} = nothing) where {
        T <: AbstractFloat}
    W = promote_type(T, Float64)
    q = (W(t1) - W(t0)) / W(Δt)
    isfinite(q) && round(q) < W(typemax(Int)) || throw(ArgumentError(
        "CollisionGeometricIntegrator: step count for timespan ($(_short_scalar_str(t0)), $(_short_scalar_str(t1))) and Δt = $(_short_scalar_str(Δt)) exceeds representable Int range"))
    nt = GeometricEquations.ntimesteps((t0, t1), Δt)
    if expected_n === nothing
        nt ≥ 1 || throw(ArgumentError(
            "CollisionGeometricIntegrator: tspan width $(_short_scalar_str(t1 - t0)) produces 0 steps (< 1) for Δt = $(_short_scalar_str(Δt))"))
    elseif nt != expected_n
        throw(ArgumentError(
            "CollisionGeometricIntegrator: nsteps = $expected_n cannot be represented exactly in $T with Δt = $(_short_scalar_str(Δt)) (gives $nt steps)"))
    end
    return nt
end

"""
    CollisionGeometricIntegrator(integrator::CollisionIntegrator, nsteps::Integer)
    CollisionGeometricIntegrator(integrator::CollisionIntegrator, tspan::Tuple{Real, Real})
    CollisionGeometricIntegrator(model::CollisionOperator, Δt::Real, nsteps::Integer; kwargs...)
    CollisionGeometricIntegrator(model::CollisionOperator, tspan::Tuple{Real, Real}, Δt::Real; kwargs...)

Opt-in `GeometricIntegratorsBase.AbstractGeometricIntegrator` adapter wrapping a
[`CollisionIntegrator`](@ref) so it can be driven through `GeometricIntegratorsBase.integrate!`,
`GeometricIntegrators.integrate`, or `GeometricIntegratorsBase.init` / `step!` / `solve!`.

Each step delegates directly to `step!(integrator)`, preserving all [`CollisionIntegrator`](@ref)
nonlinear-solve safeguards (`ldexp` scaling, `DomainError` recovery, positivity validation,
Kronecker-preconditioned GMRES, and rollback on failure) and producing step-for-step identical
states to calling `step!` directly. Calling `reset!` (triggered automatically by `init` at
`n₁ == 1`) restores the wrapped `CollisionIntegrator` to the adapter's initial state and step
history so repeated `integrate` calls are reproducible.
"""
struct CollisionGeometricIntegrator{
    CIT <: CollisionIntegrator,
    PT <: GeometricEquations.ODEProblem,
    MT <: _CollisionAdapterMethod,
    T <: AbstractFloat,
    SNT <: _CollisionIntegratorSnapshot{T}
} <: AbstractGeometricIntegrator
    integrator::CIT
    problem::PT
    method::MT
    cache::GeometricIntegratorsBase.NoCache{T}
    initial_snapshot::SNT
end

function _build_collision_adapter(
        integrator::CollisionIntegrator, t0::T, t1::T) where {T <: AbstractFloat}
    q0 = copy(state_array(integrator.model))
    prob = GeometricEquations.ODEProblem(_collision_adapter_noop!, (t0, t1),
        integrator.Δt, q0)::GeometricEquations.ODEProblem
    m = _CollisionAdapterMethod(integrator.scheme)
    c = GeometricIntegratorsBase.NoCache{T}()
    snap = _CollisionIntegratorSnapshot(
        copy(integrator.state_prev),
        (copy(integrator.rhs_history[1]), copy(integrator.rhs_history[2])),
        (integrator.rhs_history_exp[1], integrator.rhs_history_exp[2]),
        integrator.step_count,
        integrator.t)
    return CollisionGeometricIntegrator{
        typeof(integrator), typeof(prob), typeof(m), T, typeof(snap)}(
        integrator, prob, m, c, snap)
end

function CollisionGeometricIntegrator(integrator::CollisionIntegrator, nsteps::Integer)
    nsteps isa Bool && throw(ArgumentError(
        "CollisionGeometricIntegrator: nsteps must be an integer ≥ 1, got $(repr(nsteps))"))
    nsteps ≥ 1 || throw(ArgumentError(
        "CollisionGeometricIntegrator: nsteps must be ≥ 1, got $(_short_scalar_str(nsteps))"))
    nsteps < typemax(Int) || throw(ArgumentError(
        "CollisionGeometricIntegrator: nsteps must be < typemax(Int), got $(_short_scalar_str(nsteps))"))
    n = Int(nsteps)
    T = typeof(integrator.Δt)
    t0 = integrator.t
    t1 = t0 + T(n) * integrator.Δt
    isfinite(t1) && t1 > t0 || throw(ArgumentError(
        "CollisionGeometricIntegrator: nsteps = $n produces a non-finite or non-increasing time span ($t0, $t1) in $T"))
    _check_adapter_step_count(t0, t1, integrator.Δt, n)
    return _build_collision_adapter(integrator, t0, t1)
end

function CollisionGeometricIntegrator(
        integrator::CollisionIntegrator, tspan::Tuple{Real, Real})
    (tspan[1] isa Bool || tspan[2] isa Bool) && throw(ArgumentError(
        "CollisionGeometricIntegrator: tspan endpoints must be real numbers, not Bool, got $tspan"))
    T = typeof(integrator.Δt)
    t0 = T(tspan[1])
    t1 = T(tspan[2])
    isfinite(t0) && isfinite(t1) && t1 > t0 || throw(ArgumentError(
        "CollisionGeometricIntegrator: tspan must be finite with tspan[2] > tspan[1] in $T, got ($(_short_scalar_str(tspan[1])), $(_short_scalar_str(tspan[2])))"))
    isfinite(t1 - t0) || throw(ArgumentError(
        "CollisionGeometricIntegrator: tspan width overflows in $T for ($t0, $t1)"))
    _check_adapter_step_count(t0, t1, integrator.Δt)
    return _build_collision_adapter(integrator, t0, t1)
end

function CollisionGeometricIntegrator(
        model::CollisionOperator, Δt::Real, nsteps::Integer; kwargs...)
    return CollisionGeometricIntegrator(CollisionIntegrator(model, Δt; kwargs...), nsteps)
end

function CollisionGeometricIntegrator(
        model::CollisionOperator, tspan::Tuple{Real, Real}, Δt::Real; kwargs...)
    return CollisionGeometricIntegrator(CollisionIntegrator(model, Δt; kwargs...), tspan)
end

GeometricEquations.problem(int::CollisionGeometricIntegrator) = int.problem
GeometricIntegratorsBase.method(int::CollisionGeometricIntegrator) = int.method
GeometricIntegratorsBase.cache(int::CollisionGeometricIntegrator) = int.cache
GeometricIntegratorsBase.solver(::CollisionGeometricIntegrator) = nothing
function GeometricIntegratorsBase.initial_guess!(
        sol, history, params, ::CollisionGeometricIntegrator)
    return nothing
end

function reset!(int::CollisionGeometricIntegrator)
    ci = int.integrator
    snap = int.initial_snapshot
    q0 = int.problem.ics.q
    vn = state_array(ci.model)
    copyto!(vn, q0)
    copyto!(ci.state_prev, snap.state_prev)
    copyto!(ci.rhs_history[1], snap.rhs_history[1])
    copyto!(ci.rhs_history[2], snap.rhs_history[2])
    ci.rhs_history_exp[1] = snap.rhs_history_exp[1]
    ci.rhs_history_exp[2] = snap.rhs_history_exp[2]
    ci.step_count = snap.step_count
    ci.t = snap.t
    return nothing
end

function GeometricIntegratorsBase.integrate_step!(
        sol, history, params, int::CollisionGeometricIntegrator)
    ci = int.integrator
    vn = state_array(ci.model)
    copyto!(vn, sol.q)
    step!(ci)
    copyto!(sol.q, vn)
    return nothing
end
