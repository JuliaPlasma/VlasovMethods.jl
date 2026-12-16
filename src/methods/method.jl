
abstract type VlasovMethod end

abstract type ParticleMethod <: VlasovMethod end

# Default nonlinear solver for the Landau midpoint and discrete-gradient collision steps:
# Type-II Anderson acceleration of depth 4 over undamped Picard, falling back to damped
# Anderson acceleration of depth 6 with relaxed Pollock–Rebholz filters on stiff steps.
const _LANDAU_DEFAULT_METHOD = GeometricSolvers.Fallback(
    GeometricSolvers.Anderson(4),
    GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 6;
        c_s = 0.01, M_alpha = 1e4))

# Default nonlinear solver for the metriplectic Lenard–Bernstein implicit midpoint step:
# Type-II Anderson acceleration of depth 4 over undamped Picard, falling back to damped
# Anderson acceleration of depth 8 with relaxed Pollock–Rebholz filters on stiff tail steps.
const _MLB_DEFAULT_METHOD = GeometricSolvers.Fallback(
    GeometricSolvers.Anderson(4),
    GeometricSolvers.Anderson(GeometricSolvers.Picard(; damping = 0.5), 8;
        c_s = 0.01, M_alpha = 1e4))

# Whether a `GeometricSolvers` nonlinear method reads a Jacobian or Jacobian–vector product.
# Fixed-point and multisecant methods with `Static` globalization do not, so their
# `NonlinearProblem` carries a stub Jacobian and `init` skips ForwardDiff buffer preparation.
_needs_jacobian(::GeometricSolvers.Picard{<:Any, <:GeometricSolvers.Static}) = false
_needs_jacobian(m::GeometricSolvers.Anderson) = _needs_jacobian(m.member)
_needs_jacobian(m::GeometricSolvers.Broyden) = _needs_jacobian(m.member)
_needs_jacobian(m::GeometricSolvers.Fallback) = any(_needs_jacobian, m.members)
_needs_jacobian(_) = true

# The `max_iterations` of each member of `method` for the step budget `max_iters` of the
# collision steps: a solve evaluates `F(x₀)` and then takes `max_iters - 1` outer iterations, so
# plain `Picard` makes `max_iters` evaluations. A `Fallback` of `m` members runs every member,
# each from `x₀` with `fld(max_iters - 1, m)` iterations. No share falls as `max_iters` grows, so a
# larger budget only lengthens each member's solve, and a member that succeeds still succeeds.
_member_iterations(method, max_iters::Integer) = fld(max_iters - 1, _member_count(method))
_member_count(m::GeometricSolvers.Fallback) = length(m.members)
_member_count(_) = 1

function _collision_options(::Type{T}, abstol, reltol, max_iterations,
        norm = GeometricSolvers.MaxNorm()) where {T}
    # `GeometricSolvers.Options` stores `max_iterations` as `Int32` for every element type `T`;
    # clamp larger budgets rather than raising `InexactError`.
    clamped_iters = Int32(min(max_iterations, typemax(Int32)))
    GeometricSolvers.Options(T;
        f_abstol = T(abstol),
        f_reltol = T(reltol),
        x_abstol = zero(T),
        x_reltol = zero(T),
        max_iterations = clamped_iters,
        max_stalls = 10,
        norm = norm,
        rate_test = false,
        roundoff = false)
end

function _tolerance_description(abstol, reltol)
    iszero(reltol) && return "abstol = $abstol"
    iszero(abstol) && return "reltol = $reltol"
    return "abstol = $abstol, reltol = $reltol"
end

# One solve of the `GeometricSolvers` solver `solver` from `x` with the options of this step,
# which keeps the state that the solve returns.
function _run_solve!(solver, x, params, options)
    xsol, status, state = GeometricSolvers.solve!!(
        solver.state, solver.prob, x, solver.method, params, options)
    solver.state === state || (solver.state = state)
    return xsol, status
end
