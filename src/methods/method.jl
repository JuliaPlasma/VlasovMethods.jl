
abstract type VlasovMethod end

abstract type ParticleMethod <: VlasovMethod end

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

# One solve of the `GeometricSolvers` solver `solver` from `x` with the options of this step,
# which keeps the state that the solve returns.
function _run_solve!(solver, x, params, options)
    xsol, status, state = GeometricSolvers.solve!!(
        solver.state, solver.prob, x, solver.method, params, options)
    solver.state === state || (solver.state = state)
    return xsol, status
end
