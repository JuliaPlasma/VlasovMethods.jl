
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
