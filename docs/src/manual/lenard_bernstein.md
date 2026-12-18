```@meta
CurrentModule = VlasovMethods
```

# Lenard–Bernstein collisions

The Lenard–Bernstein operator is the simplest collision operator that relaxes a distribution to a
Maxwellian. In one velocity dimension, the conservative form of the PD-LB manuscript is

```math
\frac{\partial f}{\partial t} = \nu \, \frac{\partial}{\partial v}
  \left( \frac{\partial f}{\partial v} + (A_1 + A_2 v) f \right) ,
```

with the collision frequency ``\nu``. The coefficients ``A_1`` and ``A_2`` are chosen so that the
operator conserves the momentum and the energy. With ``A_1 = 0`` and ``A_2 = 1`` it is the plain
operator, which conserves the mass only and relaxes every distribution to the unit Maxwellian.

## The particle discretisation

The operator is a continuity equation ``\partial_t f + \partial_v (a f) = 0`` with the transport
velocity ``a = -\nu (\partial_v f / f + A_1 + A_2 v)``. The particles move with this velocity.
The ratio ``\partial_v f / f`` is not defined for the particle measure, so the particles are
projected onto a spline ``f_s`` at every evaluation, and the ratio is that of ``f_s``:

```math
\dot{v}_\alpha = - \nu \left( \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} + A_1 + A_2 v_\alpha \right) .
```

Every model on this page therefore takes two distributions: the
[`ParticleDistribution`](@ref) that carries the state, and a [`SplineDistribution`](@ref),
wrapped in a [`CollisionEntropy`](@ref), that receives the projection.

```julia
model = ConservativeLenardBernstein(pdist, CollisionEntropy(sdist); ν = 1.0)
```

The projection is the ``L^2`` projection of [Projections](projections.md). Two of its
properties limit every run:

  - A particle outside the velocity domain of the spline throws a `DomainError`. Choose the
    domain wide enough for the whole run, or give the mesh oversized end cells.
  - The projection of a sparse particle sample can be negative where the sample is thin. The
    operators that divide by ``f_s`` throw a `DomainError` where ``f_s \le 0`` at a particle.
    More particles or fewer basis functions help. A positivity-preserving projection is not
    implemented; K8 of `KNOWN_ISSUES.md` records it.

## The three operators of the PD-LB manuscript

| model | right-hand side | conserves | default integrator |
|:--|:--|:--|:--|
| [`LenardBernstein`](@ref) | ``-\nu (f_s'/f_s + v)`` | mass | `RK438()` |
| [`ConservativeLenardBernstein`](@ref) | ``-\nu (f_s'/f_s + A_1 + A_2 v)`` | mass, momentum, energy | `ImplicitMidpoint()` |
| [`RescaledConservativeLenardBernstein`](@ref) | ``-\nu (A_1 f_s'/f_s + A_2 + v)`` | mass, momentum, energy | `ImplicitMidpoint()` |

The conservative coefficients solve the ``2 \times 2`` system of [`compute_coefficients`](@ref),
which states that ``\sum_\alpha w_\alpha \dot{v}_\alpha = 0`` and
``\sum_\alpha w_\alpha v_\alpha \dot{v}_\alpha = 0``. The rescaled operator divides the
conservative right-hand side by ``A_2``, which is a rescaling of the time; its coefficients are
those of [`compute_coefficients_rclb`](@ref).

The conservation of the particle momentum and energy holds on every basis, because the
coefficients are solved from the particle sums. The moments of ``f_s`` agree with those of the
particles only where the basis reproduces ``1``, ``v`` and ``v^2``: the default `Free()`
boundary condition does, and `ConservativeLenardBernstein` warns on a basis that does not. The
entropy of ``f_s`` describes the evolved particles only on such a basis.

[`GeometricIntegrator`](@ref) advances each model as an ODE of the particle velocities. The
implicit midpoint rule conserves the quadratic invariant ``\sum_\alpha w_\alpha v_\alpha^2``
exactly, so the conservative operators keep the momentum and the energy to rounding:

```@example clb
using HDF5
using Random
using VlasovMethods
using GeometricIntegrators: timesteps
using ParticleMethods: ParticleTrajectory

Random.seed!(1)
pdist = ParticleDistribution(1, 1, 200)
pdist.particles.v .= 2 .+ randn(1, 200)
pdist.particles.w .= 1 / 200
sdist = SplineDistribution(1, 1, 21, 4, (-10.0, 10.0))

model = ConservativeLenardBernstein(pdist, CollisionEntropy(sdist); ν = 1.0)
method = VlasovMethods.GeometricIntegrator(model, (0.0, 0.5), 0.02)

# `run!` writes a `ParticleTrajectory` of the particle list; `traj[s].v` holds the velocities at
# the `s`-th time
h5file = tempname() * ".hdf5"
run!(method, h5file)
v, t = h5open(h5file, "r") do h5
    traj = ParticleTrajectory(h5)
    stack(traj[s].v[1, :] for s in eachindex(traj)), timesteps(traj)
end

w = pdist.particles.w[1, :]
mass = [sum(w) for s in axes(v, 2)]
momentum = [sum(w .* v[:, s]) for s in axes(v, 2)]
energy = [sum(w .* v[:, s] .^ 2) for s in axes(v, 2)]

using CairoMakie
CairoMakie.activate!(type = "png")
plot_conservation(t, (mass, momentum, energy))
```

The momentum and the energy drift at the level of rounding. The mass does not change at all, so
its line is drawn one decade below the smallest drift on the axis; [Plotting](plotting.md)
describes this convention.

With `ImplicitMidpoint()`, the `GeometricIntegrator` of each of the three models solves a step
with GeometricSolvers' Newton method and GMRES on the forward-mode Jacobian–vector product, so it
holds no ``N \times N`` matrix for ``N`` particles. The keyword `solver` takes another nonlinear
solver; `solver = nothing` takes the dense Newton method of GeometricIntegrators, whose storage
and time per step grow as ``N^2`` and ``N^3``. The docstring of each `GeometricIntegrator`
method gives the defaults.

The right-hand side at a given state shows how the operator moves each particle. The vector
field of the method is `method.equation.equation.v`:

```@example clb
problem = method.equation
panels = map((1, length(t))) do s
    vₛ = copy(v[:, s])
    v̇ₛ = zero(vₛ)
    problem.equation.v(v̇ₛ, t[s], vₛ, problem.parameters)
    fₛ = deepcopy(projection(vₛ, pdist, sdist))
    (v = vₛ, v̇ = v̇ₛ, f = fₛ, df = derivative(fₛ), title = "t = $(t[s])")
end
plot_velocity_projections(panels; vdomain = (-10.0, 10.0))
```

## The metriplectic operator (particles and pure B-splines)

The metriplectic formulation writes the collision operator as a symmetric positive semi-definite
metric bracket of the discrete entropy ``S_h = \int f_s \log |f_s| \, \mathrm{d}v``
([`CollisionEntropy`](@ref)). [`MetriplecticLenardBernstein`](@ref) is a subtype of
`CollisionOperator` that implements both the **particle** discretisation (1D and 2D
velocity spaces) and the **pure B-spline Galerkin** discretisation (1D and 2D velocity spaces)
under the same model type, bracket choices, and [`CollisionIntegrator`](@ref) /
[`discrete_gradient_step!`](@ref) interface.

Two metric brackets are implemented, which differ by a positive state-dependent scalar factor
and share the same Maxwellian equilibria:

  - [`DoughertyBracket`](@ref) (the default): kernel ``\theta I + c \otimes c`` in ``d`` velocity
    dimensions (reducing to ``\theta + (v - u)(v' - u)`` in 1D), where ``u`` is the mean velocity,
    ``c = v - u``, and ``\theta = \tfrac{1}{d} \mathrm{tr}(T)`` is the scalar temperature.
  - [`JeyakumarBracket`](@ref): the Dougherty bracket multiplied by ``n / \theta``, so its
    relaxation rate scales with ``\nu n / \theta`` whereas the Dougherty relaxation rate is
    ``\nu``.

### Particle discretisation (1D and 2D)

On a [`ParticleDistribution`](@ref) of velocity dimension ``d \ge 1``, the covariant Gram
bracket advances particle velocities via

```math
\dot{v}_\gamma = \nu \sum_\beta \mathbb{G}_{\gamma\beta} \, \frac{\partial S_h}{\partial v_\beta} ,
\qquad S_h = \int f_s \log |f_s| \, \mathrm{d}v .
```

The gradient ``\partial S_h / \partial v_\alpha`` differentiates the ``L^2`` projection of
``1 + \log |f_s|`` ([`compute_J!`](@ref)), rather than the pointwise ratio ``f_s'/f_s``. Because
``\log |f_s|`` is defined wherever ``f_s \ne 0``, this operator does not stop when the ``L^2``
projection undershoots below zero; only a quadrature node with ``f_s = 0`` throws a
`DomainError`. Both momentum and kinetic energy lie in the null space of ``\mathbb{G}`` for any
entropy gradient, and ``\mathbb{G}`` is symmetric negative semi-definite, so ``S_h`` decreases
along exact trajectories.

[`CollisionIntegrator`](@ref) advances particle `MetriplecticLenardBernstein` with
[`MidpointScheme`](@ref) by default (Anderson-accelerated fixed-point fallback in
`GeometricSolvers` with startup midpoint and cubic Hermite extrapolation) or with
[`DiscreteGradientScheme`](@ref) (`GonzalezGradient()` or `AVFGradient(nq)`) for a discrete
H-theorem, which holds for `GonzalezGradient()` to rounding and for `AVFGradient(nq)` to the
quadrature error of its Gauss–Legendre rule:

```@example mplb
using LinearAlgebra
using Random
using VlasovMethods

Random.seed!(1)
npart = 200
pdist = ParticleDistribution(1, 1, npart)
pdist.particles.v .= 2 .+ randn(1, npart)
pdist.particles.w .= 1 / npart
sdist = SplineDistribution(1, 1, 21, 4, (-10.0, 10.0))

model = MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist);
    ν = 1.0, bracket = DoughertyBracket())

function march(model, Δt, nsteps)
    v₀ = copy(model.distribution.particles.v[1, :])
    v = zeros(length(v₀), nsteps + 1)
    v[:, 1] = v₀
    abstol = 8 * eps() * norm(v₀)
    integrator = CollisionIntegrator(model, Δt; scheme = MidpointScheme(), abstol)
    for k in 1:nsteps
        step!(integrator)
        v[:, k + 1] = model.distribution.particles.v[1, :]
    end
    return v
end

v = march(model, 1e-3, 30)

w = pdist.particles.w[1, :]
entropy = CollisionEntropy(sdist)
S = map(axes(v, 2)) do s
    projection(v[:, s], pdist, sdist)
    entropy()
end
(momentum_drift = abs(sum(w .* v[:, end]) - sum(w .* v[:, 1])),
 energy_drift = abs(sum(w .* v[:, end] .^ 2) - sum(w .* v[:, 1] .^ 2)),
 entropy_decreases = issorted(S; rev = true))
```

[`step!`](@ref) reads the particle weights from the model and updates the stored particle
velocities in place once a step is accepted and validated. A solve that does not converge throws
an error that names the return code, the residual, and the evaluation count.

### Pure B-spline Galerkin discretisation (1D and 2D)

Passing a [`SplineDistribution`](@ref) directly as the state distribution constructs the pure
B-spline Galerkin metriplectic operator:

```julia
sdist = SplineDistribution(1, 1, 37, 4, (-5.5, 6.5))
initialize!(sdist, SkewedBimodal())
model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
    ν = 1.0, bracket = DoughertyBracket(), mobility = abs)
integrator = CollisionIntegrator(model, 0.02; abstol = 1e-10)
run!(integrator, 20)
```

In the spline coefficient vector ``\mathbf{f} \in \mathbb{R}^M``, the semi-discrete equation is

```math
\mathbb{M} \dot{\mathbf{f}} = -\nu \, \mathbb{L}_{\mathrm{D}}(\mathbf{f}) \, \mathbb{M}^{-1}
  \nabla_{\mathbf{f}} S_h(\mathbf{f}) ,
```

where ``\mathbb{L}_{\mathrm{D}}`` is factored in ``O(Q)`` operations as a sparse stiffness term
minus a rank-``(d + 1)`` projection using the mobility-weighted moments ``(n_\mu, u_\mu, \theta_\mu)``
with mobility ``\mu(f_h) = |f_h|`` (`mobility = abs`, the default, which keeps
``\mathbb{L}_{\mathrm{D}}`` symmetric positive semi-definite even where ``f_h < 0``) or
``\mu(f_h) = f_h`` (`mobility = identity`). On a clamped `Free()` basis of polynomial degree
``p \ge 2``, the quadratic invariants ``\{1, v_1, \dots, v_d, |v|^2\}`` lie in the spline space,
so mass, momentum, and kinetic energy are exact Casimirs of ``\mathbb{L}_{\mathrm{D}}`` (and of
[`JeyakumarBracket`](@ref), which rescales by ``n_\mu / \theta_\mu``).

[`CollisionIntegrator`](@ref) defaults to [`DiscreteGradientScheme`](@ref)`(`[`AVFGradient`](@ref)`(5))`
solved by `GeometricSolvers.Newton` (dense `LUFactorization` for ``M \le 128`` and Kronecker
frozen-stiffness preconditioned `GMRES` for larger ``M``), preserving mass, momentum, and energy
to solver tolerance. The discrete entropy decay ``S_h(\mathbf{f}^{n+1}) \le S_h(\mathbf{f}^n)``
holds for [`AVFGradient`](@ref) to the quadrature error of its Gauss–Legendre rule, and for
[`GonzalezGradient`](@ref) to rounding. [`MidpointScheme`](@ref) and [`GonzalezGradient`](@ref)
are also supported.

## Related collision formulations

Beside the particle and pure B-spline Lenard–Bernstein operators, VlasovMethods includes two
further collision representations:

  - **Grid-based reduced collision tensors**: `CollisionTensor` and
    `ReducedCollisionTensor` (see [Grid-based reduced tensors](grid_tensors.md))
    implement quadratic and cubic finite-difference collision stencils for Galerkin reduced-order
    models.
  - **Coadjoint-orbit Lindblad collisions**: [`CoadjointLindbladCollision`](@ref) (see
    [Coadjoint-orbit library](../library/coadjoint.md)) provides dissipative Lindblad collision
    steps for the coadjoint-orbit dynamical low-rank formulation.

See [Collision diagnostics and benchmarks](collision_diagnostics.md) for the analytical
Mehler-kernel and cumulant checks, and
[Metriplectic Lenard–Bernstein runs](../scripts/collisions.md#Metriplectic-particle-and-spline-Lenard–Bernstein-runs)
for the command-line driver `scripts/lenard_bernstein.jl`.
