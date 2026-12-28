```@meta
CurrentModule = VlasovMethods
```

# Landau collisions

The Landau operator describes the collisions of charged particles. For one species in two velocity
dimensions it reads

```math
\frac{\partial f}{\partial t} = \nu \, \nabla_v \cdot \int U(v - v') \,
  \bigl( f(v') \nabla_v f(v) - f(v) \nabla_{v'} f(v') \bigr) \, dv' ,
```

with the kernel

```math
U(u) = |u|^{\gamma + 2} \left( \mathbb{I} - \frac{u \otimes u}{|u|^2} \right) .
```

The exponent ``\gamma = -3`` is the Coulomb case, and ``\gamma = 0`` gives the Maxwell molecules.
[`kernel`](@ref) evaluates ``U``. The operator conserves the mass, the momentum and the energy,
and it decreases the entropy ``\int f \log f \, dv``.

The package implements three 2D Landau discretisations under the common
`CollisionOperator` and [`CollisionIntegrator`](@ref) interface. All three share the
kernel [`kernel`](@ref) and the discrete collision entropy
``S_h = \int f_s \log |f_s| \, \mathrm{d}v`` ([`CollisionEntropy`](@ref)):

| model | discretisation | vector field | default time integrator |
|:--|:--|:--|:--|
| [`PairwiseLandau`](@ref) | particle-pair (MP-L main text) | ``\nu \, \mathbb{G}(v) \nabla S_h(v)``, summed over particle pairs | [`CollisionIntegrator`](@ref) with [`DiscreteGradientScheme`](@ref)`(`[`GonzalezGradient`](@ref)`())` |
| [`Landau`](@ref)`(pdist, ent)` | particle-spline (MP-L appendix) | minimum-norm solve ``-\nu \mathbb{K}^+ \mathbb{L} \mathbb{L}_k`` | [`CollisionIntegrator`](@ref) with [`MidpointScheme`](@ref)`()` |
| [`Landau`](@ref)`(sdist, ent)` | pure B-spline Galerkin | ``-\nu \mathbb{M}^{-1} \mathbb{L}_{\mathrm{L}}(\mathbf{f}) \mathbb{M}^{-1} \nabla S_h`` (`:sparsified` or `:dense`) | [`CollisionIntegrator`](@ref) with [`DiscreteGradientScheme`](@ref)`(`[`AVFGradient`](@ref)`(5))` |

## The particle-pair method

[`PairwiseLandau`](@ref) is the gradient system

```math
\dot{v}_\gamma = - \nu \sum_{\alpha \ne \gamma} w_\alpha \, U(v_\gamma - v_\alpha)
  \bigl( \psi_\gamma - \psi_\alpha \bigr) , \qquad
\psi_\alpha = \sum_k \mathbb{L}_k \nabla \varphi_k(v_\alpha) ,
```

where ``\mathbb{L}_k`` is the ``L^2`` projection of ``1 + \log |f_s|`` onto the spline basis
([`compute_J!`](@ref)). The sum over the particle pairs makes the matrix ``\mathbb{G}`` of
[`apply_G!`](@ref) symmetric and negative semi-definite, and its null space holds the momentum and
the energy. The cost of one evaluation is ``O(N^2)`` kernel evaluations.

[`discrete_gradient_step!`](@ref) takes one step of the discrete gradient method

```math
\frac{v^{n+1} - v^n}{\Delta t} = \nu \, \mathbb{G}\!\left( \frac{v^n + v^{n+1}}{2} \right)
  \bar{\nabla} S_h(v^n, v^{n+1}) ,
```

solved by a fixed-point iteration to the absolute residual `abstol`. The step writes the new
velocities into the particles, and returns the number of iterations and the final residual. It
conserves the momentum to rounding and the energy to the tolerance of the iteration. The discrete
gradient gives the discrete H-theorem at the fixed point of the iteration, which the accepted
state misses by a residual of at most `abstol`. Two discrete gradients are re-exported from
`GeometricIntegrators`: [`GonzalezGradient`](@ref), the default and the choice of the manuscript,
gives it to rounding, and [`MeanValueGradient`](@ref) (aliased as [`AVFGradient`](@ref)), the
average of the gradient along the segment, gives it to the quadrature error of its rule. For
integration through `GeometricIntegrators`'s `AbstractGeometricIntegrator` protocol, wrap a
[`CollisionIntegrator`](@ref) in [`CollisionGeometricIntegrator`](@ref).

The example below relaxes the BKW profile of 200 particles over 20 steps, on quadratic splines of
8 cells per axis:

```@example pairwise
using VlasovMethods

dist = initialize!(ParticleDistribution(1, 2, 200), BKWDistribution(0.2))

# the velocity domain covers the sample with a margin
halfwidth = 1.5 * maximum(abs, dist.particles.v)
sdist = SplineDistribution(1, 2, 9, 3, (-halfwidth, halfwidth))

model = PairwiseLandau(dist, CollisionEntropy(sdist); γ = -3, ν = 1.0)

w = vec(dist.particles.w)
entropy = CollisionEntropy(sdist)
function diagnostics(v)
    projection(v, dist, sdist)
    return (momentum = v * w, energy = sum(w .* vec(sum(abs2, v; dims = 1))) / 2,
        entropy = entropy())
end

before = diagnostics(copy(dist.particles.v))
iterations = [discrete_gradient_step!(model, 1e-4; abstol = 1e-10).iterations for k in 1:20]
after = diagnostics(copy(dist.particles.v))

(iterations = iterations,
 momentum_drift = maximum(abs, after.momentum .- before.momentum),
 energy_drift = abs(after.energy - before.energy) / before.energy,
 entropy = (before.entropy, after.entropy))
```

The momentum and the energy drift at the level of rounding, and the entropy decreases.

### Errors

The step refuses what the scheme cannot handle. Two particles of equal velocities throw a
`DomainError`, because the kernel of a particle pair at ``u = 0`` is not defined; for
``\gamma < -2`` so do two velocities whose distance is too small for the kernel to be finite. A particle that leaves the
velocity domain of the spline throws the `DomainError` of the projection. A fixed-point iteration
that does not reach `abstol` in `max_iters` iterations throws an `ErrorException`. In each case,
the particles keep the velocities of the last accepted step. The docstring of
[`discrete_gradient_step!`](@ref) lists the residual floor that bounds a useful `abstol`.

## The particle-spline method (MP-L appendix)

[`Landau`](@ref) constructed with a [`ParticleDistribution`](@ref) is the method of the appendix
of MP-L. It assembles the spline matrix

```math
\mathbb{L}_{ij} = \frac{1}{2} \int\!\!\int
  \bigl( \nabla \varphi_i(v) - \nabla \varphi_i(v') \bigr) \cdot
  |f_s(v)| \, U(v - v') \, |f_s(v')| \,
  \bigl( \nabla \varphi_j(v) - \nabla \varphi_j(v') \bigr) \, dv \, dv'
```

of [`compute_L!`](@ref) on the tensor-product quadrature grid, at a cost of ``O(Q^2)`` kernel
evaluations for ``Q`` quadrature points, and the matrices
``\mathbb{K}_{k,\alpha} = w_\alpha \nabla \varphi_k(v_\alpha)`` of [`compute_K!`](@ref). The
velocities are the minimum-norm solution
``\dot{v} = -\nu \, \mathbb{K}^{+} \mathbb{L} \, \mathbb{L}_k`` of the stacked matrix
``\mathbb{K} = [\mathbb{K}_1 \; \mathbb{K}_2]`` of ``M`` rows and ``dN`` columns.
The appendix needs
``\mathbb{K} \mathbb{K}^{+} \mathbb{L} \, \mathbb{L}_k = \mathbb{L} \, \mathbb{L}_k``, which holds
where ``\mathbb{K}`` has the rank ``M - 1``, because the constants span the null space of
``\mathbb{K}^T``. That requires at least as many particle velocity components as basis functions
less one, ``dN \ge M - 1``, and a particle in the support of every basis function. The solve is
the SVD of a `GeometricSolvers.LinearProblem`, truncated at the numerical rank of ``\mathbb{K}``,
the number of its singular values above the rounding level `√max(M, dN) eps σ₁`. Where that rank is
below ``M - 1``, the evaluation of the vector field throws a `DomainError` that names the rank and
the number of basis functions with no particle in their support.

[`CollisionIntegrator`](@ref) with [`MidpointScheme`](@ref) advances particle `Landau` by
implicit-midpoint steps, solved by GeometricSolvers with an Anderson-accelerated fixed-point
fallback by default. The implicit midpoint rule is not a discrete gradient, so no discrete
H-theorem holds for the particle-spline method. The integrator owns the nonlinear solver
workspace and extrapolation history:

```julia
landau = Landau(dist, CollisionEntropy(sdist); γ = -3, ν = 1.0)
integrator = CollisionIntegrator(landau, Δt; scheme = MidpointScheme(), abstol = 1e-10)
run!(integrator, nsteps)
```

## The pure B-spline Galerkin method

Passing a 2D [`SplineDistribution`](@ref) directly as the state distribution constructs the pure
B-spline metriplectic Landau operator, advancing the spline coefficients ``\mathbf{f} \in \mathbb{R}^M``
without particles:

```math
\mathbb{M} \dot{\mathbf{f}} = -\nu \, \mathbb{L}_{\mathrm{L}}(\mathbf{f}) \, \mathbb{M}^{-1}
  \nabla_{\mathbf{f}} S_h(\mathbf{f}) ,
```

where the symmetric positive semi-definite Landau bracket matrix is

```math
\bigl(\mathbb{L}_{\mathrm{L}}(\mathbf{f})\bigr)_{ij} = \frac{1}{2} \int\!\!\int
  \mu(f_h(v)) \, \mu(f_h(v')) \,
  \bigl(\nabla \varphi_i(v) - \nabla \varphi_i(v')\bigr)^{\!\top} U(v - v')
  \bigl(\nabla \varphi_j(v) - \nabla \varphi_j(v')\bigr) \, \mathrm{d}v \, \mathrm{d}v' .
```

Two formulations and two mobility choices are selectable by keyword arguments:

  - `formulation = :sparsified` (the default): matrix-free ``(A, K)`` evaluation in ``O(Q + M)``
    storage, exploiting the antisymmetry of ``\nabla \varphi(v) - \nabla \varphi(v')`` without
    forming the dense ``M \times M`` matrix ``\mathbb{L}_{\mathrm{L}}``.
  - `formulation = :dense`: chunked reference assembly in ``O(Q \cdot \text{chunk} + M^2)``
    storage, agreeing with `:sparsified` to machine precision (and exposing
    `assemble_bracket_matrix!` for spectral and Casimir diagnostics).
  - `mobility = abs` (the default): ``\mu(f_h) = |f_h|``, keeping ``\mathbb{L}_{\mathrm{L}}``
    symmetric positive semi-definite even where ``f_h`` undershoots below zero.
  - `mobility = identity`: signed Kraus–Hirvijoki mobility ``\mu(f_h) = f_h`` (M. Kraus and
    E. Hirvijoki, Phys. Plasmas 24, 102311, 2017,
    [doi:10.1063/1.4998610](https://doi.org/10.1063/1.4998610)).

On a clamped `Free()` B-spline basis of degree ``p \ge 2``, mass, momentum, and kinetic energy
are exact Casimirs of ``\mathbb{L}_{\mathrm{L}}``. [`CollisionIntegrator`](@ref) defaults to
[`DiscreteGradientScheme`](@ref)`(`[`AVFGradient`](@ref)`(5))` solved by
`GeometricSolvers.Newton` (dense `LUFactorization` for ``M \le 128`` and Kronecker
frozen-stiffness preconditioned `GMRES` for larger ``M``), preserving all collision invariants.
The discrete entropy decay ``S_h(\mathbf{f}^{n+1}) \le S_h(\mathbf{f}^n)`` holds for
[`AVFGradient`](@ref) to the quadrature error of its Gauss–Legendre rule, and for
[`GonzalezGradient`](@ref) to rounding:

```julia
sdist = SplineDistribution(1, 2, 9, 3, (-2.5, 2.5))
initialize!(sdist, AnisotropicBiMaxwellian(0.5, 0.3))
model = Landau(sdist, CollisionEntropy(sdist);
    γ = -3, ν = 1.0, formulation = :sparsified, mobility = abs)
integrator = CollisionIntegrator(model, 5e-3; abstol = 1e-10)
run!(integrator, 20)
```

## The reference cases

Four two-dimensional initial conditions of [Initial conditions](initial_conditions.md) serve as
reference cases for all three Landau methods:

  - [`AnisotropicBiMaxwellian`](@ref) (aligned or shifted and rotated with `mean` and `angle`):
    for ``\gamma = 0``, both ``T_{11} - T_{22}`` and the off-diagonal shear ``T_{12}`` decay at
    the exact rate ``8 \nu n_0``;
  - [`DoubleMaxwellian2D`](@ref): two-stream relaxation to an isotropic Maxwellian;
  - [`BKWDistribution`](@ref): exact analytical solution for ``\gamma = 0``
    ([`bkw_density`](@ref), [`bkw_fourth_moment`](@ref), [`bkw_entropy`](@ref));
  - [`RingDistribution`](@ref): radially symmetric ring relaxation without axial preference.

See [Collision diagnostics and benchmarks](collision_diagnostics.md) for the exact diagnostic
formulas, `scripts/reference_forms.jl` for the closed-form Maxwell-molecule derivations, and
[Unified Landau driver](../scripts/collisions.md#Unified-Landau-driver) for running all three
methods from `scripts/landau.jl`.
