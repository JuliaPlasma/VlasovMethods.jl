- **`GonzalezGradient`**, **`MeanValueGradient`**, and **`AVFGradient`** are re-exported from
  `GeometricIntegrators`, replacing `VlasovMethods`'s private `DiscreteGradient`,
  `GonzalezGradient`, `AVFGradient`, and `_gauss_legendre_rule`. `VlasovMethods`'s
  `discrete_gradient!` extends `GeometricIntegratorsBase.discrete_gradient!` on
  `GeometricIntegratorsBase.AbstractDiscreteGradient` rules, delegating through zero-allocation
  views and per-model preallocated `DiscreteGradientCache` buffers while preserving all
  pre-delegation size, 1-based-indexing, narrowing, aliasing, empty-state, and non-finite guards
  and lazy `S_h(vⁿ)` caching. Pure B-spline metriplectic models continue to default to
  `AVFGradient(5)`.
- **`MeanValueGradient`** is exported as the primary name for the quadrature discrete-gradient
  rule from `GeometricIntegrators` (with `AVFGradient` as its exported alias). The nullary
  `AVFGradient()` constructor now follows `MeanValueGradient()` and defaults to the 2-point
  Gauß–Legendre rule (previously 5 points); pass `AVFGradient(5)` explicitly when 5 nodes are
  needed. The private fields `.nq`, `.nodes`, and `.weights` are replaced by `.quadrature` with
  `GeometricBase.nnodes`, `GeometricBase.nodes`, and `GeometricBase.weights`.
- **`CollisionGeometricIntegrator`** is an opt-in
  `GeometricIntegratorsBase.AbstractGeometricIntegrator` adapter wrapping a `CollisionIntegrator`
  so it can be driven through `GeometricIntegratorsBase.integrate!`,
  `GeometricIntegrators.integrate`, and `GeometricIntegratorsBase.init` / `step!` / `solve!` with
  step-for-step parity to `step!(::CollisionIntegrator)` while keeping
  `CollisionIntegrator <: VlasovMethod` and its `step!`/`run!` safeguards unchanged.
- `[compat]` raises `GeometricEquations` to `"0.21.11"`, `GeometricIntegratorsBase` to `"0.8.7"`,
  and `GeometricIntegrators` to `"0.22.1"`.
