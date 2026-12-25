- **`FlowMapIntegrator`**`(f₀, labels, modes, tspan, tstep; substeps = 1, on_failure = :error)` is a
  method for the Vlasov–Poisson equation in one position and one velocity dimension that keeps the
  flow map itself: `f` at a window end is `f₀` at the inverse of a map that the potentials of the
  windows define. The scheme is a discretisation of Low's action, of order 4 in `tstep`. For the
  potential of a window the map of a characteristic is symplectic, and the whole update of the labels
  is symplectic where the field equation is solved to round-off. The energy is not conserved exactly.
  `run!(method)` takes no file. It throws an `ErrorException` for a window whose field equation is
  singular or does not converge; `on_failure = :warn` lets the second one pass, with a warning and a
  mark in the result. The labels have the charge 1 and the mass 1, in `Float32` or `Float64`; the
  method keeps a copy, with the positions, the velocities and the weights in the same type.
- **`FourierModes`**`(L, K)` is the space of the `K` lowest pairs of Fourier modes of the period `L`,
  in which `FlowMapIntegrator` looks for the potential.
- **`flow_map_labels`**`(f₀, modes, (v₁, v₂), nx, nv)` returns the labels of a `FlowMapIntegrator` on
  tensor nodes, as a `ParticleDistribution` with the weights `f₀ Δx Δv`. It needs at least `2K + 1`
  nodes in `x`.
- **`FlowMapSolution`** is the result of `run!` of a `FlowMapIntegrator`. `sol(t, x, v)` is `f` at a
  window end `t`. Its fields hold the potential, the first and the last labels, the energy and the
  momentum at each window end, and the residual, the iterations, the smallest singular value and the
  convergence of each window.
- **`SpaceTimePotential`** is the potential of a `FlowMapSolution`, of degree 1 in time in each window,
  with its coefficients in the basis of the `FourierModes`.
