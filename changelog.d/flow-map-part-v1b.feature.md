- **`dual_residual`**`(sol, n)` measures how far the potential of a window of a `FlowMapSolution` is
  from that of the labels on their exact path in it. Where the new field `window_number` of the
  solution is below 1, it bounds the error of the window for fixed end positions of the labels, up
  to a factor. It is no bound for the error over several windows.
- **`loop_integral`**`(w, X, V)` is `Σ w ∮ V dX` over a closed loop of label states, one state in each
  column. A symplectic update of a particle method keeps it, so the change of it tests the method.
  The test is necessary and not sufficient.
- **A `FlowMapSolution` reports two more numbers for each window.** `charge_singular_values` holds the
  two singular values of the potential of the window, and `window_number` is `h² (c₊ + G²) / π²`, from
  the curvature of the potential at the labels and the density that the modes see.
- **The potential of a `FlowMapSolution` is a function.** `sol.potential(t, x)` is the potential at any
  time of the run, and `electric_field(sol.potential, t, x)` the field.
