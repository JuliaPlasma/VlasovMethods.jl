- **The documentation of `CoadjointMaxwellSplitting` states two limits of the 1D2V step at large
  steps.** No result changes. With `diamagnetic = true` and `order = 2`, a transverse wave whose
  rotation phase exceeds `π` (`Δt √(k² + ωp²) > π` on `CoadjointFourierBasis`, where
  `CoadjointSplineBasis` uses the discrete spline dispersion frequency `ω_em = √(K_eig / M_eig)`
  in place of `|k|`) can resonate with the implicit plasma substep and grow without bound (K322);
  `order = 4` has unstable steps on both bases too, and no bound was determined for it. The
  docstring called the step CFL-free, and the manual stated no limit for these waves. The manual
  gives the bands of unstable steps of `order = 2` measured on `CoadjointFourierBasis` for one
  plasma (no corresponding band scan was run for `CoadjointSplineBasis`), and
  `scripts/coadjoint_maxwell_resonance.jl` computes those Fourier bands and measures step growth on
  both bases. The plasma substep is unitary up to the residual of its Krylov solves relative to the
  right-hand side, so the loss of orthonormality exceeds rounding at large steps (K321); the texts
  promised rounding accuracy at every step.
