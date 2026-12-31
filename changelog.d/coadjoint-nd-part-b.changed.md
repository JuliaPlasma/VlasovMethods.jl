- **2D and 3D Vlasov–Maxwell coadjoint axis helpers, workspaces, Peierls decomposition, Leray
  projection, steppers, and kinetic invariants share one dimension-generic implementation.** All
  exported 2D and 3D types, fields (including `Pxx`, `Pxy`, and `Pyy` on
  `CoadjointFourierBasis2D`), and constructor signatures stay unchanged, and
  `CoadjointMaxwellWorkspace(basis::CoadjointFourierBasis2D, rank; q, B0)` is added for parity
  with 3D. 2D Leray projection uses the 3D on-the-fly `I - u uᵀ` formula (`k_d1 / sqrt(k2_d1)`
  with per-axis Nyquist removal), dropping 2D's extra workspace buffer pairs while keeping all 3D
  Vlasov–Maxwell states bit-for-bit identical at zero warm-step allocations. 2D
  `coadjoint_maxwell_invariants` computes `energy_E_long` with the mean-subtracted density
  `(n - n_bar)`, and 2D workspace checks report mismatched workspace data types separately from
  basis-kind mismatches, matching 3D.
