- **2D and 3D Vlasov–Poisson coadjoint kernels, invariants, and adiabatic helpers share one
  dimension-generic implementation.** All exported 2D and 3D types, fields, and constructor
  signatures stay unchanged. For `B0 == 0`, 2D `coadjoint_step!` uses the factored 1D kinetic phase
  product used in 3D, agreeing with the previous 2D formula to within a few ULPs per step
  (`≤ 2.6 eps(T)` relative Frobenius norm on the `scripts/coadjoint_merge_cost.jl` 2D fixtures in
  `Float32` and `Float64`) while matching all 3D and `B0 != 0` 2D states bit for bit at zero
  warm-step allocations. 2D `coadjoint_invariants` computes `energy_potential` with the
  mean-subtracted density `(n - n_bar)`, 2D `coadjoint_step!` rejects `Bool` step sizes `τ` as 3D
  does, and `eltype(CoadjointFourierBasis2D{T})` and `eltype(CoadjointOrbitDistribution2D{T})`
  return `T`.
