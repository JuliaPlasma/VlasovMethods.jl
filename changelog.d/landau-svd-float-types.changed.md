- **`Landau` supports host `Float16` and `BigFloat` element types and requires `GeometricSolvers`
  `0.1.11` (relates to #471).** Raising the `[compat]` bound of `GeometricSolvers` from `0.1.8`
  to `0.1.11` brings in host `SVDFactorization` support for `Float16` and `BigFloat`, so
  `Landau` and `collisional_vectorfield!` run on host `Float16`, `Float32`, `Float64`, and
  `BigFloat` particle distributions with no change to `Float32` or `Float64` results and zero
  warm allocations in `Float16`; environments pinned below `GeometricSolvers` `0.1.11` no longer
  resolve.
