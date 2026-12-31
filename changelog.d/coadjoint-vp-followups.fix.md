- **`coadjoint_seed_density!` rejects `Bool` values in abstract-eltype arrays and callable returns,
  and validates `tol` in the distribution's floating-point precision `T`.** Passing an `Any` or
  `Real` array containing `Bool` entries, a callable returning `Bool`, or a `tol` value that
  overflows `Float32` on a `Float32` distribution raises `ArgumentError` without mutating `d.U` or
  `d.Λ`.
- **`CoadjointOrbitDistribution2D` and `CoadjointOrbitDistribution3D` reject `Bool` entries in
  abstract-eltype `Λ` and `U` arrays.** Arrays such as `Real[true]` raise `ArgumentError` rather
  than converting `Bool` to a floating-point weight or orbital entry.
