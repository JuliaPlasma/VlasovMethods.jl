- **`coadjoint_seed_density!` rejects `Bool` values in abstract-eltype arrays and callable returns,
  validates `tol` in the distribution's floating-point precision `T`, and rejects negative
  modulation values that underflow to `-0.0f0`.** Passing an `Any` or `Real` array containing
  `Bool` entries, a callable returning `Bool`, a `tol` value that overflows `Float32`, or a
  negative modulation value (such as `-1.0e-50`) that underflows to `-0.0f0` on a `Float32`
  distribution raises `ArgumentError` without mutating `d.U` or `d.Λ`.
- **`CoadjointOrbitDistribution2D` and `CoadjointOrbitDistribution3D` reject `Bool` entries in
  abstract-eltype `Λ` and `U` arrays.** Arrays such as `Real[true]` raise `ArgumentError` rather
  than converting `Bool` to a floating-point weight or orbital entry.
