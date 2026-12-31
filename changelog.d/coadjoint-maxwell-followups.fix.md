- **2D and 3D Vlasov–Maxwell coadjoint field initialisation, Leray projection, and workspace
  diagnostics reject `Bool` inputs consistently and keep error messages concise.**
  - 2D Leray projection falls back to `hypot` when `k_d1^2` falls below `floatmin(T)`, preserving
    full oblique-mode precision in the subnormal wavenumber-squared regime while keeping ordinary
    modes identical via `sqrt`.
  - 2D and 3D Maxwell field initialisers reject `Bool` elements inside abstract-eltype `Real`
    arrays, and 2D and 3D field callables returning `Bool` throw `ArgumentError`.
  - `coadjoint_landau_maxwell_state` reports its own function name in field-initialisation
    `ArgumentError` and `DimensionMismatch` messages in both 2D and 3D.
  - `coadjoint_maxwell_step!` workspace data type mismatch errors format a compact summary instead
    of expanding FFTW plan type parameters.
