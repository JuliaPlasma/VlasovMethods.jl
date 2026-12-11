# Matrix-free implicit plasma substep: memory and time

Written by `scripts/maxwell_matrix_free_benchmark.jl` in 9.4 s.

- commit: `f8f2fcb`
- Julia 1.13.5, arm64-apple-darwin27.2.0, 16 CPU threads; BLAS threads
  2, Julia threads 2
- load at the start: `21:09  1 user, load averages: 12.37 14.85 14.01`
- load at the end: `21:09  1 user, load averages: 12.25 14.74 13.98`

`CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)`, `bench_state`
(R_tot = 8, two slices), 3 timed steps per row. Workspace and implicit buffers:
`Base.summarysize`. Dense S, W: the two N × N complex matrices of a dense solve, from the
formula. Products: the largest number of operator products of one Krylov solve. Floor: the
solves that the floor rule ended. Residual: the largest accepted true relative residual,
in eps(T).

| basis | T | N | ωp dt | workspace MiB | implicit MiB | dense S, W MiB | min ms | median ms | warm bytes | products | floor | residual / eps |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Fourier | Float64 | 256 | 1.2 | 0.626 | 0.557 | 2.0 | 3.33 | 3.34 | 0 | 13 | 3 | 4.1 |
| Fourier | Float64 | 256 | 3.5 | 0.626 | 0.557 | 2.0 | 5.32 | 5.32 | 0 | 13 | 6 | 4.1 |
| Fourier | Float64 | 1024 | 1.2 | 2.296 | 2.021 | 32.0 | 15.63 | 15.67 | 0 | 13 | 3 | 4.0 |
| Fourier | Float64 | 1024 | 3.5 | 2.296 | 2.021 | 32.0 | 22.63 | 22.73 | 0 | 13 | 9 | 4.6 |
| spline | Float64 | 256 | 1.2 | 2.159 | 0.557 | 2.0 | 5.57 | 5.6 | 0 | 13 | 6 | 4.2 |
| spline | Float64 | 256 | 3.5 | 2.159 | 0.557 | 2.0 | 8.75 | 8.94 | 0 | 13 | 33 | 8.0 |
| spline | Float64 | 1024 | 1.2 | 8.405 | 2.021 | 32.0 | 24.12 | 24.26 | 0 | 13 | 12 | 4.2 |
| spline | Float64 | 1024 | 3.5 | 8.405 | 2.021 | 32.0 | 38.11 | 38.48 | 0 | 13 | 39 | 8.4 |
| Fourier | Float32 | 256 | 1.2 | 0.315 | 0.279 | 1.0 | 0.65 | 0.65 | 0 | 7 | 3 | 4.1 |
| Fourier | Float32 | 256 | 3.5 | 0.315 | 0.279 | 1.0 | 1.49 | 1.5 | 0 | 8 | 3 | 4.2 |
| Fourier | Float32 | 1024 | 1.2 | 1.15 | 1.012 | 16.0 | 2.65 | 2.66 | 0 | 7 | 0 | 4.0 |
| Fourier | Float32 | 1024 | 3.5 | 1.15 | 1.012 | 16.0 | 6.18 | 6.2 | 0 | 8 | 0 | 4.0 |
| spline | Float32 | 256 | 1.2 | 1.438 | 0.279 | 1.0 | 1.34 | 1.35 | 0 | 7 | 3 | 4.5 |
| spline | Float32 | 256 | 3.5 | 1.438 | 0.279 | 1.0 | 3.02 | 3.04 | 0 | 8 | 39 | 7.8 |
| spline | Float32 | 1024 | 1.2 | 5.622 | 1.012 | 16.0 | 5.22 | 5.34 | 0 | 6 | 6 | 4.3 |
| spline | Float32 | 1024 | 3.5 | 5.622 | 1.012 | 16.0 | 10.76 | 10.8 | 0 | 7 | 33 | 8.1 |
