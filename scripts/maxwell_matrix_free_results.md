# Matrix-free implicit plasma substep: memory and time

Written by `scripts/maxwell_matrix_free_benchmark.jl` in 10.9 s.

- commit: `3a2c44c`
- Julia 1.13.5, arm64-apple-darwin27.2.0, 16 CPU threads; BLAS threads
  2, Julia threads 2
- load at the start: `23:11  1 user, load averages: 19.10 19.52 19.06`
- load at the end: `23:12  1 user, load averages: 17.70 19.21 18.96`

`CoadjointMaxwellSplitting(2; diamagnetic = true, max_iterations = 40)`, `bench_state`
(R_tot = 8, two slices), 3 timed steps per row. Workspace and implicit buffers:
`Base.summarysize`. Dense S, W: the two N × N complex matrices of a dense solve, from the
formula. Products: the largest number of Arnoldi products of one Krylov solve. Floor: the
solves that the floor rule ended. Residual: the largest accepted true relative residual,
in eps(T).

| basis | T | N | ωp dt | workspace MiB | implicit MiB | dense S, W MiB | min ms | median ms | warm bytes | products | floor | residual / eps |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Fourier | Float64 | 256 | 1.2 | 0.717 | 0.647 | 2.0 | 3.37 | 3.39 | 0 | 13 | 0 | 3.9 |
| Fourier | Float64 | 256 | 3.5 | 0.717 | 0.647 | 2.0 | 5.37 | 5.4 | 0 | 13 | 0 | 3.8 |
| Fourier | Float64 | 1024 | 1.2 | 2.445 | 2.171 | 32.0 | 13.7 | 13.76 | 0 | 13 | 0 | 3.9 |
| Fourier | Float64 | 1024 | 3.5 | 2.445 | 2.171 | 32.0 | 21.82 | 21.87 | 0 | 13 | 0 | 3.8 |
| spline | Float64 | 256 | 1.2 | 2.25 | 0.647 | 2.0 | 5.42 | 5.43 | 0 | 13 | 9 | 4.2 |
| spline | Float64 | 256 | 3.5 | 2.25 | 0.647 | 2.0 | 8.55 | 8.56 | 0 | 13 | 33 | 9.5 |
| spline | Float64 | 1024 | 1.2 | 8.555 | 2.171 | 32.0 | 21.99 | 22.0 | 0 | 13 | 12 | 4.7 |
| spline | Float64 | 1024 | 3.5 | 8.555 | 2.171 | 32.0 | 34.7 | 34.77 | 0 | 13 | 42 | 8.4 |
| Fourier | Float32 | 256 | 1.2 | 0.36 | 0.325 | 1.0 | 0.62 | 0.63 | 0 | 7 | 0 | 3.9 |
| Fourier | Float32 | 256 | 3.5 | 0.36 | 0.325 | 1.0 | 1.48 | 1.49 | 0 | 8 | 0 | 3.8 |
| Fourier | Float32 | 1024 | 1.2 | 1.225 | 1.087 | 16.0 | 2.59 | 2.6 | 0 | 7 | 0 | 3.9 |
| Fourier | Float32 | 1024 | 3.5 | 1.225 | 1.087 | 16.0 | 6.09 | 6.12 | 0 | 8 | 0 | 4.0 |
| spline | Float32 | 256 | 1.2 | 1.484 | 0.325 | 1.0 | 1.38 | 1.38 | 0 | 7 | 3 | 4.5 |
| spline | Float32 | 256 | 3.5 | 1.484 | 0.325 | 1.0 | 3.0 | 3.04 | 0 | 8 | 30 | 8.4 |
| spline | Float32 | 1024 | 1.2 | 5.697 | 1.087 | 16.0 | 5.2 | 5.27 | 0 | 6 | 3 | 4.2 |
| spline | Float32 | 1024 | 3.5 | 5.697 | 1.087 | 16.0 | 10.66 | 10.68 | 0 | 7 | 30 | 7.2 |
