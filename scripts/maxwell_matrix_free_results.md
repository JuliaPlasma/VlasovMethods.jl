# Matrix-free implicit plasma substep: equivalence, memory and runtime

Prototype for a decision; `src/` is unchanged. Scripts:
`scripts/maxwell_matrix_free_prototype.jl` (variants and equivalence checks) and
`scripts/maxwell_matrix_free_benchmark.jl` (memory, runtime, allocations, Krylov sweep).

- Package commit: `3d5c05f` (branch `coadjoint/part-e1-2`); scripts at `4b9c6a8` and later
  (formatting only after the measurements).
- Julia 1.13.5, aarch64 macOS, OpenBLAS with 2 BLAS threads, 2 Julia threads, 1 FFTW thread.
- Machine load during the runs: load average 36–225 (other agents ran test suites); each
  `RESULT` line records `uptime`. Up to three benchmark processes ran at the same time.
- Logs: `~/Research/.scratch/e1-matrix-free/` (`equivalence.log`, `v2/bench_*.log`,
  `v2/krylov_sweep.log`, `getrf_*.log`).

## Method

The package solves, per Picard iteration and p2 slice, the dense Fourier-space Cayley system
`S = diag(eph) + i a diag(cfac) Ŵ`, `Ŵ = F G F⁻¹` (F = `fft`, F⁻¹ = `ifft`, G = V − V̄: diagonal
on the Fourier grid, the Galerkin matrix with the sparsity of M on splines), by `getrf!`/`getrs!`.

The matrix-free variant applies `S x = eph ⊙ x + i a cfac ⊙ F[G (F⁻¹ x)]` with the package's
1D FFT plans (G: a pointwise product on Fourier, a banded product over the nonzeros of M on
splines) and solves each column by restarted GMRES(30), modified Gram–Schmidt, complex Givens,
right-preconditioned by `diag(eph)`, so the stopping test is on the true residual. It starts from
the free-streaming solution in the first Picard iteration and from the last solution after.

Tolerance: `rtol = max(tol_T / 16, 4 eps)` (= 4 eps for the default `tol_T = 64 eps`). At that
level the true residual can stall at the round-off floor while the Givens estimate still falls;
when a cycle's estimate converged but the true residual did not, a true residual
`≤ max(tol_T / 4, 16 eps)` is accepted ("floor rule", counted below). The largest true relative
residual in every run was ≤ 3.4e-15 (Float64) and ≤ 1.9e-6 (Float32).

Memory of the matrix-free variant: `MFBuffers` (Arnoldi basis N × 31, warm starts N × R_tot,
O(N) vectors) plus the package's implicit buffers with 0 × 0 `S`, `W`, `RHS` and no 2D plans.

## 1. Equivalence on the test fixtures (`diamagnetic = true`, ωp ≠ 0)

Fixtures of `test/coadjoint/maxwell_integrator.jl`: the CFL-free fixture (c dt / hx = 10), the
non-uniform convergence fixture (dt = 0.6 / 16), the issue #196 fixture (both seeds, seed
ε = 1e-3 as in its rollback and 0 B cases, ωp dt ∈ {1.2, 3.5}) and the GEMPIC Weibel fixture
(Float64 only), each at orders 2 and 4, one step and 10 steps from the same state, with the
test's `max_iterations` (40 for CFL-free, 20 otherwise).

- The dense copy in the script is bitwise identical to `coadjoint_maxwell_step!` on every
  fixture (column "pkg − dense copy" of the log: 0.0 everywhere).
- "control" is the dense step from the same state with U perturbed by 2 eps relative: the
  difference that round-off alone causes after 10 steps.
- Differences are max |·| over U, |E1_bar| and max |·| over E2: dense − matrix-free.
- Picard: total iterations over all substeps of the 10 steps, dense / matrix-free (number of
  substeps whose counts differ). Krylov: iterations per solve min/median/max (solves, floor rule).

| T | ord | fixture | ωp dt | 1 step ΔU / ΔE1 / ΔE2 | 10 steps ΔU / ΔE1 / ΔE2 | control 10 steps ΔU / ΔE1 / ΔE2 | Picard Σ | Krylov |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| Float64 | 2 | CFL-free c dt/hx=10, Fourier N=64 | 2.58 | 1.8e-16 / 0.0e+00 / 3.3e-16 | 7.9e-16 / 2.1e-15 / 5.2e-15 | 4.4e-16 / 1.1e-15 / 5.3e-15 | 103 / 103 (0) | 1/7/10 (1648, 11) |
| Float64 | 4 | CFL-free c dt/hx=10, Fourier N=64 | 2.58 | 8.8e-16 / 3.3e-16 / 3.6e-15 | 2.9e-15 / 1.7e-15 / 1.9e-14 | 1.1e-15 / 1.6e-15 / 1.8e-14 | 331 / 331 (0) | 1/7/11 (5296, 44) |
| Float64 | 2 | CFL-free c dt/hx=10, spline N=32 p=3 | 5.16 | 4.2e-16 / 2.2e-16 / 1.9e-15 | 2.3e-10 / 3.3e-12 / 1.5e-10 | 7.4e-11 / 8.2e-13 / 5.9e-11 | 121 / 121 (0) | 1/15/227 (1936, 1116) |
| Float64 | 4 | CFL-free c dt/hx=10, spline N=32 p=3 | – | the package step itself fails: Picard does not converge in 40 iterations | | | | |
| Float64 | 2 | non-uniform convergence, Fourier N=16 | 0.05 | 1.6e-16 / 0.0e+00 / 8.3e-17 | 9.6e-16 / 0.0e+00 / 5.0e-16 | 5.6e-16 / 1.2e-16 / 3.1e-16 | 40 / 40 (0) | 2/3/6 (640, 0) |
| Float64 | 4 | non-uniform convergence, Fourier N=16 | 0.05 | 4.0e-16 / 1.4e-17 / 6.9e-17 | 1.8e-15 / 3.5e-16 / 7.6e-16 | 7.6e-16 / 1.7e-16 / 1.1e-15 | 126 / 126 (0) | 1/4/7 (2016, 3) |
| Float64 | 2 | non-uniform convergence, spline N=12 p=3 | 0.05 | 1.7e-16 / 0.0e+00 / 5.6e-17 | 7.8e-16 / 8.3e-17 / 4.4e-16 | 6.6e-16 / 6.9e-17 / 6.7e-16 | 40 / 40 (0) | 2/3/6 (640, 1) |
| Float64 | 4 | non-uniform convergence, spline N=12 p=3 | 0.05 | 5.5e-16 / 0.0e+00 / 1.4e-16 | 1.9e-15 / 2.8e-17 / 5.0e-16 | 1.2e-15 / 9.7e-17 / 1.4e-15 | 129 / 129 (0) | 1/4/7 (2064, 4) |
| Float64 | 2 | #196 Fourier seed=A2 | 1.20 | 5.6e-17 / 0.0e+00 / 2.8e-17 | 1.2e-15 / 2.0e-16 / 2.0e-16 | 1.3e-15 / 0.0e+00 / 1.6e-16 | 43 / 43 (0) | 1/2/3 (43, 0) |
| Float64 | 4 | #196 Fourier seed=A2 | 1.20 | 3.8e-16 / 5.6e-17 / 1.1e-16 | 4.7e-15 / 2.6e-16 / 9.3e-16 | 1.9e-15 / 3.5e-16 / 3.4e-16 | 152 / 152 (0) | 1/2/3 (152, 0) |
| Float64 | 2 | #196 Fourier seed=A2 | 3.50 | 1.2e-16 / 0.0e+00 / 2.8e-17 | 1.5e-15 / 4.2e-17 / 2.9e-16 | 7.1e-16 / 0.0e+00 / 3.6e-16 | 59 / 59 (0) | 1/2/3 (59, 0) |
| Float64 | 4 | #196 Fourier seed=A2 | 3.50 | 1.2e-15 / 0.0e+00 / 1.6e-16 | 9.1e-14 / 1.1e-15 / 1.5e-14 | 1.5e-13 / 0.0e+00 / 3.6e-14 | 208 / 209 (3) | 1/2/4 (209, 0) |
| Float64 | 2 | #196 Fourier seed=orbital | 1.20 | 1.1e-16 / 0.0e+00 / 2.8e-17 | 1.1e-15 / 2.9e-16 / 4.7e-16 | 8.3e-16 / 9.7e-17 / 2.0e-16 | 60 / 60 (0) | 1/4/6 (60, 0) |
| Float64 | 4 | #196 Fourier seed=orbital | 1.20 | 4.5e-16 / 4.2e-17 / 4.2e-17 | 2.6e-15 / 8.0e-16 / 9.2e-16 | 2.1e-15 / 2.6e-16 / 7.2e-16 | 207 / 207 (0) | 1/4/7 (207, 1) |
| Float64 | 2 | #196 Fourier seed=orbital | 3.50 | 1.9e-16 / 1.4e-17 / 4.2e-17 | 4.5e-15 / 1.1e-15 / 1.7e-15 | 9.4e-16 / 0.0e+00 / 4.0e-16 | 92 / 92 (0) | 2/4/8 (92, 0) |
| Float64 | 4 | #196 Fourier seed=orbital | 3.50 | 6.9e-16 / 1.2e-16 / 2.4e-16 | 5.9e-15 / 7.2e-16 / 1.4e-15 | 1.7e-15 / 3.3e-16 / 8.5e-16 | 303 / 303 (0) | 1/4/8 (303, 0) |
| Float64 | 2 | #196 spline seed=A2 | 1.20 | 1.9e-16 / 2.8e-17 / 6.9e-17 | 1.2e-15 / 1.4e-17 / 2.9e-16 | 9.8e-16 / 0.0e+00 / 3.7e-16 | 43 / 43 (0) | 1/2/3 (43, 0) |
| Float64 | 4 | #196 spline seed=A2 | 1.20 | 7.3e-16 / 6.9e-17 / 1.9e-16 | 3.2e-15 / 5.6e-16 / 1.9e-15 | 1.6e-15 / 0.0e+00 / 8.6e-16 | 153 / 153 (0) | 1/2/3 (153, 1) |
| Float64 | 2 | #196 spline seed=A2 | 3.50 | 3.4e-16 / 0.0e+00 / 2.4e-16 | 3.9e-15 / 3.9e-16 / 1.5e-15 | 2.5e-15 / 0.0e+00 / 8.0e-16 | 59 / 59 (0) | 1/2/3 (59, 0) |
| Float64 | 4 | #196 spline seed=A2 | 3.50 | 8.1e-16 / 0.0e+00 / 5.0e-16 | 4.9e-14 / 1.9e-15 / 2.5e-14 | 6.3e-14 / 6.9e-16 / 4.8e-14 | 211 / 212 (3) | 1/2/4 (212, 1) |
| Float64 | 2 | #196 spline seed=orbital | 1.20 | 1.0e-16 / 0.0e+00 / 4.2e-17 | 1.0e-15 / 6.9e-17 / 5.4e-16 | 5.5e-16 / 6.9e-18 / 1.9e-16 | 60 / 60 (0) | 1/4/6 (60, 1) |
| Float64 | 4 | #196 spline seed=orbital | 1.20 | 5.3e-16 / 0.0e+00 / 1.1e-16 | 3.1e-15 / 1.7e-16 / 1.4e-15 | 2.0e-15 / 6.9e-18 / 1.2e-15 | 207 / 207 (0) | 1/4/7 (207, 1) |
| Float64 | 2 | #196 spline seed=orbital | 3.50 | 2.7e-16 / 0.0e+00 / 2.4e-16 | 9.3e-16 / 8.5e-16 / 2.2e-15 | 1.6e-15 / 1.7e-16 / 8.5e-16 | 92 / 92 (0) | 2/4/8 (92, 0) |
| Float64 | 4 | #196 spline seed=orbital | 3.50 | 7.2e-16 / 1.4e-17 / 6.5e-16 | 8.6e-15 / 3.1e-15 / 5.2e-15 | 6.9e-14 / 1.9e-15 / 2.3e-14 | 303 / 303 (0) | 1/4/8 (303, 2) |
| Float64 | 2 | GEMPIC Weibel Fourier N=32 r=16 Np2=16 | 0.25 | 3.7e-16 / 0.0e+00 / 3.2e-18 | 2.2e-15 / 1.6e-18 / 8.3e-18 | 9.9e-16 / 1.2e-18 / 6.9e-18 | 20 / 20 (0) | 1/2/4 (5120, 10) |
| Float64 | 4 | GEMPIC Weibel Fourier N=32 r=16 Np2=16 | 0.25 | 6.7e-16 / 4.6e-19 / 4.6e-18 | 3.4e-15 / 2.4e-18 / 2.5e-17 | 4.2e-15 / 1.2e-18 / 1.5e-17 | 60 / 60 (0) | 1/2/4 (15360, 10) |
| Float32 | 2 | CFL-free c dt/hx=10, Fourier N=64 | 2.58 | 9.1e-08 / 3.0e-08 / 1.6e-07 | 4.3e-07 / 1.8e-06 / 2.5e-06 | 2.3e-07 / 3.4e-07 / 1.8e-06 | 59 / 59 (0) | 1/4/6 (944, 7) |
| Float32 | 4 | CFL-free c dt/hx=10, Fourier N=64 | 2.58 | 3.4e-07 / 0.0e+00 / 1.5e-06 | 1.6e-06 / 1.7e-06 / 9.6e-06 | 1.0e-06 / 1.6e-07 / 7.7e-06 | 198 / 198 (0) | 0/4/6 (3168, 19) |
| Float32 | 2 | CFL-free c dt/hx=10, spline N=32 p=3 | 5.16 | 3.4e-07 / 2.4e-07 / 7.2e-07 | 7.2e-02 / 1.4e-03 / 5.7e-02 | 1.1e-01 / 2.0e-03 / 6.3e-02 | 72 / 72 (0) | 0/9/60 (1152, 637) |
| Float32 | 4 | CFL-free c dt/hx=10, spline N=32 p=3 | – | the package step itself fails: Picard does not converge in 40 iterations | | | | |
| Float32 | 2 | non-uniform convergence, Fourier N=16 | 0.05 | 1.5e-07 / 0.0e+00 / 3.0e-08 | 9.9e-07 / 2.6e-07 / 5.8e-07 | 2.7e-07 / 1.5e-08 / 2.8e-07 | 20 / 20 (0) | 1/2/2 (320, 3) |
| Float32 | 4 | non-uniform convergence, Fourier N=16 | 0.05 | 4.8e-07 / 1.5e-08 / 6.7e-08 | 8.5e-07 / 1.6e-07 / 7.9e-07 | 4.9e-07 / 3.0e-08 / 3.1e-07 | 60 / 60 (0) | 1/2/3 (960, 2) |
| Float32 | 2 | non-uniform convergence, spline N=12 p=3 | 0.05 | 2.1e-07 / 0.0e+00 / 3.0e-08 | 1.1e-06 / 2.2e-07 / 4.0e-07 | 3.0e-07 / 1.5e-08 / 3.6e-07 | 20 / 20 (0) | 1/2/2 (320, 1) |
| Float32 | 4 | non-uniform convergence, spline N=12 p=3 | 0.05 | 5.7e-07 / 1.5e-08 / 8.2e-08 | 9.6e-07 / 7.5e-08 / 5.1e-07 | 5.1e-07 / 6.7e-08 / 4.2e-07 | 60 / 60 (0) | 1/2/3 (960, 9) |
| Float32 | 2 | #196 Fourier seed=A2 | 1.20 | 1.2e-10 / 0.0e+00 / 0.0e+00 | 7.2e-08 / 7.5e-09 / 2.0e-08 | 2.3e-06 / 0.0e+00 / 1.5e-07 | 12 / 12 (0) | 1/1/1 (12, 0) |
| Float32 | 4 | #196 Fourier seed=A2 | 1.20 | 2.3e-10 / 0.0e+00 / 0.0e+00 | 1.2e-06 / 2.0e-07 / 2.8e-07 | 2.1e-05 / 1.1e-07 / 1.2e-06 | 53 / 53 (0) | 1/1/1 (53, 0) |
| Float32 | 2 | #196 Fourier seed=A2 | 3.50 | 1.2e-10 / 0.0e+00 / 0.0e+00 | 4.7e-07 / 8.9e-08 / 2.2e-07 | 2.5e-05 / 0.0e+00 / 3.8e-06 | 17 / 17 (0) | 1/1/1 (17, 0) |
| Float32 | 4 | #196 Fourier seed=A2 | 3.50 | 2.1e-07 / 0.0e+00 / 5.6e-08 | 5.9e-06 / 4.9e-07 / 1.8e-06 | 6.3e-06 / 2.5e-07 / 1.7e-06 | 71 / 71 (0) | 1/1/2 (71, 0) |
| Float32 | 2 | #196 Fourier seed=orbital | 1.20 | 3.9e-08 / 7.5e-09 / 2.2e-08 | 2.6e-07 / 6.0e-08 / 1.8e-07 | 3.0e-07 / 1.0e-07 / 1.5e-07 | 21 / 21 (0) | 1/2/3 (21, 0) |
| Float32 | 4 | #196 Fourier seed=orbital | 1.20 | 2.1e-07 / 1.5e-08 / 8.9e-08 | 1.5e-06 / 3.4e-07 / 5.2e-07 | 4.0e-07 / 1.9e-08 / 2.4e-07 | 79 / 79 (0) | 1/2/3 (79, 0) |
| Float32 | 2 | #196 Fourier seed=orbital | 3.50 | 5.2e-08 / 0.0e+00 / 2.2e-08 | 1.1e-06 / 3.7e-08 / 1.9e-07 | 8.4e-07 / 5.2e-08 / 1.6e-07 | 31 / 31 (0) | 2/3/3 (31, 0) |
| Float32 | 4 | #196 Fourier seed=orbital | 3.50 | 1.6e-07 / 7.5e-09 / 8.9e-08 | 1.5e-06 / 6.2e-07 / 1.1e-06 | 6.9e-07 / 8.2e-08 / 5.4e-07 | 113 / 113 (0) | 1/2/4 (113, 1) |
| Float32 | 2 | #196 spline seed=A2 | 1.20 | 1.2e-10 / 0.0e+00 / 0.0e+00 | 2.9e-07 / 0.0e+00 / 5.0e-08 | 2.7e-06 / 0.0e+00 / 2.4e-07 | 12 / 12 (0) | 1/1/1 (12, 0) |
| Float32 | 4 | #196 spline seed=A2 | 1.20 | 5.3e-08 / 0.0e+00 / 3.0e-08 | 4.0e-06 / 2.2e-08 / 6.7e-07 | 2.4e-05 / 3.7e-09 / 2.2e-06 | 54 / 54 (0) | 1/1/1 (54, 0) |
| Float32 | 2 | #196 spline seed=A2 | 3.50 | 1.2e-10 / 0.0e+00 / 0.0e+00 | 8.2e-07 / 1.5e-08 / 4.6e-07 | 2.8e-05 / 0.0e+00 / 3.8e-06 | 16 / 16 (0) | 1/1/1 (16, 0) |
| Float32 | 4 | #196 spline seed=A2 | 3.50 | 5.7e-07 / 0.0e+00 / 5.1e-07 | 9.4e-06 / 5.2e-08 / 3.4e-06 | 3.4e-06 / 0.0e+00 / 2.1e-06 | 71 / 71 (0) | 1/1/2 (71, 1) |
| Float32 | 2 | #196 spline seed=orbital | 1.20 | 6.8e-08 / 7.5e-09 / 3.0e-08 | 9.0e-07 / 1.4e-07 / 3.3e-07 | 1.1e-06 / 8.9e-08 / 2.5e-07 | 21 / 21 (0) | 1/2/3 (21, 0) |
| Float32 | 4 | #196 spline seed=orbital | 1.20 | 2.8e-07 / 0.0e+00 / 6.7e-08 | 1.4e-06 / 3.7e-07 / 7.8e-07 | 1.2e-06 / 1.1e-07 / 8.5e-07 | 79 / 79 (0) | 1/2/3 (79, 0) |
| Float32 | 2 | #196 spline seed=orbital | 3.50 | 2.4e-07 / 0.0e+00 / 8.2e-08 | 4.7e-07 / 2.1e-07 / 1.2e-06 | 6.5e-07 / 1.9e-07 / 4.5e-07 | 31 / 31 (0) | 2/3/3 (31, 0) |
| Float32 | 4 | #196 spline seed=orbital | 3.50 | 3.0e-07 / 1.5e-08 / 1.6e-07 | 8.9e-07 / 7.3e-07 / 2.0e-06 | 1.0e-06 / 1.5e-07 / 1.6e-06 | 113 / 113 (0) | 1/2/4 (113, 0) |

Reading: after one step, every difference is at the rounding level of the element type
(Float64 ≤ 3.6e-15, Float32 ≤ 1.5e-6). After 10 steps, every difference is of the size of
the round-off control. The CFL-free spline fixture at ωp dt = 5.16 amplifies any perturbation
strongly (control 7.4e-11 in Float64, 1.1e-1 in Float32 after 10 steps), so its 10-step
difference measures that amplification, not the solver. The Picard counts agree in every
substep except 3 of the 30 substeps on each of two Float64 order-4 fixtures at ωp dt = 3.5
(totals 208 vs 209 and 211 vs 212), where the residual lands next to the Picard tolerance. Krylov min 0: the free-streaming start already met the tolerance.

## 2. Krylov iterations against ωp dt (`krylov` mode, benchmark state, N = 256 and 4096)

| ωp dt | Picard | Krylov per solve, preconditioned (both bases, both N) | unpreconditioned |
|:--|:--|:--|:--|
| 0.5 | 8 | 2/7/12 | N=256: 170/888/1665; N=4096: no convergence in 2000 |
| 1.2 | 11 | 3/10/13 | no convergence in 2000 (residual 4e-9 … 4e-2) |
| 3.5 | 17 | 1/10/13 | no convergence in 2000 (residual 2e-3 … 0.44) |
| 7.0 | 23 | Fourier 2/9/14; spline 2/9/32 (N=256), 2/9/24 (N=4096) | no convergence (0.07 … 0.9) |
| 15.0 | – | the Picard iteration fails at 40 iterations (as the method does) | no convergence |

The preconditioned count does not depend on N. Without `diag(eph)` GMRES fails: the kinetic
Cayley argument grows like τ k² / 2, so `S` has a spread of order N² on the line Re z = 1.

## 3. Memory and runtime (Float64, R_tot = 2 slices × rank 4, order 2, `tol = nothing`)

Benchmark state: `bench_state` in the benchmark script, the same smooth non-uniform orbitals at
every N, ωp = 2.397. Each size and variant runs in its own fresh process, after a warm-up step on
an N = 32 state of the same types. Times: minimum / median of 5 (matrix-free) or 3 (dense)
repetitions of one step, each from the same state. Picard iterations: 11 (ωp dt = 1.2) and 17
(ωp dt = 3.5) in both variants at every N (spline N = 32 at 3.5: 16 in both). Krylov iterations
per solve: 3/10/13 (1.2) and 1/10/13 (3.5) at every N and on both bases.

### Memory (MiB)

`imp`: `Base.summarysize(data.imp)`; matrix-free adds `MFBuffers`. Workspace: the whole
workspace data (dense: `CoadjointMaxwellWorkspace(st).data`). Peak RSS: `Sys.maxrss()` at the end
(about 0.85–1.0 GiB of it is the Julia process with the package loaded).

| N | dense imp | dense workspace | matrix-free imp + MF buffers | matrix-free workspace + MF (Fourier / spline) | peak RSS dense / mf (Fourier) |
|:--|--:|--:|--:|--:|:--|
| 32 | 0.057 | 0.065 / 0.186 | 0.023 + 0.039 | 0.070 / 0.191 | 1018 / 963 |
| 64 | 0.174 | 0.190 / 0.427 | 0.044 + 0.063 | 0.122 / 0.360 | 1029 / 1006 |
| 128 | 0.596 | 0.626 / 1.097 | 0.087 + 0.109 | 0.226 / 0.697 | 995 / 890 |
| 256 | 2.19 | 2.25 / 3.19 | 0.172 + 0.202 | 0.433 / 1.37 | 988 / 940 |
| 1024 | 32.75 | 32.99 / 36.73 | 0.681 + 0.758 | 1.68 / 5.41 | 893 / 826 |
| 4096 | 515.0 | 515.9 / 530.9 | 2.72 + 2.98 | 6.64 / 21.6 | 1516 / 1021 |
| 8192 | 2054.0 | 2055.9 / – | 5.44 + 5.95 | 13.3 / 43.1 | killed at timeout / 995 |

### Runtime of one warm step (ms; minimum / median)

| N | basis | dense, ωp dt 1.2 | matrix-free, 1.2 | dense, 3.5 | matrix-free, 3.5 |
|:--|:--|--:|--:|--:|--:|
| 32 | Fourier | 0.305 / 0.306 | 0.531 / 0.535 | 0.544 / 0.586 | 0.881 / 0.930 |
| 64 | Fourier | 1.16 / 1.17 | 0.971 / 1.01 | 2.05 / 2.22 | 1.55 / 1.55 |
| 128 | Fourier | 6.76 / 6.77 | 1.79 / 1.79 | 10.9 / 20.5 | 2.84 / 2.84 |
| 256 | Fourier | 36.8 / 59.4 | 5.26 / 5.31 | 65.6 / 71.8 | 8.41 / 24.1 |
| 1024 | Fourier | 2552 / 2755 | 14.5 / 14.7 | 3361 / 3419 | 23.0 / 23.0 |
| 4096 | Fourier | 92960 / 112700 | 65.7 / 147 | 101900 / 118200 | 147 / 164 |
| 8192 | Fourier | 401800 / (427200, 2 reps; timeout) | 267 / 308 | extrapolated 620 000 … 1 050 000 | 423 / 460 |
| 32 | spline | 0.396 / 0.401 | 0.784 / 0.799 | 0.638 / 0.641 | 1.19 / 1.20 |
| 64 | spline | 1.34 / 1.35 | 1.48 / 1.50 | 2.18 / 2.29 | 2.33 / 6.14 |
| 128 | spline | 6.84 / 7.26 | 2.77 / 2.79 | 11.0 / 11.1 | 4.45 / 4.49 |
| 256 | spline | 35.5 / 47.4 | 5.57 / 5.58 | 72.8 / 89.3 | 8.94 / 8.95 |
| 1024 | spline | 1615 / 1810 | 23.5 / 53.8 | 2827 / 2948 | 37.1 / 37.9 |
| 4096 | spline | 93190 / 111900 | 215 / 315 | 102200 / 118500 | 405 / 589 |
| 8192 | spline | not run; ≈ Fourier (equal within 0.3 % at 4096) | 306 / 351 | not run | 413 / 530 |

Load (uptime load average, 1 min) at the `RESULT` lines: 36–74 for the runs of this table.

Dense N = 8192 (Fourier, ωp dt = 1.2): the 20 min budget ran out during the third repetition;
the two finished repetitions took 401.8 s and 452.6 s. Not run: Fourier at ωp dt = 3.5 and
spline at N = 8192. Extrapolation for them: `LAPACK.getrf!` of a complex 8192 × 8192 matrix
takes 30.9 s minimum, 33.7 s median (3 repetitions, load 70–95; 3.85 / 3.99 s at N = 4096). A
dense step costs about (Picard iterations) × 2 slices × one LU (at N = 4096, ωp dt = 1.2:
22 × 3.85 s = 85 s against 93 s measured), so ωp dt = 3.5 at N = 8192 takes about
34 × 31 s ≈ 1050 s by the LU count, or 402 s × 34 / 22 ≈ 620 s from the measured step at 1.2.

Allocations of a warm matrix-free step (`@allocated` behind a function barrier): 0 bytes in
every run (both bases, all N, both ωp dt).

Crossover: the matrix-free step is slower at N = 32 (×1.7 Fourier, ×2.0 spline), about equal
at N = 64 (Fourier 1.2–1.3 × faster, spline 1.1 × slower), and faster from N = 128 on: ×3.8
(Fourier) and ×2.5 (spline) at N = 128, ×7.0 / ×6.4 at N = 256, ×175 / ×69 at N = 1024, ×1400 / ×430 at
N = 4096 (minimum times, ωp dt = 1.2).
