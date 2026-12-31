# VlasovMethods

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaPlasma.github.io/VlasovMethods.jl/stable/)
[![Latest](https://img.shields.io/badge/docs-latest-blue.svg)](https://JuliaPlasma.github.io/VlasovMethods.jl/latest/)
[![Build Status](https://github.com/JuliaPlasma/VlasovMethods.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaPlasma/VlasovMethods.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaPlasma/VlasovMethods.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaPlasma/VlasovMethods.jl)

`VlasovMethods.jl` implements structure-preserving numerical methods for the Vlasov–Poisson and
Vlasov–Maxwell equations and for kinetic collision operators (Lenard–Bernstein and Landau). It
provides particle, grid, B-spline, dynamical low-rank, coadjoint-orbit, and flow-map
discretisations alongside symplectic and neural reduced-order models, diagnostics, and paper
reproduction scripts.

## Capabilities

- **Distribution representations and projections**: `ParticleDistribution`, `SplineDistribution`,
  `GridDistribution`, `TensorSplineDistribution`, `LowRankDistribution`, and
  `LowRankParityDistribution`, together with re-exported `SimpleSplines` basis and $L^2$-projection
  tools, `projection`, and benchmark initial conditions (`BumpOnTail`, `NormalDistribution`,
  `DoubleMaxwellian`, `AnisotropicBiMaxwellian`, `BKWDistribution`, `RingDistribution`).
- **Collisionless Vlasov models and integrators**: 1D1V `VlasovPoisson` (particle, grid, and
  tensor-spline discretisations) and 3D3V `VlasovWithExternalFields`, advanced with
  `SplittingMethod`, `GeometricIntegrator`, `GalerkinMidpoint`, `ParitySplitting`,
  `ParityMidpoint`, and the characteristic `FlowMapIntegrator` (`FourierModes`,
  `SpaceTimePotential`, `FlowMapSolution`).
- **Conservative and metriplectic collision operators**: `LenardBernstein`,
  `ConservativeLenardBernstein`, `RescaledConservativeLenardBernstein`,
  `MetriplecticLenardBernstein`, `Landau`, and `PairwiseLandau`, integrated with
  `CollisionIntegrator`, `CollisionGeometricIntegrator`, and discrete-gradient schemes
  (`GonzalezGradient`, `MeanValueGradient`, `AVFGradient`, `discrete_gradient_step!`), together
  with `CollisionEntropy` and collision diagnostics (`relative_entropy`, `discrete_h_residual`,
  `fisher_information`, `bkw_fourth_moment`).
- **Dynamical low-rank and coadjoint-orbit methods**: `GridFactorSpace` and `SplineFactorSpace`
  low-rank integrators (`BUG`, `AugmentedBUG`, `MidpointBUG`, `ProjectorSplitting`,
  `LowRankParitySplitting`, `LowRankParityMidpoint`), and 1D1V–3D3V coadjoint-orbit Vlasov–Poisson
  and Vlasov–Maxwell solvers (`CoadjointOrbitDistribution`, `CoadjointFourierBasis`,
  `CoadjointSplineBasis`, `CoadjointSineBasis`, `CoadjointMaxwellState`, `CoadjointSplitting`,
  `CoadjointMaxwellSplitting`, `CoadjointLindbladCollision`, `wigner_distribution`,
  `husimi_distribution`).
- **Model order reduction and hyper-reduction**: grid-based reduced tensors (`bracket_tensor`,
  `PotentialReducedTensor`, `VelocityReducedMatrix`, `FullyReducedTensor`) and particle snapshot
  and reduced-order model workflows (`Snapshots`, `particle_basis`, `field_basis`,
  `ReducedElectricField`, `DEIMElectricField`, `reduced_integrate_vp`, `AnalyticHamiltonian`,
  `lift_solution`).

## Installation

`VlasovMethods.jl` requires Julia 1.13 or later and is registered in the General registry:

```julia
using Pkg
Pkg.add("VlasovMethods")
```

This `README` documents the `main` branch. To install the development version rather than the
latest registered release:

```julia
using Pkg
Pkg.add(url = "https://github.com/JuliaPlasma/VlasovMethods.jl", rev = "main")
```

### Optional package extensions

Additional functionality loads automatically when the corresponding optional packages are loaded:

| Extension | Packages | Functionality |
|:--|:--|:--|
| `VlasovMethodsMakieExt` | `CairoMakie` | Plotting and animation functions (`plot_distribution`, `plot_phase_space`, `plot_conservation`, `plot_entropy`, `animate_collision_evolution`, and related utilities) |
| `VlasovMethodsElectromagneticFieldsExt` | `ElectromagneticFields` | Cartesian `FieldFunctions` adapter for `electric_field` and `magnetic_field` in `VlasovWithExternalFields` |
| `VlasovMethodsHNNExt` | `AbstractNeuralNetworks`, `GeometricOptimizers` | Hamiltonian neural network training via `train_hnn` |
| `MultiModalAutoEncoderExt` | `GeometricMachineLearning` | Multi-modal symplectic autoencoder frontends (`build_spline_parity_factors`, `build_grid_parity_factors`, `tie_continuum_frontends!`, `dual_parity_modes`, `klimontovich_deposition`, `klimontovich_bridge_loss`, `kruskal_oberman_free_energy`) |

## Quick Start

The example below advances 10 000 particles in their self-consistent electrostatic field on the
periodic interval $[0, 1)$ with Strang splitting. Because it imports `PoissonSolvers` directly to
construct the B-spline potential, add `PoissonSolvers` to the active environment first
(`Pkg.add("PoissonSolvers")`):

```julia
using PoissonSolvers
using VlasovMethods

# 10 000 particles in 1D1V initialised from a normal distribution
dist = initialize!(ParticleDistribution(1, 1, 10_000), NormalDistribution(seed = 42))

# 1D1V Vlasov–Poisson model with a quadratic periodic B-spline potential (order 3) on 16 cells
potential = Potential(PeriodicBasisSpline((0.0, 1.0), 3, 16))
model = VlasovPoisson(dist, potential)

# Strang splitting over t ∈ [0, 4] with time step 0.1
method = SplittingMethod(model, (0.0, 4.0), 0.1)
run!(method, tempname() * ".hdf5")
```

## Documentation

Full documentation is available in the
[stable manual](https://JuliaPlasma.github.io/VlasovMethods.jl/stable/) and the
[latest manual](https://JuliaPlasma.github.io/VlasovMethods.jl/latest/), including the
[Getting Started](https://JuliaPlasma.github.io/VlasovMethods.jl/stable/manual/getting_started/)
guide, method descriptions, API reference, and usage instructions for the paper reproduction
scripts in `scripts/`.

## References

The symplectic reduced-order models reproduce the numerical experiments of:

- T. M. Tyranowski and M. Kraus, *Symplectic model reduction methods for the Vlasov equation*,
  Contributions to Plasma Physics 63, e202200046 (2023),
  [doi:10.1002/ctpp.202200046](https://doi.org/10.1002/ctpp.202200046),
  [arXiv:1910.06026](https://arxiv.org/abs/1910.06026).

The collision operators implement the particle and spline schemes of three accompanying manuscripts
documented in the manual — **PD-LB** (particle discretisation of the Lenard–Bernstein operator),
**MP-LB** (metriplectic particle and spline Lenard–Bernstein methods), and **MP-L** (metriplectic
particle and spline Landau methods) — with reproduction drivers in `scripts/`.

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and git
hooks.
