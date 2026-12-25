```@meta
CurrentModule = VlasovMethods
```

# Library

The library holds the docstring of every documented function and type of VlasovMethods, exported
or internal, in the order of the sections of the manual. An internal name is written with the
module, as `VlasovMethods.compute_coefficients`.

| page | parts of the manual |
|:--|:--|
| [Distributions and projections](distributions.md) | distribution functions, initial conditions, projections |
| [Models and methods](models.md) | methods, `CollisionIntegrator`, Vlasov–Poisson, external fields, `CollisionOperator`, Lenard–Bernstein collisions (particle and pure B-spline) |
| [Landau collisions](landau.md) | particle and pure B-spline Landau operators, discrete gradients, and collision diagnostics |
| [Reduction](reduction.md) | grid reduced tensors, reduced-order models, autoencoder frontends |
| [Dynamical low rank](lowrank.md) | low-rank distributions, the grid factor space, the factored fields, the projector splitting |
| [Coadjoint-orbit low rank](coadjoint.md) | coadjoint-orbit bases, distributions, invariants, phase-space readouts, split-step integrators, Lindblad collisions, 1D2V Vlasov–Maxwell states |
| [Coadjoint-orbit low rank in 2D and 3D](coadjoint_2d_3d.md) | 2D2V and 3D3V bases, Vlasov–Poisson and Vlasov–Maxwell states, Landau and guiding-center equilibria, adiabatic electrons |
| [Plotting](plotting.md) | the plotting functions |

## Index

```@index
Pages = ["distributions.md", "models.md", "landau.md", "reduction.md", "lowrank.md", "coadjoint.md", "coadjoint_2d_3d.md", "plotting.md"]
```
