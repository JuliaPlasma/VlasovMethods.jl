```@meta
CurrentModule = VlasovMethods
```

# Running a model

A simulation in VlasovMethods has three parts.

 1. A **distribution function** holds the state: the particles, the spline coefficients or the
    grid values. [Distribution functions](distributions.md) describes the three types.
 2. A **model** holds the distribution and the data of its equation: the potential of a
    Vlasov–Poisson problem, the external field, or the spline basis and the collision frequency
    of a collision operator.
 3. A **method** advances the model in time. It is built from the model, the time span and the
    time step.

[`SplittingMethod`](@ref) and [`GeometricIntegrator`](@ref) are thin wrappers around
[GeometricIntegrators](https://github.com/JuliaGNI/GeometricIntegrators.jl). Such a method holds
the `GeometricEquations` problem of its model and the integrator that solves it. [`run!`](@ref)
advances the integrator over the whole time span, writes every state into an HDF5 file, and
copies the final state back into the distribution of the model.

[`FlowMapIntegrator`](@ref) is no such wrapper and has no model. It is built from an initial
distribution, a set of labels and the modes of the potential, and [`run!`](@ref)`(method)` returns
a [`FlowMapSolution`](@ref). [The flow-map method](flowmap.md) describes it.

## The method types

| method | built by | problem | state | models |
|:--|:--|:--|:--|:--|
| [`SplittingMethod`](@ref) | `SplittingMethod(model, tspan, tstep)` | `SODEProblem` | `dist.particles.z`, positions and velocities | particle [`VlasovPoisson`](@ref), [`VlasovWithExternalFields`](@ref) |
| [`GeometricIntegrator`](@ref) | `GeometricIntegrator(model, tspan, tstep[, method]; solver)` | `ODEProblem` | `dist.particles.v[1, :]` or `vec(dist.values)` | [`LenardBernstein`](@ref), [`ConservativeLenardBernstein`](@ref), [`RescaledConservativeLenardBernstein`](@ref), grid [`VlasovPoisson`](@ref) |
| [`FlowMapIntegrator`](@ref) | `FlowMapIntegrator(f₀, labels, modes, tspan, tstep; substeps, on_failure)` | none | the labels, positions and velocities, and the potential of each window | none; the 1D1V Vlasov–Poisson equation |

A `SplittingMethod` composes the steps of the parts of a split vector field with the Strang
composition of GeometricIntegrators. Each step is the exact flow of its part, except for the
Lorentz force of [`VlasovWithExternalFields`](@ref), whose step is a Boris push. A
`GeometricIntegrator` takes the vector field of the model as one `ODEProblem` and solves it with
any ODE method of GeometricIntegrators: the default is
`RK438()` for [`LenardBernstein`](@ref) and `ImplicitMidpoint()` for the conservative collision
operators and the grid Vlasov–Poisson model. The keyword `solver` sets the nonlinear solver of an
implicit method: with `ImplicitMidpoint()` its default is GeometricSolvers' matrix-free
Newton–GMRES, and `solver = nothing` takes the dense Newton method of GeometricIntegrators.

!!! note "Two functions of the same name"
    `GeometricIntegrators` exports a function `GeometricIntegrator` as well. Where both packages
    are loaded with `using`, write `VlasovMethods.GeometricIntegrator(model, tspan, tstep)`.

The metriplectic and Landau collision operators (subtypes of `CollisionOperator`) share
[`collisional_vectorfield!`](@ref) and are advanced by [`CollisionIntegrator`](@ref) (via
[`step!`](@ref) or [`run!`](@ref)). All metriplectic models also support standalone
[`discrete_gradient_step!`](@ref) with [`GonzalezGradient`](@ref) or [`AVFGradient`](@ref):

| model | discretisation | default scheme | supported schemes |
|:--|:--|:--|:--|
| [`MetriplecticLenardBernstein`](@ref) | particles (1V/2V) | [`MidpointScheme`](@ref)`()` | `MidpointScheme()`, [`DiscreteGradientScheme`](@ref) (`GonzalezGradient`, `AVFGradient`) |
| [`MetriplecticLenardBernstein`](@ref) | pure B-spline (1V/2V) | `DiscreteGradientScheme(AVFGradient(5))` | `DiscreteGradientScheme`, `MidpointScheme()` |
| [`Landau`](@ref) | particle-spline (2V) | `MidpointScheme()` | `MidpointScheme()` |
| [`Landau`](@ref) | pure B-spline (2V) | `DiscreteGradientScheme(AVFGradient(5))` | `DiscreteGradientScheme`, `MidpointScheme()` |
| [`PairwiseLandau`](@ref) | particle-pair (2V) | `DiscreteGradientScheme(GonzalezGradient())` | `DiscreteGradientScheme` (`GonzalezGradient`, `AVFGradient`), `MidpointScheme()` |
| [`LenardBernstein`](@ref), [`ConservativeLenardBernstein`](@ref), [`RescaledConservativeLenardBernstein`](@ref) | particles | `MidpointScheme()` | `MidpointScheme()` |

The pages of these models show the loop. The three Lenard–Bernstein operators of the last row
are also advanced by [`GeometricIntegrator`](@ref), in the table above.

## The output of `run!`

`run!(method)` of a [`FlowMapIntegrator`](@ref) takes no file and returns a
[`FlowMapSolution`](@ref), which holds the whole run in memory. This section describes the methods
that write a file.

`run!(method, h5file)` creates the file `h5file`, or overwrites it. It writes one state per time
of the solution that `GeometricIntegrators.integrate` returns for the same problem, the initial
state included.

  - A `SplittingMethod`, and a `GeometricIntegrator` of a model of a `ParticleDistribution`,
    write a `ParticleTrajectory` of ParticleMethods at the root group of the file. The rows of the
    variables, the parameters, the per-particle parameters and the species of the model's list
    are written once, and the matrix of the list and the time once per step. `traj[s]` is the
    particle list at the time slice `s`, and `timesteps(traj)` are the times. A
    `SplittingMethod` steps `dist.particles.z`, the positions and the velocities; a
    `GeometricIntegrator` of a Lenard–Bernstein model steps the first row of
    `dist.particles.v`.
  - A `GeometricIntegrator` of a grid model writes the dataset `z` of the size `(n, ntime)`, one
    column per time, and the dataset `t` of the times.
  - `run!(integrator, h5file, nsteps)` of a [`CollisionIntegrator`](@ref) writes the datasets `z`
    and `t` too, also for a model of a `ParticleDistribution`.

A trajectory is read from the open file:

```julia
using HDF5
using GeometricIntegrators: timesteps
using ParticleMethods: ParticleTrajectory

h5open(h5file, "r") do h5
    traj = ParticleTrajectory(h5)
    (length(traj), timesteps(traj), traj[end].z)
end
```

The run holds one state in memory at a time, so the length of a run is limited by the disk, not by
the memory. After the last step, `run!` copies the final state into the distribution of the model
and returns that distribution.

A time span that is not a multiple of the step ends at the last time of that solution. That time
lies before `t₁`, or a few ulps past `t₁` where the last step ends there.

## Ensembles

[`sodeensemble`](@ref) builds the training data of a reduced model: one Vlasov–Poisson problem per
member of a list of particle distributions, as a `GeometricEquations.SODEEnsemble` that
`GeometricIntegrators.integrate` solves in one call.
[Vlasov–Poisson](vlasov_poisson.md#Ensembles-of-runs) shows how to use it.
