```@meta
CurrentModule = VlasovMethods
```

# Vlasov–Poisson

The electrostatic Vlasov–Poisson system of one species of the charge ``+1`` in one position and
one velocity dimension is

```math
\frac{\partial f}{\partial t} + v \, \frac{\partial f}{\partial x} + E \, \frac{\partial f}{\partial v} = 0 ,
\qquad
E = - \frac{\partial \phi}{\partial x} ,
\qquad
- \frac{\partial^2 \phi}{\partial x^2} = \rho = \int f \, dv ,
```

on a periodic interval in ``x``. The periodic Poisson equation has a solution only for a source of
zero mean: the solver of the potential drops the mean of ``\rho``, a uniform neutralising
background, and returns the potential of zero mean. The energy of the system

```math
H = \frac{1}{2} \int\!\!\int v^2 f \, dx \, dv + \frac{1}{2} \int \left( \frac{\partial \phi}{\partial x} \right)^2 dx
```

is conserved. [`VlasovPoisson`](@ref)`(dist, potential)` is the model. Its distribution decides
the discretisation: a [`ParticleDistribution`](@ref) gives the particle-in-cell method, and a
[`GridDistribution`](@ref) gives the grid method of Arakawa. In both cases the potential is a
`Potential` of [PoissonSolvers](https://github.com/JuliaPlasma/PoissonSolvers.jl).

## Particles

With the particle distribution ``f_p = \sum_\alpha w_\alpha \delta(x - x_\alpha) \delta(v - v_\alpha)``,
the Vlasov equation becomes the equations of motion of the particles,

```math
\dot{x}_\alpha = v_\alpha , \qquad \dot{v}_\alpha = E(x_\alpha) .
```

The potential is a periodic B-spline. At each evaluation of the field, the particle weights are
deposited onto the spline basis, `projection!(potential, dist)`, the Poisson problem is solved,
and ``E = -\partial_x \phi`` is evaluated at the particle positions. A position is reduced into
the periodic domain at the evaluation, so the state keeps the unwrapped positions.

[`SplittingMethod`](@ref) splits the vector field into the advection ``\dot{x} = v`` and the
acceleration ``\dot{v} = E(x)``. Both have exact flows, and the method composes them with the
symmetric Strang composition, which is of second order.

```@example vp-particles
using HDF5
using PoissonSolvers
using VlasovMethods
using ParticleMethods: ParticleTrajectory

dist = initialize!(ParticleDistribution(1, 1, 10_000), NormalDistribution(seed = 42))
potential = Potential(PeriodicBasisSpline((0.0, 1.0), 3, 16))
model = VlasovPoisson(dist, potential)

method = SplittingMethod(model, (0.0, 4.0), 0.1)
h5file = tempname() * ".hdf5"
run!(method, h5file)

z = h5open(h5file, "r") do h5
    traj = ParticleTrajectory(h5)
    stack(traj[s].z for s in eachindex(traj))
end
size(z)
```

[`run!`](@ref) writes a `ParticleTrajectory` of ParticleMethods, whose step `traj[s]` is the
particle list at the time slice `s`. The array `z` holds the positions in `z[1, :, s]` and the
velocities in `z[2, :, s]`. `VlasovHamiltonian(model)` evaluates the energy ``H`` of a state,
with the field energy integrated by the Gauß quadrature of the spline basis. The splitting method
does not conserve ``H`` exactly, but its error stays bounded:

```@example vp-particles
H = VlasovMethods.VlasovHamiltonian(model)
energy = [H(0.0, z[:, :, s], (w = dist.particles.w,)) for s in axes(z, 3)]
maximum(abs, energy .- energy[1]) / energy[1]
```

```@example vp-particles
using CairoMakie
CairoMakie.activate!(type = "png")

slices = [1, 21, 41]
plot_phase_space(z, slices; xdomain = (0.0, 1.0),
    titles = ["t = $(0.1 * (s - 1))" for s in slices])
```

The particles start from a normal density in ``x`` about ``x = 1/2`` and a normal distribution in
``v``. The free streaming shears the distribution into filaments, and the field of the density
peak accelerates the particles away from it. The colours mark the sign of the initial velocity.

### Ensembles of runs

A reduced model learns from the runs of several initial conditions. [`sodeensemble`](@ref) builds
one `GeometricEquations.SODEEnsemble` of the model, with one member per particle distribution.
Each member keeps its own initial state and its own weights, and all members share the potential
of the model. `GeometricIntegrators.integrate(ensemble, Strang())` solves the members one after
another:

```julia
using GeometricIntegrators

members = [initialize!(ParticleDistribution(1, 1, 1000), ShiftedNormalV((0.0, 1.0), u))
           for u in (0.0, 0.5, 1.0)]
ensemble = sodeensemble(model, members, (0.0, 10.0), 0.1)
solution = integrate(ensemble, Strang())
```

## Grids

With the values ``f_{ij}`` of a [`GridDistribution`](@ref) at the nodes ``(x_i, v_j)``, the model
is the semi-discrete system

```math
\dot{f} = - [f, h] , \qquad h_{ij} = \frac{v_j^2}{2} + \phi_i , \qquad \phi = G \rho ,
\qquad \rho_i = h_v \sum_j f_{ij} ,
```

with the Arakawa discretisation ``[\cdot, \cdot]`` of the canonical bracket of GeometricBrackets.
The constructor assembles the ``n_x \times n_x`` Green's matrix ``G`` of the potential once, from
an FFT solver or a matrix-free solver of PoissonSolvers, and symmetrises it. The discrete energy
is then quadratic in ``f``, and the implicit midpoint rule conserves it.

[`GeometricIntegrator`](@ref)`(model, tspan, tstep, method)` takes any ODE method of
GeometricIntegrators. The default `ImplicitMidpoint()` conserves the energy. Its default solver is
the Newton method of GeometricSolvers with GMRES on Jacobian–vector products, which holds no
Jacobian matrix, so the solver's storage grows linearly in ``n_x n_v``; the integrator also holds
the ``n_x \times n_x`` Green's matrix. The keyword `solver` selects another solver.

!!! warning "The grid is periodic in the velocity"
    The Arakawa bracket wraps both directions of the grid. The scheme is valid only while ``f``
    vanishes at both ends of the velocity range, to `eps(T)` times its maximum. This is the
    default closure of the velocity grid; the closure of the section
    [Bounded velocity closure](@ref) does not wrap.

The example below is the linear Landau damping of the wave number ``k = 0.5`` with the amplitude
``0.01``. The amplitude of the first Fourier mode of the field decays at the rate
``\gamma \approx -0.1533``.

```@example vp-grid
using GeometricIntegrators: RK4
using HDF5
using PoissonSolvers
using VlasovMethods

k, α, nx, nv = 0.5, 0.01, 32, 129
L = 2π / k
basis = FFTWBasis((0.0, L), nx)
x = basis.xgrid[1:nx]
v = range(-8.6, 8.6; length = nv)

values = (1 .+ α .* cos.(k .* x)) .* exp.(-v' .^ 2 ./ 2) ./ sqrt(2π)
dist = GridDistribution(values, (0.0, L), (-8.6, 8.6))
model = VlasovPoisson(dist, Potential(basis))

int = VlasovMethods.GeometricIntegrator(model, (0.0, 20.0), 0.05, RK4())
h5file = tempname() * ".hdf5"
run!(int, h5file)

t = h5read(h5file, "t")
f = h5read(h5file, "z")
size(f)
```

The amplitude of the first mode of the field follows from the density of each state:

```@example vp-grid
function mode1(q)
    ρ = step(dist.v) .* vec(sum(reshape(q, nx, nv); dims = 2))
    ϕ = solve(model.potential.solver, ρ)
    return k * (2 / nx) * abs(sum(ϕ .* exp.(-im * k .* x)))
end

E₁ = [mode1(f[:, s]) for s in axes(f, 2)]

using CairoMakie
CairoMakie.activate!(type = "png")

fig = Figure(size = (760, 380))
ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "|E₁|", yscale = log10)
lines!(ax, t, E₁; label = "grid model")
lines!(ax, t, E₁[1] .* exp.(-0.1533 .* t); linestyle = :dash, color = :black,
    label = "γ = -0.1533")
axislegend(ax; position = :lb)
fig
```

The script `scripts/landau_damping_1d1v.jl` fits the rate to the peaks of ``|E_1|`` on a finer
grid, and checks it against the textbook value.

## Bounded velocity closure

The keyword `closure = BoundedVelocityClosure()` of
[`GeometricIntegrator`](@ref)`(model, tspan, tstep, method; closure)` bounds the velocity range
instead of wrapping it, with zero inflow. The unknowns are the interior nodes
``j = 2, \dots, n_v - 1``; ``f`` and the Hamiltonian are read as zero on and beyond the end nodes,
with ``\chi`` the indicator of the unknowns. The Hamiltonian argument of the bracket is cut to the
unknowns, and the field is the periodic bracket of the cut data, read at the unknowns:

```math
\dot{f} = \chi \circ [P h, \chi \circ f] , \qquad
P h = \chi \circ (\phi \otimes 1 + 1 \otimes \tfrac{v^2}{2}) , \qquad
\phi = G \rho , \qquad \rho_i = h_v \sum_{j=2}^{n_v-1} f_{ij} ,
```

and ``\dot{f} = 0`` at the end nodes. On grid functions that vanish on and beyond the end nodes,
Arakawa's form ``T(a, b, c) = \langle a, [b, c] \rangle``, with
``\langle a, b \rangle = h_x h_v \sum_i \sum_{j=2}^{n_v-1} a_{ij} b_{ij}``, is the form of the
infinite lattice, which is totally antisymmetric. So ``\dot{f}`` is the field of the cyclic
average of ``T``, and the energy rate
``\langle P h, \dot{f} \rangle = T(P h, P h, \chi \circ f)`` vanishes.
The discrete energy

```math
H = h_x h_v \sum_i \sum_{j=2}^{n_v-1} f_{ij} \frac{v_j^2}{2} + \frac{h_x}{2} \rho^\mathsf{T} G \rho
```

is quadratic, so the implicit midpoint rule keeps it to the Newton solve. The mass is not kept:
its rate ``\langle 1, \dot{f} \rangle`` is the flux
``-h_x h_v \sum_i \sum_{j \in \{1, n_v\}} [P h, \chi \circ f]_{ij}`` through the end nodes.

The initial state of the run is the distribution with its end columns set to zero; the
distribution itself changes only when `run!` writes the states back. Where ``f`` vanishes on the
two outermost nodes at each end, ``j \in \{1, 2, n_v - 1, n_v\}``, the bounded and the periodic
closure give the same field. The default is [`PeriodicVelocityClosure`](@ref).

## Parity splitting

On a velocity grid symmetric about 0, the reflection ``v \mapsto -v`` of the nodes,
``(R f)_{ij} = f_{i, n_v + 1 - j}``, splits the state into a stationary even background
``f_0(v)``, an even part ``f^+`` and an odd part ``f^-``,

```math
f = 1 \otimes f_0 + f^+ + f^- , \qquad f^- = \tfrac{1}{2} (f - R f) , \qquad
f^+ = \tfrac{1}{2} (f + R f) - 1 \otimes f_0 ,
```

which [`parity_split`](@ref) computes and [`parity_merge`](@ref) inverts. The bracket term
``P(f, h)`` of the grid model is graded by the reflection: ``P(\text{even}, \text{even})`` is
odd and ``P(\text{odd}, \text{even})`` is even. The Hamiltonian
``h = \phi \otimes 1 + 1 \otimes v^2 / 2`` is even, an odd part has no density and no kinetic
energy, and with ``F_0 = 1 \otimes f_0`` the equations of the two parts are

```math
\dot{f}^+ = P(f^-, h(F_0 + f^+)) , \qquad \dot{f}^- = P(F_0 + f^+, h(F_0 + f^+)) .
```

The discrete energy ``H = h_x h_v \sum f v^2 / 2 + (h_x / 2) \rho^\mathsf{T} G \rho`` depends on
``f^+`` alone. [`ParitySplitting`](@ref)`(model, tspan, tstep)` takes the Strang step of the
two equations: a half step of ``f^-``, which is exact because its right-hand side does not depend
on ``f^-``; the implicit midpoint step of ``f^+`` with ``f^-`` frozen, a linear system that is
skew-gradient for ``H``; and a second half step of ``f^-``. The half steps leave ``H`` unchanged,
and the midpoint step keeps it to the tolerance of its solve, so the energy is kept by the
formulation, with no projection. The splitting is of second order and keeps the mass; it does not
keep the ``L^2`` norm.

The midpoint step is solved by GeometricSolvers' `Newton` with the matrix-free `GMRES`, to the
residual test ``\|F\|_2 \le \mathrm{tol} \, \|F_0 + f^+ + f^-\|_2``, `tol = 4eps(T)` by default. A
relative test cannot be met there: while ``f^-`` is small, the initial residual is small too, and
a fraction of it falls below the round-off of ``f^+``. The default background is the x-mean of
the even part of the initial values. [`run!`](@ref)`(method, h5file)` writes the states and the
times in the layout of the model's [`GeometricIntegrator`](@ref).

```julia
using PoissonSolvers: FFTWBasis, Potential
using VlasovMethods

dist = GridDistribution(zeros(16, 32), (0.0, 4π), (-7.5, 7.5))
dist.values .= (1 .+ 0.2 .* cos.(dist.x ./ 2)) .* exp.(-dist.v' .^ 2 ./ 2) ./ sqrt(2π)
model = VlasovPoisson(dist, Potential(FFTWBasis((0.0, 4π), 16)))
method = ParitySplitting(model, (0.0, 10.0), 0.05)
run!(method, "parity.h5")
```

## Splines

A [`TensorSplineDistribution`](@ref) holds ``f(x, v) = \sum_{ij} A_{ij} B_i(x) C_j(v)`` on a
periodic B-spline basis ``B_i`` in ``x`` and a clamped (`Free()`) B-spline basis ``C_j`` in ``v``,
which reproduces ``1``, ``v`` and ``v^2``. With a spline potential on its ``x``-basis,
[`VlasovPoisson`](@ref)`(dist, potential)` is the Galerkin model

```math
\mathbb{M}_x \dot{A} \, \mathbb{M}_v = r , \qquad r_{ij} = \bar{T}(B_i C_j, h, f) , \qquad
h = \phi + \frac{v^2}{2} ,
```

with the mass matrices ``\mathbb{M}_x`` and ``\mathbb{M}_v`` of the two bases and the potential
``\phi`` of the spline solver of PoissonSolvers. The Galerkin form
``T(a, b, c) = \int\!\!\int a \, \{b, c\} \, dx \, dv`` of the canonical bracket
``\{b, c\} = \partial_x b \, \partial_v c - \partial_v b \, \partial_x c`` is antisymmetric in
``(b, c)``, but on the clamped velocity basis not in ``(a, b)``: boundary terms at the ends
``\pm V`` of the velocity domain remain. Its cyclic average

```math
\bar{T}(a, b, c) = \frac{1}{3} \left( T(a, b, c) + T(b, c, a) + T(c, a, b) \right)
```

is totally antisymmetric, the Galerkin analogue of Arakawa's bracket. The energy

```math
H = \int\!\!\int \frac{v^2}{2} f \, dx \, dv + \frac{1}{2} \int (\phi')^2 \, dx
```

is quadratic in ``A`` with the gradient ``\mathbb{M}_x \hat{h} \, \mathbb{M}_v``, so its rate
``\bar{T}(h, h, f)`` vanishes. The mass is not kept: its rate
``\bar{T}(1, h, f) = \frac{1}{3} \int \phi'(x) \, (f(x, V) - f(x, -V)) \, dx`` is a flux through the
ends of the velocity domain, which vanishes while ``f`` vanishes there.

On a symmetric velocity domain ``[-V, V]``, the unshifted Hamiltonian ``h = \phi + v^2 / 2`` leaves
an ``O(V^2 / (h_x h_v))`` boundary-streaming contribution in ``\bar{T}`` at ``v = \pm V``. Passing
`energy_gauge = ShiftedKineticEnergy()` to [`VlasovPoisson`](@ref)`(dist, potential; energy_gauge)`
replaces ``h`` with the shifted Hamiltonian ``\tilde{h} = \phi + (v^2 - V^2) / 2``, whose
kinetic-energy term vanishes at ``v = \pm V`` and removes that ``V^2`` contribution while keeping
total antisymmetry, ``L^2`` conservation, the same boundary mass flux of a given ``f``, and the
shifted quadratic energy

```math
\tilde{H} = H - \frac{V^2}{2} M = \int\!\!\int \frac{v^2 - V^2}{2} f \, dx \, dv +
\frac{1}{2} \int (\phi')^2 \, dx .
```

A contribution of order ``\|\phi\|_\infty / (h_x h_v)`` at ``v = \pm V`` stays, so the stiffness
still grows with the mesh. The step keeps ``\tilde{H}`` and not ``H``: the physical energy changes by
``\Delta H = (V^2 / 2) \, \Delta M`` where the mass is not kept. A constant ``\tilde{H}`` therefore
does not show a constant ``H``; [`invariants`](@ref) returns both energies and the mass (see
[Invariants of a state](@ref)).

The default is [`UnshiftedKineticEnergy`](@ref); [`ShiftedKineticEnergy`](@ref) requires exact
endpoint symmetry `leftendpoint(domain(vbasis)) == -rightendpoint(domain(vbasis))` on any uniform
or nonuniform symmetric velocity mesh and throws an `ArgumentError` otherwise.

[`GalerkinMidpoint`](@ref)`(model, tspan, tstep)` steps the model by the implicit midpoint rule,
which keeps the model's quadratic energy (``H`` or ``\tilde{H}``) to the tolerance of its
Newton–GMRES solve, and [`run!`](@ref) writes the coefficient matrix of every state as a column of
the dataset `z`. The solve stops at the larger of `tol` times the norm of the coefficients and a
round-off floor, which it measures in each step: the round-off of the residual grows with the mesh
and the step, and no iterate goes below it. `tol = 0` stops at the floor.

```julia
using PoissonSolvers: Potential
using VlasovMethods

xbasis = PeriodicBSplineBasis(UniformMesh(16, 0.0 .. 4π), 3)
vbasis = BSplineBasis(UniformMesh(97, -25.0 .. 25.0), 3, Free())
landau(x, v) = (1 + 0.2 * cos(x / 2)) * exp(-v^2 / 2) / sqrt(2π)
dist = TensorSplineDistribution(xbasis, vbasis, landau)
model = VlasovPoisson(dist, Potential(xbasis))
run!(GalerkinMidpoint(model, (0.0, 2.0), 0.05), tempname(; suffix = ".hdf5"))
```

### Wall-projected bracket

The keyword `bracket` of [`VlasovPoisson`](@ref) selects the discrete bracket of the spline model.
The default, [`CyclicBracket`](@ref), is ``\bar{T}``. [`WallProjectedBracket`](@ref) applies
``\bar{T}`` to projected arguments on any velocity domain ``[a, b]``, symmetric or asymmetric,

```math
T'(f, g, h) = \bar{T}(P f, P g, P h) , \qquad P g = g - \ell_1(g) \, 1 , \qquad
\ell_1(g) = \frac{1}{2 L} \int_0^L \big( g(x, a) + g(x, b) \big) \, dx .
```

``T'`` is totally antisymmetric, and ``T'(\cdot, \cdot, 1) = 0`` because ``P 1 = 0``. The model
therefore conserves the mass, the energy ``H`` and the ``L^2`` norm, also while ``f`` does not
vanish at the ends of the velocity domain. Unlike [`ShiftedKineticEnergy`](@ref),
[`WallProjectedBracket`](@ref) accepts asymmetric velocity domains ``[a, b]``; it requires a clamped
`Free()` velocity `BSplineBasis` and throws an `ArgumentError` otherwise. On a symmetric velocity
domain ``[-V, V]``, the two brackets conserve:

| bracket and gauge | mass ``M`` | ``H`` | ``H - (V^2/2) M`` | ``L^2`` norm |
|:--|:--|:--|:--|:--|
| `CyclicBracket`, unshifted | if ``f(\pm V) = 0`` | yes | if ``f(\pm V) = 0`` | yes |
| `CyclicBracket`, shifted | if ``f(\pm V) = 0`` | if ``f(\pm V) = 0`` | yes | yes |
| `WallProjectedBracket`, either gauge | yes | yes | yes | yes |

The kinetic-energy gauge has no effect on the field of ``T'``, because a constant in ``h`` has none.
The projection also removes the ``O(V^2 / (h_x h_v))`` contribution at ``v = \pm V`` on a symmetric
velocity domain. These limits hold:

- ``\ell_1`` is a mean over ``x``, so ``T'`` is not local in ``x``: the mass that crosses the ends of
  the velocity domain returns to the outermost velocity functions at every ``x``.
- The contribution of order ``\|\phi\|_\infty / (h_x h_v)`` at ``v = \pm V`` remains, as for
  ``\bar{T}``.
- The momentum is not conserved in general, and the Jacobi identity is not claimed.

[`GalerkinMidpoint`](@ref) steps the model with either bracket. The spline
[`ParitySplitting`](@ref) and [`ParityMidpoint`](@ref) step the `CyclicBracket` and throw an
`ArgumentError` for the `WallProjectedBracket`.

```julia
model = VlasovPoisson(dist, Potential(xbasis); bracket = WallProjectedBracket())
run!(GalerkinMidpoint(model, (0.0, 2.0), 0.05), tempname(; suffix = ".hdf5"))
```

### Spline parity splitting

On a clamped `Free()` velocity `BSplineBasis` over a uniform symmetric interval ``[-V, V]``,
velocity reflection ``(R_v A)_{ij} = A_{i, n_v + 1 - j}`` grades the cyclically averaged spline
bracket ``\bar{T}`` under either [`UnshiftedKineticEnergy`](@ref) or
[`ShiftedKineticEnergy`](@ref). [`ParitySplitting`](@ref)`(model, tspan, tstep; background,
stage2_solver, tol, max_iterations)` splits the coefficient matrix as ``A = F_0 + f^+ + f^-`` via
[`parity_split`](@ref) and takes the second-order, time-reversible Strang step of ``f^-`` (exact
explicit half steps) and ``f^+`` (linear implicit midpoint step with ``f^-`` frozen), conserving
the model's quadratic energy (``H`` or ``\tilde{H}``) to the Stage 2 solve tolerance by
construction.

The composed splitting step (with explicit ``f^-`` half steps) is stable only while
``\tau \le 2/\rho``, with ``\rho`` the largest frequency of the field at a fixed Hamiltonian, which
grows with the mesh in both gauges. For the state ``(1 + 0.5 \cos(x/2)) M(v)``, with the Maxwellian
``M``, on 32 × 64 cubic splines with ``V = 6``, ``2/\rho`` is about 0.0095 in the shifted gauge and
about 0.0010 in the unshifted one. Above the limit ``f^-`` can grow. Where a half step of ``f^-``
leaves the ``L^2`` norm of the state above 1.01 times that of the initial state and ``\tau`` is above
an estimate of ``2/\rho``, [`run!`](@ref) throws an `ErrorException` that names the growth, the step
and the limit. A run above the limit that shows no such growth is not reported, and far above the
limit the Stage 2 solve can fail before the growth shows.

The `background` argument accepts `nothing` (the ``x``-mean of the even part of the initial
coefficients), an even velocity vector of length ``n_v``, or an ``x``-dependent ``R_v``-even
``n_x \times n_v`` matrix, handled by the matrix overloads of [`parity_split`](@ref) and
[`parity_merge`](@ref). Every stage uses the background only in the sum ``F_0 + f^+``, which is
the even part of the coefficients for any ``F_0``, so the result does not depend on `background`
beyond rounding. The keyword `stage2_solver` selects the Stage 2 linear solver: `:fixedpoint`
(the default, iterated midpoint fixed-point iteration with `tol = 4096 * eps(T)`) or `:gmres`
(GeometricSolvers' `Newton` with matrix-free `GMRES` and the exact affine Jacobian–vector
product, `tol = 64 * eps(T)`), for stiff cases with nonzero boundary values ``f^-(\pm V)``. Both
solvers throw an `ErrorException` on non-convergence while closing the HDF5 file and leaving
`model.distribution.coefficients` unchanged.

```julia
using PoissonSolvers: Potential
using VlasovMethods

xbasis = PeriodicBSplineBasis(UniformMesh(16, 0.0 .. 4π), 3)
vbasis = BSplineBasis(UniformMesh(29, -7.5 .. 7.5), 3, Free())
f0(x, v) = (1 + 0.2 * cos(x / 2)) * exp(-v^2 / 2) / sqrt(2π)
dist = TensorSplineDistribution(xbasis, vbasis, f0)
model = VlasovPoisson(dist, Potential(xbasis); energy_gauge = ShiftedKineticEnergy())
method = ParitySplitting(model, (0.0, 10.0), 0.025; stage2_solver = :fixedpoint)
run!(method, tempname(; suffix = ".hdf5"))
```

### Coupled implicit-midpoint parity method

[`ParityMidpoint`](@ref)`(model, tspan, tstep; background, tol, max_iterations)` solves the
coupled parity equations by the implicit midpoint rule on both `GridDistribution` and
`TensorSplineDistribution` models, eliminating the explicit ``f^-`` CFL limit while conserving
both the model's quadratic energy (``H`` or ``\tilde{H}``) and the ``L^2`` norm to the solver
tolerance. On a spline model the solve stops at the larger of `tol` times the norm of the
coefficients and the round-off floor of its residual, as that of [`GalerkinMidpoint`](@ref) does.
Each step eliminates
the odd component ``f^-`` via the Schur complement into a reduced system on the even component
``f^+`` (half the velocity unknowns), solved by cached-linearization Newton–GMRES.

```julia
method = ParityMidpoint(model, (0.0, 10.0), 0.05)
run!(method, tempname(; suffix = ".hdf5"))
```

## Invariants of a state

[`invariants`](@ref)`(model, state)` returns `(; mass, momentum, energy, evolved_energy, l2,
minimum)` of a state of a grid or a spline model. The state is the matrix of the node values or of
the spline coefficients, or a column of the dataset `z` that the [`run!`](@ref) of a method writes.

- `energy` is the physical energy ``H``, and `evolved_energy` is the energy of the model's gauge:
  ``\tilde{H}`` with [`ShiftedKineticEnergy`](@ref), and ``H`` otherwise.
- `l2` is the norm ``\|f\|_{L^2}``.
- `minimum` is the least value of ``f`` at the nodes of the grid, or of the tensor quadrature of the
  spline bases. It is no bound of a spline between those nodes.

The velocity domain ``[-3.5, 3.5]`` of this example cuts the distribution, so the mass and the
physical energy change while the evolved energy stays at round-off:

```julia
using HDF5: h5read
using PoissonSolvers: Potential
using VlasovMethods

xbasis = PeriodicBSplineBasis(UniformMesh(16, 0.0 .. 4π), 3)
vbasis = BSplineBasis(UniformMesh(29, -3.5 .. 3.5), 3, Free())
f0(x, v) = (1 + 0.3 * cos(x / 2)) * exp(-(v - 0.5)^2 / 2) / sqrt(2π)
dist = TensorSplineDistribution(xbasis, vbasis, f0)
model = VlasovPoisson(dist, Potential(xbasis); energy_gauge = ShiftedKineticEnergy())
file = tempname(; suffix = ".hdf5")
run!(GalerkinMidpoint(model, (0.0, 0.5), 0.05; tol = 64eps()), file)

z = h5read(file, "z")
a, b = invariants(model, z[:, 1]), invariants(model, z[:, end])
(b.energy - a.energy) / a.energy                         # -1.8e-3
(b.evolved_energy - a.evolved_energy) / a.evolved_energy # round-off
```

The grid model does not know the closure of the velocity range, which is a keyword of
[`GeometricIntegrator`](@ref). Its energy sums all nodes, so for a run with the
[`BoundedVelocityClosure`](@ref) it is the kept energy only where ``f`` vanishes at the two end
nodes.

## Reduced tensors

The bracket of the grid model is a tensor of three indices on the grid. A Galerkin reduction of
the grid model contracts it with a reduced basis. [Grid-based reduced tensors](grid_tensors.md)
describes the reduced tensors.
