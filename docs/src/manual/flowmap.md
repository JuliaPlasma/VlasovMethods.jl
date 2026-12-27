```@meta
CurrentModule = VlasovMethods
```

# The flow-map method

[`FlowMapIntegrator`](@ref) solves the Vlasov–Poisson equation in one position and one velocity
dimension, periodic in ``x`` with the period ``L``. It keeps the flow map itself: the distribution
at a later time is the initial one composed with the inverse of a map, and the electric potentials
of the time windows define this map.

## The equation and its units

```math
\partial_t f + v \, \partial_x f - \partial_x \phi \, \partial_v f = 0 , \qquad
- \partial_x^2 \phi = \int f \, dv - \text{mean} .
```

The charge and the mass of a particle are 1, and a neutralising background removes the mean of the
density. For a density with the mean 1 the time is in units of the inverse plasma frequency. With a
thermal velocity of 1 the length is then in units of the Debye length.

The initial distribution is a formula ``f_0(x, v)`` on ``[0, L]``. A finite number of labels
``(x_p, v_p)`` with the weights ``w_p`` stands for the charge that drives the field.
[`flow_map_labels`](@ref) places them on tensor nodes, with ``w_p = f_0 \, \Delta x \, \Delta v``.

## A run

This run is strong Landau damping, with 8 modes and 32 × 256 labels. `run!(method)` takes no file
and returns a [`FlowMapSolution`](@ref).

```@example flowmap
using VlasovMethods

f₀(x, v) = (1 + cos(x / 2) / 2) * exp(-v^2 / 2) / sqrt(2π)

modes = FourierModes(4π, 8)
labels = flow_map_labels(f₀, modes, (-6, 6), 32, 256)
method = FlowMapIntegrator(f₀, labels, modes, (0.0, 3.0), 0.25)
sol = run!(method)

(converged = all(sol.converged), residual = maximum(sol.residual),
    iterations = extrema(sol.iterations), singular_value = minimum(sol.singular_value))
```

The energy ``\frac{1}{2} \sum_p w_p V_p^2 + \frac{1}{2} |\rho(X)|^2``, with the loads
``\rho_j(X) = \sum_p w_p \, e_j(X_p)`` of the modes, and the momentum ``\sum_p w_p V_p`` are
recorded at each window end:

```@example flowmap
(energy_change = maximum(abs, sol.energy ./ sol.energy[1] .- 1),
    momentum_change = maximum(abs, sol.momentum .- sol.momentum[1]))
```

The result is a function of a window end, a position and a velocity. It evaluates ``f_0`` at the
inverse of the flow map, so ``f`` at a label keeps its first value:

```@example flowmap
x, v = sol.labels.particles.x[1000], sol.labels.particles.v[1000]
ξ, η = sol.initial_labels.particles.x[1000], sol.initial_labels.particles.v[1000]
(sol(3.0, x, v), f₀(ξ, η))
```

``f`` is known at the window ends `sol.potential.times` only. Another time throws an
`ArgumentError`. The run has the whole windows that fit into the time span, so its last window end
can lie before the end of the span. Points broadcast:

```@example flowmap
f = sol.(3.0, range(0, 4π; length = 65), range(-6, 6; length = 129)')
extrema(f)
```

## The potential

In the window ``[t_{n-1}, t_n]`` of the length ``h``, with
``\ell = 2 (t - t_{n-1}) / h - 1 \in [-1, 1]``,

```math
\phi(t, x) = \sum_{i = 1}^{2K} \left( C_{i1} + C_{i2} \, \ell \right) e_i(x) , \qquad
e_j = a_j \cos(k_j x) , \quad e_{K+j} = a_j \sin(k_j x) , \quad
k_j = \frac{2 \pi j}{L} , \quad a_j = \frac{\sqrt{2 / L}}{k_j} ,
```

with `C = sol.potential.coefficients[:, :, n]`. The potential is of degree 1 in ``t`` in each
window, and it jumps between windows. See [`SpaceTimePotential`](@ref) and
[`FourierModes`](@ref).

The potential is a function of a time and a position, and
[`electric_field`](@ref electric_field(::SpaceTimePotential, ::Real, ::Real)) gives
``-\partial_x \phi``, the force on a label. Any time of the run is allowed. A window end belongs to
the window that starts there, and the last one to the last window:

```@example flowmap
φ = sol.potential
(φ(1.1, 0.5), electric_field(φ, 1.1, 0.5))
```

Both broadcast over points, as in `φ.(1.1, range(0, 4π; length = 65))`.

The scheme is a discretisation of Low's action, the Lagrangian formulation of the Vlasov equation
of F. E. Low, *A Lagrangian formulation of the Boltzmann–Vlasov equation for plasmas*, Proc. R.
Soc. Lond. A 248, 282–287 (1958),
[doi:10.1098/rspa.1958.0244](https://doi.org/10.1098/rspa.1958.0244). The labels move through a
window by a composition of position Verlet steps of order 4, of M. Suzuki, *Fractal decomposition
of exponential operators with applications to many-body theories and Monte Carlo simulations*,
Phys. Lett. A 146, 319–323 (1990),
[doi:10.1016/0375-9601(90)90962-N](https://doi.org/10.1016/0375-9601%2890%2990962-N). The same
quadrature rule in time stands in the field equation for ``C``, and the method is of order 4 in
``h``. The docstring of [`FlowMapIntegrator`](@ref) gives the formulas.

## The structure

The method has two properties, and each has its own condition.

 1. **The map of a characteristic is symplectic.** For the potential that a window has found, the
    map of a point ``(x, v)`` over the window has a Jacobian of the determinant 1. This holds for
    each potential, also for one that does not solve the field equation.
 2. **The whole update of all labels is symplectic** in
    ``\sum_p w_p \, dX_p \wedge dV_p``, with the potential as a function of the labels. This holds
    where the field equation is solved to round-off. It does not hold for a window that
    `converged` marks as `false`.

Both need a potential that is twice continuously differentiable in ``x``. The Fourier modes give
such a potential.

The energy is not conserved exactly. Its error depends on the length of the window, so measure it
for each problem, as in the run above.

## The solve of a window

The coefficients of a window are the fixed point of an iteration, from the potential of the labels
at its start. A window has converged where the residual reaches round-off, a bound of
``\varepsilon (1 + k_1 \max(|X_0| + h |V_0|))`` with the labels ``(X_0, V_0)`` at its start. The
iteration ends unconverged after 300 iterations. Take at least ``2K + 1`` labels for ``K`` modes,
or a smaller `tstep`: with fewer labels the iteration can stall above this bound or diverge.

  - **A window that does not converge** ends the run with an error that asks for a smaller `tstep`.
    With `on_failure = :warn` the run warns once, goes on, and marks each such window in
    `sol.converged`. For strong Landau damping with the labels above, one window from the initial
    state converges at `tstep = 4` and not at `tstep = 5`.
  - **A singular window** stops the run with either value of `on_failure`. The smallest singular
    value of the Jacobian of the field equation, normalised with the mass matrix in time, is 1
    when all label weights are zero and is recorded in `sol.singular_value`. The run stops where
    it is below ``\sqrt\varepsilon``. For a cold beam at rest with the density 1 and one mode,
    this happens at `tstep` ≈ 6.99.

## The reports of a window

```@example flowmap
(charge_singular_values = sol.charge_singular_values[:, end],
    window_number = maximum(sol.window_number), dual_residual = dual_residual(sol, 1))
```

  - **`charge_singular_values`** holds the two singular values of the potential of each window, as a
    function of ``t`` and ``x``. A small second one says that the potential is close to one product
    ``a(t) \, b(x)`` in this window.
  - **`window_number`** is ``h^2 (c_+ + G^2) / \pi^2``. ``c_+`` is the largest
    ``\partial_x^2 \phi`` at a label, or zero where all are negative, and ``G^2`` is the largest
    squared plasma frequency that the modes see. For a uniform cold beam of the density 1 the number
    is ``h^2 / \pi^2``. The two constants are maxima over the start of the window, its kicks and its
    end. They are sampled values and no bounds for the times between.
  - **[`dual_residual`](@ref)`(sol, n)`** is the distance in the window `n` between the potential and
    the potential of the labels on their exact path in it. It falls with ``h^{5/2}``.

Where the window number is below 1, the dual residual bounds, up to a factor, the distance of the
path and the potential to a solution **with the same end positions of the labels**. It is no bound
for the error that accumulates over windows. The window number is no condition for the solve: a
window can converge above 1, and `singular_value` tells whether its field equation is regular.

[`loop_integral`](@ref)`(w, X, V)` tests the second property of [The structure](@ref), for this
method and for any other particle method. It is ``\sum_p w_p \oint V_p \, dX_p`` over a closed loop
of label states, one state in each column of `X` and `V`, and a symplectic update keeps it. The
test is necessary and not sufficient, and it needs a small loop whose first integral is not zero.
This example prints the relative change of the integral over two windows:

```@example flowmap
using ParticleMethods: ParticleList

function moved(x, v, w)
    list = ParticleList(permutedims([x v]); variables = (x = 1:1, v = 2:2),
        particle_parameters = (; w = permutedims(w)))
    labels = ParticleDistribution(1, 1, list)
    last = run!(FlowMapIntegrator(f₀, labels, FourierModes(4π, 2), (0.0, 0.6), 0.3)).labels
    return vec(last.particles.x), vec(last.particles.v)
end

w = fill(4π / 12, 12)
x₀, v₀ = range(0.5, 12; length = 12), sin.(1:12)
θ = 2π .* (0:15)' ./ 16
X, V = x₀ .+ 0.01 .* cos.(1:12) .* cos.(θ), v₀ .+ 0.01 .* sin.(θ)
states = [moved(X[:, m], V[:, m], w) for m in axes(X, 2)]
X₁, V₁ = reduce(hcat, first.(states)), reduce(hcat, last.(states))
loop_integral(w, X₁, V₁) / loop_integral(w, X, V) - 1
```

## The number of labels

The labels are a quadrature rule for the charge, and the flow shears them. With the spacing
``\Delta v`` of the labels in ``v`` and the largest wave number ``k_{\max} = 2 \pi K / L``, choose

```math
k_{\max} \, T \, \Delta v \lesssim 0.7
```

for a run to the time ``T``. This rule comes from one test problem, strong Landau damping, with
``f_0 = (1 + 0.5 \cos(x/2)) \, e^{-v^2/2} / \sqrt{2\pi}``, ``L = 4\pi``, 32 nodes in ``x``,
``v \in (-6, 6)``, `tstep = 0.25` and `substeps = 1`:

| `K` | `nv` | ``k_{\max} T \Delta v`` | error of the charge at ``t = 30`` |
|:----|:-----|:------------------------|:----------------------------------|
| 4   | 512  | 1.4                     | 47 %                              |
| 4   | 1024 | 0.7                     | 1.6e-3                            |
| 8   | 1024 | 1.4                     | 21 %                              |
| 8   | 2048 | 0.7                     | 2.2e-3                            |

The error is the relative ``\ell^2`` error of the Fourier coefficients 1 to `K` of the charge,
against a run with `nv = 4096`. The run above has ``4 \cdot 3 \cdot 12 / 256 \approx 0.56``.

In ``x``, [`flow_map_labels`](@ref) needs at least ``2K + 1`` nodes. On ``2K`` nodes the cosine of
the last mode is zero at each node.

The loads are summed in the element type of the labels, so their round-off grows with the number
of labels. For strong Landau damping with 8 modes over 8 windows of 0.25, the coefficients in
`Float32` differ from those in `Float64` by 1e-6 of the largest one at 8192 labels, 8e-6 at
131 072 and 5e-5 at 524 288. Use `Float64` where this matters.
