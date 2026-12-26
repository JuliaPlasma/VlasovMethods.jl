```@meta
CurrentModule = VlasovMethods
```

# Dynamical low rank

A dynamical low-rank method evolves a 1D1V distribution function in the factored form

```math
f(x, v) \approx \sum_{a, b = 1}^{r} X_a(x) \, S_{ab} \, V_b(v) ,
```

with ``r`` x factors ``X_a``, ``r`` v factors ``V_b`` and an ``r \times r`` coefficient matrix
``S``. The state costs ``(n_x + n_v) r + r^2`` numbers in place of ``n_x n_v``.

## The factor space

The factors live in a factor space, a subtype of
[`VlasovMethods.AbstractFactorSpace`](@ref). The space gives the lengths of the factors,
`nx, nv = size(space)`, and the weighted inner products of the x and the v factors with their
orthonormalisations: `VlasovMethods.inner_x`, `VlasovMethods.inner_v`,
`VlasovMethods.orthonormalize_x` and `VlasovMethods.orthonormalize_v`. These four functions and
the abstract type are documented, but not exported.

[`GridFactorSpace`](@ref) is the factor space of the nodes of a
[`GridDistribution`](@ref): a factor is a vector of its values at the nodes, and the inner
products are the rectangle rules of the grid,
``\langle a, b \rangle_x = h_x \sum_i a_i b_i`` and ``\langle a, b \rangle_v = h_v \sum_j a_j b_j``;
the rule in ``v`` is the rule of `velocity_moments` of a grid distribution. The
orthonormalisations return `Q` and `R` of `A = Q R`, with ``h_x Q^\mathsf{T} Q = I`` or
``h_v Q^\mathsf{T} Q = I``.

## The low-rank distribution

[`LowRankDistribution`](@ref) holds the factor space, the factors `X`, `S` and `V`, the number
`nfixed` of leading columns of `V` that span fixed velocity modes, and the ``L^2`` norm
`discarded` of the part that the truncation of the last step dropped. A step that truncates a
state twice, as [`LowRankParitySplitting`](@ref) does with ``f^-``, stores the sum of the two
norms there, an upper bound of the loss. The distribution factorises the node values of a grid
distribution at a rank `r`. With `fixed = [1 v v²]`, the first three columns of `V` span 1,
``v`` and ``v^2``, and the rest of `V` comes from the weighted truncated SVD of the part of ``f``
outside them. The factorisation is then the weighted orthogonal projection of ``f`` onto the
span of `V`, which keeps the density, the momentum and the energy of ``f``:

```@example lowrank
using VlasovMethods

nx, nv = 32, 64
dist = GridDistribution(zeros(nx, nv), (0.0, 4π), (-10.0, 10.0))
dist.values .= [exp(-(v - 0.5sin(x / 2))^2 / 2) / sqrt(2π) for x in dist.x, v in dist.v]

v = collect(dist.v)
d = LowRankDistribution(dist, 5; fixed = hcat(one.(v), v, v .^ 2))
m, md = velocity_moments(dist), velocity_moments(d)
(rank = size(d.S, 1), nfixed = d.nfixed,
 moment_errors = map((a, b) -> maximum(abs, a - b) / maximum(abs, a), m, md))
```

Without fixed modes the factorisation is the weighted truncated SVD of rank `r`, and the moments
are not kept. Where the part of ``f`` outside the fixed modes has a numerical rank below
`r - nfixed`, the remaining columns of `V` come from a Householder QR, with no random numbers, so
a factorisation is the same for every state of the global random number generator.

`velocity_moments(d)` and `evaluate(d, x, v)` work on the factors and never form the
``n_x \times n_v`` array; `GridDistribution(d)` forms it, for tests and diagnostics:

```@example lowrank
f = GridDistribution(d)
maximum(abs, f.values - dist.values) / maximum(abs, dist.values)
```

A step of a method replaces the factors of the mutable `LowRankDistribution`, also by factors
of another rank. The factors are `Matrix{DT}` values, with `DT` the element type of the space.
`LowRankDistribution(space, X, S, V; nfixed)` takes factors on any factor space, stores a
`Matrix{DT}` factor without a copy and converts any other `AbstractMatrix{DT}`, such as a view
or a `Diagonal`, to a new `Matrix{DT}`. It checks their sizes but not their orthonormality.

## The factored fields

A dynamical low-rank step evolves the factors through the projections of the full-order
right-hand side ``F(f) = [h, f]`` of the grid model, with ``h = \phi \otimes 1 + 1 \otimes v^2/2``:
the K-field ``\dot{K} = h_v F(K V^\mathsf{T}) V``, the L-field
``\dot{L} = h_x F(X L^\mathsf{T})^\mathsf{T} X`` and the S-field
``\dot{S} = h_x h_v X^\mathsf{T} F(X S V^\mathsf{T}) V``. The workspace
[`VlasovMethods.LowRankFields1D1V`](@ref) holds the Arakawa bracket, the Green's matrix and the
kinetic energy ``v^2/2`` of the grid, and the functions `VlasovMethods._kfield!`,
`VlasovMethods._lfield!`, `VlasovMethods._sfield!` and `VlasovMethods._potential!` evaluate the
K-, L- and S-fields and the potential on the factors, without forming ``f``. The Hamiltonian
``h`` has rank 2, so each term of Arakawa's stencil projects onto the other factor through
``r \times r`` matrices of shifted columns, and a field costs ``O((n_x + n_v) r^2)`` beyond the
product with the Green's matrix. Each field also takes a given, frozen potential ``\phi``. The
workspace and the functions are documented, but not exported.

## The closure of the fields

The workspace takes the closure of the velocity grid as the keyword `closure` of each of its
constructors, as the grid model does. The default `PeriodicVelocityClosure()` gives the fields
above. With `BoundedVelocityClosure()`, the fields are those of the bounded field
``F_b(f) = \chi \circ [P h, \chi \circ f]`` of the grid model, from the section
[Bounded velocity closure](@ref). The cut Hamiltonian
``P h = \phi \otimes \chi + 1 \otimes (\chi \circ v^2/2)`` has rank 2 too, so the fields keep
their factored form: the velocity sums run over the unknowns ``j = 2, \dots, n_v - 1``, the term
of ``\phi`` is weighted by ``\chi`` at the velocity neighbour, the kinetic energy is cut to the
unknowns, and the density is ``\rho = h_v K (V^\mathsf{T} \chi)``. Rows ``1`` and ``n_v`` of `V`
and `L` are read as zero, and rows ``1`` and ``n_v`` of ``\dot{L}`` are zero. No field forms
``f``. With `X` and `V` orthonormal and the end rows of `V` zero, the DLR field keeps the energy
when ``\chi`` and ``\chi \circ v^2`` lie in the span of `V`.

## The spline factor space

[`SplineFactorSpace`](@ref) is the factor space of the coefficients of a
[`TensorSplineDistribution`](@ref): a factor is a matrix of coefficient vectors in the periodic
x-basis ``\{\varphi_i\}`` or in the clamped velocity basis ``\{\psi_j\}``, and the inner products
are those of ``L^2``, ``\langle a, b \rangle_x = a^\mathsf{T} M_x b`` and
``\langle a, b \rangle_v = a^\mathsf{T} M_v b``, with the mass matrices of the two bases. The
orthonormalisations take the Householder QR of ``U A``, with the upper Cholesky factor ``U`` of
``M = U^\mathsf{T} U``, and return ``Q = U^{-1} \tilde{Q}`` and ``R``, so
``Q^\mathsf{T} M Q = I``. `LowRankDistribution(space, F, r; fixed)` factorises a coefficient
matrix ``F`` as the grid factorisation does, in the ``L^2`` norm; with `fixed` the coefficients
of ``1``, ``v`` and ``v^2``, it keeps the density, the momentum and the kinetic energy of ``F``.
`TensorSplineDistribution(d)` forms the coefficients `X S Vᵀ`, for tests and diagnostics.

The workspace `VlasovMethods.SplineLowRankFields1D1V(space; energy_gauge = UnshiftedKineticEnergy())`
gives the K-, L- and S-fields of the spline Galerkin model of [`VlasovPoisson`](@ref) on the
factors: ``\dot{K} = \dot{F}(K V^\mathsf{T}) M_v V``,
``\dot{L} = \dot{F}(X L^\mathsf{T})^\mathsf{T} M_x X`` and
``\dot{S} = X^\mathsf{T} M_x \dot{F}(X S V^\mathsf{T}) M_v V``, with the full-order field
``\dot F = M_x^{-1} B(F) M_v^{-1}`` of the cyclically averaged Galerkin form. On a symmetric
velocity domain ``[-V, V]``, `energy_gauge = ShiftedKineticEnergy()` sets the workspace kinetic
energy to ``k_0(v) = (v^2 - V^2) / 2`` (removing the ``O(V^2 / (h_x h_v))`` boundary-streaming
contribution of the unshifted [`UnshiftedKineticEnergy`](@ref) default, not the one of order
``\|\phi\|_\infty / (h_x h_v)``, while keeping the shifted energy ``\tilde{H} = H - (V^2 / 2) M`` and
the ``L^2`` norm; ``H`` itself then changes by ``(V^2 / 2) \, \Delta M``);
`ImplicitMidpointSubsteps` reads `w.k0` directly and inherits the shifted gauge automatically. On
three tensor products the form is a difference of two products of one-dimensional integrals, ``h`` has rank 2
and ``f`` rank `r`, so each field is a sum of products of quadratures of the factors, at a cost of
``O((n_x + n_v) r^2)`` beyond the Poisson solve, and no field forms ``f``. The projector
splitting and the BUG integrators step a spline state with this workspace,
`lowrank_step!(Y, ProjectorSplitting(c), w, t, τ)` and `lowrank_step!(Y, BUG(), w, t, τ)`, and
so do the implicit-midpoint substeps and the low-rank parity splitting.

The averaged form is totally antisymmetric, so the projected field keeps the energy when ``1``
and ``v^2`` lie in the span of `V`. The mass is not kept: with ``1`` in the span of `V` the
projected field moves it at the mass rate of the full-order model, one third of the boundary
flux. On a uniform velocity mesh of a symmetric interval the clamped basis is symmetric under
``v \mapsto -v``, and `VlasovMethods.reflect_v(space, A)` reverses the velocity coefficients; on
a `V` whose columns are all even, or all odd, the K- and S-fields vanish and the L-field has the
other parity, to round-off.

## The BUG integrators

The basis-update & Galerkin (BUG) integrators are the reference methods of dynamical low rank.
Each step evolves the factors through the K-, L- and S-fields, and none forms ``f``:

  - [`BUG`](@ref) is the fixed-rank integrator of Ceruti & Lubich 2022
    ([doi:10.1007/s10543-021-00873-0](https://doi.org/10.1007/s10543-021-00873-0)): the K- and
    L-steps from the old bases give the new bases, and the S-step runs on them.
  - [`AugmentedBUG`](@ref) is the rank-adaptive integrator of Ceruti, Kusch & Lubich 2022
    ([doi:10.1007/s10543-021-00907-7](https://doi.org/10.1007/s10543-021-00907-7)): the S-step
    runs on the new bases augmented by the old ones, and the SVD of its result truncates the step,
    to the rank of the input or by a tolerance on the discarded singular values.
  - [`MidpointBUG`](@ref) is the second-order "Midpoint BUG (4r)" of Ceruti, Einkemmer, Kusch &
    Lubich 2024 ([doi:10.1007/s10543-024-01032-x](https://doi.org/10.1007/s10543-024-01032-x)),
    truncated to the rank of its input.

[`lowrank_step!`](@ref)`(Y, method, field, t, τ)` takes one step in place on a
[`LowRankDistribution`](@ref), with the workspace of the fields; each substep is one step of the
classical RK4 tableau. A step counts the fixed modes in the rank and sets `nfixed = 0`, because
no BUG integrator keeps the fixed modes in the span of `V`. A step whose S-step or Galerkin step
leaves a non-finite value does not throw; `all(isfinite, Y.S)` is its status. At the full rank
``r = n_x`` with ``n_x \le n_v \le 2 n_x``, every projection of `AugmentedBUG()` and
`MidpointBUG()` is the identity, and a step is the RK4 step of the full-order model;
`AugmentedBUG(tol; rmin, rmax)` truncates at full rank too, so its step differs from it by up
to `tol` in the weighted Frobenius norm:

```@example lowrank
using PoissonSolvers: FFTWBasis, Potential

model = VlasovPoisson(dist, Potential(FFTWBasis((0.0, 4π), nx)))
Y = LowRankDistribution(dist, nx)
field = VlasovMethods.LowRankFields1D1V(Y, model.work)
lowrank_step!(Y, AugmentedBUG(), field, 0.0, 0.05)
(rank = size(Y.S, 1), nfixed = Y.nfixed, status = all(isfinite, Y.S))
```

The three methods step a state on a [`SplineFactorSpace`](@ref) too, with the workspace
`VlasovMethods.SplineLowRankFields1D1V(space)`. Their algorithm is that of the grid, with the
weights of the grid replaced by the inner products of the space: the new bases are
``U^{-1} \tilde{Q}`` of the Householder QR of ``U A``, orthonormal in the mass matrix, and the
S-step starts from ``(\hat{X}^\mathsf{T} M_x X) S (V^\mathsf{T} M_v \hat{V})``. The singular
values of the core are then those of the spline, so the tolerance of
`AugmentedBUG(tol; rmin, rmax)` bounds the ``L^2`` norm of the discarded part, unless `rmax`
binds: then the step discards more than `tol` allows. On either space the step sets `Y.discarded`
to that norm, which a caller compares with `tol`. The spline field needs a small step: on the
cubic splines of 16 × 97 cells of ``[0, 4\pi) \times [-25, 25]``, the spectral radius of the
linearised field at ``(1 + 0.3 \cos(x/2)) M(v - \sin(x/2))``, with the Maxwellian ``M``, is about
``6 \cdot 10^3``, so an RK4 substep is stable only for ``\tau`` below about
``4.7 \cdot 10^{-4}``.

[`LowRankIntegrator`](@ref)`(Y, method, field, tspan, tstep)` holds a run of a method whose
`lowrank_step!` keeps the rank, or of `AugmentedBUG(tol; rmin, rmax)`, whose rank stays within
`rmax`. [`run!`](@ref) writes the times, the ranks, the norms `discarded` and the factors of every
state into an HDF5 file, with the file attribute `status`, and it stops with an error, after it
sets `status`, at a step that grows the rank beyond the columns that it stores.

[`invariants`](@ref)`(field, Y)` returns the mass, the momentum, the physical energy `energy`, the
energy `evolved_energy` of the gauge and of the velocity closure of `field`, the ``L^2`` norm, the
least value at the nodes and `discarded` of a low-rank state, from its factors:

```@example lowrank
Y = LowRankDistribution(dist, 4)
lowrank_step!(Y, AugmentedBUG(1e-10; rmax = 4), field, 0.0, 0.05)
invariants(field, Y)
```

## The projector splitting

[`ProjectorSplitting`](@ref) is the projector-splitting integrator of Lubich and Oseledets, a
reference method: it splits the tangent projector of the low-rank manifold into a K-substep with
`V` fixed, a backward S-substep, and an L-substep with `X` fixed, and orthonormalises `K` and `L`
by a QR in the weighted products of the factor space. `ProjectorSplitting(:lie)` is the
first-order composition; `ProjectorSplitting(:strang)` is the second-order composition of
Einkemmer and Lubich, which runs its L-substeps at a frozen potential and predicts the midpoint
potential by a half step. Each substep is one RK4 step. [`lowrank_step!`](@ref) advances a
`LowRankDistribution` by one step in place, with the fields of the grid as the right-hand side,
and sets `nfixed = 0`, because the splitting does not keep fixed velocity modes:

```@example lowrank
w = VlasovMethods.LowRankFields1D1V(d.space, model.work)
Y = LowRankDistribution(dist, 5)
method = ProjectorSplitting(:strang)
for n in 0:9
    lowrank_step!(Y, method, w, 0.05n, 0.05)
end
(rank = size(Y.S, 1), nfixed = Y.nfixed,
 orthonormality = maximum(abs, VlasovMethods.inner_x(Y.space, Y.X, Y.X) - one(Y.S)))
```

The step takes any field with methods of the internal functions `_lowrank_kfield!`,
`_lowrank_sfield!` and `_lowrank_lfield!`, and for `:strang` also `_lowrank_potential`, which the
docstring of [`lowrank_step!`](@ref) lists.

## Implicit-midpoint substeps

`ProjectorSplitting(composition; substeps = ImplicitMidpointSubsteps())` replaces each RK4
substep with an implicit-midpoint step of a skew-gradient field. [`ImplicitMidpointSubsteps`](@ref)
takes the bracket of each substep at the Hamiltonian gradient projected onto the factors that the
substep keeps fixed: ``P_V h`` for the K-substep, ``P_X P_V h`` for the S-substep and ``P_X h``
for the L-substep. The Hamiltonian ``H`` is quadratic and the field of each substep is the
skew-gradient field of its own gradient, so each substep keeps ``H`` and the L² norm up to the
tolerance of its solve, for any basis. This is a reference method for the energy, and not a
formulation that keeps the energy by construction. `projected = false` takes the plain gradient
``h`` in every substep, which does not keep ``H``: it is the control of the projected variant.

The projected variant does not converge to the Vlasov solution as ``\tau \to 0`` at a fixed rank. The
K-, S- and L-substeps use three different gradients, so their sum is not the projected Vlasov field
unless the factors hold the gradient, that is, ``1`` and ``v^2`` in the span of `V`, and ``1`` and
``\phi`` in the span of `X`. In one grid test with `:strang` composition at rank 8, the relative
error of ``f`` against a full-rank RK4 reference at ``t = 0.5`` is 7.2e-3 for ``\tau = 0.05`` and
1.1e-2 for ``\tau = 0.0125``, against 1.7e-4 and 3.2e-5 with `projected = false`. Use the
projected variant to test the energy, not to compute a solution.

`:lie` is the composition K(τ) S(τ) L(τ), and `:strang` the symmetric composition
K(τ/2) S(τ/2) L(τ) S(τ/2) K(τ/2), each field self-consistent at its own state. Each substep solves
its implicit-midpoint equation with the Newton method and GMRES of GeometricSolvers, through the
analytic product of the quadratic field. A solve that does not converge throws, and the state
stays as it was. On a grid state the substeps take a `LowRankFields1D1V` of the periodic velocity
closure, and a step refuses a field of another kind:

```@example lowrank
function hamiltonian(f)
    ρ = step(dist.v) .* vec(sum(f; dims = 2))
    return step(dist.x) * step(dist.v) * sum((v .^ 2 ./ 2)' .* f) +
           step(dist.x) / 2 * (ρ' * model.work * ρ)
end
Y = LowRankDistribution(dist, 5)
f₀ = Y.X * Y.S * Y.V'
method = ProjectorSplitting(:strang; substeps = ImplicitMidpointSubsteps())
for n in 0:9
    lowrank_step!(Y, method, w, 0.05n, 0.05)
end
f = Y.X * Y.S * Y.V'
(energy = abs(hamiltonian(f) - hamiltonian(f₀)) / abs(hamiltonian(f₀)),
 l2 = abs(sum(abs2, f) - sum(abs2, f₀)) / sum(abs2, f₀))
```

## Implicit-midpoint substeps on a spline state

On a state of a [`SplineFactorSpace`](@ref), the substeps take the workspace
`VlasovMethods.SplineLowRankFields1D1V(space)`, and the step code, the solves and the
compositions are those of the grid. The bracket of each substep is the cyclically averaged form
of the spline Galerkin model at a separable gradient, evaluated on the factors with all six
products of one-dimensional quadratures per term of the gradient, without ``f``. The gradient of
the energy of the spline model is ``M_x \hat H M_v`` with ``\hat H = \phi \otimes 1 + 1 \otimes
c_k`` in coefficients, ``1`` the coefficient vector of ones of either basis and ``c_k`` the
``L^2`` projection of ``v^2/2``; the projections take the mass matrices,
``P_V b = V V^\mathsf{T} M_v b`` and ``P_X a = X X^\mathsf{T} M_x a``. The averaged form is
totally antisymmetric, so each substep keeps the energy of the spline model and the ``L^2`` norm
``\mathrm{tr}(F^\mathsf{T} M_x F M_v)`` up to the tolerance of its solve, and `projected = false`
is again the control.

The solve error of a substep enters the energy weighted by the gradient, whose kinetic part
reaches ``v_\mathrm{max}^2 / 2``, so the drift grows with the tolerance and with the velocity
domain, and not with ``1/\tau``. A step checks that a built-in workspace matches `Y.space` in
kind, element type, and grid or spline space before any substep or write, and refuses a mismatch
with an `ArgumentError`:

```@example lowrank
using SimpleSplines: BSplineBasis, PeriodicBSplineBasis, UniformMesh, Free, (..)

sspace = SplineFactorSpace(PeriodicBSplineBasis(UniformMesh(8, 0.0 .. 4π), 3),
    BSplineBasis(UniformMesh(29, -10.0 .. 10.0), 3, Free()))
snx, snv = size(sspace)
sv = range(-1, 1; length = snv)
SF₀ = [exp(-8 * u^2) * (1 + 0.3 * cos(2π * i / snx) + 0.2 * u * sin(2π * i / snx))
       for i in 1:snx, u in sv]
sw = VlasovMethods.SplineLowRankFields1D1V(sspace)
SY = LowRankDistribution(sspace, SF₀, 3)
sf₀ = SY.X * SY.S * SY.V'
for n in 0:9
    lowrank_step!(SY, ProjectorSplitting(:lie; substeps = ImplicitMidpointSubsteps()), sw,
        0.05n, 0.05)
end
sf = SY.X * SY.S * SY.V'
l2norm(F) = sum(F .* (sspace.Mx * F * sspace.Mv))
(moved = sqrt(l2norm(sf - sf₀) / l2norm(sf₀)),
 l2 = abs(l2norm(sf) - l2norm(sf₀)) / l2norm(sf₀))
```

## The low-rank parity splitting

On a velocity grid symmetric about 0, [`LowRankParityDistribution`](@ref) holds the state
``f = 1 \otimes f_0 + f^+ + f^-`` of the parity splitting [`ParitySplitting`](@ref) in low-rank
form: the even background ``f_0`` over ``v``, and two `LowRankDistribution`s, the even part
``f^+`` with the fixed modes ``\{1, v^2\}`` and the odd part ``f^-`` with the fixed mode ``v``.
Every column of the two velocity bases has its parity bit for bit. The energy
``H = h_x h_v \sum f v^2/2 + (h_x/2) \rho^\mathsf{T} G \rho`` depends on ``f^+`` alone, and the
momentum on ``f^-`` alone.

[`LowRankParitySplitting`](@ref)`(rank; tol, minrank, truncation, weight_sigma, stage2_solver, solver_tol, max_iterations)`
is its method, with the ranks, the relative tolerances and the least ranks of ``f^+`` and ``f^-``,
the truncation mode `truncation` (`:unweighted` by default, or `:weighted` with Gaussian weight
width `weight_sigma = 2` for weighted macro-micro truncation),
plus the Stage-2 midpoint solver options `stage2_solver` (`:fixedpoint` by default, or `:gmres`),
`solver_tol` (default `nothing`, resolving to `4096 * eps(T)` for `:fixedpoint` and `64 * eps(T)`
for `:gmres` in the state's element type `T`), and `max_iterations` (default `10`). A step of
[`lowrank_step!`](@ref) is a half step of ``f^-``, which adds the exact low-rank increment of its
constant right-hand side, a step of ``f^+`` with ``f^-`` frozen, an augmented BUG step whose
S-step runs on the closed spatial space ``[\hat{X}, 1, G \hat{X}]``, and a second half step of
``f^-``. Its substeps are implicit midpoint steps, and its truncations keep the fixed modes'
moments exactly, so the step keeps ``H`` and the mass to round-off, by its formulation, and keeps
`nfixed`. In the example, `energy_drift` is the relative change of the physical energy ``H``, and
`discarded` combines the norms that the truncations of the two parts drop in the last step, an
upper bound of the ``L^2`` norm of the loss, because ``f^-`` is truncated twice:

```@example lowrank
Y = LowRankParityDistribution(dist, (6, 6))
field = VlasovMethods.LowRankFields1D1V(Y.plus.space, model.work)
method = LowRankParitySplitting((6, 6))
H₀ = invariants(field, Y).energy
for n in 0:9
    lowrank_step!(Y, method, field, 0.05n, 0.05)
end
(; energy, discarded) = invariants(field, Y)
(ranks = (size(Y.plus.S, 1), size(Y.minus.S, 1)), nfixed = (Y.plus.nfixed, Y.minus.nfixed),
 energy_drift = abs(energy - H₀) / H₀, discarded = discarded)
```

## The low-rank parity splitting on a spline state

On the clamped B-spline basis of a uniform mesh of a symmetric velocity interval ``[-V, V]``, the
reversal of the velocity coefficients is the reflection ``v \mapsto -v``, so the parity form
holds for the coefficients of a [`TensorSplineDistribution`](@ref).
`LowRankParityDistribution(dist, (r⁺, r⁻); background)` factorises them on the
[`SplineFactorSpace`](@ref) of `dist`, with the ``L^2`` projections of ``\{1, v^2\}`` and ``v``
as the fixed modes and bases that are orthonormal in the mass matrix ``M_v`` and even or odd bit
for bit. [`LowRankParitySplitting`](@ref) steps it with the workspace
`VlasovMethods.SplineLowRankFields1D1V(space)`: the substeps are those of the grid, with the
``L^2`` inner products of the space in place of the weights of the grid and the factored fields
of the spline Galerkin model in place of the bracket of the grid.

Two properties of the grid do not carry over. The fixed-point midpoint of each ``f^+`` substep
takes more than two iterations where ``f^-`` is not small at ``\pm V`` and can fail to contract on
stiff steps: on the clamped basis the density rate depends on the potential through the values of
``f^-`` there. Setting `stage2_solver = :gmres` solves the three affine Stage-2 substeps (`K`, `L`
and `S`) with GeometricSolvers' `Newton` and matrix-free `GMRES` (`maxiter = 100`, `restart = 30`,
`FixedForcing(1e-3)`) using exact potential-only Jacobian–vector products without forming an
``n_x \times n_v`` array. And the mass is not kept: where
``f`` does not vanish at ``\pm V``, the averaged bracket of the spline model moves it by the
boundary flux there, and the fixed mode ``v`` of ``f^-`` does not vanish at ``\pm V``. The
splitting adds the ``f^-`` increment explicitly, so a step is stable only while ``\tau`` times the
spectral radius of the field stays below about 1.6. Linearised at the state
``(1 + 0.2 \cos(x/2)) M(v) (1 + 0.3 v)``, with ``M`` the Maxwellian, the radius is 523 on the
cubic splines of 16 × 29 cells of ``[0, 4\pi) \times [-7.5, 7.5]``.

## Coupled implicit-midpoint low-rank parity method

[`LowRankParityMidpoint`](@ref)`(rank; tol, minrank, truncation, weight_sigma, solver_tol, kl_solver_tol, max_iterations)`
replaces the Strang splitting between ``f^+`` and ``f^-`` with a coupled implicit-midpoint
augmented-BUG step on both [`LowRankFields1D1V`](@ref) (`PeriodicVelocityClosure`) and
`SplineLowRankFields1D1V` (`UnshiftedKineticEnergy` and `ShiftedKineticEnergy`). It eliminates
the explicit ``f^-`` CFL limit, solves the coupled K-, L- and S-substeps by Schur elimination of
the odd part with cached-linearization Newton–GMRES, and defaults to `truncation = :weighted`
(`weight_sigma = 2`) so truncated velocity modes decay toward the velocity boundary while keeping
the exact moments ``\rho``, ``\kappa``, ``J`` and exact quadratic energy (``H`` or ``\tilde{H}``)
together with the ``L^2`` norm on the S-step. The truncation after the S-step does not keep the
``L^2`` norm and can increase it, and a step does not keep the momentum.

```julia
method = LowRankParityMidpoint((12, 12); truncation = :weighted, weight_sigma = 2.0)
lowrank_step!(Y, method, field, 0.0, 0.05)
```

## Coadjoint-orbit low-rank representation

The coadjoint-orbit formulation of 1D1V Vlasov–Poisson represents a positive phase-space density
operator on a rank-``r`` coadjoint orbit of ``\mathrm{U}(N)`` as

```math
\rho = U \Lambda U^\dagger , \qquad \Lambda = \operatorname{diag}(\Lambda_1, \dots, \Lambda_r) \ge 0 ,
```

with ``U^\dagger U = I_r`` on a [`CoadjointFourierBasis`](@ref) and ``U^\dagger M U = I_r`` on a
uniform periodic [`CoadjointSplineBasis`](@ref). The helper [`coadjoint_hbar`](@ref)`(L, V_eff, r)`
sets the decoupled semiclassical parameter ``\hbar(r) = L V_{\mathrm{eff}} / (\pi r)``.

[`CoadjointOrbitDistribution`](@ref) constructs a state either directly from factors `(basis, U, Λ)`
or from a phase-space function `f0(x, v)` via positive square-root factorisation with optional
rank truncation (`rmax`, `rtol`) and mass rescaling (`rescale_mass = true`). Exact operator
invariants—mass, momentum, kinetic energy, electrostatic potential energy, total energy, and the
purity Casimir ``\operatorname{Tr}(\rho^2) / (4\pi\hbar)``—are evaluated by
[`coadjoint_invariants`](@ref). Its first six fields, `mass`, `momentum`, `energy`,
`evolved_energy`, `l2` and `minimum`, have the names of [`invariants`](@ref) for the full-order
models. `energy` is the physical energy and equals `evolved_energy`, `l2` is the ``L^2`` norm of the
Wigner function, and `minimum` is its least value on the ``N \times N`` lattice of the basis, which
is negative for many states and takes ``O(N^3)`` time.

Every coadjoint state, here and in the sections below, has a field `losses` with the shares of `f0`
that its constructor dropped, whether or not it rescaled the mass:

  - `rank`: the share of the trace in the modes that the constructor cut, through `rmax` or `rtol`;
  - `clipped`: the share of the negative part of `f0` on the lattice, which the square root sets to
    zero (constructors that take separate factors clip each factor independently, joining per-factor
    shares ``l`` as ``1 - \prod (1 - l)`` on separable paths);
  - `outside`: the share of `f0` beyond the velocity lattice, sampled over one more period of the
    lattice on each side, so `f0` is called at velocities up to three times the edge of the lattice.

The constructor logs one warning unless `rank ≤ 5e-3`, `clipped ≤ 5e-3` and `outside ≤ 1e-3`. A
larger `rmax` lowers `rank`, and a larger ``\hbar`` or more modes widen the lattice and lower
`outside`. No warning does not show that the rank and the lattice are large enough: a run can need a
`rank` of `1e-4` to `1e-3`, strong Landau damping already suffers at `outside = 6.5e-5`, `outside`
is a lower bound, and no step updates `losses`. A copy of a state from its factors takes
`losses = d.losses`.

Two phase-space readouts map the operator factors to arbitrary `(x_eval, v_eval)` grids:
[`wigner_distribution`](@ref) evaluates the discrete Wigner function (also backing `d(x, v)` via
`evaluate`) with exact ``2N`` split-Nyquist upsampling on Fourier bases and exact periodic
B-spline evaluation on spline bases, while [`husimi_distribution`](@ref) evaluates the strictly
non-negative unwrapped periodic Gabor coherent-state transform with shortest periodic
displacements in both the Gaussian envelope and plane-wave phase so arbitrary off-lattice velocity
grids incur no boundary phase jump.

```julia
hbar = coadjoint_hbar(4π, 6.0, 16)
basis = CoadjointFourierBasis((0.0, 4π), 64; hbar)
f0(x, v) = (1 + 0.1 * cos(0.5 * x)) * exp(-v^2 / 2) / sqrt(2π)
d = CoadjointOrbitDistribution(basis, f0)
invs = coadjoint_invariants(d)
W = wigner_distribution(d, basis.x, basis.v)
H = husimi_distribution(d, basis.x, basis.v)
d.losses # (rank, clipped, outside)
```

### Coadjoint-orbit split-step time integration

[`CoadjointSplitting`](@ref)`(; order = 2, tol = nothing, max_iterations = 20)` evolves a
[`CoadjointOrbitDistribution`](@ref) without any velocity-space CFL restriction via exact
Lie–Poisson unitary / ``M``-unitary split-step flows. The splitting itself is unstable for a ``\tau``
of the order of the inverse plasma frequency:

  - On [`CoadjointFourierBasis`](@ref), `order = 2` applies symmetric Strang splitting
    ``V(\tau/2) \circ T(\tau) \circ V(\tau/2)`` with exact pointwise potential phase kicks and
    exact FFT kinetic drift, while `order = 4` composes three Strang substeps with Yoshida weights
    ``w_1 = (2 - 2^{1/3})^{-1}`` and ``w_0 = -2^{1/3} w_1``.
  - On [`CoadjointSplineBasis`](@ref), `order = 2` composes an exact-``M``-unitary midpoint
    Padé-[2/2] potential substep (Picard-iterated on the midpoint potential
    ``\bar{\phi} = (\phi_n + \phi_{\mathrm{next}})/2``) with an exact circulant FFT kinetic
    exponential ``T_{\exp}(\tau)``, while `order = 4` applies the symmetric Yoshida triple jump
    to that Strang substep. When `tol === nothing`, each step resolves `tol = 64 * eps(T)` in
    `T = eltype(d)`.

Preallocate scratch buffers, FFTW plans, and spline sparse potential tables once with
[`CoadjointWorkspace`](@ref)`(d)` and advance in place with
[`coadjoint_step!`](@ref)`(d, method, workspace, τ)`. For multi-step trajectories written to
HDF5 (`t`, `Lambda`, `U_real`, `U_imag`, and file attributes `hbar` and `status`), wrap the
distribution in [`CoadjointIntegrator`](@ref)`(d, method, tspan, tstep)` and call [`run!`](@ref):

```julia
method = CoadjointSplitting(4)
ws = CoadjointWorkspace(d)
coadjoint_step!(d, method, ws, 0.1)

int = CoadjointIntegrator(d, method, (0.0, 1.0), 0.1)
run!(int, "coadjoint_run.h5")
```

### Reflecting-wall Dirichlet sine basis

On a bounded domain ``(a, b)`` with reflecting walls, [`CoadjointSineBasis`](@ref)`((a, b), K; hbar)`
replaces the periodic bases by the ``K`` Dirichlet sine orbitals
``\phi_m(x) = \sqrt{2/L} \sin(m\pi(x - a)/L)``, ``L = b - a``. The orbitals `U` hold the scaled
grid values ``\sqrt{h_x}\,\psi(x_j)`` on the interior DST-I nodes ``x_j = a + j L/(K + 1)``, so
``U^\dagger U = I_r``, and the density vanishes at both walls. The kinetic operator is diagonal
in the sine modes, with eigenvalues ``\tfrac{\hbar^2}{2}(m\pi/L)^2``, and the potential solves
``-\partial_x^2 \phi = n - \bar{n}`` with ``\phi(a) = \phi(b) = 0`` and the uniform background
``\bar{n} = \mathrm{mass}/L``; both use FFTW's orthonormal DST-I. A state on this basis is
built from factors, and [`coadjoint_invariants`](@ref), [`CoadjointWorkspace`](@ref) and
[`coadjoint_step!`](@ref) with `CoadjointSplitting(2)` or `CoadjointSplitting(4)` apply to it. The
basis has no readout of ``f``, so its invariants have no field `minimum`:

```julia
K = 32
basis = CoadjointSineBasis((0.0, 1.0), K; hbar = 0.1)
S = [sqrt(2 / (K + 1)) * sinpi(m * j / (K + 1)) for j in 1:K, m in 1:K]
d = CoadjointOrbitDistribution(basis, ComplexF64.(S[:, 1:2]), [0.6, 0.4])
ws = CoadjointWorkspace(d)
coadjoint_step!(d, CoadjointSplitting(4), ws, 0.05)
invs = coadjoint_invariants(d)
```

### Kraus Lindblad collisions on the coadjoint orbit

[`CoadjointLindbladCollision`](@ref)`(basis; ν, T_eq, rmax = length(basis), rtol = 0)` adds a
linear quantum Fokker–Planck collision operator to a state on a [`CoadjointFourierBasis`](@ref).
The collision rate `ν` is that of the operator
``\nu\, \partial_v (v f + T_{\mathrm{eq}}\, \partial_v f)``: the mean momentum relaxes at ``\nu`` and
the kinetic energy above equilibrium at ``2 \nu``, for every ``\hbar``. To leading order the lattice
spacing ``h_v = 2 \pi \hbar / L`` lowers the two rates by the relative amounts
``h_v^2 / (6 T_{\mathrm{eq}})`` and ``h_v^2 / (4 T_{\mathrm{eq}})``, and a time step with ``m``
substeps raises them by ``\nu \Delta t / (2m)`` and ``\nu \Delta t / m``.

Two jump operators join neighbouring lattice momenta. With
``x = (E_{n+1} - E_n) / T_{\mathrm{eq}}`` and ``B(x) = x / (e^x - 1)``, the jumps
``v_n \to v_{n+1}`` and back have the rates ``B(x)`` and ``B(-x)``, in units of
``\nu T_{\mathrm{eq}} / h_v^2``. They obey detailed balance, so the Lindblad generator vanishes on the
discrete Gibbs state ``e^{-H_{\mathrm{kin}} / T_{\mathrm{eq}}}``.
[`coadjoint_collision_step!`](@ref)`(d, coll, dt, ws)` applies a trace-preserving Kraus channel in
``m = \max(1, \lceil 2 h \max g \rceil)`` substeps of length ``h_s = h / m``, with
``h = \nu\, \Delta t\, T_{\mathrm{eq}} / h_v^2`` and the diagonal ``g`` of
``\sum_{j=1}^{2} L_j^\dagger L_j``:

```math
K_0 = \Bigl(I - h_s \sum_{j=1}^{2} L_j^\dagger L_j\Bigr)^{1/2} , \qquad
K_j = \sqrt{h_s}\, L_j \quad (j = 1, 2) , \qquad
\sum_{\ell=0}^{2} K_\ell^\dagger K_\ell = I ,
```

and re-diagonalises ``\rho' = \sum_{\ell=0}^{2} K_\ell \rho K_\ell^\dagger`` to rank `rmax` in each
substep. The Gibbs state is a fixed point of the step for every `dt`. The step has order one in `dt`
while one substep is enough, and at larger steps its error stays below a bound of order
``h_v^2 / T_{\mathrm{eq}}``. At a fixed ``\nu \Delta t`` the number of substeps grows as
``\hbar^{-2}``, and a step that needs more than 100 000 substeps throws an `ArgumentError`.

The step keeps

  - the mass, to round-off, and the non-negative weights;
  - the spatial density up to ``O(\hbar^2)``: the density mode ``k`` decays at the rate
    ``\nu \hbar^2 k^2 / (16 T_{\mathrm{eq}})`` as long as the state does not reach the edge of the
    momentum lattice, where the density is lost faster.

It keeps neither the momentum nor the energy, which relax to the equilibrium at rest. An
explicit-Euler Lindblad update ``\rho + \Delta t\, \mathcal{D}(\rho)`` also conserves the mass,
because ``\mathcal{D}`` is trace-free, but its eigenvalues turn negative for a large `dt`.

The rank cap `rmax` must hold the Maxwellian at `T_eq`, because each substep cuts the state to
`rmax` orbitals and the step restores the mass only. With 64 modes on ``L = 4\pi``,
``\hbar = 0.375`` and ``T_{\mathrm{eq}} = 1``, over ``\nu t = 0.2`` from a Maxwellian with drift 1 and a
density mode of 10 %, the cap 40 gives the momentum rate 0.991 ``\nu`` and changes the density mode
by 1.0e-4. The cap 16 gives 0.565 ``\nu`` and changes the density mode by 19 %.
`scripts/coadjoint_collision_rates.jl` measures these rates and those at other ``\hbar``.

At a fixed rank cap `rmax`, the operator and its workspace hold ``O(N)`` numbers for ``N`` modes,
and a step with one substep costs ``O(N \log N)`` operations once the input rank ``r`` is also
bounded (including every step after recompression to `rmax`); an input above `rmax` takes
``O(N r \log N + N r^2)`` work and ``O(N r)`` temporary storage. Each further substep costs
``O(N)`` operations at a fixed `rmax`. At the default `rmax = length(basis)` a substep costs
``O(N^3)`` operations and the workspace holds ``O(N^2)`` numbers.
[`coadjoint_step!`](@ref)`(d, method, coll, ws, τ)` combines two collision half steps with the
collisionless step in a Strang splitting, which has the order one of the collision step:

```julia
coll = CoadjointLindbladCollision(basis; ν = 0.1, T_eq = 1.0)
ws = CoadjointCollisionWorkspace(coll)
coadjoint_collision_step!(d, coll, 0.1, ws)
coadjoint_step!(d, CoadjointSplitting(), coll, ws, 0.1)
```

### 1D2V coadjoint-orbit Vlasov–Maxwell state, fields, and invariants

For 1D2V Coulomb-gauge Vlasov–Maxwell, canonical transverse momentum ``p_2 = v_2 + q A_2(x, t)`` is
an exact single-particle invariant. Discretising ``p_2`` on ``N_{p_2}`` midpoint quadrature nodes
produces a block-diagonal density operator
``\rho = \bigoplus_{\ell=1}^{N_{p_2}} U_\ell \Lambda_\ell U_\ell^\dagger`` coupled to the uniform
longitudinal pair ``(\bar{A}_1, \bar{E}_1)`` and transverse fields ``(A_2, E_2)`` with
``B_3 = \partial_x A_2`` and ``-\partial_x^2 \phi = q(n - \bar{n})``.

[`CoadjointMaxwellState`](@ref) builds this state either directly from factors and fields or from a
kinetic initial condition `f0(x, v1, v2)`, which takes the kinetic velocity: the exact shifts
``v_1 = p_1 - q \bar{A}_1`` and ``v_2 = p_{2,\ell} - q A_2(x)`` apply during positive square-root
factorisation on either a [`CoadjointFourierBasis`](@ref) or a
[`CoadjointSplineBasis`](@ref), sampling `f0` on the shifted window
``[\min(\mathrm{basis.v}) - q \bar{A}_1, \max(\mathrm{basis.v}) - q \bar{A}_1]`` (mass outside this
window is dropped). [`coadjoint_maxwell_fields`](@ref)
evaluates `(; n, ϕ, E1, E2, B3, J2)` and [`coadjoint_maxwell_invariants`](@ref) evaluates the exact
operator mass, longitudinal and transverse kinetic energies, electromagnetic field energies, total
energy, purity Casimir
``\sum_\ell \operatorname{Tr}((G_{\mathrm{ov},\ell}\operatorname{diag}(\Lambda_\ell))^2) / (4\pi\hbar w_\ell)``,
longitudinal and canonical/physical transverse momenta, and maximum slice orthonormality error.

```julia
hbar = coadjoint_hbar(4π, 5.0, 12)
basis = CoadjointFourierBasis((0.0, 4π), 32; hbar)
f0(x, v1, v2) = exp(-(v1^2 + v2^2) / 2) / (2π)
st = CoadjointMaxwellState(basis, f0, (-6.0, 6.0), 24, x -> 0.1 * sin(0.5 * x), x -> 0.0)
fields = coadjoint_maxwell_fields(st)
invs = coadjoint_maxwell_invariants(st)
```

### 1D2V coadjoint-orbit Vlasov–Maxwell split-step time integration

[`CoadjointMaxwellSplitting`](@ref)`(; order = 2, diamagnetic = true, tol = nothing, max_iterations = 20)`
advances a [`CoadjointMaxwellState`](@ref) via the three-piece exact Lie–Poisson Hamiltonian
splitting ``\mathcal{H} = \mathcal{H}_{T_1}^{\mathrm{dia}} + \mathcal{H}_V^{\mathrm{dia}} +
\mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}}``:

  - With `diamagnetic = true` (default), the Casimir diamagnetic terms
    ``\frac{L}{2}\omega_p^2 \bar{A}_1^2`` and ``\frac{1}{2}\omega_p^2 \|A_2\|^2``
    (``\omega_p^2 = q^2 \sum \Lambda / L``, recomputed dynamically from `st.Λ` on each step) are
    grouped into ``\mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}}`` and integrated exactly by
    trigonometric rotation. This removes the light-speed CFL limit of the free waves and the
    plasma-frequency step limit of the spatially uniform (``k = 0``) plasma oscillation.
  - With `diamagnetic = true` and ``\omega_p \ne 0``, the non-uniform plasma response is
    integrated implicitly: between the two halves of ``\Phi_{\mathrm{EM}}``, one plasma substep
    applies the Cayley transform of the kinetic and potential Hamiltonian at frozen ``\bar A_1``
    and ``A_2``, with the potential of the mean of the old and new density. A Picard iteration
    with a per-mode linear-response preconditioner and Anderson acceleration solves for that
    potential, and `tol` and `max_iterations` bound it on both bases. The exact transform is
    unitary in the metric of the basis; the computed one is unitary up to the error of its Krylov
    solves. Each solve of ``S \hat{u} = b`` ends at a residual ≤ `16 eps(T)` ``\|b\|``,
    independent of `tol`, so the relative error of ``\hat{u}`` is of the order of `16 eps(T)`
    ``\|b\| / \|\hat{u}\|``. While that ratio is of order one, the step keeps the orthonormality
    and the purity Casimir to rounding at every `tol`. The ratio grows with the step and with the
    potentials, and the loss of orthonormality then exceeds rounding: at
    ``\omega_p \Delta t = 5.16`` on a perturbed state it reaches ``10^4`` after 15 steps, with a
    loss of up to 1747 `eps(T)` in `Float32` (K321 of `KNOWN_ISSUES.md`). Each slice's reference
    energy is applied as an exact phase, and the
    kinetic Cayley argument is ``\tan(\theta/2)`` up to ``|\theta| = \pi/2`` and grows linearly
    beyond, which keeps it monotone in ``\theta``. With ``L = 4\pi``, ``\omega_p = 2`` and
    ``N = 16`` (the fixture of the tests), a perturbation of amplitude ``10^{-10}`` in ``A_2``
    or in the orbital stays below ``10^{-6}`` over 500 steps up to ``\omega_p \Delta t = 3.5`` on
    both bases and both orders. That plasma has the one slice ``p_2 = 0``, so its waves do not
    couple to the density: the longitudinal plasma response sets no stability step limit up to
    that step. The Picard iteration converges only up to a step that depends on the state;
    beyond it, the step throws `ErrorException` and rolls back the state (K222 of
    `KNOWN_ISSUES.md`). Each Picard iterate solves the Cayley system of each orbital column
    matrix-free, by the GMRES of GeometricSolvers with restart ``\min(N, 64)``, right-preconditioned
    by the kinetic diagonal of the system, on an operator that applies the potential through the
    1D FFT plans, so the workspace grows as ``O(N R)`` and holds no ``N \times N`` matrix. Each
    solve has a budget of 600 Arnoldi products. Above ``N = 64`` the GMRES restarts, can stall
    where a dense solve would succeed, and the step then also throws `ErrorException` and rolls
    back (K219 of `KNOWN_ISSUES.md`).
    `scripts/maxwell_matrix_free_benchmark.jl` measures the memory and the time of a step.
  - The transverse waves keep a stability step limit with `diamagnetic = true`, because
    ``\Phi_{\mathrm{EM}}`` and the plasma substep are split. On [`CoadjointFourierBasis`](@ref),
    ``\Phi_{\mathrm{EM}}`` turns the mode ``k`` by ``\theta_k = \Delta t \sqrt{k^2 + \omega_p^2}``;
    on [`CoadjointSplineBasis`](@ref), it uses the discrete spline dispersion frequency
    ``\omega_{\mathrm{em}, m} = \sqrt{K_{\mathrm{eig}, m} / M_{\mathrm{eig}, m}}`` in place of
    ``|k|``, which exceeds ``|k|`` near the grid limit (for degree-1 splines, up to
    ``\sqrt{12} / h_x`` rather than ``\pi / h_x``). The plasma substep turns the density response
    of an occupied orbital mode by a Cayley phase ``\varphi_k < \pi``. The slices with
    ``p_2 \ne 0`` couple them through the current ``q \sum p_2 \, \delta n``, and near
    ``\theta_k + \varphi_k = 2\pi`` the wave grows without bound, also about a stable uniform
    plasma. Each ``k`` has bands of unstable steps. On the 64-mode [`CoadjointFourierBasis`](@ref)
    for ``L = 4\pi``, `hbar = coadjoint_hbar(L, 4, 4)`, ``\omega_p = 1.32``, thermal velocities
    0.9 and 1.1 and `order = 2`, scanning ``k = 1, \dots, 31`` on the phase grid
    ``\theta_k / \pi = 0.01 : 0.0005 : 2.0`` gives the following first sampled crossings of
    spectral radius ``> 1.001`` (growth in ``(1, 1.001]`` is not counted; modes ``18, \dots, 31``
    stay ``\le 1.001`` over ``\theta_k \le 2\pi``) and peak growth per step in that band:

    | mode number ``k L / 2\pi`` | first sampled ``\omega_p \Delta t`` (``r > 1.001``) | ``\theta_k / \pi`` there | largest growth per step |
    |:--|:--|:--|:--|
    | 1 | 3.61 | 1.23 | 2.18 |
    | 2 | 2.72 | 1.08 | 1.24 |
    | 3 | 2.19 | 1.05 | 1.09 |
    | 4 | 1.80 | 1.04 | 1.04 |
    | 8 | 1.01 | 1.02 | 1.007 |

    Across all ``k = 1, \dots, 31`` on that 64-mode Fourier basis, no mode exceeded
    ``1 + 4 \cdot 10^{-9}`` where ``\theta_k \le \pi``, so
    ``\Delta t \sqrt{k_{\max}^2 + \omega_p^2} \le \pi`` over all modes of the Fourier basis avoids
    these bands. This bound is measured on [`CoadjointFourierBasis`](@ref), not proved, and the
    band scan covers only the Fourier basis; on [`CoadjointSplineBasis`](@ref) the high-mode phase
    is ``\Delta t \sqrt{\omega_{\mathrm{em}, m}^2 + \omega_p^2}`` rather than
    ``\Delta t \sqrt{k^2 + \omega_p^2}``, and seed runs show the same low-mode growth. At
    `order = 4` a seed on the same plasma grows by 1.04 per step at ``\omega_p \Delta t = 2.25``
    and by 1.12 at 2.5 on both bases; no bound was determined for that order.

    The energy of a perturbed state of that plasma stays within 12 % over 30 steps at
    ``\omega_p \Delta t = 2.58`` (in a stable gap between the ``k = 3`` and ``k = 2`` bands) and
    grows by a factor of ``7 \cdot 10^4`` in 15 steps at 5.16 (K322 of `KNOWN_ISSUES.md`).
    `scripts/coadjoint_maxwell_resonance.jl` computes the Fourier bands from the closed-form
    linear map of a mode and measures the growth in the step itself on both bases.
  - The implicit plasma substep trades the longitudinal plasma *stability* limit for a kinetic
    *accuracy* condition. The Cayley argument reproduces the exact kinetic phase of an occupied
    Fourier mode only while ``|\tau_{\mathrm{sub}}| (\lambda_m - \lambda_{\min}) \le \pi/2``, with
    ``\lambda_m = (v_m - q \bar{A}_1)^2 / (2\hbar)`` at the frozen ``\bar{A}_1`` of that substep
    and ``v_m = \hbar k_m`` on [`CoadjointFourierBasis`](@ref). A step is exact in its kinetic
    phase when ``|\Delta t| \, w \, (\lambda_{\max} - \lambda_{\min}) \le \pi/2`` holds at each
    of its plasma substeps, with ``\lambda_{\max}`` the largest ``\lambda_m`` over the occupied
    modes, ``\lambda_{\min}`` the smallest over all modes, ``w = 1`` for `order = 2` and
    ``w = 2^{1/3}/(2 - 2^{1/3}) \approx 1.70`` for `order = 4`. The half of
    ``\Phi_{\mathrm{EM}}`` before a plasma substep can move ``\bar{A}_1``, so the frequencies at
    the start of the step do not settle the condition. Beyond it an occupied mode gets an
    ``O(1)`` phase error, and the step can err far more than `diamagnetic = false`, also at small
    ``\omega_p \Delta t`` (K223 of `KNOWN_ISSUES.md`). At ``\omega_p = 0`` the step takes the
    exact explicit split, so the result jumps as ``\omega_p \to 0``. On a smooth perturbed state,
    in the asymptotic range of both, the error of `diamagnetic = true` is about 1.5 times that of
    `diamagnetic = false` at order 2 and 20 times at order 4 on the Fourier basis, and 2.3 and 49
    times on the spline basis; at order 4 the ratio grows at larger steps.
  - A [`CoadjointMaxwellWorkspace`](@ref)`(st; implicit = false)` holds none of the buffers of
    the implicit substep, among them the Arnoldi basis of its Krylov solve, and serves only
    `diamagnetic = false`.
  - With `diamagnetic = false`, or with ``\omega_p = 0``, the plasma substep is the explicit
    split ``\Phi_V(\tau/2) \circ \Phi_{T_1}(\tau) \circ \Phi_V(\tau/2)``, and non-uniform modes
    keep a plasma-frequency step limit.
  - `order = 2` applies the symmetric Strang composition
    ``S_2(\tau) = \Phi_{\mathrm{EM}}(\tau/2) \circ P(\tau) \circ \Phi_{\mathrm{EM}}(\tau/2)``,
    with the plasma substep ``P``; `order = 4` applies the symmetric Yoshida triple jump
    ``S_2(w_1 \tau) \circ S_2(w_0 \tau) \circ S_2(w_1 \tau)``.
  - On [`CoadjointFourierBasis`](@ref), the explicit substeps are exact. On
    [`CoadjointSplineBasis`](@ref), the explicit ``\Phi_V`` uses an exact-``M``-unitary midpoint
    Padé-[2/2] Picard iteration paired with the midpoint trapezoidal transverse current, and
    ``\Phi_{T_1}`` applies the exact circulant FFT kinetic exponential. With a preallocated
    [`CoadjointMaxwellWorkspace`](@ref)`(st)`, a warm step allocates nothing on the Fourier basis,
    and nothing on the spline basis with `diamagnetic = true`.

Advance in place with [`coadjoint_maxwell_step!`](@ref)`(st, method, ws, τ)` or write full HDF5
trajectories (`t`, `Lambda`, `p2_nodes`, `p2_weights`, `U_real`, `U_imag`, `A1_bar`, `E1_bar`,
`A2`, `E2`, and attributes `hbar`, `q`, `status`) with
[`CoadjointMaxwellIntegrator`](@ref)`(st, method, tspan, tstep)` and [`run!`](@ref):

```julia
method = CoadjointMaxwellSplitting(4)
ws = CoadjointMaxwellWorkspace(st)
coadjoint_maxwell_step!(st, method, ws, 0.1)

int = CoadjointMaxwellIntegrator(st, method, (0.0, 1.0), 0.1)
run!(int, "coadjoint_maxwell_run.h5")
```

### 2D2V coadjoint-orbit Vlasov–Poisson

[`CoadjointFourierBasis2D`](@ref) defines a uniform 2D periodic Fourier spectral basis on
``[a_x, b_x) \times [a_y, b_y)`` with even mode counts ``N_x, N_y \ge 2``, velocity lattices
``v_x = \hbar k_x``, ``v_y = \hbar k_y``, 2D periodic Poisson Green multipliers `G_hat` (zero at
the mean and at the x- and y-Nyquist indices),
Nyquist-zeroed first-derivative wavenumbers `kx_d1` and `ky_d1`, and orthogonal Leray
projection matrices `Pxx`, `Pxy`, `Pyy`.

[`CoadjointOrbitDistribution2D`](@ref) represents the exact full-2D rank-``R`` positive
density operator ``\rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger`` with
``N_x \times N_y \times R`` orbitals `U`, weights `Λ ≥ 0`, and particle charge `q` (default
`-one(T)`), constructed directly, by general 2D positive square-root factorisation from
`f0(x, y, vx, vy)`, or by separable ``O(N_x^3 + N_y^3)`` factorisation from `(gx, gy, Fvx, Fvy)`.

[`coadjoint_invariants`](@ref) returns `(; mass, energy_kinetic, energy_potential, energy,
momentum_x, momentum_y, purity_casimir, cubic_casimir, max_orthonormality_error)`
with purity Casimir ``\operatorname{Tr}((G_{\mathrm{ov}}\Lambda)^2)/(8\pi^2\hbar^2)``
and cubic Casimir ``\operatorname{Tr}((G_{\mathrm{ov}}\Lambda)^3)/(48\pi^4\hbar^4)``.
[`coadjoint_step!`](@ref) advances `d` in place using [`CoadjointSplitting`](@ref)
(`order = 2` symmetric Strang ``T(\tau/2) \circ V(\tau) \circ T(\tau/2)`` or `order = 4`
Yoshida triple jump) and a preallocated [`CoadjointWorkspace`](@ref)`(d)` with zero warm
allocations:

```julia
basis = CoadjointFourierBasis2D((0.0, 4π), (0.0, 4π), 16, 16; hbar = 1.0)
f0(x, y, vx, vy) = (1 + 0.1 * cos(0.5 * x + 0.5 * y)) * exp(-(vx^2 + vy^2) / 2) / (2π)
d = CoadjointOrbitDistribution2D(basis, f0; rmax = 144)
ws = CoadjointWorkspace(d)
coadjoint_step!(d, CoadjointSplitting(4), ws, 0.1)
invs = coadjoint_invariants(d)
```

### 2D2V coadjoint-orbit Vlasov–Maxwell

[`CoadjointMaxwellState2D`](@ref) couples a full-2D positive coadjoint-orbit density operator
``\rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger`` over [`CoadjointFourierBasis2D`](@ref)
to the 2D Coulomb-gauge electromagnetic fields ``(A_x, A_y, E_{\perp,x}, E_{\perp,y})``
(``\nabla \cdot A = \nabla \cdot E_\perp = 0``, ``-\Delta \phi = q(n - \bar{n})``,
``E = -\nabla\phi + E_\perp``, ``B_z = \partial_x A_y - \partial_y A_x + B_0`` with the uniform
external field `B0`, zero by default) in `Float32` or
`Float64`. The kinetic constructor applies the orthogonal 2D Leray projection when
`project_coulomb = true` (default) and performs positive square-root factorisation with the exact
canonical velocity shift ``(v_x, v_y) = (p_x - q A_x, p_y - q A_y)``. The projection also removes
the x-Nyquist mode of ``A_x`` and ``E_{\perp,x}`` and the y-Nyquist mode of ``A_y`` and
``E_{\perp,y}``: the Nyquist-zeroed first derivative cannot see these modes, so they would not
couple to the orbitals, and the step, which projects its currents in the same way, keeps them
at zero.

[`coadjoint_maxwell_fields`](@ref) returns `(; n, ϕ, Ex, Ey, Bz, Ax, Ay, Ex_perp, Ey_perp)` as
independent `Matrix{T}` arrays, and [`coadjoint_maxwell_invariants`](@ref) evaluates the exact
Peierls gauge-covariant kinetic energies, electrostatic and transverse electric energies,
Nyquist-consistent magnetic energy ``E_B`` (using full `basis.k2`), total energy,
`purity_casimir` and `cubic_casimir`, and divergence and orthonormality residuals. The Poisson
Green multipliers `G_hat` are zero at every
mode with an x- or y-Nyquist index, where the Nyquist-zeroed first derivative drops one field
component and keeps the other, so a charge mode there has no potential, no
longitudinal field and no share of `energy_E_long`, and `Ex`, `Ey` and `energy_E_long` agree for
every charge. On every other mode, the change of the charge density across a kinetic substep and
the continuity current that the substep deposits satisfy the discrete continuity equation
exactly, up to round-off.
[`coadjoint_maxwell_step!`](@ref) advances `st` in place with
[`CoadjointMaxwellSplitting`](@ref) (`order = 2` Strang or `order = 4` Yoshida,
`diamagnetic ∈ (true, false)`) via the four-piece Peierls–Coulomb exact Hamiltonian splitting
``\mathcal{H} = \mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}} + \mathcal{H}_\phi + \mathcal{H}_x^{\mathrm{dia}} + \mathcal{H}_y^{\mathrm{dia}}``,
recomputing ``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y)`` dynamically on each step and
Leray-projecting the summed substep exact closed-form continuity current ``(\Delta Q_x, \Delta Q_y)``.
The state, the fields,
the invariants and the step evaluate in plain `T` arithmetic without rescaling intermediate
quantities, so a step, state, or basis whose phases, ``\omega_p^2``, Casimirs, FFTs, or density
sums approach `floatmin(T)` or `floatmax(T)` can underflow or overflow:

```julia
st2 = CoadjointMaxwellState2D(basis, f0,
    (x, y) -> 0.05 * cos(0.5 * y), (x, y) -> -0.05 * sin(0.5 * x),
    (x, y) -> 0.0, (x, y) -> 0.0; rmax = 144)
ws2 = CoadjointMaxwellWorkspace(st2)
coadjoint_maxwell_step!(st2, CoadjointMaxwellSplitting(4), ws2, 0.1)
fields2 = coadjoint_maxwell_fields(st2)
invs2 = coadjoint_maxwell_invariants(st2)
```

### 3D3V coadjoint-orbit Vlasov–Poisson

[`CoadjointFourierBasis3D`](@ref) defines a uniform 3D periodic Fourier spectral basis on
``[a_x, b_x) \times [a_y, b_y) \times [a_z, b_z)`` with even mode counts ``N_x, N_y, N_z \ge 2``,
cell volume ``dV = h_x h_y h_z``, velocity lattices ``v_x = \hbar k_x``, ``v_y = \hbar k_y``,
``v_z = \hbar k_z``, 3D periodic Poisson Green multipliers `G_hat` (zero at the mean and at every
mode with a Nyquist index), Nyquist-zeroed first-derivative
wavenumbers `kx_d1`, `ky_d1`, `kz_d1`, and `k2_d1`.

[`CoadjointOrbitDistribution3D`](@ref) represents the exact full-3D rank-``R`` positive
density operator ``\rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger`` with
``N_x \times N_y \times N_z \times R`` orbitals `U`, weights `Λ ≥ 0`, and particle charge `q`
(default `-one(T)`), constructed directly or by separable ``O(N_x^3 + N_y^3 + N_z^3)`` positive
square-root factorisation from `(fx, fy, fz)`.

[`coadjoint_invariants`](@ref) returns `(; mass, energy_kinetic, energy_potential, energy,
momentum_x, momentum_y, momentum_z, purity_casimir, cubic_casimir,
max_orthonormality_error)` with purity Casimir
``\operatorname{Tr}((G_{\mathrm{ov}}\Lambda)^2)/(16\pi^3\hbar^3)`` and cubic Casimir
``\operatorname{Tr}((G_{\mathrm{ov}}\Lambda)^3)/(192\pi^6\hbar^6)``.
[`coadjoint_step!`](@ref) advances `d` in place using [`CoadjointSplitting`](@ref) (`order = 2`
symmetric Strang ``T(\tau/2) \circ V(\tau) \circ T(\tau/2)`` or `order = 4` Yoshida triple jump)
and a preallocated [`CoadjointWorkspace`](@ref)`(d)` with zero warm allocations:

```julia
basis3 = CoadjointFourierBasis3D((0.0, 4π), (0.0, 3π), (0.0, 2.5π), 8, 6, 6; hbar = 2.0)
fx(x, vx) = (1 + 0.2 * cos(0.5 * x)) * exp(-vx^2 / 2) / sqrt(2π)
fy(y, vy) = (1 + 0.15 * sin(2π * y / 3π)) * exp(-vy^2 / 2) / sqrt(2π)
fz(z, vz) = (1 + 0.1 * cos(2π * z / 2.5π)) * exp(-vz^2 / 2) / sqrt(2π)
d3 = CoadjointOrbitDistribution3D(basis3, fx, fy, fz; rmax = 96)
ws3 = CoadjointWorkspace(d3)
coadjoint_step!(d3, CoadjointSplitting(4), ws3, 0.1)
invs3 = coadjoint_invariants(d3)
```

### 3D3V coadjoint-orbit Vlasov–Maxwell

[`CoadjointMaxwellState3D`](@ref) couples a full-3D positive coadjoint-orbit density operator
``\rho = U_{\mathrm{mat}} \Lambda U_{\mathrm{mat}}^\dagger`` over [`CoadjointFourierBasis3D`](@ref)
to the 3D Coulomb-gauge electromagnetic fields
``(A_x, A_y, A_z, E_{\perp,x}, E_{\perp,y}, E_{\perp,z})``
(``\nabla \cdot A = \nabla \cdot E_\perp = 0``, ``-\Delta \phi = q(n - \bar{n})``,
``E = -\nabla\phi + E_\perp``, ``B = \nabla \times A + B_0 \hat{\mathbf{z}}`` with the uniform
external field `B0`, zero by default, and ``\nabla \cdot B = 0``) in `Float32`
or `Float64`. It provides both a copying direct constructor (with optional `project_coulomb = false`)
and a positive-factorisation constructor from `(fx, fy, fz)` and array or callable initial fields
(defaulting to `project_coulomb = true`). The profiles take the kinetic velocity ``v = p - q A``
with the projected ``A``, as `F_perp` and `F_vz` of [`coadjoint_landau_maxwell_state`](@ref) do.
Where each component of ``q A`` is uniform to round-off of the velocity lattice, zero included, the
separable constructor costs ``O(N_x^3 + N_y^3 + N_z^3)``. For any other ``A``, and in
`coadjoint_landau_maxwell_state` for every ``q A`` that is not zero to the same round-off, the factor
is a dense ``N \times N`` complex matrix, ``N = N_x N_y N_z``, and its singular value decomposition
costs ``O(N^3)``: the matrix takes 268 MB on 16³ and 17 GB on 32³ modes in `Float64`. The projection
also removes the x-Nyquist mode of `Ax` and `Ex_perp`, the y-Nyquist mode of `Ay` and `Ey_perp`, and
the z-Nyquist mode of `Az` and `Ez_perp`, which the Nyquist-zeroed first derivative of the Peierls
substeps cannot see; the step applies the same projection to its currents.

[`coadjoint_maxwell_fields`](@ref) returns `(; n, ϕ, Ex_long, Ey_long, Ez_long, Ex, Ey, Ez, Bx, By, Bz, Ax, Ay, Az, Ex_perp, Ey_perp, Ez_perp, Jx, Jy, Jz)`
as independent `Array{T, 3}` fields with exact 3D spectral curl ``B = \nabla \times A + B_0 \hat{\mathbf{z}}`` and
currents `(Jx, Jy, Jz)`. With `B0 == 0` all three are exact Weyl minimal-coupling currents. With
`B0 ≠ 0`, `Jz` stays one, and `Jx` and `Jy` use the kinetic velocity of the magnetic substeps
instead: after the Peierls and Landau gauge transforms, the external and the dynamical shift are
wrapped together into the Brillouin zone. [`coadjoint_maxwell_invariants`](@ref) evaluates the
exact 3D Peierls gauge-covariant kinetic energies `energy_kinetic_x`, `energy_kinetic_y`,
`energy_kinetic_z`, and `energy_kinetic`, electrostatic and transverse electric energies,
Nyquist-consistent magnetic energy ``E_B`` (using full `basis.k2`), total energy,
`purity_casimir` (``16\pi^3\hbar^3``) and `cubic_casimir` (``192\pi^6\hbar^6``), and the
`div_B_error`, `div_A_error`, `div_E_perp_error`, and orthonormality residuals. `div_B_error` is
a structural identity that measures round-off only: ``B`` is the spectral curl of ``A``, so the
residual cannot detect a nonzero ``\nabla \cdot B``. As in
2D, `G_hat` is zero at every mode with a Nyquist index, so a charge mode there has no potential
and no longitudinal field.
[`coadjoint_maxwell_step!`](@ref) advances `st` in place with [`CoadjointMaxwellSplitting`](@ref)
(`order = 2` Strang or `order = 4` Yoshida, `diamagnetic ∈ (true, false)`) via the five-piece
Peierls–Coulomb exact Hamiltonian splitting
``\mathcal{H} = \mathcal{H}_{\mathrm{EM}}^{\mathrm{dia}} + \mathcal{H}_\phi + \mathcal{H}_x^{\mathrm{dia}} + \mathcal{H}_y^{\mathrm{dia}} + \mathcal{H}_z^{\mathrm{dia}}``,
recomputing ``\omega_p^2 = q^2 \sum \Lambda / (L_x L_y L_z)`` dynamically on each step, applying
the exact 3D Leray projection to the discrete continuity currents, and allocating 0 B on warm calls
with a preallocated [`CoadjointMaxwellWorkspace`](@ref). The state, fields, invariants,
and step evaluate in plain `T` arithmetic without rescaling intermediate quantities, so values near
`floatmin(T)` or `floatmax(T)` can underflow or overflow:

```julia
st3 = CoadjointMaxwellState3D(basis3, fx, fy, fz,
    (x, y, z) -> 0.05 * cos(2π * y / 3π),
    (x, y, z) -> -0.05 * sin(0.5 * x),
    (x, y, z) -> 0.04 * cos(0.5 * x + 2π * y / 3π),
    (x, y, z) -> 0.0, (x, y, z) -> 0.0, (x, y, z) -> 0.0; rmax = 96)
ws_vm3 = CoadjointMaxwellWorkspace(st3)
coadjoint_maxwell_step!(st3, CoadjointMaxwellSplitting(4), ws_vm3, 0.1)
fields3 = coadjoint_maxwell_fields(st3)
invs_vm3 = coadjoint_maxwell_invariants(st3)
```
