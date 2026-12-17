```@meta
CurrentModule = VlasovMethods
```

# Collision diagnostics and benchmarks

VlasovMethods provides a unified suite of 1D and 2D collision diagnostics and closed-form
literature benchmarks in `src/collisions/diagnostics.jl`, computing moments, entropy
functionals, positivity metrics, density errors, and relaxation rates in the promoted
floating-point type of its inputs (`Float32` or `Float64`). [`velocity_moments`](@ref) dispatches
across [`ParticleDistribution`](@ref), [`SplineDistribution`](@ref), and raw particle velocity
and weight arrays; [`relative_entropy`](@ref), [`fisher_information`](@ref),
[`positivity_metrics`](@ref), and [`density_errors`](@ref) take a [`SplineDistribution`](@ref).

## Velocity moments and cumulants

[`velocity_moments`](@ref) computes the weighted velocity moments and central cumulants of a 1D
or 2D particle cloud or spline distribution:

  - **1D** (`v::AbstractVector`, `ParticleDistribution{T, XD, 1}`, or
    `SplineDistribution{T, XD, 1}`): returns `(mass, momentum, mean_velocity, energy, temperature,
    M3, M4, kappa3, kappa4)` with bulk momentum ``P = \int v f \, \mathrm{d}v``, mean velocity
    ``u = P / M``, kinetic energy ``E = \tfrac{1}{2} \int v^2 f \, \mathrm{d}v``, temperature
    ``T = M^{-1} \int (v - u)^2 f \, \mathrm{d}v``, central moments
    ``M_k = M^{-1} \int (v - u)^k f \, \mathrm{d}v``, and cumulants ``\kappa_3 = M_3`` and
    ``\kappa_4 = M_4 - 3 T^2``.
  - **2D** (`v::AbstractMatrix`, `ParticleDistribution{T, XD, 2}`, or
    `SplineDistribution{T, XD, 2}`): returns `(mass, P1, P2, momentum, mean_velocity, energy,
    temperature, T11, T22, T12, M4)` with stress-tensor components
    ``T_{ij} = M^{-1} \int c_i c_j f \, \mathrm{d}v`` (``c = v - u``), isotropic temperature
    ``T = \tfrac{1}{2}(T_{11} + T_{22})``, off-diagonal shear ``T_{12}``, and fourth central
    moment ``M_4 = M^{-1} \int |c|^4 f \, \mathrm{d}v``.

## Entropy, Fisher information, and positivity

Every metriplectic collision operator dissipates the discrete H-functional
``S_h = \int f_s \log |f_s| \, \mathrm{d}v`` evaluated by [`CollisionEntropy`](@ref). Around it,
the diagnostic layer provides:

| function | quantity |
|:--|:--|
| [`relative_entropy`](@ref) | Kullback–Leibler divergence ``H(f_s \mid \mathcal{M}) = \int f_s \log(f_s / \mathcal{M}) \, \mathrm{d}v`` against the moment-matched Maxwellian ``\mathcal{M}`` (or a supplied equilibrium callable `eq_func`) |
| [`discrete_h_residual`](@ref) | per-step `increments` ``\Delta S_k = S_{k+1} - S_k``, `max_increase`, and `monotone` flag for an entropy time series |
| [`fisher_information`](@ref) | Fisher information ``I(f_s) = \int \lvert \nabla_v f_s \rvert^2 / \lvert f_s \rvert \, \mathrm{d}v`` on the spline quadrature grid |
| [`positivity_metrics`](@ref) | `min_value` (minimum of ``f_s`` over quadrature nodes) and `negative_mass_fraction` (``\frac{1}{M} \int_\Omega \max(-f_s(v), 0) \, \mathrm{d}v`` with signed total mass ``M = \int_\Omega f_s(v) \, \mathrm{d}v``) |
| [`density_errors`](@ref) | quadrature ``L^1``, ``L^2``, and node-wise ``L^\infty`` errors `(L1, L2, Linf)` of a `SplineDistribution` against a reference density callable |
| [`decay_rate`](@ref) | least-squares exponential decay rate of a positive or decaying series ``g(t) \propto e^{-\lambda t}`` |
| [`anisotropy_decay_rate`](@ref) | least-squares decay rate of the 2D temperature gap ``T_{11}(t) - T_{22}(t)`` |
| [`commensurate_bin_edges`](@ref) | 2D histogram bin edges aligned with a deterministic particle lattice on `[-extent, extent]^2` inside `[-domain, domain]^2` |
| [`weighted_histogram_2d`](@ref) | density-normalised 2D weighted particle histogram |

## Literature benchmarks and exact solutions

### 1D Ornstein–Uhlenbeck / Mehler kernel and `SkewedBimodal`

For any 1D Gaussian mixture ``f_0(v) = \sum_k \alpha_k \mathcal{N}(v; \mu_k, \sigma_k^2)`` with
conserved mixture mean ``u`` and variance ``\theta``, the conservative Lenard–Bernstein /
Dougherty equation ``\partial_t f = \nu \partial_v [\theta \partial_v f + (v - u) f]`` admits
the exact Mehler-kernel solution evaluated by [`mehler_density`](@ref):

```math
f(v, t) = \sum_k \alpha_k \, \mathcal{N}\!\bigl(v;\, \mu_k(t),\, \sigma_k^2(t)\bigr) , \qquad
\mu_k(t) = u + e^{-\nu t}(\mu_k - u) , \qquad
\sigma_k^2(t) = \theta + e^{-2\nu t}(\sigma_k^2 - \theta) .
```

Central cumulants of order ``m \ge 3`` decay exponentially as
``\kappa_m(t) = \kappa_m(0) e^{-m \nu_\mathrm{eff} t}``, with ``\nu_\mathrm{eff} = \nu`` for
[`DoughertyBracket`](@ref) and ``\nu_\mathrm{eff} = \nu n_0 / \theta_0`` for
[`JeyakumarBracket`](@ref). [`SkewedBimodal`](@ref) provides the asymmetric two-Gaussian
benchmark (default weights `(0.7, 0.3)`, means `(-0.8, 1.8)`, variances `(0.55, 0.75)`), which has
both non-zero skewness ``\kappa_3`` and non-zero excess kurtosis ``\kappa_4`` and therefore
exercises the ``3 \nu_\mathrm{eff}`` and ``4 \nu_\mathrm{eff}`` cumulant decay rates
simultaneously.

### 2D Maxwell-molecule BKW exact solution

For 2D Maxwell molecules (``\gamma = 0``), the Bobylev–Krook–Wu (BKW) profile
[`BKWDistribution`](@ref) is an exact time-dependent solution of the homogeneous Landau equation.
With ``K(t) = 1 - \tfrac{1}{2} e^{-2(\nu t + t_0)}`` ([`bkw_parameter`](@ref)):

```math
f_{\mathrm{BKW}}(v, t) = \frac{1}{2\pi K} \exp\!\left(-\frac{\lvert v \rvert^2}{2 K}\right)
  \left[ \frac{2K - 1}{K} + \frac{1 - K}{2 K^2} \lvert v \rvert^2 \right] , \qquad
M_4(t) = 8 K(t)\bigl(2 - K(t)\bigr) .
```

The package provides [`bkw_density`](@ref), [`bkw_fourth_moment`](@ref), and [`bkw_entropy`](@ref)
for exact verification of density profiles, fourth moments, and H-functional decay.

### 2D anisotropic bi-Maxwellian (aligned and shifted/rotated)

[`AnisotropicBiMaxwellian`](@ref) accepts principal variances `(σ1², σ2²)` plus optional
bulk drift `mean = (u1, u2)` and rotation `angle = φ`. For 2D Maxwell molecules (``\gamma = 0``)
with unit mass ``n_0 = 1`` and collision frequency ``\nu``, every component of the traceless
pressure tensor decays at the exact rate ``\lambda = 8 \nu n_0``:

```math
\frac{\mathrm{d}}{\mathrm{d}t}(T_{11} - T_{22}) = -8 \nu n_0 (T_{11} - T_{22}) , \qquad
\frac{\mathrm{d}}{\mathrm{d}t} T_{12} = -8 \nu n_0 T_{12} .
```

Shifted and rotated initial conditions verify Galilean and rotational invariance of the discrete
Landau operators through both the diagonal gap ``T_{11} - T_{22}`` and the off-diagonal shear
component ``T_{12}``.

### 2D ring distribution and double Maxwellian

[`RingDistribution`](@ref) initialises the radially symmetric ring density
``f_0(v) \propto \exp\!\bigl(-(|v| - r_0)^2 / (2 \sigma^2)\bigr)`` (isotropic, zero bulk drift,
positive fourth-moment excess), testing radial relaxation without axial preference under both
Coulomb (``\gamma = -3``) and Maxwell-molecule (``\gamma = 0``) kernels.
[`DoubleMaxwellian`](@ref) (1D) and [`DoubleMaxwellian2D`](@ref) (2D) provide two-stream
relaxation benchmarks.

## Example: pure B-spline Mehler verification

```@example diag_mehler
using VlasovMethods

ex = SkewedBimodal()
sdist = SplineDistribution(1, 1, 37, 4, (-5.5, 6.5))
initialize!(sdist, ex)

model = MetriplecticLenardBernstein(sdist, CollisionEntropy(sdist);
    ν = 1.0, bracket = DoughertyBracket())
integrator = CollisionIntegrator(model, 0.02; abstol = 1e-10)

nsteps = 10
t = collect(0:nsteps) .* 0.02
S = zeros(nsteps + 1)
κ3 = zeros(nsteps + 1)
κ4 = zeros(nsteps + 1)
ent = CollisionEntropy(sdist)

m0 = velocity_moments(sdist)
S[1], κ3[1], κ4[1] = ent(), m0.kappa3, m0.kappa4
for k in 1:nsteps
    step!(integrator)
    mk = velocity_moments(sdist)
    S[k + 1], κ3[k + 1], κ4[k + 1] = ent(), mk.kappa3, mk.kappa4
end

err = density_errors(sdist, v -> mehler_density(ex, v, last(t); ν = 1.0))
h_res = discrete_h_residual(S)
(L2_error = err.L2,
 kappa3_rate = decay_rate(t, κ3),
 kappa4_rate = decay_rate(t, κ4),
 relative_entropy = relative_entropy(sdist),
 fisher = fisher_information(sdist),
 min_fs = positivity_metrics(sdist).min_value,
 h_monotone = h_res.monotone)
```

See [Lenard–Bernstein collisions](lenard_bernstein.md), [Landau collisions](landau.md),
[Plotting](plotting.md), and [The collision manuscripts](../scripts/collisions.md) for the
operators, unified figures, and driver commands that use these diagnostics.
