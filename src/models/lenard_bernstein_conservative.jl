# The particles, the spline and the work arrays of a conservative Lenard–Bernstein right-hand
# side in the element type `T` of a state, as `LBCache` holds them. A cache belongs to one task.
struct CLBCache{T, PT <: ParticleDistribution, ST <: SplineDistribution{T}, VT} <: Cache{T}
    pdist::PT
    sdist::ST

    rhs::Vector{T}
    values::VT

    function CLBCache{T}(pdist, sdist) where {T}
        values = _local_buffers(sdist.basis, T)
        new{T, typeof(pdist), typeof(sdist), typeof(values)}(
            pdist, sdist, zeros(T, nbasis(sdist.basis)), values)
    end
end

function CLBCache(pdist::ParticleDistribution{T}, sdist::SplineDistribution{T}) where {T}
    CLBCache{T}(pdist, sdist)
end

@collision_cache CLBCache buffers

@doc raw"""
    ConservativeLenardBernstein(dist, ent; ν = 1.0)

The conservative Lenard–Bernstein collision operator of the PD-LB manuscript on the particles of
`dist`, with the entropy `ent`, a [`CollisionEntropy`](@ref) of a `SplineDistribution`, and the
collision frequency `ν`. The particle velocities move with

```math
\dot{v}_\alpha = - \nu \left( \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} + A_1 + A_2 v_\alpha \right) ,
```

`eq:velocity_ode` of the manuscript, where ``f_s`` is the projection of the particles onto the
spline distribution of `ent`, and the coefficients ``A_1`` and ``A_2`` of
[`compute_coefficients`](@ref) are solved at every evaluation from the conservation of the
momentum and the energy. Every Maxwellian is an equilibrium.

The particle momentum ``\sum_\alpha w_\alpha v_\alpha`` and energy
``\sum_\alpha w_\alpha v_\alpha^2`` are conserved by the right-hand side on any basis. The
moments of ``f_s`` agree with them only where the basis reproduces ``1``, ``v`` and ``v^2``,
which the default `Free()` boundary condition does; the constructor warns once on a basis that
does not.

The right-hand side divides by ``f_s(v_\alpha)``, so it throws a `DomainError` where the
projection is not positive at a particle.

[`GeometricIntegrator`](@ref) steps the model of a distribution of one velocity dimension, with
`ImplicitMidpoint()` by default.
"""
struct ConservativeLenardBernstein{
    XD, VD, DT <: DistributionFunction{<:Any, XD, VD}, ET <: Entropy, T, CT <: CacheDict} <:
       CollisionOperator
    dist::DT    # distribution function
    ent::ET     # entropy 
    ν::T        # collision frequency 

    cache::CT

    function ConservativeLenardBernstein(
            dist::DistributionFunction{<:Any, XD, VD}, ent::Entropy; ν::T = 1.0) where {
            XD, VD, T}
        # `scripts/verify_conservation.jl` measures what this warning is about, and the
        # distinction it draws is worth stating exactly, because the obvious reading is wrong.
        #
        # The particle sums Σ w v̇ and Σ w v v̇ vanish at round-off on *any* basis: A₁ and A₂ are
        # solved from precisely those two constraints, which are algebraic conditions on the
        # particle sums and involve the basis only through f_s'/f_s. Momentum and energy of the
        # *particles* are therefore conserved whatever boundary condition is used.
        #
        # What the span requirement controls is the agreement between the two representations:
        # ∫ vᵏ f_s dv equals Σ_α w_α v_α^k only if vᵏ lies in the span, and the manuscript's
        # sentence at main.tex:226 is about that. Measured on a cubic basis over [-8,8]: the
        # clamped basis reproduces 1, v and v² to 3e-14, a periodic one gets v wrong by 1.2 and
        # v² by 0.12, and a Dirichlet-recombined one gets even the constant wrong by 4e-2. So on
        # a bad basis the diagnostics computed from f_s disagree with the particles', and the
        # H-theorem — which is a statement about f_s — rests on a distribution whose moments are
        # not the ones being conserved.
        m = polynomial_reproduction(ent.dist.basis)
        if m < 2
            @warn """
            ConservativeLenardBernstein built on a basis that reproduces polynomials only up \
            to degree $(m). The particle momentum and energy are still conserved — A₁ and A₂ \
            are solved from those two constraints directly — but the moments of the spline \
            representation f_s no longer agree with the particles': ∫ vᵏ f_s dv = Σ w v^k \
            requires vᵏ in the span. Any diagnostic read off f_s, the entropy included, is \
            therefore measuring a distribution with the wrong moments. Free() gives degree p, \
            Periodic() gives 0 because v is not periodic, Dirichlet() gives -1 because every \
            basis function vanishes at the ends.""" maxlog=1
        end
        cache = CacheDict(CLBCache(dist, ent.dist))
        new{XD, VD, typeof(dist), typeof(ent), T, typeof(cache)}(dist, ent, ν, cache)
    end
end

@doc raw"""
    compute_coefficients(distribution, particle_dist, vp[, values])

The coefficients ``A_1``, ``A_2`` of the conservative Lenard-Bernstein drift, from the
requirement that the operator conserve momentum and energy:

```math
\begin{pmatrix} n_h & n_h u_h \\ n_h u_h & n_h \varepsilon_h \end{pmatrix}
\begin{pmatrix} A_1 \\ A_2 \end{pmatrix}
= - \sum_\alpha w_\alpha \begin{pmatrix} 1 \\ v_\alpha \end{pmatrix}
  \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} ,
\qquad
\begin{aligned}
n_h &= \textstyle\sum_\alpha w_\alpha , \\
n_h u_h &= \textstyle\sum_\alpha w_\alpha v_\alpha , \\
n_h \varepsilon_h &= \textstyle\sum_\alpha w_\alpha v_\alpha^2 ,
\end{aligned}
```

solved by Cramer's rule. This is `eq:coefficient_lin_system` of the Lenard-Bernstein
manuscript.

`values` is the buffer of the point evaluations of ``f_s`` and ``f_s'``: `local_width` entries
of an element type that holds the evaluations, such as the `values` of the model's cache of
the element type of `vp`. With it the call allocates nothing; without it, the call allocates
one. A buffer belongs to one task.

The sums run in the element type of `vp`, or in the wider type of `values` where it is wider,
with compensated summation, so that a `Float32` state with `Float32` buffers returns `Float32`
coefficients whose sums are exact to a few ulp of that type.

!!! note "The particle weights belong in every sum"
    They were absent from all five of them. Both the matrix and the right-hand side are linear
    in ``w``, so for **uniform** weights the factor cancels and ``A_1, A_2`` come out
    unchanged — which is why this never showed up: every initialiser in `examples/` sets
    `w = 1/npart`. What the earlier version actually annihilated was
    ``\sum_\alpha \dot{v}_\alpha`` rather than ``\sum_\alpha w_\alpha \dot{v}_\alpha``, so with
    the non-uniform weights the importance-sampling initialiser produces, momentum and energy
    conservation were lost.
"""
function compute_coefficients(
        distribution::SplineDistribution, particle_dist::ParticleDistribution,
        vp::AbstractArray{VT},
        values::AbstractVector = _local_buffers(
            distribution.basis, promote_type(eltype(distribution.spline), VT))) where {VT}
    w = particle_dist.particles.w
    fs = distribution.spline

    n = zero(VT)
    nu = zero(VT)
    neps = zero(VT)
    # the sums of `f_s'/f_s` take the type of the buffer where it is wider than that of the state
    BT = promote_type(VT, eltype(values))
    B1 = zero(BT)
    B2 = zero(BT)

    # the error carried by each running sum, in the type of the sum
    εn = zero(VT)
    εnu = zero(VT)
    εneps = zero(VT)
    εB1 = zero(BT)
    εB2 = zero(BT)

    for α in eachindex(vp)
        wα = VT(w[1, α])
        vα = vp[α]
        fα = evaluate!(values, fs, vα)

        # f_s is an L² projection of a particle distribution, so it undershoots into negative
        # values where the sampling is thin and is exactly zero in cells with no particles.
        # f'/f is then either a division by zero or a term of the wrong sign. The PD-LB
        # manuscript states its entropy dissipation for a strictly positive f, and its remarks on
        # the numerical results name this limitation, where `eq:velocity_ode` is singular at a
        # zero of f_s, and a positivity-preserving projection as its remedy, which the package
        # does not implement (K8). The metriplectic models evaluate log|f_s| instead and need no
        # sign; this operator divides by f_s, so failing here names the problem instead of
        # continuing with a value whose sign is wrong.
        fα > 0 || throw(DomainError(fα,
            "the projected distribution is non-positive at v = $(vα), but the " *
            "conservative operator requires f_s > 0: the ratio f_s'/f_s is undefined at " *
            "f_s = 0. An L² projection of a particle distribution undershoots where the " *
            "sampling is thin. Use more particles, a coarser spline basis, or a " *
            "positivity-preserving projection."))

        n, εn = compensated_summation(n, wα, εn)
        nu, εnu = compensated_summation(nu, wα * vα, εnu)
        neps, εneps = compensated_summation(neps, wα * vα^2, εneps)

        g = evaluate!(values, fs, vα, 1) / fα
        B1, εB1 = compensated_summation(B1, -(wα * g), εB1)
        B2, εB2 = compensated_summation(B2, -(wα * vα * g), εB2)
    end

    Δ = n * neps - nu^2
    A1 = (neps * B1 - nu * B2) / Δ
    A2 = -(nu * B1 - n * B2) / Δ

    if !isfinite(A1) || !isfinite(A2)
        # The velocity spread has collapsed: n εₕ = (n uₕ)² makes the 2×2 system singular.
        # `isfinite`, not `isnan`: a zero determinant gives 0/0 = NaN only when the numerator
        # vanishes too, and ±Inf otherwise — both are the singular case.
        throw(ArgumentError(
            "the coefficient system is singular: n = $(n), nu = $(nu), neps = $(neps), " *
            "determinant $(Δ). The particle velocities have no spread in energy about " *
            "their mean, so momentum and energy conservation are not independent conditions."))
    end

    return A1, A2
end

@doc raw"""
The conservative Lenard-Bernstein right-hand side,

```math
\dot{v}_\alpha = - \nu \left( \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} + A_1 + A_2 v_\alpha \right) ,
```

which is `eq:velocity_ode` of the Lenard-Bernstein manuscript.

!!! note "The sign"
    The particles move with the transport velocity
    ``a = -\nu (f'/f + A_1 + A_2 v)`` of the continuity equation
    ``\partial_t f + \partial_v (a f) = 0``. The check is the H-theorem: with
    ``F = f' + (A_1 + A_2 v) f``, the constraints ``\int F \, dv = \int v F \, dv = 0`` give
    ``\frac{d}{dt} \int f \log f \, dv = -\nu \int F^2 / f \, dv \le 0`` for ``f > 0``. A
    centred Maxwellian of any width ``\sigma`` gives ``A_1 = 0`` and ``A_2 = \sigma^{-2}``, so
    ``a = 0``: the operator conserves the energy, and every Maxwellian is an equilibrium.
"""
function CLB_rhs_GI!(v, t, q::AbstractArray{ST}, params) where {ST}
    (; sdist, rhs, values) = params.model.cache[ST]

    fs = _projection!(rhs, values, q, params.idist, sdist)

    A1, A2 = compute_coefficients(sdist, params.idist, q, values)

    for α in eachindex(v, q)
        qα = q[α]
        v[α] = -params.ν *
               (evaluate!(values, fs, qα, 1) / evaluate!(values, fs, qα) + (A1 + A2 * qα))
    end
    return v
end

# The velocity space is 1D, in any spatial dimension: a scalar velocity and one weight per particle.
@doc raw"""
    GeometricIntegrator(model::ConservativeLenardBernstein{<:Any, 1}, tspan, tstep,
                        method = Integrators.ImplicitMidpoint();
                        solver = _lb_solver(method, model))

The `GeometricIntegrator` that steps the particle velocities of the conservative
Lenard–Bernstein model `model` over `tspan` with step `tstep`, in the state
`copy(model.dist.particles.v[1, :])`.

`method` is any `GeometricIntegrators` method for an `ODEProblem`, given in the same position as
in the constructor of `LenardBernstein`.

`solver` is the nonlinear solver of an implicit `method`, as for the `GeometricIntegrator` of
[`LenardBernstein`](@ref): for `ImplicitMidpoint()`, the default, it is GeometricSolvers' Newton
with GMRES on the forward-mode Jacobian–vector product of the residual, with
`maxiter = max(30, M + 3)` for the `M` basis functions of the spline of `model.ent` and the
forcing fixed at `64eps(T)` in the element type `T` of the particle velocities, which holds no
``N \times N`` matrix for ``N`` particles. The Jacobian of the right-hand side is a diagonal plus
a matrix of rank at most ``M + 2``, through the spline coefficients and ``A_1``, ``A_2``. With
every `solver`, `nothing` included, the residual test of a step is absolute, `f_reltol = 0`. For
every other method the default is `nothing`, and `solver = nothing` with `ImplicitMidpoint()`
takes the method's default of GeometricIntegratorsBase, GeometricSolvers' `Newton()` with a dense
LU factorisation of the Jacobian.
"""
function GeometricIntegrator(
        model::ConservativeLenardBernstein{<:Any, 1}, tspan::Tuple, tstep::Real,
        method = Integrators.ImplicitMidpoint(); solver = _lb_solver(method, model))
    # collect parameters
    params = (ν = model.ν, idist = model.dist, fdist = model.ent.dist, model = model)
    # create geometric problem
    equ = GeometricEquations.ODEProblem(
        CLB_rhs_GI!,
        tspan, tstep, copy(model.dist.particles.v[1, :]);
        parameters = params)

    GeometricIntegrator(model, equ, _lb_integrator(equ, method, solver))
end
