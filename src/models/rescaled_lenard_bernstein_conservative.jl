@doc raw"""
    RescaledConservativeLenardBernstein(distribution, entropy; ν = one(eltype(distribution)))

The conservative Lenard–Bernstein collision operator of
[`ConservativeLenardBernstein`](@ref) in the rescaled parametrisation, in which the coefficient
of ``v`` is one:

```math
\dot{v}_\alpha = - \nu \left( A_1 \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} + A_2 + v_\alpha \right) ,
```

with the coefficients of [`compute_coefficients_rclb`](@ref). It is the conservative operator
with the time rescaled by ``1/A_2`` of the conservative coefficients, one factor for all
particles, so it has the same trajectories at another speed. The factor approximates
``\varepsilon_h - u_h^2``, and equals it where ``u_h B_1 - B_2 = n``, with ``B_1`` and ``B_2`` the
particle sums of ``f_s'/f_s`` and ``v f_s'/f_s``, whose continuous values are ``0`` and ``-n``.
The arguments, the conservation properties and the errors are those of
[`ConservativeLenardBernstein`](@ref), but the constructor does not warn on a basis that does
not reproduce ``1``, ``v`` and ``v^2``.

[`GeometricIntegrator`](@ref) steps the model of a distribution of one velocity dimension, with
`ImplicitMidpoint()` by default.
"""
struct RescaledConservativeLenardBernstein{
    XD, VD, DT <: DistributionFunction{<:Any, XD, VD}, ET <: Entropy, T, CT <: CacheDict} <:
       CollisionOperator
    distribution::DT    # distribution function
    entropy::ET         # entropy
    ν::T                # collision frequency

    cache::CT

    function RescaledConservativeLenardBernstein(
            dist::DistributionFunction{<:Any, XD, VD}, ent::Entropy;
            ν::T = one(eltype(dist))) where {XD, VD, T}
        cache = CacheDict(LenardBernsteinCache(dist, ent.distribution))
        new{XD, VD, typeof(dist), typeof(ent), T, typeof(cache)}(dist, ent, ν, cache)
    end
end

@doc raw"""
    compute_coefficients_rclb(distribution, particle_dist, vp[, values])

The coefficients of the **rescaled** parametrisation, in which the coefficient of ``v`` is
normalised to one:

```math
\dot{v}_\alpha = - \nu \left( A_1 \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} + A_2 + v_\alpha \right) .
```

This is the conservative operator with time rescaled by ``\varepsilon_h - u_h^2``, so that
``A_1^{\mathrm{resc}} = 1 / A_2^{\mathrm{cons}} = \varepsilon_h - u_h^2`` and
``A_2^{\mathrm{resc}} = A_1^{\mathrm{cons}} / A_2^{\mathrm{cons}} = -u_h``. It is *not* the
fixed-coefficient cumulant-scaling experiment of the manuscript appendix, which sets the
coefficients by hand rather than solving for them.

The particle weights appear in every sum, for the reason given at
[`compute_coefficients`](@ref), and `values` is the buffer of the point evaluations as there.
"""
function compute_coefficients_rclb(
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

        fα > 0 || throw(DomainError(fα,
            "the projected distribution is non-positive at v = $(vα); see " *
            "the positivity note in `compute_coefficients`"))

        n, εn = compensated_summation(n, wα, εn)
        nu, εnu = compensated_summation(nu, wα * vα, εnu)
        neps, εneps = compensated_summation(neps, wα * vα^2, εneps)

        g = evaluate!(values, fs, vα, 1) / fα
        B1, εB1 = compensated_summation(B1, wα * g, εB1)
        B2, εB2 = compensated_summation(B2, wα * vα * g, εB2)
    end

    den = nu * B1 - n * B2
    A1 = (n * neps - nu^2) / den
    A2 = (nu * B2 - neps * B1) / den

    if !isfinite(A1) || !isfinite(A2)
        # `isfinite` rather than `isnan`, for the reason given in `compute_coefficients`.
        throw(ArgumentError(
            "the rescaled coefficient system is singular: n = $(n), nu = $(nu), " *
            "neps = $(neps), denominator $(den)."))
    end

    return A1, A2
end

# The coefficients are those of the rescaled parametrisation, `compute_coefficients_rclb`.
function collisional_vectorfield!(
        v̇::AbstractArray, v::AbstractArray{ST},
        model::RescaledConservativeLenardBernstein) where {ST}
    vdim(model.distribution) == 1 || _throw_vf_unsupported_vdim(model)
    _check_vectorfield_dims(v̇, v, model)
    (; sdist, rhs, values) = model.cache[ST]

    fs = _projection!(rhs, values, v, model.distribution, sdist)

    A1, A2 = compute_coefficients_rclb(sdist, model.distribution, v, values)
    ν = model.ν

    for α in eachindex(v̇, v)
        vα = v[α]
        v̇[α] = -ν *
               (A1 * evaluate!(values, fs, vα, 1) / evaluate!(values, fs, vα) + (A2 + vα))
    end
    return v̇
end

# The velocity space is 1D, in any spatial dimension: a scalar velocity and one weight per particle.
@doc raw"""
    GeometricIntegrator(model::RescaledConservativeLenardBernstein{<:Any, 1}, tspan, tstep,
                        method = Integrators.ImplicitMidpoint();
                        solver = _lb_solver(method, model))

The `GeometricIntegrator` that steps the particle velocities of the rescaled conservative
Lenard–Bernstein model `model` over `tspan` with step `tstep`, in the state
`copy(model.distribution.particles.v[1, :])`.

`method` is any `GeometricIntegrators` method for an `ODEProblem`, given in the same position as
in the constructor of `LenardBernstein`.

`solver` is the nonlinear solver of an implicit `method`, as for the `GeometricIntegrator` of
[`ConservativeLenardBernstein`](@ref): for `ImplicitMidpoint()`, the default, GeometricSolvers'
matrix-free Newton–GMRES with `maxiter = max(30, M + 3)` for the `M` basis functions of the
spline of `model.entropy` and the forcing fixed at `64eps(T)`; for every other method `nothing`.
With every `solver`, `nothing` included, the residual test of a step is absolute,
`f_reltol = 0`. `solver = nothing` with `ImplicitMidpoint()` takes the method's default of
GeometricIntegratorsBase, GeometricSolvers' `Newton()` with a dense LU factorisation of the
Jacobian.
"""
function GeometricIntegrator(
        model::RescaledConservativeLenardBernstein{<:Any, 1}, tspan::Tuple, tstep::Real,
        method = Integrators.ImplicitMidpoint(); solver = _lb_solver(method, model))
    params = (model = model,)
    equ = GeometricEquations.ODEProblem(
        _collision_ode_rhs!,
        tspan, tstep, copy(model.distribution.particles.v[1, :]);
        parameters = params)

    GeometricIntegrator(model, equ, _lb_integrator(equ, method, solver))
end
