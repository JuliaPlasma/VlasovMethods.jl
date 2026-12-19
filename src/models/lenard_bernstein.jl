@doc raw"""
    LenardBernstein(distribution, entropy; ν = one(eltype(distribution)))

The Lenard–Bernstein collision operator on the particles of `distribution`, with the entropy
`entropy`, a [`CollisionEntropy`](@ref) of a `SplineDistribution`, and the collision frequency `ν`.
The particle velocities move with

```math
\dot{v}_\alpha = - \nu \left( \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} + v_\alpha \right) ,
```

where ``f_s`` is the projection of the particles onto the spline distribution of `entropy`. This is
the conservative operator of [`ConservativeLenardBernstein`](@ref) with the coefficients fixed at
``A_1 = 0`` and ``A_2 = 1``: it conserves the mass, but not the momentum or the energy, and it
relaxes every distribution to the unit Maxwellian.

[`GeometricIntegrator`](@ref) steps the model of a 1D1V distribution, with `RK438()` by default.
The model keeps one cache of work arrays per element type of the state, so an evaluation of
`collisional_vectorfield!` allocates nothing. A cache belongs to one task.
"""
struct LenardBernstein{
    XD, VD, DT <: DistributionFunction{<:Any, XD, VD}, ET <: Entropy, T, CT <: CacheDict} <:
       CollisionOperator
    distribution::DT    # distribution function
    entropy::ET         # entropy
    ν::T                # collision frequency

    cache::CT

    function LenardBernstein(
            dist::DistributionFunction{<:Any, XD, VD}, ent::Entropy;
            ν::T = one(eltype(dist))) where {XD, VD, T}
        cache = CacheDict(LenardBernsteinCache(dist, ent.distribution))
        new{XD, VD, typeof(dist), typeof(ent), T, typeof(cache)}(dist, ent, ν, cache)
    end
end

@doc raw"""
    collisional_vectorfield!(v̇, v, model::LenardBernstein)

The plain Lenard–Bernstein right-hand side,

```math
\dot{v}_\alpha = - \nu \left( \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} + v_\alpha \right) ,
```

written into `v̇` using the buffers of `model.cache[eltype(v)]`, which allocates nothing once the
cache exists. This is the conservative operator of `eq:cons_LB` with the coefficients fixed at
``A_1 = 0``, ``A_2 = 1``: it conserves mass but not momentum or energy.

!!! note "The division by `f_s`"
    The particles move with the advection coefficient, not with the collisional **flux**
    ``F[f_s] = -\nu (f_s' + v f_s)``. The two differ by a factor of ``f_s(v_\alpha)`` and have
    the same equilibrium ``f_s'/f_s = -v``, but the flux barely advects the particles in the
    tails, where ``f_s`` is small, and so gives a wrong transient.
"""
function collisional_vectorfield!(
        v̇::AbstractArray, v::AbstractArray{ST}, model::LenardBernstein) where {ST}
    vdim(model.distribution) == 1 || _throw_vf_unsupported_vdim(model)
    _check_vectorfield_dims(v̇, v, model)
    (; sdist, rhs, values) = model.cache[ST]

    fs = _projection!(rhs, values, v, model.distribution, sdist)
    ν = model.ν

    for α in eachindex(v̇, v)
        vα = v[α]
        v̇[α] = -ν * (evaluate!(values, fs, vα, 1) / evaluate!(values, fs, vα) + vα)
    end
    return v̇
end

@doc raw"""
    GeometricIntegrator(model::LenardBernstein{1, 1}, tspan, tstep,
                        method = Integrators.RK438();
                        solver = _lb_solver(method, model))

The `GeometricIntegrator` that steps the particle velocities of the Lenard–Bernstein model
`model` over `tspan` with step `tstep`, in the state `copy(model.distribution.particles.v[1, :])`.

`method` is any `GeometricIntegrators` method for an `ODEProblem`, given in the same position as
in the grid constructor of `VlasovPoisson`.

`solver` is the nonlinear solver of an implicit `method`, passed on as the `solver` of
GeometricIntegrators' `GeometricIntegrator`; `nothing` takes the method's own default. For
`ImplicitMidpoint()` the default is `GeometricSolvers.Newton` with
`linsolve = GeometricSolvers.GMRES(; maxiter = max(30, M + 3), forcing =
GeometricSolvers.FixedForcing(64eps(T)))`, where `T` is the element type of the particle
velocities and `M` the number of basis functions of the spline of `model.entropy`. GMRES solves
each Newton step on the forward-mode Jacobian–vector product of the residual, so the solver holds
no ``N \times N`` matrix for ``N`` particles, and its storage grows linearly in ``N``. The Jacobian
of the right-hand side is a diagonal plus a matrix of rank at most ``M``, the dependence on the
spline coefficients, which bounds the useful size of the Krylov space; `maxiter` keeps room for
it. With every `solver`, `nothing` included, the residual test of a step is absolute,
`f_reltol = 0` among the options of GeometricIntegrators' `GeometricIntegrator`, the default of
GeometricIntegratorsBase. With it and the fixed forcing, each step ends at round-off. For every
other method the default is `nothing`. `solver = nothing` with `ImplicitMidpoint()` takes the
method's default of GeometricIntegratorsBase, GeometricSolvers' `Newton()` with a dense LU
factorisation of the Jacobian, which holds an ``N \times N`` matrix, with the integrator's
default options.
"""
function GeometricIntegrator(model::LenardBernstein{1, 1}, tspan::Tuple, tstep::Real,
        method = Integrators.RK438(); solver = _lb_solver(method, model))
    params = (model = model,)
    equ = GeometricEquations.ODEProblem(
        _collision_ode_rhs!,
        tspan, tstep, copy(model.distribution.particles.v[1, :]);
        parameters = params)

    GeometricIntegrator(model, equ, _lb_integrator(equ, method, solver))
end

# The default `solver` of the `GeometricIntegrator` of a Lenard–Bernstein model of a 1D velocity
# space, `_matrix_free_solver` in the element type of the particle velocities. The Jacobian of each
# of the three right-hand sides is a diagonal plus a matrix of rank at most `M + 2` for the `M`
# basis functions of the spline, through the spline coefficients and `A₁`, `A₂`; the cap of the
# inner GMRES iterations of one Newton step is at least `M + 3`.
function _lb_solver(method, model)
    M = nbasis(model.entropy.distribution.basis)
    return _matrix_free_solver(method, eltype(model.distribution.particles.v), max(30, M +
                                                                                       3))
end

# The integrator of `equ` with `method`, and with `solver` where it is not `nothing`. The residual
# test of a step is absolute, `f_reltol = 0`. That is the default of GeometricIntegratorsBase, which
# `solver = nothing` takes; with a `solver` the keyword states the absolute test explicitly.
function _lb_integrator(equ, method, solver)
    solver === nothing && return Integrators.GeometricIntegrator(equ, method)
    return Integrators.GeometricIntegrator(equ, method; solver, f_reltol = 0)
end
