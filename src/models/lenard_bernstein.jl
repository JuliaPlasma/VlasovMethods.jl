# The particles and the spline of a Lenard–Bernstein right-hand side in the element type `T` of
# a state, with its work arrays: `rhs`, the load vector of the projection, and `values`, the
# basis functions that are non-zero at one point, which the projection and each point
# evaluation of the spline use in turn. A cache belongs to one task: two tasks that evaluate at
# once on one cache share its buffers.
struct LBCache{T, PT <: ParticleDistribution, ST <: SplineDistribution{T}, VT} <: Cache{T}
    pdist::PT
    sdist::ST

    rhs::Vector{T}
    values::VT

    function LBCache{T}(pdist, sdist) where {T}
        values = _local_buffers(sdist.basis, T)
        new{T, typeof(pdist), typeof(sdist), typeof(values)}(
            pdist, sdist, zeros(T, nbasis(sdist.basis)), values)
    end
end

function LBCache(pdist::ParticleDistribution{T}, sdist::SplineDistribution{T}) where {T}
    LBCache{T}(pdist, sdist)
end

@collision_cache LBCache buffers

@doc raw"""
    LenardBernstein(dist, ent; ν = 1.0)

The Lenard–Bernstein collision operator on the particles of `dist`, with the entropy `ent`, a
[`CollisionEntropy`](@ref) of a `SplineDistribution`, and the collision frequency `ν`. The
particle velocities move with

```math
\dot{v}_\alpha = - \nu \left( \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} + v_\alpha \right) ,
```

where ``f_s`` is the projection of the particles onto the spline distribution of `ent`. This is
the conservative operator of [`ConservativeLenardBernstein`](@ref) with the coefficients fixed at
``A_1 = 0`` and ``A_2 = 1``: it conserves the mass, but not the momentum or the energy, and it
relaxes every distribution to the unit Maxwellian.

[`GeometricIntegrator`](@ref) steps the model of a 1D1V distribution, with `RK438()` by default.
The model keeps one cache of work arrays per element type of the state, so an evaluation of the
right-hand side allocates nothing. A cache belongs to one task.
"""
struct LenardBernstein{
    XD, VD, DT <: DistributionFunction{<:Any, XD, VD}, ET <: Entropy, T, CT <: CacheDict} <:
       CollisionOperator
    dist::DT    # distribution function
    ent::ET     # entropy
    ν::T        # collision frequency

    cache::CT

    function LenardBernstein(
            dist::DistributionFunction{<:Any, XD, VD}, ent::Entropy; ν::T = 1.0) where {
            XD, VD, T}
        cache = CacheDict(LBCache(dist, ent.dist))
        new{XD, VD, typeof(dist), typeof(ent), T, typeof(cache)}(dist, ent, ν, cache)
    end
end

@doc raw"""
The plain Lenard-Bernstein right-hand side,

```math
\dot{v}_\alpha = - \nu \left( \frac{f_s'(v_\alpha)}{f_s(v_\alpha)} + v_\alpha \right) ,
```

i.e. the conservative operator of `eq:cons_LB` with the coefficients fixed at
``A_1 = 0``, ``A_2 = 1``. It conserves mass but not momentum or energy — that is the whole
point of the conservative variant.

!!! note "The division by `f_s`"
    The particles move with the advection coefficient, not with the collisional **flux**
    ``F[f_s] = -\nu (f_s' + v f_s)``. The two differ by a factor of ``f_s(v_\alpha)`` and have
    the same equilibrium ``f_s'/f_s = -v``, but the flux barely advects the particles in the
    tails, where ``f_s`` is small, and so gives a wrong transient.
"""
function LB_rhs!(v̇, v::AbstractArray{ST}, params, t) where {ST}
    # the spline distribution of the entropy, which `CollisionEntropy` keeps in its `dist` field
    dist = params.fdist

    fs = projection(v, params.idist, dist)
    dfdv = derivative(fs)

    v̇ .= -params.ν .* (dfdv.(v) ./ fs.(v) .+ v)
end

# The right-hand side of `LB_rhs!` with the buffers of the model's cache of the element type of
# `q`, which allocates nothing once that cache exists. `LB_rhs!` takes `params` without the
# model, and allocates the projection and the point evaluations.
function LB_rhs_GI!(v, t, q::AbstractArray{ST}, params) where {ST}
    (; sdist, rhs, values) = params.model.cache[ST]

    fs = _projection!(rhs, values, q, params.idist, sdist)

    for α in eachindex(v, q)
        qα = q[α]
        v[α] = -params.ν * (evaluate!(values, fs, qα, 1) / evaluate!(values, fs, qα) + qα)
    end
    return v
end

@doc raw"""
    GeometricIntegrator(model::LenardBernstein{1, 1}, tspan, tstep,
                        method = Integrators.RK438();
                        solver = _lb_solver(method, model))

The `GeometricIntegrator` that steps the particle velocities of the Lenard–Bernstein model
`model` over `tspan` with step `tstep`, in the state `copy(model.dist.particles.v[1, :])`.

`method` is any `GeometricIntegrators` method for an `ODEProblem`, given in the same position as
in the grid constructor of `VlasovPoisson`.

`solver` is the nonlinear solver of an implicit `method`, passed on as the `solver` of
GeometricIntegrators' `GeometricIntegrator`; `nothing` takes the method's own default. For
`ImplicitMidpoint()` the default is `GeometricSolvers.Newton` with
`linsolve = GeometricSolvers.GMRES(; maxiter = max(30, M + 3), forcing =
GeometricSolvers.FixedForcing(64eps(T)))`, where `T` is the element type of the particle
velocities and `M` the number of basis functions of the spline of `model.ent`. GMRES solves each
Newton step on the forward-mode Jacobian–vector product of the residual, so the solver holds no
``N \times N`` matrix for ``N`` particles, and its storage grows linearly in ``N``. The Jacobian
of the right-hand side is a diagonal plus a matrix of rank at most ``M``, the dependence on the
spline coefficients, which bounds the useful size of the Krylov space; `maxiter` keeps room for
it. With any `solver` other than `nothing`, the residual test of a step is absolute,
`f_reltol = 0` among the options of GeometricIntegrators' `GeometricIntegrator`, because the
default relative test `√eps ‖F(x₀)‖` ends a step after a quadratic Newton step, of the order of
``10^3`` eps short of round-off. With it and the fixed forcing, each step ends at round-off. For
every other method the default is `nothing`. `solver = nothing` with `ImplicitMidpoint()` takes
SimpleSolvers' Newton, which holds four dense ``N \times N`` matrices, with the integrator's
default options.
"""
function GeometricIntegrator(model::LenardBernstein{1, 1}, tspan::Tuple, tstep::Real,
        method = Integrators.RK438(); solver = _lb_solver(method, model))
    # collect parameters
    params = (ν = model.ν, idist = model.dist, fdist = model.ent.dist, model = model)
    # create geometric problem
    equ = GeometricEquations.ODEProblem(
        LB_rhs_GI!,
        tspan, tstep, copy(model.dist.particles.v[1, :]);
        parameters = params)

    GeometricIntegrator(model, equ, _lb_integrator(equ, method, solver))
end

# The default `solver` of the `GeometricIntegrator` of a Lenard–Bernstein model of a 1D velocity
# space, `_matrix_free_solver` in the element type of the particle velocities. The Jacobian of each
# of the three right-hand sides is a diagonal plus a matrix of rank at most `M + 2` for the `M`
# basis functions of the spline, through the spline coefficients and `A₁`, `A₂`; the cap of the
# inner GMRES iterations of one Newton step is at least `M + 3`.
function _lb_solver(method, model)
    M = nbasis(model.ent.dist.basis)
    return _matrix_free_solver(method, eltype(model.dist.particles.v), max(30, M + 3))
end

# The integrator of `equ` with `method`, and with `solver` where it is not `nothing`. With a
# `solver` the residual test of a step is absolute, `f_reltol = 0`: GeometricIntegrators' relative
# test `√eps ‖F(x₀)‖` passes after a quadratic Newton step that lands of the order of `10³ eps`
# short of round-off, and the absolute bound, the step test and the rate test then end the solve.
function _lb_integrator(equ, method, solver)
    solver === nothing && return Integrators.GeometricIntegrator(equ, method)
    return Integrators.GeometricIntegrator(equ, method; solver, f_reltol = 0)
end
