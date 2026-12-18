
"""
    SplittingMethod(model, tspan, tstep)

The splitting method of the particle model `model` over the time span `tspan` with the step
`tstep`: the `GeometricEquations.SODEProblem` of the parts of the model's vector field and
the step of each part, and the `GeometricIntegrators` integrator of their Strang composition. The
state is a copy of `model.distribution.particles.z`.

A 1D1V [`VlasovPoisson`](@ref) model of a `ParticleDistribution` splits into the advection
``\\dot{x} = v`` and the acceleration ``\\dot{v} = E(x)``, each solved exactly. A
[`VlasovWithExternalFields`](@ref) model splits into the drift ``\\dot{x} = v``, solved exactly,
and the Lorentz force, whose step is a Boris push, an approximation of its exact solution.

The fields `model`, `equation` and `integrator` hold the three parts. [`run!`](@ref) advances
the integrator, and `GeometricIntegrators.integrate(method.integrator)` returns the solution in
memory.
"""
struct SplittingMethod{MT, ET, IT} <: ParticleMethod
    model::MT
    equation::ET
    integrator::IT

    function SplittingMethod(model::MT,
            equation::ET,
            integrator::IT) where {
            MT <: AbstractVlasovModel, ET <: GeometricEquations.GeometricProblem, IT}
        new{MT, ET, IT}(model, equation, integrator)
    end
end

# The splitting method of a model from GeometricIntegrators, over a copy of the model's particle
# state: one solution step pushes all particles. This keeps the implementation simple, but does
# not suit parallelisation. `fields` and `solutions` are the vector fields and their exact
# solutions, one pair per component, and `splitting` is the composition.
function _splitting_method(model, fields::Tuple, solutions::Tuple, params, tspan::Tuple,
        tstep::Real, splitting)
    equ = GeometricEquations.SODEProblem(fields, solutions, tspan, tstep,
        copy(model.distribution.particles.z); parameters = params)
    int = GeometricIntegrators.GeometricIntegrator(equ, splitting)
    return SplittingMethod(model, equ, int)
end

"""
    run!(method::SplittingMethod, h5file)

Advance the splitting method `method` over its time span, write every state into the HDF5 file
`h5file`, copy the final state into `method.model.distribution.particles.z`, and return that
distribution.

The root group of the file holds a `ParticleTrajectory` of ParticleMethods, with one step per time
of the solution that `GeometricIntegrators.integrate` returns for the same problem, the initial
state included: `traj[s]` is the particle list of the model at the `s`-th time, and
`timesteps(traj)` are the times. The rows of the variables, the parameters, the per-particle
parameters and the species of the model's list are written once, and the matrix of the list once
per step. The file is created, or overwritten, and closed on return, also when a step throws; the
steps before that step stay in the file, and the model is not changed. Open it with
`h5open(h5file, "r")` and read the trajectory with `ParticleTrajectory(h5)`.
"""
function run!(method::SplittingMethod, h5file)
    # The time grid of a `Solution` of the same problem, built by the constructor that
    # `GeometricSolutions` builds it with, so a run holds one state per time of
    # `GeometricIntegrators.integrate`, the initial one included. `times[n]` is the time after `n`
    # steps. GeometricSolutions up to 0.7.0 builds the range `t₀:Δt:t₁`, and 0.7.1 and later
    # `ntime(equation) + 1` times, so the two differ by one time on a span whose last step ends a
    # few ulps past `t₁`.
    prob = method.equation
    t₀ = GeometricEquations.initialtime(prob)
    t₁ = GeometricEquations.finaltime(prob)
    times = GeometricIntegrators.TimeSeries(t₀, t₁, GeometricEquations.timestep(prob))

    # Each state is written through a copy of the model's list, so the file holds the model's
    # variables, parameters and species, and the model changes only at the end of the run.
    buffer = deepcopy(method.model.distribution.particles)
    copy!(buffer.z, prob.ics.q)

    # One solution step is advanced through the run and written out after each step, so only one
    # state is held. The step times are those of a `Solution` of the same problem.
    solstep = GeometricIntegrators.GeometricIntegratorsBase.solutionstep(
        method.integrator, GeometricEquations.initialstate(prob))
    h5 = h5open(h5file, "w")
    try
        traj = ParticleMethods.ParticleTrajectory(h5, buffer, t₀, length(times))
        for n in 1:(length(times) - 1)
            GeometricIntegrators.reset!(solstep, times[n])
            GeometricIntegrators.integrate!(solstep, method.integrator)
            copy!(buffer.z, solstep.q)
            push!(traj, buffer, times[n])
        end
    finally
        # close HDF5 file
        close(h5)
    end

    copy!(method.model.distribution.particles.z, solstep.q)

    return method.model.distribution
end
