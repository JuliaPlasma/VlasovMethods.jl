"""
    GeometricIntegrator(model, tspan, tstep[, method])

The method that advances `model` over the time span `tspan` with the step `tstep` as one
`GeometricEquations.ODEProblem`, solved by the `GeometricIntegrators` method `method`.

The fields `model`, `equation` and `integrator` hold the model, the problem and the integrator.
Each model defines its own constructor, with its own state and default `method`; the docstrings
of the constructors below list them. [`run!`](@ref) advances the integrator.
"""
struct GeometricIntegrator{MT, ET, IT} <: VlasovMethod
    model::MT
    equation::ET
    integrator::IT

    function GeometricIntegrator(model::MT, equation::ET,
            integrator::IT) where {MT, ET <: GeometricEquations.GeometricProblem, IT}
        new{MT, ET, IT}(model, equation, integrator)
    end
end

"""
    run!(int::GeometricIntegrator, h5file)

Advance the method `int` over its time span, write every state into the HDF5 file `h5file`, copy
the final state into the distribution of the model, and return that distribution.

The file holds one state per time of the solution that `GeometricIntegrators.integrate` returns
for the same problem, the initial state included. For a model of a `ParticleDistribution`, whose
state is the first row of `particles.v`, the root group holds a `ParticleTrajectory` of
ParticleMethods: `traj[s]` is the particle list of the model at the `s`-th time, with the state in
the first row of `v`, and `timesteps(traj)` are the times; the rows of the variables, the
parameters, the per-particle parameters and the species of the model's list are written once, and
the matrix of the list once per step. Open the file with `h5open(h5file, "r")` and read the
trajectory with `ParticleTrajectory(h5)`. For a grid model, the file holds the dataset `z` of the
size `(n, ntime)`, one column per state, and the dataset `t` of the `ntime` times. The file is
created, or overwritten, and closed on return, also when a step throws. A progress bar is shown
for a run of more than five seconds.

A step of a method that solves a nonlinear system returns the `GeometricSolvers.SolverStatus` of
its solve. A step whose status is `NONFINITE` or `SINGULAR` ends the run with an `ErrorException`
that names the code and the step `n`: the states before that step stay in the file, the state of
that step is not written, and the model is not changed. Any other failed status, such as
`MAXITERS`, `STALLED` or `LINESEARCH_FAILED`, counts as a failure of the run and is logged by a
warning that names the code and the step at the failures 1, 2, 4, 8, … of the run; the run goes
on and writes the state.
"""
function run!(int::GeometricIntegrator, h5file)
    # initial conditions
    prob = int.equation
    t₀ = GeometricEquations.initialtime(prob)
    z₀ = prob.ics.q

    # The time grid of a `Solution` of the same problem, as in `run!(::SplittingMethod, h5file)`:
    # one time per state, the initial one included, and `times[n]` the time after `n` steps.
    times = GeometricIntegrators.TimeSeries(
        t₀, GeometricEquations.finaltime(prob), GeometricEquations.timestep(prob))

    # One solution step is advanced through the run and written out after each step, as in
    # `run!(::SplittingMethod, h5file)`.
    solstep = GeometricIntegrators.GeometricIntegratorsBase.solutionstep(
        int.integrator, GeometricEquations.initialstate(prob))

    # loop over time steps showing progress bar
    failures = 0
    h5 = h5open(h5file, "w")
    try
        output = _create_output(int.model.distribution, h5, z₀, t₀, length(times))
        @showprogress 5 for n in 1:(length(times) - 1)
            GeometricIntegrators.reset!(solstep, times[n])
            status = GeometricIntegrators.integrate!(solstep, int.integrator)
            failures = _check_status(status, n, failures)
            _write_output!(int.model.distribution, output, solstep.q, n, times[n])
        end
    finally
        # close HDF5 file
        close(h5)
    end

    return _write_back!(int.model, solstep.q)
end

# The output of `run!` in the file `h5`, with the initial state `z₀` at the time `t₀` and room for
# `nsteps` states. A particle model steps the first row of `particles.v`: its output is a
# `ParticleTrajectory` at the root group, written through a copy of the model's list, so the file
# holds the model's variables, parameters and species, and the model changes only at the end of the
# run. Any other model, a grid model, writes the datasets `z` and `t`.
function _create_output(dist::ParticleDistribution, h5, z₀, t₀, nsteps)
    buffer = deepcopy(dist.particles)
    buffer.v[1, :] .= z₀
    return (ParticleMethods.ParticleTrajectory(h5, buffer, t₀, nsteps), buffer)
end

function _create_output(dist, h5, z₀, t₀, nsteps)
    np = size(z₀, 1)
    h5z = create_dataset(h5, "z", eltype(z₀), ((np, nsteps), (np, -1)), chunk = (np, 1))
    h5t = create_dataset(h5, "t", eltype(t₀), ((nsteps,), (-1,)), chunk = (1,))
    h5z[:, 1] = z₀
    h5t[1] = t₀
    return (h5z, h5t)
end

# Write the state `q` after step `n`, at the time `t`, into the output of `_create_output`.
function _write_output!(::ParticleDistribution, (traj, buffer), q, n, t)
    buffer.v[1, :] .= q
    push!(traj, buffer, t)
    return nothing
end

function _write_output!(dist, (h5z, h5t), q, n, t)
    h5z[:, n + 1] = q
    h5t[n + 1] = t
    return nothing
end

# The status of step `n` of `run!`, and the count `failures` of the failed steps before it; returns
# the count after step `n`. A method that solves no nonlinear system returns `nothing`. `NONFINITE`
# and `SINGULAR` leave no state to write and throw; every other failed code is counted and warned
# at the failures 1, 2, 4, 8, … of the run, so a long run of failed steps logs a few lines.
_check_status(::Nothing, n, failures) = failures

function _check_status(status::GeometricSolvers.SolverStatus, n, failures)
    code = status.code
    code == GeometricSolvers.SUCCESS && return failures
    if code == GeometricSolvers.NONFINITE || code == GeometricSolvers.SINGULAR
        error("GeometricSolvers returned $(code) at step n=$(n) after $(status.iterations) " *
              "iterations, with residual norm $(status.fnorm)")
    end
    failures += 1
    ispow2(failures) &&
        @warn "GeometricSolvers returned $(code) at step n=$(n), failure $(failures) of this run; the run goes on" status.iterations status.fnorm
    return failures
end

# The default `solver` of a `GeometricIntegrator` in the element type `T` of its state:
# GeometricSolvers' Newton with GMRES on the forward-mode Jacobian–vector product of the residual
# for `ImplicitMidpoint`, which holds no Jacobian matrix, and `nothing`, the method's own default,
# for every other method. `maxiter` caps the inner GMRES iterations of one Newton step. The forcing
# is fixed at `64eps(T)`. With the Eisenstat–Walker default, the relative stop `√eps` of
# GeometricSolvers ends a `Float64` step short of round-off, which drifts the conserved quantities
# over many steps, and in `Float32` the first loose step meets the absolute residual bound with an
# error spread over every entry.
function _matrix_free_solver(::Integrators.ImplicitMidpoint, ::Type{T}, maxiter = 30) where {T}
    forcing = GeometricSolvers.FixedForcing(64eps(T))
    return GeometricSolvers.Newton(; linsolve = GeometricSolvers.GMRES(; maxiter, forcing))
end
_matrix_free_solver(method, ::Type, maxiter = 30) = nothing

# The particle models step the first row of `distribution.particles.v`; a grid model keeps the
# whole state in `distribution.values` and has its own method, in
# `src/gridbased/vlasov_poisson_1d1v.jl`. Both return the distribution.
function _write_back!(model, q)
    model.distribution.particles.v[1, :] .= q

    return model.distribution
end
