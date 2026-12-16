# The exit fixed-point update of `CollisionIntegrator` (`MidpointScheme()`): the step with the
# update (the package's `step!`) against the step that keeps the accepted iterate `v_k` of the
# solve, on a 1D two-Maxwellian sample of 1000 particles with unequal weights, 41 knots on [−6, 6],
# 50 steps of `1e-2`, for each bracket and `abstol` in `1e-6`, `1e-7`, `1e-8`.
#
#   julia --startup-file=no --project=scripts scripts/lenard_bernstein_metriplectic_exit_update.jl
#
# For each run it prints the largest relative energy drift `|E(t) − E(0)| / E(0)`, the largest
# momentum drift `|P(t) − P(0)|`, and the error `‖v − v_ref‖_∞` of the final state against the
# package's step at `abstol = 1e-13`. The step without the update repeats the guess and the solve
# of `CollisionIntegrator` with its internal solver and options and keeps `v_k`. The script exits
# non-zero where one step of the two differs by zero or by more than twice the tolerance, so a
# removed update fails it.

using VlasovMethods, LinearAlgebra, Printf, Random
const VM = VlasovMethods

const N = 1000
const NKNOT = 41
const L = 6.0
const NSTEPS = 50
const ΔT = 1e-2
const TOLERANCES = (1e-6, 1e-7, 1e-8)
const REFERENCE_TOLERANCE = 1e-13

function setup(bracket)
    rng = Xoshiro(7)
    v0 = [isodd(i) ? -1.5 + 0.6randn(rng) : 1.0 + 0.9randn(rng) for i in 1:N]
    vars = (x = 1:1, v = 2:2, z = 1:2, w = 3:3)
    pd = ParticleDistribution(1, 1, VM.ParticleList(zeros(3, N); variables = vars))
    pd.particles.v[1, :] .= v0
    pd.particles.w[1, :] .= (1 .+ 0.3 .* sin.(1:N)) ./ N
    axis = BSplineBasis(UniformMesh(NKNOT - 1, -L .. L), 3, Free())
    sd = SplineDistribution(1, 1, axis, VM.SplineQuadrature(axis), zeros(nbasis(axis)))
    return MetriplecticLenardBernstein(pd, CollisionEntropy(sd); bracket), v0
end

# The step that keeps the accepted iterate: the guess and the solve of `step!(::CollisionIntegrator)`
# with `MidpointScheme()`, then `v = xsol` without the exit fixed-point update.
function step_without_update!(integrator::CollisionIntegrator)
    model = integrator.model
    vn = VM.state_array(model)
    h = integrator.Δt
    t = integrator.t
    ti = integrator.step_count + 1
    guess = integrator.guess

    integrator.domain_error[] = nothing
    solve_params = (
        vn = vn,
        v_mid = integrator.state_work,
        v̇_mid = integrator.rhs_work,
        model = model,
        h = h,
        norm = integrator.options.norm,
        catch_domain_error = true,
        domain_error = integrator.domain_error,
        evals = Ref(0),
        last_res = Ref(0.0),
        last_x = integrator.last_x,
        entropy_shift = 0.0,
        Φw = nothing)

    if ti ≥ 4
        VM.extrapolate!(t - h, integrator.state_prev, integrator.rhs_history[2],
            t, vn, integrator.rhs_history[1], t + h, guess,
            VM.HermiteExtrapolation())
    else
        VM._collision_startup_guess!(guess, vn, t, h, solve_params)
    end
    copyto!(integrator.x0, guess)
    xsol, status = VM._run_solve!(
        integrator.solver, integrator.x0, solve_params, integrator.options)
    status.code === VM.GeometricSolvers.SUCCESS || error("the solve did not converge")

    copyto!(integrator.state_work, xsol)
    VM.collisional_vectorfield!(integrator.rhs_work, integrator.state_work, model)
    copyto!(integrator.state_prev, vn)
    copyto!(vn, integrator.state_work)
    copyto!(integrator.rhs_history[2], integrator.rhs_history[1])
    copyto!(integrator.rhs_history[1], integrator.rhs_work)
    integrator.step_count += 1
    integrator.t += h
    return copy(vn)
end

function run(bracket, abstol; update::Bool)
    mlb, v0 = setup(bracket)
    w = vec(mlb.distribution.particles.w)
    integrator = CollisionIntegrator(
        mlb, ΔT; scheme = MidpointScheme(), abstol, reltol = 0.0)
    m0 = velocity_moments(v0, w)
    E0, P0 = m0.energy, m0.momentum
    dE, dP = 0.0, 0.0
    for _ in 1:NSTEPS
        if update
            step!(integrator)
        else
            step_without_update!(integrator)
        end
        m = velocity_moments(mlb.distribution)
        dE = max(dE, abs(m.energy - E0) / E0)
        dP = max(dP, abs(m.momentum - P0))
    end
    return (; v = copy(mlb.distribution.particles.v[1, :]), dE, dP)
end

# The control: one step from the same state with both steps at `abstol = 1e-6`, after setting
# `step_count = 3` so Hermite extrapolation runs. The update moves `v_k` by `−r(v_k)` plus a term
# of order `Δt` times that, so the two differ by more than zero (a removed update gives zero) and
# by at most twice the tolerance of the residual's norm.
function control(bracket)
    abstol = 1e-6
    mlb_a, _ = setup(bracket)
    integ_a = CollisionIntegrator(
        mlb_a, ΔT; scheme = MidpointScheme(), abstol, reltol = 0.0)
    integ_a.step_count = 3
    step!(integ_a)
    va = copy(mlb_a.distribution.particles.v[1, :])

    mlb_b, _ = setup(bracket)
    integ_b = CollisionIntegrator(
        mlb_b, ΔT; scheme = MidpointScheme(), abstol, reltol = 0.0)
    integ_b.step_count = 3
    vb = step_without_update!(integ_b)

    gap = maximum(abs, va .- vb)
    0 < gap ≤ 2abstol ||
        error("$(nameof(typeof(bracket))): the step with the update differs " *
              "from the accepted iterate by $gap, expected in (0, $(2abstol)]")
    return gap
end

for bracket in (DoughertyBracket(), JeyakumarBracket())
    name = nameof(typeof(bracket))
    gap = control(bracket)
    @printf("%s: one step, max |v − v_k| = %.2e\n", name, gap)
    ref = run(bracket, REFERENCE_TOLERANCE; update = true).v
    @printf("  %-7s  %-21s  %-21s  %-21s\n", "abstol", "energy drift with/without",
        "momentum drift", "final error")
    for abstol in TOLERANCES
        a = run(bracket, abstol; update = true)
        b = run(bracket, abstol; update = false)
        @printf("  %.0e    %.1e / %.1e      %.1e / %.1e      %.1e / %.1e\n", abstol,
            a.dE, b.dE, a.dP, b.dP, maximum(abs, a.v .- ref), maximum(abs, b.v .- ref))
    end
end
