# Measure what one GeometricSolvers solver per run would save in a step of the grid
# `ParityMidpoint` and `ParitySplitting`, on a 64 × 128 grid in Float64, at `tstep = 0.05`.
#
#   julia --startup-file=no --check-bounds=auto --project=scripts scripts/grid_parity_solver_build.jl
#
# Run it in a fresh process. Each step builds a `Newton` with a matrix-free `GMRES` and calls
# `GeometricSolvers.solve` once, so every step allocates a new solver state. For each step this
# script measures
#
#   1. the step itself, with the buffers that `run!` shares across its steps;
#   2. the one nonlinear solve of the step, on the step's own residual, Jacobian–vector product,
#      method and `Options`, along two paths: `solve(prob, x₀, method; options)`, which builds
#      the solver state in every call, and `solve!(solver, x)` on one solver from `init`, which
#      reuses it.
#
# Each measured call runs once to compile it; the second call is measured for its bytes, and the
# lower median of 20 more calls, after `GC.gc()`, for its time. The bytes are the firm number; the
# times depend on the load of the machine. The two paths must do the same work: the script
# throws where their Newton iterations or Jacobian–vector products differ, or where their
# solutions differ by more than the step's tolerance times the norm of the solution, so a saving
# is never reported for two different solves. The residuals capture the data of one fixed step
# and ignore `p`, so the `solve!` path solves that one problem again in every call.

import GeometricSolvers
using LinearAlgebra: norm
using PoissonSolvers: FFTWBasis, Potential
using Printf
using VlasovMethods
using VlasovMethods: _grid_parity_midpoint_step, _grid_parity_midpoint_buffers,
                     _grid_parity_midpoint_residual!, _grid_parity_midpoint_jvp!,
                     _pack_even_mat, _parity_step, _parity_buffers, _parity_fminus_step,
                     _parity_fplus_residual!, _parity_fplus_jvp!, parity_split

function make_grid_model(::Type{T}; nx, nv, vmax = T(6)) where {T}
    L = T(4π)
    basis = FFTWBasis((zero(T), L), nx)
    x = basis.xgrid[1:nx]
    v = collect(range(-vmax, vmax; length = nv))
    vals = [(one(T) + T(0.15) * cos(T(0.5) * xi)) *
            (vj^2 * exp(-vj^2 / 2) / sqrt(T(2π))) *
            (one(T) + T(0.1) * vj * sin(T(0.5) * xi))
            for xi in x, vj in v]
    dist = GridDistribution(vals, (zero(T), L), (-vmax, vmax))
    return dist, VlasovPoisson(dist, Potential(basis))
end

# the bytes of the second call of `f()`, the lower median time of 20 more, and its result
function measure_call(f)
    f()
    bytes = @allocated result = f()
    GC.gc()
    times = sort([@elapsed(f()) for _ in 1:20])
    return (; bytes, ms = 1000 * times[10], result)
end

# Measure the solve of `prob` from `x₀` along the `solve` and the `solve!` paths, with `reset!()`
# before every call, and check that both paths do the same work.
function measure_solve(prob, x₀, method, options, tol; reset! = () -> nothing)
    solve_path = measure_call() do
        reset!()
        GeometricSolvers.solve(prob, x₀, method; options)
    end
    solver = GeometricSolvers.init(prob, x₀, method; options)
    # `solve!` writes the solution into `x`, which holds that of the last call afterwards
    x = similar(x₀)
    solve!_path = measure_call() do
        reset!()
        copyto!(x, x₀)
        GeometricSolvers.solve!(solver, x)
    end
    x_solve, s_solve = solve_path.result
    x_solve!, s_solve! = x, last(solve!_path.result)
    s_solve.code === GeometricSolvers.SUCCESS &&
    s_solve!.code === GeometricSolvers.SUCCESS ||
        error("a solve failed: solve returned $(s_solve.code), solve! $(s_solve!.code)")
    s_solve.iterations == s_solve!.iterations || error(
        "the two paths take $(s_solve.iterations) and $(s_solve!.iterations) Newton iterations")
    s_solve.jvp_calls == s_solve!.jvp_calls || error(
        "the two paths take $(s_solve.jvp_calls) and $(s_solve!.jvp_calls) Jacobian–vector " *
        "products")
    Δx = norm(x_solve - x_solve!)
    Δx <= tol * norm(x_solve) || error(
        "the solutions of the two paths differ by $Δx, more than tol ‖x‖ = $(tol * norm(x_solve))")
    return (; solve = solve_path, solve! = solve!_path, iterations = s_solve.iterations,
        jvp_calls = s_solve.jvp_calls, Δx)
end

# the step of the grid `ParityMidpoint` and its one Schur midpoint solve
function measure_midpoint(model, τ, nx)
    T = Float64
    pm = ParityMidpoint(model, (zero(T), one(T)), τ)
    kinetic = repeat(collect(T, model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(permutedims(pm.background), nx, 1)
    fp, fm = parity_split(pm.initial, pm.background)
    buffers = _grid_parity_midpoint_buffers(pm)
    step = measure_call(() -> _grid_parity_midpoint_step(
        pm, kinetic, F0, fp, fm, τ, buffers))

    F0v, fpv, fmv = vec(F0), vec(fp), vec(fm)
    scale = norm(F0v .+ fpv .+ fmv)
    residual!(r, x, p) = _grid_parity_midpoint_residual!(
        r, x, pm, kinetic, F0v, fpv, fmv, τ, buffers)
    jvp!(Jv, x, w, p) = _grid_parity_midpoint_jvp!(
        Jv, x, w, pm, kinetic, F0v, fmv, τ, buffers)
    method = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(;
            maxiter = 100, restart = 30, forcing = GeometricSolvers.FixedForcing(1e-3)),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(T;
        f_abstol = pm.tol * scale, f_reltol = 0, x_reltol = 0, rate_test = false,
        max_iterations = pm.max_iterations)
    solves = measure_solve(GeometricSolvers.NonlinearProblem(residual!),
        vec(_pack_even_mat(fp)), method, options, pm.tol;
        reset! = () -> fill!(buffers.x_c, T(NaN)))
    return (; step, solves, n = length(vec(_pack_even_mat(fp))), solves_per_step = 1)
end

# the step of the grid `ParitySplitting` and its one implicit midpoint solve of f⁺, after the
# first half step of f⁻
function measure_splitting(model, τ, nx)
    T = Float64
    ps = ParitySplitting(model, (zero(T), one(T)), τ)
    kinetic = repeat(collect(T, model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(ps.background; inner = nx)
    fp, fm = vec.(parity_split(ps.initial, ps.background))
    buffers = _parity_buffers(ps)
    step = measure_call(() -> _parity_step(ps, kinetic, F0, fp, fm, τ, buffers))

    fmh = _parity_fminus_step(ps, kinetic, F0, fp, fm, τ, buffers)
    scale = norm(F0 .+ fp .+ fmh)
    residual!(r, y, p) = _parity_fplus_residual!(r, y, ps, kinetic, F0, fp, fmh, τ, buffers)
    jvp!(Jv, y, w, p) = _parity_fplus_jvp!(Jv, w, ps, fmh, τ, buffers)
    method = GeometricSolvers.Newton(;
        linsolve = GeometricSolvers.GMRES(; forcing = GeometricSolvers.FixedForcing(1e-3)),
        jacobian = GeometricSolvers.JVPFunction(jvp!))
    options = GeometricSolvers.Options(
        T; f_abstol = ps.tol * scale, f_reltol = 0,
        x_reltol = 0, max_iterations = ps.max_iterations)
    solves = measure_solve(
        GeometricSolvers.NonlinearProblem(residual!), copy(fp), method, options, ps.tol)
    return (; step, solves, n = length(fp), solves_per_step = 1)
end

function main()
    # 0.1.8 is the compat floor of VlasovMethods; an older manifest measures another solver
    pkgversion(GeometricSolvers) >= v"0.1.8" || error(
        "GeometricSolvers $(pkgversion(GeometricSolvers)) is below the floor 0.1.8; " *
        "resolve the `scripts` environment again")
    nx, nv, τ = 64, 128, 0.05
    _, model = make_grid_model(Float64; nx, nv)
    results = [("ParityMidpoint", measure_midpoint(model, τ, nx)),
        ("ParitySplitting", measure_splitting(model, τ, nx))]
    for (name, r) in results
        (; step, solves) = r
        Δbytes = solves.solve.bytes - solves.solve!.bytes
        Δms = solves.solve.ms - solves.solve!.ms
        @printf("%s, %d × %d nodes, Float64, tstep = %g, %d unknowns per solve\n",
            name, nx, nv, τ, r.n)
        @printf("  step (run! buffers)  %9d bytes  %8.2f ms\n", step.bytes, step.ms)
        for (path, s) in (("solve", solves.solve), ("solve!", solves.solve!))
            @printf("  %-20s %9d bytes  %8.2f ms  %d Newton iterations  %d JVP products\n",
                path, s.bytes, s.ms, solves.iterations, solves.jvp_calls)
        end
        @printf("  ‖x_solve - x_solve!‖ = %.3g\n", solves.Δx)
        @printf("  saving per solve     %9d bytes  %8.2f ms\n", Δbytes, Δms)
        @printf("  solves per step      %d\n", r.solves_per_step)
        @printf("  saving per step      %9d bytes  %8.2f ms  (%.1f %% of the bytes, %.1f %% of the time of the step)\n",
            r.solves_per_step * Δbytes, r.solves_per_step * Δms,
            100 * r.solves_per_step * Δbytes / step.bytes,
            100 * r.solves_per_step * Δms / step.ms)
    end
    commit = readchomp(`git -C $(pkgdir(VlasovMethods)) describe --always --dirty --abbrev=8`)
    println("VlasovMethods ", commit, ", GeometricSolvers ", pkgversion(GeometricSolvers),
        ", Julia ", VERSION, ", check_bounds = ", Base.JLOptions().check_bounds,
        ", load average = ", round.(Sys.loadavg(); digits = 1))
    return results
end

main()
