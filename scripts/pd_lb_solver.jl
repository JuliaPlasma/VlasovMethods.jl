# The solver of the implicit midpoint rule of the 1D Lenard–Bernstein models at the setup of
# `pd_lb_fig11.jl`: GeometricSolvers' matrix-free Newton–GMRES, the default of
# `GeometricIntegrator(model, tspan, tstep, ImplicitMidpoint())`, against the dense Newton of
# `solver = nothing`, GeometricSolvers' Newton with a dense LU factorisation of the Jacobian.
#
#   julia --project=scripts scripts/pd_lb_solver.jl [--quick] [--npart 1000] [--nbasis 41] \
#       [--tstep 5e-3] [--final-time 1.0] [--nu 1.0] [--seed 1] [--knots tails8]
#
# For `LenardBernstein` and `ConservativeLenardBernstein` on the particles and the spline of
# `pd_lb_fig11.jl`, the script takes every step with both solvers, after a first pass that
# compiles, and prints the time per step, the storage of the integrator after the run, the largest
# and the median count of inner GMRES iterations of a Newton step, the largest residual
# `q₁ - q₀ - h f((q₀ + q₁)/2)` of a step relative to the largest velocity, and the largest
# difference of the two runs. It then compares the GMRES iteration counts that reach the relative
# residual `64 eps` on the dense Jacobian `I - (h/2) J_f` of the midpoint residual at the initial
# state, without a preconditioner and with the right Jacobi preconditioner `diag(I - (h/2) J_f)`,
# which GeometricSolvers does not provide. The Jacobian of each right-hand side is a diagonal plus a
# matrix of rank at most `M + 2` for `M` basis functions, so a preconditioner that removed the
# diagonal part would bound the count by `M + 3`; the Jacobi preconditioner takes the whole
# diagonal of `J_f`, the low-rank part included, so it gives no such bound.
#
# `--quick` takes 200 particles, the step 1e-2 and the final time 0.1; its run of
# `ConservativeLenardBernstein` stops on `f_s ≤ 0` at a particle (KNOWN_ISSUES.md, K8), which the
# script prints. One run with the defaults, Julia 1.13.4 on 2026-12-09, one thread, 185 s:
# `LenardBernstein` 0.0048 s per step against 0.134 s, `ConservativeLenardBernstein` 0.0079 s
# against 0.213 s, 0.93 MiB against 31.5 MiB, at most 12 inner iterations, residuals below
# 0.64 eps for both solvers, the same states, and 12 GMRES iterations on the dense Jacobian, 10
# with the Jacobi preconditioner.

include(joinpath(@__DIR__, "pd_lb_common.jl"))
using ForwardDiff: ForwardDiff
using GeometricSolvers: GeometricSolvers
using LinearAlgebra: Diagonal, I, diag, dot, norm

const QUICK, OPT = pd_lb_options(ARGS;
    paper = (npart = 1000, nbasis = 41, tstep = 5e-3, final_time = 1.0, nu = 1.0, seed = 1,
        tolerance = 0.05, knots = "tails8"),
    quick = (npart = 200, tstep = 1e-2, final_time = 0.1))

const EXAMPLE = DoubleMaxwellian(; domain = (-5.0, 5.0), shift = 2.0, seed = OPT.seed)

function build(M; kwargs...)
    dist = initial_distribution(EXAMPLE, OPT.npart)
    sdist = velocity_distribution(OPT.knots, dist.particles.v[1, :], OPT.nbasis)
    model = M(dist, CollisionEntropy(sdist); ν = OPT.nu)
    return GeometricIntegrator(model, (0.0, OPT.final_time), OPT.tstep,
        GeometricIntegrators.Integrators.ImplicitMidpoint(); kwargs...)
end

# every step of `method`: the states, the inner GMRES counts and the time
function march(method)
    n = nsteps(OPT.final_time, OPT.tstep)
    z = zeros(length(method.equation.ics.q), n + 1)
    z[:, 1] = method.equation.ics.q
    inner = Int[]
    solver = method.integrator.solver
    step = GeometricIntegrators.GeometricIntegratorsBase.solutionstep(
        method.integrator, VlasovMethods.GeometricEquations.initialstate(method.equation))
    elapsed = @elapsed for k in 1:n
        GeometricIntegrators.reset!(step, k * OPT.tstep)
        GeometricIntegrators.integrate!(step, method.integrator)
        z[:, k + 1] = step.q
        solver.method.linsolve isa GeometricSolvers.GMRES &&
            push!(inner, GeometricSolvers.max_inner_iterations(solver))
    end
    return (; z, inner, elapsed, n)
end

# the largest residual of the implicit midpoint rule of a step, relative to the largest velocity
function residual(method, z)
    problem = method.equation
    f = zeros(size(z, 1))
    maximum(1:(size(z, 2) - 1)) do k
        problem.equation.v(f, 0.0, (z[:, k] .+ z[:, k + 1]) ./ 2, problem.parameters)
        maximum(abs, z[:, k + 1] .- z[:, k] .- OPT.tstep .* f) / maximum(abs, z[:, k + 1])
    end
end

# the GMRES iterations that reach `‖b - A x‖ ≤ tol ‖b‖` from `x = 0`, unrestarted, with modified
# Gram–Schmidt applied twice
function gmres_count(A, b; tol = 64eps())
    n = length(b)
    V = zeros(n, n + 1)
    H = zeros(n + 1, n)
    β = norm(b)
    V[:, 1] = b / β
    for j in 1:n
        w = A * V[:, j]
        for _ in 1:2, i in 1:j

            h = dot(V[:, i], w)
            H[i, j] += h
            w -= h * V[:, i]
        end
        H[j + 1, j] = norm(w)
        e₁ = zeros(j + 1)
        e₁[1] = β
        y = H[1:(j + 1), 1:j] \ e₁
        norm(H[1:(j + 1), 1:j] * y - e₁) ≤ tol * β && return j
        V[:, j + 1] = w / H[j + 1, j]
    end
    return n
end

@printf("pd_lb_solver: %s run, %d particles, M = %d, h = %g, t = %g, seed %d, %s knots\n",
    QUICK ? "quick" : "paper", OPT.npart, OPT.nbasis, OPT.tstep, OPT.final_time, OPT.seed,
    OPT.knots)

for M in (LenardBernstein, ConservativeLenardBernstein)
    local matrix_free, dense
    @printf("%s:\n", M)
    try
        for _ in 1:2   # the first pass compiles
            matrix_free = (method = build(M),)
            dense = (method = build(M; solver = nothing),)
            matrix_free = merge(matrix_free, march(matrix_free.method))
            dense = merge(dense, march(dense.method))
        end
    catch e
        # the model's own stop, on `f_s ≤ 0` at a particle or a particle outside the velocity
        # domain (KNOWN_ISSUES.md, K8), as in `relax`; the quick setup of
        # `ConservativeLenardBernstein` stops so
        e isa DomainError || rethrow()
        println("  the run stops: ", first(split(sprint(showerror, e), '\n')))
        continue
    end
    for (name, run) in (("matrix-free", matrix_free), ("dense", dense))
        @printf("  %-11s %.4f s per step, %.3f MiB, residual %.3g eps", name,
            run.elapsed / run.n, Base.summarysize(run.method.integrator) / 2^20,
            residual(run.method, run.z) / eps())
        isempty(run.inner) ||
            @printf(", inner iterations max %d, median %d", maximum(run.inner),
                sort(run.inner)[cld(end, 2)])
        println()
    end
    @printf("  largest difference of the runs: %.3g eps relative to the largest velocity\n",
        maximum(abs, matrix_free.z .- dense.z) / maximum(abs, dense.z) / eps())

    problem = matrix_free.method.equation
    q = collect(problem.ics.q)
    J = ForwardDiff.jacobian(
        x -> (y = similar(x); problem.equation.v(y, 0.0, x, problem.parameters); y), q)
    A = I - (OPT.tstep / 2) * J
    b = A * ones(length(q))
    @printf("  GMRES on I - (h/2) J_f at the initial state: %d iterations, %d with Jacobi\n",
        gmres_count(A, b), gmres_count(A / Diagonal(diag(A)), b))
end

report_time()
