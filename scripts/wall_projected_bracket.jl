# Compare the two brackets of the spline Galerkin model on three 1D1V Vlasov–Poisson cases on
# 64 × 128 cubic splines: the `CyclicBracket` in the shifted gauge and the `WallProjectedBracket`.
#
#   julia --startup-file=no --check-bounds=auto --project=scripts \
#       scripts/wall_projected_bracket.jl [nonlinear_landau] [two_stream] [bump_on_tail] [tfinal]
#
# No case runs all three, and `tfinal` is 60. `GalerkinMidpoint` steps both models by τ = 0.05 to
# the tolerance 1e-12. The table holds, over the states at every fifth step, the largest changes
# of the mass M (`dM`), of the physical energy H = ∫∫ (v²/2) f + ½ ∫ (φ')² (`dH`), of the evolved
# energy (`dHe`), of C₂ = ½ ∫∫ f² (`dC2`) and of the momentum P (`dP`), relative to the initial
# values, and for P to ∫∫ |v| f of the initial state. The evolved energy is that of the model's
# gauge: H̃ = H - (V²/2) M in the row of the cyclic bracket, and H in that of the wall-projected
# one. The next columns are the largest |f(x, ±V)| at the x-quadrature nodes and the median and
# the least time of a step in milliseconds. The two models step in turn in one process, so that
# both see the same load. BLAS runs on one thread. The last column of the second row is the L²
# distance of the two final states, relative to the norm of the first.

using LinearAlgebra: BLAS
using PoissonSolvers: Potential
using Printf
using SimpleSplines: SplineQuadrature, basis_values, quadrature_nodes, quadrature_weights
using Statistics: median
using VlasovMethods

BLAS.set_num_threads(1)

maxwellian(v) = exp(-v^2 / 2) / sqrt(2π)

# (L, V, f) of a case
function setup(case)
    if case == "nonlinear_landau"
        return 4π, 6.0, (x, v) -> (1 + 0.5cos(x / 2)) * maxwellian(v)
    elseif case == "two_stream"
        return 4π, 6.0, (x, v) -> (1 + 0.05cos(x / 2)) * v^2 * maxwellian(v)
    elseif case == "bump_on_tail"
        b = BumpOnTail()
        return 2π / b.κ, 10.0,
        (x, v) -> (1 - b.ε * cos(b.κ * x)) *
                  ((1 - b.α) * maxwellian(v) + b.α / b.σ * maxwellian((v - b.v₀) / b.σ))
    end
    throw(ArgumentError("the cases are nonlinear_landau, two_stream and bump_on_tail; got $case"))
end

# one model, its state, the times of its steps and the function that takes a step
function stepper(dist, xb, tfinal; kwargs...)
    model = VlasovPoisson(dist, Potential(xb); kwargs...)
    method = GalerkinMidpoint(model, (0.0, tfinal), 0.05; tol = 1e-12, max_iterations = 30)
    ws = VlasovMethods._galerkin_midpoint_workspace(model)
    cache = VlasovMethods._midpoint_cache(method.initial)
    solver = VlasovMethods._midpoint_solver(method, ws, cache)
    A, times = copy(method.initial), Float64[]
    function step!(s)
        t = @elapsed copyto!(A, VlasovMethods._midpoint_step!(
            solver, ws, cache, method, A, s))
        push!(times, t)
    end
    return (; model, A, times, step!)
end

function run_case(case, tfinal; nx = 64, nv = 128)
    L, V, f = setup(case)
    xb = PeriodicBSplineBasis(UniformMesh(nx, 0.0 .. L), 3)
    vb = BSplineBasis(UniformMesh(nv - 3, -V .. V), 3, Free())
    dist = TensorSplineDistribution(xb, vb, f)
    qx, qv = SplineQuadrature(xb), SplineQuadrature(vb)
    X0, V0 = Matrix(basis_values(qx, 0)), Matrix(basis_values(qv, 0))
    W, v = quadrature_weights(qx) * quadrature_weights(qv)', quadrature_nodes(qv)'
    values(A) = X0' * A * V0
    # M, H, the evolved energy, C₂ and P, in the order of the columns
    function diagnostics(model, A)
        q = invariants(model, A)
        return [q.mass, q.energy, q.evolved_energy, q.l2^2 / 2, q.momentum]
    end
    wall(A) = maximum(abs, X0' * A[:, [1, end]])

    runs = (stepper(dist, xb, tfinal; energy_gauge = ShiftedKineticEnergy()),
        stepper(dist, xb, tfinal; bracket = WallProjectedBracket()))
    start = [diagnostics(r.model, dist.coefficients) for r in runs]
    speed = sum(W .* abs.(v) .* values(dist.coefficients))
    scale = [abs.([q[1:4]; speed]) for q in start]
    drift, walls = [zeros(5), zeros(5)], fill(wall(dist.coefficients), 2)
    for s in 1:round(Int, tfinal / 0.05), (i, r) in enumerate(runs)

        r.step!(s)
        s % 5 == 0 || continue
        drift[i] = max.(drift[i], abs.(diagnostics(r.model, r.A) .- start[i]) ./ scale[i])
        walls[i] = max(walls[i], wall(r.A))
    end
    distance = sqrt(sum(W .* (values(runs[2].A) .- values(runs[1].A)) .^ 2) /
                    sum(W .* values(runs[1].A) .^ 2))
    for (i, name) in enumerate(("CyclicBracket", "WallProjectedBracket"))
        @printf("%-17s %-21s %.2e  %.2e  %.2e  %.2e  %.2e  %.2e  %7.1f %7.1f  %s\n",
            case, name,
            drift[i]..., walls[i], 1e3median(runs[i].times),
            1e3minimum(runs[i].times),
            i == 1 ? "" : @sprintf("%.2e", distance))
    end
    flush(stdout)
end

function main(args)
    numbers = filter(!isnothing, tryparse.(Float64, args))
    cases = filter(a -> tryparse(Float64, a) === nothing, args)
    isempty(cases) && (cases = ["nonlinear_landau", "two_stream", "bump_on_tail"])
    foreach(setup, cases)
    @printf("%-17s %-21s %-8s  %-8s  %-8s  %-8s  %-8s  %-8s  %7s %7s  %s\n",
        "case", "bracket", "dM",
        "dH", "dHe", "dC2", "dP", "wall", "ms", "least", "distance")
    foreach(c -> run_case(c, isempty(numbers) ? 60.0 : only(numbers)), cases)
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
