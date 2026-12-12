# The Lenard–Bernstein driver: a normal-distribution particle cloud on a cubic spline basis,
# advanced by the model's own `GeometricIntegrator`, with the right-hand side and the
# distribution drawn at both ends of the run and animated over the run, and the conservation of
# the momentum and the energy and the entropy of the projection drawn against the time.
#
#   julia --project=scripts scripts/lenard_bernstein.jl [--model lb|clb|rclb] [--npart 1000] \
#       [--nknot 41] [--order 4] [--tstep 0.01] [--final-time 1.0] [--seed 2] \
#       [--runs-dir dir] [--results-dir dir]
#
# The HDF5 trajectory goes to `--runs-dir`, the figures and the animation to `--results-dir`,
# each named after the model, `<stem> = lenard_bernstein_<model>`:
#
# - `<stem>.png`, the right-hand side at `t = 0` and the projections at both ends of the run;
# - `<stem>_initial.png` and `<stem>_final.png`, the right-hand side and the projection at the
#   first and at the last time, each from `plot_velocity_projections`;
# - `<stem>_projections.gif`, the right-hand side and the projection at every time of the run,
#   ten times a second, from `animate_velocity_projections`;
# - `<stem>_conservation.png`, the relative drift of the mass, the momentum and the energy
#   (`plot_drift`), and `<stem>_entropy.png`, the entropy `S_h` of the projection (`plot_entropy`).
#
# The script also prints the largest relative drift of the momentum and of the energy and the
# entropy at both ends of the run. `LenardBernstein` conserves neither the momentum nor the
# energy, the two conservative models conserve both.
#
# `--seed` seeds the global random number generator before drawing the particles from
# `NormalDistribution`. The default seed is 2, the first seed from 1 at which all three models
# complete to `t = 1` (12 of the seeds 1 to 20 complete all three; where the projection is not
# positive at a particle, `clb` and `rclb` stop with a `DomainError`, K8).
#
# `--model` picks the collision operator: `lb` is `LenardBernstein`, `clb` the conservative
# variant that solves its two coefficients from the particle momentum and energy, and `rclb` the
# rescaled conservative variant. `clb` is the default.
#
# The basis is unconstrained at the ends (`Free()`), the one condition under which the moments of
# the spline representation equal the particles'; on a `Dirichlet()` basis the conservative
# models warn that they do not.
#
# **The defaults are dt = 0.01 over t ∈ [0, 1].** A dt = 0.1 over t ∈ [0, 10] fails for every one
# of the three models, because the particles drift out of the velocity domain and the projection
# then throws on the ones that left.

include(joinpath(@__DIR__, "options.jl"))

using Printf
using Random

using CairoMakie
using HDF5
using VlasovMethods

const MODELS = Dict("lb" => LenardBernstein, "clb" => ConservativeLenardBernstein,
    "rclb" => RescaledConservativeLenardBernstein)

const OPT = parse_arguments(ARGS; model = "clb", npart = 1000, nknot = 41, order = 4,
    tstep = 1e-2, final_time = 1.0, seed = 2)
const MODEL = choose(MODELS, "--model", OPT.model)
const TSPAN = (0.0, OPT.final_time)
const DOMAIN = (-10.0, 10.0)

Random.seed!(OPT.seed)
dist = initialize!(ParticleDistribution(1, 1, OPT.npart), NormalDistribution())
sdist = SplineDistribution(1, 1, OPT.nknot, OPT.order, DOMAIN, 0, :nothing)
model = MODEL(dist, CollisionEntropy(sdist))
integrator = VlasovMethods.GeometricIntegrator(model, TSPAN, OPT.tstep)

# The right-hand side at the initial condition, through the vector field and the parameters the
# integrator steps, evaluated before the run writes the final state back into `dist.particles.v`.
prob = integrator.equation
v₀ = dist.particles.v[1, :]
v̇₀ = zero(v₀)
prob.equation.v(v̇₀, TSPAN[1], v₀, prob.parameters)

h5file = runs_path("lenard_bernstein_" * OPT.model * ".hdf5")
run!(integrator, h5file)

@printf("lenard_bernstein: model %s, %d particles, %d knots, order %d, dt = %g, t ∈ %s, seed %d\n",
    OPT.model, OPT.npart, OPT.nknot, OPT.order, OPT.tstep, TSPAN, OPT.seed)

# `z` is `(npart, length(t))`: the velocity vector the ODE steps, one column per time in `t`.
z = h5read(h5file, "z")
t = h5read(h5file, "t")
@printf("  wrote %s (%d time slices)\n", h5file, length(t))

function save_result(name, write)
    path = results_path("lenard_bernstein_" * OPT.model * name)
    write(path)
    @printf("  wrote %s\n", path)
    return path
end

# One frame per time slice: the velocities, the right-hand side at them and the projection.
# `projection` writes into `sdist` and returns its spline, so each frame keeps a copy, and the
# entropy of the projection is read before the next slice overwrites it.
entropy = CollisionEntropy(sdist)
frames = map(eachindex(t)) do slice
    v = z[:, slice]
    v̇ = zero(v)
    prob.equation.v(v̇, t[slice], v, prob.parameters)
    f = deepcopy(projection(v, dist, sdist))
    (v = v, v̇ = v̇, f = f, df = derivative(f), title = @sprintf("t = %.2f", t[slice]),
        entropy = entropy())
end
initial, final = first(frames), last(frames)

save_result(".png",
    path -> save(path, plot_velocity_projections(v₀, v̇₀, [initial, final]; vdomain = DOMAIN)))
for (name, frame) in (("_initial.png", initial), ("_final.png", final))
    save_result(name,
        path -> save(path,
            plot_velocity_projections(frame.v, frame.v̇, [frame];
                vdomain = DOMAIN, rhs_title = "right-hand side at " * frame.title)))
end
save_result("_projections.gif",
    path -> animate_velocity_projections(path, frames; vdomain = DOMAIN))

# The mass `Σ w`, the momentum `Σ w v` and the energy `Σ w v² / 2` at each time; no step changes
# the weights.
w = dist.particles.w[1, :]
mass = fill(sum(w), length(t))
momentum = vec(sum(w .* z; dims = 1))
energy = vec(sum(w .* z .^ 2; dims = 1)) ./ 2
S = [frame.entropy for frame in frames]
relative_drift(Q) = maximum(abs.(Q .- first(Q))) / abs(first(Q))
@printf("  largest relative drift: momentum %.3e, energy %.3e\n",
    relative_drift(momentum), relative_drift(energy))
@printf("  entropy S_h: %.6e at t = %g, %.6e at t = %g\n", first(S), first(t), last(S),
    last(t))

save_result("_conservation.png",
    path -> save(path, plot_drift(t, (mass, momentum, energy))))
save_result("_entropy.png", path -> save(path, plot_entropy(t, S)))
