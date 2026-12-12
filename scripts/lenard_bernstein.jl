# The Lenard–Bernstein driver: a normal-distribution particle cloud on a cubic spline basis,
# advanced by the model's own `GeometricIntegrator`, with the diagnostics of the run drawn as
# figures and an animation.
#
#   julia --project=scripts scripts/lenard_bernstein.jl [--model lb|clb|rclb] [--npart 1000] \
#       [--nknot 41] [--order 4] [--tstep 0.01] [--final-time 1.0] [--seed 2] [--frames 101] \
#       [--runs-dir dir] [--results-dir dir]
#
# The HDF5 trajectory `lenard_bernstein_<model>.hdf5` goes to `--runs-dir`, with the times `t`,
# the velocities `z`, one column per time, and the mass, the momentum, the energy and the entropy
# `S_h`. The figures and the animation of `save_collision_diagnostics` in
# `collision_diagnostics.jl`, with the stem `lenard_bernstein_<model>`, go to `--results-dir`,
# the figures as PNG: the initial and the final distribution, the right-hand side and the
# projection at the first and the last time, their animation over `--frames` evenly spaced times,
# the relative drift of the mass, the momentum and the energy, and the entropy on a linear and
# its relative change on a logarithmic axis. `lenard_bernstein_metriplectic.jl` writes the same
# set. `LenardBernstein` conserves neither the momentum nor the energy, the two conservative
# models conserve both.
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
include(joinpath(@__DIR__, "collision_diagnostics.jl"))

using Printf
using Random

using CairoMakie
using HDF5
using VlasovMethods

const MODELS = Dict("lb" => LenardBernstein, "clb" => ConservativeLenardBernstein,
    "rclb" => RescaledConservativeLenardBernstein)

const OPT = parse_arguments(ARGS; model = "clb", npart = 1000, nknot = 41, order = 4,
    tstep = 1e-2, final_time = 1.0, seed = 2, frames = 101)
const MODEL = choose(MODELS, "--model", OPT.model)
const TSPAN = (0.0, OPT.final_time)
const DOMAIN = (-10.0, 10.0)

Random.seed!(OPT.seed)
dist = initialize!(ParticleDistribution(1, 1, OPT.npart), NormalDistribution())
sdist = SplineDistribution(1, 1, OPT.nknot, OPT.order, DOMAIN, 0, :nothing)
model = MODEL(dist, CollisionEntropy(sdist))
integrator = VlasovMethods.GeometricIntegrator(model, TSPAN, OPT.tstep)

initial = deepcopy(dist)

stem = "lenard_bernstein_" * OPT.model
h5file = runs_path(stem * ".hdf5")
run!(integrator, h5file)

@printf("lenard_bernstein: model %s, %d particles, %d knots, order %d, dt = %g, t ∈ %s, seed %d\n",
    OPT.model, OPT.npart, OPT.nknot, OPT.order, OPT.tstep, TSPAN, OPT.seed)

# `z` is `(npart, length(t))`: the velocity vector the ODE steps, one column per time in `t`.
z = h5read(h5file, "z")
t = h5read(h5file, "t")
d = diagnostics(z, dist, sdist)
h5open(h5file, "r+") do file
    for (key, value) in pairs(d)
        file[String(key)] = value
    end
end
@printf("  wrote %s (%d time slices)\n", h5file, length(t))

# The right-hand side through the vector field and the parameters that the integrator steps.
prob = integrator.equation
save_collision_diagnostics(stem, "png",
    (; t, z, initial, final = dist, sdist, diagnostics = d);
    rhs! = (v̇, t, v) -> prob.equation.v(v̇, t, v, prob.parameters),
    xdomain = NormalDistribution().domain, vdomain = DOMAIN, nframes = OPT.frames)
