# Regenerate `test/data/lenard_bernstein_metriplectic_reference.txt`, the result of one midpoint
# step of the metriplectic Lenard–Bernstein model with `JeyakumarBracket`.
#
# The committed file holds the step of the `NonlinearSolve` NLsolve/Anderson solve at commit
# `8419ed7`. This script takes the same step with `CollisionIntegrator` and `MidpointScheme()` at
# the same absolute tolerance `abstol = 3e-16·√N`. Each solve stops at a residual of at most
# `abstol`, and the midpoint map contracts with the constant `Δt·L ≪ 1`, so the two states differ
# by at most `2·abstol / (1 − Δt·L)`, about `2·abstol`. On Julia 1.13.5 the largest difference
# from the committed file is `1.55e-15`, `0.65·abstol`, and the largest relative difference of a
# velocity `8.0e-16`, so the script reproduces the committed data; it throws where the
# difference exceeds `2·abstol`. Run it in the test environment:
#
#     julia --startup-file=no --project=<worktree> \
#         -e 'using TestEnv; TestEnv.activate("VlasovMethods"); include("test/helpers/generate_metriplectic_reference.jl")'
#
# It writes one velocity per line, `%.17e`.
using VlasovMethods
using Printf
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature, nbasis

const N = 64
const ΔT = 1e-3
const ABSTOL = 3e-16 * sqrt(N)
const DATA = joinpath(@__DIR__, "..", "data", "lenard_bernstein_metriplectic_reference.txt")

pdist = ParticleDistribution(1, 1, N)
v0 = collect(range(-2.0, 2.0; length = N))
pdist.particles.v[1, :] .= v0
pdist.particles.w[1, :] .= 1 / N

axis = BSplineBasis(UniformMesh(16, -2.0 .. 2.0), 3, Free())
sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(Float64, nbasis(axis)))
mlb = MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist); bracket = JeyakumarBracket())

integrator = CollisionIntegrator(mlb, ΔT; scheme = MidpointScheme(), abstol = ABSTOL)
step!(integrator)
vref = copy(mlb.distribution.particles.v[1, :])

if isfile(DATA)
    stored = parse.(Float64, readlines(DATA))
    difference = maximum(abs, vref .- stored)
    @printf("largest difference from the committed file: %.3e (%.3f abstol)\n",
        difference, difference / ABSTOL)
    difference ≤ 2 * ABSTOL || error(
        "the step differs from the committed file by $(difference), above 2·abstol = " *
        "$(2 * ABSTOL)")
end

open(DATA, "w") do io
    for x in vref
        @printf(io, "%.17e\n", x)
    end
end
