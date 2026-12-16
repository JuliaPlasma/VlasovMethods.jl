# Regenerate `test/data/lenard_bernstein_metriplectic_trajectory.txt`, ten midpoint steps of the
# metriplectic Lenard–Bernstein model with `JeyakumarBracket` from a seeded state.
#
# The seeded state is the lattice of cell centres of [-2, 2], one per particle, each moved by a
# draw uniform in ±1/64 from `StableRNG(20261010)`, with weights 1/N. The committed file holds
# the march of `Picard_iterate_over_particles` at commit `472dd42`. This script takes the ten
# steps with `CollisionIntegrator` and `MidpointScheme()` at the same absolute tolerance
# `abstol = 3e-16·√N`. Each step stops at a residual of at most `abstol`, the midpoint map
# contracts with the constant `Δt·L ≪ 1`, and the error of a step grows by `1 + O(Δt)` over the
# following steps, so after step `k` the two states differ by at most about `2k·abstol`. On Julia
# 1.13.5 the largest difference from the committed file over the ten steps is `1.33e-15`,
# `0.56·abstol`, and the largest relative difference of a velocity `1.4e-15`, so the script
# reproduces the committed data; it throws where step `k` differs by more than `2k·abstol`. Run
# it in the test environment:
#
#     julia --startup-file=no --project=<worktree> \
#         -e 'using TestEnv; TestEnv.activate("VlasovMethods"); include("test/helpers/generate_metriplectic_trajectory.jl")'
#
# It writes the ten states in order, one velocity per line, `%.17e`: 640 lines.
using VlasovMethods
using StableRNGs
using Printf
using SimpleSplines: BSplineBasis, UniformMesh, Free, SplineQuadrature, nbasis

const N = 64
const ΔT = 1e-3
const SEED = 20261010
const NSTEPS = 10
const ABSTOL = 3e-16 * sqrt(N)
const DATA = joinpath(@__DIR__, "..", "data", "lenard_bernstein_metriplectic_trajectory.txt")

pdist = ParticleDistribution(1, 1, N)
v0 = [-2 + (i - 0.5) * 4 / N for i in 1:N] .+ (rand(StableRNG(SEED), N) .- 0.5) ./ 32
pdist.particles.v[1, :] .= v0
pdist.particles.w[1, :] .= 1 / N

axis = BSplineBasis(UniformMesh(16, -2.0 .. 2.0), 3, Free())
sdist = SplineDistribution(1, 1, axis, SplineQuadrature(axis), zeros(Float64, nbasis(axis)))
mlb = MetriplecticLenardBernstein(pdist, CollisionEntropy(sdist); bracket = JeyakumarBracket())

integrator = CollisionIntegrator(mlb, ΔT; scheme = MidpointScheme(), abstol = ABSTOL)
states = map(1:NSTEPS) do _
    step!(integrator)
    copy(mlb.distribution.particles.v[1, :])
end

if isfile(DATA)
    stored = parse.(Float64, readlines(DATA))
    for k in 1:NSTEPS
        gap = maximum(abs, states[k] .- stored[((k - 1) * N + 1):(k * N)])
        @printf("step %2d: largest difference from the committed file %.3e (%.3f abstol)\n",
            k, gap, gap / ABSTOL)
        gap ≤ 2k * ABSTOL || error(
            "step $(k) differs from the committed file by $(gap), above " *
            "2k·abstol = $(2k * ABSTOL)")
    end
end

open(DATA, "w") do io
    for x in Iterators.flatten(states)
        @printf(io, "%.17e\n", x)
    end
end
