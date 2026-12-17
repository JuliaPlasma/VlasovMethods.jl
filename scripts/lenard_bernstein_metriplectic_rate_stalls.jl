# Compares a damped fixed-point control (`β = 0.5`) against `relax_frozen` of
# `lenard_bernstein.jl` at the shifted normal's parameters (1000 particles, M = 41,
# h = 8e-4, t = 1, ν = 1, seed 1), for each bracket.
#
#   julia --startup-file=no --project=scripts scripts/lenard_bernstein_metriplectic_rate_stalls.jl
#
# The damped fixed-point control prints each step whose solve stops at the iteration cap (the
# step, the residual norm, the particle with the largest residual component and its velocity, the
# mean and standard deviation of the last iterate, and the count of particles within ±0.5 of that
# velocity). The script then calls the driver's own `relax_frozen` and checks that it stalls on
# zero steps.

module MPLB
include(joinpath(@__DIR__, "lenard_bernstein.jl"))
end

using LinearAlgebra, Printf
using .MPLB: CASES, METHODS, RATE_TEMPERATURE, RATE_FINAL_TIME, RATE_SOLVER_ITERATIONS,
             RATE_SOLVER_TOLERANCE, frozen_rhs!, temperature,
             relax_frozen, initial_distribution, with_seed, spline_distribution, nsteps,
             MetriplecticLenardBernstein, CollisionEntropy

const CASE = CASES["shifted-normal"]
const OPTIONS = CASE.paper
const DAMPED_PICARD_BETA = 0.5

function probe(initial, bracket, options)
    dist = deepcopy(initial)
    w = dist.particles.w[1, :]
    v₀ = dist.particles.v[1, :]
    n₀ = sum(w)
    u₀ = dot(w, v₀) / n₀
    T₀ = RATE_TEMPERATURE
    model = MetriplecticLenardBernstein(dist,
        CollisionEntropy(spline_distribution(options.nbasis)); ν = options.nu, bracket)
    n = nsteps(min(options.final_time, RATE_FINAL_TIME), options.tstep)
    h = options.tstep
    v = u₀ .+ (v₀ .- u₀) .* sqrt(T₀ / (2 * temperature(v₀, w)))
    v̇ = similar(v)
    r = similar(v)
    stalled, residual = 0, 0.0
    for k in 1:n
        x = copy(v)
        converged = false
        for _ in 1:RATE_SOLVER_ITERATIONS
            frozen_rhs!(v̇, (x .+ v) ./ 2, model, n₀, u₀, T₀)
            r .= v .+ h .* v̇ .- x
            converged = norm(r) ≤ RATE_SOLVER_TOLERANCE * norm(x)
            converged && break
            x .+= DAMPED_PICARD_BETA .* r
        end
        if !converged
            stalled += 1
            residual = max(residual, norm(r))
            i = argmax(abs.(r))
            μ = dot(w, x) / sum(w)
            σ = sqrt(temperature(x, w))
            near = count(y -> abs(y - x[i]) ≤ 0.5, x)
            @printf("  step %d (t = %.4f): ‖r‖ = %.4e, largest |rᵢ| = %.3e at particle %d, v = %.4f (vⁿ %.4f); mean %.4f, std %.4f; %d particles within ±0.5\n",
                k, k * h, norm(r), abs(r[i]), i, x[i], v[i], μ, σ, near)
        end
        v = x
    end
    return (; stalled, residual, n)
end

for name in ("dougherty", "jeyakumar")
    bracket = METHODS[name]
    initial = initial_distribution(with_seed(CASE.example, OPTIONS.seed), OPTIONS.npart)
    println(name)
    p = probe(initial, bracket, OPTIONS)
    d = relax_frozen(initial, bracket, OPTIONS)
    @printf("  damped Picard control: %d of %d steps stalled, largest residual %.4e\n",
        p.stalled, p.n, p.residual)
    @printf("  relax_frozen: %d stalled, largest residual %.4e\n", d.stalled, d.residual)
    p.stalled > 0 || error("$name: expected the damped Picard control to stall")
    d.stalled == 0 ||
        error("$name: expected relax_frozen to stall on 0 steps, got $(d.stalled)")
end
