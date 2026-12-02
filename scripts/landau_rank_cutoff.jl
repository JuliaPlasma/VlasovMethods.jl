# Probe: the singular values of the stacked matrix K = [K₁ K₂] of `Landau` against the rank cutoff
# `√max(M, 2N) eps` of the SVD solve in `collisional_vectorfield!`, and the size of v̇ on the
# particles of the smallest weights. The particles sit on an n × n lattice of [−3.4, 3.4]², with
# the anisotropic Gaussian weights exp(−a²/1 − b²/0.6), normalised to sum 1; the spline basis has
# 16 quadratic cells per direction on [−3.5, 3.5], and K has M = 324 rows; γ = 0, ν = 1. This is the
# lattice of `scripts/landau_compare.jl`.
# Run, from the repository root:
#   julia --startup-file=no --project=scripts scripts/landau_rank_cutoff.jl
using LinearAlgebra, Printf
using VlasovMethods
const VM = VlasovMethods

function lattice(n, M1; ν = 1.0)
    pdist = ParticleDistribution(1, 2, n^2)
    axis = range(-3.4, 3.4; length = n)
    for (k, (a, b)) in enumerate(Iterators.product(axis, axis))
        pdist.particles.v[:, k] .= (a, b)
        pdist.particles.w[1, k] = exp(-a^2 / (2 * 0.5) - b^2 / (2 * 0.3))
    end
    pdist.particles.w ./= sum(pdist.particles.w)
    sdist = SplineDistribution(1, 2, M1, 3, (-3.5, 3.5))
    return Landau(pdist, CollisionEntropy(sdist); γ = 0, ν), pdist
end

for n in (20, 60)
    landau, pdist = lattice(n, 17)
    v = copy(pdist.particles.v)
    v̇ = similar(v)
    VM.collisional_vectorfield!(v̇, v, nothing, landau)
    cache = landau.cache[Float64]
    K = hcat(cache.K1, cache.K2)
    M = size(K, 1)
    s = svdvals(K)
    cutoff = sqrt(max(size(K)...)) * eps()
    w = vec(pdist.particles.w)
    speed = vec(sqrt.(sum(abs2, v̇; dims = 1)))
    i = argmax(speed)
    @printf("N = %d, M = %d: cutoff %.2e; σ_k/σ_1 for k = M−5:M:", n^2, M, cutoff)
    foreach(r -> @printf(" %.2e", r), s[(M - 5):M] ./ s[1])
    @printf("; σ_k/σ_1 above the cutoff: %d\n", count(>(cutoff * s[1]), s))
    @printf("  max |v̇_α| = %.3g at w_α = %.3g, median |v̇_α| = %.3g, Σ w_α |v̇_α| = %.3g\n",
        speed[i], w[i], sort(speed)[end ÷ 2], sum(w .* speed))
end
