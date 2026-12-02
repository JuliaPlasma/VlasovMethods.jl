# Probe: the round-off between the workspace that `LowRankFields1D1V(space, G)` builds on a
# `GridFactorSpace` (a `range`, through `GridDistribution`) and the workspace that the
# three-argument `LowRankFields1D1V(Arakawa(nx, nv, hx, hv), G, v)` builds from the same grid as a
# `LinRange`. It prints the largest difference of a spacing of the two brackets, in eps(T)
# relative, and of the kinetic energy at a node of the two workspaces, in eps(T) max(v²)/2, over
# 20000 random grids in each precision. The guard `_check_field_workspace` accepts 4 eps(T)
# relative and 8 eps(T) max(v²)/2.
# Run, from the repository root:
#   julia --startup-file=no --project=scripts scripts/workspace_guard_roundoff.jl
using Random
using VlasovMethods
using VlasovMethods: Arakawa, LowRankFields1D1V

Random.seed!(1)
for T in (Float64, Float32)
    wk = wh = 0.0
    for _ in 1:20000
        nx, nv = rand(3:64), rand(3:257)
        a, L = 10 * randn(), 0.1 + 20 * rand()
        v1 = -20 * rand()
        v2 = rand() < 0.5 ? -v1 : v1 + 0.1 + 40 * rand()
        a, L, v1, v2 = T.((a, L, v1, v2))
        G = zeros(T, nx, nx)
        space = GridFactorSpace(GridDistribution(zeros(T, nx, nv), (a, a + L), (v1, v2)))
        vl = LinRange(v1, v2, nv)
        ref = LowRankFields1D1V(space, G)
        lin = LowRankFields1D1V(
            Arakawa(nx, nv, step(LinRange(a, a + L, nx + 1)), step(vl)), G, vl)
        m = max(space.v[1]^2, space.v[end]^2) / 2
        dk = maximum(abs.(lin.kinetic .- ref.kinetic)) / (eps(T) * m)
        dh = max(abs(lin.arakawa.hx - ref.arakawa.hx) / (eps(T) * ref.arakawa.hx),
            abs(lin.arakawa.hv - ref.arakawa.hv) / (eps(T) * ref.arakawa.hv))
        wk, wh = max(wk, dk), max(wh, dh)
    end
    println(T, ": largest spacing difference ", round(wh; digits = 2),
        " eps(T) relative; largest kinetic difference ", round(wk; digits = 2),
        " eps(T) max(v²)/2")
end
