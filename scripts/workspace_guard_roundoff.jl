# Probe: the round-off between a grid of a `GridFactorSpace` (a `range`, through
# `GridDistribution`) and the same grid as a `LinRange`, as the three-argument
# `LowRankFields1D1V(Arakawa(nx, nv, hx, hv), G, v)` takes it. It prints the largest difference of
# a spacing, in eps(T) relative, and of the kinetic energy v²/2 at a node, in eps(T) max(v²)/2,
# over 20000 random grids in each precision. The guard `_check_field_workspace` accepts 4 eps(T)
# relative and 8 eps(T) max(v²)/2.
# Run, from the repository root:
#   julia --startup-file=no --project=scripts scripts/workspace_guard_roundoff.jl
using Random
using VlasovMethods

Random.seed!(1)
for T in (Float64, Float32)
    wk = wh = 0.0
    for _ in 1:20000
        nx, nv = rand(2:64), rand(2:257)
        a, L = 10 * randn(), 0.1 + 20 * rand()
        v1 = -20 * rand()
        v2 = rand() < 0.5 ? -v1 : v1 + 0.1 + 40 * rand()
        a, L, v1, v2 = T.((a, L, v1, v2))
        space = GridFactorSpace(GridDistribution(zeros(T, nx, nv), (a, a + L), (v1, v2)))
        vl = LinRange(v1, v2, nv)
        hx, hv = step(LinRange(a, a + L, nx + 1)), step(vl)
        m = max(space.v[1]^2, space.v[end]^2) / 2
        dk = maximum(abs.(T.(vl .^ 2 ./ 2) .- T.(space.v .^ 2 ./ 2))) / (eps(T) * m)
        dh = max(abs(hx - step(space.x)) / (eps(T) * step(space.x)),
            abs(hv - step(space.v)) / (eps(T) * step(space.v)))
        wk, wh = max(wk, dk), max(wh, dh)
    end
    println(T, ": largest spacing difference ", round(wh; digits = 2),
        " eps(T) relative; largest kinetic difference ", round(wk; digits = 2),
        " eps(T) max(v²)/2")
end
