# The helpers of `grid_parity_allocations.jl`: the grid model, the arguments of a step of the
# grid `ParityMidpoint` and `ParitySplitting`, and the measurement of one call.
#
# Every package this file loads is in `test/Project.toml` as well as in `scripts/Project.toml`, so
# `test/gridbased/parity.jl` and `test/gridbased/parity_midpoint.jl` include it for
# `make_grid_model` and the step arguments.

using PoissonSolvers: FFTWBasis, Potential
using VlasovMethods

# the distribution and the `VlasovPoisson` model on `nx × nv` nodes of `[0, 4π] × [-vmax, vmax]`,
# from a perturbed v² Maxwellian with a part odd in v
function make_grid_model(::Type{T}; nx = 12, nv = 24, vmax = T(6)) where {T}
    L = T(4π)
    basis = FFTWBasis((zero(T), L), nx)
    x = basis.xgrid[1:nx]
    v = collect(range(-vmax, vmax; length = nv))
    vals = [(one(T) + T(0.15) * cos(T(0.5) * xi)) *
            (vj^2 * exp(-vj^2 / 2) / sqrt(T(2π))) *
            (one(T) + T(0.1) * vj * sin(T(0.5) * xi))
            for xi in x, vj in v]
    dist = GridDistribution(vals, (zero(T), L), (-vmax, vmax))
    return dist, VlasovPoisson(dist, Potential(basis))
end

# the arguments `(pm, kinetic, F0, fp, fm, τ)` of a step of the grid `ParityMidpoint` from the
# initial state of `model`, with the step `τ`
function grid_midpoint_step_args(model, τ)
    T = typeof(τ)
    nx = length(model.distribution.x)
    pm = ParityMidpoint(model, (zero(T), one(T)), τ)
    kinetic = repeat(collect(T, model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(permutedims(pm.background), nx, 1)
    fp, fm = parity_split(pm.initial, pm.background)
    return pm, kinetic, F0, fp, fm, τ
end

# the arguments `(ps, kinetic, F0, fp, fm, τ)` of a step of the grid `ParitySplitting` from the
# initial state of `model`, with the step `τ`
function grid_splitting_step_args(model, τ)
    T = typeof(τ)
    nx = length(model.distribution.x)
    ps = ParitySplitting(model, (zero(T), one(T)), τ)
    kinetic = repeat(collect(T, model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(ps.background; inner = nx)
    fp, fm = vec.(parity_split(ps.initial, ps.background))
    return ps, kinetic, F0, fp, fm, τ
end

# the minimum bytes of three calls of `f()` after the first, the result of a fifth call, and the
# lower median time of 20 more, after `GC.gc()`
function measure_call(f)
    f()
    bytes = minimum(_ -> @allocated(f()), 1:3)
    result = f()
    GC.gc()
    times = sort([@elapsed(f()) for _ in 1:20])
    return (; bytes, ms = 1000 * times[10], result)
end
