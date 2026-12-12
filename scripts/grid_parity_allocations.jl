# Measure the allocation and the time of one step of the grid `ParityMidpoint` and
# `ParitySplitting` on a 64 × 128 grid in Float64, at `tstep = 0.05`.
#
#   julia --startup-file=no --check-bounds=auto --project=scripts scripts/grid_parity_allocations.jl [out.jls]
#
# Run it in a fresh process. Each step is called once to compile it; the second call is
# measured for its bytes, and the median of 20 more calls for its time. A step allocates its own
# buffers, as a caller without `run!` does; the buffers that `run!` shares across its steps are
# measured too, on the current tree only. The states of the measured steps are written to
# `out.jls`, so that two trees can be compared bit for bit.

using LinearAlgebra: norm
using PoissonSolvers: FFTWBasis, Potential
using Printf
using Serialization
using VlasovMethods
using VlasovMethods: _grid_parity_midpoint_step, _parity_step, parity_split

function make_grid_model(::Type{T}; nx, nv, vmax = T(6)) where {T}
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

# the bytes of the second call of `step(args...)`, the median time of 20 more, and its result
function measure_step(step, args...)
    step(args...)
    bytes = @allocated result = step(args...)
    GC.gc()
    times = sort([@elapsed(step(args...)) for _ in 1:20])
    return (; bytes, ms = 1000 * times[10], result)
end

function measure(::Type{T}, nx, nv; τ = T(0.05)) where {T}
    dist, model = make_grid_model(T; nx, nv)
    kinetic = repeat(collect(T, dist.v) .^ 2 ./ 2; inner = nx)
    out = Dict{String, Any}()

    pm = ParityMidpoint(model, (zero(T), one(T)), τ)
    F0 = repeat(permutedims(pm.background), nx, 1)
    fp, fm = parity_split(pm.initial, pm.background)
    out["ParityMidpoint"] = measure_step(
        _grid_parity_midpoint_step, pm, kinetic, F0, fp, fm, τ)
    if isdefined(VlasovMethods, :_grid_parity_midpoint_buffers)
        buffers = VlasovMethods._grid_parity_midpoint_buffers(pm)
        out["ParityMidpoint, run! buffers"] = measure_step(
            _grid_parity_midpoint_step, pm, kinetic, F0, fp, fm, τ, buffers)
    end

    ps = ParitySplitting(model, (zero(T), one(T)), τ)
    F0s = repeat(ps.background; inner = nx)
    fps, fms = vec.(parity_split(ps.initial, ps.background))
    out["ParitySplitting"] = measure_step(_parity_step, ps, kinetic, F0s, fps, fms, τ)
    if isdefined(VlasovMethods, :_parity_buffers)
        buffers = VlasovMethods._parity_buffers(ps)
        out["ParitySplitting, run! buffers"] = measure_step(
            _parity_step, ps, kinetic, F0s, fps, fms, τ, buffers)
    end
    return out, nx * nv * sizeof(T)
end

results, state_bytes = measure(Float64, 64, 128)
for name in sort(collect(keys(results)))
    r = results[name]
    @printf("%-30s %9.2f MB  %6.1f copies of the state  %7.2f ms\n",
        name, r.bytes / 1e6, r.bytes / state_bytes, r.ms)
end
println("check_bounds = ", Base.JLOptions().check_bounds, ", VERSION = ", VERSION,
    ", load average = ", round.(Sys.loadavg(); digits = 1))
isempty(ARGS) || serialize(ARGS[1], Dict(k => v.result for (k, v) in results))
