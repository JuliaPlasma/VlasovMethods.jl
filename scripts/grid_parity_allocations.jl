# Measure the allocation and the time of one step of the grid `ParityMidpoint` and
# `ParitySplitting` on a 64 × 128 grid in Float64, at `tstep = 0.05`.
#
#   julia --startup-file=no --check-bounds=auto --project=scripts scripts/grid_parity_allocations.jl [out.jls]
#
# Run it in a fresh process. Each step is called once to compile it; the minimum over three more
# calls is measured for its bytes, and the lower median of 20 more calls, after `GC.gc()`, for its
# time. A step allocates its own buffers, as a caller without `run!` does; the buffers that `run!`
# shares across its steps are measured too, on the current tree only. The states of the measured
# steps are written to `out.jls`, so that two trees can be compared bit for bit.

using LinearAlgebra: norm
using Printf
using Serialization
using VlasovMethods
using VlasovMethods: _grid_parity_midpoint_step, _parity_step

# `make_grid_model`, `grid_midpoint_step_args`, `grid_splitting_step_args` and `measure_call`
include(joinpath(@__DIR__, "grid_parity_common.jl"))

function measure(::Type{T}, nx, nv; τ = T(0.05)) where {T}
    _, model = make_grid_model(T; nx, nv)
    out = Dict{String, Any}()

    midpoint = grid_midpoint_step_args(model, τ)
    out["ParityMidpoint"] = measure_call(() -> _grid_parity_midpoint_step(midpoint...))
    if isdefined(VlasovMethods, :_grid_parity_midpoint_buffers)
        midpoint_buffers = VlasovMethods._grid_parity_midpoint_buffers(first(midpoint))
        out["ParityMidpoint, run! buffers"] = measure_call(
            () -> _grid_parity_midpoint_step(midpoint..., midpoint_buffers))
    end

    splitting = grid_splitting_step_args(model, τ)
    out["ParitySplitting"] = measure_call(() -> _parity_step(splitting...))
    if isdefined(VlasovMethods, :_parity_buffers)
        splitting_buffers = VlasovMethods._parity_buffers(first(splitting))
        out["ParitySplitting, run! buffers"] = measure_call(
            () -> _parity_step(splitting..., splitting_buffers))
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
