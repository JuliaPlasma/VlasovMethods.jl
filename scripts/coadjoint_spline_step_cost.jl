# Measure the allocation and the time of one `coadjoint_step!` and one
# `coadjoint_maxwell_step!` on a cubic `CoadjointSplineBasis`, whose potential substep solves the
# two Padé-[2/2] systems (M + c V) X = B in every Picard iteration.
#
#   julia --startup-file=no --check-bounds=auto --project=scripts scripts/coadjoint_spline_step_cost.jl [out.jls]
#
# Run it in a fresh process, and twice: the first run of a process compiles. Every step is called
# once to compile it; the least bytes of three more calls are reported, and the median time of 15
# calls. Each step continues from the state of the previous one, at τ = 0.05. BLAS runs on one
# thread. The orbitals after the last measured step go to `out.jls`, so that two trees can be
# compared.

using LinearAlgebra: BLAS
using Printf
using Serialization
using VlasovMethods

BLAS.set_num_threads(1)

const SINK = Ref{Any}(nothing)

function f0_vp(::Type{T}, L) where {T}
    k0 = 2π / L
    return (x, v) -> T((1 + 0.1 * cos(k0 * x)) * exp(-v^2 / 2) / sqrt(2π))
end

function vp_case(::Type{T}, N; rank = 8) where {T}
    L = T(4π)
    basis = CoadjointSplineBasis((zero(T), L), N, 3; hbar = T(0.1))
    d = CoadjointOrbitDistribution(basis, f0_vp(T, L); rmax = rank)
    ws = CoadjointWorkspace(d)
    step! = () -> coadjoint_step!(d, CoadjointSplitting(), ws, T(0.05))
    return step!, () -> copy(d.U), size(d.U, 2)
end

function maxwell_case(::Type{T}, N; rank = 4, Np2 = 4) where {T}
    L = T(4π)
    k0 = T(2π) / L
    basis = CoadjointSplineBasis((zero(T), L), N, 3; hbar = T(0.1))
    f0 = (x, v1, v2) -> T((1 + 0.1 * cos(k0 * x)) * exp(-(v1^2 + v2^2) / 2) / (2π))
    st = CoadjointMaxwellState(basis, f0, (T(-4), T(4)), Np2,
        x -> T(0.1) * sin(k0 * x), x -> T(-0.1) * cos(k0 * x); rmax = rank)
    method = CoadjointMaxwellSplitting(; diamagnetic = false)
    ws = CoadjointMaxwellWorkspace(st; implicit = false)
    step! = () -> coadjoint_maxwell_step!(st, method, ws, T(0.05))
    return step!, () -> copy(st.U), size(st.U, 2)
end

function measure(step!)
    step!()
    bytes = minimum(1:3) do _
        @allocated SINK[] = step!()
    end
    GC.gc()
    times = sort([@elapsed(SINK[] = step!()) for _ in 1:15])
    return bytes, 1e3 * times[8]
end

out = Dict{String, Any}()
@printf("%-8s %-8s %6s %6s %12s %12s\n", "step", "T", "N", "r", "bytes", "ms")
for (name, case, Ns) in (("vp", vp_case, (64, 256, 1024)), (
    "maxwell", maxwell_case, (64, 256)))
    for T in (Float64, Float32), N in Ns

        step!, orbitals, r = case(T, N)
        bytes, ms = measure(step!)
        @printf("%-8s %-8s %6d %6d %12d %12.3f\n", name, T, N, r, bytes, ms)
        out["$name-$T-$N"] = orbitals()
    end
end
isempty(ARGS) || serialize(ARGS[1], out)
