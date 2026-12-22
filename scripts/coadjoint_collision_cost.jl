# Measure the cost of one warm collision step of the coadjoint-orbit method against the number of
# modes N, at rank 8 and at full rank, beside the cost of one collisionless step.
#
#   julia --startup-file=no --project=. scripts/coadjoint_collision_cost.jl [N ...]
#
# The arguments are the N of the runs at rank 8, by default 64 128 256 512 1024 2048 4096; the runs
# at full rank take N = 64 and 128. Uses public VlasovMethods names only, so the same script runs
# unchanged on any revision that has the collision step. ħ = 0.375 is fixed. Each time is the
# minimum of 20 warm steps with one BLAS thread, the bytes held are those of the collision operator
# and its workspace, and the bytes allocated are the minimum of 5 warm steps.

using LinearAlgebra: BLAS, qr
using VlasovMethods

BLAS.set_num_threads(1)

function _measure(step!::F, d, args...) where {F}
    step!(d, args...)
    bytes = minimum(@allocated(step!(d, args...)) for _ in 1:5)
    seconds = minimum(@elapsed(step!(d, args...)) for _ in 1:20)
    return bytes, seconds
end

function _report(N::Int, r::Int)
    basis = CoadjointFourierBasis((0.0, 4π), N; hbar = 0.375)
    coll = CoadjointLindbladCollision(basis; γ = 1, T_eq = 1, rmax = r)
    ws = CoadjointCollisionWorkspace(coll)
    packets = ComplexF64[cispi(2 * a * j / N) * exp(-(4 * j / N - 2)^2)
                         for j in 1:N, a in 1:r]
    d = CoadjointOrbitDistribution(basis, Matrix(qr(packets).Q), exp.(-(1:r) ./ 4))
    bytes, collision = _measure(coadjoint_collision_step!, d, coll, 0.01, ws)
    _, collisionless = _measure(
        coadjoint_step!, d, CoadjointSplitting(), CoadjointWorkspace(d), 0.01)
    held = Base.summarysize((coll, ws))
    println("N = $N, rank $r: collision $(round(1e3 * collision; sigdigits = 3)) ms, ",
        "collisionless $(round(1e3 * collisionless; sigdigits = 3)) ms, ",
        "$(round(held / 1e6; sigdigits = 3)) MB held, $bytes bytes allocated")
    return nothing
end

println("Julia $VERSION, $(Sys.cpu_info()[1].model), ",
    "load average $(round(Sys.loadavg()[1]; digits = 1))")
for N in (isempty(ARGS) ? [64, 128, 256, 512, 1024, 2048, 4096] : parse.(Int, ARGS))
    _report(N, 8)
end
for N in (64, 128)
    _report(N, N)
end
