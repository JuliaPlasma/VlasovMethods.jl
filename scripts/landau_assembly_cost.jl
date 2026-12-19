# Measure the bytes and the time of `compute_L!` of `Landau`, of `entropy_value` of
# `PairwiseLandau` and of one `discrete_gradient_step!` with the `GonzalezGradient`, in Float64,
# on the pairwise fixture of `test/helpers/pairwise_landau.jl`: 144 particles on quadratic
# splines of 8 × 8 cells of [-4, 4]², γ = -3. `Landau` takes the particles and the spline
# distribution of a second copy of the fixture.
#
#   julia --startup-file=no --project=scripts scripts/landau_assembly_cost.jl
#
# or, without the environment of `scripts/`, in the test environment of the package:
#
#   julia --startup-file=no --project=. -e 'using TestEnv; TestEnv.activate();
#       include("scripts/landau_assembly_cost.jl")'
#
# Run it in a fresh process. Each call runs once to compile it; the bytes of the next call are
# its bytes, and the median of 20 more calls, after `GC.gc()`, its time. Every step starts from
# the state of the fixture, copied back outside the measurement. The bytes are the firm number;
# the time depends on the load of the machine, which the last line prints with the commit of
# VlasovMethods and the version of Julia.

using LinearAlgebra: BLAS
using ParticleMethods: ParticleList
using SimpleSplines: BSplineBasis, UniformMesh, Free, TensorProductBasis,
                     TensorProductQuadrature
using StableRNGs: StableRNG
using Statistics: median
using VlasovMethods

include(joinpath(@__DIR__, "..", "test", "helpers", "pairwise_landau.jl"))

BLAS.set_num_threads(1)

# The bytes of one warm call of `f()`, and the median time in ms of 20 calls after `GC.gc()`,
# each after `reset()`, outside the measurement.
function measure(f::F, reset::R) where {F, R}
    reset()
    f()
    reset()
    bytes = @allocated f()
    GC.gc()
    times = map(1:20) do _
        reset()
        @elapsed f()
    end
    return bytes, 1e3 * median(times)
end

function main()
    pairwise = fixture(Float64)
    v = pairwise.distribution.particles.v
    v0 = copy(v)
    second = fixture(Float64)
    landau = Landau(second.distribution, second.entropy)
    cache = landau.cache[Float64]
    projection(landau.distribution.particles.v, landau.distribution, cache.sdist)

    no_reset = () -> nothing
    reset_state = () -> copyto!(v, v0)
    cases = (
        ("compute_L! (Landau)",
            () -> VM.compute_L!(cache.L, cache.sdist, landau), no_reset),
        ("entropy_value (PairwiseLandau)",
            () -> VM.entropy_value(v0, pairwise), no_reset),
        ("discrete_gradient_step! (Gonzalez)",
            () -> discrete_gradient_step!(pairwise, 2e-3; abstol = 1e-12,
                gradient = GonzalezGradient()), reset_state))

    println("pairwise fixture: N = ", size(v0, 2), ", M = ", length(cache.sdist), ", Q = ",
        length(cache.s))
    for (name, f, reset) in cases
        bytes, ms = measure(f, reset)
        println(
            rpad(name, 38), lpad(bytes, 10), " bytes  ", lpad(round(ms; digits = 3), 9), " ms")
    end
    reset_state()
    r = discrete_gradient_step!(pairwise, 2e-3; abstol = 1e-12, gradient = GonzalezGradient())
    println("the Gonzalez step evaluates its residual ", r.iterations, " times")
    return nothing
end

main()

# an export of the tree, such as `git archive`, has no commit
root = pkgdir(VlasovMethods)
commit = ispath(joinpath(root, ".git")) ?
         readchomp(`git -C $root describe --always --dirty --abbrev=8`) :
         "of no git checkout, at $root"
println("VlasovMethods ", commit, ", VERSION = ", VERSION, ", check_bounds = ",
    Base.JLOptions().check_bounds, ", BLAS threads = ", BLAS.get_num_threads(),
    ", load average = ", round.(Sys.loadavg(); digits = 1))
