# Measure the bytes and the time of one step of `LowRankParitySplitting`, with `:unweighted` and
# with `:weighted` truncation, on the spline test case of `test/lowrank/spline_parity.jl`, and of
# one `BUG` step on the full-rank grid test case of `test/lowrank/bug.jl`, in Float64.
#
#   julia --startup-file=no --project=scripts scripts/lowrank_parity_cost.jl
#
# or, without the environment of `scripts/`, in the test environment of the package:
#
#   julia --startup-file=no --project=. -e 'using TestEnv; TestEnv.activate();
#       include("scripts/lowrank_parity_cost.jl")'
#
# Run it in a fresh process. Each step runs once to compile it; the least bytes of the next 5 steps
# are its bytes, and the median of 20 more steps, after `GC.gc()`, its time. Every step starts from
# a copy of the same state, made outside the measurement. The bytes are the firm number; the time
# depends on the load of the machine, which the last line prints with the commit of VlasovMethods
# and the versions of Julia, SimpleSplines and PoissonSolvers.

using LinearAlgebra: BLAS
using PoissonSolvers: PoissonSolvers, FFTWBasis, Potential
using Random: Xoshiro, randn
using SimpleSplines: SimpleSplines, BSplineBasis, PeriodicBSplineBasis, UniformMesh, Free,
                     (..),
                     basis_values,
                     quadrature_nodes, quadrature_weights
using VlasovMethods
using VlasovMethods: LowRankFields1D1V, SplineLowRankFields1D1V

const VM = VlasovMethods

maxwellian(v) = exp(-v^2 / 2) / sqrt(2 * oftype(v, π))

# the L² projection Mv⁻¹ (∫ ψⱼ g dv)ⱼ or Mx⁻¹ (∫ φᵢ g dx)ᵢ by the quadrature `q` and the factor `U`
function project(::Type{T}, q, U, g) where {T}
    b = basis_values(q, 0) * (quadrature_weights(q) .* g.(quadrature_nodes(q)))
    return VM._mass_solve!(U, Vector{T}(b))
end

# fixture A of `test/lowrank/spline_parity.jl`: cubic splines on 16 × 29 cells of
# [0, 4π) × [−7.5, 7.5], and its rich state at the ranks (6, 6)
function parity_case(::Type{T}) where {T}
    xb = PeriodicBSplineBasis(UniformMesh(16, zero(T) .. T(4π)), 3)
    vb = BSplineBasis(UniformMesh(29, T(-7.5) .. T(7.5)), 3, Free())
    space = SplineFactorSpace(xb, vb)
    nx, nv = size(space)
    fx = project(T, space.xquadrature, space.Ux, x -> 1 + T(0.2) * cos(x / 2))
    cM = project(T, space.vquadrature, space.Uv, maxwellian)
    fv = project(T, space.vquadrature, space.Uv, v -> maxwellian(v) * (1 + T(0.3) * v))
    F = fx * fv' .+ T(0.05) .* T.(randn(Xoshiro(1), nx, nv)) .* (ones(T, nx) * cM')
    Y = LowRankParityDistribution(TensorSplineDistribution(xb, vb, F), (6, 6))
    return Y, SplineLowRankFields1D1V(space), T(1e-3)
end

# the full-rank fixture of `test/lowrank/bug.jl`: (1 + 0.3 cos(x/2)) M(v) on 64 × 64 nodes of
# [0, 4π) × [−10, 10], at rank 64
function bug_case(::Type{T}) where {T}
    xd, vd = (zero(T), T(4π)), (T(-10), T(10))
    dist = GridDistribution(zeros(T, 64, 64), xd, vd)
    dist.values .= [(1 + T(0.3) * cos(x / 2)) * maxwellian(v) for x in dist.x, v in dist.v]
    model = VlasovPoisson(dist, Potential(FFTWBasis(xd, 64)))
    Y = LowRankDistribution(dist, 64)
    return Y, LowRankFields1D1V(Y, model.work), T(0.05)
end

function copy_part(p)
    LowRankDistribution(p.space, copy(p.X), copy(p.S), copy(p.V); nfixed = p.nfixed)
end
copy_state(Y::LowRankDistribution) = copy_part(Y)
function copy_state(Y::LowRankParityDistribution)
    LowRankParityDistribution(copy(Y.f0), copy_part(Y.plus), copy_part(Y.minus))
end

# the least bytes of 5 steps and the median time of 20 more, after a step that compiles it, each
# step from a copy of Y₀
function measure(Y₀, method, field, τ)
    lowrank_step!(copy_state(Y₀), method, field, 0, τ)
    bytes = typemax(Int)
    for Y in [copy_state(Y₀) for _ in 1:5]
        bytes = min(bytes, @allocated(lowrank_step!(Y, method, field, 0, τ)))
    end
    copies = [copy_state(Y₀) for _ in 1:20]
    GC.gc()
    times = sort([@elapsed(lowrank_step!(Z, method, field, 0, τ)) for Z in copies])
    return bytes, 1000 * (times[10] + times[11]) / 2
end

T = Float64
Yp, wp, τp = parity_case(T)
Yb, wb, τb = bug_case(T)
cases = (
    ("LowRankParitySplitting, :unweighted", Yp, LowRankParitySplitting((6, 6)), wp, τp),
    ("LowRankParitySplitting, :weighted", Yp,
        LowRankParitySplitting((6, 6); truncation = :weighted), wp, τp),
    ("BUG, 64 × 64, rank 64", Yb, BUG(), wb, τb))
for (name, Y₀, method, field, τ) in cases
    bytes, ms = measure(Y₀, method, field, τ)
    println(
        rpad(name, 38), lpad(bytes, 10), " bytes  ", lpad(round(ms; digits = 3), 8), " ms")
end
# an export of the tree, such as `git archive`, has no commit
root = pkgdir(VlasovMethods)
commit = ispath(joinpath(root, ".git")) ? readchomp(`git -C $root rev-parse --short HEAD`) :
         "of no git checkout, at $root"
println("VlasovMethods ", commit, ", VERSION = ", VERSION, ", check_bounds = ",
    Base.JLOptions().check_bounds, ", BLAS threads = ", BLAS.get_num_threads(),
    ", SimpleSplines ", pkgversion(SimpleSplines), ", PoissonSolvers ",
    pkgversion(PoissonSolvers), ", load average = ", round.(Sys.loadavg(); digits = 1))
