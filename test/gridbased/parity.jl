# The parity split and merge, the grading of the grid model's bracket term, and the
# construction, the runs and the output of `ParitySplitting`. The long runs, energy over 10⁴
# steps and the order, are in `test/verification/parity.jl`.
#
# `H = hx hv Σ f v²/2 + (hx/2) ρᵀ ϕ`, with `ϕ` the backend's field for `ρ = hv Σⱼ f`, is computed
# here and not in `src`, and `P(f, h) = poisson_apply(Arakawa(nx, nv, hx, hv), f, h) / (hx hv)` is
# the grid model's bracket term, written out from GeometricBrackets.

using GeometricBrackets: Arakawa, poisson_apply
import GeometricSolvers
import HDF5
using HDF5: h5open, h5read
using LinearAlgebra: dot, norm
using PoissonSolvers: FFTWBasis, Potential, solve
using Random: Xoshiro
using Test
using VlasovMethods

include("../helpers/allocations.jl")

open_hdf5_files() = HDF5.API.h5f_get_obj_count(HDF5.API.H5F_OBJ_ALL, HDF5.API.H5F_OBJ_FILE)

# `make_grid_model` and `grid_splitting_step_args`
include(joinpath(@__DIR__, "..", "..", "scripts", "grid_parity_common.jl"))

# standard-normal draws in Float64, rounded to T
draw(rng, T, dims...) = T.(randn(rng, dims...))

# the Maxwellian e^{-v²/2}/√(2π) at the nodes `v`
maxwellian(T, v) = exp.(-v .^ 2 ./ 2) ./ sqrt(T(2π))

# The grid model on x ∈ [0, 4π) with 16 nodes and v ∈ `vd` with `nv` nodes, at the values
# `shape(x, v)`, by default the perturbed Maxwellian (1 + 0.2 cos(x/2)) e^{-v²/2}/√(2π).
function grid_model(T, nv = 32; vd = (-T(7.5), T(7.5)),
        shape = (x, v) -> (1 + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)))
    xd = (zero(T), T(4π))
    dist = GridDistribution(zeros(T, 16, nv), xd, T.(vd))
    dist.values .= shape.(dist.x, dist.v')
    return VlasovPoisson(dist, Potential(FFTWBasis(xd, 16)))
end

# the grid model's bracket term on the grid of `dist`
function bracket(dist)
    nx, nv = size(dist.values)
    hx, hv = step(dist.x), step(dist.v)
    a = Arakawa(nx, nv, hx, hv)
    return (f, h) -> reshape(poisson_apply(a, vec(f), vec(h)), nx, nv) ./ (hx * hv)
end

function energy(model, F)
    dist = model.distribution
    hx, hv = step(dist.x), step(dist.v)
    ρ = hv .* vec(sum(F; dims = 2))
    return hx * hv * sum(F .* (dist.v' .^ 2 ./ 2)) +
           (hx / 2) * dot(ρ, solve(model.potential.solver, ρ))
end

# `z`, `t` and the returned distribution of `run!(method, file)` on a new file
function run_file(method)
    mktempdir() do dir
        file = joinpath(dir, "run.h5")
        dist = run!(method, file)
        return h5read(file, "z"), h5read(file, "t"), dist
    end
end

# the exception that `f()` throws, or `nothing`
function thrown(f)
    try
        f()
    catch e
        return e
    end
    return nothing
end

@testset "parity: the parts have their parities, $T, nv = $nv" for T in (Float32, Float64),
    nv in (32, 33)

    rng = Xoshiro(1)
    f = draw(rng, T, 16, nv)
    g = draw(rng, T, nv)
    f0 = (g .+ reverse(g)) ./ 2
    fp, fm = parity_split(f, f0)
    @test eltype(fp) == eltype(fm) == T
    @test size(fp) == size(fm) == size(f)
    @test fm[:, end:-1:1] == -fm
    @test fp[:, end:-1:1] == fp
    @test norm(fm) > 0 && norm(fp) > 0
    isodd(nv) && @test all(iszero, fm[:, (nv + 1) ÷ 2])
end

@testset "round-trip: the merge inverts the split, $T, nv = $nv" for T in (Float32, Float64),
    nv in (32, 33)

    rng = Xoshiro(2)
    for _ in 1:5
        f = draw(rng, T, 16, nv)
        g = draw(rng, T, nv)
        f0 = (g .+ reverse(g)) ./ 2
        merged = parity_merge(f0, parity_split(f, f0)...)
        @test eltype(merged) == T
        @test maximum(abs, merged .- f) ≤ 4 * eps(T) * maximum(abs, f)
    end
end

@testset "parity_split: a background of the wrong length" for T in (Float32, Float64)
    f = zeros(T, 16, 32)
    guard = r"^DimensionMismatch: parity_split takes a background of size\(f, 2\) = 32 values"
    @test_throws guard parity_split(f, zeros(T, 31))
    @test_throws guard parity_split(f, zeros(T, 33))
    # a single value would broadcast over every column
    @test_throws guard parity_split(f, zeros(T, 1))
end

@testset "parity_merge: parts and a background of the wrong size" for T in (Float32, Float64)
    fp, fm, f0 = zeros(T, 16, 32), zeros(T, 16, 32), zeros(T, 32)
    guard = r"^DimensionMismatch: parity_merge takes two parts of one size and a background"
    # each of these but the last would broadcast without the size check
    @test_throws guard parity_merge(f0, fp, fm[:, 1:1])
    @test_throws guard parity_merge(f0, fp[1:1, :], fm)
    @test_throws guard parity_merge(f0[1:1], fp, fm)
    @test_throws guard parity_merge(f0[1:31], fp, fm)
end

@testset "parity_split: values at floatmax(T), $T" for T in (Float32, Float64)
    # (a ± b)/2 overflows for |a ± b| > floatmax(T); a/2 ± b/2 does not
    rng = Xoshiro(4)
    nv = 32
    f = draw(rng, T, 16, nv)
    g = draw(rng, T, nv)
    f0 = (g .+ reverse(g)) ./ 2
    # opposite signs at mirrored nodes reach f⁻, equal signs reach f⁺
    f[1, 3], f[1, nv - 2] = floatmax(T), -floatmax(T)
    f[2, 5], f[2, nv - 4] = floatmax(T), floatmax(T)
    fp, fm = parity_split(f, f0)
    @test eltype(fp) == eltype(fm) == T
    @test all(isfinite, fp) && all(isfinite, fm)
    merged = parity_merge(f0, fp, fm)
    @test eltype(merged) == T
    @test all(isfinite, merged)
    @test maximum(abs, merged .- f) ≤ 4 * eps(T) * maximum(abs, f)
    # the rows without a value at floatmax(T) to the bound of the round-trip testset
    rows = 3:16
    @test maximum(abs, merged[rows, :] .- f[rows, :]) ≤
          4 * eps(T) * maximum(abs, f[rows, :])
end

@testset "parity_split: a background of another element type" begin
    rng = Xoshiro(5)
    f = draw(rng, Float32, 16, 32)
    g = randn(rng, 32)
    f0 = (g .+ reverse(g)) ./ 2
    fp, fm = parity_split(f, f0)
    @test eltype(fp) == eltype(fm) == Float32
    merged = parity_merge(Float32.(f0), fp, fm)
    @test eltype(merged) == Float32
    @test isapprox(merged, f; rtol = 8 * eps(Float32))
end

@testset "grading: J(even, even) is odd, $T, nv = $nv" for T in (Float32, Float64),
    nv in (32, 33)

    dist = grid_model(T, nv).distribution
    P = bracket(dist)
    rng = Xoshiro(3)
    z = zeros(T, nv)
    a = parity_split(draw(rng, T, 16, nv), z)[1]
    b = parity_split(draw(rng, T, 16, nv), z)[1]
    c = parity_split(draw(rng, T, 16, nv), z)[2]
    Pab, Pcb = P(a, b), P(c, b)
    @test eltype(Pab) == eltype(Pcb) == T
    @test norm(Pab) > 0 && norm(Pcb) > 0
    # P(even, even) is odd: its even part vanishes; P(odd, even) is even: its odd part vanishes
    @test norm(parity_split(Pab, z)[1]) ≤ 64 * eps(T) * norm(Pab)
    @test norm(parity_split(Pcb, z)[2]) ≤ 64 * eps(T) * norm(Pcb)
end

@testset "construction: the checks of ParitySplitting, $T" for T in (Float32, Float64)
    model = grid_model(T)
    v = collect(model.distribution.v)
    M = maxwellian(T, v)

    # a v-grid that is not symmetric
    @test thrown(() -> ParitySplitting(grid_model(T; vd = (-5, 6)), (0, 1), 0.1)) isa
          ArgumentError
    # an end node 100 eps off its mirror is outside the bound of 10 eps
    vd = (-T(7.5), T(7.5) * (1 + 100 * eps(T)))
    @test thrown(() -> ParitySplitting(grid_model(T; vd), (0, 1), 0.1)) isa ArgumentError

    # a background that is not even, one that depends on x, one of the wrong length
    @test thrown(() -> ParitySplitting(model, (0, 1), 0.1;
        background = M .* (1 .+ T(0.1) .* v))) isa ArgumentError
    # the peak value 100 eps off its mirror is outside the bound of 10 eps of the largest value
    j = argmax(M)
    b = copy(M)
    b[j] *= 1 + 100 * eps(T)
    @test thrown(() -> ParitySplitting(model, (0, 1), 0.1; background = b)) isa
          ArgumentError
    # 2 eps off is inside the bound, and the stored background is symmetrised
    b = copy(M)
    b[j] *= 1 + 2 * eps(T)
    @test b != reverse(b)
    f0 = ParitySplitting(model, (0, 1), 0.1; background = b).background
    @test f0 == reverse(f0)
    @test eltype(f0) == T
    x = collect(model.distribution.x)
    e = thrown(() -> ParitySplitting(model, (0, 1), 0.1;
        background = (1 .+ T(0.2) .* cos.(x ./ 2)) .* M'))
    @test e isa ArgumentError && occursin("function of v", e.msg)
    @test thrown(() -> ParitySplitting(model, (0, 1), 0.1; background = M[1:(end - 1)])) isa
          DimensionMismatch
    @test thrown(() -> ParitySplitting(model, (0, 1), 0.1; background = 1)) isa
          ArgumentError

    # non-finite input, each with a message that names it
    for bad in (T(NaN), T(Inf))
        m = grid_model(T)
        m.distribution.values[3, 5] = bad
        e = thrown(() -> ParitySplitting(m, (0, 1), 0.1))
        @test e isa ArgumentError && occursin("finite", e.msg)
    end
    b = copy(M)
    b[4] = T(NaN)
    e = thrown(() -> ParitySplitting(model, (0, 1), 0.1; background = b))
    @test e isa ArgumentError && occursin("finite", e.msg)

    # the messages of these checks name the parity splitting
    @test_throws r"^ArgumentError: the parity splitting needs a velocity grid symmetric about 0; got v from " ParitySplitting(
        grid_model(T; vd = (-5, 6)), (0, 1), 0.1)
    @test_throws r"^ArgumentError: the initial values and the background of the parity splitting must be finite$" ParitySplitting(
        model, (0, 1), 0.1; background = b)
    @test_throws r"^ArgumentError: the background f0 of the parity splitting is not even in v$" ParitySplitting(
        model, (0, 1), 0.1; background = M .* (1 .+ T(0.1) .* v))

    # the step, the time span, the tolerance and the iterations
    # 1e39 is finite in Float64 and overflows to Inf in Float32
    tsteps_bad = T === Float32 ? (-0.1, 0, NaN, Inf, -Inf, 1e39, true, false) :
                 (-0.1, 0, NaN, Inf, -Inf, true, false)
    for τ in tsteps_bad
        @test_throws r"^ArgumentError: the step tstep is not finite and positive" ParitySplitting(
            model, (0, 1), τ)
    end
    tspans_bad = T === Float32 ?
                 ((0, NaN), (Inf, 1), (-Inf, 1), (0, 1e39), (), (0,), (0, 1, 2), ("a", 1),
        (0, "b"), (false, true), (0, true), (false, 1)) :
                 ((0, NaN), (Inf, 1), (-Inf, 1), (), (0,), (0, 1, 2), ("a", 1), (0, "b"),
        (false, true), (0, true), (false, 1))
    for tspan in tspans_bad
        @test_throws r"^ArgumentError: the time span tspan is not two finite times" ParitySplitting(
            model, tspan, 0.1)
    end
    # a span that runs backward is refused by a check of the constructor, which does not rely on
    # the time grid of `run!`; a span of equal endpoints is accepted
    @test_throws r"^ArgumentError: the time span tspan does not point forward" ParitySplitting(
        model, (1, 0), 0.1)
    @test ParitySplitting(model, (1, 1), 0.1).tspan === (T(1), T(1))
    # a zero background is even, at the edge of the evenness bound
    @test ParitySplitting(model, (0, 1), 0.1; background = zeros(T, 32)).background ==
          zeros(T, 32)
    # the evenness bound takes the largest absolute value, so a negative even background is accepted
    f0_neg = ParitySplitting(model, (0, 1), 0.1; background = -M).background
    @test eltype(f0_neg) === T
    @test f0_neg == -M
    # a step count that does not fit an `Int` throws at construction, in the time grid of `run!`
    @test_throws r"^InexactError:" ParitySplitting(model, (0, 1), floatmin(T))
    tols_bad = T === Float32 ? (-eps(T), NaN, Inf, -Inf, 1e39, true, false) :
               (-eps(T), NaN, Inf, -Inf, true, false)
    for tol in tols_bad
        @test_throws r"^ArgumentError: the tolerance tol is not finite and non-negative" ParitySplitting(
            model, (0, 1), 0.1; tol)
    end
    # the solver stores the iterations as an Int32
    for max_iterations in (-1, Int(typemax(Int32)) + 1, true, false)
        @test_throws r"^ArgumentError: max_iterations is not between 0 and typemax\(Int32\)" ParitySplitting(
            model, (0, 1), 0.1; max_iterations)
    end

    # the edges that are accepted: a zero tolerance, no iteration, max Int32 iterations,
    # an odd nv, an even background
    m_tol0 = ParitySplitting(model, (0, 1), 0.1; tol = 0)
    @test m_tol0 isa VlasovMethods.VlasovMethod
    @test m_tol0.tspan === (zero(T), one(T)) && m_tol0.tstep === T(0.1)
    @test m_tol0.tol === zero(T) && m_tol0.max_iterations === 10
    @test ParitySplitting(model, (0, 1), 0.1; max_iterations = 0).max_iterations === 0
    @test ParitySplitting(
        model, (0, 1), 0.1; max_iterations = typemax(Int32)).max_iterations ===
          Int(typemax(Int32))
    @test ParitySplitting(model, (0, 1), 0.1; max_iterations = Int32(5)).max_iterations ===
          5
    @test ParitySplitting(grid_model(T, 33), (0, 1), 0.1) isa ParitySplitting
    @test ParitySplitting(model, (0, 1), 0.1; background = M) isa ParitySplitting
    @test ParitySplitting(model, (0, 1), 0.1; background = Float64.(M)) isa ParitySplitting
end

@testset "construction: a background and values at floatmax(T), $T" for T in (Float32, Float64)
    # the symmetrisation halves before it adds, and the default background divides by 2nx before
    # it sums, so neither overflows
    model = grid_model(T)
    nx, nv = size(model.distribution.values)
    b = fill(floatmax(T), nv)
    f0 = ParitySplitting(model, (0, 1), 0.1; background = b).background
    @test eltype(f0) == T
    @test all(isfinite, f0)
    @test isapprox(f0, b; rtol = 8 * eps(T))

    # a column pair at floatmax(T) in one row, with the default background
    model.distribution.values[1, 3] = floatmax(T)
    model.distribution.values[1, nv - 2] = floatmax(T)
    f0 = ParitySplitting(model, (0, 1), 0.1).background
    @test eltype(f0) == T
    @test all(isfinite, f0)
    @test f0 == reverse(f0)
    @test isapprox(f0[3], floatmax(T) / nx; rtol = 8 * eps(T))

    # two rows at floatmax(T) in a column and its mirror: the even part of the column sums past
    # floatmax(T), its x-mean does not; the reference mean is taken in BigFloat
    for nv in (32, 33)
        model = grid_model(T, nv)
        f = model.distribution.values
        f[1:2, 3] .= floatmax(T)
        f[1:2, nv - 2] .= floatmax(T)
        @test all(isfinite, f)
        g = copy(f)
        f0 = ParitySplitting(model, (0, 1), 0.1).background
        @test eltype(f0) == T
        @test all(isfinite, f0)
        @test f0 == reverse(f0)
        mean = T.(vec(sum(big.(g) .+ big.(g[:, end:-1:1]); dims = 1)) ./ (2 * nx))
        @test isapprox(f0, mean; rtol = 8 * eps(T))
    end
end

@testset "construction: the default background of a state with an odd part, $T" for T in (Float32,
    Float64)
    shape = (x, v) -> (1 + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) / sqrt(T(2π)) *
                      (1 + T(0.3) * v)
    model = grid_model(T; shape)
    f = copy(model.distribution.values)
    nx = size(f, 1)
    z, = run_file(ParitySplitting(model, (0, 0.1), 0.1))
    f0 = vec(sum((f .+ f[:, end:-1:1]) ./ 2; dims = 1)) ./ nx
    model.distribution.values .= f
    zf0, = run_file(ParitySplitting(model, (0, 0.1), 0.1; background = f0))
    @test size(z) == (16 * 32, 2)
    @test eltype(z) == T
    @test maximum(abs, z .- zf0) ≤ 8 * eps(T) * maximum(abs, z)
    # the step changes the state, so the comparison is not the one of two initial states
    @test maximum(abs, z[:, 2] .- z[:, 1]) > 1000 * eps(T) * maximum(abs, z)
end

@testset "f⁺ solve: the JVP is the derivative of the residual, $T" for T in (Float32, Float64)
    # The residual is affine in y, so F(y + w) - F(y) is its derivative applied to w, to round-off.
    model = grid_model(T; shape = (x, v) -> (1 + T(0.2) * cos(x / 2)) *
                                            exp(-(v - 1)^2 / 2) / sqrt(T(2π)))
    nx, nv = size(model.distribution.values)
    τ = T(0.1)
    m = ParitySplitting(model, (0, 1), τ)
    kinetic = repeat(collect(model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(m.background; inner = nx)
    fp, fm = vec.(parity_split(m.initial, m.background))
    fm = VlasovMethods._parity_fminus_step(m, kinetic, F0, fp, fm, τ)
    rng = Xoshiro(6)
    y, w = draw(rng, T, nx * nv), draw(rng, T, nx * nv)
    F(y) = VlasovMethods._parity_fplus_residual!(similar(y), y, m, kinetic, F0, fp, fm, τ)
    Jw = VlasovMethods._parity_fplus_jvp!(similar(w), w, m, fm, τ)
    @test eltype(Jw) == eltype(F(y)) == T
    # the P term of the derivative is not negligible against the bound
    @test norm(Jw .- w) > 1000 * 16 * eps(T) * (norm(F(y .+ w)) + norm(F(y)))
    @test norm(Jw .- (F(y .+ w) .- F(y))) ≤ 16 * eps(T) * (norm(F(y .+ w)) + norm(F(y)))
end

@testset "f⁺ solve: the residual and the JVP allocate nothing on the step buffers, $T" for T in (
    Float32, Float64)
    model = grid_model(T; shape = (x, v) -> (1 + T(0.2) * cos(x / 2)) *
                                            exp(-(v - 1)^2 / 2) / sqrt(T(2π)))
    nx, nv = size(model.distribution.values)
    τ = T(0.1)
    m = ParitySplitting(model, (0, 1), τ)
    kinetic = repeat(collect(model.distribution.v) .^ 2 ./ 2; inner = nx)
    F0 = repeat(m.background; inner = nx)
    fp, fm = vec.(parity_split(m.initial, m.background))
    buffers = VlasovMethods._parity_buffers(m)
    rng = Xoshiro(7)
    y, w = draw(rng, T, nx * nv), draw(rng, T, nx * nv)
    r, Jw = similar(y), similar(w)
    @test min_allocated(VlasovMethods._parity_fplus_residual!,
        r, y, m, kinetic, F0, fp, fm, τ, buffers) == 0
    @test min_allocated(VlasovMethods._parity_fplus_jvp!, Jw, w, m, fm, τ, buffers) == 0
    # the shared buffers give the values of fresh ones
    @test r ==
          VlasovMethods._parity_fplus_residual!(similar(y), y, m, kinetic, F0, fp, fm, τ)
    @test Jw == VlasovMethods._parity_fplus_jvp!(similar(w), w, m, fm, τ)
end

@testset "stationary: a homogeneous state, $T" for T in (Float32, Float64)
    model = grid_model(T; shape = (x, v) -> exp(-v^2 / 2) / sqrt(T(2π)))
    f = copy(model.distribution.values)
    z, = run_file(ParitySplitting(model, (0, 1), 0.1))
    @test size(z) == (16 * 32, 11)
    @test eltype(z) == T
    @test maximum(abs, z .- vec(f)) ≤ 64 * eps(T) * maximum(f)
end

@testset "odd nv: energy over 40 steps, nv = 33, $T" for T in (Float32, Float64)
    model = grid_model(T, 33)
    nx, nv = size(model.distribution.values)
    z, = run_file(ParitySplitting(model, (0, 2), 0.05))
    @test size(z) == (nx * nv, 41)
    @test eltype(z) == T
    H = [energy(model, reshape(z[:, n], nx, nv)) for n in axes(z, 2)]
    @test eltype(H) == T
    @test maximum(abs, H .- H[1]) / abs(H[1]) ≤ (T == Float64 ? 1e-12 : 1e-4)
end

@testset "failure: a solve that does not converge, $T" for T in (Float32, Float64)
    model = grid_model(T)
    f = copy(model.distribution.values)
    method = ParitySplitting(model, (0, 1), 0.05; max_iterations = 0)
    mktempdir() do dir
        file = joinpath(dir, "run.h5")
        GC.gc()
        GC.enable(false)
        before_handles = open_hdf5_files()
        e, after_handles = try
            err = thrown(() -> run!(method, file))
            (err, open_hdf5_files())
        finally
            GC.enable(true)
        end
        @test after_handles == before_handles
        @test e isa ErrorException
        @test occursin("MAXITERS", e.msg) && occursin("‖F‖", e.msg) &&
              occursin("iterations", e.msg)
        # the file is closed: it opens again, for reading and for writing
        @test h5open(h5 -> haskey(h5, "z"), file, "r")
        @test h5open(h5 -> true, file, "w")
    end
    @test model.distribution.values == f
end

@testset "failure: the step test of the solve is off, $T" for T in (Float32, Float64)
    # With tol = 0 the residual test is not met, so the solve takes every one of its
    # max_iterations steps; a step test would end it earlier, as STALLED.
    model = grid_model(T)
    method = ParitySplitting(model, (0, 0.05), 0.05; tol = 0, max_iterations = 10)
    e = mktempdir(dir -> thrown(() -> run!(method, joinpath(dir, "run.h5"))))
    @test e isa ErrorException
    @test occursin("MAXITERS", e.msg) && occursin("after 10 iterations", e.msg)
end

@testset "run: the time grid, the layout and the precision, $T" for T in (Float32, Float64)
    model = grid_model(T)
    f = copy(model.distribution.values)
    method = ParitySplitting(model, (0.0, 1.0), 0.3)
    z, t, dist = run_file(method)
    @test size(z) == (16 * 32, 4)
    @test t == collect(T(0):T(0.3):T(1))
    @test eltype(z) == eltype(t) == eltype(dist.values) == T
    @test dist === model.distribution
    @test maximum(abs, z[:, 1] .- vec(f)) ≤ 4 * eps(T) * maximum(abs, f)
    @test vec(dist.values) == z[:, end]
    @test maximum(abs, z[:, end] .- vec(f)) > 1000 * eps(T) * maximum(abs, f)

    # zero-step run (t₁ == t₀) writes one column and one time entry and updates the distribution
    model0 = grid_model(T)
    f0 = copy(model0.distribution.values)
    method0 = ParitySplitting(model0, (1.5, 1.5), 0.1)
    model0.distribution.values .= zero(T)
    z0, t0, dist0 = run_file(method0)
    @test size(z0) == (16 * 32, 1)
    @test t0 == T[T(1.5)]
    @test eltype(z0) === T && eltype(t0) === T && eltype(dist0.values) === T
    @test dist0 === model0.distribution
    @test vec(dist0.values) == z0[:, 1]
    @test maximum(abs, z0[:, 1] .- vec(f0)) ≤ 4 * eps(T) * maximum(abs, f0)
end

@testset "run: two runs give one result, $T" for T in (Float32, Float64)
    model = grid_model(T)
    method = ParitySplitting(model, (0, 0.5), 0.1)
    z1, = run_file(method)
    z2, = run_file(method)
    @test size(z1) == (16 * 32, 6)
    @test maximum(abs, z1 .- z2) ≤ 8 * eps(T) * maximum(abs, z1)
end

@testset "run: the residual bound scales with the state, $T" for T in (Float32, Float64)
    # On a state scaled by 10⁻⁴, an absolute bound of 4 eps(T) on the residual of the f⁺ solve is
    # loose, and the energy can drift past its bound; the bound 4 eps(T) ‖F0 + f⁺ + f⁻‖₂ scales
    # with the state.
    s = T(1e-4)
    model = grid_model(T; shape = (x, v) -> s * (1 + T(0.2) * cos(x / 2)) * exp(-v^2 / 2))
    nx, nv = size(model.distribution.values)
    z, = run_file(ParitySplitting(model, (0, 2), 0.05))
    @test size(z) == (nx * nv, 41)
    @test eltype(z) == T
    H = [energy(model, reshape(z[:, n], nx, nv)) for n in axes(z, 2)]
    @test maximum(abs, z[:, end] .- z[:, 1]) > 1000 * eps(T) * maximum(abs, z)
    @test maximum(abs, H .- H[1]) / abs(H[1]) ≤ (T == Float64 ? 1e-12 : 1e-4)
end

@testset "run: an odd-dominated state, ε = $ε, $T" for T in (Float32, Float64),
    ε in (0, 1e-6)
    # The even part of (1 + 0.2 cos(x/2)) e^{-v²/2} (v + ε) is zero or small against its odd part,
    # so a residual bound in ‖F0 + f⁺‖₂ alone is below the round-off of the residual; the bound
    # in the norm of the whole state is met. At τ = 0.1 the bound in ‖F0 + f⁺‖₂ throws on step 1.
    # The energy, which depends on the even part alone, is kept to 40 steps of the bound
    # 4 eps(T) of the solve, against E = hx hv Σ |f| v²/2.
    model = grid_model(T; shape = (x, v) -> (1 + T(0.2) * cos(x / 2)) * exp(-v^2 / 2) *
                                            (v + T(ε)))
    dist = model.distribution
    nx, nv = size(dist.values)
    z, = run_file(ParitySplitting(model, (0, 4), 0.1))
    @test size(z) == (nx * nv, 41)
    @test eltype(z) == T
    f = reshape(z[:, 1], nx, nv)
    E = step(dist.x) * step(dist.v) * sum(abs.(f) .* (dist.v' .^ 2 ./ 2))
    H = [energy(model, reshape(z[:, n], nx, nv)) for n in axes(z, 2)]
    @test maximum(abs, H .- H[1]) ≤ 160 * eps(T) * E
    # f⁺ moves: the even part of the final state is of the size of the state
    fp, = parity_split(reshape(z[:, end], nx, nv), zeros(T, nv))
    @test norm(fp) > 0.1 * norm(f)
end

@testset "run: the tolerance reaches the solve, $T" for T in (Float32, Float64)
    # A tolerance of 1 is met by the start of each solve, so f⁺ does not move, and the state
    # differs from the converged run.
    model = grid_model(T)
    f = copy(model.distribution.values)
    z, = run_file(ParitySplitting(model, (0, 0.5), 0.1))
    model.distribution.values .= f
    zloose, = run_file(ParitySplitting(model, (0, 0.5), 0.1; tol = 1))
    @test maximum(abs, z .- zloose) > 1000 * eps(T) * maximum(abs, z)
end

@testset "f⁺ solve: buffers hold and reuse one solver, $T" for T in (Float32, Float64)
    _, model = make_grid_model(T)
    ps, kinetic, F0, fp0, fm0, τ = grid_splitting_step_args(model, T(0.1))
    buffers = VlasovMethods._parity_buffers(ps)
    @test buffers.solver isa GeometricSolvers.NonlinearSolver
    solver0 = buffers.solver

    fp1, fm1 = @inferred VlasovMethods._parity_step(ps, kinetic, F0, fp0, fm0, τ, buffers)
    @test buffers.solver === solver0
    @test eltype(fp1) === T && eltype(fm1) === T
    @test norm(fp1 .- fp0) > T(1e-3) * norm(fp0)
    fp1_saved = copy(fp1)

    # Fresh-buffer (6-argument) calls infer concretely across the solver union
    fp_fresh = @inferred VlasovMethods._parity_fplus_step(ps, kinetic, F0, fp0, fm0, τ)
    @test eltype(fp_fresh) === T
    fp_step_fresh, fm_step_fresh = @inferred VlasovMethods._parity_step(
        ps, kinetic, F0, fp0, fm0, τ)
    @test fp_step_fresh == fp1 && fm_step_fresh == fm1

    fp2, fm2 = VlasovMethods._parity_step(ps, kinetic, F0, fp1, fm1, τ, buffers)
    @test buffers.solver === solver0
    @test eltype(fp2) === T && eltype(fm2) === T
    @test norm(fp2 .- fp1) > T(1e-3) * norm(fp1)
    # the next solve does not overwrite the returned f⁺ vector
    @test fp1 == fp1_saved

    # Shared buffers with arrays of another type (view or other precision) raise
    # GeometricSolvers' ArgumentError
    OtherT = T === Float64 ? Float32 : Float64
    @test_throws r"^ArgumentError: `solve!` needs parameters of type " VlasovMethods._parity_fplus_step(
        ps, kinetic, F0, view(fp0, :), fm0, τ, buffers)
    @test_throws r"^ArgumentError: `solve!` needs parameters of type " VlasovMethods._parity_fplus_step(
        ps, kinetic, F0, OtherT.(fp0), fm0, τ, buffers)
end

@testset "f⁺ solve: step allocation on shared buffers, $T" for T in (Float32, Float64)
    _, model = make_grid_model(T; nx = 32, nv = 64)
    ps, kinetic, F0, fp, fm, τ = grid_splitting_step_args(model, T(0.05))
    buffers = VlasovMethods._parity_buffers(ps)
    b_buffers = min_allocated(VlasovMethods._parity_buffers, ps)
    b_shared = min_allocated(
        VlasovMethods._parity_step, ps, kinetic, F0, fp, fm, τ, buffers)
    b_fresh = min_allocated(VlasovMethods._parity_step, ps, kinetic, F0, fp, fm, τ)
    @test b_buffers > 0
    @test b_fresh > 0
    @test b_shared ≤ b_fresh ÷ 2
    @test b_shared ≤ b_buffers ÷ 2
end

@testset "f⁺ solve: four steps on shared vs fresh buffers, $T" for T in (Float32, Float64)
    _, model = make_grid_model(T)
    ps, kinetic, F0, fp0, fm0, τ = grid_splitting_step_args(model, T(0.1))
    buffers = VlasovMethods._parity_buffers(ps)
    fp_s, fm_s = copy(fp0), copy(fm0)
    fp_f, fm_f = copy(fp0), copy(fm0)
    fp_s_hist = Vector{Vector{T}}()
    fp_f_hist = Vector{Vector{T}}()
    for _ in 1:4
        fp_s, fm_s = VlasovMethods._parity_step(ps, kinetic, F0, fp_s, fm_s, τ, buffers)
        fp_f, fm_f = VlasovMethods._parity_step(ps, kinetic, F0, fp_f, fm_f, τ)
        @test eltype(fp_s) === T && eltype(fm_s) === T
        @test fp_s == fp_f
        @test fm_s == fm_f
        push!(fp_s_hist, fp_s)
        push!(fp_f_hist, fp_f)
    end
    for k in 1:4
        @test fp_s_hist[k] == fp_f_hist[k]
    end
    @test norm(fp_s .- fp0) > T(1e-3) * norm(fp0)
    @test norm(fm_s .- fm0) > T(1e-3) * norm(fm0)
end

@testset "f⁺ solve: mixed-precision τ converts to model precision, $T" for (T, τ_other) in (
    (Float32, 0.1), (Float64, 0.1f0))
    _, model = make_grid_model(T)
    ps, kinetic, F0, fp0, fm0, τ_T = grid_splitting_step_args(model, T(τ_other))
    buffers = VlasovMethods._parity_buffers(ps)
    solver0 = buffers.solver

    fp_ref1, fm_ref1 = VlasovMethods._parity_step(ps, kinetic, F0, fp0, fm0, τ_T)
    fp_ref2, fm_ref2 = VlasovMethods._parity_step(ps, kinetic, F0, fp_ref1, fm_ref1, τ_T)

    fp1, fm1 = @inferred VlasovMethods._parity_step(
        ps, kinetic, F0, fp0, fm0, τ_other, buffers)
    @test buffers.solver === solver0
    @test eltype(fp1) === T && eltype(fm1) === T
    @test fp1 == fp_ref1 && fm1 == fm_ref1
    @test norm(fp1 .- fp0) > T(1e-3) * norm(fp0)
    fp1_saved = copy(fp1)

    fp2, fm2 = @inferred VlasovMethods._parity_step(
        ps, kinetic, F0, fp1, fm1, τ_other, buffers)
    @test buffers.solver === solver0
    @test eltype(fp2) === T && eltype(fm2) === T
    @test fp2 == fp_ref2 && fm2 == fm_ref2
    @test norm(fp2 .- fp1) > T(1e-3) * norm(fp1)
    @test fp1 == fp1_saved

    fp_f1, fm_f1 = @inferred VlasovMethods._parity_step(ps, kinetic, F0, fp0, fm0, τ_other)
    @test eltype(fp_f1) === T && eltype(fm_f1) === T
    @test fp_f1 == fp_ref1 && fm_f1 == fm_ref1
end
