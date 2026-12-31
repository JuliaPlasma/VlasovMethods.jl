# Tests for `scripts/flow_map_sizes.jl`: the settings of its study, each method against an independent one
# at small sizes and short times, the readings against tables with known answers, and the committed tables
# against the settings and the readings. The study itself is not run here.

using FFTW: FFTW
using LinearAlgebra: BLAS, norm
using StableRNGs: StableRNG
using Test
using VlasovMethods

module FlowMapSizes
include(joinpath(@__DIR__, "..", "..", "scripts", "flow_map_sizes.jl"))
end

const S = FlowMapSizes

largest(a, b) = maximum(abs, a .- b)
problem, bump = S.PROBLEMS.landau, S.PROBLEMS.bump_on_tail

# A reference to t = 1 with density coefficients at each step, and its values at the error points.
points = S.error_points(problem, (nx = 16, nv = 128, shifts = 2))
reference = S.splitting_reference(problem, (nx = 32, nv = 256, dt = 1 / 32, K = 12), 1.0)
exact = S.history_values(reference.history, 32, problem, points)

# The bump on the tail has a density with sines.
bump_points = S.error_points(bump, (nx = 16, nv = 256, shifts = 1))
bump_reference = S.splitting_reference(bump, (nx = 32, nv = 512, dt = 0.1, K = 12), 2.0)
bump_exact = S.history_values(bump_reference.history, 20, bump, bump_points)

@testset "the settings of the sizes" begin
    @test S.SIZES == (2, 3, 4, 6, 8, 12, 16) && S.LEVELS == (0.1, 0.03, 0.01)
    @test S.PLACES == (8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256) &&
          S.RATIOS == (4, 8, 16, 32)
    @test S.MESH_STEP == 0.25 && S.HISTORY_VELOCITIES == 512 && S.ROUND_OFF == 1e-10
    @test S.PROJECTED == (nx = 256, nv = 2048, dt = 0.0625, K = 48)
    # the velocities of the label rule for each K, and the settings of each path
    for (p, nv) in zip(S.PROBLEMS,
        ((768, 1024, 1280, 1792, 2304, 3328, 4352),
            (768, 1024, 1280, 1792, 2304, 3328, 4352), (
                512, 768, 768, 1280, 1536, 2304, 2816)))
        listed = [(K, h, substeps, 4K, n ÷ part)
                  for (h, substeps, part) in ((0.25, 1, 1), (0.5, 1, 1), (1.0, 2, 1), (
            0.25, 1, 4))
                  for (K, n) in zip(S.SIZES, nv)]
        @test [(r.K, r.h, r.substeps, r.nx, r.nv) for r in S.mode_rows(p)] == listed
    end
    meshes = S.mesh_rows()
    @test length(meshes) == 36 && allunique((r.nx, r.nv) for r in meshes)
    @test all(r -> r.nv ÷ r.nx in S.RATIOS && r.nx * r.nv <= 2^18, meshes)
    @test (256, 1024) in [(r.nx, r.nv) for r in meshes] &&
          (8, 32) == (meshes[1].nx, meshes[1].nv)
end

@testset "the full history of order 4" begin
    # with one kick in a step it is the flow iteration of the other script
    strang = S.strang_step(Float64, 0.25)
    @test largest(S.full_history(problem, 4, 16, 64, strang, 1.0).force,
        S.numerical_flow_iteration(problem, 4, 16, 64, 0.25, 1.0).force) < 1e-13
    error(h) = S.relative(
        S.history_values(
            S.full_history(problem, 12, 48, 256, S.suzuki_step(Float64, h), 1.0),
            round(Int, 1 / h), problem, points), exact)
    @test 12 < error(0.5) / error(0.25) < 22 && error(0.25) < 1e-4
    H = S.full_history(bump, 8, 32, 512, S.suzuki_step(Float64, 0.25), 2.0)
    @test S.errors(S.history_values(H, 8, bump, bump_points), bump_exact, bump).charge <
          1e-3
end

@testset "the particles of order 4" begin
    d = flow_map_labels(problem.f₀, FourierModes(4pi, 8), problem.cut, 18, 64)
    x, v, w = S.positions(d), S.velocities(d), S.weights(d)
    X = S.runge_kutta(x, v, w, problem.k, 8, 1.0, 256)
    error(n) = largest(
        S.composed_particles(x, v, w, problem.k, 8, S.suzuki_step(Float64, 1 / n), n)[1], X[1])
    @test 14 < error(4) / error(8) < 18
    # the density of the labels against all modes of the reference: the modes above K count
    ρ = [1.0, 0.0, 2.0, 0.0, 0.0, 0.0]
    e = S.particle_charge_error(x, 0 .* w, problem.k, 1, ρ)
    @test e == 1
    own = S.density(x, w, problem.k, 1)
    ρ = [own[1], 0.0, 0.3, own[2], 0.0, 0.4]
    @test S.particle_charge_error(x, w, problem.k, 1, ρ) ≈ 0.5 / norm(ρ)
    @test S.label_charge_error(x, w, problem.k, 1, ρ) < 1e-14
end

@testset "the interpolation of a mesh" begin
    wave(u, n) = 1 + sin(2pi * u / n) + cos(4pi * u / n) / 3
    u = 32 .* rand(StableRNG(1), 40) .- 5
    for (interpolation, bound) in ((:splines, 1e-3), (:fourier, 1e-13))
        P = S.interpolation_matrix(interpolation, 32, u)
        @test largest(P * wave.(0:31, 32), wave.(u, 32)) < bound
        # an interpolant has the values at the nodes, on an even and on an odd number of nodes
        @test all(
            n -> largest(S.interpolation_matrix(interpolation, n, 0:(n - 1)),
                [i == j for i in 1:n, j in 1:n]) < 1e-13,
            (8, 9))
        # a shift by a moves the values to the right: the value at u comes from u - a
        f = randn(StableRNG(2), 8)
        for a in (3.0, -2.0, 0.3, -1.7)
            moved = S.irfft(S.rfft(f) .* S.shift_factors(interpolation, 8, [a])[:, 1], 8)
            @test largest(moved, S.interpolation_matrix(interpolation, 8, (0:7) .- a) * f) <
                  1e-13
            isinteger(a) && @test largest(moved, circshift(f, Int(a))) < 1e-13
        end
    end
    # the error of the cubic splines has the order 4
    error(n) = largest(
        S.interpolation_matrix(:splines, n, u .* (n / 32)) * wave.(0:(n - 1), n),
        wave.(u, 32))
    @test 14 < error(32) / error(64) < 18
    @test_throws r"^ArgumentError: shift_factor: .* got linear" S.shift_factor(:linear, 0.1, 0.2, false)
    @test_throws r"^ArgumentError: shift_factor: .* got linear" S.evolved_mesh(
        problem, :linear, 8, 32, 0.25, 0.5)
end

@testset "a mesh that is evolved" begin
    values(run, interpolation, p = problem, at = points) = S.mesh_values(p, interpolation, run.f, at)
    # the Fourier mesh finds the reference, at the order 4 in the step
    error(dt) = S.relative(
        values(S.evolved_mesh(problem, :fourier, 32, 256, dt, 1.0), :fourier), exact)
    @test error(1 / 16) < 2e-5 && 12 < error(0.5) / error(0.25) < 22
    # the spline mesh gets closer with the fourth power of the spacing
    coarse, fine = (S.relative(
                        values(S.evolved_mesh(problem, :splines, nx, 8nx, 1 / 16, 1.0),
                            :splines),
                        exact) for nx in (16, 32))
    @test 8 < coarse / fine < 40 && fine < 1e-3
    # a density with sines, on a velocity span that is not symmetric
    for interpolation in (:fourier, :splines)
        run = S.evolved_mesh(bump, interpolation, 32, 256, 0.1, 2.0)
        e = S.errors(values(run, interpolation, bump, bump_points), bump_exact, bump)
        @test e.f < 1e-4 && e.charge < 1e-3
        # the field, the mass and the momentum of a mesh
        @test run.mass < 1e-7 && run.momentum < 1e-5 && 0 < run.energy < 1e-3
    end
    # f is zero outside the velocity span, whose error points reach to 10
    outside = findall(v -> !(-6 <= v <= 7.5), last.(bump_points[1, :, 1]))
    run = S.evolved_mesh(bump, :splines, 16, 128, 0.25, 0.5)
    @test !isempty(outside) &&
          all(iszero, values(run, :splines, bump, bump_points)[:, outside, :])
    # a run goes on from its values
    first_half = S.evolved_mesh(problem, :splines, 16, 64, 0.25, 0.5)
    whole = S.evolved_mesh(problem, :splines, 16, 64, 0.25, 1.0)
    kept = deepcopy(first_half)
    @test S.evolved_mesh(problem, :splines, 16, 64, 0.25, 0.5; from = first_half) == whole
    @test first_half == kept
    # with the totals of f₀ and the largest changes that the earlier run gives it
    given = (; first_half.f, start = (8.0, 0.0, 4.0), changes = [2.0, 3.0, 10.0])
    r = S.evolved_mesh(problem, :splines, 16, 64, 0.25, 0.5; from = given)
    @test r.mass ≈ (4pi - 8) / 8 && (r.momentum, r.energy) == (3.0, 2.5)
    # and so do its records from one time to the next: each has the largest changes since f₀
    row = (; name = "16 × 64", path = "nv = 4 nx", nx = 16, nv = 64)
    times = (0.5, 1.0, 3.0)
    records = S.mesh_records(
        problem, :splines, row, times, points, Dict(t => exact for t in times))
    @test records[2].f == S.errors(values(whole, :splines), exact, problem).f
    for (r, t) in zip(records, times)
        run = S.evolved_mesh(problem, :splines, 16, 64, 0.25, t)
        @test (r.energy, r.mass, r.momentum) == (run.energy, run.mass, run.momentum)
    end
    # the seconds are those of all steps so far: no step is left to a second row at the same time
    again = S.mesh_records(
        problem, :splines, row, (1.0, 1.0), points, Dict(1.0 => exact))
    @test again[2].seconds >= again[1].seconds
    # the momentum is the change of the total, from sums over the values at both ends of one step. It is
    # 1e-9 of a total of 9, whose round-off is about 1e-14
    run = S.evolved_mesh(bump, :splines, 16, 128, 0.25, 0.25)
    L = 2pi / 0.3
    x, v = (0:15) .* (L / 16), -6 .+ (0:127) .* (13.5 / 128)
    moved = sum((run.f[i, j] - bump.f₀(x[i], v[j])) * v[j] for i in 1:16, j in 1:128)
    @test run.momentum ≈ abs(moved) * (L / 16) * (13.5 / 128) rtol = 1e-3
    @test_throws r"^ArgumentError: step_count: " S.evolved_mesh(
        problem, :splines, 8, 32, 0.3, 1.0)
end

@testset "the projected potential" begin
    # powers of ℓ on one window: 1 → (1, 0), ℓ → (0, 1), ℓ² → (1/3, 0), ℓ³ → (0, 3/5), ℓ⁴ → (1/5, 0)
    nodes = S.suzuki(1)[3]
    ℓ = range(-1, 1; length = 5)
    for (q, mean, slope) in ((0, 1, 0), (1, 0, 1), (2, 1 / 3, 0), (3, 0, 3 / 5), (
        4, 1 / 5, 0))
        H = S.projected_history(problem, [ℓ' .^ q; 2 .* ℓ' .^ q], 0.25, 1, 1.0, 1)
        @test H.force[1, :, 1] ≈ (mean .+ slope .* nodes) ./ problem.k
        @test H.force[2, :, 1] ≈ -2 .* (mean .+ slope .* nodes) ./ problem.k
    end
    # a potential of the space comes back: its kicks are those of the package's potential. The density
    # is continuous and of degree 1 in each of 2 windows, in 3 modes of 5
    r = StableRNG(3)
    ends = randn(r, 10, 3)
    charge = reduce(hcat,
        [ends[:, 1 + (i ÷ 8)] .* (1 - (i % 8) / 8) .+
         (i == 16 ? zeros(10) : ends[:, 2 + (i ÷ 8)]) .* ((i % 8) / 8) for i in 0:16])
    kept = [1:3; 6:8]
    C = zeros(6, 2, 2)
    a = sqrt(2 / 4pi) ./ (problem.k .* [1:3; 1:3])
    for n in 1:2
        lower, upper = ends[kept, n], ends[kept, n + 1]
        # the potential of the density ρ_j cos(k_j x) is ρ_j / k_j² cos(k_j x), and e_j = a_j cos(k_j x)
        scale = 1 ./ (a .* (problem.k .* [1:3; 1:3]) .^ 2)
        C[:, 1, n] .= scale .* (lower .+ upper) ./ 2
        C[:, 2, n] .= scale .* (upper .- lower) ./ 2
    end
    φ = SpaceTimePotential(FourierModes(4pi, 3), [0.0, 0.5, 1.0], 0.5, C)
    for substeps in (1, 2)
        H = S.projected_history(problem, charge, 1 / 16, 3, 0.5, substeps)
        G = S.kick_history(φ, substeps)
        @test largest(H.force, G.force) < 1e-12 && H.kicks ≈ G.kicks && H.drifts ≈ G.drifts
    end
    # the projection of the history of the reference gives its f at the order 4 in the window
    error(h) = S.relative(
        S.history_values(
            S.projected_history(problem, reference.charge, 1 / 32, 12, h, 1), round(Int, 1 /
                                                                                         h),
            problem, points),
        exact)
    @test 10 < error(0.5) / error(0.25) < 24 && error(0.25) < 1e-3
    @test_throws r"^ArgumentError: projected_history: .* got 2" S.projected_history(
        problem, reference.charge, 1 / 32, 3, 1 / 16, 1)
    # windows of 3/8 do not end at t = 1
    @test_throws r"^ArgumentError: step_count: .* 0.375 ends at t = 1.0" S.projected_history(
        problem, reference.charge, 1 / 32, 3, 3 / 8, 1)
end

@testset "single precision" begin
    step = S.suzuki_step(Float32, 0.25)
    H = S.full_history(problem, 4, 16, 64, step, 1.0; T = Float32)
    G = S.full_history(problem, 4, 16, 64, S.suzuki_step(Float64, 0.25), 1.0)
    @test eltype(H.force) == Float32 && largest(H.force, G.force) < 1e-5
    # also with a step and with values in `Float64`
    wide = S.suzuki_step(Float64, 0.25)
    @test S.full_history(problem, 4, 16, 64, wide, 1.0; T = Float32).force == H.force
    from = S.evolved_mesh(problem, :splines, 16, 64, 0.25, 0.5)
    run = S.evolved_mesh(problem, :splines, 16, 64, 0.25, 0.5; T = Float32, from)
    @test eltype(run.f) == Float32 &&
          all(x -> x isa Float32, (run.mass, run.momentum, run.energy))
    # the kernels themselves stay in the precision of their input
    @test all(u -> S.cubic_spline(u) isa Float32, (0.3f0, 1.3f0, 2.3f0)) &&
          iszero(S.cubic_spline(2.3f0))
    for interpolation in (:splines, :fourier)
        @test S.shift_factor(interpolation, 0.3f0, 0.7f0, false) isa ComplexF32
        single = S.evolved_mesh(problem, interpolation, 16, 64, 0.25, 1.0; T = Float32)
        double = S.evolved_mesh(problem, interpolation, 16, 64, 0.25, 1.0)
        @test eltype(single.f) == Float32 && largest(single.f, double.f) < 1e-5
    end
    d = flow_map_labels(
        problem.f₀, FourierModes(4.0f0 * Float32(pi), 8), problem.cut, 18, 64)
    x, v = S.composed_particles(
        S.positions(d), S.velocities(d), S.weights(d), 0.5f0, 8, step, 4)
    @test eltype(x) == eltype(v) == Float32
    ρ = Float32.(reference.charge)
    @test eltype(S.projected_history(problem, ρ, 1 / 32, 4, 0.25, 1).force) == Float32
end

# ---- the readings, on tables with known answers ----

# The sizes of a path from pairs of an error of f and of the charge.
quiet(size) = (; size, steps = (0.0, 0.0), swings = (size, size, size))
function size_of(i, f, charge = f; converged = true, energy = quiet(0.5^i),
        momentum = quiet(0.0))
    (; name = "K=$(2^i)",
        size = 2^i, numbers = 10 * 2^i, label_numbers = 1000 * 2^i,
        f, charge, grown = "0.25", energy, momentum, field = quiet(1.0), converged)
end

@testset "the size that reaches an error" begin
    δ = 0.001
    path = [size_of(1, 0.5), size_of(2, 0.09), size_of(3, 0.02), size_of(4, 0.008)]
    r = S.reading(path, :f, 0.1, δ)
    @test (r.status, r.size, r.above, r.numbers, r.label_numbers) ==
          ("reached", "K=4", 20, 40, 4000)
    # one size is not enough for `reached`
    r = S.reading(path, :f, 0.01, δ)
    @test (r.status, r.above, r.numbers) == ("last size only", 80, 160)
    # the first size of a path has no smaller one
    @test S.reading(path[2:4], :f, 0.1, δ).above == 0
    # a size that misses the error after one that has it: the reading starts after it
    swing = [size_of(1, 0.09), size_of(2, 0.2), size_of(3, 0.05), size_of(4, 0.04)]
    @test S.reading(swing, :f, 0.1, δ).size == "K=8"
    # no size, with the largest count that was run
    r = S.reading(path, :f, 0.0035, δ)
    @test (r.status, r.above, r.numbers, r.size) == ("not reached", 160, "-", "-")
    # the error of the reference counts: 0.09 with 0.011, and 3 times 0.034 is above the level
    @test S.reading(path, :f, 0.1, 0.011).size == "K=8"
    r = S.reading(path, :f, 0.1, 0.034)
    @test (r.status, r.above, r.numbers) == ("unresolved", "-", "-")
    # equality is within the level, also of 3 times the error of the reference
    @test S.reading([size_of(1, 0.75), size_of(2, 0.75)], :f, 1.0, 0.25).size == "K=2"
    @test S.reading([size_of(1, 0.25), size_of(2, 0.25)], :f, 0.75, 0.25).size == "K=2"
    # and for decimals whose sum in binary is above the level
    for (e, reference_error) in ((0.029, 0.001), (0.0297, 0.0003))
        @test e + reference_error > 0.03
        @test S.reading([size_of(1, e), size_of(2, e)], :f, 0.03, reference_error).size ==
              "K=2"
        @test S.reading([size_of(1, e + 1e-6), size_of(2, e)], :f, 0.03, reference_error).size ==
              "K=4"
    end
    # a method without labels has no count of them
    @test S.reading([(; s..., label_numbers = Inf) for s in path], :f, 0.1, δ).label_numbers ==
          "-"
    # an unconverged size, a missing error and one that is not a number do not have the level
    for bad in (size_of(2, 0.01; converged = false), size_of(2, Inf), size_of(2, NaN))
        @test S.reading([size_of(1, 0.02), bad, size_of(3, 0.01), size_of(4, 0.01)],
            :f, 0.1, δ).size == "K=8"
    end
    # the measure is the one that is asked for
    both = [size_of(1, 0.01, 0.5), size_of(2, 0.01, 0.05), size_of(3, 0.01, 0.05)]
    @test S.reading(both, :charge, 0.1, δ).size == "K=4" &&
          S.reading(both, :f, 0.1, δ).size == "K=2"
end

@testset "the drift of an invariant" begin
    # series on the window ends up to t = 30, with the field energy in the mean over each window
    answer(change, h, field) = begin
        t = collect(0:h:30.0)
        e = change.(t)
        w = field.(t[2:end] .- h / 2)
        c = S.course(e, t, w)
        S.drift_answer((; size = maximum(abs, e), c.steps, c.swings),
            S.course([w[1]; w], t, w), S.ROUND_OFF)
    end
    steady(t) = 1.0
    growing(t) = exp(t - 30)
    grown_at(s) = t -> 1 / (1 + exp(-2 * (t - s)))
    for h in (0.25, 0.5, 1.0), phase in 0:0.7:6.3, sign in (-1, 1)

        # an oscillation has no drift, whatever its amplitude: at once and twice the plasma frequency, and
        # with a long period of 12
        for A in (1e-8, 0.4), ω in (1.0, 2.0, 2pi / 12)

            @test answer(t -> A * sin(ω * t + phase), h, steady) == "bounded"
        end
        wave(t) = 0.01 * sin(2t + phase)
        # a drift of four amplitudes over the run is seen under it, and one of an amplitude is not
        @test answer(t -> wave(t) + sign * 0.04 * t / 30, h, steady) == "drift"
        @test answer(t -> wave(t) + sign * 0.01 * t / 30, h, steady) == "bounded"
        # the change follows an instability: it has ended at t = 5 or 12, or it has not
        for s in (5.0, 12.0)
            @test answer(t -> sign * grown_at(s)(t) * (0.1 + wave(t)), h, grown_at(s)) ==
                  "bounded"
        end
        @test answer(t -> sign * growing(t) * (0.1 + wave(t)), h, growing) == "undecided"
        # it ends too late for an answer, also with a drift
        @test answer(t -> sign * 0.1 * grown_at(20.0)(t) + sign * 0.1t, h, grown_at(20.0)) ==
              "undecided"
    end
    # an instability that ends slowly: the change follows it steadily after half of the growth
    for rate in 0.05:0.05:2, s in 0:2:30

        slow(t) = 1 / (1 + exp(-rate * (t - s)))
        @test answer(t -> 0.1 * slow(t), 0.25, slow) != "drift"
    end
    gentle(t) = 1 / (1 + exp(-(t - 10) / 10))
    @test answer(t -> 0.1 * gentle(t), 0.25, gentle) == "undecided" &&
          answer(t -> 0.1 * gentle(t), 0.25, steady) == "drift"
    # a change that gets faster, or slower without an end, in a steady field
    @test answer(t -> exp(t / 5) / 100, 0.25, steady) == "undecided"
    @test answer(t -> 1 - exp(-t / 10), 0.25, steady) == "undecided"
    # the swing grows and the mean stays
    @test answer(t -> 0.001t * sin(2t), 0.25, steady) == "undecided"
    # a jump at the start is no drift
    @test answer(t -> t > 2 ? 0.1 + 0.001 * sin(2t) : 0.0, 0.25, steady) == "bounded"
    # round-off: a slow growth below 1e-10 is bounded, and the same course above it is a drift
    @test answer(t -> 1e-12 * t, 0.25, steady) == "bounded"
    @test answer(t -> 1e-11 * t, 0.25, steady) == "drift"
    # at the level itself, and for a run without a course
    course(size) = (; size, steps = (1.0, 1.0), swings = (0.1, 0.1, 0.1))
    still = (; steps = (0.0, 0.0), swings = (0.1, 0.1, 0.1))
    @test S.drift_answer(course(1e-10), still, 1e-10) == "bounded"
    @test S.drift_answer(course(Inf), still, 1e-10) ==
          S.drift_answer(course(NaN), still, 1e-10) == "undecided"
    # the bounds of the rule: a step of twice or half the other is steady, a last step of a quarter of the
    # first has stopped, a last swing of twice the first is bounded, and so is a move of the largest swing
    of(steps, swings) = S.drift_answer((; size = 1.0, steps, swings), still, 1e-10)
    small = (0.125, 0.125, 0.125)
    @test of((1.0, 2.0), small) == of((1.0, 0.5), small) == "drift"
    @test of((1.0, 2.25), small) == of((1.0, 0.375), small) == "undecided"
    @test of((1.0, 0.25), small) == of((1.0, -0.25), small) == "bounded"
    @test of((0.0, 0.0), (1.0, 1.0, 2.0)) == "bounded" &&
          of((0.0, 0.0), (1.0, 1.0, 2.25)) == "undecided"
    @test of((0.5, 0.5), (1.0, 1.0, 1.0)) == "bounded" &&
          of((0.5, 0.75), (1.0, 1.0, 1.0)) == "drift"

    # the end of the growth is that of the first window with half of the largest field energy
    t = collect(0:0.5:30)
    late = S.course(t, t, [n < 11 ? 0.4 : 1.0 for n in 1:60])
    # 50 points from 5.5 on, in blocks of 16, 17 and 17
    @test late == (; grown = 5.5, steps = (8.25, 8.5), swings = (3.75, 4.0, 4.0))
    # half of the largest is enough
    @test S.course(t, t, [n < 11 ? 0.5 : 1.0 for n in 1:60]).grown == 0.5
    # 12.5 are less than two plasma periods, and 13 are more
    @test all(isnan, S.course(t, t, [n < 35 ? 0.4 : 1.0 for n in 1:60]).swings)
    @test all(isfinite, S.course(t, t, [n < 34 ? 0.4 : 1.0 for n in 1:60]).swings)
    # the columns of a run: the energy relative to its start, the momentum as a difference, and the field
    # energy from both singular values
    sol = (; energy = 2 .+ 0.2t, momentum = 5 .- t, potential = (; times = t),
        charge_singular_values = [n < 11 ? 0.6 : 0.8 for _ in 1:2, n in 1:60])
    r = S.course_columns(sol)
    @test r.grown == 0.5 && r.energy_step_1 ≈ 10 * 0.1 && r.momentum_step_2 ≈ -10
    # the field energy is 0.36 to t = 5 and 0.64 after it
    @test r.field_swing_1 ≈ 0.14 && r.field_swing_3 == 0 && 0 < r.field_step_1 < 0.28
    @test r.energy_swing_3 ≈ 0.475 && r.momentum_swing_1 ≈ 4.75
    sol.charge_singular_values[2, 1:10] .= 0
    @test S.course_columns(sol).grown == 5.5
    # a field with a `NaN` or no windows leaves the course undecided instead of throwing
    for bad_field in ([0.5, NaN], Float64[])
        c = S.course([0.0, 0.1, 0.2], [0.0, 1.0, 2.0], bad_field)
        @test isnan(c.grown) && all(isnan, c.steps) && all(isnan, c.swings)
    end
    sol.charge_singular_values[1, 5] = NaN
    @test all(isnan, values(S.course_columns(sol)))
end

@testset "the window and an invariant" begin
    answer(size, longer) = S.window_answer(size, longer, 1e-10)
    # the size alone fails nothing: 0.4 with a longer window of 0.9 is controlled
    @test answer(0.4, 0.9) == answer(0.45, 0.9) == "controlled"
    # another error is the larger one: the two changes are near each other
    @test answer(0.5, 0.9) == answer(1.0, 0.9) == answer(1.8, 0.9) == "undecided"
    @test answer(1.9, 0.9) == "not controlled"
    # round-off is controlled, whatever the longer window has
    @test answer(1e-10, 1e-14) == "controlled" && answer(2e-10, 1e-14) == "not controlled"
    # no longer window, a longer one that did not converge, and a run that stopped, which has no change
    @test answer(0.4, nothing) == answer(Inf, nothing) == "-" &&
          answer(0.4, Inf) == "undecided"
    @test answer(Inf, Inf) == answer(Inf, 0.9) == answer(NaN, 0.9) == "undecided"
end

@testset "the robustness of a path" begin
    δ = (; f = 1e-4, charge = 1e-4)
    good = [size_of(i, 2.0^-i) for i in 1:4]
    coarser = [size_of(i, 2.0^-i; energy = quiet(2 * 0.5^i)) for i in 1:4]
    measured(path; kwargs...) = S.robustness(path, S.MEASURES, δ; kwargs...)
    @test measured(good; coarser) ==
          (; converged = "K=2", falling = "K=2",
        bounded = "K=2", invariants = "K=2", robust = "K=2", drift = "none", undecided = "none")
    @test keys(measured(good)) == (:converged, :falling, :bounded, :robust)
    change(i, s) = [j == i ? s : good[j] for j in 1:4]
    # each observation from the size after the last one that fails, and the largest of them
    r = measured(change(1, size_of(1, 0.5; converged = false)); coarser)
    @test (r.converged, r.robust, r.falling) == ("K=4", "K=4", "K=2")
    r = measured(change(1, size_of(1, 1.5)); coarser)
    @test (r.bounded, r.robust, r.falling) == ("K=4", "K=4", "K=2")
    # an error of 1 is not above 1
    @test measured(change(1, size_of(1, 1.0)); coarser).bounded == "K=2"
    # the error at K = 8 is above that at K = 4, in one of the two measures
    r = measured(change(3, size_of(3, 0.1, 0.3)); coarser)
    @test (r.falling, r.robust) == ("K=8", "K=8")
    # an equal error is not a smaller one
    @test measured(change(3, size_of(3, 0.25)); coarser).falling == "K=8"
    # the last pair does not fall: nothing says that the error falls
    r = measured(change(4, size_of(4, 0.2)); coarser)
    @test (r.falling, r.robust) == ("none", "none")
    # errors at the level of the reference say nothing against it, up to 3 times its error
    @test S.robustness(change(4, size_of(4, 0.2)), S.MEASURES, (;
        f = 0.05, charge = 0.05)).falling ==
          "K=2"
    equal = [good[1], size_of(2, 0.75), size_of(3, 0.8), good[4]]
    @test S.robustness(equal, S.MEASURES, (; f = 0.25, charge = 0.25)).falling == "K=2"
    # each measure has its own error of the reference: only the charge rises from K = 4 to K = 8
    rising = change(3, size_of(3, 0.1, 0.3))
    @test S.robustness(rising, S.MEASURES, (; f = 1e-4, charge = 0.1)).falling == "K=2"
    @test S.robustness(rising, S.MEASURES, (; f = 0.1, charge = 1e-4)).falling == "K=8"
    # one size alone has no pair
    @test measured(good[1:1]).falling == "none"
    # an invariant that the window does not control fails: the energy and the momentum
    with(; kwargs...) = measured(change(2, size_of(2, 0.25; kwargs...)); coarser, mass = 2)
    for bad in ((; energy = quiet(1.1)), (; momentum = quiet(1e-9)))
        r = with(; bad...)
        @test (r.invariants, r.robust, r.drift, r.undecided) ==
              ("K=8", "K=8", "none", "none")
    end
    # an answer `drift` is named and fails nothing, at one size and at each size
    drift(size) = (;
        size, steps = (size / 3, size / 3), swings = (size / 6, size / 6, size / 6))
    r = with(; energy = drift(0.2))
    @test (r.invariants, r.robust, r.drift, r.undecided) == ("K=2", "K=2", "K=4", "none")
    r = measured([size_of(i, 2.0^-i; momentum = drift(1e-3)) for i in 1:4];
        coarser = [size_of(i, 2.0^-i; energy = quiet(2 * 0.5^i), momentum = quiet(1.0))
                   for i in 1:4])
    @test (r.invariants, r.robust, r.drift) == ("K=2", "K=2", "K=2, K=4, K=8, K=16")
    # the round-off of the momentum is that of each unit of the mass, for both answers
    r = with(; momentum = drift(1.9e-10))
    @test (r.invariants, r.drift) == ("K=2", "none")
    r = with(; momentum = drift(2.1e-10))
    @test (r.invariants, r.drift) == ("K=8", "K=4")
    # an answer that is undecided is named and fails nothing
    r = with(; energy = quiet(0.5))
    @test (r.invariants, r.robust, r.drift, r.undecided) == ("K=2", "K=2", "none", "K=4")
    # a large change of the energy or the momentum fails nothing by its size
    large = (; energy = quiet(0.9), momentum = quiet(0.4))
    r = measured([size_of(i, 2.0^-i; large...) for i in 1:4];
        coarser = [size_of(i, 2.0^-i; energy = quiet(2.0), momentum = quiet(1.0))
                   for i in 1:4])
    @test (r.invariants, r.undecided) == ("K=2", "none")
    # without a longer window no invariant fails, and a longer one that did not converge says nothing
    r = measured(change(2, size_of(2, 0.25; energy = drift(1.1))); coarser = empty(good))
    @test (r.invariants, r.drift, r.undecided) == ("K=2", "K=4", "none")
    open = [size_of(i, 2.0^-i; energy = quiet(2 * 0.5^i), converged = i != 3) for i in 1:4]
    @test measured(good; coarser = open).undecided == "K=8"
    # a value that is not a number fails each observation that reads it
    r = measured(change(4, size_of(4, NaN)); coarser)
    @test (r.falling, r.bounded, r.robust) == ("none", "none", "none")
end

# A table of rows of strings, from named tuples.
rows_of(records) = [Dict(String(k) => string(x) for (k, x) in pairs(r)) for r in records]

@testset "the tables of the readings" begin
    times = (1.0, 2.0)
    row(K, path, t, f; method = "flow map", kwargs...) = (;
        row = "K=$K", path, method, K, h = 0.25, t,
        status = "converged", f, charge = 2f, numbers = 10K * Int(t),
        label_numbers = 1000K ÷ (
            path == "b" ? 4 : 1),
        energy = 1e-12, momentum = 0.0, kwargs...)
    coarse = [(; row = "coarse reference", path = "-",
                  method = "splitting", t, f = 1e-4, charge = 0.02)
              for t in times]
    # the error at the earlier time is the larger one for K = 4 on the path "a"
    records = [coarse;
               [row(K, "a", t, f)
                for (K, e) in ((2, (0.2, 0.3)), (4, (0.08, 0.04)), (8, (0.02, 0.02)), (
                   16, (0.02, 0.02)))
                for (t, f) in zip(times, e)];
               [row(K, "b", t, 0.05) for K in (8, 16) for t in times];
               [row(K, "a", t, 0.01; method = "projected potential") for K in (2, 4, 8, 16)
                for t in times]]
    rows = rows_of(records)
    a = S.sizes_of(S.on_path(rows, "flow map", "a"), times)
    @test [s.f for s in a] == [0.3, 0.08, 0.02, 0.02] &&
          [s.charge for s in a] == 2 .* [s.f for s in a]
    # the count is that of the last time
    @test [s.numbers for s in a] == [40, 80, 160, 320] &&
          [s.size for s in a] == [2, 4, 8, 16]
    # a size without a row at one time has no error, and one that did not converge at one time did not
    # converge
    one_row = r -> r["row"] == "K=2" && r["t"] == "1.0"
    own = S.on_path(rows, "flow map", "a")
    # the order is that of the counts, and not that of the rows
    @test S.sizes_of(reverse(own), times) == a
    missed = S.sizes_of(filter(!one_row, own), times)[1]
    @test missed.f == Inf && !missed.converged
    open = [one_row(r) ? merge(r, Dict("status" => "unconverged")) : r for r in own]
    @test [s.converged for s in S.sizes_of(open, times)] == [false, true, true, true]
    # the error of the reference is the largest over the times
    late = rows_of([(; r..., f = 1e-4 * r.t, charge = 1e-3 / r.t) for r in coarse])
    @test S.reference_errors(late, times) == (; f = 2e-4, charge = 1e-3)
    numbers = S.number_rows("x", rows, times)
    of(measure, level, path) = only(filter(
        r -> r.measure === measure && r.level == level && r.path == path, numbers))
    @test length(numbers) == 2 * 3 * 4 && all(r -> r.method == "flow map", numbers)
    @test of(:f, 0.1, "a").numbers == 80 && of(:f, 0.1, "b").numbers == 160
    # the smallest count of the potentials and that of the labels are on two paths
    @test of(:f, 0.1, "smallest").numbers == 80 &&
          of(:f, 0.1, "smallest").label_numbers == 4000
    @test of(:f, 0.1, "smallest count of the labels").label_numbers == 2000
    # no path has 0.01: the row holds the largest count that was run
    @test of(:f, 0.01, "smallest").above == 320
    # two equal counts of the potentials: the fewer labels decide. A path with one size alone comes after
    # one that reaches the level, and before none
    found(status, numbers, label_numbers) = (; status, above = 0, numbers, label_numbers)
    pick(found) = S.smallest(found, :numbers, :label_numbers)
    @test pick([
        found("reached", 40, 9), found("reached", 40, 5), found("last size only", 10, 1)]) ==
          found("reached", 40, 5)
    @test pick([found("not reached", "-", "-"), found("last size only", 10, 1)]).numbers ==
          10
    @test pick([(; found("not reached", "-", "-")..., above) for above in (20, 40, 30)]).above ==
          40
    @test pick([found("unresolved", "-", "-"), found("unresolved", "-", "-")]).status ==
          "unresolved"
    @test of(:charge, 0.1, "a").numbers == 160 &&
          of(:f, 0.01, "smallest").status == "not reached"
    # each measure is read with its own error of the reference, 1e-4 for f and 0.02 for the charge
    @test of(:f, 0.03, "a").numbers == 160 && of(:charge, 0.03, "a").status == "unresolved"
    # particles have no f, and their row with equal evaluations is no path
    labels = rows_of([coarse;
                      [row(K, path, t, 0.05; method = "particles")
                       for path in ("a", "equal evaluations") for K in (8, 16)
                       for t in times]])
    @test S.method_paths(labels) == [("particles", "a")]
    @test all(r -> r.measure === :charge && r.path in ("a", "smallest"),
        S.number_rows("x", labels, times))

    # the bound is the smallest error of a member with at most as many modes and the same windows
    earlier = rows_of([
        (; row = "K=12", method = "flow map", K = 4,
            h = 0.25, t = 2.0, f = 0.005, charge = 0.5),
        (; row = "h=0.5", method = "flow map", K = 4,
            h = 0.5, t = 2.0, f = 0.001, charge = 0.001),
        (; row = "rank 1", method = "compressed", K = 4,
            h = 0.25, t = 2.0, f = 0.001, charge = 0.001),
        (; row = "condition", method = "flow map", t = 2.0, charge = 0.0),
        (; row = "K=16", method = "flow map", K = 16,
            h = 0.25, t = 2.0, f = 0.002, charge = 0.5)])
    factors = S.factor_rows("x", rows, earlier, times)
    bound(K, t, measure = :f, path = "a") = only(filter(
        r -> (r.row, r.t, r.measure, r.path) == ("K=$K", t, measure, path), factors))
    @test bound(2, 2.0).bound == 0.01 && bound(2, 2.0).factor ≈ 30
    @test bound(4, 2.0).bound == 0.005 && bound(4, 2.0).factor ≈ 8 &&
          bound(4, 2.0).projected == 0.01
    @test bound(4, 2.0).bound_from == "flow map, K=4, earlier: K=12"
    @test bound(8, 2.0).bound == 0.005 && bound(16, 2.0).bound == 0.002 &&
          bound(4, 1.0).bound == 0.01
    @test bound(4, 2.0, :charge).bound == 0.02
    @test all(r -> r.factor >= 1, factors) && length(factors) == 2 * 2 * 6
    # a run without an error has no factor and bounds no other run
    stopped = rows_of([row(4, "b", 2.0, 0.0; f = "-", charge = NaN, status = "stopped")])
    @test S.factor_rows("x", [rows; stopped], earlier, times) == factors
    # only the requested times enter the factors table
    @test S.factor_rows("x", rows, earlier, (1.0,)) == filter(r -> r.t == 1.0, factors)
    @test S.factor_rows("x", rows, earlier, (2.0,)) == filter(r -> r.t == 2.0, factors)

    robust = S.robustness_rows("x", problem, rows, times)
    @test [(r.path, r.robust) for r in robust] ==
          [("a", "none"), ("b", "none"), ("all", "0 of 2 paths")]
    @test robust[1].falling == "none" && robust[1].converged == "K=2" &&
          robust[1].bounded == "K=2"

    # the answers on the invariants, from the columns of the last row and the path with a longer window
    drifts = (; energy = 4e-3, energy_step_1 = -1e-3, energy_step_2 = -1e-3,
        energy_swing_1 = 1e-4, energy_swing_2 = 2e-4, energy_swing_3 = 1e-4,
        momentum = 1e-9, momentum_step_1 = 1e-12, momentum_step_2 = 0.0,
        momentum_swing_1 = 1e-10, momentum_swing_2 = 1e-10, momentum_swing_3 = 1e-10, grown = 0.5,
        field_step_1 = 0.0, field_step_2 = 0.0, field_swing_1 = 1.0, field_swing_2 = 1.0,
        field_swing_3 = 1.0)
    quarter = S.PATHS[4].name
    rows = rows_of([row(4, "h=0.25", 2.0, 0.1; drifts...),
        row(4, "h=0.5", 2.0, 0.1; energy = 0.1, momentum = 1e-3),
        row(4, "h=1, 2 substeps", 2.0, 0.1; energy = 0.01, momentum = 1.0),
        row(4, quarter, 2.0, 0.1; energy = 0.3, momentum = 1e-4)])
    found = S.invariant_rows("x", problem, rows, (2.0,))
    @test found[1] ==
          (; problem = "x", path = "h=0.25", row = "K=4", grown = "0.5",
        energy = 4e-3, momentum = 1e-9, energy_drift = "drift", energy_window = "controlled",
        momentum_drift = "bounded", momentum_window = "controlled")
    @test (found[2].energy_window, found[2].momentum_window, found[2].energy_drift) ==
          ("not controlled", "controlled", "undecided")
    @test found[3].energy_window == found[3].momentum_window == "-"
    # the path with a quarter of the labels is compared with the windows of 0.5
    @test (found[4].path, found[4].energy_window, found[4].momentum_window) ==
          (quarter, "not controlled", "controlled")
    # the round-off of the momentum grows with the mass 4π in both tables: a steady change of 5e-10 is below
    # it, and above that of a mass of 1. The change with the longer window is smaller
    slow = (; drifts..., energy = 0.0, momentum = 5e-10, momentum_step_1 = 2e-10,
        momentum_step_2 = 2e-10)
    rows = [rows;
            rows_of([row(8, "h=0.25", 2.0, 0.05; slow...),
                row(8, "h=0.5", 2.0, 0.05; energy = 0.0, momentum = 1e-14)])]
    found = only(filter(r -> (r.path, r.row) == ("h=0.25", "K=8"),
        S.invariant_rows("x", problem, rows, (2.0,))))
    @test (found.momentum_drift, found.momentum_window) == ("bounded", "controlled")
    # the table of the robustness reads the same answers, with the longer windows
    robust = S.robustness_rows("x", problem, [rows_of(coarse); rows], (2.0,))
    @test [(r.path, r.invariants, r.drift, r.undecided) for r in robust[1:4]] ==
          [("h=0.25", "K=4", "K=4", "none"), ("h=0.5", "K=8", "none", "K=4"),
        ("h=1, 2 substeps", "K=4", "none", "K=4"), (quarter, "none", "none", "K=4")]
end

@testset "a small part" begin
    paths = (S.PATHS[1], S.PATHS[3], S.PATHS[4])
    small = (nx = 32, nv = 128, dt = 0.25, K = 12)
    sampled = (nx = 8, nv = 64, shifts = 2)
    records = S.size_part(problem; T = 2.0, times = (1.0, 2.0),
        rows = S.mode_rows(problem; sizes = (3, 12), paths, velocities = (_, _) -> 256),
        meshes = S.mesh_rows(; places = (8,), ratios = (4,)), points = sampled,
        fine = small, coarse = (; small..., nx = 28), projected = (; small..., dt = 1 / 16))
    of(method, path, row = "K=12") = filter(
        r -> (r.method, r.path, r.row) == (method, path, row), records)
    @test [r.t for r in of("flow map", "h=0.25")] == [1.0, 2.0]
    run = of("flow map", "h=0.25")[end]
    # the two counts of the flow map: 4K for each of 8 windows, and 2 for each of 48 × 256 labels
    @test (run.numbers, run.label_numbers) == (4 * 12 * 8, 2 * 48 * 256)
    @test of("flow map", S.PATHS[4].name)[end].label_numbers == 2 * 48 * 64
    history = of("full history", "h=0.25")[end]
    @test (history.numbers, history.kicks) == (2 * 12 * 40, 40) && run.kicks == 40
    @test isempty(of("full history", S.PATHS[4].name))
    particles = of("particles", "h=0.25")[end]
    @test (particles.numbers, particles.kicks_of_labels) == (2 * 48 * 256, 40)
    # as many kicks of all labels as the run, its iterations included, at the end only
    equal = only(of("particles", "equal evaluations"))
    @test equal.kicks_of_labels == run.kicks_of_labels > 40 && equal.t == 2.0
    @test of("projected potential", "h=0.25")[end].numbers == run.numbers
    for interpolation in ("splines", "fourier")
        mesh = of("mesh, $interpolation", "nv = 4 nx", "8 × 32")
        @test [r.t for r in mesh] == [1.0, 2.0] && all(r -> r.numbers == 256, mesh)
    end
    # the path with 2 substeps: 10 kicks in each of 2 windows, 24 numbers for each kick of the full history
    long = S.PATHS[3].name
    @test of("flow map", long)[end].kicks == 20
    history = of("full history", long)
    @test (history[end].numbers, history[end].kicks) == (2 * 12 * 20, 20)
    @test of("particles", long)[end].kicks_of_labels == 20
    # the errors of the two stored histories are those of their methods at the settings of the row, which
    # has 2 substeps, and 512 velocities for the full history
    at = S.error_points(problem, sampled)
    fine = S.splitting_reference(problem, small, 2.0)
    f = S.history_values(fine.history, 8, problem, at)
    source = S.splitting_reference(problem, (; small..., dt = 1 / 16), 2.0).charge
    for (record, H) in (
        (history[end],
        S.full_history(problem, 12, 48, 512, S.suzuki_step(Float64, 1.0, 2), 2.0)),
        (of("projected potential", long)[end],
        S.projected_history(problem, source, 1 / 16, 12, 1.0, 2)))
        e = S.errors(S.history_values(H, 2, problem, at), f, problem)
        @test record.f ≈ e.f && record.charge ≈ e.charge
    end
    # the time of a full history is that of the whole run, so its last row alone has it
    @test [haskey(r, :seconds) for r in history] == [false, true]
    # the density of particles with 3 modes misses the other modes of the reference, which `charge` counts
    few = of("particles", "h=0.25", "K=3")[end]
    @test few.charge > 10 * few.label_charge
    # the coarse reference is another run than the reference
    @test all(r -> r.f > 0 && r.charge > 0, of("splitting", "-", "coarse reference"))
    # the Fourier series is closer than the splines on the same nodes
    @test of("mesh, fourier", "nv = 4 nx", "8 × 32")[end].f <
          of("mesh, splines", "nv = 4 nx", "8 × 32")[end].f / 2
    # the seconds of particles are those of all steps so far, also where a second row adds none
    row = only(S.mode_rows(problem; sizes = (3,), paths = paths[1:1]))
    again = S.particle_records(problem, row, (1.0, 1.0), _ -> fine.charge[:, 5])
    @test again[2].seconds >= again[1].seconds
    # no row of the flow map has a dual residual, which costs more than its run
    @test all(r -> r.dual_residual == "-", filter(r -> r.method == "flow map", records))
    # each method is close to the reference at the end, and the coarse mesh is not
    @test all(r -> r.charge < 0.02, records[[r.row == "K=12" for r in records]])
    @test of("mesh, splines", "nv = 4 nx", "8 × 32")[end].f > 0.02
    # a row of a method has the load and the compilation in it
    @test all(r -> r.load >= 0 && r.compile_seconds >= 0,
        filter(r -> r.method ∉ ("splitting", "projected potential"), records))

    # the last row of a run has the course of its invariants: Landau damping starts with its largest field
    # energy, and a run to t = 2 is too short for an answer
    @test run.grown == 0.25 && isnan(run.energy_step_1) && isnan(run.momentum_swing_3)
    @test !haskey(of("flow map", "h=0.25")[1], :grown)

    # the four readings from the files of a directory
    dir = mktempdir()
    S.RESULTS_DIR[] = dir
    S.write_table("sizes_landau", records, "x")
    found = S.readings(dir; problems = (; landau = problem), times = (1.0, 2.0))
    @test keys(found) == (:numbers, :factors, :invariants, :robustness)
    # only the flow map is asked for its invariants
    @test all(r -> haskey(r, :invariants) == (r.method == "flow map"),
        filter(r -> r.path != "all", found.robustness))
    @test all(r -> r.energy_drift == "undecided" && r.momentum_drift == "bounded", found.invariants)
    @test length(found.factors) == 2 * 2 * 2 * 3 && all(r -> r.factor >= 1, found.factors)
    # labels with velocities of 1e12 stop the run; its row keeps its counts and says so
    far = merge(problem, (; cut = (-6.0, 1.0e12)))
    row = S.mode_rows(far; sizes = (12,), paths = paths[1:1], velocities = (_, _) -> 64)
    records = @test_logs (:warn,) match_mode=:any S.size_part(
        far; T = 1.0, times = (0.5, 1.0),
        rows = row, meshes = [], points = (nx = 8, nv = 64, shifts = 2), fine = small, coarse = small,
        projected = (; small..., dt = 1 / 16))
    stopped = only(filter(r -> r.method == "flow map", records))
    @test (stopped.status, stopped.numbers, stopped.label_numbers) ==
          ("stopped", 192, 2 * 48 * 64)
    @test !any(r -> r.path == "equal evaluations", records)
end

@testset "the command line" begin
    @test_throws r"^ArgumentError: unknown part `unknown`" S.sizes_main([
        "--part", "unknown", "--results-dir", mktempdir(), "--runs-dir", mktempdir()])
    # a row counts the compilation in it, and a second run of the same code has none. The call is behind a
    # barrier, so that the function is compiled in its first call and not before the clock starts
    fresh = @eval x -> [(; y = sum(abs2, x) + 1)]
    first_run, second_run = [only(S.measured(() -> Base.inferencebarrier(fresh)([1.0])))
                             for _ in 1:2]
    @test first_run.y == 2 && first_run.compile_seconds > 0 &&
          second_run.compile_seconds == 0
    # and the load at its start
    @test only(S.measured(() -> [(; y = 1)]; read_load = () -> 3.25)).load == 3.25
    default_load = only(S.measured(() -> [(; y = 1)])).load
    @test isfinite(default_load) && default_load >= 0
    @test occursin(r"^\d+ threads of \S+$", S.machine())
    # a value that is not finite is no converged one
    @test S.finite_status((; f = 0.1, charge = 0.2)) == "converged" &&
          S.finite_status((; f = 0.1, charge = NaN)) == "not finite"
    # the run at a small size before a part works with the settings of the part
    @test S.warm_up(bump) === nothing

    # the part `readings` reads three tables of rows and writes four, and each names the commit, the
    # machine, the Julia version and the threads. The tables of rows appear when the commit is read, so a
    # part that starts before it finds none
    results = mktempdir()
    rows = [(; row = "K=$K", path = "h=0.25", method,
                K, h = 0.25, t, status = "converged",
                f = 0.1 / K, charge = 0.1 / K, numbers = 16K * Int(t), label_numbers = 1000K)
            for method in ("flow map", "projected potential") for K in (2, 4)
            for t in S.TIMES]
    coarse = [(; row = "coarse reference", path = "-", method = "splitting", t,
                  status = "converged", f = 1e-4, charge = 1e-4) for t in S.TIMES]
    function read_commit()
        foreach(name -> S.write_table("sizes_$name", [coarse; rows], "x"), keys(S.PROBLEMS))
        return "abc"
    end
    blas, fftw = BLAS.get_num_threads(), FFTW.get_num_threads()
    try
        redirect_stdout(devnull) do
            S.sizes_main(
                ["--part", "readings", "--results-dir", results,
                    "--runs-dir", mktempdir()];
                read_commit)
        end
    finally
        BLAS.set_num_threads(blas)
        FFTW.set_num_threads(fftw)
    end
    head = "# commit: abc, $(S.machine()), Julia $VERSION, $(Threads.nthreads()) threads"
    for (name, count) in (("numbers", 3 * 2 * 3 * 3), ("factors", 3 * 2 * 2 * 3),
        ("invariants", 3 * 2), ("robustness", 3 * 2))
        path = joinpath(results, "flow_map_sizes_$name.tsv")
        @test readline(path) == head && length(S.read_rows(path)) == count
    end
end

@testset "the committed tables of the sizes" begin
    tables = joinpath(@__DIR__, "..", "..", "docs", "src", "scripts", "flow_map")
    path(name) = joinpath(tables, "flow_map_sizes_$name.tsv")
    head = r"^# commit: [0-9a-f]{40}, \d+ threads of \S+, Julia \S+, \d+ threads$"
    parts = readline.(path.(("landau", "two_stream", "bump_on_tail")))
    others = readline.(path.(("numbers", "factors", "invariants", "robustness")))
    @test all(contains(head), (parts..., others...))
    # the parts are runs of one commit, by one machine
    @test allequal(parts)
    for (name, p) in pairs(S.PROBLEMS)
        rows = S.read_rows(path(name))
        for row in S.mode_rows(p)
            own = filter(rows) do r
                (r["method"], r["row"], r["path"]) == ("flow map", row.name, row.path)
            end
            @test [S.number(r, "t") for r in own] == collect(S.TIMES)
            @test all(own) do r
                S.whole(r, "numbers") == 4 * row.K * S.number(r, "t") / row.h &&
                    S.whole(r, "label_numbers") == 2 * row.nx * row.nv
            end
        end
        for method in ("mesh, splines", "mesh, fourier")
            @test Set((r["row"], r["path"]) for r in rows if r["method"] == method) ==
                  Set((r.name, r.path) for r in S.mesh_rows())
        end
    end
    # the readings follow from the rows of the tables
    S.RESULTS_DIR[] = mktempdir()
    for (name, rows) in pairs(S.readings(tables))
        @test S.read_rows(S.write_table("sizes_$name", rows, "x")) ==
              S.read_rows(path(name))
    end
end
