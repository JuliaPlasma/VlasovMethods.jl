# Tests for `scripts/flow_map_runs.jl`: the settings and the condition of its study, and each method
# of the script against an independent one, at small sizes and short times. The study itself is not
# run here; the last test set reads its committed tables.

using LinearAlgebra: BLAS, norm
using StableRNGs: StableRNG
using Test
using VlasovMethods

module FlowMapRuns
include(joinpath(@__DIR__, "..", "..", "scripts", "flow_map_runs.jl"))
end

const R = FlowMapRuns

largest(a, b) = maximum(abs, a .- b)
problem = R.PROBLEMS.landau

# Labels on 18 × 64 nodes with 8 modes, and their positions, velocities and weights.
modes = FourierModes(4pi, 8)
nodes = flow_map_labels(problem.f₀, modes, problem.cut, 18, 64)
x, v, w = R.positions(nodes), R.velocities(nodes), R.weights(nodes)

@testset "the settings of the study" begin
    @test R.FINAL_TIME == 30 && R.TIMES == (10, 20, 30) && R.LADDER == (8, 12, 16)
    @test R.charge_limit.(values(R.PROBLEMS)) ==
          3 .* (7.947444e-3, 3.803237e-3, 9.416069e-3)
    names = ["K=8", "K=12", "K=16", "h=0.5", "h=1, 2 substeps", "labels in x doubled",
        "labels in v doubled", "lattice, shift 1", "lattice, shift 2"]
    @test R.DUAL_ROWS ⊆ names
    for p in R.PROBLEMS
        rows = R.flow_map_rows(p)
        @test [row.name for row in rows] == names
        for row in rows
            spacing = (p.cut[2] - p.cut[1]) / row.nv
            @test p.k * row.K * 30 * spacing <= 0.7
            @test row.nx >= 4 * row.K
        end
        # 256 label velocities less break the rule
        @test all(row -> p.k * row.K * 30 * (p.cut[2] - p.cut[1]) / (row.nv - 256) > 0.7, rows[1:3])
        # one setting changes at a time
        base = rows[2]
        changed(row) = count(key -> row[key] != base[key], (:K, :h, :nx, :nv, :shift))
        @test all(row -> changed(row) == 1, rows[4:end])
    end

    # each problem: k, the cuts, and f₀ at x = 1 and v = 3, rounded from its formula in 200 bits;
    # the beam gives 18 % of the third value
    @test [(p.k, p.cut, p.wide, p.vmax) for p in R.PROBLEMS] ==
          [(0.5, (-6, 6), 8, 6), (0.5, (-6, 6), 8, 6), (0.3, (-6, 7.5), 10, 10)]
    @test R.period.(values(R.PROBLEMS)) == (4pi, 4pi, 2pi / 0.3)
    values_at_point = [p.f₀(1.0, 3.0) for p in R.PROBLEMS]
    @test values_at_point≈[
        0.006376504853567175, 0.04163682650490832, 0.004735314338559282] rtol=1e-14
    # each row: the modes, the window, the substeps, the places, the velocities and the shift
    for (p, (nv₈, nv₁₂, nv₁₆)) in zip(
        R.PROBLEMS, ((2304, 3328, 4352), (2304, 3328, 4352), (1536, 2304, 2816)))
        listed = [
            (8, 0.25, 1, 32, nv₈, 0),
            (12, 0.25, 1, 48, nv₁₂, 0),
            (16, 0.25, 1, 64, nv₁₆, 0),
            (12, 0.5, 1, 48, nv₁₂, 0),
            (12, 1.0, 2, 48, nv₁₂, 0),
            (12, 0.25, 1, 96, nv₁₂, 0),
            (12, 0.25, 1, 48, 2nv₁₂, 0),
            (12, 0.25, 1, 48, nv₁₂, 1),
            (12, 0.25, 1, 48, nv₁₂, 2)]
        @test [(row.K, row.h, row.substeps, row.nx, row.nv, row.shift)
               for row in R.flow_map_rows(p)] == listed
    end
    @test R.DUAL_ROWS == ("K=12", "h=0.5", "h=1, 2 substeps")
    @test R.REFERENCE == (nx = 256, nv = 2048, dt = 0.1, K = 48)
    @test R.COARSE_REFERENCE == (nx = 128, nv = 1024, dt = 0.2, K = 32)
    @test R.POINTS == (nx = 64, nv = 1024, shifts = 2)
    @test R.ORDER ==
          (problems = R.PROBLEMS, t = 2, hs = (1 / 2, 1 / 4, 1 / 8, 1 / 16), K = 8,
        nx = 32, nv = 256, steps = 1024)
    # the compressions of a run with 12 modes and 120 windows
    run = SpaceTimePotential(
        FourierModes(4pi, 12), collect(0.0:0.25:30.0), 0.25, zeros(24, 2, 120))
    ranks, numbers_of_modes, splines = (unique(sort(getindex.(R.compression_candidates(run), i)))
    for i in 1:3)
    @test ranks == [1, 2, 3, 4, 6, 8, 11, 15, 20] && numbers_of_modes == 1:12
    @test splines == [0, 12, 16, 24, 32, 48, 64, 96]
end

@testset "the condition" begin
    p, limit = problem, R.charge_limit(problem)
    low, high = limit / 2, 2limit
    @test R.verdict(p, [(low, true), (low, true), (high, true)], 0.0) === :met
    @test R.verdict(p, [(high, true), (low, true), (low, true)], 0.0) === :met
    # one row alone, two rows that are no neighbours, and a row that did not converge
    @test R.verdict(p, [(high, true), (low, true), (high, true)], 0.0) === :not_met
    @test R.verdict(p, [(low, true), (high, true), (low, true)], 0.0) === :not_met
    @test R.verdict(p, [(low, true), (low, false), (high, true)], 0.0) === :not_met
    # the error of the reference counts, and a large one leaves no answer
    @test R.verdict(p, fill((0.9limit, true), 3), 0.2limit) === :not_met
    @test R.verdict(p, fill((0.9limit, true), 3), 0.05limit) === :met
    @test R.verdict(p, fill((low, true), 3), 0.4limit) === :unresolved
    # equality meets both bounds: a limit of 3, an error of 2 and an error of the reference of 1
    @test R.verdict(merge(p, (; history_charge = 1.0)), fill((2.0, true), 2), 1.0) === :met
    # a number that is not finite does not meet the condition
    @test R.verdict(p, fill((NaN, true), 3), 0.0) === :not_met
    @test R.verdict(p, fill((low, true), 3), NaN) === :unresolved
    # the errors count with the 4 digits of the table: 0.02384 is within the limit 0.023842332 and
    # 0.0238445 is not, 0.01141 is not within the limit 0.011409711 and 0.011409 is
    @test R.verdict(p, fill((0.0238445, true), 3), 0.0) === :met
    @test R.verdict(R.PROBLEMS.two_stream, fill((0.011409, true), 3), 0.0) === :not_met
    # three times 0.007947 is within the first limit, and three times 0.00794748 is not
    @test R.verdict(p, fill((0.0, true), 3), 0.00794748) === :met
end

# The splitting reference on a small grid, and its values at the points of the errors.
points = R.error_points(problem, (nx = 16, nv = 128, shifts = 2))
settings(dt) = (; nx = 32, nv = 256, dt, K = 12)
reference = R.splitting_reference(problem, settings(0.05), 1.0)
exact = R.history_values(reference.history, 20, problem, points)

@testset "the splitting reference" begin
    # order 4: the error of the step 0.5 is about 16 times that of 0.25
    error(dt) = R.relative(
        R.history_values(R.splitting_reference(problem, settings(dt), 1.0).history,
            round(Int, 1 / dt), problem, points), exact)
    @test 12 < error(0.5) / error(0.25) < 22
    # the package finds the same solution on another way
    row = (; name = "small", K = 8, h = 0.125, substeps = 1, nx = 32, nv = 256, shift = 0)
    records, sol = R.flow_map_records(
        problem, row, 1.0, (1.0,), points, Dict(1.0 => exact), reference.charge[:, end])
    record = only(records)
    @test record.status == "converged"
    @test record.f < 2e-5 && record.charge < 2e-5 && record.label_charge < 2e-5
    @test (record.numbers, record.kicks, record.per_time) == (4 * 8 * 8, 40, 256.0)
    # each of the 8 windows makes one more sweep than it has iterations
    @test record.kicks_of_labels == 5 * (sum(sol.iterations) + 8)
    # the way back through the kicks of the potential is the inverse map of the package
    H = R.kick_history(sol.potential, 1)
    @test largest(R.history_values(H, 8, problem, points), R.solution_values(sol, 1.0, points)) <
          1e-12
    # two substeps have twice the kicks, along a path and of the labels
    records, sol = R.flow_map_records(problem, (; row..., substeps = 2), 1.0, (1.0,),
        points, Dict(1.0 => exact), reference.charge[:, end])
    @test (only(records).kicks, only(records).kicks_of_labels) ==
          (80, 10 * (sum(sol.iterations) + 8))
    @test largest(R.history_values(R.kick_history(sol.potential, 2), 8, problem, points),
        R.solution_values(sol, 1.0, points)) < 1e-12
    @test_throws r"^ArgumentError: splitting_reference: 16 modes" R.splitting_reference(
        problem, (; settings(0.5)..., K = 16), 1.0)
    # no step of the length 0.3 ends at t = 1
    @test_throws r"^ArgumentError: step_count: " R.splitting_reference(problem, settings(0.3), 1.0)
    @test_throws r"^ArgumentError: step_count: " R.numerical_flow_iteration(
        problem, 4, 16, 64, 0.3, 1.0)

    # the bump on the tail is not even in v, so its density has sines after the start
    bump = R.PROBLEMS.bump_on_tail
    at = R.error_points(bump, (nx = 16, nv = 256, shifts = 1))
    split = R.splitting_reference(bump, (nx = 32, nv = 512, dt = 0.1, K = 12), 2.0)
    @test maximum(abs, split.charge[13:end, end]) > 1e-3
    f = R.history_values(split.history, 20, bump, at)
    records, _ = R.flow_map_records(
        bump, (; row..., nv = 512), 2.0, (2.0,), at, Dict(2.0 => f), split.charge[:, end])
    @test only(records).f < 1e-6 && only(records).charge < 1e-5 &&
          only(records).label_charge < 1e-5
    # the flow iteration too
    H = R.numerical_flow_iteration(bump, 8, 32, 512, 0.05, 2.0)
    @test R.errors(R.history_values(H, 40, bump, at), f, bump).charge < 2e-3

    # an odd grid has no Nyquist bin, so its highest mode keeps its phase
    odd = R.splitting_reference(bump, (nx = 33, nv = 257, dt = 0.1, K = 12), 0.2)
    even = R.splitting_reference(bump, (nx = 32, nv = 256, dt = 0.1, K = 12), 0.2)
    @test largest(odd.charge[:, end], even.charge[:, end]) < 1e-4
    odd3 = R.splitting_reference(bump, (nx = 3, nv = 65, dt = 0.1, K = 1), 0.2)
    even4 = R.splitting_reference(bump, (nx = 4, nv = 64, dt = 0.1, K = 1), 0.2)
    @test largest(odd3.charge[:, end], even4.charge[:, end]) < 1e-3
end

@testset "the flow iteration" begin
    error(dt) = R.relative(
        R.history_values(R.numerical_flow_iteration(problem, 8, 32, 128, dt, 1.0),
            round(Int, 1 / dt), problem, points),
        exact)
    @test error(0.05) < 1e-3
    @test 3.5 < error(0.1) / error(0.05) < 4.5
end

@testset "the labels in their own field" begin
    k₁ = problem.k
    # the sums over Fourier modes against the sum over pairs of labels
    F = R.kick!(zero(x), x, R.force_coefficients(R.density(x, w, k₁, 8), k₁), k₁, 1.0)
    @test largest(F, R.force(x, x, w, 4pi, 8)) < 1e-12
    # the mesh is even in x, so its density has no sines; these labels have both
    y, _, u = R.random_labels(20, 4pi)
    F = R.kick!(zero(y), y, R.force_coefficients(R.density(y, u, k₁, 8), k₁), k₁, 1.0)
    @test largest(F, R.force(y, y, u, 4pi, 8)) < 1e-12
    @test_throws r"^DimensionMismatch: density: 20 positions have 19 weights" R.density(
        y, u[1:19], k₁, 8)
    X = R.runge_kutta(x, v, w, k₁, 8, 1.0, 256)
    pic(n) = largest(R.particle_in_cell(x, v, w, k₁, 8, 1 / n, n)[1], X[1])
    @test 3.7 < pic(10) / pic(20) < 4.3
    gauss(n) = largest(R.gauss_collocation(x, v, w, k₁, 8, 1 / n, n)[1], X[1])
    @test 14 < gauss(4) / gauss(8) < 18
end

@testset "compression" begin
    N = 16
    φ(C) = SpaceTimePotential(modes, collect(0.0:0.25:4.0), 0.25, C)
    r = StableRNG(1)
    C = randn(r, 16, 2, N)
    @test largest(R.compress(φ(C), 16, 8, 0).coefficients, C) < 1e-12
    @test R.compressed_numbers(3, 5, 0, N) == 3 * (10 + 32) &&
          R.compressed_numbers(3, 5, 7, N) == 3 * (10 + 7)
    # 12 splines have no higher rank than 12
    @test R.compress(φ(C), 15, 8, 12).coefficients ≈
          R.compress(φ(C), 12, 8, 12).coefficients
    # fewer modes keep the cosines and the sines of the first ones
    @test largest(R.compress(φ(C), 16, 5, 0).coefficients, C[[1:5; 9:13], :, :]) < 1e-12
    s = range(0, 1; length = 50)
    @test size(R.clamped_splines(s, 7)) == (50, 7) &&
          all(≈(1), sum(R.clamped_splines(s, 7); dims = 2))
    @test R.clamped_splines([1.0], 7) == [0.0 0.0 0.0 0.0 0.0 0.0 1.0]
    # one product b(x) a(t) with a cubic a: rank 1 and 4 splines keep its values at the Gauss nodes
    b = randn(r, 16)
    a(t) = 1 + t - t^2 + t^3 / 5
    D = zeros(16, 2, N)
    for n in 1:N
        lower, upper = (a((n - 1 / 2 + s / (2sqrt(3))) / 4) for s in (-1, 1))
        D[:, 1, n] .= b .* (lower + upper) / 2
        D[:, 2, n] .= b .* (upper - lower) * sqrt(3) / 2
    end
    @test largest(R.compress(φ(D), 1, 8, 4).coefficients, D) < 1e-12
    # the best rank 2: the squares of the values left out add up to the error
    A = reduce(hcat, [C[:, 1, n] .+ s .* C[:, 2, n] ./ sqrt(3) for n in 1:N
                      for s in (-1, 1)])
    E = R.compress(φ(C), 2, 8, 0).coefficients
    B = reduce(hcat, [E[:, 1, n] .+ s .* E[:, 2, n] ./ sqrt(3) for n in 1:N
                      for s in (-1, 1)])
    @test norm(A - B) ≈ norm(R.svd(A).S[3:end])
    @test_throws r"^ArgumentError: clamped_splines: .* at least 4 splines, got 3" R.clamped_splines(
        [0.5], 3)
end

@testset "labels on a lattice" begin
    first_shift = R.lattice_labels(problem, 4000, 1)
    x₁, v₁ = R.positions(first_shift), R.velocities(first_shift)
    @test all(0 .<= x₁ .<= 4pi) && all(-6 .<= v₁ .<= 6)
    @test sum(R.weights(first_shift)) ≈ 4pi rtol = 1e-3
    @test largest(sort(x₁), sort(R.positions(R.lattice_labels(problem, 4000, 2)))) > 1e-5
    # no two labels have the same velocity
    @test minimum(diff(sort(v₁))) ≈ 12 / 4000
    # the numbers of the rows with a shift: 98727.22 and 68349.61 are the unrounded ones, and 98725 is
    # as far as 98729 from the rounded one
    @test R.lattice_generator(48 * 3328) == 98729 && R.lattice_generator(48 * 2304) == 68351
    @test mod(v₁[2] - v₁[1], 12) ≈ 12 * R.lattice_generator(4000) / 4000
    # a row with a shift has these labels, and a row without one has the mesh
    row = (; K = 8, nx = 18, nv = 64, shift = 0)
    @test R.positions(R.row_labels(problem, row)) == x
    shifted = R.row_labels(problem, (; row..., shift = 2))
    @test R.state(shifted) == R.state(R.lattice_labels(problem, 18 * 64, R.SEED + 2))
end

@testset "the errors" begin
    e = R.errors(1.001 .* exact, exact, problem)
    charge = sum(exact; dims = 2) .* (12 / 128) .- 1
    @test e.f ≈ 1e-3
    @test e.charge ≈ 1e-3 * norm(1 .+ charge) / norm(charge)
end

@testset "single precision" begin
    x₃, v₃, w₃ = Float32.(x), Float32.(v), Float32.(w)
    k₁ = Float32(problem.k)
    for step in (R.particle_in_cell(x₃, v₃, w₃, k₁, 8, 0.25f0, 4),
        R.gauss_collocation(x₃, v₃, w₃, k₁, 8, 0.25f0, 4),
        R.runge_kutta(x₃, v₃, w₃, k₁, 8, 1.0f0, 16))
        @test eltype(step[1]) == eltype(step[2]) == Float32
    end
    near(a, b) = largest(a[1], b[1]) < 1e-4 && largest(a[2], b[2]) < 1e-4
    @test near(R.gauss_collocation(x₃, v₃, w₃, k₁, 8, 0.25f0, 4), R.gauss_collocation(
        x, v, w, 0.5, 8, 0.25, 4))
    single = R.splitting_reference(problem, settings(0.25), 1.0; T = Float32)
    double = R.splitting_reference(problem, settings(0.25), 1.0)
    @test eltype(single.charge) == Float32 && largest(single.charge, double.charge) < 1e-5
    iteration = R.numerical_flow_iteration(problem, 4, 16, 64, 0.25, 1.0; T = Float32)
    @test eltype(iteration.force) == Float32
    @test largest(iteration.force, R.numerical_flow_iteration(
        problem, 4, 16, 64, 0.25, 1.0).force) < 1e-5
    φ = SpaceTimePotential(FourierModes(4.0f0 * Float32(pi), 8),
        collect(0.0f0:0.25f0:1.0f0), 0.25f0, Float32.(randn(StableRNG(2), 16, 2, 4)))
    @test eltype(R.compress(φ, 2, 8, 4).coefficients) == Float32
    @test eltype(R.lattice_labels(problem, 100, 1; T = Float32)) == Float32
end

@testset "the reports of a run" begin
    # a run of 4 windows whose reports are replaced, so that each value up to the window 3 is known and
    # the window 4 has the largest or smallest one
    sol = run!(FlowMapIntegrator(problem.f₀, nodes, modes, (0.0, 1.0), 0.25))
    sol.converged .= [false, true, true, true]
    sol.energy .= [2.0, 1.0, 2.5, 2.0, 9.0]
    sol.momentum .= [1.0, 1.25, 0.25, 1.0, 9.0]
    sol.residual .= [1.0, 3.0, 2.0, 9.0]
    sol.iterations .= [4, 7, 5, 99]
    sol.singular_value .= [0.5, 0.25, 0.375, 0.125]
    sol.window_number .= [0.25, 0.5, 0.375, 0.875]
    sol.charge_singular_values[1, :] .= [2.0, 4.0, 4.0, 1.0]
    sol.charge_singular_values[2, :] .= [1.0, 1.0, 3.0, 1.0]
    row = (; K = 8, substeps = 2)
    # an early window that did not converge marks each later time
    @test R.run_reports(sol, row, 3) == (status = "unconverged", numbers = 96, kicks = 30,
        kicks_of_labels = 190, energy = 0.5, momentum = 0.75, residual = 3.0, iterations = 7,
        singular_value = 0.25, window_number = 0.5, second_singular_value = 0.75)
    # and a later one does not mark an earlier time
    sol.converged .= [true, true, true, false]
    @test R.run_reports(sol, row, 3).status == "converged"
    @test R.run_reports(sol, row, 4).status == "unconverged"
end

@testset "the parts and their tables" begin
    small = [(; name, K, h = 0.25, substeps = 1, nx = 4K, nv = 64, shift = 0)
             for (name, K) in (("K=8", 3), ("K=12", 4))]
    run_small(rows, T) = R.problem_part(
        problem; T, times = (T / 2, T), rows, points = (nx = 8, nv = 64, shifts = 2),
        fine = (nx = 32, nv = 256, dt = 0.1, K = 8), coarse = (
            nx = 16, nv = 128, dt = 0.25, K = 6))
    records = run_small(small, 1.0)
    last_of(name) = last(filter(r -> r.row == name, records))
    @test last_of("K=12").dual_residual > 0 && last_of("K=8").dual_residual == "-"
    @test last_of("condition").status == "met"
    @test last_of("full history").kicks == last_of("K=12").kicks ==
          last_of("particles, equal kicks").kicks_of_labels
    @test last_of("particles, equal evaluations").kicks_of_labels ==
          last_of("K=12").kicks_of_labels
    @test last_of("compressed to the limit").charge <= R.charge_limit(problem)
    @test last_of("compressed to the limit").kicks == last_of("K=12").kicks == 20
    @test [r.kicks for r in records if r.row == "K=12"] == [10, 20]
    @test last_of("Gauss collocation").label_charge < 1e-3
    # the stored numbers over 4 windows with 4 modes and 1024 labels
    @test last_of("K=12").numbers == last_of("Gauss collocation").numbers == 4 * 4 * 4
    @test last_of("full history").numbers == 2 * 4 * 20
    @test last_of("particles, equal kicks").numbers == 2 * 1024
    # the labels are known at the end only
    @test [haskey(r, :label_charge) for r in records if r.row == "K=12"] == [false, true]
    # a row beside the ladder is no neighbour of one, and without the row K = 12 no method stands beside
    records_of_one = run_small([small[1], (; small[1]..., name = "h=0.5")], 1.0)
    @test last(records_of_one).status == "not_met"
    @test unique(r.method for r in records_of_one) == ["splitting", "flow map"]
    R.RESULTS_DIR[] = mktempdir()
    head, text... = readlines(R.write_table("small", records, "c"^40))
    @test occursin(r"^# commit: c{40}, Julia 1\.\S+, \d+ threads$", head)
    @test occursin(r"^([0-9a-f]{40}(-dirty)?|unknown)$", R.commit())
    @test R.commit(mktempdir()) == "unknown"
    lines = split.(text, '\t')
    @test length(lines) == length(records) + 1 && allequal(length.(lines))
    @test lines[1][1:4] == ["row", "method", "t", "status"]
    # a cell holds the value that the condition reads
    cell = lines[1 + findlast(r -> r.row == "K=12", records)][findfirst(==("charge"), lines[1])]
    @test parse(Float64, cell) == R.stored(last_of("K=12").charge) != last_of("K=12").charge
    # and the limit of the condition, whose fifth digit the condition reads too
    limit = lines[end][findfirst(==("charge"), lines[1])]
    @test parse(Float64, limit) == R.charge_limit(problem) !=
          R.stored(R.charge_limit(problem))

    # one window of the length 5 from these labels does not converge, and its row says so
    long = [(; name = "K=8", K = 8, h = 5.0, substeps = 1, nx = 32, nv = 256, shift = 0)]
    records, _ = @test_logs (:warn,) match_mode = :any R.flow_map_records(
        problem, only(long), 5.0, (5.0,), points, Dict(5.0 => exact), reference.charge[:, end])
    @test only(records).status == "unconverged"

    order = R.order_part(;
        settings = merge(R.ORDER,
        (; problems = (; landau = problem), t = 1.0,
            hs = (0.25, 0.125), nx = 18, nv = 64, steps = 256)))
    slopes = Dict(r.method => r.order for r in order if r.h == 0.125)
    @test 3.7 < slopes["flow map"] < 4.3 && 3.7 < slopes["Gauss"] < 4.3 &&
          1.9 < slopes["particle in cell"] < 2.1
    # the reference changes at half as many steps, by less than each error that it measures
    @test all(r -> 0 < r.reference_change < r.error / 10, order)

    structure = R.structure_part(; n = 2)
    @test all(r -> startswith(r.method, "control") ? r.defect > 1e-3 : r.defect < 1e-9, structure)
    @test Set(keys(R.PARTS)) ==
          Set(["order", "structure", "landau", "two_stream", "bump_on_tail"])
    # a part at its settings from the command line, with one BLAS thread
    blas_threads, results = BLAS.get_num_threads(), mktempdir()
    BLAS.set_num_threads(2)
    try
        R.main(["--part", "structure", "--results-dir", results, "--runs-dir", mktempdir()])
        @test BLAS.get_num_threads() == 1
    finally
        BLAS.set_num_threads(blas_threads)
    end
    _, columns, rows... = split.(
        readlines(joinpath(results, "flow_map_structure.tsv")), '\t')
    @test length(rows) == 5
    # 20 labels, 4 modes and 10 windows of 0.25
    @test all(rows) do row
        cells = Dict(zip(columns, row))
        [cells[c] for c in ("labels", "K", "windows", "h")] == ["20", "4", "10", "0.25"]
    end
    # the table names the commit from before the part, although the checkout moves while it runs
    checkout = Ref("a"^40)
    R.PARTS["moving"] = () -> (checkout[] = "b"^40; [(; row = "x")])
    try
        R.main(["--part", "moving", "--results-dir", results, "--runs-dir", mktempdir()];
            read_commit = () -> checkout[])
    finally
        delete!(R.PARTS, "moving")
    end
    @test contains(readline(joinpath(results, "flow_map_moving.tsv")), "commit: $("a"^40),")
    @test_throws r"^ArgumentError: unknown part `unknown`" R.main([
        "--part", "unknown", "--results-dir", mktempdir(), "--runs-dir", mktempdir()])
end

@testset "the methods beside a row" begin
    # a density with jumps in v, so that the sums depend on the number of velocities
    rough = merge(problem, (; f₀ = (x, v) -> abs(v) < 1 ? (1 + cos(x / 2) / 2) / 2 : 0.0))
    row = (; name = "K=12", K = 4, h = 0.25, substeps = 1, nx = 16, nv = 64, shift = 0)
    records = R.baseline_records(
        rough, row, (; kicks = 4, kicks_of_labels = 8, numbers = 64),
        1.0, (1.0,), points, Dict(1.0 => exact), reference.charge[:, end])
    # the full history has 4K × 512 points
    charge_of(nv) = R.errors(
        R.history_values(R.numerical_flow_iteration(rough, 4, 16, nv, 0.25, 1.0), 4, rough, points),
        exact, rough).charge
    @test records[1].labels == 16 * 512
    @test records[1].charge≈charge_of(512) rtol=1e-10
    @test !isapprox(records[1].charge, charge_of(256); rtol = 1e-6)
    # each sweep of the Gauss method kicks all labels at 2 nodes
    d = R.row_labels(rough, row)
    sweeps = R.gauss_collocation(
        R.positions(d), R.velocities(d), R.weights(d), rough.k, 4, 0.25, 4)[3]
    @test records[end].kicks_of_labels == 2 * sweeps
end

@testset "rows that stop and targets that are not met" begin
    # labels with velocities of 1e12 leave the periods where a phase has digits, so each run stops;
    # the reference does not read the cut of the labels
    far = merge(problem, (; cut = (-6.0, 1.0e12)))
    rows = [(; name, K = 3, h = 0.25, substeps = 1, nx = 12, nv = 64, shift = 0)
            for name in ("K=8", "K=12")]
    records = @test_logs (:warn,) match_mode = :any R.problem_part(
        far; T = 1.0, times = (0.5, 1.0), rows,
        points = (nx = 8, nv = 64, shifts = 2), fine = (nx = 32, nv = 256, dt = 0.1, K = 8),
        coarse = (nx = 16, nv = 128, dt = 0.25, K = 6))
    @test [r.status for r in records if r.method == "flow map"] ==
          ["stopped", "stopped", "not_met"]
    # without the row K = 12 there is neither a compression nor another method
    @test unique(r.method for r in records) == ["splitting", "flow map"]
    # an error that is no failure of a run is not hidden: a window of a negative length
    @test_throws r"^ArgumentError: FlowMapIntegrator: tstep" R.flow_map_records(
        problem, (; rows[1]..., h = -0.25), 1.0, (1.0,), points, Dict(), [0.0])

    # labels with velocities up to 1e5 turn the phase of a mode too often for the dual residual. Its
    # cell is NaN, and the row and the part go on
    fast = merge(problem, (;
        f₀ = (x, v) -> (1 + cos(x / 2) / 2) / 1.0e5, cut = (-6.0, 1.0e5)))
    records = @test_logs (:warn, r"no dual residual") match_mode = :any R.problem_part(
        fast; T = 0.5, times = (0.25, 0.5), rows = [(; rows[2]..., K = 4, nx = 16)],
        points = (nx = 8, nv = 64, shifts = 2), fine = (nx = 32, nv = 64, dt = 0.05, K = 8),
        coarse = (nx = 16, nv = 32, dt = 0.125, K = 6))
    unknown = filter(r -> r.row == "K=12", records)
    @test [r.status for r in unknown] == ["converged", "converged"]
    @test all(r -> isnan(r.dual_residual) && isfinite(r.f) && isfinite(r.charge), unknown)
    @test "Gauss collocation" in [r.row for r in records] && records[end].row == "condition"
    @test count(contains("\tNaN\t"), readlines(R.write_table("fast", records, "unknown"))) ==
          2

    # only a compression of the full rank gives the run back, and it keeps more numbers than the run;
    # the status of the run goes to the rows of its compressions
    sol = run!(FlowMapIntegrator(problem.f₀, nodes, modes, (0.0, 1.0), 0.25))
    own_values = R.solution_values(sol, 1.0, points)
    strict = merge(problem, (; history_charge = 1.0e-10))
    found = R.compression_records(
        strict, sol, 1, (; charge = 1.0e-10, status = "unconverged"), points, own_values)
    @test [(r.row, r.status) for r in found] == [("rank 1", "unconverged"),
        ("compressed to the error of the run", "none found"),
        ("compressed to the limit", "none found")]
    # each target has one row, and no compression with fewer numbers is within it
    charge_of(R₁, M, m) = R.errors(
        R.history_values(R.kick_history(R.compress(sol.potential, R₁, M, m), 1), 4, problem, points),
        own_values, problem).charge
    limits = Dict("compressed to the limit" => 3.0e-3, "compressed to the error of the run" =>
        1.5e-4)
    found = R.compression_records(merge(problem, (; history_charge = 1.0e-3)), sol, 1,
        (; charge = 1.0e-4, status = "converged"), points, own_values)[2:end]
    @test Set(r.row for r in found) == keys(limits) && length(found) == 2
    for r in found
        fewer = [(R₁, M, 0) for R₁ in 1:8, M in 1:8 if R₁ * (2M + 8) < r.numbers]
        @test r.charge <= limits[r.row] && !isempty(fewer)
        @test all(c -> charge_of(c...) > limits[r.row], fewer)
        @test charge_of(r.rank, r.K, r.splines) ≈ r.charge
    end
    # a wrong window number is no failure of the dual residual
    @test_throws r"^ArgumentError: dual_residual: " R.dual_residual_or_nan(sol, 5)

    # a reference with almost no charge on the quarter of the first look: each candidate is within
    # both targets on all points and far from them there, so none is taken
    hollow = copy(own_values)
    quarter = view(hollow, 1:2:size(hollow, 1), :, 1)
    quarter .*= 1.0001 ./ (sum(quarter; dims = 2) .* (12 / size(hollow, 2)))
    found = R.compression_records(merge(problem, (; history_charge = 1.0)), sol, 1,
        (; charge = 1.0, status = "converged"), points, hollow)
    @test found[1].charge < 1 &&
          [r.status for r in found[2:end]] == ["none found", "none found"]

    # a potential of rank 10 in 5 modes: 5 modes have no rank 11, so the first candidate that gives
    # it back has 6
    C = zeros(16, 2, 16)
    C[[1:5; 9:13], :, :] .= randn(StableRNG(3), 10, 2, 16) ./ 10
    full = SpaceTimePotential(modes, collect(0.0:0.25:4.0), 0.25, C)
    values_of_full = R.history_values(R.kick_history(full, 1), 16, problem, points)
    found = R.compression_records(
        merge(problem, (; history_charge = 1.0e-9)), (; potential = full),
        1, (; charge = 1.0e-9, status = "converged"), points, values_of_full)[2:end]
    @test all(r -> (r.rank, r.K, r.numbers) == (11, 6, 11 * (12 + 32)), found)

    # a potential of rank 12 in 12 splines: 12 splines have no rank 15, so the first candidate that
    # gives it back has 48, whose 45 intervals refine the 9 of the 12 splines
    smooth = R.compress(
        SpaceTimePotential(modes, collect(0.0:0.125:4.0), 0.125,
            randn(StableRNG(4), 16, 2, 32) ./ 10), 12, 8, 12)
    values_of_smooth = R.history_values(R.kick_history(smooth, 1), 32, problem, points)
    found = R.compression_records(
        merge(problem, (; history_charge = 1.0e-9)), (; potential = smooth),
        1, (; charge = 1.0e-9, status = "converged"), points, values_of_smooth)[2:end]
    @test all(r -> (r.rank, r.K, r.splines, r.numbers) == (15, 8, 48, 15 * (16 + 48)), found)

    # 5 windows have 10 time functions, so none of the listed ranks is the rank 10 of this potential
    # in 6 modes, and the rank 11 is not named although it gives the potential back
    C = zeros(32, 2, 5)
    C[[1:6; 17:22], :, :] .= randn(StableRNG(5), 12, 2, 5) ./ 10
    short = SpaceTimePotential(FourierModes(4pi, 16), collect(0.0:0.25:1.25), 0.25, C)
    @test R.compress(short, 11, 6, 0).coefficients ≈ C[[1:6; 17:22], :, :]
    values_of_short = R.history_values(R.kick_history(short, 1), 5, problem, points)
    found = R.compression_records(
        merge(problem, (; history_charge = 1.0e-9)), (; potential = short),
        1, (; charge = 1.0e-9, status = "converged"), points, values_of_short)[2:end]
    @test [r.status for r in found] == ["none found", "none found"]

    # one window of the length 20 is too long for the iteration of the Gauss method
    @test_throws r"^gauss_collocation: window 1 does not converge" R.gauss_collocation(
        x, v, w, problem.k, 8, 20.0, 1)
    row = (; name = "K=12", K = 8, h = 20.0, substeps = 1, nx = 18, nv = 64, shift = 0)
    records = @test_logs (:warn,) match_mode = :any R.baseline_records(problem, row,
        (; kicks = 2, kicks_of_labels = 4, numbers = 32), 20.0, (20.0,), points, Dict(20.0 =>
            exact), reference.charge[:, end])
    @test [r.status for r in records] == ["converged", "converged", "converged", "stopped"]
    # an error that is no failure of the iteration is not hidden: a window of the length 0
    @test_throws InexactError R.baseline_records(problem, (; row..., h = 0.0),
        (; kicks = 2, kicks_of_labels = 4, numbers = 32), 1.0, (1.0,), points,
        Dict(1.0 => exact), reference.charge[:, end])
end

@testset "the committed tables" begin
    tables = joinpath(@__DIR__, "..", "..", "docs", "src", "scripts", "flow_map")
    read_table(part) = begin
        head, text... = readlines(joinpath(tables, "flow_map_$part.tsv"))
        columns, rows... = split.(text, '\t')
        head, [Dict(zip(columns, row)) for row in rows]
    end
    # the parts are runs of one commit without a change, by one Julia version
    heads = [first(read_table(part)) for part in keys(R.PARTS)]
    @test allequal(heads) && occursin(r"^# commit: [0-9a-f]{40}, Julia ", heads[1])
    for (name, p) in pairs(R.PROBLEMS)
        _, rows = read_table(name)
        at_end(row) = only(filter(r -> r["row"] == row && r["t"] == "30.0", rows))
        number(row, column) = parse(Float64, at_end(row)[column])
        # each row has the settings of the script
        for row in R.flow_map_rows(p)
            windows = 30 / row.h
            @test [number(row.name, c) for c in ("K", "h", "labels", "numbers", "kicks")] ==
                  [row.K, row.h, row.nx * row.nv,
                4 * row.K * windows, 5 * row.substeps * windows]
        end
        # the answer and the limit follow from the numbers of the table
        ladder = [(number("K=$K", "charge"), at_end("K=$K")["status"] == "converged")
                  for K in R.LADDER]
        @test at_end("condition")["status"] ==
              String(R.verdict(p, ladder, number("coarse reference", "charge")))
        @test number("condition", "charge") == R.charge_limit(p)
        # each compression is within its target
        @test number("compressed to the limit", "charge") <= R.charge_limit(p)
        @test number("compressed to the error of the run", "charge") <=
              1.5 * number("K=12", "charge")
    end
    _, order = read_table("order")
    @test length(order) == 36
    # the order of each method between the two shortest windows
    for r in filter(r -> r["h"] == "0.0625", order)
        expected = r["method"] == "particle in cell" ? 2 : 4
        @test parse(Float64, r["order"])≈expected atol=0.1
    end
    _, structure = read_table("structure")
    @test count(r -> startswith(r["method"], "control"), structure) == 2 &&
          length(structure) == 5
    @test all(structure) do r
        defect = parse(Float64, r["defect"])
        startswith(r["method"], "control") ? defect > 1e-3 : defect < 1e-9
    end
end
